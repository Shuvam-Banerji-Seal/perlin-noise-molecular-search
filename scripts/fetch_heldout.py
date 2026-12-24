"""Held-out molecules for the ring-graft test: approved drugs with an X-ray ligand structure, chosen by a fixed rule.

uv run python scripts/fetch_heldout.py      ->  data/heldout/{manifest.json, *.sdf}

Rule (fixed before any search was run on these molecules):
1. All PDB chemical components that RCSB marks as approved in DrugBank, 250-550 Da.
2. The filters of ``fetch_experimental.py``: elements C N O S F Cl Br P, one fragment, neutral after uncharging,
   MMFF94 parameters, 3-10 rotatable torsions. In addition no ring above seven atoms and no unspecified stereocentre.
3. No molecule that any earlier experiment of this study used (same connectivity).
4. Order by the SHA-256 of the component ID. Take the first ``N_PUCKERED`` molecules with a puckered ring (at least
   three sp3 ring atoms) and the first ``N_FLAT`` without one that have a complete ligand at 2.0 A or better with the
   right stereochemistry, trying the eight best-resolved X-ray entries of each.
"""

from __future__ import annotations

import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from fetch_experimental import (  # noqa: E402
    acceptable,
    best_entries,
    chemcomp_smiles,
    get,
    neutral_template,
    pdb_instance,
    resolution,
)

from perlin_mole.benchmark import KNOWN, MOLECULES  # noqa: E402
from perlin_mole.chem import rotatable_torsions  # noqa: E402
from perlin_mole.experimental import canonical_with_coords, write_structure  # noqa: E402
from perlin_mole.grafting import has_puckered_ring  # noqa: E402
from perlin_mole.isomers import CONSTITUTIONAL, DIASTEREOMERS, ENANTIOMERS  # noqa: E402

RDLogger.DisableLog("rdApp.*")
OUT = ROOT / "data" / "heldout"
N_PUCKERED, N_FLAT, MAX_RES = 40, 20, 2.0


def skeleton(smiles: str) -> str:
    return Chem.MolToInchiKey(Chem.MolFromSmiles(smiles)).split("-")[0]


def used_before() -> set[str]:
    seen = [*MOLECULES.values(), *KNOWN.values()]
    for group in (CONSTITUTIONAL, DIASTEREOMERS, ENANTIOMERS):
        stack = [group]
        while stack:
            g = stack.pop()
            if isinstance(g, str):
                seen.append(g)
            else:
                stack += list(g.values()) if isinstance(g, dict) else list(g)
    seen += [v["smiles"] for v in json.loads((ROOT / "data" / "experimental" / "manifest.json").read_text()).values()]
    return {skeleton(s) for s in seen if Chem.MolFromSmiles(s) is not None}


def approved_components() -> list[str]:
    def node(attribute: str, operator: str, value) -> dict:
        p = {"attribute": attribute, "operator": operator, "value": value}
        return {"type": "terminal", "service": "text_chem", "parameters": p}

    weight = {"from": 250, "to": 550, "include_lower": True, "include_upper": True}
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                node("chem_comp.formula_weight", "range", weight),
                node("drugbank_info.drug_groups", "exact_match", "approved"),
            ],
        },
        "return_type": "mol_definition",
        "request_options": {"return_all_hits": True},
    }
    d = json.loads(get("https://search.rcsb.org/rcsbsearch/v2/query", json.dumps(query).encode()))
    return sorted((r["identifier"] for r in d["result_set"]), key=lambda c: hashlib.sha256(c.encode()).hexdigest())


def screen(comp: str) -> tuple[str, Chem.Mol | None, str]:
    try:
        template = neutral_template(chemcomp_smiles(comp))
    except Exception as e:  # noqa: BLE001
        return comp, None, f"no template ({e.__class__.__name__})"
    if template is None:
        return comp, None, "charged or unparseable"
    ok, why = acceptable(template)
    if not ok:
        return comp, None, why
    if max((len(r) for r in template.GetRingInfo().AtomRings()), default=0) > 7:
        return comp, None, "ring above 7 atoms"
    if any(
        "?" in str(c[1])
        for c in Chem.FindMolChiralCenters(template, includeUnassigned=True, useLegacyImplementation=False)
    ):
        return comp, None, "unspecified stereocentre"
    return comp, template, why


def structure(comp: str, template: Chem.Mol) -> dict | None:
    for entry in best_entries(comp):
        res = resolution(entry)
        if res is None or res > MAX_RES:
            continue
        inst = pdb_instance(entry, comp, template)
        got = canonical_with_coords(template, inst) if inst is not None else None
        if got is not None:
            smiles, mol = got
            return {"id": entry, "resolution_A": res, "smiles": smiles, "mol": mol}
    return None


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    comps = approved_components()
    seen = used_before()
    log = {"n_components": len(comps), "rejected": {}, "no_structure": [], "used_before": []}
    want = {True: N_PUCKERED, False: N_FLAT}
    manifest: dict = {}
    with ThreadPoolExecutor(8) as pool:
        for comp, template, why in pool.map(screen, comps):
            if not any(want.values()):
                break
            if template is None:
                log["rejected"][comp] = why
                continue
            key = skeleton(Chem.MolToSmiles(template))
            if key in seen:
                log["used_before"].append(comp)
                continue
            kind = has_puckered_ring(Chem.MolToSmiles(template))
            if not want[kind]:
                continue
            try:
                got = structure(comp, template)
            except json.JSONDecodeError:  # the search service answers "no hit" with an empty body
                log["rejected"][comp] = "no X-ray entry"
                continue
            except Exception as e:  # noqa: BLE001
                log["rejected"][comp] = f"download failed ({e.__class__.__name__})"
                continue
            if got is None:
                log["no_structure"].append(comp)
                continue
            seen.add(key)
            want[kind] -= 1
            path = write_structure(OUT / f"{comp}.sdf", got.pop("mol"), comp)
            mol = Chem.MolFromSmiles(got["smiles"])
            manifest[comp] = {
                "source": "PDB",
                "comp_id": comp,
                **got,
                "puckered": kind,
                "n_torsions": len(rotatable_torsions(mol)),
                "n_heavy": mol.GetNumAtoms(),
                "file": path.name,
            }
            print(f"{comp} {got['id']} {got['resolution_A']:.2f} A  puckered={kind}  {why}", flush=True)
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=1))
    (OUT / "selection_log.json").write_text(json.dumps(log, indent=1))
    print(f"{len(manifest)} molecules, still wanted {want}")


if __name__ == "__main__":
    main()
