"""Record which deposited instance each experimental reference structure is: chain, residue, alternate locations,
occupancies, B factors, number of other copies, and the coordinate version (PDB revision, COD revision).

The stored heavy-atom coordinates are matched back to the deposited file, so this documents the structures actually
used rather than re-running the selection. Needs gemmi:

    uv run --with gemmi python scripts/record_provenance.py [cache_dir]            # first set, and the tuning molecules
    uv run --with gemmi python scripts/record_provenance.py [cache_dir] heldout    # the 60 new drug molecules

Output: data/<set>/provenance.json
"""

import gzip
import json
import re
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
HELDOUT = "heldout" in sys.argv[2:]
DATA = ROOT / "data" / ("heldout" if HELDOUT else "experimental")
CACHE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/tmp/perlin_mole_structures")


def get(url: str, path: Path) -> bytes:
    if not path.exists():
        for k in range(5):
            try:
                with urllib.request.urlopen(url, timeout=40) as fh:
                    path.write_bytes(fh.read())
                break
            except OSError:
                if k == 4:
                    raise
    return path.read_bytes()


def stored(name: str) -> np.ndarray:
    return Chem.MolFromMolFile(str(DATA / f"{name}.sdf")).GetConformer().GetPositions()


def pdb(name: str, info: dict) -> dict:
    entry, comp = info["id"], info["comp_id"]
    raw = get(f"https://files.rcsb.org/download/{entry}.cif.gz", CACHE / f"{entry}.cif.gz")
    doc = gemmi.cif.read_string(gzip.decompress(raw).decode())
    st = gemmi.make_structure_from_block(doc.sole_block())
    x, copies, best = stored(name), [], None
    for chain in st[0]:
        for res in chain:
            if res.name != comp:
                continue
            at = [a for a in res if a.element.name not in ("H", "D")]
            alts = sorted({a.altloc for a in at if a.altloc != "\0"})
            copies.append({"chain": chain.name, "residue": int(res.seqid.num), "altlocs": alts})
            pos = np.array([a.pos.tolist() for a in at])
            d = np.linalg.norm(x[:, None] - pos[None], axis=-1)
            miss = float(d.min(1).max())
            if best is None or miss < best[0]:
                used = [at[i] for i in d.argmin(1)]
                best = (miss, copies[-1], used)
    miss, copy, used = best
    rev = doc.sole_block().find("_pdbx_audit_revision_history.", ["major_revision", "minor_revision", "revision_date"])
    last = list(rev)[-1]
    return {
        "source": "PDB",
        "id": entry,
        "comp_id": comp,
        "chain": copy["chain"],
        "residue": copy["residue"],
        "altlocs_in_residue": copy["altlocs"],
        "altloc_used": sorted({a.altloc for a in used if a.altloc != "\0"}),
        "occupancy": [float(min(a.occ for a in used)), float(max(a.occ for a in used))],
        "atoms_below_half_occupancy": [a.name for a in used if a.occ < 0.5],
        "mean_B": float(np.mean([a.b_iso for a in used])),
        "copies_in_entry": len(copies),
        "other_copies": [c for c in copies if c is not copy],
        "max_atom_distance_to_deposit": round(miss, 4),
        "coordinate_version": f"{last[0]}.{last[1]} ({last[2]})",
    }


def cod(name: str, info: dict) -> dict:
    cid = info["id"]
    text = get(f"https://www.crystallography.net/cod/{cid}.cif", CACHE / f"{cid}.cif").decode(errors="replace")
    block = gemmi.cif.read_string(text).sole_block()
    small = gemmi.make_small_structure_from_block(block)
    x = stored(name)
    labels = [s.label for s in small.sites if s.element.name != "H"]
    # match through interatomic distances to the asymmetric unit: symmetry mates share the site label
    sites = small.get_all_unit_cell_sites()
    pos, lab = [], []
    for s in sites:
        if s.element.name in ("H", "D"):
            continue
        for i in range(-2, 3):
            for j in range(-2, 3):
                for k in range(-2, 3):
                    f = s.fract
                    p = small.cell.orthogonalize(gemmi.Fractional(f.x + i, f.y + j, f.z + k))
                    pos.append((p.x, p.y, p.z))
                    lab.append(s.label)
    d = np.linalg.norm(x[:, None] - np.array(pos)[None], axis=-1)
    used = [lab[i] for i in d.argmin(1)]
    rev = re.search(r"\$Revision: (\d+)", text)
    date = re.search(r"\$Date: ([\d-]+)", text)
    return {
        "source": "COD",
        "id": cid,
        "molecules_in_asymmetric_unit": round(len(labels) / len(x)),
        "sites_used": used,
        "max_atom_distance_to_deposit": round(float(d.min(1).max()), 4),
        "space_group": small.spacegroup_hm,
        "temperature_K": block.find_value("_diffrn_ambient_temperature")
        or block.find_value("_cell_measurement_temperature"),
        "coordinate_version": f"COD revision {rev.group(1)} ({date.group(1)})" if rev and date else None,
    }


def main() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((DATA / "manifest.json").read_text())
    first = json.loads((ROOT / "results" / "experimental" / "experimental.json").read_text())["structures"]
    tuning = json.loads((ROOT / "results" / "ringgraft" / "dev.json").read_text())["n_reference"]
    used = manifest if HELDOUT else [*first, *(n for n in tuning if n not in first)]
    with ThreadPoolExecutor(6) as pool:
        rec = pool.map(lambda n: (pdb if manifest[n]["source"] == "PDB" else cod)(n, manifest[n]), used)
        out = dict(zip(used, rec, strict=True))
    for n in used:
        m = Chem.MolFromSmiles(manifest[n]["smiles"])
        out[n]["stereocentres"] = "".join(c for _, c in Chem.FindMolChiralCenters(m, useLegacyImplementation=False))
    (DATA / "provenance.json").write_text(json.dumps(out, indent=1))
    for n, v in out.items():
        print(n, {k: x for k, x in v.items() if k != "sites_used"}, (v.get("sites_used") or [])[:3])


if __name__ == "__main__":
    main()
