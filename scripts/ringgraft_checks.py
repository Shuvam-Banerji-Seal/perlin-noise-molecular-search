"""Checks of the held-out ring-graft result that were not in the plan: mechanism, sensitivity, independent recount.

uv run python scripts/ringgraft_checks.py           ->  results/ringgraft/checks.json
uv run python scripts/ringgraft_checks.py chairs    ->  results/ringgraft/chairs.json (ring shapes of ETKDG geometries)

mechanism    every pooled low-energy minimum is compared with the relaxed start of each run. It has the ring
             conformations and amide rotamers of the start, or a different ring conformation, or only another amide
             rotamer. Torsion kicks change neither rings nor amides on purpose. Coverage is reported for each class.
sensitivity  energy window, RMSD tolerance, distance to experiment, budget, minima that differ only in
             hydrogens, cis secondary amides.
isomers      minima that are another E/Z or ring isomer, which the CIP guard does not see, removed.
restarts     the original search as ten starts of 30 relaxations each, put together from the ten runs of a molecule.
recount      the primary contrasts from the raw runs with a second, deliberately plain implementation.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from rdkit import Chem
from run_ringgraft import BUDGET, OUT, WINDOW, load, molecules
from scipy.stats import t, wilcoxon

from perlin_mole.benchmark import _start, _system
from perlin_mole.grafting import isomer_check
from perlin_mole.search import SymmetryRMSD, _kabsch_rmsd_batch, deduplicate
from perlin_mole.validate import keeps_fixed_features

ARMS = ("plain", "graft", "mix", "both", "graft-perlin", "etkdg")
AMIDE = Chem.MolFromSmarts("O=[CX3]-&!@[NX3]")
RING_TOL = 40.0  # degrees: larger than the scatter within one ring conformation, smaller than a flip


def dihedral(x: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Dihedrals in degrees; x (..., n, 3), q (k, 4) -> (..., k)."""
    a, b, c, d = (x[..., q[:, i], :] for i in range(4))
    b1, b2, b3 = b - a, c - b, d - c
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m = np.cross(n1, b2 / np.linalg.norm(b2, axis=-1, keepdims=True))
    return np.degrees(np.arctan2(-(m * n2).sum(-1), (n1 * n2).sum(-1)))


def coordinates(mol: Chem.Mol) -> tuple[np.ndarray, np.ndarray]:
    """Atom quadruples of the puckered rings and of the exocyclic amide bonds."""
    sp3 = Chem.HybridizationType.SP3
    rings, amides = [], []
    for r in mol.GetRingInfo().AtomRings():
        if sum(mol.GetAtomWithIdx(i).GetHybridization() == sp3 for i in r) >= 3:
            rings += [[r[(i + j) % len(r)] for j in range(4)] for i in range(len(r))]
    for o, c, n in mol.GetSubstructMatches(AMIDE):
        other = [a.GetIdx() for a in mol.GetAtomWithIdx(n).GetNeighbors() if a.GetIdx() != c]
        if other:
            amides.append([o, c, n, min(other)])
    return np.array(rings, dtype=int).reshape(-1, 4), np.array(amides, dtype=int).reshape(-1, 4)


def wrap(d: np.ndarray) -> np.ndarray:
    return np.abs((d + 180.0) % 360.0 - 180.0)


def pooled(runs: list[dict], smiles: str, window: float = WINDOW, tol: float = 0.25, keep=None) -> tuple:
    """Reference minima (coordinates) and the first step at which each run finds each of them."""
    e = np.concatenate([r["low"][0] for r in runs])
    x = np.concatenate([r["low"][1] for r in runs]).astype(float)
    step = np.concatenate([r["low"][2] for r in runs])
    who = np.repeat(np.arange(len(runs)), [len(r["low"][0]) for r in runs])
    if keep is not None:
        ok = np.array([keep(v) for v in x])
        e, x, step, who = e[ok], x[ok], step[ok], who[ok]
    sel = np.flatnonzero(e <= e.min() + window)
    sel = sel[np.argsort(e[sel], kind="stable")]
    e, x, step, who = e[sel], x[sel], step[sel], who[sel]
    rep = deduplicate(e, x, SymmetryRMSD(Chem.MolFromSmiles(smiles)), rmsd_tol=tol)
    ref, col = np.unique(rep, return_inverse=True)
    first = np.full((len(runs), len(ref)), np.inf)
    np.minimum.at(first, (who, col), step)
    return x[ref], first


def recount(runs: list[dict], smiles: str) -> list[float]:
    """Coverage per run with no shared code except the superposition: greedy list, one structure at a time."""
    perms = np.array(Chem.MolFromSmiles(smiles).GetSubstructMatches(Chem.MolFromSmiles(smiles), uniquify=False))
    everything = sorted(
        (
            (float(e), x.astype(float), i)
            for i, r in enumerate(runs)
            for e, x in zip(r["low"][0], r["low"][1], strict=True)
        ),
        key=lambda v: v[0],
    )
    lowest = everything[0][0]
    unique: list = []
    found = [set() for _ in runs]
    for e, x, i in everything:
        if e > lowest + WINDOW:
            break
        for k, (e0, x0) in enumerate(unique):
            if e - e0 < 0.1 and _kabsch_rmsd_batch(x, x0[perms]).min() < 0.25:
                found[i].add(k)
                break
        else:
            unique.append((e, x))
            found[i].add(len(unique) - 1)
    return [len(f) / len(unique) for f in found]


def one(args: tuple) -> dict:
    name, info, runs = args
    smiles = info["smiles"]
    mol = Chem.MolFromSmiles(smiles)
    x, first = pooled(runs, smiles)
    arm = np.array([r["key"][1] for r in runs])
    seed = np.array([r["key"][2] for r in runs])
    found = first <= BUDGET

    def per_arm(v: np.ndarray) -> dict:
        return {a: float(np.mean(v[arm == a])) for a in ARMS}

    # --- mechanism
    ring_q, amide_q = coordinates(mol)
    perms = SymmetryRMSD(mol).perms
    system = _system(smiles)
    starts = {s: system.minimize(_start(system, int(s)))[0][system.heavy_idx] for s in np.unique(seed)}
    ring_ref, amide_ref = (
        dihedral(x[:, perms], ring_q),
        dihedral(x[:, perms], amide_q),
    )  # (minimum, automorphism, torsion)
    cls = {}
    for s, x0 in starts.items():
        ring = (wrap(ring_ref - dihedral(x0, ring_q)) < RING_TOL).all(-1)
        amide = (wrap(amide_ref - dihedral(x0, amide_q)) < 90.0).all(-1)
        same = (ring & amide).any(1)
        other_ring = ~ring.any(1)
        cls[s] = {"same": same, "ring": other_ring, "amide": ~same & ~other_ring}
    mech = {}
    for c in ("same", "ring", "amide"):
        members = np.array([cls[s][c] for s in seed])
        size = members.sum(1)
        v = np.where(size > 0, (found & members).sum(1) / np.maximum(size, 1), np.nan)
        share = float(np.mean(size / found.shape[1]))
        with np.errstate(all="ignore"):
            mech[c] = {
                "share": share,
                "coverage": {a: float(np.nanmean(v[arm == a])) if (size > 0).any() else None for a in ARMS},
            }

    # --- sensitivity
    near = {}
    for d in (0.5, 0.75, 1.0, 1.5, 2.0):
        s = np.array([r["step"][r["rmsd"] <= d].min() if (r["rmsd"] <= d).any() else BUDGET for r in runs], dtype=float)
        near[d] = per_arm(s)
    sens = {f"budget {b}": per_arm((first <= b).mean(1)) for b in (50, 100, 200, 300)}
    for w in (1.0, 2.0):
        sens[f"window {w:g}"] = per_arm((pooled(runs, smiles, window=w)[1] <= BUDGET).mean(1))
    for tol in (0.5, 1.0):
        sens[f"rmsd {tol:g}"] = per_arm((pooled(runs, smiles, tol=tol)[1] <= BUDGET).mean(1))
    # same heavy-atom structure = same minimum, whatever the hydrogens do: merge the minima regardless of energy
    rep = deduplicate(np.zeros(len(x)), x, SymmetryRMSD(mol))
    merged = np.stack([first[:, rep == k].min(1) for k in np.unique(rep)], axis=1)
    sens["heavy atoms only"] = per_arm((merged <= BUDGET).mean(1))
    sens["trans amides only"] = per_arm(
        (pooled(runs, smiles, keep=lambda v: keeps_fixed_features(smiles, v))[1] <= BUDGET).mean(1)
    )
    right = isomer_check(smiles)
    sens["input isomer only"] = per_arm((pooled(runs, smiles, keep=right)[1] <= BUDGET).mean(1))
    seen = found.sum(0)
    sens["found by two runs or more"] = (
        per_arm(found[:, seen >= 2].mean(1)) if (seen >= 2).any() else per_arm(found.mean(1))
    )
    # each low-energy minimum counted once per method pair: reference from the two compared arms only
    for a in ("graft", "both"):
        two = [r for r in runs if r["key"][1] in (a, "plain")]
        f = (pooled(two, smiles)[1] <= BUDGET).mean(1)
        lab = np.array([r["key"][1] for r in two])
        sens[f"reference of {a} and plain"] = {b: float(f[lab == b].mean()) for b in (a, "plain")}
    # ten starts x 30 relaxations instead of one start x 300: the first 30 steps of the ten runs (31 with the start)
    short = BUDGET // len(starts)
    plain = np.flatnonzero(arm == "plain")
    hits = [
        int(s[d <= 1.0].min()) if (d <= 1.0).any() else BUDGET
        for s, d in ((runs[i]["step"], runs[i]["rmsd"]) for i in plain)
    ]
    wait = []  # restarts are run one after the other: average over which run comes first
    for k in range(len(plain)):
        order = hits[k:] + hits[:k]
        n = next((i for i, h in enumerate(order) if h < short), None)
        wait.append(BUDGET if n is None else n * short + order[n])
    restart = {"coverage": float((first[plain] < short).any(0).mean()), "t_exp": float(np.mean(wait))}
    # ten runs of a method together: coverage of the union
    union = {a: float((found[arm == a]).any(0).mean()) for a in ARMS}
    return {
        "molecule": name,
        "puckered": info["puckered"],
        "mechanism": mech,
        "sensitivity": sens,
        "near": {str(k): v for k, v in near.items()},
        "union": union,
        "restart": restart,
        "wrong_isomers": int(sum(not right(v) for r in runs for v in r["low"][1])),
        "stored_minima": int(sum(len(r["low"][0]) for r in runs)),
        "recount": per_arm(np.array(recount(runs, smiles))),
        "coverage": per_arm(found.mean(1)),
    }


def chair_fraction(args: tuple) -> dict | None:
    """Fraction of saturated six-membered rings that are chairs, in relaxed ETKDG geometries and the lowest minimum."""
    name, info, lowest = args
    mol = Chem.MolFromSmiles(info["smiles"])
    sp3 = Chem.HybridizationType.SP3
    single = Chem.BondType.SINGLE
    info_rings = mol.GetRingInfo()
    rings = []
    for atoms, bonds in zip(info_rings.AtomRings(), info_rings.BondRings(), strict=True):
        isolated = all(info_rings.NumBondRings(b) == 1 for b in bonds)
        saturated = all(mol.GetBondWithIdx(b).GetBondType() == single for b in bonds)
        flexible = sum(mol.GetAtomWithIdx(i).GetHybridization() == sp3 for i in atoms) >= 4
        if len(atoms) == 6 and isolated and saturated and flexible:
            rings.append(np.array([[atoms[(i + j) % 6] for j in range(4)] for i in range(6)]))
    if not rings:
        return None

    def chairs(x: np.ndarray) -> float:
        out = []
        for q in rings:
            a = dihedral(x, q)
            out.append(bool((np.abs(a) > 30).all() and (a * np.roll(a, 1) < 0).all()))  # alternating signs
        return float(np.mean(out))

    system = _system(info["smiles"])
    res = {"molecule": name, "rings": len(rings), "lowest": chairs(lowest)}
    for key, small in (("default", False), ("small_rings", True)):
        xyz = [system.minimize(system.embed_random(50_000 + k, small))[0][system.heavy_idx] for k in range(100)]
        res[key] = float(np.mean([chairs(x) for x in xyz]))
    return res


def chairs_main() -> None:
    mols = {m: v for m, v in molecules("confirm").items() if v["puckered"]}
    lowest: dict = {}
    for r in load("confirm"):
        e, x, _ = r["low"]
        i, m = int(np.argmin(e)), r["key"][0]
        if m in mols and (m not in lowest or e[i] < lowest[m][0]):
            lowest[m] = (float(e[i]), x[i].astype(float))
    with ProcessPoolExecutor(12) as pool:
        rows = [r for r in pool.map(chair_fraction, [(m, v, lowest[m][1]) for m, v in mols.items()]) if r]
    out = {"molecules": len(rows), "rings": sum(r["rings"] for r in rows), "embeddings": 100}
    out |= {k: float(np.mean([r[k] for r in rows])) for k in ("lowest", "default", "small_rings")}
    (OUT / "chairs.json").write_text(json.dumps({**out, "per_molecule": rows}, indent=1))
    print(out)


def paired(d: list[float]) -> dict:
    d = np.array(d)
    half = t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
    p = float(wilcoxon(d).pvalue) if (np.abs(d) > 1e-12).sum() >= 5 else 1.0
    return {"n": len(d), "mean": float(d.mean()), "ci95": [float(d.mean() - half), float(d.mean() + half)], "p": p}


def main() -> None:
    mols = molecules("confirm")
    by: dict = {}
    for r in load("confirm"):
        by.setdefault(r["key"][0], []).append(r)
    with ProcessPoolExecutor(12) as pool:
        res = {r["molecule"]: r for r in pool.map(one, [(m, mols[m], rs) for m, rs in by.items()])}
    puck = [r for r in res.values() if r["puckered"]]
    out: dict = {
        "recount_max_difference": max(abs(r["recount"][a] - r["coverage"][a]) for r in res.values() for a in ARMS)
    }
    out["mechanism"] = {}
    for c in ("same", "ring", "amide"):
        rows = [r["mechanism"][c] for r in puck if r["mechanism"][c]["coverage"]["plain"] is not None]
        out["mechanism"][c] = {
            "molecules": len(rows),
            "share": float(np.mean([r["mechanism"][c]["share"] for r in puck])),
            "coverage": {a: float(np.mean([v["coverage"][a] for v in rows])) for a in ARMS},
            "graft_minus_plain": paired([v["coverage"]["graft"] - v["coverage"]["plain"] for v in rows]),
            "both_minus_plain": paired([v["coverage"]["both"] - v["coverage"]["plain"] for v in rows]),
        }
    out["sensitivity"] = {
        k: {
            a: paired([r["sensitivity"][k][a] - r["sensitivity"][k]["plain"] for r in puck])
            for a in ("graft", "both")
            if a in puck[0]["sensitivity"][k]
        }
        for k in puck[0]["sensitivity"]
    }
    flat = [r for r in res.values() if not r["puckered"]]
    out["sensitivity_flat"] = {
        k: paired([r["sensitivity"][k]["graft"] - r["sensitivity"][k]["plain"] for r in flat])
        for k in ("budget 300", "heavy atoms only")
    }
    out["near"] = {
        k: {
            a: paired([r["near"][k][a] - r["near"][k]["plain"] for r in puck])
            for a in ("graft", "mix", "both", "etkdg")
        }
        for k in puck[0]["near"]
    }
    d = np.array([r["coverage"]["graft"] - r["coverage"]["plain"] for r in puck])
    out["leave_five_out"] = {
        "mean_without_five_largest": float(np.sort(d)[:-5].mean()),
        "p": float(wilcoxon(np.sort(d)[:-5]).pvalue),
        "median": float(np.median(d)),
    }
    d = np.array([r["restart"]["coverage"] - r["coverage"]["plain"] for r in puck])
    g = np.array([r["coverage"]["graft"] - r["restart"]["coverage"] for r in puck])
    te = np.array([r["restart"]["t_exp"] - r["near"]["1.0"]["plain"] for r in puck])
    gt = np.array([r["near"]["1.0"]["graft"] - r["restart"]["t_exp"] for r in puck])
    out["restarts"] = {
        "coverage": float(np.mean([r["restart"]["coverage"] for r in puck])),
        "t_exp": float(np.mean([r["restart"]["t_exp"] for r in puck])),
        "restarts_minus_plain": paired(d),
        "graft_minus_restarts": paired(g),
        "t_exp_restarts_minus_plain": paired(te),
        "t_exp_graft_minus_restarts": paired(gt),
    }
    # share of ETKDG's mean lead in the time to experiment that grafts remove; bootstrap over molecules
    lead = np.array([r["near"]["1.0"]["plain"] - r["near"]["1.0"]["etkdg"] for r in puck])
    gain = np.array([r["near"]["1.0"]["plain"] - r["near"]["1.0"]["graft"] for r in puck])
    b = np.random.default_rng(0).integers(0, len(puck), (10_000, len(puck)))
    out["share_of_lead"] = {
        "value": float(gain.mean() / lead.mean()),
        "ci95": [float(v) for v in np.percentile(gain[b].mean(1) / lead[b].mean(1), [2.5, 97.5])],
        "lead_of_five_largest": float(np.sort(lead)[-5:].sum() / lead.sum()),
    }
    no_cpf = [r["coverage"]["graft"] - r["coverage"]["plain"] for r in puck if r["molecule"] != "CPF"]
    out["without_ciprofloxacin"] = paired(no_cpf)
    out["wrong_isomers"] = {
        "minima": sum(r["wrong_isomers"] for r in res.values()),
        "stored": sum(r["stored_minima"] for r in res.values()),
        "molecules": sorted(m for m, r in res.items() if r["wrong_isomers"]),
    }
    out["union"] = {a: float(np.mean([r["union"][a] for r in puck])) for a in ARMS}
    out["per_molecule"] = res
    (OUT / "checks.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "per_molecule"}, indent=1, default=float))


if __name__ == "__main__":
    chairs_main() if sys.argv[1:] == ["chairs"] else main()
