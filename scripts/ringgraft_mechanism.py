"""Which minima do ring moves add when the search starts well? Not part of any plan.

uv run python scripts/ringgraft_mechanism.py [jobs]   ->  results/ringgraft/mechanism.json

The classes of ringgraft_checks.py for the runs of the experiment with better starts: every pooled low-energy minimum is
compared with the structure from which a run began its kicks (one relaxed default geometry or the lowest of ten).
It has the ring conformations and amide rotamers of that structure, or another ring conformation, or the same rings but
another amide rotamer. Torsion kicks change neither rings nor amides on purpose.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from rdkit import Chem
from ringgraft_checks import RING_TOL, coordinates, dihedral, pooled, wrap
from run_ringgraft import BUDGET, OUT, load
from run_ringgraft_starts import puckered
from scipy.stats import t, wilcoxon

from perlin_mole.benchmark import _start, _system
from perlin_mole.grafting import START_STREAM, isomer_check
from perlin_mole.search import SymmetryRMSD

ARMS = {"plain": 1, "graft": 1, "plain-10": 10, "graft-10": 10}  # number of starting geometries
CLASSES = ("same", "ring", "amide")


def beginnings(smiles: str, seed: int) -> dict[int, np.ndarray]:
    """Heavy atoms of the relaxed default geometry and of the lowest of ten, as in ``grafting.run``."""
    system, right = _system(smiles), isomer_check(smiles)
    heavy = system.heavy_idx
    xyz, e, _ = system.minimize(_start(system, seed))
    out = {1: xyz[heavy]}
    rng = np.random.default_rng([seed, START_STREAM])
    for _ in range(1, 10):
        trial, e_t, _ = system.minimize(system.embed_random(int(rng.integers(1, 2**31 - 1)), False))
        if right(trial[heavy]) and e_t < e:
            xyz, e = trial, e_t
    return out | {10: xyz[heavy]}


def one(args: tuple) -> dict:
    name, smiles, runs = args
    mol = Chem.MolFromSmiles(smiles)
    x, first = pooled(runs, smiles)
    found = first <= BUDGET
    ring_q, amide_q = coordinates(mol)
    perms = SymmetryRMSD(mol).perms
    ring_ref, amide_ref = dihedral(x[:, perms], ring_q), dihedral(x[:, perms], amide_q)
    start = {s: beginnings(smiles, s) for s in sorted({r["key"][2] for r in runs})}
    cls = {}
    for s, by in start.items():
        for n, x0 in by.items():
            ring = (wrap(ring_ref - dihedral(x0, ring_q)) < RING_TOL).all(-1)
            amide = (wrap(amide_ref - dihedral(x0, amide_q)) < 90.0).all(-1)
            same, other = (ring & amide).any(1), ~ring.any(1)
            cls[s, n] = {"same": same, "ring": other, "amide": ~same & ~other}
    res: dict = {a: {c: {"share": [], "coverage": [], "missed": []} for c in CLASSES} for a in ARMS}
    for r, f in zip(runs, found, strict=True):
        a, s = r["key"][1:]
        if a not in ARMS:
            continue
        for c in CLASSES:
            m = cls[s, ARMS[a]][c]
            res[a][c]["share"].append(float(m.mean()))
            res[a][c]["missed"].append(float((m & ~f).mean()))  # as a fraction of all minima
            if m.any():
                res[a][c]["coverage"].append(float(f[m].mean()))
    return {
        "molecule": name,
        "arms": {
            a: {
                c: {k: (float(np.mean(v)) if v else None) for k, v in d.items()} for c, d in by.items()
            }
            for a, by in res.items()
        },
    }  # fmt: skip


def main() -> None:
    mols = puckered()
    by: dict = {}
    for r in load("starts"):
        by.setdefault(r["key"][0], []).append(r)
    jobs = [(m, mols[m]["smiles"], rs) for m, rs in sorted(by.items(), key=lambda v: -mols[v[0]]["n_heavy"])]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()) as pool:
        rows = list(pool.map(one, jobs))
    out: dict = {"per_molecule": {r["molecule"]: r["arms"] for r in rows}, "summary": {}}
    for n, (p, g) in {1: ("plain", "graft"), 10: ("plain-10", "graft-10")}.items():
        for c in CLASSES:
            pair = [(r["arms"][p][c]["coverage"], r["arms"][g][c]["coverage"]) for r in rows]
            pair = np.array([v for v in pair if None not in v])
            d = pair[:, 1] - pair[:, 0]
            h = t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
            out["summary"][f"{c}|{n}"] = {
                "molecules": len(d),
                "share": float(np.mean([r["arms"][p][c]["share"] for r in rows])),
                "plain": float(pair[:, 0].mean()),
                "graft": float(pair[:, 1].mean()),
                "difference": float(d.mean()),
                "ci95": [float(d.mean() - h), float(d.mean() + h)],
                "p": float(wilcoxon(d).pvalue),
                "missed_plain": float(np.mean([r["arms"][p][c]["missed"] for r in rows])),
                "missed_graft": float(np.mean([r["arms"][g][c]["missed"] for r in rows])),
            }
    (OUT / "mechanism.json").write_text(json.dumps(out, indent=1))
    for k, v in out["summary"].items():
        print(
            k,
            {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items() if a != "ci95"},
            np.round(v["ci95"], 3),
        )


if __name__ == "__main__":
    main()
