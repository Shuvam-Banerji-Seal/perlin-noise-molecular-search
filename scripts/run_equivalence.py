"""Pre-specified equivalence test on fresh seeds (see results/equivalence/PREREGISTRATION.md).

uv run python scripts/run_equivalence.py run [jobs]      # resumable: every finished run is appended to runs.pkl
uv run python scripts/run_equivalence.py status
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")  # one BLAS thread per worker process; set before numpy is imported

import pickle
import sys
import time
import zlib
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from perlin_mole import ablation
from perlin_mole.benchmark import KNOWN, MOLECULES, Task, _system, run_task
from perlin_mole.proposals import build_proposal
from perlin_mole.search import ConformerArchive, SymmetryRMSD, basin_hopping
from perlin_mole.validate import _dihedral, reference_targets

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "equivalence"
SMILES = {**MOLECULES, **KNOWN}
MOLS = ("imatinib", "ala3", "tetraglyme", "decane", "ala1")  # slowest first keeps the pool busy
BUDGET, SIGMA, LENGTH, KT, WINDOW = 500, 60.0, 4.0, 1.0, 3.0
STAGES = [
    (1, ("perlin", "gauss-corr"), 400, MOLS, False),
    (2, ("gauss-iid",), 200, MOLS, False),
    (3, ("perlin-drift", "gauss-drift", "gauss-ar1"), 100, MOLS, False),
    (4, ("gauss-adaptive", "reset"), 100, MOLS, False),
    (5, ("perlin", "gauss-corr"), 200, ("imatinib",), True),
]


def targets() -> dict:
    out = {}
    for mol in MOLS:
        g = np.load(ROOT / "results" / "validation" / f"{mol}_systematic.npz")
        low, _, _ = reference_targets(g["energies"], g["heavy"], SMILES[mol], WINDOW)
        out[mol] = {
            "e": g["energies"][low],
            "x": g["heavy"][low],
            "rmsd": SymmetryRMSD(_system(SMILES[mol]).heavy_mol()),
            "window": WINDOW,
        }
    return out


def piperazine_state(heavy_xyz: np.ndarray) -> str:
    """'chair-ee' etc. for imatinib: ring shape and axial/equatorial substituents (N-aryl-CH2 side first)."""
    c1, n1, c2, c3, n2, c4, c5, c6 = 12, 13, 14, 15, 16, 17, 18, 19  # heavy-atom indices in the imatinib SMILES
    d1 = abs(_dihedral(*heavy_xyz[[c1, n1, c2, c3]]))
    d2 = abs(_dihedral(*heavy_xyz[[c4, n2, c3, c2]]))
    ring = (n1, c2, c3, n2, c5, c6)
    t = [_dihedral(*heavy_xyz[[ring[(i + j) % 6] for j in range(4)]]) for i in range(6)]
    chair = all(35 < abs(v) < 75 for v in t) and all(t[i] * t[(i + 1) % 6] < 0 for i in range(6))
    return ("chair" if chair else "boat") + "-" + ("e" if d1 > 120 else "a") + ("e" if d2 > 120 else "a")


def ring_prepared_run(method: str, seed: int) -> dict:
    """run_task with a start whose relaxed piperazine is a diequatorial chair; everything else unchanged."""
    system = _system(SMILES["imatinib"])
    for k in range(10_000):
        xyz, _, conv = system.minimize(system.embed_random(1_000_000 * (seed + 1) + k))
        if conv and piperazine_state(xyz[system.heavy_idx]) == "chair-ee":
            break
    else:
        raise RuntimeError("no diequatorial start")
    prop = build_proposal(method, system.dof_coordinates(3), np.deg2rad(SIGMA), LENGTH, seed=seed, n_steps=BUDGET)
    rng = np.random.default_rng([seed, zlib.crc32(method.encode())])
    res = basin_hopping(system, prop, BUDGET, KT, rng, xyz, ConformerArchive(SymmetryRMSD(system.heavy_mol())))
    task = Task("imatinib", SMILES["imatinib"], method, seed, BUDGET, SIGMA, LENGTH, KT)
    return {
        "task": task.__dict__,
        "label": task.label,
        "minima": [(m.energy, m.heavy_xyz, m.step) for m in res.minima],
        "acceptance": res.acceptance,
        "unconverged": res.unconverged,
        "wall_time": res.wall_time,
    }


def work(job: tuple) -> dict:
    stage, method, mol, seed, prepared = job
    if prepared:
        r = ring_prepared_run(method, seed)
    else:
        r = run_task(Task(mol, SMILES[mol], method, seed, BUDGET, SIGMA, LENGTH, KT))
    first = ablation._score_run(r)["first"]
    t = ablation._CTX[mol]
    te, tx, rmsd = t["e"], t["x"], t["rmsd"]
    extra = []  # low-energy minima of the run that the grid does not contain (completeness of the reference)
    for e, x, step in r["minima"]:
        if e > te[0] + WINDOW:
            continue
        cand = np.flatnonzero(np.abs(te - e) < ablation.E_TOL)
        if not (cand.size and (rmsd.many(x, tx[cand]) < ablation.RMSD_TOL).any()):
            extra.append((float(e), np.asarray(x, dtype=np.float32), int(step)))
    out = {
        "key": job,
        "first": first,
        "extra": extra,
        "n_minima": len(r["minima"]),
        "best_e": float(min(m[0] for m in r["minima"])),
        "acceptance": r["acceptance"],
        "unconverged": r["unconverged"],
        "wall_time": r["wall_time"],
    }
    if mol == "imatinib":
        ee = [m[2] for m in r["minima"] if piperazine_state(m[1]) == "chair-ee"]
        out["first_ee"] = int(min(ee)) if ee else None
    return out


def jobs_list() -> list[tuple]:
    return [
        (st, m, mol, seed, prep)
        for st, methods, n, mols, prep in STAGES
        for mol in mols
        for seed in range(1000, 1000 + n)
        for m in methods
    ]


def load() -> list[dict]:
    path, out = OUT / "runs.pkl", []
    if path.exists():
        with open(path, "rb") as fh:
            while True:
                try:
                    out.append(pickle.load(fh))
                except EOFError:
                    break
                except pickle.UnpicklingError:  # truncated last record after a kill
                    break
    return out


def main() -> None:
    done = load()
    if sys.argv[1:2] == ["status"]:
        c = Counter(r["key"][0] for r in done)
        for st, methods, n, mols, _ in STAGES:
            print(f"stage {st}: {c[st]}/{len(methods) * n * len(mols)}")
        return
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count()
    with open(OUT / "runs.pkl", "wb") as fh:  # rewrite: drops a truncated last record
        for r in done:
            pickle.dump(r, fh)
    have = {r["key"] for r in done}
    todo = [j for j in jobs_list() if j not in have]
    print(f"{len(done)} done, {len(todo)} to do, {jobs} workers", flush=True)
    t0 = time.time()
    with (
        ProcessPoolExecutor(jobs, initializer=ablation._init, initargs=(targets(),)) as pool,
        open(OUT / "runs.pkl", "ab") as fh,
    ):
        futs = [pool.submit(work, j) for j in todo]
        for i, f in enumerate(as_completed(futs), 1):
            pickle.dump(f.result(), fh)
            fh.flush()
            if i % 200 == 0:
                print(f"{i}/{len(todo)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
