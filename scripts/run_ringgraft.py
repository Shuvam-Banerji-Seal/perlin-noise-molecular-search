"""Ring grafts in torsion basin hopping: tuning on molecules used before, then one test on held-out molecules.

uv run python scripts/run_ringgraft.py dev [jobs]       # choose the graft rate (exploratory)
uv run python scripts/run_ringgraft.py confirm [jobs]   # held-out test, see results/ringgraft/PREREGISTRATION.md
uv run python scripts/run_ringgraft.py status

Resumable: every finished run is appended to results/ringgraft/<phase>.pkl.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import pickle
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from rdkit import Chem

from perlin_mole.experimental import load_structure
from perlin_mole.grafting import has_puckered_ring, run
from perlin_mole.search import SymmetryRMSD

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "ringgraft"
BUDGET, WINDOW = 300, 3.0
# label -> (kick, graft rate, kick added to grafts, fraction of grafts that keep the current torsions)
DEV_ARMS = {
    "etkdg": ("etkdg", 0.0, False, 1.0),
    "plain": ("gauss-corr", 0.0, False, 1.0),
    "graft10": ("gauss-corr", 0.10, False, 1.0),
    "graft25": ("gauss-corr", 0.25, False, 1.0),
    "graft50": ("gauss-corr", 0.50, False, 1.0),
    "graft25k": ("gauss-corr", 0.25, True, 1.0),
    "graft50k": ("gauss-corr", 0.50, True, 1.0),
    "mix25": ("gauss-corr", 0.25, False, 0.0),  # control: independent embeddings instead of grafts
    "mix50": ("gauss-corr", 0.50, False, 0.0),
    "both25k": ("gauss-corr", 0.25, True, 0.5),
    "both50k": ("gauss-corr", 0.50, True, 0.5),
}
DEV_SEEDS = range(2000, 2010)


def molecules(phase: str) -> dict:
    folder = ROOT / "data" / ("experimental" if phase == "dev" else "heldout")
    manifest = json.loads((folder / "manifest.json").read_text())
    if phase == "dev":
        manifest = {k: v for k, v in manifest.items() if has_puckered_ring(v["smiles"])}
    return {k: {**v, "xyz": load_structure(folder / v["file"], v["smiles"])} for k, v in manifest.items()}


_MOLS: dict = {}


def _init(mols: dict) -> None:
    _MOLS.update(mols)


def work(job: tuple) -> dict:
    mol, label, (method, rate, kick, keep), seed = job
    info = _MOLS[mol]
    r = run(info["smiles"], method, seed, BUDGET, rate, kick, keep)
    e = np.array([m[0] for m in r["minima"]])
    x = np.stack([m[1] for m in r["minima"]])
    step = np.array([m[2] for m in r["minima"]])
    d = SymmetryRMSD(Chem.MolFromSmiles(info["smiles"])).many(info["xyz"], x)
    low = e <= e.min() + WINDOW  # contains every minimum within WINDOW of the pooled global minimum
    return {
        "key": (mol, label, seed),
        "low": (e[low], x[low].astype(np.float32), step[low]),
        "rmsd": d.astype(np.float32),  # to experiment, for every minimum
        "energy": e.astype(np.float32),
        "step": step,
        "full": [(e, x.astype(np.float32), s) for e, x, s in r["full"]],  # goes to <phase>_full.pkl
        "best_trace": r["best_trace"],
        "cpu": r["cpu"].astype(np.float32),
        **{k: int(r[k]) for k in ("grafts", "grafts_accepted", "accepted", "rejected_stereo", "unconverged")},
    }


def load(phase: str) -> list[dict]:
    path, out = OUT / f"{phase}.pkl", []
    if path.exists():
        with open(path, "rb") as fh:
            while True:
                try:
                    out.append(pickle.load(fh))
                except (EOFError, pickle.UnpicklingError):
                    break
    return out


def plan(phase: str, mols: dict) -> list[tuple]:
    if phase == "dev":
        arms, seeds = DEV_ARMS, DEV_SEEDS
    else:
        cfg = json.loads((OUT / "confirm_config.json").read_text())
        arms, seeds = (
            {k: tuple(v) for k, v in cfg["arms"].items()},
            range(cfg["first_seed"], cfg["first_seed"] + cfg["seeds"]),
        )
    order = sorted(mols, key=lambda m: -mols[m]["n_heavy"])  # slowest first keeps the pool busy
    return [(m, lab, arm, s) for m in order for s in seeds for lab, arm in arms.items()]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    phase = sys.argv[1]
    if phase == "status":
        for p in ("dev", "confirm"):
            print(p, len(load(p)), dict(Counter(r["key"][1] for r in load(p))))
        return
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count()
    mols = molecules(phase)
    done = load(phase)
    with open(OUT / f"{phase}.pkl", "wb") as fh:  # rewrite: drops a truncated last record
        for r in done:
            pickle.dump(r, fh)
    have = {r["key"] for r in done}
    todo = [j for j in plan(phase, mols) if (j[0], j[1], j[3]) not in have]
    print(f"{phase}: {len(mols)} molecules, {len(done)} done, {len(todo)} to do, {jobs} workers", flush=True)
    t0 = time.time()
    with (
        ProcessPoolExecutor(jobs, initializer=_init, initargs=(mols,)) as pool,
        open(OUT / f"{phase}.pkl", "ab") as fh,
        open(OUT / f"{phase}_full.pkl", "ab") as full,
    ):
        for i, f in enumerate(as_completed([pool.submit(work, j) for j in todo]), 1):
            if f.exception():  # stop now; leaving the block would first wait for every queued run
                pool.shutdown(wait=False, cancel_futures=True)
            r = f.result()
            pickle.dump({"key": r["key"], "full": r.pop("full")}, full)  # first, so a finished run always has both
            full.flush()
            pickle.dump(r, fh)
            fh.flush()
            if i % 50 == 0:
                print(f"{i}/{len(todo)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
