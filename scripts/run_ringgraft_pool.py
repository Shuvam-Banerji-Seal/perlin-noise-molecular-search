"""Cheaper ring moves: grafts that reuse a small pool of ETKDG geometries, at equal computing time.

uv run python scripts/run_ringgraft_pool.py run [jobs]   # 2,000 runs, resumable -> results/ringgraft/pool.pkl
uv run python scripts/run_ringgraft_pool.py analyse      # -> results/ringgraft/pool.json

Design: results/ringgraft/PROTOCOL_POOL.md
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
from analyse_ringgraft import METRICS, by_molecule, means, score
from rdkit import Chem
from run_ringgraft import BUDGET, OUT, WINDOW, load
from run_ringgraft_starts import puckered

from perlin_mole.ablation import _holm
from perlin_mole.grafting import run
from perlin_mole.search import SymmetryRMSD
from perlin_mole.stats import tost

SEEDS = range(400, 410)
# label -> (graft rate, kick size in degrees, geometries in the pool; 0: a new one for every graft)
ARMS = {
    "plain-60": (0.0, 60.0, 0),
    "plain-90": (0.0, 90.0, 0),
    "graft-90": (0.25, 90.0, 0),
    "pool-60": (0.25, 60.0, 20),
    "pool-90": (0.25, 90.0, 20),
}
_MOLS: dict = {}


def work(job: tuple) -> dict:
    mol, label, seed = job
    info = _MOLS[mol]
    rate, sigma, pool = ARMS[label]
    r = run(
        info["smiles"], "gauss-corr", seed, BUDGET, rate, True, sigma_deg=sigma, n_starts=10, strict=True, n_full=0,
        pool=pool,
    )  # fmt: skip
    e = np.array([m[0] for m in r["minima"]])
    x = np.stack([m[1] for m in r["minima"]])
    step = np.array([m[2] for m in r["minima"]])
    low = e <= e.min() + WINDOW
    return {
        "key": (mol, label, seed),
        "low": (e[low], x[low].astype(np.float32), step[low]),
        "rmsd": SymmetryRMSD(Chem.MolFromSmiles(info["smiles"])).many(info["xyz"], x).astype(np.float32),
        "step": step,
        "best_trace": r["best_trace"],
        "cpu": r["cpu"].astype(np.float32),
        **{k: int(r[k]) for k in ("grafts", "grafts_accepted", "accepted", "rejected_stereo", "unconverged")},
    }


def main_run(jobs: int) -> None:
    mols = puckered()
    done = load("pool")
    with open(OUT / "pool.pkl", "wb") as fh:
        for r in done:
            pickle.dump(r, fh)
    have = {r["key"] for r in done}
    order = sorted(mols, key=lambda m: -mols[m]["n_heavy"])
    todo = [k for m in order for s in SEEDS for a in ARMS if (k := (m, a, s)) not in have]
    print(f"{len(done)} done, {len(todo)} to do, {jobs} workers", flush=True)
    t0 = time.time()
    with (
        ProcessPoolExecutor(jobs, initializer=_MOLS.update, initargs=(mols,)) as ex,
        open(OUT / "pool.pkl", "ab") as fh,
    ):
        for i, f in enumerate(as_completed([ex.submit(work, j) for j in todo]), 1):
            if f.exception():
                ex.shutdown(wait=False, cancel_futures=True)
            pickle.dump(f.result(), fh)
            fh.flush()
            if i % 100 == 0:
                print(f"{i}/{len(todo)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    print("finished", flush=True)


def analyse() -> None:
    mols = puckered()
    by: dict = {}
    for r in load("pool"):
        by.setdefault(r["key"][0], []).append(r)
    n_runs = sum(len(v) for v in by.values())
    if n_runs != len(mols) * len(SEEDS) * len(ARMS):
        sys.exit(f"only {n_runs} runs: the plan allows no analysis before completion")
    with ProcessPoolExecutor(12) as ex:
        scored = {s["molecule"]: s for s in ex.map(score, [(m, mols[m]["smiles"], rs) for m, rs in by.items()])}
    names = sorted(scored)

    def one(a: str, b: str, metric: str) -> dict:
        return by_molecule(scored, names, a, b, metric, METRICS[metric])

    secondary = [
        one("pool-60", "plain-60", "coverage_cpu"),
        one("pool-90", "plain-90", "coverage"),
        one("pool-90", "plain-90", "min_cpu"),
        one("pool-90", "plain-90", "exp_cpu"),
    ]
    for r, p in zip(secondary, _holm([r["p"] for r in secondary]), strict=True):
        r["p_holm"] = p
    same = one("pool-90", "graft-90", "coverage")
    between = float(np.std(list(same["per_molecule"].values()), ddof=1) / np.sqrt(len(names)))
    same["se_between"] = between
    same["tost"] = tost(same["mean"], max(between, same["fixed_set"]["se"]), 0.02)
    out = {
        "n_runs": n_runs,
        "primary": one("pool-90", "plain-90", "coverage_cpu"),
        "secondary": secondary,
        "pool_against_new": same,
        "grafts_new_geometries": [one("graft-90", "plain-90", k) for k in ("coverage", "coverage_cpu")],
        "arms": {lab: means(scored, names, lab) for lab in ARMS},
        "n_reference": {m: scored[m]["n_reference"] for m in names},
    }
    (OUT / "pool.json").write_text(json.dumps(out, indent=1))
    for lab in ARMS:
        shown = ("coverage", "coverage_cpu", "min", "min_cpu", "t_exp", "exp_cpu", "cpu")
        print(f"{lab:9s}", "  ".join(f"{k} {out['arms'][lab][k]:.3f}" for k in shown))
    for r in [out["primary"], *secondary, same, *out["grafts_new_geometries"]]:
        lo, hi = r["ci95"]
        print(
            f"  {r['a']} - {r['b']}  {r['metric']}: {r['mean']:+.3f} [{lo:+.3f}, {hi:+.3f}]  P {r['p']:.2g}"
            f"  Holm {r.get('p_holm', float('nan')):.2g}  {r['better']}:{r['worse']}"
        )
    print("pool against new geometries", same["tost"])


if __name__ == "__main__":
    analyse() if sys.argv[1] == "analyse" else main_run(int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count())
