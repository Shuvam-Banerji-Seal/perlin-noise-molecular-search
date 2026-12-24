"""Perlin against matched Gaussian kicks on the 40 new drug molecules, without ring moves, with more seeds.

uv run python scripts/run_drug_equivalence.py run [jobs]   # 3,200 runs, resumable -> results/ringgraft/drugeq.pkl
uv run python scripts/run_drug_equivalence.py analyse      # -> results/ringgraft/drugeq.json

Design: results/ringgraft/PROTOCOL_DRUGEQ.md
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
from run_ringgraft import OUT, load
from run_ringgraft_kicks import _MOLS, work
from run_ringgraft_starts import puckered

from perlin_mole.stats import tost

SEEDS = range(500, 540)
ARMS = ("plain-60", "perlin-60")  # settings of run_ringgraft_kicks.py
TOLERANCE = 0.015


def main_run(jobs: int) -> None:
    mols = puckered()
    done = load("drugeq")
    with open(OUT / "drugeq.pkl", "wb") as fh:
        for r in done:
            pickle.dump(r, fh)
    have = {r["key"] for r in done}
    order = sorted(mols, key=lambda m: -mols[m]["n_heavy"])
    todo = [k for m in order for s in SEEDS for a in ARMS if (k := (m, a, s)) not in have]
    print(f"{len(done)} done, {len(todo)} to do, {jobs} workers", flush=True)
    t0 = time.time()
    with (
        ProcessPoolExecutor(jobs, initializer=_MOLS.update, initargs=(mols,)) as ex,
        open(OUT / "drugeq.pkl", "ab") as fh,
    ):
        for i, f in enumerate(as_completed([ex.submit(work, j) for j in todo]), 1):
            if f.exception():
                ex.shutdown(wait=False, cancel_futures=True)
            pickle.dump(f.result(), fh)
            fh.flush()
            if i % 200 == 0:
                print(f"{i}/{len(todo)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    print("finished", flush=True)


def analyse() -> None:
    mols = puckered()
    by: dict = {}
    for r in load("drugeq"):
        by.setdefault(r["key"][0], []).append(r)
    n_runs = sum(len(v) for v in by.values())
    if n_runs != len(mols) * len(SEEDS) * len(ARMS):
        sys.exit(f"only {n_runs} runs: the plan allows no analysis before completion")
    with ProcessPoolExecutor(12) as ex:
        scored = {s["molecule"]: s for s in ex.map(score, [(m, mols[m]["smiles"], rs) for m, rs in by.items()])}
    names = sorted(scored)

    def one(metric: str) -> dict:
        r = by_molecule(scored, names, "perlin-60", "plain-60", metric, METRICS[metric])
        r["se_between"] = float(np.std(list(r["per_molecule"].values()), ddof=1) / np.sqrt(len(names)))
        r["se_used"] = max(r["se_between"], r["fixed_set"]["se"])
        return r

    main = one("coverage")
    main["tost"] = tost(main["mean"], main["se_used"], TOLERANCE)
    out = {
        "n_runs": n_runs,
        "seeds": len(SEEDS),
        "primary": main,
        "secondary": [one(k) for k in ("coverage_cpu", "min", "t_exp")],
        "arms": {lab: means(scored, names, lab) for lab in ARMS},
        "n_reference": {m: scored[m]["n_reference"] for m in names},
    }
    (OUT / "drugeq.json").write_text(json.dumps(out, indent=1))
    for r in [main, *out["secondary"]]:
        lo, hi = r["ci95"]
        print(
            f"  {r['a']} - {r['b']}  {r['metric']}: {r['mean']:+.4f} [{lo:+.4f}, {hi:+.4f}]  P {r['p']:.2g}"
            f"  {r['better']}:{r['worse']}  se {r['fixed_set']['se']:.4f} {r['se_between']:.4f}"
        )
    print(main["tost"], {k: (v["coverage"], v["curve"][30] - v["curve"][27]) for k, v in out["arms"].items()})


if __name__ == "__main__":
    analyse() if sys.argv[1] == "analyse" else main_run(int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count())
