"""End-to-end cost of a proposal, including calibration, against the relaxation it feeds (single core).

For each molecule: set-up time of each proposal (calibration draws, matrix root), time per kick, and time per
basin-hopping step outside the proposal (torsion update + MMFF94 relaxation + archive). Medians of repeats, so that
other load on a shared node affects them little. Output: results/revision/timing.json
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from perlin_mole.benchmark import KNOWN, MOLECULES, Task, _system, run_task
from perlin_mole.noise.kernel import exact_correlation, radial_table
from perlin_mole.proposals import CorrelatedGaussianProposal, build_proposal

OUT = Path(__file__).resolve().parents[1] / "results" / "revision" / "timing.json"
SIGMA, BUDGET = np.deg2rad(60.0), 500


def med(f, n):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        f()
        t.append(time.perf_counter() - a)
    return float(np.median(t))


def one(mol):
    smi = {**MOLECULES, **KNOWN}[mol]
    x = _system(smi).dof_coordinates(3)
    rng = np.random.default_rng(0)
    out = {"n_dof": len(x)}
    for m in ("perlin", "gauss-corr", "gauss-iid"):
        setup = med(lambda m=m: build_proposal(m, x, SIGMA, 4.0, seed=1), 7)
        p = build_proposal(m, x, SIGMA, 4.0, seed=1)
        out[m] = {"setup_s": setup, "kick_s": med(lambda p=p: p.sample(rng), 1500)}
    radial_table()
    out["gauss-exact-kernel"] = {
        "setup_s": med(lambda: CorrelatedGaussianProposal(exact_correlation(x, 4.0), SIGMA), 25),
        "kick_s": out["gauss-corr"]["kick_s"],
    }
    n = 40 if mol == "imatinib" else 150
    walls = [
        run_task(Task(mol, smi, "gauss-iid", s, n, 60.0, 4.0, 1.0))["wall_time"] / (n + 1) for s in range(500, 505)
    ]
    out["step_s"] = float(np.median(walls)) - out["gauss-iid"]["kick_s"]
    for m in ("perlin", "gauss-corr", "gauss-exact-kernel"):
        c = out[m]
        c["run_s"] = c["setup_s"] + BUDGET * (c["kick_s"] + out["step_s"])
    a = out["perlin"]
    # relaxations the matched Gaussian completes in the time Perlin needs for BUDGET, and the reverse
    g = out["gauss-corr"]
    out["perlin_steps_at_gauss_time"] = (g["run_s"] - a["setup_s"]) / (a["kick_s"] + out["step_s"])
    out["overhead_percent"] = 100 * (a["run_s"] / g["run_s"] - 1)
    e = out["gauss-exact-kernel"]
    out["overhead_vs_exact_percent"] = 100 * (a["run_s"] / e["run_s"] - 1)
    out["perlin_steps_at_exact_gauss_time"] = (e["run_s"] - a["setup_s"]) / (a["kick_s"] + out["step_s"])
    return mol, out


if __name__ == "__main__":
    mols = ["ala1", "decane", "tetraglyme", "ala3", "imatinib"]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 5) as pool:
        res = dict(pool.map(one, mols))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1))
    for m, r in res.items():
        print(f"{m}: step {1e3 * r['step_s']:.1f} ms, Perlin overhead {r['overhead_percent']:.1f}%")
