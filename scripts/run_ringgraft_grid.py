"""Ring moves against an independent reference: recall of the grid minima of the five benchmark molecules.

uv run python scripts/run_ringgraft_grid.py run [jobs]     # 750 runs -> results/ringgraft/grid_runs.json
uv run python scripts/run_ringgraft_grid.py analyse        # -> results/ringgraft/grid.json

Design: results/ringgraft/PROTOCOL_GRID.md. The grids were built without any search method (validate.systematic_search).
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from run_equivalence import MOLS, SMILES, piperazine_state, targets
from run_ringgraft import OUT

from perlin_mole import ablation
from perlin_mole.ablation import _holm
from perlin_mole.grafting import run
from perlin_mole.stats import summarise

ARMS = {"plain": (0.0, False, 1.0), "graft": (0.25, True, 1.0), "both": (0.25, True, 0.5)}
SEEDS, BUDGET = range(100, 150), 500


def work(job: tuple) -> dict:
    mol, arm, seed = job
    r = run(SMILES[mol], "gauss-corr", seed, BUDGET, *ARMS[arm])
    first = ablation._score_run({"task": {"molecule": mol, "seed": seed}, "label": arm, "minima": r["minima"]})["first"]
    out = {"molecule": mol, "arm": arm, "seed": seed, "first": first, "cpu": float(r["cpu"][-1])}
    if mol == "imatinib":
        ee = [m[2] for m in r["minima"] if piperazine_state(m[1]) == "chair-ee"]
        out["first_ee"] = int(min(ee)) if ee else None
    return out


def main_run(jobs: int) -> None:
    todo = [(m, a, s) for m in MOLS for s in SEEDS for a in ARMS]
    with ProcessPoolExecutor(jobs, initializer=ablation._init, initargs=(targets(),)) as pool:
        rows = list(pool.map(work, todo))
    (OUT / "grid_runs.json").write_text(json.dumps(rows))
    print(len(rows), "runs")


def analyse() -> None:
    rows = json.loads((OUT / "grid_runs.json").read_text())
    by = {(r["molecule"], r["arm"], r["seed"]): r for r in rows}
    metrics = {
        "recall": (True, lambda r: float(np.mean([v is not None for v in r["first"]]))),
        "t_min": (False, lambda r: float(BUDGET if r["first"][0] is None else r["first"][0])),
        "min": (True, lambda r: float(r["first"][0] is not None)),
    }
    out: dict = {"n_runs": len(rows), "arms": {}, "tests": {}}
    for k, (higher, f) in metrics.items():
        out["arms"][k] = {a: {m: float(np.mean([f(by[m, a, s]) for s in SEEDS])) for m in MOLS} for a in ARMS}
        fam = []
        for a in ("graft", "both"):
            strata = {m: [f(by[m, a, s]) - f(by[m, "plain", s]) for s in SEEDS] for m in MOLS}
            fam.append({"a": a, "b": "plain", **summarise(strata, higher)})
        for r, p in zip(fam, _holm([r["p_wilcoxon"] for r in fam]), strict=True):
            r["p_holm"] = p
        out["tests"][k] = fam
    out["ring_reached"] = {
        a: float(np.mean([by["imatinib", a, s]["first_ee"] is not None for s in SEEDS])) for a in ARMS
    }
    out["cpu"] = {a: float(np.mean([r["cpu"] for r in rows if r["arm"] == a])) for a in ARMS}
    (OUT / "grid.json").write_text(json.dumps(out, indent=1))
    for k in metrics:
        print(k, {a: round(float(np.mean(list(v.values()))), 3) for a, v in out["arms"][k].items()})
        for r in out["tests"][k]:
            pm = {m: round(v["mean"], 3) for m, v in r["per_molecule"].items()}
            print(f"  {r['a']}: {r['mean']:+.3f} {np.round(r['ci95'], 3)}  Holm {r['p_holm']:.2g}  {pm}")
    print("ring reached", out["ring_reached"], "cpu", out["cpu"])


if __name__ == "__main__":
    analyse() if sys.argv[1] == "analyse" else main_run(int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count())
