"""Could a better kick size replace the ring moves? The original search at several kick sizes, with other kicks too.

uv run python scripts/run_ringgraft_kicks.py run [jobs]   # 3,600 runs, resumable -> results/ringgraft/kicks.pkl
uv run python scripts/run_ringgraft_kicks.py analyse      # -> results/ringgraft/kicks.json

Design: results/ringgraft/PROTOCOL_KICKS.md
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

SEEDS = range(300, 310)
# label -> (kick, graft rate, kick size in degrees); every arm starts from the lowest of ten relaxed embeddings
ARMS = {
    "plain-30": ("gauss-corr", 0.0, 30.0),
    "plain-60": ("gauss-corr", 0.0, 60.0),
    "plain-90": ("gauss-corr", 0.0, 90.0),
    "plain-120": ("gauss-corr", 0.0, 120.0),
    "iid-60": ("gauss-iid", 0.0, 60.0),
    "iid-120": ("gauss-iid", 0.0, 120.0),
    "perlin-60": ("perlin", 0.0, 60.0),
    "graft-60": ("gauss-corr", 0.25, 60.0),
    "graft-120": ("gauss-corr", 0.25, 120.0),
}
ORIGINAL = [a for a in ARMS if a.startswith(("plain", "iid"))]
_MOLS: dict = {}


def work(job: tuple) -> dict:
    mol, label, seed = job
    info = _MOLS[mol]
    method, rate, sigma = ARMS[label]
    r = run(info["smiles"], method, seed, BUDGET, rate, True, sigma_deg=sigma, n_starts=10, strict=True, n_full=0)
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
    done = load("kicks")
    with open(OUT / "kicks.pkl", "wb") as fh:
        for r in done:
            pickle.dump(r, fh)
    have = {r["key"] for r in done}
    order = sorted(mols, key=lambda m: -mols[m]["n_heavy"])
    todo = [k for m in order for s in SEEDS for a in ARMS if (k := (m, a, s)) not in have]
    print(f"{len(done)} done, {len(todo)} to do, {jobs} workers", flush=True)
    t0 = time.time()
    with (
        ProcessPoolExecutor(jobs, initializer=_MOLS.update, initargs=(mols,)) as pool,
        open(OUT / "kicks.pkl", "ab") as fh,
    ):
        for i, f in enumerate(as_completed([pool.submit(work, j) for j in todo]), 1):
            if f.exception():
                pool.shutdown(wait=False, cancel_futures=True)
            pickle.dump(f.result(), fh)
            fh.flush()
            if i % 100 == 0:
                print(f"{i}/{len(todo)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    print("finished", flush=True)


def analyse() -> None:
    mols = puckered()
    by: dict = {}
    for r in load("kicks"):
        by.setdefault(r["key"][0], []).append(r)
    n_runs = sum(len(v) for v in by.values())
    if n_runs != len(mols) * len(SEEDS) * len(ARMS):
        sys.exit(f"only {n_runs} runs: the plan allows no analysis before completion")
    with ProcessPoolExecutor(12) as pool:
        scored = {s["molecule"]: s for s in pool.map(score, [(m, mols[m]["smiles"], rs) for m, rs in by.items()])}
    names = sorted(scored)

    def family(pairs: list[tuple[str, str]], metric: str) -> list[dict]:
        rows = [by_molecule(scored, names, a, b, metric, METRICS[metric]) for a, b in pairs]
        for r, p in zip(rows, _holm([r["p"] for r in rows]), strict=True):
            r["p_holm"] = p
        return rows

    arms = {lab: means(scored, names, lab) for lab in ARMS}
    best = max(ORIGINAL, key=lambda a: arms[a]["coverage"])
    against = [("graft-60", b) for b in ORIGINAL]
    # the best original setting of every single molecule, chosen with hindsight on the runs that are scored
    cov = {
        a: {m: np.mean([v["coverage"] for (lab, _), v in scored[m]["rows"].items() if lab == a]) for m in names}
        for a in ARMS
    }
    oracle = np.array([cov["graft-60"][m] - max(cov[a][m] for a in ORIGINAL) for m in names])
    # Perlin against its matched Gaussian without ring moves; the larger of the two standard errors is used
    perlin = by_molecule(scored, names, "perlin-60", "plain-60", "coverage", True)
    between = float(np.std(list(perlin["per_molecule"].values()), ddof=1) / np.sqrt(len(names)))
    perlin["se_between"] = between
    perlin["tost"] = tost(perlin["mean"], max(between, perlin["fixed_set"]["se"]), 0.02)
    out = {
        "n_runs": n_runs,
        "perlin": perlin,
        "best_original": best,
        "primary": family(against, "coverage"),
        "secondary": {k: family(against, k) for k in ("coverage_cpu", "min", "t_exp")},
        "kick_size": family([(b, "plain-60") for b in ORIGINAL if b != "plain-60"], "coverage"),
        "graft_120": by_molecule(scored, names, "graft-120", "graft-60", "coverage", True),
        "oracle": {"mean": float(oracle.mean()), "better": int((oracle > 0).sum()), "worse": int((oracle < 0).sum())},
        "arms": arms,
        "n_reference": {m: scored[m]["n_reference"] for m in names},
    }
    (OUT / "kicks.json").write_text(json.dumps(out, indent=1))
    for lab in ARMS:
        shown = ("coverage", "coverage_cpu", "min", "t_exp", "cpu")
        print(f"{lab:10s}", "  ".join(f"{k} {arms[lab][k]:.3f}" for k in shown))
    rows = [*out["primary"], *(r for v in out["secondary"].values() for r in v), *out["kick_size"], out["graft_120"]]
    rows.append(perlin)
    for r in rows:
        lo, hi = r["ci95"]
        print(
            f"  {r['a']} - {r['b']}  {r['metric']}: {r['mean']:+.3f} [{lo:+.3f}, {hi:+.3f}]  P {r['p']:.2g}"
            f"  Holm {r.get('p_holm', float('nan')):.2g}  {r['better']}:{r['worse']}"
        )
    print("best original setting", best, "oracle", out["oracle"], "Perlin", perlin["tost"])


if __name__ == "__main__":
    analyse() if sys.argv[1] == "analyse" else main_run(int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count())
