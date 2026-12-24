"""Do ring moves still help when the search starts well? Best-of-ten starts and small-ring torsion terms.

uv run python scripts/run_ringgraft_starts.py run [jobs]   # 2,800 runs, resumable -> results/ringgraft/starts.pkl
uv run python scripts/run_ringgraft_starts.py analyse      # -> results/ringgraft/starts.json

Design: results/ringgraft/PROTOCOL_STARTS.md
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
from run_ringgraft import BUDGET, OUT, WINDOW, load, molecules

from perlin_mole.ablation import _holm
from perlin_mole.grafting import run
from perlin_mole.search import SymmetryRMSD

SEEDS = range(200, 210)
# label -> (kick, graft rate, relaxed embeddings to choose the start from, small-ring torsion terms in ETKDG)
ARMS = {
    "plain": ("gauss-corr", 0.0, 1, False),
    "graft": ("gauss-corr", 0.25, 1, False),
    "plain-10": ("gauss-corr", 0.0, 10, False),
    "graft-10": ("gauss-corr", 0.25, 10, False),
    "plain-10sr": ("gauss-corr", 0.0, 10, True),
    "graft-10sr": ("gauss-corr", 0.25, 10, True),
    "etkdg-sr": ("etkdg", 0.0, 1, True),
}
_MOLS: dict = {}


def work(job: tuple) -> dict:
    mol, label, seed = job
    info = _MOLS[mol]
    method, rate, n_starts, small = ARMS[label]
    r = run(
        info["smiles"],
        method,
        seed,
        BUDGET,
        rate,
        True,
        1.0,
        n_starts=n_starts,
        small_rings=small,
        strict=True,
        n_full=0,
    )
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


def puckered() -> dict:
    return {k: v for k, v in molecules("confirm").items() if v["puckered"]}


def main_run(jobs: int) -> None:
    mols = puckered()
    done = load("starts")
    with open(OUT / "starts.pkl", "wb") as fh:
        for r in done:
            pickle.dump(r, fh)
    have = {r["key"] for r in done}
    order = sorted(mols, key=lambda m: -mols[m]["n_heavy"])
    todo = [k for m in order for s in SEEDS for a in ARMS if (k := (m, a, s)) not in have]
    print(f"{len(done)} done, {len(todo)} to do, {jobs} workers", flush=True)
    t0 = time.time()
    with (
        ProcessPoolExecutor(jobs, initializer=_MOLS.update, initargs=(mols,)) as pool,
        open(OUT / "starts.pkl", "ab") as fh,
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
    for r in load("starts"):
        by.setdefault(r["key"][0], []).append(r)
    with ProcessPoolExecutor(12) as pool:
        scored = {s["molecule"]: s for s in pool.map(score, [(m, mols[m]["smiles"], rs) for m, rs in by.items()])}
    names = sorted(scored)

    def contrast(a: str, b: str, metric: str) -> dict:
        return by_molecule(scored, names, a, b, metric, METRICS[metric])

    def family(rows: list[dict]) -> list[dict]:
        for r, p in zip(rows, _holm([r["p"] for r in rows]), strict=True):
            r["p_holm"] = p
        return rows

    pairs = [("graft", "plain"), ("graft-10", "plain-10"), ("graft-10sr", "plain-10sr")]
    a = [contrast(x, y, "coverage") for x, y in pairs]
    first, tens, tens_sr = (np.array(list(r["per_molecule"].values())) for r in a)
    out = {
        "n_runs": sum(len(v) for v in by.values()),
        "primary": family(a),
        "secondary": family([contrast(x, y, k) for k in ("t_exp", "min", "coverage_cpu") for x, y in pairs]),
        "starts": family([contrast(x, "plain", k) for x in ("plain-10", "plain-10sr") for k in ("coverage", "t_exp")]),
        "etkdg": [contrast(x, "etkdg-sr", k) for x in ("plain-10sr", "graft-10sr") for k in ("coverage", "t_exp")],
        "share_left": {"10": float(tens.mean() / first.mean()), "10sr": float(tens_sr.mean() / first.mean())},
        "arms": {lab: means(scored, names, lab) for lab in ARMS},
        "n_reference": {m: scored[m]["n_reference"] for m in names},
    }
    (OUT / "starts.json").write_text(json.dumps(out, indent=1))
    for lab in ARMS:
        v = out["arms"][lab]
        print(
            f"{lab:11s}",
            "  ".join(f"{k} {v[k]:.3f}" for k in ("coverage", "coverage_cpu", "min", "t_exp", "exp", "cpu")),
        )
    for title in ("primary", "secondary", "starts", "etkdg"):
        print(title)
        for r in out[title]:
            lo, hi = r["ci95"]
            holm = f"Holm {r['p_holm']:.2g}" if "p_holm" in r else ""
            print(
                f"  {r['a']} - {r['b']}  {r['metric']}: {r['mean']:+.3f} [{lo:+.3f}, {hi:+.3f}]"
                f"  P {r['p']:.2g} {holm}  {r['better']}:{r['worse']}"
            )
    print(out["share_left"])


if __name__ == "__main__":
    analyse() if sys.argv[1] == "analyse" else main_run(int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count())
