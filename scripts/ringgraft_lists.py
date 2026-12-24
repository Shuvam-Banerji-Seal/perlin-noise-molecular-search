"""Do the gains of the ring moves in the follow-up experiments depend on which searches define the list of minima?

Coverage is relative to the minima that the compared searches found together. The two comparisons quoted in the abstract
are scored again from the stored runs against three lists: the minima of all searches of the experiment (as published),
those of the two compared searches only, and those of the searches without ring moves only. Not part of any plan.

uv run python scripts/ringgraft_lists.py [jobs]   ->  results/ringgraft/lists.json
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from ringgraft_checks import pooled
from run_ringgraft import BUDGET, OUT, load
from run_ringgraft_starts import puckered
from scipy.stats import t, wilcoxon

# experiment -> search with ring moves, best setting of the original search
PAIRS = {"kicks": ("graft-60", "plain-90"), "pool": ("pool-90", "plain-90")}
LISTS = ("all searches", "the two compared", "without ring moves")


def one(args: tuple) -> dict:
    """Mean coverage of the two searches for one molecule, by list, at equal relaxations and at equal computing time."""
    name, smiles, runs, pair = args
    common = min(float(r["cpu"][-1]) for r in runs)  # as published: the shortest run of the experiment
    afford = {r["key"]: int(np.searchsorted(r["cpu"], common, side="right")) - 1 for r in runs}
    out: dict = {"molecule": name}
    for which in LISTS:
        if which == "the two compared":
            use = [r for r in runs if r["key"][1] in pair]
        else:
            use = runs
        _, first = pooled(use, smiles)
        if which == "without ring moves":
            origin = [not r["key"][1].startswith(("graft", "pool")) for r in use]
            first = first[:, np.isfinite(first[origin]).any(0)]
        cov: dict = {a: {"relaxations": [], "time": []} for a in pair}
        for r, f in zip(use, first, strict=True):
            if r["key"][1] in pair:
                cov[r["key"][1]]["relaxations"].append(float((f <= BUDGET).mean()))
                cov[r["key"][1]]["time"].append(float((f <= afford[r["key"]]).mean()))
        out[which] = {"n": first.shape[1], **{a: {k: float(np.mean(v)) for k, v in c.items()} for a, c in cov.items()}}
    return out


def main() -> None:
    mols, res = puckered(), {}
    for phase, pair in PAIRS.items():
        by: dict = {}
        for r in load(phase):
            by.setdefault(r["key"][0], []).append(r)
        jobs = [(m, mols[m]["smiles"], rs, pair) for m, rs in by.items()]
        with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()) as ex:
            rows = list(ex.map(one, jobs))
        res[phase] = {"pair": pair, "lists": {}}
        for which in LISTS:
            res[phase]["lists"][which] = {"minima": sum(r[which]["n"] for r in rows)}
            for k in ("relaxations", "time"):
                a, b = (np.array([r[which][x][k] for r in rows]) for x in pair)
                d = a - b
                h = t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
                res[phase]["lists"][which][k] = {
                    "graft": float(a.mean()),
                    "original": float(b.mean()),
                    "difference": float(d.mean()),
                    "ci95": [float(d.mean() - h), float(d.mean() + h)],
                    "p": float(wilcoxon(d).pvalue),
                    "better": int((d > 1e-12).sum()),
                    "worse": int((d < -1e-12).sum()),
                }
                v = res[phase]["lists"][which][k]
                print(
                    f"{phase:6s} {which:20s} {k:12s} {v['original']:.3f} -> {v['graft']:.3f}  {v['difference']:+.3f} "
                    f"[{v['ci95'][0]:+.3f}, {v['ci95'][1]:+.3f}]  P {v['p']:.2g}  {v['better']}:{v['worse']}",
                    flush=True,
                )
    (OUT / "lists.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
