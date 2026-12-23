"""Analysis of the pre-specified equivalence test (results/equivalence/PREREGISTRATION.md).

uv run python scripts/analyse_equivalence.py  ->  results/equivalence/analysis.json
Refuses to run before every stage is complete, as the plan requires.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_equivalence as q  # noqa: E402
from revision_analyses import _reach, grid_targets  # noqa: E402

from perlin_mole.ablation import _holm  # noqa: E402
from perlin_mole.search import deduplicate  # noqa: E402
from perlin_mole.stats import paired_proportions, summarise, tost  # noqa: E402
from perlin_mole.validate import keeps_fixed_features  # noqa: E402

RES = q.ROOT / "results"
MARGIN_RECALL, MARGIN_STEPS = 0.02, 25.0
CONTRASTS = [  # secondary 5
    ("gauss-corr", "gauss-iid", 200),
    ("perlin-drift", "gauss-drift", 100),
    ("perlin-drift", "gauss-ar1", 100),
    ("gauss-adaptive", "gauss-corr", 100),
    ("reset", "gauss-corr", 100),
]


class Runs:
    """Per-run hit times keyed by (method, molecule, seed, ring-prepared)."""

    def __init__(self, runs: list[dict], targets: dict):
        self.first = {r["key"][1:]: np.array([np.inf if v is None else v for v in r["first"]]) for r in runs}
        self.raw = {r["key"][1:]: r for r in runs}
        self.glob = {m: t["e"] - t["e"][0] < 1e-3 for m, t in targets.items()}

    def recall(self, key: tuple, steps: float = q.BUDGET, mask: np.ndarray | None = None) -> float:
        f = self.first[key]
        return float(np.mean((f if mask is None else f[mask]) <= steps))

    def t_global(self, key: tuple) -> float:
        return float(self.first[key][self.glob[key[1]]].min())

    def strata(self, a: str, b: str, n: int, fa, fb=None, mols=q.MOLS, prepared=False) -> dict:
        fb = fb or fa
        return {
            m: np.array([fa((a, m, s, prepared)) - fb((b, m, s, prepared)) for s in range(1000, 1000 + n)])
            for m in mols
        }


def with_tost(strata: dict, margin: float, higher: bool = True) -> dict:
    r = summarise(strata, higher_is_better=higher)
    r["tost"] = tost(r["mean"], r["se"], margin)
    return r


def reachable(targets: dict, n: int, jobs: int) -> dict:
    work = [(m, s, t["e"], t["x"], t["full"]) for m, t in targets.items() for s in range(1000, 1000 + n)]
    work.sort(key=lambda j: -len(j[2]) * (4 if j[0] == "imatinib" else 1))
    with ProcessPoolExecutor(jobs) as pool:
        return {(m, s): np.array(ok) for m, s, ok in pool.map(_reach, work, chunksize=2)}


def augmented(d: Runs, targets: dict, n: int) -> dict:
    """Reference = grid minima plus every low-energy minimum the primary runs found outside the grid."""
    diff, info = {}, {}
    for m, t in targets.items():
        items = [
            (e, x, meth, s)
            for meth in ("perlin", "gauss-corr")
            for s in range(1000, 1000 + n)
            for e, x, _ in d.raw[meth, m, s, False]["extra"]
            if keeps_fixed_features(q.SMILES[m], np.asarray(x, dtype=float))
        ]
        items.sort(key=lambda i: i[0])
        per = {(meth, s): set() for meth in ("perlin", "gauss-corr") for s in range(1000, 1000 + n)}
        n_extra = 0
        if items:
            rep = deduplicate(
                np.array([i[0] for i in items]), np.stack([i[1] for i in items]).astype(float), t["rmsd"], jobs=8
            )
            n_extra = len(set(rep.tolist()))
            for k, (_, _, meth, s) in zip(rep.tolist(), items, strict=True):
                per[meth, s].add(k)
        tot = len(t["e"]) + n_extra

        def rec(meth: str, s: int, m=m, per=per, tot=tot) -> float:
            return (np.isfinite(d.first[meth, m, s, False]).sum() + len(per[meth, s])) / tot

        diff[m] = np.array([rec("perlin", s) - rec("gauss-corr", s) for s in range(1000, 1000 + n)])
        info[m] = {"grid": int(len(t["e"])), "beyond_grid": int(n_extra)}
    return {"reference": info, "contrast": with_tost(diff, MARGIN_RECALL)}


def analyse(runs: list[dict], n: int = 400, n_ring: int = 200, jobs: int = 16) -> dict:
    targets = {m: grid_targets(m) for m in q.MOLS}
    d = Runs(runs, targets)
    P, G = "perlin", "gauss-corr"
    rmst = lambda k: min(d.t_global(k), q.BUDGET)  # noqa: E731
    main = d.strata(P, G, n, d.recall)
    out = {
        "n_seeds": n,
        "primary_recall": with_tost(main, MARGIN_RECALL),
        "secondary_rmst": with_tost(d.strata(P, G, n, rmst), MARGIN_STEPS, higher=False),
        "mean_recall": {
            meth: float(
                np.mean(
                    [np.mean([d.recall(k) for k in d.first if k[0] == meth and k[1] == m and not k[3]]) for m in q.MOLS]
                )
            )
            for meth in dict.fromkeys(k[0] for k in d.first)
        },
    }
    hit = {
        x: [np.isfinite(d.t_global((x, m, s, False))) for m in q.MOLS for s in range(1000, 1000 + n)] for x in (P, G)
    }
    out["p_hit"] = paired_proportions(hit[P], hit[G])

    tm = json.loads((RES / "revision" / "timing.json").read_text())
    for name, col in (
        ("equal_time", "perlin_steps_at_gauss_time"),
        ("equal_time_exact_kernel", "perlin_steps_at_exact_gauss_time"),
    ):
        cut = {m: int(tm[m][col]) for m in q.MOLS}
        s = d.strata(P, G, n, lambda k, cut=cut: d.recall(k, cut[k[1]]), d.recall)
        out[name] = {"perlin_steps": cut, **with_tost(s, MARGIN_RECALL)}

    out["without_imatinib"] = with_tost({m: v for m, v in main.items() if m != "imatinib"}, MARGIN_RECALL)
    reach = reachable(targets, n, jobs)
    s, table = {}, {}
    for m in q.MOLS:
        r = {seed: reach[m, seed] for seed in range(1000, 1000 + n)}
        ok = [seed for seed in r if r[seed].any()]
        s[m] = np.array([d.recall((P, m, x, False), mask=r[x]) - d.recall((G, m, x, False), mask=r[x]) for x in ok])
        table[m] = {
            "mean_fraction": float(np.mean([v.mean() for v in r.values()])),
            "union": float(np.any(list(r.values()), axis=0).mean()),
            "seeds": len(ok),
        }
    out["reachable"] = {"table": table, **with_tost({m: v for m, v in s.items() if len(v) >= 20}, MARGIN_RECALL)}
    out["augmented_reference"] = augmented(d, targets, n)

    ring = d.strata(P, G, n_ring, d.recall, mols=("imatinib",), prepared=True)
    out["ring_prepared"] = {
        **with_tost(ring, MARGIN_RECALL),
        "recall": {
            x: float(np.mean([d.recall((x, "imatinib", s, True)) for s in range(1000, 1000 + n_ring)])) for x in (P, G)
        },
        "rmst": summarise(d.strata(P, G, n_ring, rmst, mols=("imatinib",), prepared=True), higher_is_better=False),
    }
    ee = {}
    for x in (P, G, "gauss-iid"):
        rr = [d.raw[k] for k in d.raw if k[0] == x and k[1] == "imatinib" and not k[3]]
        got = np.array([r["first_ee"] is not None for r in rr])
        rec = np.array([np.isfinite(d.first[r["key"][1:]]).mean() for r in rr])
        ee[x] = {
            "n": len(rr),
            "start_ee": float(np.mean([r["first_ee"] == 0 for r in rr])),
            "ever_ee": float(got.mean()),
            "recall_if_ee": float(rec[got].mean()) if got.any() else None,
            "recall_if_not": float(rec[~got].mean()) if (~got).any() else None,
        }
    out["imatinib_ring"] = ee

    sec = {}
    for metric, f, hb in (("recall", d.recall, True), ("rmst", rmst, False)):
        fam = {f"{a}|{b}": summarise(d.strata(a, b, k, f), higher_is_better=hb) for a, b, k in CONTRASTS}
        for r, ph in zip(fam.values(), _holm([r["p_wilcoxon"] for r in fam.values()]), strict=True):
            r["p_holm"] = ph
        sec[metric] = fam
    out["secondary_contrasts"] = sec
    out["unconverged"] = int(sum(r["unconverged"] for r in runs))
    assert len({r["key"] for r in runs}) == len(runs), "duplicate runs"
    out["n_runs"] = len(runs)
    return out


def main() -> None:
    runs = q.load()
    missing = set(q.jobs_list()) - {r["key"] for r in runs}
    if missing:
        sys.exit(f"{len(missing)} runs missing: the plan allows no analysis before completion")
    out = analyse(runs)
    (q.OUT / "analysis.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("primary_recall", "secondary_rmst", "p_hit")}, indent=1))


if __name__ == "__main__":
    main()
