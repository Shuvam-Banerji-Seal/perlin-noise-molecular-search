"""Score the ring-graft runs: coverage of the pooled low-energy minima, time to experiment, global minimum, CPU time.

uv run python scripts/analyse_ringgraft.py dev|confirm   ->  results/ringgraft/<phase>.json
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from rdkit import Chem
from run_ringgraft import BUDGET, OUT, WINDOW, load, molecules
from scipy.stats import mannwhitneyu, t, ttest_ind, wilcoxon

from perlin_mole.ablation import _holm
from perlin_mole.search import SymmetryRMSD, deduplicate
from perlin_mole.stats import paired_proportions, summarise, tost

E_HIT = 0.1  # kcal/mol: a run has the global minimum if it is this close to the pooled one


def score(args: tuple) -> dict:
    """Per-run metrics of one molecule. The reference is the union of the low-energy minima of all its runs."""
    mol, smiles, runs = args
    e = np.concatenate([r["low"][0] for r in runs])
    x = np.concatenate([r["low"][1] for r in runs]).astype(float)
    step = np.concatenate([r["low"][2] for r in runs])
    who = np.repeat(np.arange(len(runs)), [len(r["low"][0]) for r in runs])
    keep = np.flatnonzero(e <= e.min() + WINDOW)
    keep = keep[np.argsort(e[keep], kind="stable")]
    e, x, step, who = e[keep], x[keep], step[keep], who[keep]
    rep = deduplicate(e, x, SymmetryRMSD(Chem.MolFromSmiles(smiles)))
    ref = np.flatnonzero(rep == np.arange(len(rep)))
    column = {int(k): i for i, k in enumerate(ref)}
    first = np.full((len(runs), len(ref)), np.inf)
    for i in range(len(rep)):
        c = column[int(rep[i])]
        first[who[i], c] = min(first[who[i], c], step[i])
    # hostile reference: only minima that the original search or ETKDG found, so nothing is credited to the new moves
    old = np.isfinite(first[[r["key"][1] in ("plain", "etkdg") for r in runs]]).any(axis=0)
    # CPU budget shared by all arms of a molecule: the shortest total over its runs
    common = min(float(r["cpu"][-1]) for r in runs)
    rows = {}
    for r, f in zip(runs, first, strict=True):
        near = r["step"][r["rmsd"] <= 1.0]
        hit = np.flatnonzero(r["best_trace"] <= e[0] + E_HIT)
        t_exp = int(near.min()) if near.size else BUDGET + 1
        t_min = int(hit[0]) if hit.size else BUDGET + 1
        afford = int(np.searchsorted(r["cpu"], common, side="right")) - 1  # last step finished within that CPU time
        rows[r["key"][1:]] = {
            "coverage": float((f <= BUDGET).mean()),
            "coverage_cpu": float((f <= afford).mean()),
            "coverage_old": float((f[old] <= BUDGET).mean()) if old.any() else 0.0,
            "curve": [float((f <= s).mean()) for s in range(0, BUDGET + 1, 10)],
            "t_exp": min(t_exp, BUDGET),
            "exp": t_exp <= BUDGET,
            "exp_cpu": t_exp <= afford,
            "t_min": min(t_min, BUDGET),
            "min": t_min <= BUDGET,
            "min_cpu": t_min <= afford,
            "rmsd": float(r["rmsd"].min()),
            "gap": float(max(r["best_trace"][-1] - e[0], 0.0)),
            "cpu": float(r["cpu"][-1]),
            **{k: r[k] for k in ("grafts", "grafts_accepted", "accepted", "rejected_stereo", "unconverged")},
        }
    return {"molecule": mol, "n_reference": len(ref), "rows": rows}


def contrast(scored: dict, mols: list[str], a: str, b: str, metric: str, higher: bool) -> dict:
    strata = {}
    for m in mols:
        rows = scored[m]["rows"]
        seeds = sorted({s for lab, s in rows if lab == a} & {s for lab, s in rows if lab == b})
        strata[m] = [float(rows[a, s][metric]) - float(rows[b, s][metric]) for s in seeds]
    out = summarise(strata, higher)
    if metric in ("exp", "min", "exp_cpu", "min_cpu"):
        pairs = [(k, s) for k in mols for lab, s in scored[k]["rows"] if lab == a and (b, s) in scored[k]["rows"]]
        out["proportions"] = paired_proportions(
            np.array([scored[k]["rows"][a, s][metric] for k, s in pairs]),
            np.array([scored[k]["rows"][b, s][metric] for k, s in pairs]),
        )
    return out


METRICS = {
    "coverage": True,
    "coverage_cpu": True,
    "coverage_old": True,
    "t_exp": False,
    "exp": True,
    "exp_cpu": True,
    "t_min": False,
    "min": True,
    "min_cpu": True,
    "rmsd": False,
}


def score_all(phase: str) -> tuple[dict, dict]:
    mols = molecules(phase)
    by: dict = {}
    for r in load(phase):
        by.setdefault(r["key"][0], []).append(r)
    jobs = [(m, mols[m]["smiles"], rs) for m, rs in by.items()]
    with ProcessPoolExecutor(12) as pool:
        scored = {s["molecule"]: s for s in pool.map(score, jobs)}
    return mols, scored


def means(scored: dict, mols: list[str], label: str) -> dict:
    out = {}
    for k in (*METRICS, "gap", "cpu", "grafts", "grafts_accepted", "accepted", "rejected_stereo", "unconverged"):
        out[k] = float(
            np.mean([np.mean([v[k] for (lab, _), v in scored[m]["rows"].items() if lab == label]) for m in mols])
        )
    curves = [np.mean([v["curve"] for (lab, _), v in scored[m]["rows"].items() if lab == label], axis=0) for m in mols]
    out["curve"] = np.mean(curves, axis=0).tolist()
    return out


def dev() -> None:
    _, scored = score_all("dev")
    names = sorted(scored)
    labels = list(dict.fromkeys(lab for m in names for lab, _ in scored[m]["rows"]))
    out = {
        "n_reference": {m: scored[m]["n_reference"] for m in names},
        "arms": {lab: means(scored, names, lab) for lab in labels},
        "contrasts": {
            f"{lab}|{b}": {k: contrast(scored, names, lab, b, k, hi) for k, hi in METRICS.items()}
            for lab in labels
            for b in ("plain", "etkdg")
            if lab != b
        },
    }
    (OUT / "dev.json").write_text(json.dumps(out, indent=1))
    for lab in labels:
        print(f"{lab:9s}", "  ".join(f"{k} {out['arms'][lab][k]:.3f}" for k in (*METRICS, "gap", "cpu")))


def by_molecule(scored: dict, mols: list[str], a: str, b: str, metric: str, higher: bool) -> dict:
    """Paired test with the molecule as the unit: one mean difference per molecule, t interval, Wilcoxon test."""
    out = contrast(scored, mols, a, b, metric, higher)
    d = np.array([out["per_molecule"][m]["mean"] for m in mols])
    half = t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
    sign = 1 if higher else -1
    return {
        "a": a,
        "b": b,
        "metric": metric,
        "n_molecules": len(d),
        "mean": float(d.mean()),
        "ci95": [float(d.mean() - half), float(d.mean() + half)],
        "p": float(wilcoxon(d).pvalue) if (np.abs(d) > 1e-12).sum() >= 5 else 1.0,
        "better": int((sign * d > 1e-12).sum()),
        "worse": int((sign * d < -1e-12).sum()),
        "fixed_set": {k: out[k] for k in ("mean", "se", "ci95", "ci90", "p_wilcoxon", "p_mean") if k in out},
        "per_molecule": {m: float(v) for m, v in zip(mols, d, strict=True)},
        **({"proportions": out["proportions"]} if "proportions" in out else {}),
    }


def confirm() -> None:
    """The analysis of results/ringgraft/PREREGISTRATION.md, in its order."""
    mols, scored = score_all("confirm")
    puck = sorted(m for m in scored if mols[m]["puckered"])
    flat = sorted(m for m in scored if not mols[m]["puckered"])
    labels = list(dict.fromkeys(lab for m in puck for lab, _ in scored[m]["rows"]))
    main = ("coverage", "t_exp")

    tests = (("graft", "coverage"), ("mix", "t_exp"), ("both", "coverage"), ("both", "t_exp"))
    primary = [by_molecule(scored, puck, x, "plain", k, METRICS[k]) for x, k in tests]
    for r, p in zip(primary, _holm([r["p"] for r in primary]), strict=True):
        r["p_holm"] = p
        r["confirmed"] = bool(p < 0.05 and (r["mean"] > 0) == METRICS[r["metric"]])

    # does ring sampling explain ETKDG's lead on experimental structures? (claimed post hoc in the first manuscript)
    rings = [
        by_molecule(scored, puck, x, y, "t_exp", False)
        for x, y in (("plain", "etkdg"), ("graft", "plain"), ("graft", "etkdg"))
    ]

    secondary = [by_molecule(scored, puck, "both", "etkdg", k, METRICS[k]) for k in main]
    secondary += [by_molecule(scored, puck, "graft", b, "coverage", True) for b in ("etkdg", "mix")]
    secondary += [by_molecule(scored, puck, x, "plain", "min", True) for x in ("graft", "both")]
    secondary += [
        by_molecule(scored, puck, x, "plain", k, True)
        for x in ("graft", "both")
        for k in ("coverage_cpu", "coverage_old")
    ]
    for r, p in zip(secondary, _holm([r["p"] for r in secondary]), strict=True):
        r["p_holm"] = p

    # negative control: molecules without a puckered ring, and the difference between the two sets
    control = []
    for x, k in tests:
        f = by_molecule(scored, flat, x, "plain", k, METRICS[k])
        u = np.array(list(next(r for r in primary if (r["a"], r["metric"]) == (x, k))["per_molecule"].values()))
        v = np.array(list(f["per_molecule"].values()))
        w = ttest_ind(u, v, equal_var=False)
        f["interaction"] = {
            "mean": float(u.mean() - v.mean()),
            "ci95": [float(c) for c in w.confidence_interval(0.95)],
            "p_welch": float(w.pvalue),
            "p_mannwhitney": float(mannwhitneyu(u, v).pvalue),
        }
        control.append(f)

    # Perlin against its matched Gaussian once rings are searched: equivalence margin of the earlier test
    perlin = by_molecule(scored, puck, "graft-perlin", "graft", "coverage", True)
    perlin["tost"] = tost(perlin["mean"], perlin["fixed_set"]["se"], 0.02)
    every = {
        f"{a}|{b}|{name}": {k: by_molecule(scored, group, a, b, k, hi) for k, hi in METRICS.items()}
        for name, group in (("puckered", puck), ("flat", flat))
        for a in labels
        for b in labels
        if a != b
    }
    out = {
        "n_runs": sum(len(scored[m]["rows"]) for m in scored),
        "puckered": puck,
        "flat": flat,
        "n_reference": {m: scored[m]["n_reference"] for m in scored},
        "primary": primary,
        "rings_and_experiment": rings,
        "secondary": secondary,
        "negative_control": control,
        "perlin": perlin,
        "arms": {
            name: {lab: means(scored, g, lab) for lab in labels} for name, g in (("puckered", puck), ("flat", flat))
        },
        "all_contrasts": every,
    }
    (OUT / "confirm.json").write_text(json.dumps(out, indent=1))
    for title, rows in (
        ("PRIMARY", primary),
        ("RINGS AND EXPERIMENT", rings),
        ("SECONDARY", secondary),
        ("NEGATIVE CONTROL", control),
        ("PERLIN", [perlin]),
    ):
        print(title)
        for r in rows:
            extra = {k: r[k] for k in ("p_holm", "confirmed", "interaction", "tost") if k in r}
            lo, hi = r["ci95"]
            head = f"  {r['a']} - {r['b']}  {r['metric']}: {r['mean']:+.3f} [{lo:+.3f}, {hi:+.3f}]"
            print(f"{head}  P {r['p']:.2g}  {r['better']}:{r['worse']}  {extra}")


if __name__ == "__main__":
    dev() if sys.argv[1] == "dev" else confirm()
