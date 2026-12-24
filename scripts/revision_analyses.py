"""Analyses added for the JCIM revision, all from saved runs (no new searches).

  covariance     residual mismatch of the matched Gaussian on draws independent of the calibration
  temporal       lagged autocorrelation of the drifting proposals
  lj38           paired (McNemar) analysis of the LJ38 tests
  contrasts      Perlin minus matched Gaussian in every suite: intervals, bounds, detectable effects, tests
  accessibility  which reference minima a run's start can reach by torsion moves alone, and recall on those
  baselines      Perlin minus independent kicks and minus resets on the small chiral molecules, on reachable minima
  ringflips      imatinib runs of the equivalence test that reach the diequatorial piperazine chair, paired (post hoc)
  budget         recall gained by the last 10% of the budget on the ablation seeds (reason for the margin)
  memory         gauss-drift minus gauss-ar1 in the equivalence run: two Gaussians that differ in memory (post hoc)
  rings          ETKDG against basin hopping on molecules with and without a puckered ring
  mirror         enantiomer grids: fraction of one list whose mirror image is in the other, in both directions

uv run python scripts/revision_analyses.py [part ...]   ->  results/revision/<part>.json
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import pickle
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from rdkit import Chem

from perlin_mole import ablation, benchmark
from perlin_mole.benchmark import KNOWN, MOLECULES, _start, _system
from perlin_mole.isomers import (
    CONSTITUTIONAL,
    DIASTEREOMERS,
    ENANTIOMERS,
    atom_order_map,
    cip_labels,
    mirror_match,
    mirror_smiles,
)
from perlin_mole.noise.kernel import exact_correlation
from perlin_mole.proposals import build_proposal
from perlin_mole.search import SymmetryRMSD
from perlin_mole.stats import paired_proportions, summarise
from perlin_mole.validate import reference_targets

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = RES / "revision"
JOBS = int(os.environ.get("JOBS", os.cpu_count() or 1))
P, G = "perlin(L=4)", "gauss-corr(L=4)"
CORE = ("ala1", "decane", "tetraglyme", "ala3", "imatinib")

SMILES = {**MOLECULES, **KNOWN, **DIASTEREOMERS, **CONSTITUTIONAL}
for _n, _s in ENANTIOMERS.items():
    for _smi in (_s, mirror_smiles(_s)):
        SMILES[f"{_n}-{''.join(cip_labels(_smi).values())}"] = _smi
benchmark.KNOWN.update({k: v for k, v in SMILES.items() if k not in MOLECULES})


def load(p: Path):
    return json.loads(p.read_text())


# ------------------------------------------------------------------------------------------ covariance matching
def _cov(args: tuple) -> dict:
    mol, length, seed = args
    x = _system(SMILES[mol]).dof_coordinates(3)
    n = 50_000
    p = build_proposal("perlin", x, 1.0, length, seed=seed)
    g = build_proposal("gauss-corr", x, 1.0, length, seed=seed)
    k = len(x)
    iu = np.triu_indices(k, 1)
    a = p._raw(np.random.default_rng([seed, 991]), n) / p._scale  # independent of the 8,192 calibration draws
    b = np.random.default_rng([seed, 992]).standard_normal((n, k)) @ g._root.T
    ca, cb, exact = np.corrcoef(a, rowvar=False), np.corrcoef(b, rowvar=False), exact_correlation(x, length)
    return {
        "molecule": mol,
        "L": length,
        "seed": seed,
        "sd_perlin": a.std(axis=0).tolist(),
        "sd_gauss": b.std(axis=0).tolist(),
        "dcorr": (ca - g.corr)[iu].tolist(),  # fresh Perlin draws minus the matrix the Gaussian uses
        "dcorr_sampled": (ca - cb)[iu].tolist(),  # both sides sampled
        "dcorr_exact": (g.corr - exact)[iu].tolist(),  # calibration minus the exact ensemble kernel
        "kurt_perlin": float(np.mean(a**4) / np.mean(a**2) ** 2 - 3),
    }


def covariance() -> dict:
    jobs = [(m, float(length), s) for m in CORE for length in (2, 4, 8) for s in range(10)]
    with ProcessPoolExecutor(JOBS) as pool:
        rows = list(pool.map(_cov, jobs))
    out = {"n_independent": 50_000, "n_calibration": 8192, "n_fields": 10, "rows": []}
    for length in (2.0, 4.0, 8.0):
        rr = [r for r in rows if r["L"] == length]
        v = {
            k: np.concatenate([r[k] for r in rr])
            for k in ("sd_perlin", "sd_gauss", "dcorr", "dcorr_sampled", "dcorr_exact")
        }
        out["rows"].append(
            {
                "L": length,
                "sd_ratio_rms": float(np.sqrt(np.mean((v["sd_perlin"] / v["sd_gauss"] - 1) ** 2))),
                "sd_ratio_max": float(np.abs(v["sd_perlin"] / v["sd_gauss"] - 1).max()),
                "dcorr_rms": float(np.sqrt(np.mean(v["dcorr"] ** 2))),
                "dcorr_max": float(np.abs(v["dcorr"]).max()),
                "dcorr_bias": float(v["dcorr"].mean()),
                "dcorr_exact_rms": float(np.sqrt(np.mean(v["dcorr_exact"] ** 2))),
                "dcorr_exact_max": float(np.abs(v["dcorr_exact"]).max()),
                "n_pairs": int(len(v["dcorr"])),
            }
        )
    return out


# --------------------------------------------------------------------------------------------- temporal matching
def _drift(args: tuple) -> dict:
    method, seed = args
    x = _system(SMILES["tetraglyme"]).dof_coordinates(3)
    p = build_proposal(method, x, 1.0, 4.0, seed=seed, n_steps=300)
    rng = np.random.default_rng([seed, 77])
    k = np.array([p.sample(rng) for _ in range(300)])
    lags = (1, 2, 4, 8, 16, 32)
    return {
        "method": method,
        "num": [float((k[: 300 - h] * k[h:]).mean()) for h in lags],
        "den": float((k**2).mean()),
        "cross": [k[: 300 - h].T @ k[h:] / (300 - h) for h in (0, *lags)],  # every torsion pair at every lag
    }


def temporal() -> dict:
    jobs = [(m, s) for m in ("perlin-drift", "gauss-ar1", "gauss-drift") for s in range(200)]
    with ProcessPoolExecutor(JOBS) as pool:
        rows = list(pool.map(_drift, jobs, chunksize=4))
    out = {"lags": [1, 2, 4, 8, 16, 32], "chains": 200, "steps": 300, "molecule": "tetraglyme"}
    for m in ("perlin-drift", "gauss-ar1", "gauss-drift"):
        num = np.array([r["num"] for r in rows if r["method"] == m])
        den = np.array([r["den"] for r in rows if r["method"] == m])
        rng = np.random.default_rng(0)
        idx = rng.integers(0, len(den), size=(2000, len(den)))
        out[m] = {
            "autocorr": (num.mean(0) / den.mean()).tolist(),
            "se": (num[idx].mean(1) / den[idx].mean(1)[:, None]).std(0).tolist(),
        }
    x = {
        m: np.array([r["cross"] for r in rows if r["method"] == m])
        for m in ("perlin-drift", "gauss-ar1", "gauss-drift")
    }
    rms = lambda a, b: float(np.sqrt(np.mean((a.mean(0) - b.mean(0)) ** 2)))  # noqa: E731
    p = x["perlin-drift"]
    out["cross_covariance_rms"] = {  # unit-variance kicks; 7 lags x all torsion pairs
        "gauss-drift": rms(p, x["gauss-drift"]),
        "gauss-ar1": rms(p, x["gauss-ar1"]),
        "expected_from_sampling": float(
            np.sqrt(np.mean(p.var(0, ddof=1) / len(p) + x["gauss-drift"].var(0, ddof=1) / len(p)))
        ),
    }
    return out


# ----------------------------------------------------------------------------------------------------------- LJ38
def lj38() -> dict:
    runs = {
        "exploratory": [r for r in load(RES / "clusters" / "runs.json") if r["n"] == 38],
        "confirmation": load(RES / "clusters_confirm" / "runs.json"),
        "replication": load(RES / "clusters_replication" / "runs.json"),
    }
    runs["fresh seeds pooled"] = runs["confirmation"] + runs["replication"]
    pairs = [
        ("perlin@2", "gauss-field@2"),
        ("iid-perlinmarg", "gauss-field@2"),
        ("iid-perlinmarg", "perlin@2"),
        ("gauss-field@2", "gauss-iid"),
    ]
    out = {}
    for name, rr in runs.items():
        hit = defaultdict(dict)
        for r in rr:
            hit[r["method"]][r["seed"]] = r["t_hit"]
        for a, b in pairs:
            seeds = sorted(set(hit[a]) & set(hit[b]))
            if len(seeds) < 20:
                continue
            ta, tb = (np.array([3000 if hit[m][s] is None else hit[m][s] for s in seeds]) for m in (a, b))
            q = paired_proportions([hit[a][s] is not None for s in seeds], [hit[b][s] is not None for s in seeds])
            out[f"{name}|{a}|{b}"] = {**q, "rmst": summarise({"LJ38": ta - tb}, higher_is_better=False)}
    return out


# ------------------------------------------------------------------------------------- first-hit times on grids
def grid_targets(mol: str, window: float = 3.0) -> dict:
    d = RES / "validation" if mol in CORE else RES / "isomers" / "grids"
    g = np.load(d / f"{mol}_systematic.npz")
    low, _, excluded = reference_targets(g["energies"], g["heavy"], SMILES[mol], window)
    return {
        "e": g["energies"][low],
        "x": g["heavy"][low],
        "full": g["full"][low],
        "rmsd": SymmetryRMSD(_system(SMILES[mol]).heavy_mol()),
        "window": window,
        "excluded": excluded,
    }


def _first(r: dict) -> tuple:
    s = ablation._score_run(r)
    return s["molecule"], s["label"], s["seed"], s["first"]


SUITES = {  # name -> (raw.pkl directory, labels)
    "ablation": (RES / "ablation", (P, G, "gauss-iid", "reset")),
    "constitutional": (RES / "isomers" / "constitutional", (P, G)),
    "diastereomers": (RES / "isomers" / "diastereomers", (P, G)),
    "enantiomers": (RES / "isomers" / "enantiomers-guarded", (P, G)),
    "lowT": (RES / "lowT_confirm", (P, G)),
}


def first_hits(names: tuple[str, ...] = tuple(SUITES), labels: tuple[str, ...] | None = None) -> tuple[dict, dict]:
    raw = {}
    for name in names:
        d, own = SUITES[name]
        use = labels or own
        with open(d / "raw.pkl", "rb") as fh:
            raw[name] = [r for r in pickle.load(fh) if r["label"] in use]
    tg = {m: grid_targets(m) for m in dict.fromkeys(r["task"]["molecule"] for v in raw.values() for r in v)}
    out = {}
    with ProcessPoolExecutor(JOBS, initializer=ablation._init, initargs=(tg,)) as pool:
        for name, rr in raw.items():
            out[name] = {(m, lab, s): f for m, lab, s, f in pool.map(_first, rr, chunksize=4)}
    return out, tg


# ------------------------------------------------------------------------------------------------ accessibility
def _relabelled_torsions(s, rm: SymmetryRMSD, full: np.ndarray, limit: int = 32) -> list[np.ndarray]:
    """Torsion values of a minimum under every atom relabelling that leaves the molecule unchanged.

    The two methyls of an isopropyl group, say, carry labels. A start with the labels the other way round reaches
    the same structure at different values of the labelled torsions.
    """
    out: list[np.ndarray] = []
    for perm in rm.perms:
        x = full.copy()
        x[s.heavy_idx] = full[s.heavy_idx][perm]
        t = s.torsion_values(x)
        if all(np.abs(np.angle(np.exp(1j * (t - u)))).max() > np.deg2rad(5.0) for u in out):
            out.append(t)
        if len(out) == limit:
            break
    return out


def _reach(args: tuple) -> tuple:
    """Set the start's torsions to those of every reference minimum, relax, and test identity."""
    mol, seed, e, x, full = args
    s = _system(SMILES[mol])
    rm = SymmetryRMSD(s.heavy_mol())
    start, _, _ = s.minimize(_start(s, seed))
    base = s.torsion_values(start)
    ok = []
    for ei, xi, fi in zip(e, x, full, strict=True):
        hit = False
        for t in _relabelled_torsions(s, rm, fi):
            y, ey, _ = s.minimize(s.apply_delta(start, t - base))
            if abs(ey - ei) < 0.1 and rm(xi, y[s.heavy_idx]) < 0.25:
                hit = True
                break
        ok.append(hit)
    return mol, seed, ok


def reach_map(first: dict, tg: dict) -> dict:
    """(molecule, seed) -> which reference minima the start of that run can reach."""
    jobs = []
    for hits in first.values():
        for m, seed in sorted({(k[0], k[2]) for k in hits}):
            t = tg[m]
            jobs.append((m, seed, t["e"], t["x"], t["full"]))
    jobs = list({(j[0], j[1]): j for j in jobs}.values())
    jobs.sort(key=lambda j: -len(j[2]) * (4 if j[0] == "imatinib" else 1))
    with ProcessPoolExecutor(JOBS) as pool:
        return {(m, s): np.array(ok) for m, s, ok in pool.map(_reach, jobs, chunksize=1)}


def accessibility(first: dict, tg: dict) -> dict:
    reach = reach_map(first, tg)
    out = {}
    for name, hits in first.items():
        mols = list(dict.fromkeys(k[0] for k in hits))
        full, acc, table = {}, {}, {}
        for m in mols:
            seeds = sorted({k[2] for k in hits if k[0] == m})
            f = {lab: np.array([[v is not None for v in hits[m, lab, s]] for s in seeds]) for lab in (P, G)}
            r = np.array([reach[m, s] for s in seeds])
            anyrun = np.any([[v is not None for v in h] for k, h in hits.items() if k[0] == m], axis=0)
            full[m] = f[P].mean(1) - f[G].mean(1)
            keep = r.any(1)
            if keep.sum() >= 5:
                acc[m] = ((f[P] & r).sum(1) - (f[G] & r).sum(1))[keep] / r.sum(1)[keep]
            table[m] = {
                "n_ref": int(r.shape[1]),
                "n_excluded": int(tg[m]["excluded"]),
                "reachable_mean": float(r.mean()),
                "reachable_min": float(r.mean(1).min()),
                "reachable_union": float(r.any(0).mean()),
                "found_by_any_run": float(anyrun.mean()),
                "recall_full": {lab: float(f[lab].mean()) for lab in (P, G)},
                "recall_reachable": {
                    lab: float(np.mean((f[lab] & r).sum(1)[keep] / r.sum(1)[keep])) if keep.any() else None
                    for lab in (P, G)
                },
                "seeds_with_reachable": int(keep.sum()),
                "seeds": len(seeds),
            }
        out[name] = {"molecules": table, "contrast_full": summarise(full), "contrast_reachable": summarise(acc)}
    return out


def baselines() -> dict:
    """Do the significant differences from independent kicks and resets survive on the reachable minima?"""
    first, tg = first_hits(("diastereomers", "enantiomers"), (P, "gauss-iid", "reset"))
    reach = reach_map(first, tg)
    out = {}
    for name, hits in first.items():
        for ref in ("gauss-iid", "reset"):
            full, acc = defaultdict(list), defaultdict(list)
            for m, lab, seed in sorted(hits):
                if lab != P:
                    continue
                a, b = (np.array([v is not None for v in hits[m, x, seed]]) for x in (P, ref))
                r = reach[m, seed]
                full[m].append(a.mean() - b.mean())
                if r.any():
                    acc[m].append(a[r].mean() - b[r].mean())
            out[f"{name}|{ref}"] = {"full": summarise(full), "reachable": summarise(acc)}
    return out


# ----------------------------------------------------------------------- every Perlin-minus-matched contrast
def coverage_strata(path: Path, a: str, b: str) -> dict:
    out = {}
    for m, v in load(path)["molecules"].items():
        sa, sb = v["summary"][a]["coverage_by_seed"], v["summary"][b]["coverage_by_seed"]
        out[m] = np.array([sa[k] - sb[k] for k in sorted(sa, key=int)])
    return out


def row_strata(rows: list, a: str, b: str, value, key: str = "label") -> dict:
    va, vb = ({(r["molecule"], r["seed"]): value(r) for r in rows if r[key] == lab} for lab in (a, b))
    out = defaultdict(list)
    for k in sorted(va):
        out[k[0]].append(va[k] - vb[k])
    return {m: np.array(v) for m, v in out.items()}


def contrasts(first: dict) -> dict:
    out = {}
    for sg, lengths in ((30, (4, 8)), (60, (2, 4, 8)), (120, (4, 8))):
        for q in lengths:
            s = coverage_strata(RES / f"sigma{sg}" / "report.json", f"perlin(L={q})", f"gauss-corr(L={q})")
            out[f"sweep_s{sg}_L{q}"] = summarise(s)
    for sg in (60, 120):
        s = coverage_strata(RES / "hunt" / f"sigma{sg}" / "report.json", "perlin(L=8)", "gauss-corr(L=8)")
        out[f"large_s{sg}"] = summarise(s)

    def rec(f):
        return np.mean([v is not None for v in f])

    for name, hits in first.items():
        s = defaultdict(list)
        for m, lab, seed in sorted(hits):
            if lab == P:
                s[m].append(rec(hits[m, P, seed]) - rec(hits[m, G, seed]))
        out[f"{name}_recall"] = summarise({k: np.array(v) for k, v in s.items()})
    abl = load(RES / "ablation" / "ablation.json")
    b = abl["budget"]
    s = row_strata(abl["rows"], P, G, lambda r: b if r["t_global"] is None else r["t_global"])
    out["ablation_rmst"] = summarise(s, higher_is_better=False)
    hit = {lab: [r["t_global"] is not None for r in abl["rows"] if r["label"] == lab] for lab in (P, G)}
    out["ablation_phit"] = paired_proportions(hit[P], hit[G])
    low = load(RES / "lowT_confirm" / "ablation.json")
    s = row_strata(low["rows"], P, G, lambda r: r["recall_final"])
    out["lowT_registered_recall"] = summarise(s)  # reference as registered, before the cis-amide exclusion
    cart = load(RES / "cartesian" / "ablation.json")
    s = row_strata(cart["rows"], "cart-perlin@2", "cart-gauss-field@2", lambda r: r["recall_final"])
    out["cartesian_recall"] = summarise(s)
    ex = load(RES / "experimental" / "experimental.json")
    s = row_strata(ex["rows"], "perlin", "gauss-corr", lambda r: r["min_rmsd"], key="method")
    out["experimental_rmsd"] = summarise(s, higher_is_better=False)
    s = row_strata(ex["rows"], "perlin", "gauss-corr", lambda r: min(r["t_1_censored"], 300), key="method")
    out["experimental_rmst"] = summarise(s, higher_is_better=False)
    rm = load(RES / "rigid_mc" / "rigid_mc.json")["rows"]
    s = defaultdict(list)
    v = {(r["molecule"], r["sigma_deg"], r["seed"], r["method"]): r["esjd"] for r in rm}
    for m, sg, seed, meth in sorted(v):
        if meth == "perlin":
            s[f"{m}|{sg:g}"].append(np.log((v[m, sg, seed, meth] + 1e-9) / (v[m, sg, seed, "gauss-corr"] + 1e-9)))
    out["rigid_logjump"] = summarise({k: np.array(x) for k, x in s.items()})
    return out


def others() -> dict:
    """Comparisons of Perlin with a matched Gaussian that the first version of Table 1 left out."""
    out = {}
    for folder, tag in (("kT0.3", "cold"), ("kT3", "hot")):
        rows = load(RES / "hunt" / folder / "ablation.json")["rows"]
        for q in (4, 8):
            s = row_strata(rows, f"perlin(L={q})", f"gauss-corr(L={q})", lambda r: r["recall_final"])
            out[f"{tag}_L{q}"] = summarise(s)
    rows = load(RES / "cartesian" / "ablation.json")["rows"]
    out["cartesian_L4"] = summarise(
        row_strata(rows, "cart-perlin@4", "cart-gauss-field@4", lambda r: r["recall_final"])
    )
    rows = load(RES / "ml_judge" / "ani_recall.json")["rows"]
    for q in (2, 4, 8):
        out[f"ani_L{q}"] = summarise(row_strata(rows, f"perlin(L={q})", f"gauss-corr(L={q})", lambda r: r["recall"]))
    m = load(RES / "validation" / "alanine_dipeptide.json")["methods"]
    out["alanine"] = summarise({"ala1": np.array(m["perlin"]["recall"]) - np.array(m["gauss-corr"]["recall"])})
    runs = load(RES / "clusters" / "runs.json")
    for n, q in [(n, 2) for n in (13, 19, 26)] + [(n, 4) for n in (13, 19, 26, 38)]:  # LJ38 at L = 2: lj38()
        hit = [
            [
                r["t_hit"] is not None
                for r in sorted(runs, key=lambda r: r["seed"])
                if (r["n"], r["method"]) == (n, f"{lab}@{q}")
            ]
            for lab in ("perlin", "gauss-field")
        ]
        out[f"LJ{n}" + ("" if q == 2 else "_L4")] = paired_proportions(*hit)
    return out


def simple_moves() -> dict:
    """Perlin against independent kicks and resets in the equivalence run. Not in the plan; seeds shared by both."""
    import run_equivalence as q
    from analyse_equivalence import Runs

    d = Runs(q.load(), {m: grid_targets(m) for m in q.MOLS})
    out = {}
    for ref, n in (("gauss-iid", 200), ("reset", 100)):
        out[f"perlin|{ref}"] = {
            "recall": summarise(d.strata("perlin", ref, n, d.recall)),
            "rmst": summarise(
                d.strata("perlin", ref, n, lambda k: min(d.t_global(k), q.BUDGET)), higher_is_better=False
            ),
        }
    return out


# ------------------------------------------------------------------------------- rings in the experimental set
def rings() -> dict:
    ex = load(RES / "experimental" / "experimental.json")
    puckered = {}
    for n, st in ex["structures"].items():
        m = Chem.MolFromSmiles(st["smiles"])
        sp3 = [
            sum(m.GetAtomWithIdx(i).GetHybridization() == Chem.HybridizationType.SP3 for i in r)
            for r in m.GetRingInfo().AtomRings()
        ]
        puckered[n] = max(sp3, default=0) >= 3
    out = {"puckered": [n for n, v in puckered.items() if v], "other": [n for n, v in puckered.items() if not v]}
    for lab, want in (("puckered", True), ("other", False)):
        rows = [r for r in ex["rows"] if puckered[r["molecule"]] == want]
        for ref in ("perlin", "gauss-corr", "gauss-iid", "reset"):
            s = row_strata(rows, ref, "etkdg", lambda r: min(r["t_1_censored"], 300), key="method")
            q = row_strata(rows, ref, "etkdg", lambda r: float(r["success_1"]), key="method")
            out[f"{lab}|{ref}"] = {"rmst": summarise(s, higher_is_better=False), "success": summarise(q)}
    # imatinib's ring has an occupancy of 0.10 in the crystal
    rows = [r for r in ex["rows"] if puckered[r["molecule"]] and r["molecule"] != "imatinib"]
    s = row_strata(rows, "perlin", "etkdg", lambda r: min(r["t_1_censored"], 300), key="method")
    out["puckered without imatinib|perlin"] = {"rmst": summarise(s, higher_is_better=False)}
    return out


def budget() -> dict:
    """Mean recall at 500 minus 450 relaxations, equal molecule weights, on the ablation seeds."""
    gain: dict = {}
    for (m, lab, _), hits in first_hits(("ablation",))[0]["ablation"].items():
        t = np.array([np.inf if v is None else v for v in hits])
        gain.setdefault(lab, {}).setdefault(m, []).append(float((t <= 500).mean() - (t <= 450).mean()))
    return {
        lab: {
            "mean": float(np.mean([np.mean(v) for v in g.values()])),
            "per_molecule": {m: float(np.mean(v)) for m, v in g.items()},
        }
        for lab, g in gain.items()
    }


def memory(n: int = 100) -> dict:
    """The effect of long memory without Perlin noise. Not in the plan of the equivalence run."""
    from run_equivalence import BUDGET, MOLS, load

    keep = {r["key"][1:]: r["first"] for r in load() if r["key"][1] in ("gauss-drift", "gauss-ar1")}
    glob = {m: (lambda e: e - e[0] < 1e-3)(grid_targets(m)["e"]) for m in MOLS}
    t = {k: np.array([np.inf if v is None else v for v in f]) for k, f in keep.items()}
    recall = {k: float(np.mean(v <= BUDGET)) for k, v in t.items()}
    rmst = {k: float(min(v[glob[k[1]]].min(), BUDGET)) for k, v in t.items()}
    out = {}
    for name, q, hb in (("recall", recall, True), ("rmst", rmst, False)):
        d = {
            m: np.array([q["gauss-drift", m, s, False] - q["gauss-ar1", m, s, False] for s in range(1000, 1000 + n)])
            for m in MOLS
        }
        out[name] = summarise(d, higher_is_better=hb)
    return out


def ringflips(n: int = 400) -> dict:
    from run_equivalence import load

    ee = {r["key"][1:]: r["first_ee"] is not None for r in load() if "first_ee" in r}
    a, b = ([ee[x, "imatinib", s, False] for s in range(1000, 1000 + n)] for x in ("perlin", "gauss-corr"))
    return paired_proportions(a, b)


def mirror() -> dict:
    """Mirror images among the grid lists of two enantiomers, as used for scoring (window 3 kcal/mol)."""
    pairs = json.loads((RES / "isomers" / "isomers.json").read_text())["enantiomers"]["enantiomer_pairs"]
    mols = json.loads((RES / "isomers" / "enantiomers" / "report.json").read_text())["molecules"]
    out = {}
    for pair in pairs:
        names = pair.split(" / ")
        first, second = (mols[n]["smiles"] for n in names)
        same_order = [slice(None), atom_order_map(first, second)]  # the second in the atom order of the first
        lists = []
        for name, order in zip(names, same_order, strict=True):
            z = np.load(RES / "isomers" / "grids" / f"{name}_systematic.npz")
            keep, _, _ = reference_targets(z["energies"], z["heavy"], mols[name]["smiles"], 3.0)
            lists.append([(float(z["energies"][i]), z["heavy"][i][order]) for i in keep])
        rm = SymmetryRMSD(_system(first).heavy_mol())
        out[pair] = {
            "n": [len(x) for x in lists],
            "a_in_b": mirror_match(lists[0], lists[1], rm),
            "b_in_a": mirror_match(lists[1], lists[0], rm),
        }
    return out


def main() -> None:
    parts = sys.argv[1:] or [
        *(
            "covariance",
            "temporal",
            "lj38",
            "grid",
            "baselines",
            "budget",
            "memory",
            "ringflips",
            "rings",
            "others",
            "simple_moves",
            "mirror",
        )
    ]
    OUT.mkdir(parents=True, exist_ok=True)

    def save(name: str, obj: dict) -> None:
        (OUT / f"{name}.json").write_text(json.dumps(obj, indent=1))
        print("wrote", name, flush=True)

    for p in parts:
        if p == "grid":  # both need the per-minimum hit times
            first, tg = first_hits()
            save("contrasts", contrasts(first))
            save("accessibility", accessibility(first, tg))
        else:
            save(p, globals()[p]())


if __name__ == "__main__":
    main()
