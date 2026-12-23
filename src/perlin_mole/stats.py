"""Paired statistics for the revision: strata-aware intervals, tests of the mean, paired proportions, TOST.

``strata`` maps a molecule to its array of paired differences (one per seed). The estimand is the mean over molecules
of the per-molecule mean difference: every molecule has the same weight. In a suite with equal seeds per molecule
this is also the mean over all pairs. Intervals resample seeds *within* molecules: they describe uncertainty for the
fixed benchmark set, not for new molecules. Each stratum has its own random stream, keyed by its name, so an interval
does not depend on the order of the molecules.
"""

from __future__ import annotations

import zlib

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binomtest, norm, t, wilcoxon

Z80 = norm.ppf(0.975) + norm.ppf(0.80)  # 2.80: detectable difference in units of the standard error


def stratified_se(strata: dict) -> float:
    return float(np.sqrt(sum(np.var(v, ddof=1) / len(v) for v in strata.values())) / len(strata))


def stratified_bootstrap(strata: dict, n: int = 10_000, seed: int = 0) -> np.ndarray:
    out = np.zeros(n)
    for k, v in sorted(strata.items()):
        rng = np.random.default_rng([seed, zlib.crc32(str(k).encode())])
        out += np.asarray(v)[rng.integers(0, len(v), size=(n, len(v)))].mean(axis=1) / len(strata)
    return out


def sign_flip_p(strata: dict, n: int = 20_000, seed: int = 0) -> float:
    """Two-sided paired randomisation test of the mean difference (signs flip independently under H0)."""
    d = np.concatenate([np.asarray(v, dtype=float) / (len(v) * len(strata)) for _, v in sorted(strata.items())])
    rng = np.random.default_rng(seed)
    obs, hits = abs(d.sum()) - 1e-12, 0
    for _ in range(n // 1000):
        hits += int((np.abs(rng.choice([-1.0, 1.0], size=(1000, len(d))) @ d) >= obs).sum())
    return (hits + 1) / (n + 1)


def summarise(strata: dict, higher_is_better: bool = True) -> dict:
    """Everything reported for one paired contrast (variant minus reference)."""
    strata = {k: np.asarray(v, dtype=float) for k, v in strata.items()}
    d = np.concatenate(list(strata.values()))
    boot = stratified_bootstrap(strata)
    means = np.array([v.mean() for v in strata.values()])
    se, mean, m = stratified_se(strata), float(means.mean()), len(means)
    sign = 1.0 if higher_is_better else -1.0
    out = {
        "n": int(len(d)),
        "mean": mean,
        "se": se,
        "ci95": [float(x) for x in np.percentile(boot, [2.5, 97.5])],
        "ci90": [float(x) for x in np.percentile(boot, [5, 95])],
        "advantage_upper95": float(np.percentile(sign * boot, 95)),  # one-sided bound on an advantage of the variant
        "mde80": float(Z80 * se),
        "p_wilcoxon": float(wilcoxon(d).pvalue) if (np.abs(d) > 1e-12).sum() >= 5 else 1.0,
        "p_mean": sign_flip_p(strata),
        "wins": int((sign * d > 1e-12).sum()),
        "losses": int((sign * d < -1e-12).sum()),
        "per_molecule": {
            k: {
                "n": int(len(v)),
                "mean": float(v.mean()),
                "sd": float(v.std(ddof=1)),
                "ci95": [float(x) for x in np.percentile(stratified_bootstrap({k: v}), [2.5, 97.5])],
            }
            for k, v in strata.items()
        },
    }
    if m > 2:  # t interval over molecule means: generalisation to molecules like these
        h = t.ppf(0.975, m - 1) * means.std(ddof=1) / np.sqrt(m)
        out["ci95_new_molecules"] = [float(means.mean() - h), float(means.mean() + h)]
    return out


def tost(mean: float, se: float, margin: float) -> dict:
    """Two one-sided z tests of |difference| >= margin; equivalent at 5% iff the 90% interval is inside it."""
    p = max(norm.sf((mean + margin) / se), norm.cdf((mean - margin) / se))
    z = norm.ppf(0.95) * se
    return {
        "margin": margin,
        "p": float(p),
        "ci90": [mean - z, mean + z],
        "equivalent": bool(p < 0.05),
        "power_if_zero": float(max(0.0, 2 * norm.cdf(margin / se - norm.ppf(0.95)) - 1)),
    }


def paired_proportions(a: np.ndarray, b: np.ndarray) -> dict:
    """Exact McNemar test and Tango's score interval for P(a) - P(b) on paired binary outcomes."""
    a, b = np.asarray(a, dtype=bool), np.asarray(b, dtype=bool)
    n, n10, n01 = len(a), int((a & ~b).sum()), int((~a & b).sum())
    p = binomtest(n10, n10 + n01, 0.5).pvalue if n10 + n01 else 1.0

    def score(d: float) -> float:
        aa, bb, cc = 2 * n, -n10 - n01 + (2 * n - n10 + n01) * d, -n01 * d * (1 - d)
        q = (np.sqrt(max(bb**2 - 4 * aa * cc, 0.0)) - bb) / (2 * aa)
        return (n10 - n01 - n * d) / np.sqrt(max(n * (2 * q + d * (1 - d)), 1e-300))

    def limits(level: float) -> list[float]:
        z, est, eps = norm.ppf(0.5 + level / 2), (n10 - n01) / n, 1e-9
        lo = brentq(lambda d: score(d) - z, -1 + eps, est - eps) if score(-1 + eps) > z else -1.0
        hi = brentq(lambda d: score(d) + z, est + eps, 1 - eps) if score(1 - eps) < -z else 1.0
        return [float(lo), float(hi)]

    phi = float(np.corrcoef(a, b)[0, 1]) if a.std() and b.std() else 0.0
    se = np.sqrt(n10 + n01 - (n10 - n01) ** 2 / n) / n
    return {
        "n": n,
        "successes": [int(a.sum()), int(b.sum())],
        "discordant": [n10, n01],
        "diff": (n10 - n01) / n,
        "ci95": limits(0.95),
        "advantage_upper95": limits(0.90)[1],
        "mde80": float(Z80 * se),
        "p_mcnemar": float(p),
        "phi": phi,
    }
