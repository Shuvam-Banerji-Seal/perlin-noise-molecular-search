from math import comb

import numpy as np
from scipy.stats import norm

from perlin_mole.stats import paired_proportions, sign_flip_p, stratified_se, summarise, tost


def test_mcnemar_and_tango_reference_values():
    # n = 50 pairs with 9 and 3 discordant ones
    a = np.r_[np.ones(20), np.ones(9), np.zeros(3), np.zeros(18)]
    b = np.r_[np.ones(20), np.zeros(9), np.ones(3), np.zeros(18)]
    r = paired_proportions(a, b)
    assert r["discordant"] == [9, 3] and np.isclose(r["diff"], 0.12)
    assert np.isclose(r["p_mcnemar"], 2 * sum(comb(12, k) for k in range(4)) / 2**12)
    assert r["ci95"][0] < 0 < r["ci95"][1]
    # score interval inverts the score test: at d = 0 the statistic is (n10 - n01) / sqrt(n10 + n01)
    z = 6 / np.sqrt(12)
    lv = 2 * norm.cdf(z) - 1
    assert 0.9 < lv < 0.95  # 0 is inside the 95% interval but outside the 90% one
    assert r["advantage_upper95"] < r["ci95"][1]


def test_score_interval_coverage():
    rng = np.random.default_rng(0)
    hit = 0
    for _ in range(300):
        u = rng.random(80)
        a, b = u < 0.45, (u + 0.3 * rng.random(80)) % 1.0 < 0.35
        lo, hi = paired_proportions(a, b)["ci95"]
        hit += lo <= 0.10 <= hi
    assert hit / 300 > 0.90


def test_stratified_se_ignores_between_molecule_spread():
    rng = np.random.default_rng(1)
    s = {"a": 5 + rng.normal(size=50), "b": -5 + rng.normal(size=50)}
    assert np.isclose(stratified_se(s), 0.1, rtol=0.25)
    r = summarise(s)
    assert r["ci95"][1] - r["ci95"][0] < 0.6 and set(r["per_molecule"]) == {"a", "b"}


def test_molecules_have_equal_weight_and_order_does_not_matter():
    rng = np.random.default_rng(3)
    s = {"a": rng.normal(1, 1, 200), "b": rng.normal(0, 1, 20)}
    r, q = summarise(s), summarise(dict(reversed(s.items())))
    assert np.isclose(r["mean"], (s["a"].mean() + s["b"].mean()) / 2)
    assert r["ci95"] == q["ci95"] and np.isclose(r["p_mean"], q["p_mean"])


def test_sign_flip_and_tost():
    rng = np.random.default_rng(2)
    assert sign_flip_p({"m": rng.normal(0.8, 1, 60)}) < 0.001
    assert sign_flip_p({"m": np.r_[np.ones(20), -np.ones(20)]}) > 0.8
    assert tost(0.001, 0.005, 0.02)["equivalent"] and not tost(0.015, 0.005, 0.02)["equivalent"]
