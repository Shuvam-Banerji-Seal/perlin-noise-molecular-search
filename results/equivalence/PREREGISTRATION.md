# Pre-specified equivalence test (written 2026-12-22T03:30Z, before any run on these seeds)

Internal plan, not lodged with an external registry. Prompted by the JCIM reviews of 14 Dec 2026: the ablation
contrast Perlin minus matched Gaussian in recall was +0.030 [-0.018, +0.080] (100 pairs), which neither shows a
difference nor excludes a useful one.

## Design
Same protocol as the ablation (basin hopping, sigma = 60 deg, L = 4 bonds, kT = 1 kcal/mol, 500 MMFF94 relaxations,
grid ground truth within 3 kcal/mol, five molecules: ala1, decane, tetraglyme, ala3, imatinib).
Fresh seeds from 1000 upwards (all earlier runs used seeds below 1000). Paired by (molecule, seed): same start.

| stage | arms | seeds per molecule |
|---|---|---|
| 1 primary | perlin, gauss-corr | 400 (1000-1399) |
| 2 correlation | gauss-iid | 200 (1000-1199) |
| 3 temporal | perlin-drift, gauss-drift (GRF with Perlin's exact kernel on the same kind of path), gauss-ar1 | 100 (1000-1099) |
| 4 other baselines | gauss-adaptive, reset | 100 (1000-1099) |
| 5 ring-prepared imatinib | perlin, gauss-corr; start = first ETKDG embedding (seed 1e6*(seed+1)+k, k = 0, 1, ...) whose relaxed piperazine is a diequatorial chair | 200 (1000-1199) |

The sample size is fixed; no analysis is done before a stage is complete, and no stage is extended.

## Primary test
Quantity: mean over the five molecules of the mean paired difference in final recall, Perlin minus gauss-corr.
Standard error: stratified by molecule, sqrt(sum_m s_m^2 / n_m) / 5. Two one-sided z tests (TOST), alpha = 0.05 each.
**Margin: +-0.02 recall.** Equivalence is claimed only if the 90% interval lies inside (-0.02, +0.02).
Reasons for the margin, fixed now from the *old* seeds: (i) at the end of the budget 10% more relaxations (450 to 500)
raise the matched Gaussian's recall by 0.020, so a smaller advantage is worth less than a 10% longer run; (ii) it is the
size of the smallest effects this study calls significant after Holm correction (0.018 and 0.024, correlated against
independent kicks on larger molecules).
Planned power, if the true difference is 0, with the old seeds' SDs (0.104, 0.042, 0.095, 0.312, 0.437):
SE = 0.0056, power about 95%.

## Secondary (reported whatever they show)
1. Restricted mean time to the grid global minimum at the common budget, margin +-25 relaxations (5% of the budget), TOST.
2. Two-sided 95% intervals, one-sided 95% upper bounds on a Perlin advantage, and Wilcoxon tests for both metrics;
   probability of reaching the global minimum within the budget (exact McNemar test).
3. The primary contrast at equal wall-clock time, with Perlin's budget shortened by its measured overhead (timing.json).
4. The primary contrast per molecule, without imatinib, on the minima reachable from each start, and on
   ring-prepared imatinib (stage 5). Reason: 77 of 79 imatinib reference minima need a diequatorial piperazine chair,
   which torsion moves do not search.
5. gauss-corr - gauss-iid (does correlation matter here?), perlin-drift - gauss-drift and perlin-drift - gauss-ar1
   (temporal coherence), gauss-adaptive - gauss-corr, reset - gauss-corr. Two-sided Wilcoxon, Holm over these five
   contrasts within each metric.

## Decision
If the 90% interval of the primary quantity is not inside the margin, the paper says equivalence was not shown.
