# Perlin against matched Gaussian on the drug molecules, with more seeds (written 2026-12-24T05:49Z, before the runs)

Why. In the kick-size test (PROTOCOL_KICKS.md, seeds 300-309) Perlin kicks and their matched Gaussian differed by +0.0081
in coverage without ring moves, with a 90% interval of [-0.0029, +0.0192]. This met the criterion fixed for it (+-0.02), but
a mock referee pointed out that +-0.02 was derived from the five test molecules: it is the gain of the last 10% of a run.
By the same rule the tolerance for these 40 molecules is 0.015 (0.0147 for the matched Gaussian in that run, 0.0156 in the run
with better starts), and the interval is not inside it. The comparison is central to the paper, so it is repeated with
more seeds and the stricter tolerance.

* Molecules: the 40 new drug molecules with a puckered ring. Seeds 500-539 (new, 40 per molecule, four times as many as
  before). 1,600 pairs, 3,200 runs. 300 relaxations, start from the lowest of ten relaxed embeddings, strict stereochemistry
  check, sigma 60 degrees, L = 4, no ring moves.
* Primary (one test): Perlin minus matched Gaussian in coverage of the minima pooled from these runs. Equivalence if the 90%
  interval lies within +-0.015 (two one-sided tests, 5%), with the larger of the stratified standard error (molecules fixed)
  and the standard error between molecules. The new seeds are analysed alone; the earlier ten seeds are not added.
* Also reported: the 95% interval and the two-sided Wilcoxon test over molecules, whichever way they point. If the interval
  excludes zero in favour of Perlin, the paper says that Perlin noise has a small advantage on these molecules.
* Secondary, descriptive: coverage at equal computing time, global minimum found, relaxations to the X-ray structure.
