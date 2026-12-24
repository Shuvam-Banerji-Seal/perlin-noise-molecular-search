# Cheaper ring moves (written 2026-12-24T05:38Z, after the kick-size test, before the runs described here)

Why. In the kick-size test (PROTOCOL_KICKS.md) grafts found more minima than the original search at every kick size for
equal numbers of relaxations, but at equal computing time the lead over the best kick size (90 degrees) was not
significant (+0.040, adjusted P 0.22). A graft generates a new ETKDG geometry each time, and this makes a run about a
third longer. The geometries only have to supply ring shapes, so a small pool could be reused. No run with a pool has
been made on the 40 molecules; only a unit test on another molecule was run.

* Molecules: the 40 new drug molecules with a puckered ring. Seeds 400-409 (new). 300 relaxations. 2,000 runs. Every arm
  starts from the lowest of ten relaxed embeddings, which count towards the 300, with the strict stereochemistry check.
* Arms: original search with matched Gaussian kicks of 60 and 90 degrees (90 is the kick size that did best for the
  original search on these same molecules, a choice that favours it); grafts at rate 25% with 90-degree kicks and a new
  geometry each time; grafts that reuse a pool of 20 geometries (the first 20 grafts fill the pool), with kicks of 60 and
  90 degrees. The pool size was not tuned.
* Primary (one test): pool-90 minus plain-90 in coverage at equal computing time (the shortest run of a molecule), molecule
  as the unit (n = 40), two-sided Wilcoxon, alpha 0.05.
* Secondary, Holm over four: pool-60 minus plain-60 in coverage at equal computing time; pool-90 minus plain-90 in coverage
  at equal numbers of relaxations, and, at equal computing time, in the fraction of runs that find the global minimum and
  that come within 1 A of the X-ray structure.
* Does the pool cost coverage? pool-90 minus graft-90 at equal numbers of relaxations; equivalence within +-0.02 (two
  one-sided tests, 5%, larger of the two standard errors).
* Reference: pooled over the five arms. Whatever comes out is reported in the main text, next to the kick-size test.
