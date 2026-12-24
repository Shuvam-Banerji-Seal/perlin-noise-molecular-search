# Ring moves with better starts (written 2026-12-23T23:10Z, after the held-out result, before the runs described here)

Why. An exploratory look at the held-out runs showed that ETKDG, with RDKit's default settings, often gives saturated
six-membered rings as twist-boats, and that part of the gain from grafts could be the repair of a bad start. In a preview
with four seeds the gain in coverage fell from about 0.21 to 0.12 when the search started from the lowest of ten relaxed
embeddings. RDKit also has torsion terms for small rings, which are off by default. Every method of the held-out test
used a single default start. This run measures how much of the gain is left with better starts, on fresh seeds.

* Molecules: the 40 held-out molecules with a puckered ring. Seeds 200-209. 300 relaxations. 2,800 runs.
* Arms: original search (plain) and grafts (rate 25%, kick added) with three kinds of start: one default embedding (a
  replication of the held-out test), the lowest of ten default embeddings (-10), and the lowest of ten with small-ring
  terms, which the grafts then use too (-10sr). The nine extra relaxations count towards the 300. ETKDG alone with
  small-ring terms (etkdg-sr).
* Stereochemistry guard: stricter than before. It also rejects wrong E/Z isomers and wrong ring isomers that carry no R/S
  label (149 of the stored low-energy minima of the held-out test, most of them from the original search).
* Primary: grafts - plain in coverage for each of the three starts, molecule as the unit (n = 40), two-sided Wilcoxon,
  Holm over the three. Reference: pooled over the seven arms.
* Secondary: the same three contrasts for time to experiment, global minimum found and coverage at equal CPU time (Holm over
  nine); effect of the start on the original search (coverage, time to experiment; Holm over four); comparison with ETKDG
  with small-ring terms; share of the gain that is left with better starts.
* Whatever comes out is reported next to the held-out result, in the abstract too if the gain falls by a third or more.
