# Ring moves against the independent grid references (written 2026-12-23T20:08Z, before its first run and before any held-out result was analysed)

Coverage in the held-out test is relative to the pooled searches. The five benchmark molecules have grid references that
no search method took part in (corrected references, minima within 3 kcal/mol). This run measures recall of them.

* Molecules: ala1, decane, tetraglyme, ala3, imatinib. Imatinib has the ring that motivated the moves and was one of the
  ten tuning molecules, so its result shows the size of the effect but is not a held-out test. The other four have no ring.
  On them the question is whether the moves cost recall; grafts also redraw methyl rotors and polar hydrogens.
* Arms: plain, graft, both, with the settings of the held-out test. 50 fresh seeds (100-149), 500 relaxations, the
  budget of the ablation and the equivalence test. 750 runs.
* Metrics: recall (main), restricted mean relaxations to the grid global minimum, fraction of runs that find it; for imatinib
  also the fraction of runs that reach the diequatorial piperazine chair.
* Tests: graft - plain and both - plain, mean over the five molecules of the paired difference, bootstrap within
  molecules, Wilcoxon, Holm over the two contrasts within each metric; per-molecule differences with intervals.
  Reported whatever they show.
