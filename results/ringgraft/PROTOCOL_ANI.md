# Search on the ANI-2x surface (written 2026-12-23T19:43Z, before its first run and before any held-out result was analysed)

Part of the held-out test (PREREGISTRATION.md). Question: does the gain from ring grafts depend on MMFF94?

* Molecules: the first twelve with a puckered ring, in the order of the selection, whose elements ANI-2x covers.
* Arms: plain, graft, both, with the settings and random streams of the held-out test. Seeds 100-109. 200 relaxations.
* One step: the kicked or grafted geometry is relaxed with MMFF94, which only removes clashes, then with ANI-2x
  (L-BFGS, largest force 0.1 kcal/mol/A, at most 400 iterations). The stereochemistry guard and the Metropolis test
  (kT = 1 kcal/mol) use the ANI-2x structure and energy.
* Metrics: coverage of the pooled ANI-2x minima within 3 kcal/mol (main metric), fraction of runs that find the pooled
  global minimum (within 0.1 kcal/mol), and energy of the best structure above it. Pooled over the 30 runs of a molecule.
* Tests: graft - plain and both - plain, molecule as the unit (n = 12), two-sided Wilcoxon, Holm over the two
  contrasts within each metric. Reported whatever they show.
* The judges (ANI-2x relaxation of the five lowest MMFF94 minima of each run, then B3LYP-D3(BJ)/def2-TZVP single points
  at the ANI-2x geometries) are analysed as set out in PREREGISTRATION.md, with the energy of a run counted from the
  lowest energy of the molecule under the same judge.
