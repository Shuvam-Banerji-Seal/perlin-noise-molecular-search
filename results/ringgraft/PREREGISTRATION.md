# Pre-specified held-out test of ring grafts (written 2026-12-23T19:01Z, before any search on these molecules)

Internal plan, not lodged with an external registry.

## Why
Torsion moves cannot change a ring conformation except by accident. In the equivalence run this kept nearly all of
imatinib's low-energy minima out of reach, and the first manuscript explains most of ETKDG's lead on experimental
structures by ring sampling, from a post hoc split of 16 molecules. Both statements predict what happens when the
search is given ring moves. This run tests the predictions on new molecules.

## Moves
At a rate of 25% a step replaces the torsion kick:
* **graft**: the current torsions are set on a fresh ETKDG geometry (new rings, polar hydrogens, methyl rotors,
  invertible nitrogens), the kick of that step is added, then relaxation and Metropolis test as usual;
* **mix**: the fresh ETKDG geometry is proposed as it is, with its own torsions;
* **both**: each such step is a graft or a mix step with probability 1/2.
Rate and variant were chosen on ten molecules used in earlier experiments (dev.pkl, dev.json, seeds 2000-2009, eleven
arms). On them grafts raised coverage and mix steps shortened the time to the experimental structure. Grafts did
**not** shorten that time, against the statement in the manuscript.

## Molecules
data/heldout: 60 approved drugs with an X-ray ligand structure at 2.0 A or better, picked by the fixed rule in
scripts/fetch_heldout.py: 40 with a puckered ring (at least three sp3 ring atoms) and 20 without one.
None was used before.

## Runs
Six arms (confirm_config.json): etkdg, plain (matched Gaussian kicks, the original search), graft, mix, both,
graft-perlin (grafts with Perlin kicks). 10 seeds per molecule (100-109, see the amendment), 300 MMFF94 relaxations, sigma 60 deg,
L = 4, kT = 1 kcal/mol, stereochemistry guard in every arm. 3,600 runs. Fixed size, no analysis before the end.

## Metrics
* coverage: fraction of the minima within 3 kcal/mol of the pooled global minimum that a run finds; the reference is
  the union over all runs of a molecule.
* t_exp: relaxations until a minimum within 1.0 A of the experimental ligand is found, restricted to the budget.
* min: the run finds the pooled global minimum (within 0.1 kcal/mol).
* coverage_cpu: coverage at equal CPU time (the shortest run of the molecule). A graft costs an embedding on top of
  the relaxation.
* coverage_old: coverage of only those minima that plain or etkdg runs found. This reference works against the new
  moves.

## Primary tests (40 molecules with a puckered ring)
The molecule is the unit: one mean paired difference over 10 seeds per molecule, two-sided Wilcoxon signed-rank test
over the 40 values, Holm over the four tests, alpha 0.05. Each is confirmed only if it is significant in the
predicted direction.
1. graft - plain, coverage: higher.
2. mix - plain, t_exp: shorter.
3. both - plain, coverage: higher.
4. both - plain, t_exp: shorter.

## Pre-specified secondary results (reported whatever they show)
* Ring sampling and experiment: plain - etkdg, graft - plain, graft - etkdg in t_exp. If grafts do not shorten t_exp
  while mix steps do, the statement that ring sampling explains ETKDG's lead is withdrawn.
* both - etkdg (coverage, t_exp); graft - etkdg and graft - mix (coverage); graft - plain and both - plain in min,
  coverage_cpu and coverage_old. Holm over these ten.
* Negative control: the four primary contrasts on the 20 molecules without a puckered ring, and the difference between
  the two sets (Welch interval). Prediction: the gain in coverage from grafts is larger with a puckered ring.
* graft-perlin - graft, coverage: equivalence within +-0.02 (TOST, standard error stratified by molecule), the margin
  of the earlier equivalence test.

## Other energy models (GPU)
* Judges: the five lowest MMFF94 minima of every etkdg, plain, graft and both run are relaxed with ANI-2x, and the
  lowest ANI-2x energy of the run is kept. Its structure gets a B3LYP-D3(BJ)/def2-TZVP single point (plain, graft and
  both, molecules with a puckered ring). Differences graft - plain and both - plain, molecule as the unit, Wilcoxon,
  Holm over the two contrasts within each judge.
* Search on ANI-2x: plain, graft and both, with every kicked structure relaxed by MMFF94 and then by ANI-2x and
  accepted on the ANI-2x energy, on the first twelve molecules with a puckered ring in the order of the selection whose
  elements ANI-2x covers. The protocol is fixed in a separate note before its first run.

## Decision
A primary test that fails is reported as failed. No arm, molecule or seed is added after the runs have started.

## Amendment (2026-12-23T19:23Z, before any result was stored or seen)
The first start of the runs (19:01 UTC, seeds 3000-3009) stopped at its first ETKDG run: that arm derives its random
seed as seed * 1,000,003 + step, which exceeds the 32-bit range for seeds of 2148 and above. No run had been written
to disk. The seeds were changed to 100-109, and the runner now stops at the first error. Nothing else was changed.
