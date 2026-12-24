# Changes after the held-out runs

* `src/perlin_mole/grafting.py`: a docstring said that arms which differ only in the graft rate see the same kicks. That holds
  only until their acceptance tests first differ, because kicks and acceptance tests share a random stream. The docstring was
  corrected; no code was changed. The file as it was during the runs, with the checksum in `PLAN.sha256`, is
  `frozen/grafting.py.txt`.
* `checks.json` (mechanism, sensitivity, restarts, recount) and `grid.json` are not part of the plan of the held-out test. The checks were
  written after its result was known. The grid run was planned before (PROTOCOL_GRID.md).
* `starts.json` (PROTOCOL_STARTS.md) answers a question raised by an exploratory look at the held-out runs: is the gain only the
  repair of a bad start? `grafting.py` and `chem.py` got new options for it (several starts, small-ring terms, a guard that
  sees E/Z and ring isomers). With the options off they reproduce the stored held-out runs. The protocol says that 149 stored
  minima were wrong isomers; the correct count is 158. `chairs.json` counts chair conformations in ETKDG geometries.
* `gpu_checks.json`: convergence of the ANI-2x search and comparisons with ETKDG that were not in the plan.
* `frozen/` holds `grafting.py` and `chem.py` as they were during the held-out runs (checksums in `PLAN.sha256`).

Kick sizes (PROTOCOL_KICKS.md, 2026-12-24). After this run was complete and analysed, `grafting.py` and `chem.py` got the
option `pool` (reuse of ETKDG geometries). Their checksums in `PROTOCOL_KICKS.sha256` therefore no longer match; the
versions that made the runs are `frozen/kicks_grafting.py.txt` and `frozen/kicks_chem.py.txt`. A test checks that the
default gives the same runs as before.

Larger Perlin test on the drug molecules (PROTOCOL_DRUGEQ.md, 2026-12-24). The program was stopped from outside after 582 of
the 3,200 runs, when the session that had started it ended, and resumed the same evening with fewer workers. Every run depends only on its molecule, method
and seed, finished runs were kept, and unfinished ones were started again. No difference between the methods was computed before all
runs were complete.
