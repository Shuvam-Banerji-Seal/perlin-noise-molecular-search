# Could a better kick size replace the ring moves? (written 2026-12-24T03:53Z, before the runs described here)

Why. The rate and form of the ring moves were chosen on ten molecules, while the original search kept its default kick
(60 degrees, L = 4). A mock referee pointed out that the comparison therefore favours the ring moves, and that larger
kicks might change ring conformations more often through strained starting points of the relaxation. No run with another
kick size or with independent kicks has been made on the held-out molecules before this note.

* Molecules: the 40 held-out molecules with a puckered ring. Seeds 300-309 (new). 300 relaxations. 3,600 runs. Every
  arm starts from the lowest of ten relaxed embeddings, which count towards the 300, with the strict stereochemistry
  guard. This is the harder of the two earlier comparisons for the ring moves.
* Arms: original search with matched Gaussian kicks of 30, 60, 90 and 120 degrees (L = 4), and with independent kicks of
  60 and 120 degrees; Perlin kicks of 60 degrees; grafts at rate 25% with kicks of 60 (the tested setting) and 120
  degrees.
* Primary: graft-60 minus each of the six original settings in coverage, molecule as the unit (n = 40), two-sided
  Wilcoxon, Holm over the six. The claim that kick size does not replace ring moves stands only if graft-60 beats all
  six; the contrast with the setting that turns out best is the one to report first.
* Second question: do Perlin kicks and their matched Gaussian agree on these molecules without ring moves too? The
  held-out test compared them only in a search with ring moves. perlin-60 minus plain-60 in coverage; equivalence within
  +-0.02 (two one-sided tests, 5%), with the larger of the stratified standard error (molecules fixed) and the standard
  error between molecules. iid-60 minus plain-60 shows whether the comparison can detect a change of the kicks at all.
* Reference: pooled over the nine arms, seven of which have no ring moves.
* Secondary: the same six contrasts for coverage at equal CPU time, global minimum found and time to experiment (Holm
  over six within each); each other original setting against plain-60 in coverage (Holm over five); graft-120 minus
  graft-60; graft-60 minus the best original setting of each single molecule, chosen with hindsight (description only).
* Whatever comes out is reported in the main text.
