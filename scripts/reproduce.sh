#!/usr/bin/env bash
# Regenerate every result and figure of the study from scratch. Uses all cores.
# On a 24-core node + one A100: roughly 23-25 h in total (MMFF relaxations dominate; the tetraglyme grid is
# 531k relaxations; the LJ38 confirmation/replication is ~50 CPU-h; DFT ~1-2 GPU-h).
set -euo pipefail
cd "$(dirname "$0")/.."
uv sync --extra plot --extra gpu --extra dft

# formulation A: cost and gradient correlation of a full-dimensional Perlin PES
uv run perlin-mole landscape --max-dim 14 | tee results/landscape.txt

# S1: flexible organics at three kick sizes (raw.pkl kept for pooling)
MOLS=decane,tetraglyme,ala3,imatinib
uv run perlin-mole bench --molecules $MOLS --seeds 10 --steps 500 --corr-lengths 2,4,8 --sigma 60 --out results/sigma60
for sg in 30 120; do
  uv run perlin-mole bench --molecules $MOLS --methods gauss-iid,gauss-corr,perlin --seeds 10 --steps 500 \
    --corr-lengths 4,8 --sigma $sg --out results/sigma$sg
done

# S2-S4: ground truth (alanine dipeptide, exhaustive grids) and the 16-variant ablation
uv run python scripts/validate_alanine.py
./scripts/run_ablation.sh                      # grids + ablation benchmark
uv run python -m perlin_mole.ablation results/ablation

# S5: predicted vs real (experimental structures are in data/experimental; re-fetch with fetch_experimental.py)
uv run python scripts/run_experimental.py --jobs "$(nproc)"

# S6/S7: isomers and enantiomers
uv run python scripts/run_isomers.py conformational enantiomers diastereomers constitutional --seeds 10 --steps 300

# S8: Lennard-Jones clusters
uv run python scripts/run_clusters.py --jobs "$(nproc)" --seeds 30

# S9-S11: regime hunt, temperature sweep, Cartesian kicks, 2-D Perlin bias
./scripts/run_hunt.sh
uv run python scripts/run_hunt_kt.py
uv run python scripts/run_cartesian.py --seeds 10 --steps 400
uv run python scripts/run_bias2d.py --jobs "$(nproc)"
uv run python scripts/run_rigid_mc.py                    # unrelaxed torsion Monte Carlo

# pre-registered confirmations and replication (see PREREGISTRATION.md in each results folder)
uv run python scripts/run_lj38_confirm.py "$(nproc)"                                  # LJ38, seeds 30-129
LJ38_OUT=clusters_replication LJ38_SEEDS=130-430 LJ38_METHODS=perlin@2,gauss-field@2,iid-perlinmarg \
  uv run python scripts/run_lj38_confirm.py "$(nproc)"                                # replication + mechanism arm
uv run python scripts/run_lowT_confirm.py                                             # low-temperature hint
uv run python scripts/run_isomers.py enantiomers --guard --seeds 10 --steps 300      # stereo-guarded enantiomers

# pooled discoveries (SDF export, common-reference coverage, recall vs grid)
uv run python -m perlin_mole.export results/sigma30 results/sigma60 results/sigma120 --out results/discoveries

# second and third judges on the GPU: ANI-2x (TorchANI) and DFT (GPU4PySCF, B3LYP-D3(BJ))
export TORCHANI_NO_WARN_EXTENSIONS=1
uv run --extra gpu --extra plot python scripts/run_ml_judge.py
uv run --extra gpu python scripts/run_ani_recall.py
uv run --extra dft --extra gpu python scripts/run_dft.py d1 d2
uv run --extra dft --extra gpu python scripts/run_dft.py d3   # def2-TZVP global-minimum arbitration

# corrected ground truth, pre-specified equivalence test (results/equivalence/PREREGISTRATION.md) and follow-up analyses
uv run python scripts/rescore_ground_truth.py   # corrected ground truth; low-T sensitivity analysis
uv run python scripts/run_equivalence.py run "$(nproc)"   # pre-specified equivalence test (60-90 CPU-h; resumes from runs.pkl)
uv run python scripts/measure_timing.py                  # end-to-end cost of the proposals
uv run python scripts/revision_analyses.py               # covariance, temporal, paired, accessibility analyses
uv run python scripts/analyse_equivalence.py
uv run --with gemmi python scripts/record_provenance.py  # exact ligand copies and coordinate versions

# held-out test of ring moves (plan: results/ringgraft/PREREGISTRATION.md); about 125 CPU-h, plus 4-5 h on the GPU
# (the 60 drug molecules are in data/heldout; scripts/fetch_heldout.py selected them, a later database may differ)
uv run python scripts/run_ringgraft.py dev                   # tuning on molecules used before
uv run python scripts/analyse_ringgraft.py dev
uv run python scripts/run_ringgraft.py confirm
uv run python scripts/analyse_ringgraft.py confirm
uv run python scripts/ringgraft_checks.py                    # mechanism, sensitivity, recount
uv run python scripts/ringgraft_checks.py chairs
uv run python scripts/run_ringgraft_grid.py run && uv run python scripts/run_ringgraft_grid.py analyse
uv run python scripts/run_ringgraft_starts.py run && uv run python scripts/run_ringgraft_starts.py analyse   # better starts
uv run python scripts/run_ringgraft_kicks.py run && uv run python scripts/run_ringgraft_kicks.py analyse     # other kick sizes
uv run python scripts/run_ringgraft_pool.py run && uv run python scripts/run_ringgraft_pool.py analyse       # shared structures
uv run python scripts/run_drug_equivalence.py run && uv run python scripts/run_drug_equivalence.py analyse   # Perlin on the drugs
uv run python scripts/ringgraft_mechanism.py                 # which minima are gained
uv run python scripts/ringgraft_lists.py                     # do the gains depend on the list of minima?
uv run python scripts/ringmove_example.py && uv run python scripts/ringmove_example.py curves   # Figure 6 and the gallery
uv run python scripts/check_minima.py                        # second derivatives of stored minima
uv run --with gemmi python scripts/record_provenance.py /tmp/perlin_mole_structures heldout
for part in search judge dft analyse; do
  uv run --extra gpu --extra dft python scripts/run_ringgraft_gpu.py "$part"
done
uv run --extra gpu python scripts/ringgraft_gpu_checks.py

# figures and animations from the saved results
uv run --extra plot python scripts/make_figures.py
uv run --extra plot python scripts/make_animations.py   # README animations (docs/animations/)
