#!/bin/bash
# H40 (RM12 step 5): convergent codon substitutions on the branches where long life arose, registered in
# results/h40/registration.md. From a fresh clone of main:
#   CSUBST_BIN=<bin of an environment with csubst 1.19.0 and iqtree 3.1.4> sbatch --account=<account> \
#     --comment '...' slurm/h40-convergence.sbatch
# The tests and the 16 breaks run first, then the inputs are rebuilt, then IQ-TREE once per class and
# `csubst analyze` on each of the two arms, then the controls, which decide the exit, and only then the readout.
# No time limit is set: the first run is what measures the rate.
#SBATCH --job-name=mitoage-h40-convergence
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --nice=100
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${CSUBST_BIN:?set CSUBST_BIN to the bin folder of an environment holding csubst 1.19.0 and iqtree 3.1.4}"
export PATH="$CSUBST_BIN:$PATH"
command -v csubst >/dev/null || { echo "csubst is not on PATH (CSUBST_BIN=$CSUBST_BIN)"; exit 1; }
command -v iqtree >/dev/null || { echo "iqtree is not on PATH (CSUBST_BIN=$CSUBST_BIN)"; exit 1; }
UV=${UV:-uv}
M="$UV run --frozen mitoage"
T=${SLURM_CPUS_PER_TASK:-16}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 POLARS_MAX_THREADS=$T
W=data/output/h40
R=data/output/h40-rebuilt
mkdir -p slurm/logs "$W"

echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
echo "$(csubst --version 2>&1 | tail -1); $(iqtree --version 2>&1 | head -1)"

echo "== tests"
$UV run --frozen pytest -q tests/test_adapt_convergence.py
echo "== the breaks"
$UV run --frozen python slurm/h40-convergence-mutations.py

echo "== the build, the tree and H26's tables"
$M download build --revision 0f4e970
$M download tree
$M longevity dated-tree
$M adapt longevity-traits
$M adapt longevity-pairs
# a second trait and pairs folder, for control 4: the same steps again, compared with the committed results/h26
$M adapt longevity-traits --out "$R"
$M adapt longevity-pairs --out "$R"
for C in Mammalia Aves; do $M adapt longevity-selection-prep --class "$C"; done

echo "== H40's inputs"
for C in Mammalia Aves; do $M adapt convergence-prep --class "$C" --work "$W"; done

echo "== the runs: IQ-TREE once per class, then csubst on each arm"
for C in Mammalia Aves; do
  for A in trait control; do
    echo "-- $C $A"
    $M adapt convergence-run --class "$C" --arm "$A" --work "$W" --threads "$T"
  done
done

echo "== the controls; they decide the exit"
$UV run --frozen python slurm/h40-controls.py "$W" "$R" "$W/pgk"

echo "== the readout"
$M adapt convergence-readout --work "$W"
