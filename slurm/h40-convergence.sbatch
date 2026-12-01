#!/bin/bash
# H40 (RM12 step 5): convergent codon substitutions on the branches where long life arose, registered in
# results/h40/registration.md. On the login node, from the root of a fresh clone of main (the network is needed
# here, not in the job: the compute partition reaches nothing):
#   uv sync --frozen
#   uv run --frozen mitoage download build --revision 0f4e970
#   uv run --frozen mitoage download tree --ref 03c0949   # the site commit the registration names;
#       its phylogeny.json is byte for byte the one on main as this was written, and pinning says so
#   mkdir -p slurm/logs && CSUBST_BIN=<bin of an environment with csubst 1.19.0 and iqtree 3.1.4> \
#     sbatch --partition=compute --account=<account> --comment '<seat=...; what=...; eta=...; cuda=->' \
#     slurm/h40-convergence.sbatch
# The tests and the 18 breaks run first, then the inputs are rebuilt, then IQ-TREE once per class and
# `csubst analyze` on each of the two arms, then the controls, which decide the exit, and only then the readout.
# The time limit is sized from the timing probe of 2026-12-01 (job 6682539, 202 mammal tips x 3,614 codons, 16
# threads): IQ-TREE 2,048 s per class; the first `csubst analyze` of a class 2,456 s, of which 2,396 s is reading
# the 350 MB .state file; a second one in the same job 90 s, the file being warm; the arity-2 table 58 s; and
# 5.6 s per clade permutation, so 1000 of them take about 5,600 s per arm. That is ~4.4 h a class, ~9.5 h in all,
# and the limit below is twice it. The two arms of a class run back to back on purpose: the second reads a warm
# state file. Peak memory was 15.6 GB.
#SBATCH --job-name=mitoage-h40-convergence
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=20:00:00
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
# the two downloads are the submitter's step, above: the job refuses rather than running on a partial input
for F in data/input/mitoage/genome_features.parquet data/input/mitoage-site/phylogeny.json; do
  [ -e "$F" ] || { echo "missing $F: run the two download steps named at the top of this file first"; exit 1; }
done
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
