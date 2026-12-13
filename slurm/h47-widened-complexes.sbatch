#!/bin/bash
# H47: the mito-nuclear question on a matrix widened by giving up three genes.
#
# RM11, after desk #182 and the maintainer's "so looks widenening is cheap to do, do it" of 2026-12-13.
# H43's matrix fell to 46 species and complex IV's coupling -- the control that says a matrix can see
# coupling at all -- failed on it. A measurement that read nothing (results/rm11-widen/, job 6841022)
# showed that moving `align`'s gene-drop threshold from 0.12 to 0.08 gives up three more nuclear genes of
# 114 and raises the matrix to 60 species, above the 56 at which that control last passed.
#
# The reading is fixed in docs/HYPOTHESES.md (H47), committed before this file was written: the matrix, the
# ladder to 0.05 and 0.02 if the control still fails, the control that decides whether anything is read,
# Holm over the four complexes, the detectable effect at 60 species (|r| 0.355, an upper bound on
# sensitivity), and the requirement that the genes the widening gives up are recorded per complex.
#
# This job runs one rung of that ladder, the setting given in WIDEN_DROP_SHARE, and reads the control out
# loud at the end. It does not decide the next rung: the entry already fixes it, and the next rung is
# submitted as its own job so that each one's numbers exist on their own.
#
# Timing: H43's chain over the same 114 selections took 23 minutes on 8 CPUs before it failed at its last
# step, and the alignment pass alone took 33 minutes in job 6841022. This matrix has 14 more species and
# three fewer genes, so --time is sized at 3 hours, about three times that measured rate.
#
# CPU only. From the root of a fresh clone of main whose data/input holds the build, the dated tree and the
# ortholog folders:
#   mkdir -p slurm/logs && sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,H37_TOOLS=<folder with mafft and iqtree>,WIDEN_NCBI=<the ortholog folders>,\
#WIDEN_DROP_SHARE=0.08 \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h47-widened-complexes.sbatch
#SBATCH --job-name=mitoage-h47-widened
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${H37_TOOLS:?set H37_TOOLS to the folder that holds mafft and iqtree}"
export PATH="$H37_TOOLS:$PATH" UV_NO_SYNC=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
: "${WIDEN_NCBI:?set WIDEN_NCBI to the folder of ortholog folders}"
: "${WIDEN_DROP_SHARE:?set WIDEN_DROP_SHARE to this rung of the ladder: 0.08, then 0.05, then 0.02}"
P=data/interim/mitoport/h47-$WIDEN_DROP_SHARE
N="$WIDEN_NCBI"
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
echo "build: $(sha256sum data/input/mitoage/species.parquet | cut -c1-12) species.parquet"
mafft --version 2>&1 | head -1
# -L and the trailing slash: without them `find` will not descend an $N that is itself a symlink to a
# directory, nor see folders that are symlinks. Job 6757014 printed "ortholog folders: 0" while `select`
# was reading all 114 of them — a reporting line that sends the next reader chasing a failure that is not
# there. The count is a check on the input, so it has to count what the pipeline actually reads.
echo "ortholog folders: $(find -L "$N"/ -maxdepth 1 -mindepth 1 -type d | wc -l)"
mkdir -p "$P"

$UV run --frozen pytest -q -p no:cacheprovider tests/test_complexes_lifespan.py \
  tests/test_coupling_lifespan.py tests/test_select_ortholog_group.py tests/test_select_anchor.py

$M longevity dated-tree
$M longevity controls
$M mitoport select --ncbi "$N" --out "$P/sel" --class Mammalia
$M mitoport align --sel "$P/sel" --mafft-dir "$P/mafft" --aln-dir "$P/aln" --topology "$P/topology.nwk" \
  --genes "$P/genes.txt" --species "$P/species.txt" --threads 1 --drop-share "$WIDEN_DROP_SHARE"
echo "genes in the matrix: $(wc -l < "$P/genes.txt"); species: $(wc -l < "$P/species.txt")"
$M mitoport branch-lengths --aln-dir "$P/aln" --topology "$P/topology.nwk" --genes "$P/genes.txt" \
  --bl-dir "$P/bl" --threads "$SLURM_CPUS_PER_TASK" --seed 20261207
# --complexes-i-and-v on every step that reads the matrix, or they disagree. Without it this step sweeps
# the 52 subunits under test into the cytosolic control, and then the readout, which excludes them, cannot
# reproduce this table: job 6757014 failed its decomposition check at 0.1708 for exactly that reason.
$M mitoport erc --genes "$P/genes.txt" --bl-dir "$P/bl" --out "$P/erc.tsv" --complexes-i-and-v

# H41's own readout on the wider matrix, as a control on the matrix itself: complex IV's numbers are read
# here on the same species and the same clean control set as complexes I and V, so the three are
# comparable with each other. They are NOT comparable with H41's published numbers, which were read on a
# different species set (49, against this run's smaller matrix) — that comparison is made in the writeup,
# not by assuming the two runs measure the same thing.
echo "== the control that decides whether anything is read: complex IV on this matrix"
$M mitoport coupling-lifespan --genes "$P/genes.txt" --bl-dir "$P/bl" --erc "$P/erc.tsv" \
  --out "$P/coupling_lifespan_wide.tsv" --complexes-i-and-v

echo "== H47: every complex on the widened matrix"
$M mitoport complexes-lifespan --genes "$P/genes.txt" --bl-dir "$P/bl" --erc "$P/erc.tsv" \
  --out "$P/complexes_lifespan.tsv"
sha256sum "$P/erc.tsv" "$P/complexes_lifespan.tsv" "$P/complexes_lifespan_controls.tsv" \
  "$P/coupling_lifespan_wide.tsv" "$P/genes.txt" "$P/species.txt" | sed 's/  /\t/'

echo "== the control, read out loud =="
grep -iE "complex|control|p[_ ]?value" "$P/coupling_lifespan_wide.tsv" | head -20 || true
echo "== the genes the widening gave up (per the entry, to be recorded per complex) =="
comm -13 <(sort "$P/genes.txt") <(ls "$P/sel"/*.faa | xargs -n1 basename | sed 's/\.faa$//' | sort) || true
