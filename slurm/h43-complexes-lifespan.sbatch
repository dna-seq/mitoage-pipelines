#!/bin/bash
# H43: does the mito-nuclear coupling of complexes I and V depend on lifespan?
#
# RM11's last item. H41 asked this of complex IV (control passed, primary null) and H41 already scored
# complex III, whose nine nuclear proteins were in its matrix all along. Complexes I and V were never asked,
# because H5's 62-gene set carries neither their nuclear subunits nor their mitochondrial series as a group.
#
# The reading is fixed in docs/HYPOTHESES.md (H43), committed before the code was written. It includes a
# positive control per complex that can fail — each complex's per-species score must beat the cytosolic
# controls' — and Holm over the two primaries. `complexes-lifespan` also asserts that the per-branch terms
# average back to erc.tsv, that no protein under test sits in the cytosolic control group, and that each
# complex's mitochondrial series is complete; it refuses to write a score where any of those does not hold.
#
# This is H5's chain over a wider gene set: H5's 62 genes plus the 37 complex I and 15 complex V nuclear
# subunits, whose ortholog folders H19 already downloaded. Nothing is fetched from the network.
#
# Timing: H41's job 6732850 built the same chain over 62 genes in 15 minutes on 8 CPUs. This set is 114
# genes over the same species, so --time is sized at 2 hours, about four times that measured rate.
#
# CPU only. From the root of a fresh clone of main whose data/input holds the build, the dated tree and the
# combined ortholog folders as `data/input/ncbi-h43`:
#   mkdir -p slurm/logs && sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,H37_TOOLS=<folder with mafft and iqtree> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h43-complexes-lifespan.sbatch
#SBATCH --job-name=mitoage-h43-complexes-lifespan
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${H37_TOOLS:?set H37_TOOLS to the folder that holds mafft and iqtree}"
export PATH="$H37_TOOLS:$PATH" UV_NO_SYNC=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
P=data/interim/mitoport/h43
N=data/input/ncbi-h43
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
  --genes "$P/genes.txt" --species "$P/species.txt" --threads 1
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
echo "== H41's readout on the wider matrix (complex IV, same species and control set as I and V)"
$M mitoport coupling-lifespan --genes "$P/genes.txt" --bl-dir "$P/bl" --erc "$P/erc.tsv" \
  --out "$P/coupling_lifespan_wide.tsv" --complexes-i-and-v

echo "== H43"
$M mitoport complexes-lifespan --genes "$P/genes.txt" --bl-dir "$P/bl" --erc "$P/erc.tsv" \
  --out "$P/complexes_lifespan.tsv"
sha256sum "$P/erc.tsv" "$P/complexes_lifespan.tsv" "$P/complexes_lifespan_controls.tsv" \
  "$P/coupling_lifespan_wide.tsv" "$P/genes.txt" "$P/species.txt" | sed 's/  /\t/'
