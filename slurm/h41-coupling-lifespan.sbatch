#!/bin/bash
# H41: does complex IV's mito-nuclear coupling depend on lifespan?
#
# RM11's open item. H5 showed that complex IV's nuclear subunits change rate on the same branches as the
# mitochondrial COX genes and the cytosolic controls do not. This asks whether the strength of that coupling
# differs with lifespan, by decomposing H5's own Spearman correlation into one term per branch and reading
# the terminal branches, whose species have a lifespan.
#
# The reading is fixed in docs/HYPOTHESES.md (H41), committed before the code was written. It includes a
# positive control that can fail: complex IV's per-species score must beat the cytosolic controls' across
# species, or no lifespan number is read at all. `coupling-lifespan` also asserts that the per-branch terms
# average back to erc.tsv and refuses to write a score that does not.
#
# It rebuilds H5's chain with the ortholog-folder fix of 2026-11-28 and the published anchor (`first`), the
# same way slurm/h5-ortholog-group-check.sbatch does, because the branch-length trees are not committed.
#
# CPU only. From the root of a fresh clone of main whose data/input holds the build, the dated tree and
# H5's 62 mammal ortholog folders as `data/input/ncbi-h5`:
#   mkdir -p slurm/logs && sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,H37_TOOLS=<folder with mafft and iqtree> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h41-coupling-lifespan.sbatch
#SBATCH --job-name=mitoage-h41-coupling-lifespan
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${H37_TOOLS:?set H37_TOOLS to the folder that holds mafft and iqtree}"
export PATH="$H37_TOOLS:$PATH" UV_NO_SYNC=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
P=data/interim/mitoport/h41
N=data/input/ncbi-h5
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
echo "build: $(sha256sum data/input/mitoage/species.parquet | cut -c1-12) species.parquet"
mafft --version 2>&1 | head -1
echo "ortholog folders: $(find "$N" -maxdepth 1 -mindepth 1 -type d | wc -l)"
mkdir -p "$P"

$UV run --frozen pytest -q -p no:cacheprovider tests/test_coupling_lifespan.py \
  tests/test_select_ortholog_group.py tests/test_select_anchor.py

$M longevity dated-tree
$M longevity controls
$M mitoport select --ncbi "$N" --out "$P/sel" --class Mammalia
$M mitoport align --sel "$P/sel" --mafft-dir "$P/mafft" --aln-dir "$P/aln" --topology "$P/topology.nwk" \
  --genes "$P/genes.txt" --species "$P/species.txt" --threads 1
echo "genes in the matrix: $(wc -l < "$P/genes.txt"); species: $(wc -l < "$P/species.txt")"
$M mitoport branch-lengths --aln-dir "$P/aln" --topology "$P/topology.nwk" --genes "$P/genes.txt" \
  --bl-dir "$P/bl" --threads "$SLURM_CPUS_PER_TASK" --seed 20261204
$M mitoport erc --genes "$P/genes.txt" --bl-dir "$P/bl" --out "$P/erc.tsv"

echo "== H41"
$M mitoport coupling-lifespan --genes "$P/genes.txt" --bl-dir "$P/bl" --erc "$P/erc.tsv" \
  --out "$P/coupling_lifespan.tsv"
sha256sum "$P/erc.tsv" "$P/coupling_lifespan.tsv" "$P/genes.txt" "$P/species.txt" | sed 's/  /\t/'
