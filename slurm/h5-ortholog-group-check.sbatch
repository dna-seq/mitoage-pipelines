#!/bin/bash
# Does the ortholog-folder fix of 2026-11-28 move H5's published numbers?
#
# `mitoport select` used to read every protein in an NCBI ortholog folder, whichever gene it belonged to. Five of
# the 62 mammal folders H5 and H14 ran on hold a second gene, and under the anchor those runs used (`first`) two of
# them anchored on it: RBP4 on POLR2D, TXN on TXN2. Both are cytosolic controls, not test proteins, so the result
# they feed is the control side of "the complex's subunits couple more than the controls". Whether that matters is
# a number, not an opinion, so this job measures it instead of leaving it to be argued.
#
# It reruns H5's whole chain on the same 62 ortholog folders, with the **published anchor** (`first`, the default)
# and nothing else changed but the fix, and prints the per-protein correlations beside H5's published ones. The
# anchor is deliberately not touched here: this job answers one question, and mixing the two changes would make
# neither answerable. Desk #100 is the anchor's question.
#
# Two sources of difference are expected and are not the fix: MAFFT with more than one thread is not repeatable,
# and H5's published alignments were made with four. This job uses one thread, and H5's own rerun of 2026-11-15
# already measured that noise on the published run — 60 of 62 proteins identical, one correlation moving in the
# third decimal (UQCRQ, +0.565 to +0.572). Anything of that size here is noise; the two contaminated controls are
# what to read.
#
# CPU only. On the login node, from the root of a fresh clone of main whose data/input holds the build, the dated
# tree and H5's 62 mammal ortholog folders as `data/input/ncbi-h5`:
#   mkdir -p slurm/logs && sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,H37_TOOLS=<folder with mafft and iqtree>,H5_ERC=<H5's run folder, for the comparison> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h5-ortholog-group-check.sbatch
#SBATCH --job-name=mitoage-h5-group-check
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${H37_TOOLS:?set H37_TOOLS to the folder that holds mafft and iqtree}"
# no apostrophe in the message below: bash reads a single quote inside ${...} as opening a quoted region, even
# within double quotes, and the whole script then fails to parse (seen here, job 6671677, FAILED in one second)
: "${H5_ERC:?set H5_ERC to the published H5 run folder, which holds erc.tsv, genes.txt and species.txt}"
export PATH="$H37_TOOLS:$PATH" UV_NO_SYNC=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
P=data/interim/mitoport/h5check
N=data/input/ncbi-h5
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
echo "build: $(sha256sum data/input/mitoage/species.parquet | cut -c1-12) species.parquet"
mafft --version 2>&1 | head -1
echo "ortholog folders: $(find "$N" -maxdepth 1 -mindepth 1 -type d | wc -l)"
mkdir -p "$P"

$UV run --frozen pytest -q -p no:cacheprovider tests/test_select_ortholog_group.py tests/test_select_anchor.py
$UV run --frozen python slurm/h37-partC-mutations.py

$M longevity dated-tree
# the published anchor, not the new one: this job isolates the ortholog-folder fix
$M mitoport select --ncbi "$N" --out "$P/sel" --class Mammalia
$M mitoport align --sel "$P/sel" --mafft-dir "$P/mafft" --aln-dir "$P/aln" --topology "$P/topology.nwk" \
  --genes "$P/genes.txt" --species "$P/species.txt" --threads 1
echo "genes in the matrix: $(wc -l < "$P/genes.txt"); species: $(wc -l < "$P/species.txt")"
$M mitoport branch-lengths --aln-dir "$P/aln" --topology "$P/topology.nwk" --genes "$P/genes.txt" \
  --bl-dir "$P/bl" --threads "$SLURM_CPUS_PER_TASK" --seed 20261128
$M mitoport erc --genes "$P/genes.txt" --bl-dir "$P/bl" --out "$P/erc.tsv"

echo "== H5's published table against this one"
$UV run --frozen python -I slurm/h5-ortholog-group-compare.py "$H5_ERC/erc.tsv" "$P/erc.tsv" \
  "$H5_ERC/species.txt" "$P/species.txt"
sha256sum "$P/erc.tsv" "$P/genes.txt" "$P/species.txt" | sed 's/  /\t/'
