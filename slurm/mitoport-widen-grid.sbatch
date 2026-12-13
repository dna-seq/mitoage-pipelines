#!/bin/bash
# RM11, after desk #182: measure what a looser matrix rule buys in species, before anything is registered.
#
# The mito-nuclear tests stop at the number of species that have every gene of the matrix, and that number
# is set by two thresholds of `mitoage mitoport align`: a species is in the core when it has at least
# `--core-share` of the nuclear genes, and a gene is dropped when it is missing more than `--drop-share` of
# the core. Every published run used 0.9 and 0.12. This job runs `align` over a grid of the two and prints
# each setting's species count. **It reads nothing and answers no hypothesis**: no branch lengths, no rates,
# no lifespan. The entry for whatever run follows is written after these counts exist, not before.
#
# The first point of the grid is the published pair, which has to reproduce the species count of the run
# being widened; if it does not, the inputs are not the ones that run used and the job says so by printing a
# different number. That point also writes the MAFFT alignments, and every later point reuses them
# (--reuse-mafft), so the grid costs one alignment pass and then seconds.
#
# CPU only. On the login node, from the root of a fresh clone of main:
#   uv sync --frozen
#   mkdir -p slurm/logs
#   sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,WIDEN_TOOLS=<folder holding mafft>,WIDEN_SEL=<the folder of selections to align>,\
#WIDEN_BUILD=<the build folder>,WIDEN_TREE=<the dated tree> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/mitoport-widen-grid.sbatch
#
# --time is sized from a measurement, not invented: the same 114 selections aligned in 33 minutes on this
# partition (one `align` run, 2026-12-11). The grid adds one filtering pass per point, which is seconds.
# Two hours is that with room for a slower node.
#SBATCH --job-name=mitoage-widen-grid
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${WIDEN_TOOLS:?set WIDEN_TOOLS to the folder that holds mafft}"
: "${WIDEN_SEL:?set WIDEN_SEL to the folder of selections (<GENE>.faa) to align}"
: "${WIDEN_BUILD:?set WIDEN_BUILD to the MitoAge build folder}"
: "${WIDEN_TREE:?set WIDEN_TREE to the dated species tree}"
export PATH="$WIDEN_TOOLS:$PATH"
mkdir -p slurm/logs out/widen/mafft out/widen/aln
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
echo "selections: $(ls "$WIDEN_SEL"/*.faa | wc -l)"

run () {   # core_share drop_share reuse
  echo "=== core-share $1 drop-share $2 ==="
  uv run --frozen mitoage mitoport align \
    --build "$WIDEN_BUILD" --sel "$WIDEN_SEL" --tree "$WIDEN_TREE" \
    --mafft-dir out/widen/mafft --aln-dir out/widen/aln \
    --topology "out/widen/topology-$1-$2.nwk" --genes "out/widen/genes-$1-$2.txt" \
    --species "out/widen/species-$1-$2.txt" --threads "$SLURM_CPUS_PER_TASK" \
    --core-share "$1" --drop-share "$2" $3
}

# The published pair first, which also writes the alignments the rest reuse.
run 0.9 0.12 --realign
# Then the grid. Dropping more genes is what buys species back, so drop_share goes down, not up; core_share
# is varied beside it because the two only move the matrix together.
for core in 0.9 0.8 0.7; do
  for drop in 0.12 0.08 0.05 0.02 0.0; do
    [ "$core" = "0.9" ] && [ "$drop" = "0.12" ] && continue   # already run above
    run "$core" "$drop" --reuse-mafft
  done
done
echo "=== counts ==="
for f in out/widen/species-*.txt; do echo "$(basename "$f") $(wc -l < "$f")"; done
