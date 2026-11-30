#!/bin/bash
# H37 part C, step 3: the pairing itself, and the only step of part C that answers anything.
#
# Per branch, each synthetase's relative rate (its scaled branch length over the nuclear background, the mean of
# H5's cytosolic controls) against its own tRNA's relative rate (its scaled branch length over the mean of the 22
# mitochondrial tRNAs), Spearman over the branches `erc` keeps. Then the exhaustive null: each synthetase against
# every other tested amino acid's tRNA set, no sampling and no seed. Then the mirror null, each tRNA against the
# other synthetases, as a symmetry check on the machinery and not a second test.
#
# Every choice this rests on was fixed in results/h37/partC/README.md before any rate existed, on 2026-11-29 and
# 2026-11-30. Nothing here chooses anything: the module is written to those words, the job only runs it.
#
# The step reads two runs and mixes nothing: the proteins' branch lengths from part C step 1, the tRNAs' from
# step 2, both on the one topology step 1 fixed. It refuses a gene whose tree is missing rather than quietly
# testing fewer pairs, and refuses a tRNA assessed without being measured.
#
# No network. Minutes of one core: 84 trees and 22 trees read, then correlations over 16 by 16.
#
# On the login node, from the root of a fresh clone of main:
#   uv sync --frozen
#   mkdir -p slurm/logs && sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,PARTC_PROT=<step 1 run folder>,PARTC_TRNA=<step 2 run folder> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h37-partC-pairing.sbatch
#SBATCH --job-name=mitoage-h37-partC-pairing
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${PARTC_PROT:?set PARTC_PROT to the step 1 run folder, which holds genes.txt, bl and synthetases.tsv}"
: "${PARTC_TRNA:?set PARTC_TRNA to the step 2 run folder, which holds trna-genes.txt, trna-measured.txt, trna-bl}"
export UV_NO_SYNC=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
O=data/interim/mitoport/partC
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
mkdir -p "$O"

# 1. the module's guards, each broken in turn by the tests, and the planted fixture it must read back
$UV run --frozen pytest -q -p no:cacheprovider tests/test_pairing.py tests/test_trna_alignments.py

# 2. the two runs this reads, named by their bytes, so the result says which inputs made it
sha256sum "$PARTC_PROT/genes.txt" "$PARTC_PROT/species.txt" "$PARTC_PROT/topology.nwk" \
  "$PARTC_TRNA/trna-genes.txt" "$PARTC_TRNA/trna-measured.txt" "$PARTC_PROT/synthetases.tsv" | sed 's/  /\t/'
cat "$PARTC_PROT"/bl/*.treefile | sha256sum | sed 's/-/all protein branch-length trees/'
cat "$PARTC_TRNA"/trna-bl/*.treefile | sha256sum | sed 's/-/all tRNA branch-length trees/'
if ! cmp -s "$PARTC_PROT/topology.nwk" "$PARTC_TRNA/topology.nwk"; then
  echo "THE TWO RUNS DO NOT SHARE A TOPOLOGY: the rates would not be over the same branches"; exit 1
fi

# 3. the pairing, its exhaustive null and its mirror
$M mitoport pairing --genes "$PARTC_PROT/genes.txt" --bl-dir "$PARTC_PROT/bl" \
  --trna-genes "$PARTC_TRNA/trna-genes.txt" --trna-measured "$PARTC_TRNA/trna-measured.txt" \
  --trna-bl-dir "$PARTC_TRNA/trna-bl" --table "$PARTC_PROT/synthetases.tsv" --out "$O/pairing.tsv"

sha256sum "$O/pairing.tsv" "$O/nulls.tsv" | sed 's/  /\t/'
