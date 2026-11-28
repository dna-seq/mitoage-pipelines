#!/bin/bash
# H37 part C, step 1: one alignment and one set of branch lengths per protein, on one fixed topology, for the
# mitochondrial aminoacyl-tRNA synthetases and for the nuclear proteins of H5's set (its complex subunits, its
# matrix enzymes and its cytosolic controls), so that part C's synthetase rates and the rates its bar compares
# against are measured on the same branches. **No rate and no pairing is computed here**: this job makes the
# alignments, the topology and the branch lengths, and nothing it writes answers the hypothesis.
#
# The gene set is not written down in this job. It is read again from the NCBI answer part C recorded
# (`mitoport synthetases --xml`), and the table it produces is compared with the one committed in
# results/h37/partC/synthetases.tsv: if NCBI's records moved, the job says so and fails rather than quietly
# testing a different set. The isoform anchor is `longest` (see results/h37/partC/README.md and desk #100);
# `first` stays the default of `mitoport select`, so no earlier run's number moves.
#
# HARS2 is deliberately left in the ortholog folder. `mitoport align` drops a gene that misses more than 12 % of
# the species most genes have, and HARS2 reaches 38 of H5's 62 mammals, so the completeness rule should drop it on
# its own. The job prints which genes were dropped: that print, not this comment, is what decides it.
#
# CPU only. On the login node, from the root of a fresh clone of main (the network is needed there, not in the job):
#   uv sync --frozen
#   uv run --frozen mitoage download build --revision 446dad6...        # H27's build, the one H37 part A read
#   uv run --frozen mitoage download tree
#   # the ortholog sets, copied from the downloads part C and H5 already made (NCBI's sets change with every
#   # annotation release, so they are reused rather than fetched again):
#   mkdir -p data/input/ncbi-partC
#   cp -r "$PARTC_DOWNLOADS"/* data/input/ncbi-partC/                   # the 18 synthetases, 2026-11-28
#   for g in $(uv run --frozen python -c 'from mitoage_pipelines.genes import NUCLEAR; print(*NUCLEAR)'); do \
#     cp -r "$H5_DOWNLOADS/$g" data/input/ncbi-partC/; done             # H5's 62 nuclear ortholog sets
#   mkdir -p slurm/logs && sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,H37_TOOLS=<folder with mafft and iqtree>,PARTC_XML=<the recorded NCBI answer> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h37-partC-align.sbatch
#
# --time is sized from a measurement, not invented: MAFFT L-INS-i with one thread on WARS2 (183 sequences of about
# 400 residues) took 21 s on this machine's login node. L-INS-i's cost grows with the square of the length, the
# longest gene here is about 1,000 residues, and there are 80 nuclear ortholog sets, which puts the alignments near an hour
# and under two; IQ-TREE on a fixed topology of 57 tips is minutes per gene. Six hours leaves room for both.
#SBATCH --job-name=mitoage-h37-partC-align
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${H37_TOOLS:?set H37_TOOLS to the folder that holds mafft and iqtree}"
: "${PARTC_XML:?set PARTC_XML to the NCBI answer part C recorded, so the gene set is read from the same bytes}"
export PATH="$H37_TOOLS:$PATH" UV_NO_SYNC=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
P=data/interim/mitoport/partC
N=data/input/ncbi-partC
FAIL=0
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
echo "build: $(sha256sum data/input/mitoage/species.parquet | cut -c1-12) species.parquet"
mafft --version 2>&1 | head -1
iqtree --version 2>&1 | head -1
echo "ortholog sets: $(ls "$N" | wc -l)"
mkdir -p "$P"

# 1. the tests of part C's two guards, then each guard broken in turn: both need the code only
$UV run --frozen pytest -q -p no:cacheprovider tests/test_synthetases.py tests/test_select_anchor.py
$UV run --frozen python slurm/h37-partC-mutations.py

# 2. the gene set, read again from the recorded NCBI answer and compared with the committed table
$M mitoport synthetases --out "$P/synthetases.tsv" --xml "$PARTC_XML"
if diff -u results/h37/partC/synthetases.tsv "$P/synthetases.tsv"; then
  echo "the gene set is the one committed on 2026-11-28"
else
  echo "THE GENE SET MOVED: NCBI's records no longer give the committed table"; FAIL=1
fi

# 3. the ortholog folders are exactly the genes that table uses, plus H5's nuclear set
$UV run --frozen python -I slurm/h37-partC-genes.py "$P/synthetases.tsv" "$N" || FAIL=1

# 4. the dated species tree, which fixes the topology
$M longevity dated-tree

# 5. one protein and coding sequence per species and gene, the isoform anchored on the longest human protein
$M mitoport select --ncbi "$N" --out "$P/sel" --class Mammalia --anchor longest

# 6. alignments, the completeness rule, the pruned topology. One MAFFT thread: with more, MAFFT's iterative
#    refinement is not repeatable run to run, and part C's pairing has to be reproducible from this commit.
$M mitoport align --sel "$P/sel" --mafft-dir "$P/mafft" --aln-dir "$P/aln" --topology "$P/topology.nwk" \
  --genes "$P/genes.txt" --species "$P/species.txt" --threads 1
echo "genes in the matrix: $(wc -l < "$P/genes.txt"); species: $(wc -l < "$P/species.txt")"

# 7. branch lengths per protein on that one topology
$M mitoport branch-lengths --aln-dir "$P/aln" --topology "$P/topology.nwk" --genes "$P/genes.txt" \
  --bl-dir "$P/bl" --threads "$SLURM_CPUS_PER_TASK" --seed 20261128

# 8. what the next step reads, named by its bytes
sha256sum "$P/synthetases.tsv" "$P/topology.nwk" "$P/genes.txt" "$P/species.txt" | sed 's/  /\t/'
cat "$P"/aln/*.faa | sha256sum | sed 's/-/all alignments/'
cat "$P"/bl/*.treefile | sha256sum | sed 's/-/all branch-length trees/'
echo "checks failed: $FAIL"
exit $FAIL
