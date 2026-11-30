#!/bin/bash
# H37 part C, step 2: the tRNA side of the pairing. Part A's mitochondrial tRNA alignments are cut down to the
# species of part C's matrix and to the columns at least half of them fill, and branch lengths are estimated for
# each on the **same** topology the proteins were measured on, so a tRNA's rate and its synthetase's rate are
# rates over the same branches. **No rate, no correlation and no null is computed here.**
#
# The alignments are part A's, not new ones (results/h37/partC/README.md, the choices of 2026-11-29): a fresh
# alignment of the matrix's species alone would make part A's and part C's numbers two measurements of the same
# gene. Every file is checked against the SHA-256 part A recorded in its alignments.tsv, and the step refuses a
# file that moved rather than quietly measuring different bytes.
#
# One model for every tRNA (GTR+G4), never a model search: letting IQ-TREE choose per gene would put part of the
# pairing on that choice and the 22 tRNAs would not be measured the same way.
#
# The floor is 20 variable columns among the kept ones, fixed on 2026-11-29 before any rate existed. tRNA-Met has
# 19 and is therefore not assessed as a pair; part C tests 16 pairs, and Met is computed afterwards as a declared
# sensitivity. It is still measured: the denominator registered on 2026-11-29 is the mean of all 22 tRNAs, and a
# gene too noisy to carry a correlation of its own adds noise and no bias to a mean over 22. The job prints every
# gene with what it is used for: that print, not this comment, is the record.
#
# CPU only, and small: 21 alignments of about 70 columns over 59 tips on a fixed topology.
#
# On the login node, from the root of a fresh clone of main (the network is needed there, not in the job):
#   uv sync --frozen
#   mkdir -p slurm/logs && sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,H37_TOOLS=<folder with iqtree>,PARTA_RNA=<part A's rna/ folder>,\
# PARTA_TABLE=<part A's alignments.tsv>,PARTC_RUN=<part C's data/interim/mitoport/partC> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h37-partC-trna.sbatch
#
# --time is sized from a measurement, not invented: IQ-TREE on part C's fixed 59-tip topology took about a minute
# per protein alignment of several hundred columns (job 6670953, 84 genes in under two hours with 8 threads). A
# tRNA is about 70 columns, so 21 of them are minutes; one hour leaves room for a slow start.
#SBATCH --job-name=mitoage-h37-partC-trna
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${H37_TOOLS:?set H37_TOOLS to the folder that holds iqtree}"
# no apostrophe in the messages below: bash reads a single quote inside ${...} as opening a quoted region, even
# within double quotes, and the whole script then fails to parse (job 6671677 died of it in one second)
: "${PARTA_RNA:?set PARTA_RNA to the rna folder of H37 part A, which holds one nt.fasta per tRNA gene}"
: "${PARTA_TABLE:?set PARTA_TABLE to the alignments.tsv of part A, whose SHA-256 each file is checked against}"
: "${PARTC_RUN:?set PARTC_RUN to the run folder of part C, which holds species.txt and topology.nwk}"
export PATH="$H37_TOOLS:$PATH" UV_NO_SYNC=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
P=data/interim/mitoport/partC
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
iqtree --version 2>&1 | head -1
mkdir -p "$P"

# 1. the step's guards, each broken in turn by the tests: a moved file, a missing species, a gene under the floor
$UV run --frozen pytest -q -p no:cacheprovider tests/test_trna_alignments.py

# 2. part C's species and topology, taken from the run that made them and named by their bytes, so this job
#    measures the tRNAs on the matrix the proteins were measured on and not on a later one
cp "$PARTC_RUN/species.txt" "$PARTC_RUN/topology.nwk" "$P/"
sha256sum "$P/species.txt" "$P/topology.nwk" | sed 's/  /\t/'

# 3. the alignments, cut to those species and to the columns half of them fill; every gene printed, with what
#    it is used for. Measured and assessed differ: the registered denominator is the mean of all 22 tRNAs, so a
#    gene under the floor is still measured and still enters that mean; the floor decides only the pairs tested.
$M mitoport trna-alignments --rna-dir "$PARTA_RNA" --table "$PARTA_TABLE" --species "$P/species.txt" \
  --out "$P/trna-aln" --genes "$P/trna-genes.txt" --measured "$P/trna-measured.txt"
echo "tRNA genes measured: $(wc -l < "$P/trna-measured.txt"); assessed: $(wc -l < "$P/trna-genes.txt")"

# 4. branch lengths per tRNA on that one topology, the same command and the same seed the proteins had, over
#    every measured gene, because the mean they are scaled by needs them all
$M mitoport branch-lengths --aln-dir "$P/trna-aln" --topology "$P/topology.nwk" --genes "$P/trna-measured.txt" \
  --bl-dir "$P/trna-bl" --threads "$SLURM_CPUS_PER_TASK" --seed 20261128 --suffix .fna

# 5. what the pairing will read, named by its bytes
sha256sum "$P/trna-genes.txt" "$P/trna-measured.txt" | sed 's/  /\t/'
cat "$P"/trna-aln/*.fna | sha256sum | sed 's/-/all tRNA alignments/'
cat "$P"/trna-bl/*.treefile | sha256sum | sed 's/-/all tRNA branch-length trees/'
