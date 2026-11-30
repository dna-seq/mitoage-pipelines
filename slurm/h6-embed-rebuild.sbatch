#!/bin/bash
# H6 / RM11: rebuild the nuclear per-residue ESM-2 embeddings from sequences the fixed `mitoport select` writes,
# so the esm_ side of `mitoport iface` has a null that is not wrong by construction. The published copy was
# computed before the ortholog-folder fix of 2026-11-28 and holds TXN2 for TXN and POLR2D for RBP4
# (`results/h6/embeddings-gene-check.txt`).
#
# Only the nuclear set is rebuilt. The mitochondrial thirteen were read from the build's own alignments, which no
# NCBI ortholog folder touches, and their index is exactly 184 species x 13 genes; the defect cannot reach them.
# The published mt13 files are copied in beside the new nuclear ones, because `iface` reads both from one folder.
#
# The anchor stays 'first', the published choice, so the gene-group fix is the only variable, as in the rate
# table's own rerun (job 6671678).
#
# On the login node, from the root of a fresh clone of main (network is needed there, not in the job):
#   UV_PROJECT_ENVIRONMENT=.venv-fold uv sync --frozen --group fold --group dev
#   uv run --frozen mitoage download build --revision 446dad61883937075ec0c7e1f3f8135f2962a1cf
#   uv run --frozen mitoage download orthologs                       # H5's 62 genes, mammals
#   uv run --frozen mitoage download prepared --topic residues       # 7.7 GB: the published mt13 and nuclear
#   UV_PROJECT_ENVIRONMENT=.venv-fold uv run --frozen --no-sync --group fold \
#     python -c "from transformers import AutoModel, AutoTokenizer as T; m='facebook/esm2_t33_650M_UR50D'; \
#       T.from_pretrained(m); AutoModel.from_pretrained(m)"
#   mkdir -p slurm/logs && sbatch --comment 'seat=mitoage/lead; what=H6 nuclear embeddings rebuilt on the fixed sequences; eta=?; cuda=?' slurm/h6-embed-rebuild.sbatch
# Submit from a shell where HF_HOME points at this machine's Hugging Face cache: the job refuses without it,
# and it runs offline. The job updates the comment with its real eta and its card once it has one.
#
# Restartable, which is what the requeue partition's allowance covers: each gene is checkpointed as it is
# embedded and a requeued run skips the genes already there.
#SBATCH --job-name=mitoage-h6-embed
#SBATCH --partition=GPUrequeue
#SBATCH --account=cluster
#SBATCH --constraint=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# 2.31M residues to embed. H12's job measured 1.3M residues in 260 s on an A100 (job 6488098), about 5,000 a
# second; an RTX 2080 Ti is some four times slower in fp32, so about half an hour of work. Four hours leaves room
# for a requeue and for a card taken late.
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
# the card is taken under the same node-local locks every GPU job of this repository uses, so two of ours never
# land on one card; the helper is named after the job that first needed it
H36_COMMENT_PREFIX='seat=mitoage/lead; what=H6 nuclear embeddings rebuilt on the fixed sequences'
H36_ETA=$(date -d '+75 minutes' +%FT%T%:z)      # half an hour of embedding at the rate above, and room around it
source slurm/h36-step3-card.sh
UV=${UV:-uv}
# no apostrophe in the message below: bash reads a single quote inside ${...} as opening a quoted region, even
# within double quotes, and the whole script then fails to parse (job 6671677 died of it in one second)
: "${HF_HOME:?set it to the Hugging Face cache of this machine, where the ESM-2 checkpoint was fetched}"
export UV_PROJECT_ENVIRONMENT=.venv-fold HF_HUB_OFFLINE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
R="$UV run --frozen --no-sync --group fold"
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
nvidia-smi --query-gpu=index,name,memory.used,memory.free --format=csv

PUB=data/input/embeddings            # where `download prepared --topic residues` put the published three
OUT=data/interim/mitoport/h6-embed   # the rebuilt folder `iface` will read
SEL=data/interim/mitoport/h6-sel     # the fixed sequences
: "${PUB:?}"
for f in mt13-esm2_650m.index.parquet mt13-esm2_650m.residues.npy mt13-esm2_650m.mean.npy; do
  [ -f "$PUB/$f" ] || { echo "missing $PUB/$f: run the download step named at the top of this file"; exit 1; }
done

# the tests and their breaks run before the card is held, so a broken checkout never waits for a GPU
$R pytest -q -p no:cacheprovider tests/test_mitoport_embed.py
$R python slurm/h6-embed-mutations.py

$R mitoage mitoport select --out "$SEL"
echo "fixed sequences: $(ls "$SEL"/*.faa | wc -l) genes"

take_card

mkdir -p "$OUT"
cp -n "$PUB"/mt13-esm2_650m.* "$OUT"/
$R mitoage mitoport embed --faa-dir "$SEL" --set nuclear --out "$OUT" \
  --work data/interim/mitoport/h6-embed-work --batch 4

# the two genes the fix was about must now be the right protein: the check exits non-zero if any gene differs
$R python slurm/h6-embeddings-gene-check.py "$OUT/nuclear-esm2_650m.index.parquet" "$SEL"
echo "the same check against the published index, which must still show its two:"
$R python slurm/h6-embeddings-gene-check.py "$PUB/nuclear-esm2_650m.index.parquet" "$SEL" || true

sha256sum "$OUT"/nuclear-esm2_650m.index.parquet "$OUT"/nuclear-esm2_650m.mean.npy
ls -l "$OUT"
