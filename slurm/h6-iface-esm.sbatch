#!/bin/bash
# H6 / RM11: the embedding side of the interface test, for complexes IV and III, on the rebuilt embeddings.
# Registered before the run in `results/h6/iface-esm-registration.md`, which is what the numbers are read
# against. Nothing here chooses a reading.
#
# `mitoport iface` is rerun with the contact maps, alignments, build and tree of the H14 run and with --esm
# pointing at the folder job 6680785 wrote; the H14 run passed --skip-esm, so its esm_ columns are empty.
# The seq_ columns come out of this run too and are its positive control: they must reproduce the published
# medians, which the registration names.
#
# Complexes I and V are not asked: the embedding set covers H5's 62 genes, which hold no subunit of either.
#
# CPU only. On the login node, from the root of a fresh clone of main:
#   uv sync --frozen
#   mkdir -p slurm/logs && sbatch --partition=compute --account=<account> --nice=100 \
#     --export=ALL,H6_RUN=<the H14 run folder>,H6_ESM=<the rebuilt embeddings folder> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h6-iface-esm.sbatch
#SBATCH --job-name=mitoage-h6-iface-esm
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
# The same work the H14 job did for these two complexes took well under an hour of its six; the embedding
# distances add a memory-mapped read of a 5.9 GB array per position set. Three hours leaves room.
#SBATCH --time=03:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
# no apostrophe in the messages below: bash reads a single quote inside ${...} as opening a quoted region,
# even within double quotes, and the whole script then fails to parse (job 6671677 died of it in one second)
: "${H6_RUN:?set H6_RUN to the H14 contact-map run folder, which holds data/interim/mitoport and data/input}"
: "${H6_ESM:?set H6_ESM to the folder holding the rebuilt nuclear and the published mt13 embedding files}"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK POLARS_MAX_THREADS=$SLURM_CPUS_PER_TASK
UV=${UV:-uv}
M="$UV run --frozen mitoage"
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
I="$H6_RUN/data/interim/mitoport"; B="$H6_RUN/data/input/mitoage"; T="$H6_RUN/data/interim/tree/dated.nwk"
for p in "$I/iface/sites.tsv" "$I/iface-III/sites.tsv" "$I/iface_aln" "$B/species.parquet" "$T"; do
  [ -e "$p" ] || { echo "missing $p"; exit 1; }
done
for f in nuclear mt13; do
  [ -f "$H6_ESM/$f-esm2_650m.residues.npy" ] || { echo "missing $H6_ESM/$f-esm2_650m.residues.npy"; exit 1; }
done
sha256sum "$H6_ESM"/nuclear-esm2_650m.index.parquet "$H6_ESM"/mt13-esm2_650m.index.parquet

$UV run --frozen pytest -q -p no:cacheprovider tests/test_iface_structure.py

for c in IV III; do
  W="$I/iface"; O="data/output/mitoport/esm-IV"
  if [ "$c" = III ]; then W="$I/iface-III"; O="data/output/mitoport/esm-III"; fi
  echo "=== complex $c"
  $M mitoport iface --complex "$c" --work "$W" --nucaln "$I/iface_aln" --build "$B" --tree "$T" \
    --esm "$H6_ESM" --cif "$H6_RUN/data/input/pdb/$( [ "$c" = IV ] && echo 5Z62 || echo 5XTE ).cif" --out "$O"
  sha256sum "$O/coupling.tsv"
done

# the reading is the registration's; this only prints the medians it names, for both measures
$UV run --frozen python - <<'PY'
import pandas as pd
from scipy import stats
for cx, folder in (("IV", "data/output/mitoport/esm-IV"), ("III", "data/output/mitoport/esm-III")):
    t = pd.read_csv(f"{folder}/coupling.tsv", sep="\t")
    print(f"\n=== complex {cx}: {len(t)} proteins")
    print(t.groupby("group")[["seq_excess_mt", "esm_excess_mt", "seq_excess_nuc", "esm_excess_nuc"]]
          .median().round(4).to_string())
    print(t.groupby("group")[["esm_excess_mt"]].count().rename(columns={"esm_excess_mt": "with an esm value"}).to_string())
    ctrl = t[t.group == "cytosolic control"]
    part = t[t.group == f"complex {cx} partner"]
    for col in ("seq_excess_mt", "esm_excess_mt", "seq_excess_nuc", "esm_excess_nuc"):
        a, b = part[col].dropna(), ctrl[col].dropna()
        if len(a) >= 5 and len(b) >= 5:
            u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            print(f"  {col}: partner median {a.median():+.4f} (n={len(a)}) against controls {b.median():+.4f} "
                  f"(n={len(b)}), Mann-Whitney p = {p:.3g}")
        else:
            print(f"  {col}: not read, {len(a)} partner and {len(b)} control proteins have a value")
PY
