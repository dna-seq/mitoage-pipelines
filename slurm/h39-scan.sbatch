#!/bin/bash
# H39 / RM16 step 4: the blind scan of every mitochondrial reading frame of 20 codons or more, six frames, all
# species, against the window and shuffle nulls of each candidate's own host gene.
#
# Registered before the run in `results/h39/registration.md`, which is what the numbers are read against, and
# which also fixes the window-null criterion H15 left open. Nothing here chooses a reading.
#
# The job runs the tests and the mutation check before the scan, and the four positive controls after it: the
# registration says a failed control stops the run, so the controls decide the exit status.
#
# CPU only. On the login node, from the root of a fresh clone of main (network is needed here, not in the job):
#   uv sync --frozen
#   uv run --frozen mitoage download build --revision 0f4e970
#   mkdir -p slurm/logs && sbatch --partition=compute --account=<account> --nice=100 \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h39-scan.sbatch
#SBATCH --job-name=mitoage-h39-scan
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
# Measured on the login node, one gene at a time: the longest gene (ND5, 321 candidates) takes 76 s of window
# null, which does not grow with the replicates, plus 0.445 s per replicate, so 1,000 replicates is about nine
# minutes for it and less for every other gene; the 15 genes run in parallel. The mutation check is 24 runs of
# the test file at about a minute each. Two hours leaves room for both and for a slower node.
#SBATCH --time=02:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 POLARS_MAX_THREADS=2
UV=${UV:-uv}
M="$UV run --frozen mitoage"
B=data/input/mitoage
O=data/output/peptides-scan
H15=results/job4-peptides/0f4e970/nulls.tsv
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
for p in "$B/species.parquet" "$B/genome_features.parquet" "$B/alignments" "$H15"; do
  [ -e "$p" ] || { echo "missing $p"; exit 1; }
done
echo "build: $(sha256sum $B/species.parquet | cut -c1-12) species.parquet"
echo "alignments: $(ls $B/alignments/*.fasta.gz | wc -l) files"

# the code is checked before it is believed: the tests, then that each test can fail
$UV run --frozen pytest -q -p no:cacheprovider tests/test_peptides_scan.py
$UV run --frozen python slurm/h39-scan-mutations.py

time $M peptides scan --out "$O" --jobs 15
sha256sum "$O/candidates.tsv" "$O/scan.tsv"
wc -l "$O/candidates.tsv" "$O/scan.tsv"

# the registration's four positive controls; a failure here stops the run
$UV run --frozen python slurm/h39-controls.py "$O" "$H15" "$B"

# what the registration reads: the primary, and the host frames and catalogued peptides it sets aside
$UV run --frozen python - "$O" <<'PY'
import sys
import polars as pl
o = sys.argv[1]
cand = pl.read_csv(f"{o}/candidates.tsv", separator="\t")
res = pl.read_csv(f"{o}/scan.tsv", separator="\t")
print(f"\n{cand.height} candidates over {cand['gene'].n_unique()} genes")
print(cand.group_by("reading").len().sort("reading").to_pandas().to_string(index=False))
print(f"\nrows by null and status:")
print(res.group_by(["null", "criterion", "statistic", "status"]).len()
      .filter(pl.col("status") == "tested").sort("len", descending=True).to_pandas().to_string(index=False))

primary = res.filter((pl.col("criterion") == "shuffle") & (pl.col("statistic") == "kept")
                     & (pl.col("level") == "family") & (pl.col("status") == "tested"))
print(f"\nthe primary: {primary.height} tested cells, {primary.filter(pl.col('q') < 0.05).height} at q < 0.05")
hits = (primary.filter(pl.col("q") < 0.05)
        .join(cand.select("candidate", "gene", "strand", "reading", "human_index", "codons", "host_frame",
                          "catalogued"), on="candidate", how="left")
        .sort("q"))
for label, sub in (("host frames (not discoveries)", hits.filter(pl.col("host_frame"))),
                   ("catalogued peptides (not discoveries)",
                    hits.filter(~pl.col("host_frame") & (pl.col("catalogued") != ""))),
                   ("DISCOVERIES", hits.filter(~pl.col("host_frame") & (pl.col("catalogued").is_null()
                                                                        | (pl.col("catalogued") == ""))))):
    print(f"\n{label}: {sub.height}")
    if sub.height:
        print(sub.select("candidate", "class", "n", "observed", "null_mean", "p", "q", "catalogued")
              .head(40).to_pandas().to_string(index=False))

# the window null beside every discovery, as the registration requires
disc = hits.filter(~pl.col("host_frame") & (pl.col("catalogued").is_null() | (pl.col("catalogued") == "")))
if disc.height:
    w = res.filter((pl.col("null") == "window") & (pl.col("criterion") == "open")
                   & (pl.col("statistic") == "open"))
    print("\nthe window null (criterion open, statistic open) beside each discovery:")
    print(disc.select("candidate", "class").join(w, on=["candidate", "class"], how="left")
          .select("candidate", "class", "observed", "null_mean", "null_size", "p", "status")
          .head(40).to_pandas().to_string(index=False))
PY
