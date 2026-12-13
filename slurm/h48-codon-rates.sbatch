#!/bin/bash
# H48: H7's relative-rate test again, with dN and dS from a codon model instead of Nei-Gojobori counting.
#
# D26 in `dna-seq/mitoage`: the maintainer, asked whether to spend the time and set up a tool this machine
# has never run, answered "fine". H7's own stated limit is its estimator -- dS exceeds 1 in 24.2% of its
# cherry pairs -- and one of the papers it contradicts explains earlier opposite results by exactly such
# methods. The entry is H48 in docs/HYPOTHESES.md, registered before any of this code was written.
#
# Only the estimator changes. The cherries, the outgroup rule, the genetic-code rule, the saturation flag
# and the regressions are H7's own objects, imported rather than restated, so a moved answer can be blamed
# on the estimator and on nothing else.
#
# **The control can fail, and then nothing is read.** On the cherries H7 calls unsaturated, the two
# estimators' dS contrasts must correlate above 0.9. The run prints the correlation either way and writes
# codon_rates.tsv only when it passes; control.tsv is written in both cases.
#
# **It runs after H7, in the clone H7 ran in.** H48 needs H7's own rate_contrasts.tsv for two things -- the
# control and the saturation flag -- and it reads the same composition and four-fold tables H7 reads, so a
# clone where `mitoage longevity rates` has run already holds every input this needs. Running it anywhere
# else means building those inputs first, and this job does not do that silently.
#
# CPU only, one task, no GPU. From the root of that clone, on main:
#   uv sync --frozen
#   mkdir -p slurm/logs
#   sbatch --account=<account> --partition=compute --nice=100 \
#     --export=ALL,H48_HYPHY=<the hyphy binary>,H48_CODE_DEF=<HyPhy's chooseGeneticCode.def>,\
# H48_NEI=<H7's rate_contrasts.tsv>,H48_OUT=<the output folder> \
#     --comment '<seat=...; what=...; eta=...; cuda=->' slurm/h48-codon-rates.sbatch
# The paths belong to the machine, not to this repository, so none of them is written here.
#
# --time is sized from a measurement, not invented: with `--samples 0` one trio takes 2.37 seconds for a
# single gene and 2.54 for all thirteen concatenated, the cost being HyPhy's start-up rather than the
# alignment's length (measured 2026-12-13 on human/chimpanzee/macaque). 339 cherries over 14 columns is
# about 3.3 CPU-hours. Eight hours is that with room for a slower node and for the cherries that are longer
# than the one measured.
#SBATCH --job-name=mitoage-h48-codon-rates
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=slurm/logs/%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${H48_HYPHY:?set H48_HYPHY to the hyphy binary}"
: "${H48_CODE_DEF:?set H48_CODE_DEF to HyPhy's chooseGeneticCode.def}"
: "${H48_NEI:?set H48_NEI to H7's rate_contrasts.tsv: the control and the saturation flag come from it}"
: "${H48_OUT:?set H48_OUT to the folder the tables are written to}"
export UV_NO_SYNC=1
mkdir -p slurm/logs "$H48_OUT"
echo "commit $(cat .git/refs/heads/main 2>/dev/null || cat .git/HEAD)"
echo "hyphy: $("$H48_HYPHY" --version 2>&1 | head -1)"

# The tests of the estimator run first: a run whose own tests fail is not a run whose numbers are read.
# MITOAGE_SLOW=1 because the one test that fits a codon model on real sequence is marked slow, and a run
# that skipped it would have tested everything about the estimator except the estimator. A skipped test is
# not a passed one.
MITOAGE_SLOW=1 MITOAGE_HYPHY="$H48_HYPHY" MITOAGE_HYPHY_CODE_DEF="$H48_CODE_DEF" \
  uv run --frozen pytest -q -p no:cacheprovider -rs tests/test_codon_rates.py tests/test_rates.py

# The dated tree, if this clone has not built it yet; a no-op where it has.
uv run --frozen mitoage longevity dated-tree

uv run --frozen mitoage longevity codon-rates \
  --hyphy "$H48_HYPHY" --code-def "$H48_CODE_DEF" --nei "$H48_NEI" --out "$H48_OUT"

echo "== the control, read out loud =="
cat "$H48_OUT/control.tsv"
echo "== what was written =="
ls -l "$H48_OUT"
sha256sum "$H48_OUT"/*.tsv | sed 's/  /\t/'
