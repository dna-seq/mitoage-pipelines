# H12: the structural findings in every class

The design, the runs and the results are in `docs/HYPOTHESES.md`. This file records one choice the tables do not show.
The nuclear partner tables of `round2/` are the ones this concerns; the first round reads no other species' nuclear proteins.

## Which protein form each species contributed (recorded 2026-12-28)

`slurm/h12-partners.sbatch` calls `mitoport select` without `--anchor`, so it used the default rule, `first`: each species gives the
protein form closest in length to the first human RefSeq protein in NCBI's file order. That order is by accession and
has no biological meaning, so for some genes the reference is a short form. The newer rule, `longest`, takes the
longest human form. The analysis was not rerun under `longest`, so whether its numbers would move is unknown.
It stays as it is because the question put to the maintainer (https://github.com/longevity-genie/desk/issues/100) ran out unanswered and this was its default.
How the two rules differ is measured in `results/h37/partC/README.md`.
