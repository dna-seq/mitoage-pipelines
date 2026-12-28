# H47: the mito-nuclear coupling of each complex against lifespan, on a widened matrix

Three Slurm jobs run from `main` by `slurm/h47-widened-complexes.sbatch`, one per rung of the ladder the
entry fixed before any of them ran (`docs/HYPOTHESES.md`, H47). The entry's rule was to start at the
cheapest widening and step down until complex IV's control passes, **stopping at the first rung that
passes**, and to report every rung with its control's number whether it passed or not. That is what
follows.

## The ladder, and where it stopped

| rung (gene-drop share) | nuclear genes | matrix species | job | complex IV's control |
|---:|---:|---:|---|---|
| 0.08 | 98 | 60 | 6848268 | fails, p = 0.153 |
| 0.05 | 92 | 77 | 6848392 | fails, p = 0.152 |
| **0.02** | **78** | **100** | **6849697** | **passes, p = 0.030** |

The gene and species counts are the ones `results/rm11-widen/grid.tsv` measured before any of this ran,
reproduced exactly by each run. That is the check that the ladder climbed the grid it was planned on.

**Two rungs were not near-misses.** At 0.05 complex IV's nuclear subunits track their own mitochondrial
genes *below* the cytosolic controls — the medians are −0.0237 against +0.0008 — so the control points the
wrong way rather than falling short of significance. At 0.02 it turns over: +0.0102 against +0.0000, and
the one-sided test passes.

## What is read, and what is not

Of the 100 species in the matrix, 89 have a terminal branch and 87 of those a lifespan of usable quality.
Every slope below is of the coupling score on log10 maximum lifespan with log10 adult body mass in the
model, phylogenetic, Pagel's λ by maximum likelihood.

| complex | control | lifespan slope | 95% interval | p | reading |
|---|---|---:|---|---:|---|
| IV | passes, p = 0.030 | +0.372 | [−0.269, +1.012] | 0.252 | **no dependence detected** |
| III | — (read uncorrected beside IV, as H41 read it) | +0.193 | [−0.504, +0.890] | 0.583 | no dependence detected |
| I | fails, p = 0.093 | — | — | — | **not assessed** |
| V | fails, p = 0.920 | — | — | — | **not assessed** |

**Complex IV, at last read on a matrix whose control passes, shows no dependence of its mito-nuclear
coupling on lifespan.** The interval is what the result is: it excludes a slope below −0.27 and above
+1.01, which at 87 species is a wide interval and rules out only a large effect. This is a bounded no, not
an absence.

**It is not H41's number re-read.** H41 read complex IV on 49 species of a different gene set; this is 87
species of a set with 23 fewer nuclear genes. The entry said in advance that the two would be reported
side by side rather than one called a replication of the other, and they are.

## Two things that must be said beside those numbers

**A negative control is significant where the primary is not.** Cytochrome c against complex IV's
mitochondrial genes slopes −0.892 (p = 0.015) on the same 87 species. It carries the *opposite* sign to the
primary, so it does not meet the entry's "not specific to coupling" condition, which requires the same
sign — but a negative control that rejects while the thing under test does not is the same kind of anomaly
H41 recorded, and it is recorded here rather than left in a table.

**Complex I's control may be failing because of what the widening took from it.** The 0.02 rung gives up
36 nuclear genes, and they are not spread evenly:

| complex | subunits given up at 0.02 |
|---|---|
| I | 8 — NDUFA1, NDUFA11, NDUFA13, NDUFB1, NDUFB5, NDUFB11, NDUFC2, NDUFS7 |
| V | 5 — ATP5F1D, ATP5ME, ATP5MF, ATP5MJ, ATP5PB |
| IV | 3 — COX6C, COX7B, COX8A |
| II | 2 — SDHC, SDHD |

The entry required this list per complex before any number was read, which is why it is here and not in a
footnote. Complex I loses eight subunits and its control fails; complex IV loses three and its control
passes. Whether the first fact causes the second is not shown by this run and is not claimed — but a
reader is entitled to the possibility, and no rung of this ladder can separate "complex I's coupling is not
there" from "complex I's coupling was measured on what was left of complex I".

## The look the ladder's middle rung asked for, now taken

Rung 0.05 was flagged with a question rather than an answer: complex I's two medians sat on the right side
of each other (0.179 against 0.021) and the test still did not reject at 70 species, and that looked odd
enough to check before the ladder's verdict was written. It was checked by rebuilding the per-species
scores from the run's own `erc.tsv` and branch lengths.

**There is nothing wrong with the statistic.** The two numbers the run prints are the medians of the two
score distributions *separately*; the test is on the **paired** difference, and that difference is wide:

| complex | n | median paired difference | spread (sd) | species on the right side | p |
|---|---:|---:|---:|---:|---:|
| I | 89 | **+0.048** | 0.51 | 51 of 89 (57%) | 0.093 |
| V | 89 | −0.050 | 0.49 | 38 of 89 (43%) | 0.920 |

The two scores correlate +0.62 across species, with large residual scatter, so a gap of 0.14 between the
marginal medians is a per-species advantage of about 0.05 against a spread of half a unit. A one-sided
Wilcoxon on that is exactly where it should be. **Complex I's control is an honest underpowered negative,
not an artefact of the test.**

**And it is moving with the species count.** Complex I's control gave p = 0.221 at 70 species and p = 0.093
at 89 — the same direction, half the p value, for 19 more species. That is two points and not a trend worth
extrapolating from, but it is enough to say which of the two readings of "not assessed" this run supports:
complex I's coupling is **not yet measurable here**, rather than demonstrably absent. The ladder cannot
settle it, because its bottom rung is the one that was just used and the rung below it leaves 21 nuclear
genes of 114, which is not a matrix for this question at all.

## One deviation from the registered entry

The entry said Holm across **four** complexes' primaries. The run corrects across **two** — complexes I and
V, through `mitoport complexes-lifespan` — while complexes III and IV are read through H41's own readout
(`mitoport coupling-lifespan`), which corrects across none. **No verdict turns on it**: Holm only raises a
p value, and the largest of the four is 0.252, so every complex reads the same way corrected or not. It is
written down because a deviation from a registered plan that happens not to matter is still a deviation.

## The files

- `controls-<rung>.tsv` — the per-complex positive control at each rung.
- `complexes_lifespan-<rung>.tsv` — complexes I and V, every score, with Holm over their two primaries.
- `coupling_lifespan-<rung>.tsv` — H41's readout on the same matrix: complexes III and IV with the clean
  control set, uncorrected.

## Which protein form each species contributed (recorded 2026-12-28)

`slurm/h47-widened-complexes.sbatch` calls `mitoport select` without `--anchor`, so it used the default rule, `first`: each species gives the
protein form closest in length to the first human RefSeq protein in NCBI's file order. That order is by accession and
has no biological meaning, so for some genes the reference is a short form. The newer rule, `longest`, takes the
longest human form. This run is later than the newer rule and did not use it; the question below named only the earlier analyses, and the same default is applied here. The analysis was not rerun under `longest`, so whether its numbers would move is unknown.
It stays as it is because the question put to the maintainer (https://github.com/longevity-genie/desk/issues/100) ran out unanswered and this was its default.
How the two rules differ is measured in `results/h37/partC/README.md`.
