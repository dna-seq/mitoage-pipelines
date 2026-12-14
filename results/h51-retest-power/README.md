# H51: could the retests have seen the effects they retest? (review plan B3)

Written by `mitoage longevity retest-power --run results/nd6-patch --out results/h51-retest-power/retest_power.tsv --also results/euring`,
read from the tables the manuscript reports (Slurm job 6490079, analysis code at 2ee27a1, build 03c0949 of
the site repository). No model was refitted: every number here is a restatement of a row those tables
already carry. The entry that fixed the claims, the rows, the units and the reading rules before any of
this code existed is H51 in `docs/HYPOTHESES.md`; the published effects, each with the passage it was read
from, are in `sources.md` beside this file.

**Both builds agree.** Every one of the five claims gives the same correlation on the same number of
species in `results/euring/` and in `results/nd6-patch/`, so nothing here turns on the parrot's ND6 patch.

## What the retests can see

A test's sensitivity is stated as a partial correlation, because that is the one unit our slopes and the
papers' coefficients share: r = t / sqrt(t² + df), exactly, from the model's own t statistic.

| Claim | our test | n | smallest effect it can see | what it measured |
|---|---|---:|---:|---|
| Cysteine | mammals, body mass and base composition held fixed | 604 | 0.114 | −0.079 [−0.158, +0.000] |
| Methionine | the same | 604 | 0.114 | +0.003 [−0.077, +0.083] |
| Threonine | the same | 604 | 0.114 | +0.089 [+0.009, +0.167] |
| Evolution rate | rate contrasts between sister species, mammals | 168 | 0.213 | −0.092 [−0.239, +0.060] |
| Inverted repeats | mammals, body mass and base composition held fixed | 604 | 0.114 | +0.018 [−0.062, +0.097] |

At 80 % power and a two-sided 5 %. The amino-acid and repeat tests are sensitive: they would catch a
correlation of a ninth of the variance. **The rate test is the weak one** — 168 sister-species pairs see
only 0.213 — and that is a fact about the design, not about lifespan.

## The verdicts

**Inverted repeats: not detected, with power.** This is the one claim of the five with a published effect
in the same unit and nothing else in the way. Yang et al. report r = −0.55 across 202 mammals and −0.34 on
their own contrasts; our contrast-respecting test on 604 mammals measures +0.018, and its interval
[−0.062, +0.097] excludes −0.34 by a wide margin, where its sensitivity is 0.114. The published
correlation across species is not in doubt — we reproduce one like it, Spearman −0.40 — and what fails is
its survival on a dated tree. **This is a negative result, not an underpowered one.**

**Threonine: inconclusive on scope, and worth reading anyway.** Kitazoe et al.'s claim is about the
transmembrane sites of 20 primates (R = 0.492 under PGLS); we have no primate-only test, and a mammal-wide
test over every site is not the same quantity, so the entry's reading is inconclusive whatever the power.
But our test does see something, in the same direction: +0.089 [+0.009, +0.167], p = 0.030, which does not
pass the false discovery rate across the 20 amino acids (q = 0.12). An effect of their size, 0.492, lies
far outside our interval, so if their quantity were ours, it would be a negative result. It is not.

**Cysteine: inconclusive, and twice over.** The published effect could not be read (below), and the plan's
fourth rule already settles the row without it: the two models of shared ancestry disagree about this
amino acid, the phylogenetic regression giving p = 0.051 and random intercepts of order and family
p = 0.0003 on the same 604 species. Our tree-based estimate is −0.079, and its interval leaves room for an
effect up to −0.158, above what the test can see.

**Methionine: bounded, pending its published number.** +0.003 [−0.077, +0.083] in 604 mammals: the test
excludes anything larger than about a twelfth of a correlation in either direction, and the two models of
ancestry agree. Only the published effect is missing to turn this into a verdict.

**Evolution rate: inconclusive whatever the published effect turns out to be.** Two things stop it, and the
entry fixed both in advance. The test is the least sensitive of the five (0.213 on 168 pairs), and H7's
synonymous distances exceed 1 in 24.1 % of the pairs, which is the plan's third rule: a test that may be
biased towards the null is read as inconclusive however much power it has. Its measurement is −0.092
[−0.239, +0.060], in the published direction and not distinguishable from zero.

## What is missing, and why it is not filled

Three of the five papers could not be read from the machine this ran on: Moosmann and Behl 2008 (cysteine)
and Aledo et al. 2011 (methionine) answer 403 and have no PubMed Central copy, and Galtier et al. 2009 (the
rate) resolves to an empty publisher stub; none of the three abstracts carries an effect size. Those rows
say **effect not read** and carry no verdict. They do not say "not comparable", which the plan reserves for
a paper that gives no effect in usable units: a paper nobody here could open has not been shown to lack
one. Nothing was taken from a later paper that quotes them, because the plan requires each published effect
to come from its own paper's text or table. `sources.md` records exactly what was tried.

Two of the five rows therefore wait on a copy of three papers. The other three readings — the inverted
repeats' negative result, threonine's scope, and the rate test's own weakness — do not.
