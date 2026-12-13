# H48: H7's relative-rate test with dN and dS from a codon model

Slurm job 6853218, run from commit `cc0e8cb` on `main` by `slurm/h48-codon-rates.sbatch`, 58 minutes on one
CPU. D26: the maintainer, asked whether to spend the time and set up a tool this machine had never run,
answered "fine". The entry is H48 in `docs/HYPOTHESES.md`, registered before any of the code existed.

**Only the estimator changed.** The cherries, the outgroup rule, the genetic-code rule, the saturation flag
and the whole test stage are H7's own objects, called rather than restated (`rates.run_tests`). dN and dS
come from HyPhy's SLAC, which fits an MG94xREV codon model by maximum likelihood, reconstructs each trio's
ancestor and counts substitutions on the branches, instead of from Nei-Gojobori counting with a
Jukes-Cantor correction.

## The control passed, and by four thousandths

The entry fixed, before the run, that the two estimators' dS contrasts must correlate above 0.9 on the
cherries H7 calls unsaturated, or nothing would be read. They correlate **r = 0.904 over 3,406 cherries**.
That is a pass, and it is a thin one; it is reported as thin.

## The answer

**H7's headline stands: nothing survives on the concatenated genes.** Over every class and all five
normalisations, no test on the 13 genes concatenated comes near — the smallest is the birds' dS per million
years at q = 0.37. H7's own sentence, "nothing survives on the concatenated genes, under any normalisation,
in any class", is confirmed by a different estimator.

**Two single-gene tests pass, both of them H7's own.** Of 654 tests, two reach q < 0.05:

| scope | gene | normalisation | slope | p | q | n |
|---|---|---|---:|---:|---:|---:|
| Aves | CYTB | dS per million years | −0.0200 | 0.00083 | **0.0117** | 99 |
| Mammalia | ND2 | dN raw | −0.0148 | 0.0032 | **0.0453** | 164 |

Both are among the four single genes H7 found, with the same sign and nearly the same slope.

**What became of H7's four.**

| H7's pass | H7 | H48, saturated pairs in | H48, saturated pairs out |
|---|---|---|---|
| avian CYTB, per million years | −0.022, q = 0.0081 | −0.0200, **q = 0.0117** | −0.0118, q = 0.210 |
| mammalian ND2, dN | −0.017, q = 0.039 | −0.0148, **q = 0.045** | −0.0050, q = 0.689 |
| ND6, all species, dS | −0.197, q = 0.0075 | −0.0948, q = 0.060 | −0.0689, q = 0.226 |
| mammalian ND5, dS | **+0.220**, q = 0.010 | −0.0041, q = 0.980 | +0.0819, q = 0.418 |

Two reproduce, one (ND6) just misses, and one disappears. **The one that disappears is the one that pointed
the other way.** H7 reported its four passes with the remark that their signs disagree — ND6 and avian CYTB
negative, mammalian ND5 positive, mammalian ND2 on dN a fourth direction. Under a codon model mammalian ND5
is not a positive slope that failed to reach significance; it is not a slope at all (−0.004, q = 0.98). The
discordance in H7's four was in the estimator.

**The slopes shrink, by about half.** ND6 goes from −0.197 to −0.095, avian CYTB from −0.022 to −0.020. That
is the same effect measured on single trios while the entry was written: H7's Jukes-Cantor correction is
applied to the whole path to the outgroup and is nonlinear, so it inflates the longer of the two sisters'
distances more and the contrast with it.

## And the finding the entry asked for in advance: the two halves disagree

The entry's fourth reading was "the answer differs between the saturated and unsaturated halves: that is
itself the finding, and both are given." It does.

**With H7's saturated pairs excluded, nothing reaches q < 0.05 anywhere** — 304 tests, smallest q = 0.064
(mammalian ND5 with body mass in the model). Every pass above rests on cherries H7 itself flagged as beyond
the range of its estimator.

Two readings of that, and this run does not choose between them:

- The deeper cherries carry what signal there is, having had more time to accumulate a rate difference, and
  a codon model is exactly what makes them usable — which is the case for H48 existing.
- Or the deeper cherries are where any estimator is strained, a codon model included, and a result that
  lives only there is a result to hold lightly.

Part of the gap is simply sample size: excluding the saturated pairs takes avian CYTB from 99 cherries to 94
and mammalian ND2 from 164 to 120.

## What this changes in H7's verdict

H7's reading was "in these data lifespan does not predict the mitochondrial substitution rate, and that
answer is the same under all four normalisations", with its method named as the limit. **That reading
survives for the genes taken together and is now weaker for single genes than H7 made it sound**: two of its
four single-gene passes are not artefacts of Nei-Gojobori counting, they reproduce under a model that does
not have Nei-Gojobori's saturation problem. Four of 655 tests at a 5% false discovery rate is what the
correction allows, which is why H7 did not read them; two of 654 under a second estimator, with the same
signs and slopes, is the same arithmetic and the same answer. Nothing here is a finding about lifespan. What
it removes is the excuse that the method explains the pattern.

## The files

- `codon_rates.tsv` — the 654 tests, H7's scopes, genes and five normalisations, with the false-discovery
  correction applied inside each (class, normalisation, saturated-or-not) block as H7 applies it.
- `codon_rate_contrasts.tsv.gz` — one row per cherry and gene: each sister's dN and dS from the codon model,
  the contrasts, the trio's genetic code and the status of every SLAC fit.
- `control.tsv` — the correlation between the two estimators' dS contrasts, and whether it passed.
