# H42: the cytochrome b rate test is not readable on this data (2026-12-05)

The maintainer asked on 2026-12-05 why H41's control anomaly had never been chased. It has now. The
reading was fixed in `docs/HYPOTHESES.md` (H42) and committed as `7c7db42`, **before** the code was
written (`e9af342`).

**The answer: not assessed. The positive control failed, and by H42's own rule no lifespan number is
read.** What that costs and what would fix it is below. Nothing is being withheld that looked like a
finding: cytochrome b's slope was null anyway, and so was every other gene's.

## What was run

- Branch lengths and `erc.tsv`: reused from H41's Slurm job 6732850 at commit `2036c22`, not recomputed.
  67 proteins, 56 species, 13 of them mitochondrial.
- Readout: `mitoport cytb-lifespan` at `e9af342`, on the login node, under `nice -n 15`. No cluster time.
- 49 species carry a terminal branch, a lifespan of high or acceptable quality, an adult mass and a tip on
  the dated tree — the same 49 H41 read.
- `sha256sums.txt` names the bytes of the result table and of the inputs it was read from.

## The provenance check passed

The same decomposition check H41 runs was run here against the same `erc.tsv`: 108 correlations, largest
difference **0.0005**. This module reads the branch matrix H5 and H41 read, not a lookalike.

The panel's compositional constraint was asserted rather than assumed: the thirteen ratios g/mtmean average
to 1 on every branch to **4.4e-16**. The thirteen genes therefore cannot all slope the same way with
lifespan, which is what would have made a cytochrome b result a result about cytochrome b.

## The positive control, and why it decides the entry

H42 required the overall mitochondrial rate against the nuclear background to slope **negative with log10
adult mass** at p < 0.05 — the rate–life-history effect in mammalian mtDNA, stated against mass rather than
lifespan precisely so that the relationship under test would not be used to check itself.

| | slope per log10 adult mass | p | n |
| --- | --- | --- | --- |
| mt mean / nuclear background | **+0.035** | **0.60** | 49 |

**It fails.** Not in the wrong direction with conviction — it is simply absent. This measurement cannot see
the best-established rate–life-history relationship there is, so it cannot be trusted on cytochrome b
either. H42's rule says no lifespan number is read, and none is read.

## What the numbers were anyway, and why saying so is not reading them

The entry's rule is not a device for hiding a positive, so the table is given in full in
`cytb_lifespan.tsv` and the shape of it is stated here: **not one of the thirteen mitochondrial genes
reaches p < 0.05 on lifespan**, cytochrome b included (slope +0.48, p = 0.42), and every BH q-value over
the panel is ≥ 0.77. The leave-one-out form of the ratio and cytochrome b against the nuclear background
agree (p = 0.39 and p = 0.55). Had the control passed, this would have been reported as "no dependence
detected" with its interval. It did not, so the honest label is **not assessed**, and these numbers are
evidence that nothing is being suppressed, not a result read around the rule.

## Why the control probably failed, and what would fix it

A guess, not a finding, and it does not license reading the primary.

The rate–life-history effect in mtDNA is established mainly at **synonymous** sites, where it reflects the
mutation rate. These branch lengths are amino-acid substitutions per site from IQ-TREE on protein
alignments, where the signal is dominated by selection rather than mutation rate, and they are read on
**terminal** branches of a 56-species tree, which are short and noisy. A control demanding that such a
measurement reproduce a synonymous-site effect may simply have been the wrong control for this data.

That is a reason to re-register with the right quantity, not to re-read this one. The route that would work
is a codon model's dS on the same branches — H3 and H7 already fit per-branch codon models, so the material
exists. Registering H42b against dS is the next step if the maintainer wants the anomaly chased further.

## What this leaves open

**H41's control anomaly is not explained.** Four unrelated protein groups still slope negative with lifespan
against the mt III series, cytosolic controls most strongly (−1.43, p 0.0012), and the shared factor behind
them is still the obvious suspect. H42 was the direct test of that suspect and it came back unreadable, so
the anomaly stands exactly where H41 left it: recorded, uncorrected over 12 tests, and not claimed.
