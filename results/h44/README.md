# H44 — complex I on a matrix built for complex I alone: NOT ASSESSED

Desk #144 option 2, registered in `docs/HYPOTHESES.md` (H44) before any code was written. The reading below
follows that entry's rule and nothing else.

## The run

- Matrix and alignments: Slurm job **6810143** (`mitoport align` only, nothing read) and **6810674**
  (branch lengths, `erc`), from a fresh clone of `main` at `57a5036`.
- Readouts: job **6810677** (complex IV on this matrix) and **6810754** (the primary), the latter from a
  fresh clone at `029deb9`, which carries `--complex`.
- 99 genes in, **101 kept, 51 species** in the matrix; **46** have a terminal branch; **45** of those carry a
  usable lifespan and an adult mass. Against H41's 56 / 50 / 49 and H43's 46 / 44 / 43.
- The cytosolic control group is 22 proteins, none of them under test, asserted rather than assumed.
- The decomposition check passed: 88 correlations, largest difference 0.0005, so the per-branch terms
  average back to this matrix's own `erc.tsv`.

## Two different controls, and they do not agree

| control | what it asks | result |
|---|---|---|
| the method's, complex IV on this matrix (job 6810677) | does the matrix reproduce the coupling we know is there? | **passes**, p = 0.0004118 over 46 species, medians +0.0402 against −0.0723 |
| complex I's own (job 6810754) | do complex I's nuclear subunits follow their own mitochondrial genes more than cytosolic proteins do? | **fails**, p = 0.7902, medians 0.02803 against 0.06364 |

**This is the result, and it is sharper than H43's.** H43 could not tell whether its failure was the matrix
or the complexes, because complex IV failed there too (p = 0.18). Here the matrix is demonstrably sound —
complex IV recovers on it at p = 0.0004 — and complex I's own coupling is what is absent: its subunits track
their mitochondrial genes *less* than the cytosolic controls do, nowhere near significance.

So desk #144's option 2 worked as a method and answered the question against the hypothesis.

## The primary, reported and not read

By the registered rule, a complex whose positive control fails has no lifespan number read. The value is
printed so that the rule is not mistaken for suppression:

- complex I nuclear / mt I, 45 species: slope **−0.1977** per log10 lifespan with log10 mass in the model,
  se 0.5165, t −0.383, p 0.7038 (Holm over one primary leaves it at 0.7038), λ ≈ 0. Null in any case.

Negative controls on the same series, uncorrected as in H41: cytochrome c / mt I slopes +1.385, p = 0.037
nominal — one of seven scores at p < 0.05 by chance is unremarkable and it is not claimed.

## What this does not say

- It does not say complex I's nuclear subunits never follow their mitochondrial genes. H43 found that they
  do at the branch level over 80 branches (median +0.12 against the cytosolic controls, p = 0.0032); what
  fails here, as there, is the cut to the terminal branches that carry a lifespan.
- It says nothing about complex V, which was not run: the same measurement gave it 40 species, below the 46
  on which H43's method control already failed.
- These figures are not comparable with H41's published complex IV numbers, which were read on a different
  species set. Complex IV was read again here for that reason.
