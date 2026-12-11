# H46 — complex I's terminal coupling is not hidden by short branches: theory 4 dies on its own test

Registered in `docs/HYPOTHESES.md` (H46) before any code was written, outcome table and all. The reading
below follows that entry and nothing else.

## The run

- Matrix, branch lengths and `erc`: H44's, unchanged (Slurm jobs 6810143 and 6810674, from a fresh clone at
  `57a5036`). **Nothing new was computed and no cluster time was used**: this reads 101 existing gene trees.
- Code: `mitoage mitoport coupling-branch-length`, from a fresh clone of `main` at `cda5b48`, 53 seconds on
  the login node under `nice`.
- The decomposition check passed over all 46 species before any subset was taken: 176 correlations, largest
  difference 0.0005, so the per-species terms still average back to this matrix's own `ercI.tsv`.
- Split: substitution load (each species' mean raw terminal branch length over the 101 proteins). Long half
  23 species, 0.4703 and up; short half 23, up to 0.3774. All 46 have a finite load; none was dropped.

## Step 1: the coupling score does not track branch length at all

Theory 4's central claim, tested directly and descriptively (Spearman over the 46, uncorrected as
registered). **Not one of the fourteen scores reaches p < 0.05**, and the one the theory is about is the
flattest in the table:

| score | rho | p |
|---|---|---|
| **complex I nuclear / mt I** | **+0.016** | **0.92** |
| matrix, not respiratory / mt IV | −0.243 | 0.10 |
| cytosolic control / mt I | +0.232 | 0.12 |
| cytochrome c / mt IV | +0.220 | 0.14 |
| complex IV nuclear / mt IV | −0.042 | 0.78 |

Full table in `coupling_branch_length_load.tsv`.

## Step 2: both halves are readable, and complex I fails on both

| subset | n | complex IV (the control) | complex I (under test) |
|---|---|---|---|
| long half | 23 | **passes**, p = 0.0062, medians +0.0848 against −0.0909 | p = 0.839, Holm 1, medians +0.0667 against +0.0879 |
| short half | 23 | **passes**, p = 0.0098, medians +0.0273 against −0.0720 | p = 0.612, Holm 1, medians −0.0106 against +0.0212 |
| all 46 (H44's own, not re-counted) | 46 | passes, p = 0.00041 | p = 0.790 |

## What this says, and why it is stronger than the entry allowed for

The entry warned in advance that a null here would be weak, because each half of 23 detects only a 0.54 sd
shift against the full set's 0.38. **That caveat is largely retired by the control itself.** Complex IV's
coupling is found at n = 23 **twice**, on the short branches as well as the long ones. So 23 terminal
branches are demonstrably enough to see coupling of complex IV's size, and the question becomes how much
smaller complex I's would have to be to hide — not whether the test could see anything at all.

On the long half, where theory 4 predicts the signal should be clearest, complex I's subunits track their
mitochondrial genes **less** than the cytosolic controls do: +0.0667 against +0.0879. Not merely small — the
wrong sign for the hypothesis, as it was over all 46 in H44.

**So theory 4 is not supported on either of its two named tests.** The coupling score does not correlate
with substitution load (rho +0.016), and the signal does not reappear on the branches carrying the most
substitution. `docs/THEORIES.md` theory 4 says it should be killed by exactly this: "no correlation with
branch length, and complex I still failing on its longest branches". Both happened.

## What this does not say

- **It does not say complex I's nuclear subunits never follow their mitochondrial genes.** H43 found that
  they do over 80 branches, median +0.12 against the cytosolic controls, p = 0.0032. What this rules out is
  the explanation that terminal branches merely carry too little substitution to show it.
- **It does not put a zero on complex I's terminal coupling.** It puts it below what this test sees at
  n = 23, which complex IV clears comfortably in both halves.
- Splitting by substitution load splits by rate, and rate tracks body size and lifespan (H45: nuclear mass
  slope −0.314, 60 of 66 negative). The entry recorded that confound in advance; it affects the *comparison*
  between halves, not the result above, which is that neither half shows the signal.
- Nothing here is a lifespan result. H46 reads no trait and needs none.
