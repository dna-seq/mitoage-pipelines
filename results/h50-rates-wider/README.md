# H50 — the absolute rate results on the widened matrix

Registered as H50 in `docs/HYPOTHESES.md` and committed (`a938934`) before anything here was run. Run on
2026-12-14 on the login node from a fresh clone of `main` at that commit, reading H47's rung-0.02 branch
lengths (Slurm job 6849697) and the controls table of that same run. **No new code**: `mitoport
rate-lifespan`, the H45 readout unchanged, with `--genes` and `--bl-dir` pointed at the wider matrix.
Nothing was computed on the cluster.

## What was asked

H45 measured each protein's own terminal rate with time divided out, on 45 mammals of the 101-gene matrix,
and found two things: the **cytosolic control proteins' rates fall with lifespan**, and **no mitochondrial
gene's rate does** — which is H42's question answered under a control that can pass. H47 then built a
matrix of 78 nuclear genes and 100 species whose method control passes. This asks both readings again
there. It is the last recheck RM11 owed.

## The matrix, and what it costs

91 proteins (13 mitochondrial, **13 cytosolic controls**, 65 other nuclear) over 89 terminal branches;
**87 species** have a rate, a lifespan of usable quality, an adult mass and a tip in the dated tree.

H45 read 45 species, 22 cytosolic controls and 66 other nuclear proteins. So the widening **nearly doubles
the species and takes away nine of the twenty-two controls**. Both halves of that trade are in the numbers
below, and the second half is why the sharpest of H45's statements loses its significance here.

## The positive control passes, on both normalisations

| normalisation | nuclear mass slope (the control) | p |
|---|---:|---:|
| (A) time-controlled | **−0.254** | **3.9e-13** |
| (B) broad denominator | **−0.173** | **1.5e-10** |

The entry's gate is met, so the lifespan numbers are read.

## The two readouts the entry fixed in advance

| | (A) time-controlled | (B) broad denominator |
|---|---|---|
| cytosolic lifespan slope | **−0.487, p = 0.016** (Holm 0.033) | −0.222, p = 0.137 |
| mitochondrial lifespan slope | +0.043, p = 0.63 | +0.270, p = 0.96 |
| cytosolic below mitochondrial | p = 0.076 | p = 0.062 |

**(A) is the test the entry named as the real one, and under it H45's finding replicates**: nuclear
substitution rates in proteins that touch nothing mitochondrial still fall with lifespan, on nearly twice
the species and a gene set chosen for a different reason. It is weaker than H45's −0.927 (p = 0.0052) on
45 species.

**(B) does not replicate**, and the entry said in advance why its two numbers are not comparable term by
term: (B)'s denominator is each species' mean over every protein in the matrix, 91 here against 101 there.
A denominator built from a different set of proteins is a different quantity. What can be said is that the
signal is visible when time is divided out and not when a changed protein mean is divided out.

**The contrast no longer reaches significance.** H45's "cytosolic below mitochondrial" was p = 0.0050 and
0.0061; here it is 0.076 and 0.062, same direction both times. That comparison is between 13 proteins and
13, where H45 had 22 against 13, and it is the clearest cost of the widening.

## H42's question: the null holds, and the interval is now narrow

**No mitochondrial gene's rate tracks lifespan.** Under (A) the smallest p over the thirteen is MT-ATP8's
0.039, which is **q = 0.51** at thirteen tests; under (B) MT-ATP6's 0.042 gives q = 0.45. Nothing survives.

**Cytochrome b, the gene H41's anomaly was about: +0.051, 95% interval [−0.736, +0.837], p = 0.90.**

H45 read +0.691 (p = 0.37) on 45 species, and the number has moved to essentially zero with the interval
halved. By this entry's rule that is **H42's null confirmed on the wider matrix**, and it is the strongest
form the answer has had: a bounded no rather than an unreadable test.

Per-gene slopes, intervals and q values for both normalisations are in `mitochondrial_genes.txt`, written
by `read_mitochondrial.py` from `rate_lifespan.tsv`.

## The prediction the entry made about H42's own control

The entry predicted, from `docs/METHOD_REVIEW.md` §1, that H42's own control — the mitochondrial rate
against the nuclear background, on body mass — would again fall short whatever the species count, because
both sides fall with mass together. In METHOD_REVIEW's closed form (the difference of the two median mass
slopes) it is **+0.115** under (A) and **+0.118** under (B): positive, where the control required negative,
at 87 species as at 49.

That form is a difference of medians read off this table, not H42's own regression, which this run did not
refit; it is reported as the check on §1's arithmetic that the entry said it was, and as nothing else.
Beside it: **13 of 13 mitochondrial genes have a negative mass slope** under (A), so the mitochondrial rate
does fall with body size here. It is the ratio that cancels it, exactly as §1 said.

## Reading

**The lifespan-related rate signal is nuclear and it survives the widening; the mitochondrial rates remain
flat, cytochrome b's most tightly of all.** H45's verdict stands with one qualifier added — the contrast
against the mitochondrial genes, which was its sharpest statement, is no longer significant on a matrix
with nine fewer control proteins. H42's question is answered and closed.

## The files

- `rate_lifespan.tsv` — one row per protein and normalisation: the lifespan and mass slopes, their standard
  errors and p values, Pagel's λ, and the group each protein belongs to.
- `rate_lifespan_summary.tsv` — the group-level tests and the positive control, one row per normalisation.
- `mitochondrial_genes.txt` — the thirteen mitochondrial genes with intervals and BH q values, and the
  median mass slopes behind the closed form above.
- `read_mitochondrial.py` — the few lines that wrote it from `rate_lifespan.tsv`.
