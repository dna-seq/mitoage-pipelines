# H49: the line's one positive finding, asked again on the widened matrix

Run 2026-12-13 on the login node (seconds; it is an aggregation of H47's existing branch lengths, no new
fit). The entry, with both readings fixed before the numbers were seen, is H49 in `docs/HYPOTHESES.md`,
committed in `29adf97` before `branch_compare.py` was run.

Everything this mito-nuclear line produced about lifespan is null or not assessable. One result in it was
positive and was not about lifespan: over the branches of the tree, rather than the terminal ones that carry
a lifespan, **complex I's nuclear subunits followed their own mitochondrial genes** — median +0.12 against
the cytosolic controls, p = 0.0032 over 80 branches (H43, restated unchanged by H44). H47 then widened the
matrix from 101 nuclear genes and 46 species to 78 and 100, giving up eight of complex I's own subunits to
do it. A finding that rests on a gene set has to be asked again when the gene set changes.

## The answer

Per branch, the median contribution over a group's proteins — the same aggregation the species scores use,
with every branch kept — then a one-sided Wilcoxon signed-rank across branches, the complex's nuclear
subunits against the cytosolic controls.

**177 branches: 89 terminal, 88 internal.**

| complex | subunits | median, complex | median, controls | median paired difference | branches on the right side | p |
|---|---:|---:|---:|---:|---:|---:|
| I | 29 | +0.1314 | +0.0368 | +0.0276 | 96 of 177 | **0.063** |
| IV | 8 | −0.0027 | +0.0000 | +0.0326 | 101 of 177 | **0.026** |
| V | 10 | −0.0651 | −0.0349 | −0.0172 | 81 of 177 | 0.737 |

**Complex I does not reproduce.** The sign is the same and it is close, but the entry fixed p < 0.05 before
the run and 0.063 is not it. By that reading: **the one positive result of this line is sensitive to which
genes are in the matrix.**

**And the failure is not a loss of power.** This matrix gives 177 branches where H43 had 80. More branches,
a smaller gap, no significance. What is smaller is the gene set the primary is built from: complex I keeps
29 subunits here against the fuller set H43 had.

**The wider matrix inverts the H43 picture.** There, complex I was the positive and complex IV the one that
did not reach significance (+0.06, p = 0.19). Here complex IV does (p = 0.026) and complex I does not. Since
complex IV is the complex whose coupling is independently established — it is the control the whole line
uses — a matrix that recovers complex IV's branch-level coupling and loses complex I's is not obviously the
worse matrix. That is the uncomfortable reading, and it is the one the numbers support.

**One thing to state rather than bury.** Complex IV's two marginal medians run the wrong way (−0.0027
against +0.0000) while its paired test passes on 101 of 177 branches. The medians are of the two
distributions; the test is on the paired difference per branch, and the two need not agree in direction.
The same distinction explains complex I's control in H47, and it is why the paired difference is in the
table above beside the marginal medians rather than instead of them.

## What this does not say

Neither complex's number here is a lifespan result. These branches are mostly internal and carry no
lifespan, which is H41's third stated weakness and the reason this finding was never read as one.

And the two matrices share most of their species but not their genes, and have different branch counts, so
this is not a repeat measurement of one quantity — it asks whether the same comparison, made the same way,
points the same way on a gene set chosen for a different reason. It does not, and this run cannot decompose
that into "the genes" and "the branches".

## The files

- `branch_compare.py` — the whole computation, run against H47's rung-0.02 branch lengths.
- `branch_compare.txt` — its output, as quoted above.
