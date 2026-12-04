# The per-gene evidence read at a relaxed threshold (2026-12-04)

The maintainer asked on 2026-12-04 for something more specific than dN/dS, and separately: *"Let's get the
signal instead of cutting it with too much threshold and then we can explore with other methods."* This
reads H7's existing per-gene tests that way — ranked by nominal p, not filtered at q < 0.05 — and asks
whether any gene is named more often than chance allows, and whether the directions agree.

**A correction first.** The lead told the maintainer that "nothing we have breaks dN/dS down to the 13
proteins separately". That was wrong. H7 is per-gene already (655 tests: 14 genes including the
concatenate, five normalisations, four classes plus `all`), and H3's RELAX is per-gene too. The claim was
made without checking and is withdrawn here.

Input: `results/review-20261118/longevity/rates.tsv`, the corrected run (build 0f4e970, source 4c3f9fc).
Nothing is recomputed; this only re-reads it. `rank_genes.py` writes `ranked.txt`.

## There is no excess of signal to uncover

**32 of 655 tests pass nominal p < 0.05 — 4.9%, where chance gives 5%.** This is the result that matters
for the maintainer's instruction: lowering the bar does not reveal something the correction was hiding,
because across the whole screen there is nothing above chance to reveal. A relaxed threshold here buys
candidates, not evidence.

## The genes are not evenly named, and that is read with care

| gene | hits | of | sign | best p | best q |
| --- | --- | --- | --- | --- | --- |
| ND6 | 7 | 50 | 7 negative, 0 positive | 0.00061 | 0.0086 |
| ND4 | 6 | 49 | 5 negative, 1 positive | 0.0070 | 0.099 |
| CYTB | 3 | 45 | 3 negative | 0.00064 | 0.0089 |
| ND5 | 3 | 45 | 3 **positive** | 0.00075 | 0.011 |
| ND4L | 3 | 45 | 3 negative | 0.018 | 0.19 |
| ND2 | 2 | 50 | 2 negative | 0.0026 | 0.036 |

ATP6 and COX1 are never named at nominal p < 0.05.

**ND6's seven hits are not seven facts.** The `all` rows contain the same mammals as the `Mammalia` rows;
the `includes_saturated` true and false rows are the same pairs nested; `dS_raw` and `dS_mass_adj` are one
response with and without a covariate. Read as one statement it is: *dS is lower in the longer-lived sister,
in mammals and overall, and it survives mass adjustment.* Against it: dropping the saturated pairs moves p
from 0.00061 to 0.027 and the slope from −0.196 to −0.093, so the deeply diverged pairs carry much of it —
and those are exactly the pairs where Nei–Gojobori counting is strained, which is why H7 flags them rather
than filtering them silently.

**ND5 goes the other way**, +0.22 in mammals, and does it on the unsaturated pairs only. Two genes of the
same complex pointing in opposite directions, each on a different subset of pairs, is what an uninformative
screen looks like.

**The gene-level and site-level evidence do not agree on a target.** COX1 is never named here, and COX1
position 419 is H2's one candidate site. Whatever each of them is, they are not the same finding.

## What this does and does not say

It says the per-gene question has now been asked by two designs (H7's sister-pair contrasts and H3's
RELAX) and neither names a gene that holds. It does **not** say the genes are equivalent: this design uses
339 of 1,371 species, because a cherry gives one contrast, and it cannot see an effect that lives on the
internal branches. A per-gene test over the whole tree has not been run, and ND6 is the gene it should look
at first — named as a candidate, on evidence that leans on its weakest pairs.
