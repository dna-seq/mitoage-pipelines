# H41: complex IV's mito-nuclear coupling does not depend on lifespan (2026-12-04)

RM11's open item, approved by the maintainer on 2026-12-04 ("Do all"). The reading below was fixed in
`docs/HYPOTHESES.md` (H41) and committed as `fa3998b`, **before** the code was written (`2036c22`).

**The answer: the positive control passes, so the lifespan number is read, and it is as null as a number
gets — a slope of −0.017 where zero is the no-effect value, p = 0.97.** What the data cannot do is exclude
a moderate effect; the interval is given below for that reason rather than left as a bare negative.

## What was run

- Branch lengths and `erc.tsv`: Slurm job 6732850 from commit `2036c22`, rebuilding H5's chain with the
  ortholog-folder fix of 2026-11-28 and the published anchor (`first`). 67 proteins, 56 species.
- Readout: `mitoport coupling-lifespan` from commit `518ba6c` on the login node. That commit changes only
  `coupling_lifespan.py`; `select`, `align`, `branch_lengths` and `erc` are byte-identical between the two,
  so the branch lengths above are reused rather than recomputed, and `git diff` over those four files is
  empty.
- `sha256sums.txt` names the bytes of both tables and of the gene and species lists.

## The two checks that had to pass first

**The decomposition is real, not asserted.** The score is each species' own term in H5's Spearman
correlation, and the code verifies that the per-branch terms average back to `erc.tsv`: 108 correlations,
**largest difference 0.0005**. A score that failed this would have raised rather than been written.

**The positive control passes.** Across the 50 species with a terminal branch, complex IV's per-species
score beats the cytosolic controls' (Wilcoxon signed-rank, one-sided, **p = 0.0021**; medians −0.0119
against −0.0375). H5's group result survives the decomposition into single species, so the lifespan test
has something to stand on. Had it failed, H41's rule says no lifespan number is read at all.

## The result

Primary: complex IV's nuclear subunits against the mitochondrial COX genes, with log10 body mass in the
model, Pagel's lambda estimated, 49 species.

| | slope per log10 lifespan | se | p | 95% interval |
| --- | --- | --- | --- | --- |
| **complex IV nuclear / mt IV (primary)** | **−0.017** | 0.52 | **0.97** | −1.07 to +1.03 |

**No dependence detected.** The point estimate is −0.03 standard deviations of the score per tenfold
lifespan, which is indistinguishable from nothing.

**What the interval does and does not exclude.** The score's standard deviation across species is 0.683, so
the interval runs from −1.56 to +1.51 score standard deviations per log10 lifespan. Lifespan spans 1.5 log10
units in these 49 species (4 to 123 years), so across the whole observed range the data admit anything from
about −2.3 to +2.3 standard deviations. **This test excludes only a large effect.** With 49 species that was
said in advance, and it is the honest limit of the answer.

## The negative controls, and something in them worth not burying

| score | slope | p |
| --- | --- | --- |
| cytosolic control / mt III | −1.43 | 0.0012 |
| cytochrome c / mt III | −1.81 | 0.0060 |
| complex III nuclear / mt III | −1.13 | 0.040 |
| complex II (no mt subunit) / mt III | −1.17 | 0.089 |
| complex IV nuclear / mt III | −0.42 | 0.56 |
| every score against mt IV | −0.96 to +0.24 | 0.13 to 0.97 |

Against the **cytochrome b** series, four unrelated protein groups — including the cytosolic controls, which
touch nothing mitochondrial — all slope negative, and the cytosolic controls most strongly of all. H41's
rule covers the case where a negative control matches the primary; here the controls move and the primary
does not, which is the same warning from the other side. **Whatever that is, it is not mito-nuclear
coupling**: a cytosolic protein's rate has no partner in the mitochondrial genome. The likeliest reading is
that the cytochrome b rate series itself carries something that tracks lifespan across the terminal
branches, which every score built on it inherits. These are 12 uncorrected tests chosen as controls, and
this one is **not** claimed as a finding — it is recorded because reporting only the primary would hide it.

## Limits, as registered in advance

49 species; one terminal branch per species, averaging its rate over the whole branch while the lifespan is
today's (the objection that sank H3's two-step test, and it applies here unchanged); only terminal branches
carry a lifespan, so the internal branches that contribute most of H5's correlation are not read; lifespan
and mass correlate, and mass is in the model. Pagel's lambda is estimated at essentially zero for every
score but one, so these scores carry almost no phylogenetic signal — which is worth knowing about the
quantity itself and was not predicted.

## A defect found on the way, and what it cost

The first run (job 6732850) died in Bio.Phylo with "can't find a matching target below this root". The
stack pointed at a pruning loop and the cause was elsewhere: `mitoport align` writes the topology with
underscores (`peromyscus_eremicus`) while the dated tree and `composition.tsv` use hyphens
(`mus-musculus`), so the join matched nothing, every tip was pruned and Bio.Phylo raised on the last one.
A silent empty join is the real defect and the crash was only its symptom, so the fix (`518ba6c`) also
makes the code refuse to continue when fewer than ten species carry both a score and a lifespan, printing
both naming styles. The regression test was run against the unfixed code and fails there.
