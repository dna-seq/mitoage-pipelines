# H43: complexes I and V are not assessed; the design's control fails on this matrix (2026-12-07)

RM11's last item. The reading was fixed in `docs/HYPOTHESES.md` (H43) and committed as `9016f3c`, **before**
the code was written (`3b4863b`).

**The answer: not assessed, for both complexes. Each one's positive control failed, and by H43's own rule
no lifespan number is read for a complex whose control fails.** Nothing that looked like a finding is being
withheld: both primaries were null anyway, and the full table is in `complexes_lifespan.tsv`.

## The positive controls, which decide the entry

Each complex's per-species coupling score must beat the cytosolic controls' (one-sided Wilcoxon signed-rank,
H5's own result re-expressed per species — the control H41 used and passed).

| | n | p | median, the complex | median, the controls | |
| --- | --- | --- | --- | --- | --- |
| complex I | 41 | 0.2862 | +0.0914 | +0.0352 | **fails** |
| complex V | 41 | 0.5799 | −0.0352 | −0.0070 | **fails** |

Complex I is at least in the right direction and merely not significant. Complex V is **below** its
controls, which is not a weak coupling but no coupling at all on this measure.

## Why this is about the matrix, not about complexes I and V

The same run read **complex IV** again, on the same species and the same control set
(`coupling_lifespan_wide.tsv`). H41 passed that control at p = 0.0021 on its own matrix. Here it gives

| | n | p | median, complex IV | median, the controls | |
| --- | --- | --- | --- | --- | --- |
| complex IV | 41 | 0.1839 | −0.0033 | +0.0052 | **fails** |

**The design's own positive control fails on this matrix for the complex it was built on.** So the right
reading of H43 is not "complexes I and V do not couple" but "this matrix cannot support the test", and the
cause is visible: adding 52 genes cut the species set, because `mitoport align` keeps the species present in
*every* gene it retains. 46 species in the matrix against H41's 56, 41 terminal branches against 50, and 21
cytosolic controls against 30. H43's entry predicted 56 and 49; that prediction was wrong and the entry says
so.

## The coupling itself is there at the branch level, and does not survive the decomposition

`erc.tsv`, over 80 branches rather than 41 terminal ones, medians against the cytosolic controls:

| nuclear group | vs its own mt series | p |
| --- | --- | --- |
| complex I nuclear (n=35) | **+0.12** | **0.0032** |
| complex V nuclear (n=15) | −0.03 | 0.047, the wrong way |
| complex IV nuclear (n=11) | +0.06 | 0.19 |

So complex I's nuclear subunits do follow their own mitochondrial genes across branches, and the signal is
real at p = 0.0032 — it just does not survive being cut down to the 41 terminal branches that carry a
lifespan. That is H41's third known weakness, stated in advance there and now measured: the internal
branches carry most of the correlation and are the ones no lifespan can be attached to.

**This is not a lifespan result and is not read as one.** It is the coupling H5 measures, on a wider gene
set, and it is reported here because it says where the test lost its power.

## What was run

- Alignments, topology and branch lengths: Slurm job **6757014** at commit `3b4863b`, 114 genes (H5's 62
  plus complex I's 37 and complex V's 15, from H19's ortholog folders — nothing downloaded).
- `erc` and both readouts: rerun at `7f4d5a6` on the login node under `nice -n 15`, reusing job 6757014's
  branch lengths unchanged. No second cluster job: the matrix was never wrong, only the grouping of its
  genes.
- The decomposition check passed: 202 correlations, largest difference **0.0005** against `erc.tsv`.
- `sha256sums.txt` names the bytes of every table and input.

## Job 6757014 failed first, and the failure was real

Its H43 readout refused at the decomposition check, largest difference 0.1708 against a tolerance of 0.005.
The cause was the trap H43's entry names, one step earlier than the entry's fix: `mitoport erc` builds its
cytosolic control as *every nuclear gene in no group*, exactly as the readout does, and `genes.GROUPS`
names neither complex I nor V. So `erc.tsv` was written with all 52 subunits under test inside the
background every gene is divided by, while the readout correctly excluded them. The two disagreed and the
check refused to write a score.

**The guard worked; its application was incomplete.** `erc` and `coupling-lifespan` now take the group set
too (`--complexes-i-and-v`), and the whole chain agrees. The defaults are untouched and H41 still
reproduces byte for byte against `results/h41/coupling_lifespan.tsv`.

That failed run also produced a complex IV control of p = 0.0457, which **passed**. It is wrong and is not
used: with 52 extra proteins in the control group, the controls' median was dragged down and complex IV
looked better by comparison. Cleaned up, the same comparison gives p = 0.1839 and fails. It is recorded
here because a number that flips a control from pass to fail under a bug is worth knowing about.

## What this leaves open, as a question and not a plan

Complex I's branch-level coupling at p = 0.0032 is the one thing here worth another entry. The obvious
design is to run each complex on its **own** matrix — H5's 62 genes plus only that complex's subunits —
which would cost far fewer species than adding both at once, since the species set is an intersection over
every retained gene. Whether that recovers the control is unknown and must not be assumed: complex IV's
control failed here at 41 terminal branches and H41 passed it at 50, so the threshold is somewhere between,
and a design that merely gets closer to 50 is not evidence of anything until its control passes. **That is
a new hypothesis to register, not a re-read of this one**, and it is not run on the strength of a control
that failed.

**Verdict: not assessed, both complexes — the design's positive control fails on this matrix, including for
complex IV, which H41 passed.**

## Which protein form each species contributed (recorded 2026-12-28)

`slurm/h43-complexes-lifespan.sbatch` calls `mitoport select` without `--anchor`, so it used the default rule, `first`: each species gives the
protein form closest in length to the first human RefSeq protein in NCBI's file order. That order is by accession and
has no biological meaning, so for some genes the reference is a short form. The newer rule, `longest`, takes the
longest human form. This run is later than the newer rule and did not use it; the question below named only the earlier analyses, and the same default is applied here. The analysis was not rerun under `longest`, so whether its numbers would move is unknown.
It stays as it is because the question put to the maintainer (https://github.com/longevity-genie/desk/issues/100) ran out unanswered and this was its default.
How the two rules differ is measured in `results/h37/partC/README.md`.
