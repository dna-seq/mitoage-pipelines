# The embedding side of the interface test, registered before it is run

2026-11-30, pipelines e69210b. Written and committed before any `esm_` number exists. The embeddings it
runs on were rebuilt the same day (job 6680785) from sequences the fixed `mitoport select` wrote, after the
published ones were found to hold TXN2 for TXN and POLR2D for RBP4 (`results/h6/embeddings-gene-check.txt`).

## What is being asked

H5 and H14 asked whether the nuclear–mitochondrial coupling belongs to the residues that touch, and answered
no — but with one measure only, the fraction of differing alignment columns (`seq_`). The other measure the
test was built with, the cosine distance of ESM-2 650M per-residue embeddings averaged over the same position
sets (`esm_`), has never been run for any complex: H14's job passed `--skip-esm`, and every `esm_` column is
empty in all four of its `coupling.tsv`. This runs it.

It is the same question with an independent measure, not a new question. Two measures disagreeing would be
the interesting outcome, and it is the outcome this registration exists to keep honest.

## The run

`mitoport iface --complex IV` and `--complex III`, on the contact maps, alignments, build and tree of the H14
run (job 6488097's chain, `results/job1-contacts/`), with `--esm` pointing at the rebuilt folder and nothing
else changed. Complexes I and V cannot be asked: the embedding dataset covers H5's 62 genes, which hold no
complex I or V subunit.

## The reading, fixed now

- **Primary**: the median `esm_excess_mt` of the complex's nuclear subunits ("complex IV partner", "complex
  III partner") against the cytosolic controls', Mann-Whitney over proteins, two-sided, as the `seq_` side is
  read. The interface is special in a complex when its partner group is above the controls at p < 0.05.
- **Complex IV is the one that can show it.** It is where the whole-protein coupling exists (+0.58 against
  +0.03 for the controls). Complex III's whole-protein coupling is null, so a positive `esm_` result there
  without one in complex IV is reported and not read as support; it would be a reason to look for a
  measurement artefact, not for a finding.
- **Secondary, reported either way**: the median `esm_excess_nuc` (a subunit's interface against its own
  other columns), and each group's `esm_contact_iface`.
- **The positive control is the `seq_` side of the same run.** It must reproduce the published medians, which
  this run recomputes rather than quotes: complex IV partner `seq_excess_mt` +0.0486 against the cytosolic
  controls' +0.0136, complex III partner +0.0476 against +0.0241. The two wrong genes are cytosolic controls,
  so the control medians may move; a partner median that moves is a sign the run is not the published one and
  the result is not read until that is explained.
- **Stop rule.** If the `esm_` side agrees with the `seq_` side — no excess over the controls in complex IV —
  the contact-residue branch is closed on two independent measures and nothing further is run on it. H5's
  stop rule for that branch stands either way; this run decides whether it stands on one measure or two.

## What would make the result unreadable

- A partner group with fewer than five proteins carrying an `esm_` value, which no Mann-Whitney is read from.
- A rebuilt gene whose species coverage differs from the published by more than a tenth other than TXN, whose
  coverage the fix is known to move (183 sequences to 153).
