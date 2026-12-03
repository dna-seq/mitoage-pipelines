# What TimeTree says about the nine tied node pairs (2026-12-02)

The dated tree handed to H3's ages-held Coevol run has nine internal branches of exactly zero duration. This
asks where they come from, by querying TimeTree again for those nine parent/child pairs.

**The answer: seven of the nine are TimeTree's own ties, not ours.** There is no raw date to recover for them.

| | ties | what TimeTree returns |
|---|---|---|
| same age | **7** | the parent's age equals the child's to the last decimal, even asked across the split |
| parent younger | 1 | tie 3: 75.954 against the child's 79.302 — a real contradiction of 3.348 My |
| parent older | 1 | tie 8: 69.552 against the child's 67.814 — but the committed tree says 67.814; unexplained, see below |

## Why it was asked twice

A node's age is the divergence between its two child clades. `build2/tree.py` dates a node by sending TimeTree
up to three NCBI taxids from each of its **first twelve children**. For a parent whose extra species fall
outside that window, every taxid sent can come from one side of the split, and TimeTree then resolves the query
to the child's own node and returns the child's age — a tie, created by the question rather than by the data.

So each pair was asked twice:

- `probe_builder_rule.py` -> `builder_rule.tsv`: the builder's rule, reproducing what the build did.
- `probe_across_the_split.py` -> `across_the_split.tsv`: the parent asked with taxids taken deliberately from
  **both** sides of its split. This is the query that settles it.

Both run against the committed Coevol input tree (`tests/data/coevol_dated106.nwk`) and the full dated tree
(`data/interim/tree/dated.nwk`), mapping each tie onto the full tree before asking. Taxids come from
`data/input/mitoage/lifespan_observations.parquet`. Neither writes into the repository.

## Reading the two tables

`builder_rule.tsv` carries both the committed ages and TimeTree's answers under the builder's rule.
`across_the_split.tsv` carries the parent asked across its split. **Compare `timetree_across_split` against
`timetree_child`, not against the committed ages**, and with a tolerance of about 1e-4: the committed tree keeps
six decimals, so a difference below that is rounding and not a date. The `verdict` column of
`across_the_split.tsv` was written with a 1e-9 tolerance and calls three of the seven ties an artifact on a
difference of about 2e-7; **that column is wrong and the table above is the corrected reading.** It is left in
place rather than edited so the error is visible.

## What it means for the rerun

For seven of the nine, a positive duration cannot be recovered from the source — it would be chosen by us. The
second outside review warned about exactly this: a geometric rule supplies no evidence about how far apart two
divergences were. Those seven are unresolved splits being carried in a tree that must be binary.

Tie 8 is different and is **unexplained**, which is worth saying plainly because the first version of this file
explained it wrongly.

It said the builder's rep rule had recorded an age 1.738 My too young for that parent. That is not supported by
the data in this folder: `builder_rule.tsv` shows the parent returning **69.552** under the builder's own rule as
reproduced here, which is the right answer, not a too-young one. Both query forms agree on 69.552. Yet the
committed tree carries **67.814** for that parent, exactly its child's age — which is the monotonicity rule's
signature, the same as tie 3.

So what is known is only this: TimeTree today gives that parent 69.552 under either query, and whatever the build
received when it ran must have been younger than the child for the monotonicity rule to have fired. Why the two
differ is not established here. The candidates — a different child ordering in the OpenTree induced tree, so a
different set of representatives; a transient or failed answer at build time; a TimeTree update since the build —
have **not** been tested, and none of them is claimed. Settling it needs the build's own OpenTree query, which is
not on this machine.

Tie 3 is a genuine contradiction in TimeTree's own dates, which the builder's monotonicity step papered over by
raising the parent to the child's age.
