# H40 — convergent codon substitutions where long life arose (RM12 step 5)

**Not detected, in both classes, and this time the instrument's range was checked first.**

The branches on which a lineage became long-lived for its body mass do **not** share more convergent codon
substitutions with each other than matched random clades of the same tree. In both classes the observed
convergence sits *below* the permutations, and the matched short-lived relatives behave the same way.

| class | origins | p | observed | permutations' median | enrichment | matched relatives' p | reading |
|---|---|---|---|---|---|---|---|
| Mammalia | 25 | 0.680 | 1.2918 | 1.427 | 0.53 | 0.755 | not detected |
| Aves | 45 | 0.895 | 1.3787 | 1.600 | 0.90 | 0.874 | not detected |

`p` is the share of 1000 clade permutations of matched number and size whose median `omegaCany2spe` over the
foreground reaches the observed one; `observed` is that median on the real foreground. An enrichment factor
below 1 means the foreground holds *fewer* branch pairs over the cutoffs than expected, not more.

**The negative is readable, which is the point of control 3.** H39's lesson was that "we found nothing" is
worth nothing unless the method could have found something. Here, of the **74,621** branch combinations in the
mammal tree **2,352** clear both cutoffs (`OCNany2spe` ≥ 2 and `omegaCany2spe` ≥ 5), and of the **67,910** in
the bird tree **2,355** do. Convergent codon substitution on these 12 genes at this depth is something CSUBST
detects in thousands of branch pairs; it does not detect it on these ones. That is a negative result, not an
unanswered question.

What it does not say: the foreground is terminal branches only, so an origin older than the tip is missed; the
12 heavy-strand genes are one linked molecule; `long_lived` is a cut of a continuous residual; and control 3
speaks about the method's range, not about its power at any particular effect size.

## How it was run

Registered in `registration.md` before a line of the code existed (commit `f5507bc`), with four amendments,
three of them before either registered foreground was run and the fourth after — read it, and in particular
amendment 4, before trusting the controls.

- **Foreground.** H26's own taken origins of `long_lived` from its committed `pairs.tsv` at `fbf36b1`: 25
  mammals, 45 birds, one CSUBST lineage each, `--fg_stem_only yes` so the branch tested is the terminal branch
  H26's pair test measured. The matched short-lived partners of the same pairs are the second arm.
- **Data.** `draw00/` of `adapt longevity-selection-prep` — the bytes H26's RELAX read: the 12 heavy-strand
  codon genes concatenated, 202 mammal and 191 bird tips, genetic code 2, on the dated tree of site commit
  `03c0949`, from build `0f4e970`.
- **Tools.** CSUBST 1.19.0 and IQ-TREE 3.1.4, model `GY+F+R4`, arity 2, cutoffs
  `OCNany2spe,2.0|omegaCany2spe,5.0`, 1000 clade permutations, seed 20261201. IQ-TREE is run by us, not by
  CSUBST, for the reason in amendment 2. CSUBST counts its own codon frequencies from the alignment because it
  cannot read IQ-TREE 3's (amendment 3), which is why the readout carries a `codon_frequencies` column.
- **Job.** `slurm/h40-convergence.sbatch`, job 6683407, from a fresh clone of `bb1d39b`, 7 h 49 m on 16 cores,
  peak 17 GB. Its log is `slurm-6683407.log`.

## The controls

All four pass; the job's own run of them failed on two lines of control 1 and both were defects of the control
itself, repaired afterwards and described in amendment 4. The repair was made after the primary was already
visible in the same log, which amendment 4 states plainly.

1. **The tool reproduces its own published example** — PGK: 1,682 combinations, 1 of 9 qualifying, branches 23
   and 51, `OCNany2spe` 5.0620, `ECNany2spe` 0.3553, enrichment 186.9, `omegaCany2spe` 12.337. The last one is
   checked to ±0.005 rather than exactly: CSUBST caches an IQ-TREE fit per working directory, is bit-identical
   against that cache, and moves the third decimal of that ratio when the fit is remade (four fits: 12.3369,
   12.3370, 12.3354, 12.3365).
1b. **The primary recomputed from the table equals the p CSUBST printed**, in all four arms (amendment 1).
2. **The matched short-lived relatives**, run as a second foreground on the same tree and alignment: 0.755 and
   0.874, so nothing separates the long-lived origins from their partners.
3. **The instrument has range** on this molecule — the thousands of qualifying combinations above.
4. **The foreground is H26's**, not re-derived: `adapt longevity-pairs` run again in the same job agrees with
   the committed `results/h26` tables on the six columns that define a pair (127 and 146 rows), and the
   foreground files are those origins in their order.

## Files

- `readout.tsv` — the table above, as the run wrote it.
- `<Class>/<arm>/csubst_cb_stats.tsv.gz` — the observed row and the 1000 permutations the primary is computed
  from; `<Class>/<arm>/csubst.log` — CSUBST's own log, including the p it prints.
- `<Class>/foreground_<arm>.txt` — the foreground as handed to CSUBST.
- `slurm-6683407.log` — the whole job, tests and breaks included.

Every `.log` kept here has its absolute paths replaced by `<clone>`, `<scratch>`, `<home>` and
`<csubst-env>/bin`: this repository is public and the machine's layout is not part of the result.
Nothing else in them is changed.

The arity-2 tables (`csubst_cb_2.tsv`, 26 MB each) are not kept here; they are rebuilt by rerunning the job.

## The species of the foreground, checked against the curation review (2027-01-01)

The run used build `0f4e970`. The review of December then marked some records as unreliable, and no correlation uses them
now. Checked against `species.parquet` of dna-seq/mitoage at `c74d659`:

| class | long-lived origins | now unreliable | matched relatives now unreliable |
|---|---|---|---|
| Mammalia | 25 | 0 | 0 |
| Aves | 45 | 2: *Turdus merula* (another species' sequence), *Alcedo atthis* (a chimera) | 2: *Periparus ater* (another species' sequence), *Ceryle rudis* (a chimera) |

The mammal foreground is unaffected. The bird result was not rerun without these records, so their effect on it is
unknown. The other tips of the two trees were not checked.
