# H40 — registration: convergent codon substitutions where long life arose (RM12 step 5)

Written and committed **before any CSUBST run on the mitochondrial alignments**, and before any statistic of such a
run was seen. What was seen first is named under "Seen before this was written". RM12's step 5 is the last step of
that item; steps 1 to 4 ran (H0 to H3, H7, H26 and the entries around them).

## The question

Long life for a given body mass arose many times in mammals and in birds. H26 asked whether selection on the 12
heavy-strand protein genes differs on those branches, and found nothing: on 41 unsaturated bird pairs the ratio
dN/dS does not move against the nearest short-lived relative (median Δω +0.009, p = 0.66), and in mammals the
pairs are too saturated to say. H26 says in its own text what it does **not** test: *convergence at single sites,
the same amino acid reached independently*. That is this entry.

**Do the branches where a lineage became long-lived for its mass carry more convergent codon substitutions with
each other than branches drawn at random from the same tree?**

## Seen before this was written, and therefore not blind

H26 whole, and the entries it rests on (H1 to H3, H7, H11, H21 to H25): no single residue robustly associated with
lifespan; dN/dS unchanged at the origins; RELAX finding selection *relaxed*, not intensified, on the long-lived
clades (mammals K = 0.74 above all 20 control draws, birds K = 0.94 above 19 of 20); no positive selection at the
origins; lifespan not predicting the substitution rate on 339 sister pairs. H39, run the day before this entry: a
blind scan of every reading frame finds nothing kept beyond its own gene, and its registered primary turned out to
be the wrong instrument. All of that leans against a positive here, and the prediction below is kept as the
published one anyway.

Also seen, and the reason this entry is written now: H26's foreground **already exists** and is not re-derived
here. `results/h26/Mammalia/pairs.tsv` and `results/h26/Aves/pairs.tsv` at commit `fbf36b1` hold, for the primary
trait `long_lived`, **25 taken origins in mammals and 45 in birds** — each a lineage that became long-lived for its
mass, counted once, with a matched short-lived relative and an outgroup. Nothing about those origins is re-picked
after this entry; the counts above are read off the committed files and are fixed.

No CSUBST run on any mitochondrial alignment has happened.

## Fixed before the run

### Data and inputs

- *Build* `longevity-genie/mitoage` **0f4e970**; the site's dated tree at **03c0949**; retired records out. The same
  two classes as H26, each its own analysis and its own reading: **Mammalia** and **Aves**.
- *Species, alignment and tree* are **H26's own selection inputs, rebuilt, not re-chosen**: `draw00/` of
  `mitoage adapt longevity-selection-prep --class <Mammalia|Aves>`, which writes `concat.fna` (the 12 heavy-strand
  codon genes concatenated, in frame), `tree.nwk` and `tips.txt` over the species of that class that have a
  `long_lived` state, a tip in the dated tree, all 12 alignments and translation table 2. Those are the bytes H26's
  RELAX and aBSREL read, and H26's readout job already showed they rebuild identically; control 4 below checks it
  again here.
- *Tree given to CSUBST*: the same tips, rooted, with the dated tree's **topology**. Branch lengths are estimated
  by IQ-TREE under the codon model as CSUBST's own pipeline does; the dated tree's durations are not used as
  substitution lengths.
- *Genetic code* 2 (vertebrate mitochondrial), passed as `--genetic_code 2`.
- *Versions*, pinned and named here: **csubst 1.19.0** (bioconda, `py313h534650d_0`) and **IQ-TREE 3.1.4**
  (bioconda, `h8471819_0`), in the micromamba environment `mitoage-csubst`.

### The foreground

One CSUBST lineage per **taken origin** of the primary trait `long_lived`, named by the origin's `sp_trait` slug,
read from the two `pairs.tsv` files at `fbf36b1` with `taken == True` and `trait == long_lived`: 25 lineages in
mammals, 45 in birds. Each lineage holds that one species, so with `--fg_stem_only yes` the foreground is that
species' **terminal branch** — the same branch H26's pair test measured. The sensitivity trait
`long_lived_in_order` is **not** run here; neither is the saturated/unsaturated split, which belongs to H26's
distance test and not to a substitution count.

### The run

`csubst analyze` per class, once:

```
--alignment_file concat.fna --rooted_tree_file tree.nwk --foreground foreground.txt
--genetic_code 2 --fg_format 1 --fg_stem_only yes --fg_exclude_wg yes --exclude_sister_pair yes
--max_arity 2 --exhaustive_until 2 --fg_clade_permutation 1000 --random_seed 20261201
--cutoff_stat 'OCNany2spe,2.0|omegaCany2spe,5.0'
```

Everything else is the tool's default, including `--iqtree_model ECMK07_GY0K+F+R4`, `--min_sub_pp 0` and
`--substitution_posterior joint`. **Arity 3 and higher is not run** (combinatorial explosion), and no recoding
scheme is used (`--nonsyn_recode no`). Per-combination ωC p-values (`--calc_omegaC_pvalue`) are **not** computed:
they would put 300 tests in mammals and 990 in birds where this entry asks one question per class, which is the
shape H39 ran into.

### Primary readout, one per class

**`clade_p`**, CSUBST's own permutation p-value of foreground convergence on `omegaCany2spe` at arity 2, from
`csubst_cb_stats.tsv` (the log prints it as *"P value of foreground convergence (omegaCany2spe) by clade
permutations"*), over **1000** permuted foregrounds of matched number and clade size. One number per class; no
correction across the two, which are reported separately and never pooled.

**Secondary, reported beside it and not corrected**: the foreground's median `omegaCany2spe`, the permutation
median, the total `OCNany2spe` against `ECNany2spe`, and `fg_enrichment_factor` (the share of foreground branch
combinations passing both cutoffs against the share among all combinations).

### Predicted

If long life selects the same codon changes independently, foreground combinations carry more convergent
nonsynonymous substitutions than chance: `clade_p < 0.05` with the observed median `omegaCany2spe` **above** the
permutation median. Direction is predicted; no effect size is.

### Reading, fixed now

- **Detected** — `clade_p < 0.05`, observed median above the permutation median, control 2 (the matched
  short-lived branches) **not** also below 0.05, and control 3 passed.
- **Not separated from the matched relatives** — `clade_p < 0.05` but control 2 is also below 0.05. The signal is
  then not about long life, and nothing is claimed.
- **Not assessed** — control 3 fails in that class (see below), whatever `clade_p` says.
- **Not detected** — anything else, reported with the observed median, the permutation median and the enrichment
  factor.
- A result in one class and not the other is said as such and is **not** called convergence across classes
  (H26's rule, kept).

### The four controls, with their numbers named in advance

1. **The tool reproduces its own published example.** `csubst dataset --name PGK` then `csubst analyze` with that
   dataset's `foreground.txt` and defaults must give: 1,682 branch combinations examined, **1 of 9** foreground
   combinations qualifying (enrichment factor **186.9**), that one combination being branches **23 and 51** with
   `OCNany2spe` **5.0620**, `ECNany2spe` **0.3553** and `omegaCany2spe` **12.3369**. Measured on this machine on
   2026-12-01, before this entry was committed and before any run on mitochondrial data; it must come out equal to
   the four decimals printed. *Note, measured at the same time and fixed here so it cannot be read as a result
   later:* the same PGK foreground gives `clade_p` = 0.11 over 100 permutations. A foreground of one combination
   is near-powerless under the permutation test; the foregrounds here hold 300 and 990 combinations.
2. **The matched short-lived branches.** The whole run again, per class, with the foreground replaced by the 25 and
   45 `sp_other` slugs of the same rows — each origin's nearest relative that did **not** become long-lived. They
   share the tree, the genes, the clade sizes and the ascertainment, and differ in the trait. If they are
   significant too, the primary is read as "not separated from the matched relatives".
3. **The instrument has range on this molecule.** At least one branch combination anywhere in the class's tree
   must pass both cutoffs (`OCNany2spe` ≥ 2 and `omegaCany2spe` ≥ 5). If none does, the statistic cannot be
   positive on these 12 genes at this depth, and the class is reported **not assessed**, never as "no
   convergence". This is the control H39 lacked: its registered primary could not have given a usable answer, and
   that was only visible afterwards.
4. **The inputs are H26's, byte for byte.** `concat.fna`, `tree.nwk` and `tips.txt` of `draw00` are rebuilt from
   build 0f4e970 and the dated tree and compared with the files H26's runs read; and every one of the 25 + 45
   foreground slugs, and of the 25 + 45 control slugs, must be a tip of the tree it is used with. Any mismatch
   stops the run.

Controls 1, 3 and 4 decide the exit: the run fails and nothing is read if any of them does not hold. Control 2 is
read beside the primary, not before it.

### Known weaknesses, said in advance

- The foreground is **terminal branches only**. An origin older than the tip is missed, and substitutions on the
  stem of a long-lived clade are not counted. H26's pairing made the same choice, which is why the two agree on
  what they are about; it is still a restriction, not a neutral one.
- The 12 genes are **one linked molecule**. That is why there is one test per class and no per-gene readout.
- `long_lived` is a cut (upper quarter against lower half) made of a continuous residual, and maximum lifespan
  grows with how well a species is studied. Both are H26's weaknesses, inherited whole.
- CSUBST's convergence statistic can be inflated by shared ancestry and by long branches. The clade permutation
  (matched number and size) is the answer to the first, the matched short-lived foreground to the second; neither
  is a proof that it is answered.
- **Power is unknown.** Control 3 says whether the statistic has any range here; it does not say the test could
  detect a convergence of a given size. A "not detected" is therefore reported as what it is.

### Stop rule

If both classes read "not detected" with control 3 passed, RM12 step 5 is answered for these genes at this
resolution: no higher arity, no recoding scheme, no second trait definition and no PCOC or RERconverge run without
the maintainer's word. If a class reads "not assessed", that is said plainly and the reason named, and whether to
go further is the maintainer's call.

### Seeds and reproducibility

`--random_seed 20261201` on every CSUBST call. The run goes from a fresh clone of `main` on the cluster, and the
result names its commit, its job id and the versions above.

## Amendments

Any change after this file is committed is appended here, dated, saying whether it was made before or after any
number of the run was seen.

### 1. Where the primary number comes from (2026-12-01, before any run on mitochondrial data)

The text above says `clade_p` is a column of `csubst_cb_stats.tsv`. **It is not.** csubst 1.19.0 writes that file
with one row per permutation plus one observed row (`mode == "exhaustive"`), and prints the p-value only to its
log. The primary is therefore **computed from the table**, by the definition csubst's own log uses:

> p = (permutation rows whose `median_omegaCany2spe_fg` is at or above the observed row's) / (number of
> permutation rows)

Checked against the PGK example before this amendment was written: the table gives 11 of 100 at or above the
observed 12.3369, p = 0.11, equal to the number csubst logs. That equality is added to **control 1**: the p
recomputed from the table must equal the p csubst prints, in every run.

Nothing else changes: the statistic, the foreground, the number of permutations, the reading and the controls
stand as written above. The foreground file names tips as the alignment and tree spell them, with the slug's
hyphens written as underscores (`panthera-leo` → `panthera_leo`), which is the build's own tip spelling and not a
choice made here.

### 2. The codon model, and who runs IQ-TREE (2026-12-01, before either registered foreground was run)

Two things in the run block above do not work, and both were found by a timing probe whose foreground is **25
tips of the mammal set drawn at random with seed 99** — not the trait arm, not the control arm, and no registered
readout. Nothing of either registered foreground has been run.

- `--iqtree_model ECMK07_GY0K+F+R4`, CSUBST's default and what the block above inherits, **refuses a non-standard
  genetic code**: IQ-TREE stops with *"For ECMK07 a standard genetic code must be used"*. The mitochondrial code
  is not optional here, so the model changes to **`GY+F3X4+R4`** — a mechanistic codon model, which takes any
  code, with empirical codon frequencies from the three positions and four free rate categories. CSUBST supports
  `GY` as a base model.
- CSUBST calls IQ-TREE with `-T AUTO`, and that **aborts** on this alignment (SIGABRT inside
  `PhyloTree::testNumThreads`). IQ-TREE is therefore run by us, once per class, with a **fixed** thread count and
  the same arguments CSUBST would have passed (`-te` the given topology, `--ancestral --rate`, `-seed 20261201`),
  and its files are handed to CSUBST through `--iqtree_treefile`, `--iqtree_state`, `--iqtree_rate`,
  `--iqtree_iqtree` and `--iqtree_log`. The reconstruction is the same one CSUBST would have made; it is made
  where it can be seen, and the two arms of a class read one fit.

Both are forced by the tools, neither touches the foreground, the statistic, the permutation or the reading.

### 3. The codon model again, and where its codon frequencies come from (2026-12-01, before either registered foreground was run)

Amendment 2's `GY+F3X4+R4` does not work either, and the same probe found it (25 mammal tips, seed 99; no
registered foreground has been run). IQ-TREE 3 fits it and finishes, and CSUBST then stops with *"Failed to parse
equilibrium frequencies from iqtree3 output. Missing codon(s): AAA,AAC,AAG,AAT,..."*: `+F3X4` prints the twelve
nucleotide frequencies it is made of, never the 60-codon table CSUBST reads. The model is therefore
**`GY+F+R4`** — the same mechanistic codon model with a full set of empirical codon frequencies, which is the
`+F` of CSUBST's own default. With it the probe ran end to end: IQ-TREE 2,048 s, CSUBST 2,456 s, and a further
269 s for a 20-permutation run.

**What CSUBST substitutes, said here because it says it only in its log.** Even with `+F` it prints

> Could not parse codon frequencies from IQ-TREE 3 output. Estimating empirical codon frequencies from
> alignment: ... Instantaneous substitution rate matrix will be generated using the base model: GY+F

so the codon frequencies of CSUBST's rate matrix are **counted by CSUBST from the alignment**, not taken from
IQ-TREE's fit. Both are empirical counts of the same codons of the same alignment, so they should agree closely;
they could not be compared, because IQ-TREE 3 does not print the table. The ancestral reconstruction CSUBST
reads is IQ-TREE's, under `GY+F+R4`, unchanged. The run records which of the two sources was used, as a column
of the readout, so a later version of either program that parses the table is visible rather than silent.

This is now a **known weakness**: the rate matrix's frequencies and the reconstruction's frequencies are two
estimates of one thing, made by two programs, and only one of them can be read.

Nothing of the foreground, the statistic (`omegaCany2spe`), the 1000 permutations, the four controls or the
reading changes.

### 4. Control 1 failed, and both of its failures were the control's own (2026-12-01, **after** the registered run)

This is the first amendment written after a registered number was seen, and it is written because the run did
what the stop rule says: job 6683407 finished all four arms and then **exited non-zero on control 1**. Two of
its seven lines failed. Neither is CSUBST failing to reproduce its example; both are defects of the control.

**What I had already seen when I wrote this.** Control 1b prints the four p-values as it checks them, and it
runs in the same job, so the primary (mammals p = 0.680, birds p = 0.895, both arms of both classes above 0.5)
was in the log in front of me before control 1 was settled. The repairs below were made knowing the answer.
They are stated so a reader can judge them in that light; neither touches a number of the primary, and the
reading is the same under the control as it was written and under the control as repaired.

- **`fg_enrichment_factor` read as NaN.** CSUBST 1.19.0 writes that column name **twice** in the header of
  `csubst_cb_stats.tsv` and leaves the first copy empty; pandas renames the second, so reading the name alone
  gives nothing. The registered 186.9 is reproduced exactly — it is 186.8889, in the second column. The control
  and the readout now try every column of that name and take the first that holds a number. A plain code
  defect, with a test and a break of its own.
- **`omegaCany2spe` 12.3370 against the registered 12.3369, at a tolerance of 5e-5.** This one is a defect of
  the registration, not of the code. The example's numbers rest on an IQ-TREE fit CSUBST makes for itself and
  caches per working directory: with that cache the output is bit-identical at any thread count and with or
  without a seed, but a **fresh fit of the same data moves the third decimal**. Four fits measured today:
  12.3369 (the run the registration quoted), 12.3370 (the registered run's), 12.3354, 12.3365 — a spread of
  0.0016. The counts, the branch pair, `OCNany2spe` and `ECNany2spe` were identical across all four; only their
  ratio moves. Asking a ratio to come back to 5e-5 asked for a precision the tool does not have, and the
  registration asked it because it quoted one run as if it were the number. The tolerance for
  `omegaCany2spe` alone is now **0.005**, three times the measured spread; everything else in control 1 keeps
  its exact comparison.

**Why the primary is still read.** The stop rule exists so that a tool which cannot reproduce its own example
is not trusted with ours. CSUBST reproduced it: 1,682 combinations, 1 of 9 qualifying, branches 23 and 51,
`OCNany2spe` 5.0620, `ECNany2spe` 0.3553, enrichment 186.9, and `omegaCany2spe` to the precision it has. The
gate's purpose was met and its arithmetic was wrong. A reader who disagrees has the numbers to disagree with:
the run stands at commit bb1d39b, and the repaired control is a separate commit made afterwards.

The run is **not** repeated under the repaired control: the arms' outputs are the same bytes, and re-running
would only refit IQ-TREE and move the example's third decimal again.
