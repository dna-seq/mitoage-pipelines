# H37 part C — the gene set, resolved before anything is tested (2026-11-28)

Part C asks whether the per-branch rate of a mitochondrial tRNA covaries with the per-branch rate of its own
nuclear synthetase more than with the others', the mispairing being the null H5 defines. **Nothing of that is run
yet.** This folder holds only the first step the entry names: *which* nuclear gene is "its own synthetase", read
from NCBI at run time rather than from the entry. It is written down now, with the table it produced, so that the
pairing cannot be adjusted later to suit a result.

The entry's precondition was met by part A: its rate driver reproduces H7's protein-gene table in all 655 rows.

## What was run

`mitoage mitoport synthetases` (`src/mitoage_pipelines/mitoport/synthetases.py`), on 2026-11-28. The NCBI answer it
read is kept outside the repository (61 MB of gene records); a rerun with `--xml` pointing at a saved answer
repeats the run on the same bytes, and without it the search is made again, which may give a different set as NCBI
re-annotates.

## The rule, and why it is this one

A search for the mitochondrial synthetases *by their own words* does not find them, and that is not a detail: each
of the obvious queries is wrong in a way that would have gone unnoticed in the table.

| query, human genes, alive | returns |
| --- | --- |
| `"tRNA synthetase 2, mitochondrial"[Title]` | 0 — NCBI does not index gene descriptions in `[Title]` |
| `"mitochondrial aminoacyl-tRNA synthetase"` | 6 of them |
| `"aminoacyl-tRNA ligase activity"` | 38, and **HARS2 is not among them**, nor is the gene for histidine found any other way |
| `"tRNA ligase activity"` | 42, which contain every one of them |

So the search is the widest of the four, and the narrowing is done on each record, not in the query:

1. **`mitochondrial`** — NCBI's own description ends in `, mitochondrial`. 16 genes.
2. **`dual`** — it does not, but the gene carries a mitochondrial cellular component *and* a GO process naming a
   mitochondrial aminoacylation. 2 genes (GARS1, YARS2).
3. **`ambiguous`** — a mitochondrial component with no such process. 2 genes (KARS1, QARS1). **Not used**, and
   written into the table as not assessed with its evidence. A mitochondrial component on its own is also what a
   cytosolic synthetase with one stray annotation looks like, and this rule does not tell the two apart.
4. **`other`** — no mitochondrial component. 22 genes.

**The amino acid is taken from the description, never from the GO process terms.** NCBI's process annotation for
DARS2, the aspartyl synthetase, reads `mitochondrial asparaginyl-tRNA aminoacylation`: at least one gene of the set
has a process term naming the wrong amino acid, while description and symbol agree. A test holds that record so the
rule cannot drift back.

## What it gave

**18 of the 20 amino acids have a gene** (`synthetases.tsv`): Ala AARS2, Arg RARS2, Asn NARS2, Asp DARS2, Cys
CARS2, Glu EARS2, Gly GARS1, His HARS2, Ile IARS2, Leu LARS2, Met MARS2, Phe FARS2, Pro PARS2, Ser SARS2, Thr
TARS2, Trp WARS2, Tyr YARS2, Val VARS2.

**Two are not assessed, and both were foreseen in the entry**, which is a check on the rule rather than a
coincidence: the entry says Gln has no direct synthetase and that two of the set are dual-localised.

- **Gln** — the mitochondrial Gln-tRNA is not charged by a synthetase at all but by the GatCAB
  amidotransferase, which has no tRNA ligase activity and so is not in the search. QARS1, the cytosolic
  glutaminyl synthetase, comes out `ambiguous` on its mitochondrial-matrix component and is not used.
- **Lys** — KARS1 is dual-localised in the literature, but NCBI gives it mitochondrial components with no
  mitochondrial aminoacylation process, so this rule cannot separate it from QARS1. It is not used. The cost is
  stated here rather than paid quietly: part C will test 18 pairs, not 20, and tRNA-Lys and tRNA-Gln are left out.

## The orthologs, and a defect found in taking them (2026-11-28)

The 18 ortholog sets are downloaded over Mammalia (`mitoage download orthologs`, 2026-11-28; the files are outside
the repository). Taking one protein per species out of them turned up something that is not part C's own and is
reported rather than worked around.

`mitoport/select.py` picks, for each species, the isoform whose length is nearest the human one — and took "the
human one" to be **the first human RefSeq protein in NCBI's file order**. That order is by accession and means
nothing biologically: a gene whose alternative isoforms were accessioned after its canonical one (`NP_001…` sorts
before `NP_0…`) anchors on an isoform. Measured on this machine's 72 ortholog sets, the first human protein is not
the one NCBI tags `[isoform=1]` in 11 of the 18 synthetases and in 20 of the 54 genes of H5's set. Where the
anchor lands on a short isoform the whole column follows it: CARS2 anchored at 302 residues against a canonical
564, and 161 of its 181 species then came out more than 20% from the anchor.

So `select` now takes an anchor. `first` is the old rule and stays the **default, so that no published number
moves**; `longest` takes the longest human RefSeq protein, which depends neither on file order nor on an isoform
tag — NCBI writes `[isoform=1]`, `[isoform=a]`, `[isoform=X1]` or nothing, so no tag rule covers every gene — and
the fullest annotated form is what an alignment of orthologs is for. **Part C uses `longest`, fixed here before any
rate is computed.** Over the 18 synthetases the species per gene do not change; what changes is which isoform each
species contributes, and the count of species more than 20% from the anchor falls from **396 to 28**, nearly all of
it in three genes (CARS2 161 to 5, RARS2 115 to 0, NARS2 92 to 2).

Whether the earlier mitoport runs that used the old anchor should be done again under the new one is not part C's
to decide. It was asked at https://github.com/longevity-genie/desk/issues/100 and ran out unanswered on 2026-12-28:
they stay as they are, their folders name the rule they used, and a new analysis passes `--anchor longest`.

## A third amino acid is not assessed, and this was decided before any rate existed (2026-11-28)

The test runs on the mammals H5's run used, so that the coupling the bar compares against is measured on the same
branches. H5's set is 62 mammals, and `mitoport align` wants a complete matrix: a species missing from one gene is
missing from all of them.

**HARS2 does not cover them.** Its NCBI ortholog set holds 164 genes where the other seventeen hold about 270, and
it reaches 38 of H5's 62 mammals where every other synthetase reaches 60 to 62. Keeping it would set the complete
matrix at **35 species**; dropping it gives **57**. That is 22 species taken off all seventeen other pairs to keep
one, and it is the whole weight of a pair that would itself rest on 38.

So **histidine is not assessed for want of orthologs**, and it is recorded here with its number rather than left
to fall out of a later step. Dropping YARS2 as well would give 59 instead of 57, which is not worth an amino acid,
so it stays.

**Part C therefore tests 17 pairs**: 20 amino acids, less glutamine (charged by GatCAB, not by a
synthetase), lysine (KARS1's annotation cannot be told from a cytosolic synthetase's) and histidine (orthologs).
Each of the three is a different reason, and none of them is a result about rates.

The species count above is hand arithmetic over the ortholog counts, and the run did not reproduce it: **the run
gives 59 mammals, not 57** (see "What the run gave"). `mitoport align` computes its own set of sufficiently
complete species before intersecting, which both drops genes this arithmetic kept and admits species H5's run
lacked. The 17 pairs held; the species count did not, and the run's number is the one part C uses.

## The alignments and the branch lengths (`slurm/h37-partC-align.sbatch`, 2026-11-28)

The first step that runs anything is one job: one alignment and one set of branch lengths per protein, on one
fixed topology, for the synthetases together with the 62 nuclear ortholog sets of H5's run (its complex subunits,
its matrix enzymes and its cytosolic controls). **It computes no rate and no pairing.** Three things about it
were fixed before it was submitted, and are written here rather than after the fact.

- **The gene set is not written into the job.** The job reads it again from the NCBI answer part C recorded, and
  compares the table it gets with `synthetases.tsv` above. If NCBI's records have moved, the job says so and
  fails rather than quietly testing a different set. A second guard (`slurm/h37-partC-genes.py`) compares the
  ortholog folders with that table: a folder left over from another run would enter the matrix as if the rule had
  chosen it, and a chosen gene nobody downloaded would leave it as if the rule had rejected it, and neither is
  visible in a correlation afterwards.
- **HARS2 is left in the folder on purpose.** `mitoport align` already drops a gene that misses more than 12% of
  the species most genes have, and HARS2 reaches 38 of H5's 62 mammals, so that rule should drop it unaided. The
  decision above was taken by hand from the ortholog counts; letting the code's own rule reach it is a check on
  that arithmetic, and the job prints which genes were dropped. If the rule keeps HARS2, the hand decision is
  what is wrong and will be looked at again, not overridden.
- **H5's nuclear proteins are aligned again here under the new anchor**, not copied from H5's run. They have to
  be: part C's branch lengths and theirs must come off one topology and one species set, and H5's run used the
  old `first` anchor. So the background the bar is read against is recomputed inside this run, and H5's own
  published numbers are untouched by it. The two therefore agree on method and may differ in the third decimal;
  where part C quotes H5's coupling it will quote the number measured here, and say so.

MAFFT runs on one thread, which is slower but repeatable: with more than one, its iterative refinement differs
between runs, and a pre-registered pairing has to be reproducible from this commit. Each guard of the gene set
and of the anchor is broken in turn inside the job (`slurm/h37-partC-mutations.py`, 20 mutations, every one of
them checked against the tests before the job was written: all 20 are caught).

## What the run gave, and the defect it found (2026-11-28)

The job ran twice. **The first run (pipelines `c214467`) found a defect in `mitoport select` that no test and no
reading had caught**: an NCBI ortholog folder can hold more than one gene, and `select` read every protein in the
folder whichever gene it belonged to. Five of the 80 folders hold a second gene — `CYC1` also holds cyclin I,
`FH` complement factor H, `PGAM1` the retro-copy PGAM4, `RBP4` the unrelated POLR2D, `TXN` the paralogue TXN2 —
so the human anchor could be the wrong gene's, and every species then contributed whichever of its proteins was
nearest that length. Under `first`, the anchor every published run used, RBP4 anchored on POLR2D and TXN on TXN2;
under `longest`, part C's, CYC1 anchored on cyclin I and FH on complement factor H. **TXN is wrong under both
anchors**, so the defect was never the anchor's. The fix (`54b2cae`) resolves each folder's own ortholog group
from NCBI's `geneGroups` and reads only that group; it is covered by `tests/test_select_ortholog_group.py` and by
five of the job's 20 breaks. H19's 129 vertebrate folders and H12's 50 hold no such pair, so neither is affected.

**The second run (`54b2cae`, 2026-11-28, 33 min) is the one part C stands on.** The gene-set and folder guards
both passed, the 20 breaks were all caught, and:

- **84 genes over 59 species.** The nine genes `align` dropped by its own 12 % completeness rule were B2M, CA2,
  CD59, GPX1, GSTP1, **HARS2**, LDHA, LYZ and NME1. HARS2 fell out unaided, which is what the hand arithmetic
  above predicted, so **the 17 pairs hold**.
- **FH re-entered the matrix** after the fix: in the first run it was a mixture of two genes and failed the
  coverage filter; cleaned, it is one of the 84. That is the whole difference in gene count (84 against 83).
- The fix costs almost no species: CYC1 and FH keep 267 of 269, RBP4 and PGAM1 all of theirs, TXN 225 of 268.

Digests of this run's inputs and outputs, so it can be told from any other:

| file | SHA-256 (first 16) |
| --- | --- |
| `synthetases.tsv` | `1a7962da4a8ae40c` |
| `topology.nwk` | `347bbebe21f0f9db` |
| `genes.txt` | `9d957a0d1edc4912` |
| `species.txt` | `b5478ca98bb174fd` |
| all alignments | `db301fadb83608b0` |
| all branch-length trees | `6d33b9587e744607` |

## The four choices the test rests on, settled 2026-11-29, before any rate exists

These were listed here as open on 2026-11-28 and are now decided. **No rate, correlation or null has been
computed at the time of writing** — the branch-length run of 2026-11-28 produced trees and nothing else — so none
of this could have been chosen to suit a number. Each says what was rejected and why.

- **The tRNA side is per branch, on this run's topology, by the same step as the proteins.** Part A's RNA rates
  are per sister pair and cannot be used: the whole test lives on branches, and a pair-level rate has nowhere to
  go in a correlation over branches. A tRNA's relative rate is its scaled branch length over **the mean of the 22
  mitochondrial tRNAs**, which is the analogue of what `erc` already does with the mitochondrial proteins. It is
  deliberately not the nuclear background: the synthetase side divides by that, and `erc`'s own docstring records
  that a test whose two sides share a denominator correlates for that reason alone.
- **A tRNA too weak to carry a rate is named, not tested.** A mitochondrial tRNA is about 70 bases; over 59
  mammals, one with few variable columns gives mostly zero-length branches, and a correlation over them is noise
  wearing a number. The rule, fixed now: **fewer than 20 variable alignment columns and the gene is "not
  assessed"**, alongside Gln, Lys and His. 20 is a round number and nothing makes it the right one — what makes
  it honest is that it is written down before the counts are known, and the run prints every tRNA's count so a
  reader can see which genes sat near the line.
- **Leu and Ser are tested against the mean of their two isoacceptors, not against each separately.** One
  synthetase charges both, so the pair the hypothesis names is synthetase-to-amino-acid, and splitting it would
  buy two tests of the same claim and the multiplicity that comes with them. The two are still reported
  separately as description, never as a test.
- **The null is exhaustive, not drawn.** Each synthetase is correlated with all 16 other amino acids' tRNA sets,
  which is every mispairing available, so there is no sampling and no seed. Note what the bar then means: the
  95th percentile of 16 values sits at the top of them, so **the real pair must beat every mispairing but at most
  one** — a rank-based p of about 0.06, which is the strictest reading of the entry's bar and the one taken. The
  mirror null, each tRNA against the other 16 synthetases, is computed as a symmetry check on the machinery and
  is not a second test.
- **The background is H5's cytosolic controls, unchanged**, as `erc` already defines them (the genes of H5's set
  in no named group), with a control's own length left out of its own background. A synthetase-specific
  background, say the cytosolic synthetases, was rejected twice over: those are the very genes whose annotation
  could not be told apart from the mitochondrial ones (KARS1 is why lysine is not assessed), and reusing H5's
  background is what makes the entry's "at least as strong as H5's protein coupling" a comparison rather than a
  figure of speech.

- **The tRNA alignments are part A's, not new ones**, restricted to the 59 species and then stripped to the
  columns at least half of them fill. That is exactly what `align` already does to the proteins: it aligns every
  species the ortholog set has and chooses columns over the kept ones. Re-aligning the 59 mammals alone would
  give a tidier alignment and a different one, and part A's and part C's tRNA numbers would then no longer be
  the same measurement. Each file's SHA-256 is re-checked against the table part A recorded before it is read.

**"More than half the classes tested" is read as more than half the pairs.** Part A ran over taxonomic classes;
part C is mammals only, so the only thing that can be counted is the 17 pairs, and the bar is **at least 9 of
17**.

The bar itself is already fixed in the entry and is not restated here: the real pair must beat the 95th percentile
of its mispaired nulls, in more than half the classes tested, and the coupling must be at least as strong as the
protein-gene coupling H5 and H14 found on the same mammals. Below any of these it does not count.

### The tRNA side is in hand (2026-11-29, `trna_census.py`, `trna_census.txt`)

Part A's 22 tRNA alignments were checked against part C's species before any rate was asked of them. **All 22
carry all 59 mammals, no gene is missing a species, and every file's SHA-256 still matches the table part A
recorded.** Over the 59 species the variable-column counts run from 22 to 78.

**Nothing falls below the floor, and one gene nearly does: tRNA-Met, at 22 variable columns and 19 informative.**
The floor of 20 was fixed the same day without these counts in hand, so it neither saved nor condemned a gene by
being set where it is — but Met's rate rests on the least evidence of the 17 and its result is read in that
light, whichever way it falls.

### The floor was ambiguous, and the ambiguity costs methionine (2026-11-29)

Writing the step exposed a hole in my own rule of this morning. "Fewer than 20 variable alignment columns" did
not say **which** columns, and there are two readings: every column of part A's alignment that varies among the
59 mammals, or only the columns that survive the occupancy filter and are actually given to IQ-TREE. For 21 of
the 22 genes the two agree. For **tRNA-Met they do not: 22 columns under the first reading, 19 under the second**
— one gene, sitting astride the line, decided by a wording I left loose.

I knew that count before I resolved it, which is exactly why the reason has to carry the decision rather than the
outcome. **The count that decides is the one the analysis uses: the filtered columns.** A column no branch length
is estimated from cannot be evidence about a rate, so counting it would be counting something the test never
sees. On that reading **tRNA-Met is not assessed**, beside Gln, Lys and His, and part C tests **16 pairs**, with
the bar at more than half of them — at least 9 of 16.

Two consequences, both stated rather than left to be noticed:

- The weak measurement is the **tRNA**, not the synthetase, so MARS2 stays in the pool of mispaired synthetases
  for the other genes' nulls. Only the Met tRNA leaves, from the test and from every null.
- Met is still **computed and reported** as a declared sensitivity, so a reader can see what the excluded gene
  did. It is not a test and does not count toward the 9 of 16, whichever way it falls.

The remaining 21 genes carry 34 to 60 variable columns over 59 species in 59 to 75 filtered columns, so nothing
else is near the floor.

### Measured is not assessed, and the difference is the registered denominator (2026-11-30)

Running the branch lengths made a second hole visible in the same rule. The denominator was registered on
2026-11-29 as **the mean of the 22 mitochondrial tRNAs**, and that was settled before the floor's ambiguity was
found. Taken literally, the first run contradicted it: it estimated branch lengths for the 21 assessed genes
only, so the mean would have been over 21.

The two rules are about different things, and they are now separated in the code and in the job. A gene is
**measured** when it carries all 59 species: its alignment is written and its branch lengths are estimated, and
it enters the mean the rates are scaled by. A gene is **assessed** when it is also above the floor: only then
does the pairing test it. The floor says a gene is too noisy to carry a correlation of its own; it does not say
the gene is wrong, and in a mean over 22 it adds noise and no bias. So **tRNA-Met is measured and not assessed**,
the denominator is the registered one, and part C still tests 16 pairs.

The lists are two files, `trna-measured.txt` (22) and `trna-genes.txt` (21), and `branch-lengths` runs over the
first. Their difference is exactly the genes under the floor, which a test asserts rather than a comment.

### Both sides are measured (2026-11-30, job 6677457, pipelines `ee04153`)

The tRNA job ran in 21 seconds on part C's own species and topology, copied from the step-1 run and printed by
their bytes: `species.txt b5478ca98bb174fd` and `topology.nwk 347bbebe21f0f9db`, the digests step 1 recorded. All
22 genes carry all 59 mammals; 59 to 75 columns survive the occupancy filter, carrying 19 to 60 variable columns;
22 branch-length trees, none failed. What the pairing reads: `trna-genes.txt d21b384c1e45c1f1`,
`trna-measured.txt 56f9bb0dc80e0a47`, alignments `629c5d480e9e513005`, trees `271411c205edc7ea`.

### The pairing, written before it was run (2026-11-30, `mitoport/pairing.py`)

The module is written to the choices above and chooses nothing of its own. Per branch: a synthetase's relative
rate is `erc`'s — its scaled branch length over the nuclear background — and a tRNA's is its scaled branch length
over the mean of the 22. The branches are the ones `erc` keeps. Leu and Ser are the mean of their two
isoacceptors. The null is every other tested amino acid's tRNA set, 15 of them, and the bar is the entry's: the
real pair beats the 95th percentile of its own mispaired nulls, which over 15 values means beating every
mispairing but at most one. The mirror null is computed and labelled a symmetry check. tRNA-Met is printed as a
declared sensitivity and counts toward nothing.

Two things in it are worth naming because they could have been done lazily:

- **The comparison against H5 is recomputed, not quoted.** The entry asks that the coupling be at least as strong
  as the protein-gene coupling H5 and H14 found *on the same mammals*. H5's published number is over 62 species
  and H5's own branches, and its rerun's over 56; part C's matrix is 59. So the module recomputes H5's own test B
  over part C's matrix — the median Spearman of H5's complex IV nuclear subunits against the mitochondrial
  complex IV mean, on these branches — and compares against that. The number it prints is therefore about the
  same branches as the pairs, and no comparison is made across two species sets.
- **The fixture plants the answer and the test reads it back.** `tests/test_pairing.py` builds branch lengths
  from one base vector over a fixed topology and multiplies a per-amino-acid deviation into each synthetase and
  its own tRNA and into nothing else. Every planted pair must come first among its 15 mispairings, by the rho
  table the module writes rather than by its own return value. A second test runs the same machinery on a fixture
  with nothing planted and requires that the true pairs *not* come out ahead, so the first test is known to be
  measuring the data and not the module's bookkeeping.

**No rate was computed at the time this was written.** The job that runs it is `slurm/h37-partC-pairing.sbatch`,
which refuses to start if the two runs do not share a topology byte for byte.

## The answer: part C does not count (2026-11-30, job 6677495, pipelines `ee58d53`)

**A mitochondrial tRNA does not change rate with its own synthetase more than with the others'.** All three of
the entry's conditions fail, and not narrowly.

84 proteins (13 mitochondrial, 39 cytosolic controls) and 22 tRNAs over 59 mammals; 103 of 115 branches used.
Full output in `pairing.txt`, the per-pair table in `pairing.tsv`, the whole 17-by-17 rho table in `nulls.tsv`.

| what the entry asks | what the run gives |
| --- | --- |
| the real pair beats the 95th percentile of its mispairings, in more than half the pairs | **1 of 16**, bar 9 of 16 |
| the coupling at least as strong as H5's protein coupling on the same mammals | median rho **+0.026** against **+0.170** |
| (the mirror null, as a symmetry check) | agrees: no pair is first in both directions |

The one pair over its bar is **arginine**, RARS2 with tRNA-Arg, at rho +0.176 against a 95th percentile of
+0.171 — second of sixteen, over the line by 0.005. It is what chance produces: the bar is "beat every
mispairing but at most one", which a null pair clears about one time in sixteen, so **the expected number of
passes under no effect is about one, and one is what came out**. Arginine is reported here and claimed as
nothing; it is not a hit, and part C names no amino acid.

Two further readings, neither of them a result:

- **The exclusion of methionine cost nothing.** tRNA-Met, measured but under the floor, gives rho −0.052 and rank
  14 of 17 — the same side of nothing as the rest. The declared sensitivity was worth declaring and changed no
  conclusion.
- **Leucine is last of sixteen** (rho −0.248, rank 16, mirror rank 16), its synthetase covarying with its own
  tRNA *less* than with any of the other fifteen. With 16 pairs one of them has to be last, and nothing in the
  pre-registration predicted which, so this is description. It is written down because the number is striking
  and a later reader should see it was already seen and already discounted.

What this does **not** say is that nuclear-mitochondrial rate coupling is absent. The same matrix, on the same
branches, reproduces H5's protein coupling at +0.170 — the positive control works where the test fails. The
coupling that H5 and H14 found belongs to the proteins that touch each other, and the synthetase-tRNA pair,
which is an enzyme and its substrate rather than two subunits of one complex, does not carry it.
