# H39, the blind scan of mtDNA reading frames, registered before it is run

2026-11-30, pipelines 052c0fe. Written and committed before any candidate has been scored. This is RM16's
fourth question, which H15 left open, together with the second thing H15 left open: "the window null with a
criterion that has enough windows (it would be a new test, fixed before it is run)". The scan needs that test,
so the two are fixed here in one document.

## What is being asked

H15 took eleven published mtDNA-encoded peptides and asked whether their frames are kept across the build
beyond what the host gene gives for free. RM16's step 4 asks the question without a catalogue: **every frame of
20 codons or more, six frames, all species, ranked by how widely it is kept beyond the null.** Is anything out
there that the literature has not named?

It is the same machinery on an unnamed candidate set, not a new method. The interesting outcome is a frame no
paper has described that beats its host gene's own null; the expected outcome, given H15, is that nothing does.

## Why H15's decisive null cannot be reused as written

H15's rule called a frame kept beyond its host only if the window null on the statistic "kept" gave q < 0.05.
That null was **not assessed for every peptide and class**: it requires windows of the same length in the same
gene and frame that are themselves ORFs in human, and these genes hold 0 to 9 of them (21 in one case), under
the 20 the entry required. The rule could not be met by anything, so it is not carried over unchanged — and it
is not relaxed quietly either. The new criterion is fixed below, before any candidate is scored.

## The candidates

In the human row (NC_012920.1) of each of the build's 15 nucleotide alignments (13 protein codon alignments,
the 12S and the 16S rRNA), on both strands and all three frame offsets — six frames per gene — every position
where the human codon is a start codon of the reading and the ORF running from it to the first stop, or to the
end of the gene, is at least **20 codons**. `n` is that ORF's length in codons. Three readings (see the amendment below): the species' own NCBI table ("own"), that table with AGA and AGG
read as arginine ("own_agr_r"), and the standard code ("standard"). Counted before any scoring: **2,421
candidates**, 789 under "own", 1,439 under "own_agr_r" and 193 under "standard".

A later start codon inside the same stop-free run is its own candidate. Such candidates are strongly
correlated, which makes Benjamini-Hochberg conservative here, not the reverse.

## The frame in each species

Unchanged from H15 (`peptides/frames.py`, `state_at`): the species' first base at or after the human start
column, read on the candidate's strand until a stop. **Kept**: a start codon of the reading there and no stop
in the first ceil(0.9 n) codons. **Lost**: an early stop, or open without a start. **Not assessed**, never
folded into either: under half the human window's columns hold a base, a base other than ACGT before the
decision, or the gene ends first. Species: the build's 2,325 rows that are not retired. A class is read with at
least 20 assessed species, as H15.

## The nulls

**Shuffle null — the primary instrument.** Synonymous for a protein gene (the gene's codons permuted among the
positions coding the same residue under the species' own code), dinucleotide for an rRNA gene, 1,000
replicates. The draws are made **once per gene and species** and every candidate of that gene is read from the
same draws; H15 drew per peptide. Two consequences, both stated now:

- the synonymous null is the same null as H15's (H15 also shuffled the whole gene and sliced), drawn from a
  different seed, so a catalogued peptide's p agrees with H15's only within Monte Carlo error;
- the dinucleotide null is **not** H15's. H15 shuffled the candidate's own window and so held the window's
  local composition fixed; this shuffles the whole rRNA gene, which is the gene-level analogue of the
  synonymous shuffle and a weaker, more permissive null. It is reported as its own instrument and the
  difference is not glossed.

Levels: species and family (one species per family, the assessed one with the smallest SHA-256 of its slug).
The shuffles draw each species independently while relatives inherit their frames, so **the family level is the
one read**, as in H15.

**Window null — the new criterion, and the old one beside it.** Windows of n codons in the same gene, on the
same strand and, in a protein gene, in the same frame, not overlapping the candidate in its own frame, with:

- criterion `open` (new, H4's): the window is merely stop-free in human, and carries no codon with a base
  other than ACGT (an unknown codon disqualifies a window exactly as a stop does, since it cannot be read).
  This is what gives enough windows — 61 to 345 per peptide in H15's run against 0 to 21 under the ORF
  criterion.
- criterion `orf` (H15's): the window is an ORF in human under the same reading. Kept so the positive control
  below can be exact; expected to be not assessed for most candidates, and that is not a failure.

Both statistics are computed on both criteria: `kept` (share of the class' assessed species where the window is
kept) and `open`. p = (1 + windows at or above the observed share) / (1 + windows); under 20 windows is not
assessed.

**A bias named in advance.** A candidate has a start codon in human; a window under criterion `open` need not.
A species' sequence under a human start codon is more likely to carry a start codon itself, so on the statistic
`kept` the new criterion is biased **in the candidate's favour**. It is therefore not the primary. The
window null's unbiased reading is the statistic `open`, where candidate and windows are both only required to
be stop-free in human.

## The reading, fixed now

- **Primary.** A candidate is called **kept beyond its host gene** in a class when the shuffle null, statistic
  `kept`, at the **family** level, gives q < 0.05. Benjamini-Hochberg within (null, criterion, statistic,
  level, reading, class) over all candidates.
- **Reported beside every discovery, and not required for it**: the window null on the statistic `open`
  (criterion `open`), the window null on criterion `orf` where assessed, and the species-level shuffle. A
  discovery whose window null on `open` also gives p < 0.05 is called **corroborated**; one whose window null
  contradicts it is reported with that contradiction in the same line.
- **The host gene's own frame is not a discovery.** A candidate on the sense strand in the host protein's own
  frame is the protein, kept because the protein is. Those candidates are scored, reported separately, and
  excluded from the count of discoveries. A candidate that overlaps the host frame on the same strand in a
  *different* frame is a discovery like any other.
- **The catalogued peptides are not discoveries either**, for the count: a candidate whose start position and
  reading match one of H15's eleven is labelled as that peptide and reported separately. The scan's question is
  what is there **besides** them.
- Statistic read: `kept`. `open` reported throughout.
- Classes read: those with at least 20 assessed species.

## The positive controls, fixed now

1. **Recovery.** Every catalogued peptide of H15 whose published frame is a human ORF of at least 20 codons
   under its own reading must appear in the candidate set at its published start position. A peptide that does
   not appear is explained before anything else is read.
2. **The window null is the same code.** For a catalogued peptide, the window null under criterion `orf` must
   reproduce H15's `nulls.tsv` **exactly** — same machinery, same build, same windows. Named now, from
   `results/job4-peptides/0f4e970/nulls.tsv` (the rerun on the build this scan uses, not the c525adb run),
   mammals, reading "own", statistic `kept`: MOTS-c observed 0.237097, null mean 0.241604, 21 windows,
   p = 0.363636; and statistic `open`: humanin observed 0.016051, null mean 0.345825, 172 windows,
   p = 0.971098; SHLP6 observed 0.598387, null mean 0.420334, 233 windows, p = 0.303419. A mismatch stops the
   run and is explained before any candidate is read.
3. **The shuffle null agrees within Monte Carlo error.** For a catalogued peptide in a protein gene, the
   synonymous null at the family level must agree with H15's p within 0.05 (about three standard errors of
   1,000 draws). Named now, mammals: MENTSH p = 0.964036, MTALTCO1 p = 0.337662, MTALTND4 p = 0.844156.

   **How H15's readings map onto the scan's.** H15 names two readings per peptide, "own" and "standard", where
   "own" means the reading that peptide was published under: for MTALTND4 and MTALTCO1 that is the
   mitochondrial table with AGA and AGG as arginine. So H15's "own" is the scan's `own_agr_r` for those two and
   the scan's `own` for the rest, and H15's "standard" is the scan's `standard`. The control check applies that
   map; it is not a choice made after seeing anything.
4. **The host frame ranks at the top.** In each protein gene, the candidate that is the host's own frame must
   be among the highest kept shares of that gene's candidates. If a gene's own protein does not rank at the top
   of that gene, the scan is measuring something other than conservation and nothing else is read.

## What would make the result unreadable

- Any of the four controls failing.
- Fewer than 20 null windows under criterion `open` for most candidates, which would mean the new criterion did
  not solve what it was introduced to solve.
- A class with fewer than 20 assessed species, which is not read, as in H15.

## The stop rule

If nothing passes the primary beyond the host frames and the catalogued peptides, **RM16's step 4 is answered**:
the published set is what a blind scan of this build finds, and no further scan is run on it. A discovery, if
there is one, is reported as a candidate frame and nothing more — this data has no ribosome profiling and no
mass spectrometry, so a kept frame is not a translated peptide, exactly as H15 says.

## Amendment, 2026-11-30, before any candidate was scored

The document as first committed (3a6adc5) fixed two readings, "own" and "standard". That makes positive
control 1 unsatisfiable by construction: MTALTND4 and MTALTCO1 are published under the vertebrate
mitochondrial table with AGA and AGG read as arginine, where those codons are stops in the table as NCBI has
it, so their frames break early under "own" and neither peptide could ever enter the candidate set. The fix is
to scan a third reading, "own_agr_r", which is applied blindly to every candidate of every gene exactly as the
other two are — not a per-peptide convention. The candidate count rises from 982 to 2,421 (789 own, 1,439
own_agr_r, 193 standard); the larger count under own_agr_r is expected, since two fewer stop codons make ORFs
longer and more numerous. Nothing else changes, and no candidate had been scored when this was written.

## Second amendment, 2026-11-30, AFTER a first run, which the controls stopped

Job 6680835 ran the scan and **1 of its 4 controls passed**. Under the rule fixed above the run is not read,
and it is not. What follows is the explanation the registration demands, and it separates plainly what was a
fault in the checking from what was a fault in this document. No number of the scan's own primary was looked
at before this was written.

**Three were faults in the checking code, not in the scan, and are simply fixed** (`slurm/h39-controls.py`,
`peptides/scan.py`):

1. *The control looked up the wrong rows of H15.* It mapped the scan's readings onto H15's by asking whether
   the scan's reading equalled the peptide's published one, where H15 simply calls the standard code
   "standard" and the species' own table "own". So humanin's standard row was compared against H15's own row,
   and the control reported a disagreement the scan had not made.
2. *A label was attached to a frame that was not the peptide.* The scan keyed a published peptide by position
   alone, so the 29-codon frame that own_agr_r reads at MENTSH's start was labelled MENTSH, though MENTSH as
   published is 18 codons and stops. A frame is a start **and** a way of reading it; the key now carries the
   reading, and a cell is compared with H15 only when the candidate's length is the published length too.
3. *H15's window criterion and its statistic are one thing in H15 and two here.* H15 draws its "kept" null
   from ORF windows and its "open" null from stop-free ones, so only the diagonal of this scan's criterion x
   statistic is H15's test. The control compared the off-diagonal, which has no counterpart.

Checking the scan against H15 by their outputs was the weaker instrument; the two are now also compared **as
code**, in `test_the_window_null_is_h15s_window_null`, which runs `nulls.window_null` and `scan.window_rows`
on the same placed peptides and demands the same windows, counts and p. That test immediately found a real
divergence the data-level control had not: the scan was letting a window into a class's null even where that
window was assessed in fewer than SPECIES_MIN species of the class, which H15 does not. That was a fault in
the scan, it would have moved every window-null number, and it is fixed.

**One was a fault in this document, and the change is post-hoc.** Control 4 asked that the host gene's own
frame rank at the top of its gene **in every reading**. Under `own` and `own_agr_r` it does, in all 13 protein
genes, every one at rank 1 and far above the rest (COX1 0.963 against 0.192). Under `standard` it fails in six
genes — necessarily, because the standard code reads TGA as a stop where the mitochondrion reads tryptophan,
so a mitochondrial protein's own frame is broken under it by construction. The control as written demanded
that a misreading of the gene rank as well as the reading of it. It is now decided on the two readings under
which these genes are translated, and the standard code is printed beside them and decides nothing.

This is a control relaxed after seeing it fail, which is the move registration exists to prevent, so it is
recorded as exactly that rather than quietly edited into the rule above. Two things limit it: the control's
verdict under the readings that matter was already passing before the change, in all 13 genes, and the reason
the standard code cannot satisfy it is a property of the genetic code, not of anything this run measured.

## The build

longevity-genie/mitoage at **0f4e970**, the build H15's rerun used and the one round v0.3 of the manuscript
cites: 2,325 species that are not retired, 15 nucleotide alignments (13 protein codon alignments, 12S and 16S).
The control values above are taken from the run on that same build, so an exact match is a fair demand.

## Seeds

20261130 for every shuffle, each species' draws seeded from (seed, gene, species) by SHA-256, so a rerun gives
the same bytes and no draw depends on the order of the work.
