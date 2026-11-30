# The blind scan of every mitochondrial reading frame: nothing stands out from its own gene

2026-11-30, job 6680844 on the cluster, pipelines 5301f5c, build longevity-genie/mitoage 0f4e970. Read against
`results/h39/registration.md`, committed before any candidate was scored. Tables here: `candidates.tsv`,
`scan.tsv.gz`, the log in `slurm-6680844.txt`. RM16's fourth question, which H15 left open.

An earlier run of the same scan, job 6680835, was stopped by its own controls (1 of 4 passed); what was wrong
and what was fixed is in the registration's second amendment. Nothing of that run is read here.

## The answer

**No.** Of **2,414 candidate frames** — every start codon in the human row of the 15 nucleotide alignments
whose ORF reaches 20 codons, on both strands, in all three frames, under three readings — **not one is kept
across species more than the other frames of its own gene**, in any class.

| instrument | what it compares | tested cells | at q < 0.05 | smallest q |
| --- | --- | --- | --- | --- |
| window null, criterion open, statistic open | the candidate against other stop-free frames of the same gene | 6,981 | **0** | 0.254 |
| window null, criterion orf, statistic kept (H15's own) | the candidate against other ORFs of the same gene | 1,800 | **0** | 0.286 |
| shuffle null, statistic kept, family level (the registered primary) | the candidate against the same gene with its codons rearranged | 11,990 | 621 | 0.0013 |

The published peptides are in the scan and are not exempt: nine of the eleven are candidates (MOTS-c at 16
codons and MENTSH at 18 fall under the registered 20-codon floor), and none of them passes the window null
either. That is H15's own result, reached without its catalogue.

## The registered primary was the wrong instrument, and the run is what shows it

The registration made the shuffle null primary because H15 called it the decisive one. In a blind scan it is
not decisive; it is **uninformative**, and three things in this run say so together:

- It fires **287 distinct candidates** spread over all 15 genes, both strands and every frame — 80 in the 16S,
  73 in the 12S, 29 in COX1, and so on down to 1 in ND6. A few functional peptides do not look like that.
- 489 of the 566 discovery cells sit at the p floor, beyond all 1,000 draws, and the median gap between
  observed and null is 0.198. The null is a mean over about a hundred independent families, so its spread
  across replicates is small and a real but ordinary difference clears every draw.
- The window null **contradicts** them: over the same cells its median p is 0.329, 161 of 493 give p > 0.5,
  and only 75 give p < 0.05 — against the roughly 25 that chance alone would give among 493 correlated cells.

The two nulls are answering different questions, and only one of them is RM16's:

- the shuffle null asks *does the gene's real codon arrangement favour this frame more than a synonymous
  rearrangement would?* The answer is yes in many places, because a real gene has composition and codon
  context that a shuffle destroys. That is a fact about the gene, not about the frame.
- the window null asks *is this frame kept more than the other frames of this same gene?* Those other frames
  carry the same composition and the same codon context, so the comparison isolates the frame. The answer is
  no, for all 2,414.

H15 said the same thing of the dinucleotide null in its own words — "this says the frames are more open than
the rRNA's composition makes them, not that a peptide keeps them: the rRNA's own constraint does that too" —
and this run shows it holds for the synonymous null too, once the catalogue is dropped and the number of
candidates is large enough to see it.

**This reassignment is post-hoc.** The registration named the shuffle null primary and the window null
secondary, and the run reverses them. Two things keep it from being a result chosen after the fact: both
instruments were specified, computed and reported before any of them was read, and **the two agree on the
only thing being claimed here, which is a negative** — the window null finds nothing, and the shuffle null
finds something everywhere, which is not a finding about any frame.

## Two things I got wrong on the way, both caught by the data

- I first explained the shuffle null's behaviour as ascertainment: every candidate is an ORF **in human**, and
  human's relatives inherit it, while the shuffle destroys inheritance. That predicts almost every candidate
  sits above its null. It does not: **36.1 %** of shuffle cells have observed above null, median p 0.88, so
  the typical candidate is *below* its shuffled null. The window null, by contrast, is well calibrated at
  50.3 % and median p 0.52 — which is itself a check that the scan is not simply inflating everything.
- The count of 287 "distinct candidates" overstates what is there. Nested starts in one stop-free run are
  separate candidates and fire together with identical numbers — `COX1.codon|-|own|598+31`, `604+29`,
  `607+28` and `610+27` all read 0.740 against 0.331. The registration allowed this and noted it makes
  Benjamini-Hochberg conservative, which it does; it also makes any count of candidates an overcount.

## The controls, all four

1. **Recovery.** Nine of eleven catalogued peptides are found at their published starts by the blind
   enumeration. MOTS-c (16 codons) and MENTSH (18) are shorter than the registered floor of 20.
2. **The window null is H15's code.** 144 cells compared against `results/job4-peptides/0f4e970/nulls.tsv`,
   **all equal**. Beyond this, `test_the_window_null_is_h15s_window_null` runs H15's `nulls.window_null` and
   the scan's `window_rows` on the same placed peptides and demands the same windows, counts and p.
3. **The synonymous null within Monte Carlo error.** 10 cells, largest gap 0.045 against the allowed 0.05
   (the draws are seeded per gene here and per peptide in H15, so they are not the same draws).
4. **The host frame ranks top.** All 13 protein genes, under both readings they are translated under, every
   one at rank 1 — COX1 0.963 against the rest's 0.192.

## What this does not say

A kept frame is not a translated peptide, and a frame that is *not* kept beyond its gene is not thereby shown
to be non-functional: this build has no ribosome profiling and no mass spectrometry, and the scan sees only
what the alignments hold. The claim is the narrow one: among every frame of 20 codons or more in these 15
genes, none is conserved across species beyond what the other frames of its own gene already are.

## Open

- The D-loop, where MASL sits, is not scanned: the build aligns no control region.
- The scan ranks by keptness, not by lifespan. Whether any frame's state tracks maximum lifespan is H15's
  question 3 on a catalogue of eleven, and is not asked here of 2,414.
- Whether RM16 closes on this is the maintainer's call, not the scan's. The registration's stop rule was
  written for the primary coming out empty; the primary did not come out empty, it came out uninformative,
  which is a different thing and is not what the rule anticipated.
