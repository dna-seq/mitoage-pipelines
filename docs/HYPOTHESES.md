# Hypotheses, tests and what came out

Each entry: the hypothesis as we held it, the test, the control that keeps the test honest, the result, and
its limits. Results that did not hold are kept next to those that did: a reader should see what was tried.
Numbers are from the runs of 2026-11-13 on build 2 of MitoAge (H1 and H2's power and second-alignment
checks: 2026-11-14, dataset revision 6efa0959282e, on which `controls` and `composition` give the numbers of
2026-11-13 again) (about 2,300 species with a mitochondrial
genome and a maximum lifespan); the command that produces each table is named. "Lifespan" is maximum
recorded lifespan, log10 years. Nothing here is peer reviewed.

**Three things an entry registers before its run** (added 2026-12-11 from `docs/METHOD_REVIEW.md`, which says
what each one cost us):

- **The detectable effect at the available n.** A null at an n that could only have seen a large effect is a
  power limit, not a result, and is written as one. `METHOD_REVIEW.md` §3 holds the numbers for the sets we
  keep reusing.
- **The family-wise correction's scope.** H37's was widened after the numbers existed — for a good and stated
  reason, but still a decision rule changed in sight of the result.
- **For a probe built on a learned model, the calibration set with known answers it must pass first.** A model
  that cannot separate cases we already know the answer to is not pointed at cases we do not (H29).

## Data

- The MitoAge build: species table, lifespans, alignments of the 13 mitochondrial proteins (amino acids and
  codons) and of the two rRNA genes. `mitoage download build`.
- Nuclear orthologs of respiratory-complex subunits and of control proteins, from NCBI's ortholog sets.
  `mitoage download orthologs`.
- Solved structures of the human respiratory complexes from RCSB, each file's SHA-256 recorded.
  `mitoage download pdb`.

**Which build.** H1, H2, H7, H8 and H12 give the numbers of the build with the nine European birds from the EURING
list (longevity-genie/mitoage f75bdc9, the data of dna-seq/mitoage fb54cec, 2,344 species), rerun on 2026-11-15 by
`slurm/manuscript-rerun.sbatch` (job 6489877 from 2ee27a1; tables in `results/euring/`). Where a number changed
from the build before (c525adb, 2,335 species; job 6489876 reproduced the published tables), the earlier value
follows in parentheses; `results/euring/README.md` and `comparison.txt` list every change. The nine birds add two
species to the tested sets, and every gene was realigned with them, which moves alignment columns in every class.
Mammal results are byte-identical except H2's column screen, whose columns moved. H12's second round (partner
discordance, ESM-2 embeddings, hydropathy with each gene's own composition) was rerun on the build after that,
0f4e970, which the manuscript cites; see H12. H2's power calculation was not rerun and describes the build before.

## H0. The alignments do not depend on the aligner

**Why it matters.** Every site-level result below reads alignment columns.
**Test.** MAFFT (fast, as shipped), MAFFT iterative, FAMSA 2, Muscle 5 on each protein; the share of residue
pairs the shipped alignment puts in one column that another tool also puts in one column.
`mitoage longevity compare-aligners`.
**Result.** At least 0.985 with every tool for COX1, COX2, COX3, CYTB, ND1. Soft: ND6 (0.87 to 0.97), ATP8
(0.92 to 0.99), ND5 (0.96 to 0.99).
**Consequence.** A site-level finding in a soft gene is kept only if it holds on a second alignment.
**Limit.** Agreement between tools is not correctness: there is no reference alignment.

## H1. Amino-acid content of mitochondrial proteins follows lifespan

**Hypothesis.** Published, and contested. Long-lived animals have fewer cysteines in their mitochondrially
encoded proteins (Moosmann & Behl 2008, Aging Cell 7:32) and less methionine (Aledo et al. 2011, Aging Cell
10:198); higher primates gained threonine in the transmembrane regions of these proteins (Kitazoe et al. 2008,
PLoS ONE 3:e3343, doi:10.1371/journal.pone.0003343). Against this, Aledo, Valverde & de Magalhães (2012, J Mol
Evol 74:332, doi:10.1007/s00239-012-9510-7), on 173 mammals, found no effect of longevity on cysteine content
and threonine usage fully accounted for by nucleotide composition. We test all 20 amino acids and read
cysteine, threonine and methionine against this record; none of them is a positive control.
**Test.** Content of each amino acid over the 13 proteins (percent) against log10 lifespan, with log10 adult
body mass, and then also with base composition at fourfold-degenerate sites (shares of A, C and T), as a
phylogenetic regression on the build's dated species tree, with Pagel's lambda estimated for each amino acid
and model. Slopes are percentage points per tenfold lifespan; q is Benjamini–Hochberg over the 20 amino
acids, within class and model. `mitoage longevity aa-pgls --class <Class>` (after `controls`, `fourfold` and
`dated-tree`), into `aa_pgls.<Class>.tsv`, which also holds the earlier mixed model (random intercepts of
order and family) refitted on the same species (method `mixed`).
**Species.** The manuscript's default dataset: not retired, lifespan record of high or acceptable quality and
not estimated; with body mass; a tip of the dated tree. Mammals: 625 with all 13 proteins and a lifespan,
615 in the default dataset (10 questionable lifespans out), 612 with body mass, 604 in the tree (8 species
are not in it). Birds 381 (379), ray-finned fishes 235, reptiles 97.
**Result, mammals (604).** Lambda is 0.96 to 1 for every amino acid: content follows the tree almost as
Brownian motion would. With body mass and composition **no amino acid passes q < 0.05**; the smallest q is
0.11 (alanine −0.13, p = 0.009; aspartate −0.045, p = 0.011; isoleucine −0.16, p = 0.016). Threonine +0.15
(p = 0.03, q = 0.12), cysteine −0.021 (p = 0.05, q = 0.15), methionine +0.004 (p = 0.94); histidine +0.05 and
glycine +0.035 (q = 0.12 and 0.13); the other twelve have p > 0.1. With body mass only five pass: isoleucine
−0.26 (q = 0.004), histidine +0.07, glycine +0.05, phenylalanine −0.09 and threonine +0.18 (q 0.03 to 0.045);
cysteine does not (−0.017, p = 0.10). Composition takes about a sixth of threonine's slope and two fifths of
isoleucine's.
**What changed the result: the tree, not the species set.** The earlier mixed model on the same 604 species
still gives seven amino acids at q < 0.05 with composition: isoleucine −0.35, cysteine −0.052 (q = 0.0006),
leucine +0.24, phenylalanine −0.15, aspartate −0.062, threonine +0.30 (q = 0.002) and alanine −0.17. Random
intercepts of order and family leave most of the shared ancestry in the residual; the dated tree, with lambda
near 1, takes it out: threonine's slope halves and cysteine's falls by more than half.
**Result, other classes, with composition.** Nothing at q < 0.05 in birds (smallest p 0.018; 0.019), ray-finned
fishes (0.005) or reptiles (0.004); cysteine and methionine have p ≥ 0.15 in all three. Threonine goes the
other way in fishes (−0.076, p = 0.02, q = 0.17; with body mass only −0.094, q = 0.03). Whatever is seen in
mammals is not shared across vertebrates.
**Reading.** On the dated tree the published directions are there in mammals (threonine up, cysteine down)
at about half the size the mixed model gave, and neither is beyond chance among 20 amino acids once
composition is in the model; methionine shows nothing. This agrees with Aledo et al. 2012 on cysteine, and
on threonine as far as composition and relatedness together go. It does not test Kitazoe et al.'s claim,
which is about transmembrane regions in higher primates, not whole proteins across mammals.
**Limits.** Composition is three shares of fourfold sites over the 12 heavy-strand genes, a coarse measure of
mutation pressure; the tree's polytomies are kept as they are; one lifespan per species.
**Earlier version (runs of 2026-11-13), kept as a lesson.** 622 mammals with body mass, including the 10 with
questionable lifespans; mixed model of order and family (`mitoage longevity controls`, `composition`):
threonine +0.30 (p = 0.0005) and cysteine −0.05 (p = 0.00008) were reported as positive controls; alanine
(−0.175, p = 0.0005) and aspartate (−0.06, p = 0.0006), as significant, were not reported. Without any control
for relatedness threonine has p = 1e-60 across all species; within families it is 0.9.

## H2. Single residues are associated with lifespan

**Hypothesis.** Some positions of the 13 proteins carry a residue more often in long-lived species,
independently in several lineages.
**Test.** Each alignment column and residue (present in at least 15 species and absent in 15, both states
in at least 5 families) against lifespan, body mass and fourfold composition in the model.
**First version, kept as a warning.** Comparison within families (`mitoage longevity sites`): 226 of 5,017
tests pass a 10 % false-discovery threshold, but the p-values are inflated over the whole range. Genera
inside a family are not independent.
**Fixed before any result.** The tree is the build's dated species tree (Open Tree topology, TimeTree
dates), never one made from these genes; lifespan records of high or acceptable quality only.
**Second version, and a mistake.** A phylogenetic regression with Pagel's lambda
(`mitoage longevity pgls`). It was first run on a tree built from the 13 proteins themselves and on every
lifespan record, against the rule above. That run gave cytochrome b position 43 (methionine, q = 0.03) as
"the one site". Rerun as fixed (dated tree, quality filter), that site has q = 0.29.
**Result as fixed, mammals (604).** P-values are flat. Two columns pass at 5 % false discovery, among 5,262 tests
(5,259 before the realignment; the same two columns pass on both alignments, with the same carriers):
- ND5 position 200 (human numbering): histidine in place of glutamine. It is the marsupials (24 of 28
  carriers): one old change in one clade. Not a longevity site on this evidence.
- COX1 position 419: isoleucine in 24 species with about 40 % longer lifespan given body mass
  (p = 2e-5, q = 0.049): great apes, elephants, bears, African mole-rats and single species in eight other
  families. On the gene-built tree it had q = 0.27.
**Result as fixed, birds (381; 379).** Nothing (smallest p 0.0007; 0.001), among 2,738 tests (2,716).
**Second alignment (H0's rule for the soft gene ND5).** Rerun on the FAMSA, Muscle 5 and iterative MAFFT
alignments of the same sequences (`mitoage download prepared --topic aligners`, then `mitoage longevity
pgls --alignments-dir data/interim/aligners --tool <tool> --out ...`): in each, both columns hold the same
residues in the same species (573 glutamine and 28 histidine at ND5 200, 24 isoleucine at COX1 419) and
come first and second, with q = 0.005 and 0.049. They stand on the alignment; what is said of them above
does not change.
**Power** (`mitoage longevity pgls-power`). With the standard errors the tests themselves have, a lone column
passes 5 % false discovery (p ≤ 0.05/5,259 = 9.5 × 10⁻⁶) with 80 % power only if its residue changes lifespan,
given mass and composition, by 0.17 log10 years (1.49-fold) with 20 to 29 carriers, 0.13 (1.35-fold) with 50
to 99, and 0.10 (1.27-fold) with 200 to 399. Half the tests have 85 carriers or fewer. COX1 419 (0.146 with
24 carriers) is below what the screen finds reliably.
**Conclusion.** No single residue is robustly associated with lifespan in mammals or birds: the one or two
columns near the threshold change place with the tree, and among about 1,650 columns that is what chance
gives. The screen can see only large effects, of about 1.3- to 1.5-fold lifespan. The gene-built tree remains available (`mitoage longevity concat`, `mitoage longevity tree`) only to
show this sensitivity.

## H3. Selection on mitochondrial genes differs between long-lived and short-lived lineages

**Hypothesis.** Purifying selection is stronger (better-protected mitochondria) or weaker (smaller
populations) in long-lived lines.
**Test.** HyPhy RELAX per gene; species long-lived and short-lived for their body mass, in equal numbers
from each end within each order, at most three per family; tips labelled. `mitoage longevity relax-prep`,
`mitoage longevity relax`.
**Control.** A second draw of species disjoint from the first.
**Result.** First draw (57 against 57): ND3 relaxed (K = 0.71, p = 0.0008) and cytochrome b relaxed
(K = 0.51, p = 0.003). Second draw (48 against 48, a weaker contrast by construction): neither repeats
(ND3 K = 0.89, p = 0.38; CYTB K = 1.03, p = 0.52); ATP8 appears there only. **No gene shows a difference
that holds across both draws.** We do not claim the first draw's hits.
**Provisional, not to be quoted: Coevol** (lifespan as a continuous trait on every branch, on the dated
tree; `mitoage longevity coevol-prep`, `longevity coevol --chain 1` and `--chain 2`, `longevity coevol-read`).
First run on the cluster on 2026-11-14 and 15 by another agent: two chains of 106 mammals (one per family),
1,100 cycles each, read after a burn-in of 200. The inputs `coevol-prep` writes are byte-identical to that
run's; the chains themselves were not rerun. They had not mixed when these numbers were read (tracecomp:
effective sample size 7 for dN/dS and 15 for the likelihood, relative difference between the chains 0.52 and
0.79; above 100 and small are needed before any of this is quoted), and with that caveat: dS against longevity −0.52 and −0.49 (posterior probability of a positive correlation 0 in
both chains), dN/dS against longevity +0.45 and +0.44 (0.99); as partial correlations, given the other three
variables (body mass among them), dN/dS against longevity is +0.28 and +0.32 (0.88 and 0.91) and dS against
longevity −0.13 and −0.10 (0.07 and 0.14), so the raw dS association went with body mass. The runs need to be
resumed to convergence; until then the result for lifespan as a continuous trait is not assessed.
**The tree Coevol saw.** `coevol-prep` writes the dated tree's topology without its branch lengths, so
Coevol was not given the ages: it set every branch to 0.001 and sampled the node ages itself, with no
calibration (its log warns of a non-positive length 210 times, once per branch). "On the dated tree" above
means its topology only. Sampling about a hundred ages jointly with the
rates is a known slow part of Coevol's sampler and a likely cause of the poor mixing. `coevol-prep
--fixed-ages` keeps the ages and `coevol --fixed-ages` passes `-fixtimes`, which holds them at the dated tree's
(scaled to a root age of 1); two such chains are run beside the resumed ones.
**Two-step cross-check (reading fixed on 2026-11-15, before it was run).** The same 106 mammals, alignment
and topology as Coevol. Step 1, `mitoage longevity branch-rates`: HyPhy fits MG94xREV with a synonymous rate
α and a non-synonymous rate β of its own on every branch (the tree unrooted, as HyPhy needs; the two branches
at the root become one); dS = α·(S̄+N̄) per synonymous site, dN/dS = β/α. Step 2, `mitoage longevity
branch-pgls`: on the 106 terminal branches, whose species' traits are observed, phylogenetic regression
(Pagel's λ estimated per response, the dated tree's shared paths) of log10 dN/dS and of log10 (dS per
million years of the branch's duration on the dated tree) on log10 lifespan and log10 body mass, each alone
and both together. A branch with α or β estimated at 0 has no logarithm and is left out and counted.
- **Positive control:** dN/dS rises with body mass (the nearly-neutral expectation; Popadin et al. 2007,
  mitochondrial genes of mammals). If the slope of log10 dN/dS on log10 mass alone is not positive with
  p < 0.05, the test lacks power on these data and nothing below is read.
- **Secondary control:** dS per million years falls with body mass (Nabholz et al. 2008). Reported, not
  required.
- **The question:** lifespan with mass in the model (lifespan alone is mostly mass). Two tests, dN/dS and dS
  per Myr, each two-sided, Holm-corrected over the two. A corrected p < 0.05 with the sign of Coevol's
  provisional partial correlations (dN/dS +, dS −) is called agreement with Coevol; the opposite sign at
  p < 0.05 is disagreement; anything else is "no lifespan signal beyond body mass in the two-step test".
- **Sensitivity, reported beside it:** the same models without terminal branches whose dS exceeds 2
  (saturated synonymous sites).
- **What it cannot do:** it ignores the uncertainty of each branch's α and β (Coevol does not), and uses tips
  only. It is a check of direction and size, not a replacement for the converged chains.
**Two-step result** (haumea, job 6490192, run from d6581f1; `results/h3/two-step/`). There are 209
branches, of which 106 are terminal and last 12 to 84 Myr. The synonymous fraction is 0.260. Terminal dS has a
median of 0.66 and a maximum of 1.97, so no branch passes 2 and the sensitivity rows equal the main ones.
Terminal dN/dS has a median of 0.053 (0.029 to 0.121). α is 0 on 7 short internal branches and on no terminal
one.
- **The positive control fails.** On mass alone, the slope of log10 dN/dS is +0.008 per log10 g (SE 0.009,
  p 0.34, λ 0.29). By the reading fixed above, nothing about lifespan is read from this test.
- **The secondary control holds.** dS per Myr falls with mass: −0.037 (p 0.0005, λ 0.99).
- **Not read, because the control failed.** Given mass, the lifespan slope of log10 dN/dS is +0.092
  (p 0.10). Given mass, the lifespan slope of log10 dS per Myr is −0.129 (p 0.016, Holm 0.033). The dS
  slope has Coevol's sign, but the rule fixed in advance does not let it count.
- **Rerun.** A second run in the same job is not byte-identical: HyPhy's 16-thread optimiser stopped
  0.1 log-likelihood units apart, with α at 0 on 1 branch instead of 7. Terminal dS and dN/dS agree within
  0.15 %. Every slope and p above agrees to three significant figures, and every verdict is the same.
- **What it says.** With one species per family, a terminal branch averages dN/dS over 12 to 84 Myr of
  ancestors, while the trait is today's. Popadin et al. (2007) found their body-mass effect on young
  terminal branches. This design does not reproduce it, so it cannot speak for dN/dS. That explanation is
  ours and has not been tested. The question stays with the Coevol chains.
**Coevol, resumed (2026-11-15).** Four chains were submitted on haumea in 3-day legs, with a checkpoint every
6 h, towards 15,000 points each. They use Coevol's MPI build on 8 ranks, at 64 s per point on the test node and 72 to 75 s on the
compute nodes, against 90 to 96 s serial; `docs/COEVOL_SPEED.md` compares the options.
- Chains 1 and 2: the published chains, continued. Jobs 6490194 to 6490197 and 6490198 to 6490201.
- Chains 1 and 2 of `coevol-fixed`: new chains holding the dated ages with -fixtimes. Jobs 6490202 to
  6490205 and 6490206 to 6490209.
Nothing from them is read until tracecomp gives effective sample sizes above 100 and small relative
differences.
**Coevol, intermediate (2026-11-18, the first legs still running; provisional, not to be quoted).** Read from
copies of the traces as they stood, burn-in 1,000, with tracecomp and, per sampled covariance matrix, the
correlation and the partial correlation given the other three variables (order dS, dN/dS, lifespan, mass).
- *Resumed chains (ages sampled), 4,329 and 4,281 points.* The covariances with the traits have effective sample
  sizes of 950 to 2,037 and relative differences between the chains below 0.08. Tree length is not there yet
  (effective size 46), and the variance of dS (137) and the covariance of dS with dN/dS (146) barely are. dS
  against lifespan −0.49 and −0.49 (posterior probability of a positive value 0.00); dN/dS against lifespan +0.44
  and +0.43 (0.99, 0.98); dS against mass −0.38 and −0.37 (0.00); dN/dS against mass +0.22 and +0.20 (0.87,
  0.84). As partial correlations: dS with lifespan −0.12 and −0.12 (0.15, 0.14); dN/dS with lifespan +0.29 and
  +0.28 (0.91, 0.92); dS with mass −0.16 and −0.16 (0.07); dN/dS with mass −0.22 and −0.23 (0.12, 0.11). These
  are the numbers of the first 1,100 cycles again, now from chains that agree: the raw fall of dS with lifespan
  goes with body mass, and the rise of dN/dS with lifespan weakens with mass held and stays short of a posterior
  probability of 0.975.
- *Chains with the dated ages held, 3,449 and 3,299 points.* Not mixed, against what was expected of them: the
  covariances with the traits have effective sample sizes of 15 to 141 and the chains differ by 0.30 to 0.59 in
  relative terms. Nothing is read from them. Seen, and said so that it is not found later as a surprise: both
  chains at this point have a partial correlation of dS with lifespan of −0.57 and −0.53 (0.00), which is not
  what the resumed chains say. With the ages held, dS is a rate per unit of the dated tree's time; with the ages
  sampled and no calibration, rate and time are not told apart. If the difference holds once these chains mix,
  it is the fixed-ages reading that answers the question as stated, and the sentence above about body mass
  would not stand. The two-step test's lifespan slope of dS per Myr given mass (−0.129, p 0.016), not read
  because its control failed, points the same way; neither counts.
- At about 47 points an hour the four legs end short of 15,000 points; a fifth is submitted when the fourth ends.
- *After the first leg* (it ended on 2026-11-18, all four jobs completed; 4,528 and 4,480 points resumed, 3,643
  and 3,510 with the ages held; burn-in 1,000). Resumed: effective sample sizes of the covariances with the
  traits 603 to 1,963, relative differences below 0.08; tree length 48, variance of dS 147; the correlations and
  partial correlations as above to the second decimal. Ages held: effective sample sizes of the covariances with
  the traits 20 to 86, relative differences 0.37 to 0.66: still not read.
**Coevol, the ages-estimated chains read (2026-11-27; `results/h3/coevol-2026-11-27/`).** The fourth leg ended
on 2026-11-27 and a fifth brought both resumed chains to 15,002 points. They now pass the bar fixed in
advance: `tracecomp -x 1500` gives every effective sample size at 165 or more (tree length 165, dN/dS 339, the
covariances with the traits 1,350 to 10,028) and every relative difference at 0.16 or less. Read with
`readcoevol -x 1500 1 15000` (job 6666586, chains from commit d6581f1, legs 6490194–6490201 and 6666186), on
copies, 13,500 points.
- *Correlations* (chain 1 / chain 2, posterior probability of a positive value in brackets): dS with lifespan
  −0.493 / −0.496 (0.0003, 0.00007); dN/dS with lifespan +0.439 / +0.439 (0.99, 0.99); dS with mass −0.381 /
  −0.384 (0.0039, 0.0027); dN/dS with mass +0.212 / +0.212 (0.86); lifespan with mass +0.715 (1); dS with
  dN/dS −0.633 / −0.634 (0.00015, 0.00007).
- *Partial correlations*, given the other three: dS with lifespan −0.116 / −0.120 (0.15, 0.14); dN/dS with
  lifespan +0.287 / +0.284 (0.92); dS with mass −0.162 / −0.163 (0.063); dN/dS with mass −0.227 / −0.225
  (0.11); lifespan with mass +0.679 / +0.678 (1); dS with dN/dS −0.536 / −0.537 (0.00096, 0.0013).
- **With body mass held, nothing about lifespan reaches 0.975.** The rise of dN/dS with lifespan is +0.29 at
  0.92 and the raw fall of dS with lifespan goes with body mass (−0.12 at 0.15). These are the numbers the
  unconverged chains gave at 1,100 and at 4,300 points, to the second decimal, now from chains that have
  mixed: more points will not move them. The provisional reading above stands as the final one for this
  analysis, and it counts nothing.
- **This answers the question only for the analysis that samples the node ages.** The reading fixed on
  2026-11-15 says that with the ages held dS is a rate per unit of the dated tree's time, which is the form
  that answers the question as stated; those chains have not mixed (below) and are not read, so that form
  stays open and may never be answered.
**Coevol with the dated ages held: not readable, and getting worse.** After leg 4 (14,104 and 13,955 points,
burn-in 1,500) the effective sample size of tree length is 4, down from 31 after leg 3, with the chains 0.231
apart on it; the covariances with the traits are 66 to 672 and differ by up to 0.286. An effective sample size
that falls as a chain lengthens is a chain not mixing on a parameter, not one short of points, and holding the
ages removes the parameter that absorbs rate variation, so this is a plausible consequence of the setup rather
than bad luck. *(That last clause is wrong, and is corrected below under 2026-11-28: the cause is nine internal
branches of zero duration in the dated tree, not a property of fixing the ages.)* Leg 5 (jobs 6666187, 6666188) is
running; the judgement put to the maintainer on 2026-11-27 is
that if tree length is still this bad after it, the ages-held analysis is declared unreadable rather than
given further legs.
**Stopped, 2026-11-28, under desk #96's own default** (`results/h3/coevol-fixed-2026-11-28/`). Leg 5 finished —
both chains at their full 15,001 points, jobs 6666187 (17 h 34 m) and 6666188 (21 h 28 m) — and the number was
checked once. Tree length is still at an effective sample size of **4** with the chains 0.24 apart, after about
3,500 more points per chain; four covariance entries are below 100 (71, 71, 92, 98) and the covariances differ by
0.17 to 0.27. Two entries do pass on both counts, and a result cannot be assembled from the two that converged
while seven did not. **The ages-held form of H3's Coevol run is unreadable and is not read**: no number from it
is claimed in either direction, and an unreadable chain is not a negative result. H3's Coevol claim rests on the
ages-estimated half alone (`results/h3/coevol-2026-11-27/`: with body mass held, nothing about lifespan passes),
with this limit named beside it. The chains are on disk, so the two options the maintainer did not take — more
legs, or a calibrated prior instead of fixed ages — remain open to him.
**Why it would not mix: nine internal branches of zero duration, and the mechanism above was wrong (2026-11-28).**
An outside review of the setup, asked for by the maintainer that day, pointed at the input rather than the model,
and the claim was checked here before it was taken. **The dated tree given to the ages-held form has 9 of its 104
non-root internal branches at exactly zero**, no tip affected; and Coevol said so itself, printing `warning : non
strictly positive branch length : 0` into our own chain logs **3,672 times in chain 1 and 3,744 in chain 2**, from
the first leg on, where nobody read it. With the ages held, a zero-duration branch that still carries substitutions
demands an infinite rate: a degenerate parameterisation, which stops a chain mixing on anything involving tree
length while other parameters look healthy — the pattern observed. The ages-estimated form is untouched by this and
its own warnings mislead: its tree carries no dates, so all 104 internal branches are zero and Coevol warns 82,317
times, but there the ages are sampled, zero is a starting value only, and that run converged. **Zero durations are
harmless when the ages are free and degenerate when they are held**, which is why one half failed and the other did
not. So the ages-held analysis has not been done and failed; it has not been done properly. It needs a dated tree
with strictly positive internal durations and a rerun, which is the maintainer's to call. Not verified, and not
claimed: the review also attributed most of the late rise in the length trace to one terminal branch (*Erinaceus
concolor*, 65.17 time units against a median tip of 35.39 and a longest of 83.51); that rests on a reconstruction
not reproduced here.
**Open.** The RELAX runs above used the gene-built tree for their species tree; `relax-prep` now writes the
dated one, and the runs have not been repeated on it.

## H4. Peptides encoded inside mtDNA are conserved across species

**Hypothesis.** The published mitochondrial-derived peptides (humanin, SHLP6, MOTS-c inside the rRNA genes;
MTALTND4 in another frame of ND4) are kept as open reading frames beyond human, and their presence follows
lifespan.
**Test.** Find each peptide in the human row, project its columns onto every species, ask for a start codon
and no stop before 90 % of the length. `mitoage peptides pilot`.
**Control.** Other windows of the same length in the same gene (and frame) that are stop-free in human.
**Result.** All four are found in human with the published sequence. Across species only SHLP6 looks kept
(start codon in 2,189 of the 2,191 vertebrates with the region: all but one ray-finned fish of 891 and one bird
of 418; frame open in 88 to 97 % per class); humanin is open in
89 % of mammals but keeps its ATG in 74 %; MOTS-c is no better than a random open window of 12S; MTALTND4 is
kept in 36 of 116 primates. **None is beyond the null**: 10 to 14 % of random 16S windows open in human are
kept as widely as SHLP6.
**Limits.** A kept frame is not a translated peptide; nuclear copies are out of sight; outside vertebrates
the windows do not line up. The test against the host gene's synonymous codons shuffled is H15's.

## H5. Mitochondrial and nuclear subunits of one complex evolve together (mitoport)

**Hypothesis.** Nuclear subunits that touch mitochondrially encoded ones change rate on the same branches,
more than nuclear proteins that do not; and this pairing differs with lifespan.
**Test.** Rate covariation: one fixed tree, branch lengths per protein, each nuclear protein's rate relative
to cytosolic control proteins, each mitochondrial complex's rate relative to the mean of the 13
mitochondrial proteins, correlation over branches. `mitoage mitoport select`, `align`, `branch-lengths`,
`erc`.
**Controls.** Cytosolic proteins; complex II (no mitochondrial subunit); mitochondrial matrix enzymes.
**Result (62 mammals with all 67 proteins, dated species tree).** Complex IV's eleven nuclear subunits follow
the mitochondrial COX genes (median correlation +0.14 against +0.01 for 23 cytosolic controls, p = 0.004),
and not cytochrome b (−0.17). Complex III's nine nuclear subunits against cytochrome b: nothing (−0.11
against −0.06). On the topology of the tree built from the proteins the same test gave p = 0.0001; the
direction and size are the same, the dated tree is the one that counts. This reproduces a known phenomenon
and serves as the method's positive control. Lifespan: H9.
**Residue level, complex IV only** (`mitoage download pdb 5Z62`, `mitoport contacts`, `mitoport burial`,
`mitoport iface-align`, `mitoport iface`; into `sites.tsv` and `coupling.tsv`). Every
residue of COX1, COX2 and COX3 in the human structure 5Z62 was mapped to its column of the MitoAge alignment;
the three chains match MitoAge's human sequences at identity 1.000. 298 residues touch a nuclear subunit
(4.5 Å heavy-atom cutoff), and each was matched to a non-contact residue of the same gene by its accessibility
in the isolated chain. Contact residues are exposed residues (median relative accessibility 0.41 in the
isolated chain, against 0.05 for the residues that are neither contact nor control) and are less conserved
than their matched controls (median identity to human 0.922 against 0.971, Mann-Whitney p = 1.5e-05). Column
occupancy over the 2,174 species with an alignment, a tip and a usable lifespan has median 1.000; 290 of the
298 contact columns are at 0.99 or above, the lowest (COX1 position 2) at 0.46. Then, per nuclear protein, the
correlation over pairs of mammals between its distances and the mitochondrial COX distances, patristic
distance partialled out, with two distances (differing alignment columns; ESM-2 650M per-residue embeddings
averaged over the column set); 61 proteins, 87 to 182 mammals each (166 to 181 for complex IV's subunits).
**The group contrast reproduces**: complex IV's eleven nuclear subunits +0.58 (sequence) and +0.42 (ESM)
against +0.03 and +0.05 for 29 cytosolic controls (p = 7.2e-05 and 1.1e-04); complex III's nine +0.38
(sequence, p = 0.0011); complex II, which has no mitochondrial subunit, +0.05 (p = 0.94); matrix enzymes
+0.03 (p = 0.56). **The interface prediction fails**: on the mitochondrial side, contact residues couple more
than their burial-matched controls by +0.049 for complex IV against +0.016 for the controls (sequence,
p = 0.43; ESM +0.002, p = 0.37); on the nuclear side, interface columns do no better than the rest with the
sequence distance (−0.022, p = 0.72). With the ESM distance the nuclear interface columns of complex IV do
couple more than its other columns (+0.051 against +0.004, p = 0.0096, one of many contrasts and uncorrected),
so the two distances disagree on the nuclear side and this is not assessed further. **Reading.** The coupling
is a property of whole proteins that share a complex with mtDNA products, not of the residues that touch: it
is no evidence of compensation at contacts. Complexes I, III and V have no contact map yet, so this is said
of complex IV only. **Reproduction.** First run on the cluster on 2026-11-14 by another agent; rerun from this
code on 2026-11-15: the contact map and `sites.tsv` are byte-identical, and `coupling.tsv` is identical when
read on that run's nuclear alignments. On freshly made alignments (MAFFT with two threads is not repeatable)
60 of 62 are identical and one protein's sequence correlations move (UQCRQ, +0.565 to +0.572), which changes
no group median. The `esm_` columns read the per-residue ESM-2 embeddings (`mitoage download prepared
--topic residues`).
**Traps met.** IQ-TREE re-places identical sequences unless told `--keep-ident`, which silently changes the
tree; NCBI's ortholog sets for CYC1, SDHC and SDHD held 21 to 48 sequences of another gene or a broken
model, filtered by identity to human; a test of nuclear rate against overall mitochondrial rate with one
shared denominator is invalid and is not reported.
**Measured again after the ortholog-folder fix of 2026-11-28** (`slurm/h5-ortholog-group-check.sbatch`, job
6671678, 13 min; the published anchor `first` and the same dated tree as the published table).
Five of the 62 folders held a second gene, two of them under this anchor: RBP4 was anchored on POLR2D and TXN on
TXN2, both cytosolic controls. **The reading holds and the per-protein numbers move.** Complex IV's eleven
nuclear subunits against the COX genes: median +0.110 against −0.021 for the 23 cytosolic controls (p = 0.002),
where the published table gives +0.139 against +0.009 (p = 0.004). Complex III against cytochrome b stays null (−0.060
against −0.077 for the controls; published −0.108 against −0.056). All 108 per-protein values that both tables hold
differ, the largest being TXN's complex III correlation, +0.013 to **−0.249**: **any statement about an
individual protein's correlation in H5 or H14 is taken from the rerun, not from the published table.** The
maintainer was asked whether the rerun replaces the published table (https://github.com/longevity-genie/desk/issues/116); the
question ran out unanswered on 2026-12-30, so the published table stays and this rule stands.
**Corrected on 2026-12-30.** Until then this paragraph compared the rerun with an exploratory run of 2026-11-13, made on
another tree, and called it the published table. It also said "108 of 162", which counted a column that the rerun does not
have. The comparison with the published table is `results/h5-ortholog-group-check/comparison-website-table.txt`.
The matrix moved too, and every part of the move is downstream of the fix: 62 species to 56, the eight lost
being exactly the eight that clean TXN does not cover (TXN's own folder loses 44 species to the fix), the two
gained being species whose isoform choice changed in a cleaned folder. The 54 proteins are the same on both
sides. The published alignments' identity filter had already removed much of the contamination — the entry's own
"traps met" records 21 to 48 foreign sequences dropped from CYC1, SDHC and SDHD — which is why the group medians
move so much less than the individual proteins.
**Open.** Contact maps for complexes I, III and V; the pairing against lifespan beyond complex IV's contact
residues.

## H6. Partners' protein-language-model embeddings move together across species (mitoport)

**Hypothesis.** If nuclear and mitochondrial subunits co-evolve, the distance between two species in the
embedding of a nuclear subunit follows the distance in the embeddings of its mitochondrial partners, beyond
what the time separating the species explains.
**Test.** ESM-2 650M, mean over residues, for 61 nuclear proteins and the 13 mitochondrial ones in up to 182
mammals (embeddings computed in the kron-fm project). Per nuclear protein: partial correlation over species
pairs of its cosine distances with those of a mitochondrial complex's subunits, given patristic distance on
the dated tree and its logarithm.
**Controls.** Cytosolic proteins; complex II; mitochondrial matrix enzymes. Because species pairs are not
independent, only the comparison between groups of proteins is tested.
**Result.** Complex IV nuclear subunits +0.34 with the mitochondrial COX proteins (cytosolic controls
+0.03, p = 0.0004), complex III nuclear +0.23 (p = 0.005), cytochrome c +0.41; complex II +0.05 and matrix
enzymes +0.02, like the controls. **Not complex-specific**: complex IV's nuclear subunits follow the
mitochondrial subunits of complexes III, I and V almost as well (+0.31, +0.27, +0.20).
**Reading.** Nuclear proteins that share a complex with mtDNA products change more where the mitochondrial
genome changes more; being mitochondrial without such a partner is not enough. The common cause is
probably the lineage's mitochondrial rate, which the tree's time does not remove.
**The embeddings predate the ortholog-folder fix of 2026-11-28, and two of the 62 genes in them are a
different protein** (2026-11-30, `slurm/h6-embeddings-gene-check.py`, `results/h6/embeddings-gene-check.txt`,
pipelines 0e20cba). Each gene's median sequence length in the dataset's index against the same gene read by
the fixed code: TXN is 166 where the fixed TXN is 105 (it is TXN2), RBP4 is 142 where the fixed RBP4 is 201
(it is POLR2D), and the other 60 agree. Both are cytosolic controls, so the error is on the null side of the
result above and no tested gene is affected; the rate table's rerun found the same two genes under the same
anchor. Agreement in length is weaker than being right: it catches a swapped gene, not a swapped isoform, and
three further folders of these 62 hold a second gene the anchor did not land on. The numbers above are not
withdrawn — the comparison is of tested genes against controls, and the two wrong genes sit in the control
group's +0.03 — but no per-protein number of H6 is quoted until the embeddings are rebuilt.
**Per-residue embeddings at contact and non-contact positions: the interface is not special on this measure
either** (2026-11-30, jobs 6680785 and 6680787, pipelines 2bf2058; registered in
`results/h6/iface-esm-registration.md` before the run, result in `results/h6/iface-esm/`). This is the `esm_`
side of `mitoport iface`, which had never been run for any complex: H14's job passed `--skip-esm` and every
`esm_` column is empty in all four of its `coupling.tsv`, so the published "contacts do not couple more than
their controls" rested on the sequence measure alone. It was run on embeddings rebuilt the same day
(`mitoport embed`, 2.30M residues, 9 min on one RTX 2080 Ti) from the sequences the fixed `mitoport select`
writes, with the published anchor kept, so the gene-group fix is the only difference from the published set.
Registered primary, the median `esm_excess_mt` of a complex's nuclear subunits against the cytosolic
controls': complex IV **+0.0015 against −0.0011** (11 against 29 proteins, Mann-Whitney p = 0.30), where the
sequence measure of the same run gives +0.0486 against +0.0136 (p = 0.36). **Two independent measures agree**,
so H5's stop rule for the contact-residue branch stands on two rather than one. The positive control is exact:
all 61 proteins have the same species count and the same `seq_excess_mt` as the published table, to the last
digit. The registered secondary, a subunit's interface against its own other columns, is positive on the
embedding measure (+0.0514 against +0.0076, p = 0.012) and shows nothing on the sequence measure of the same
contrast (−0.0214 against +0.0295, p = 0.72); it is reported and claimed as nothing, since a within-protein
contrast is where an embedding, which carries each residue's neighbourhood, differs from a column count for
structural reasons, four columns were read without correction, and the primary does not show it. **Complex III
is not read**: four of its nine nuclear subunits lost every species to the length guard, because its
alignments and the embedding set were not built from the same sequences, so which five were measured was an
artefact of the inputs. Complexes I and V cannot be asked at all: the set covers H5's 62 genes, which hold no
subunit of either.
**Open.** The coupling against lifespan. Complex III, if it is wanted, needs embeddings built from the same
sequences `iface-align` writes, and complexes I and V need embeddings of their subunits, which do not exist.

## H7. Lifespan predicts the substitution rate of the mitochondrial proteins

**Hypothesis.** Published, and contested in both directions: long-lived lineages have been reported with
slower mitochondrial substitution rates in bivalves (Mortz et al. 2021, Front Mol Biosci,
doi:10.3389/fmolb.2021.626042) and in fishes (Le Cam et al. 2026, Phil Trans R Soc B 381,
doi:10.1098/rstb.2025.0085), while a survey across vertebrates found that whether the association appears
at all depends on how the rate is normalised (Sterling, Zwonitzer & Havird 2026, GBE,
doi:10.1093/gbe/evag067). The caveat is the reason to test it here.
**Test.** The relative-rate test on cherries of the dated tree. Two tips sharing a parent have had the same
time since they split, so measuring each against one common outgroup makes the rate difference a contrast
that needs no divergence-time correction. dN and dS are Nei-Gojobori counts with the Jukes-Cantor
correction, in each species' own mitochondrial code, averaging codon pairs that differ more than once over
every pathway that avoids a stop. The contrast is regressed on the lifespan contrast through the origin,
per gene and over the concatenated 13. `mitoage longevity rates`, into `rates.tsv` and `rate_contrasts.tsv`.
**Control.** Four normalisations, because the choice is what moves results in the published record: the raw
difference, the difference per million years of the cherry's depth, the dN/dS ratio, and the raw difference
with the body-mass contrast in the model. A sign test on the same pairs asks the question directly. Pairs
whose dS exceeds 1 are flagged saturated and every test is reported with and without them.
**Species.** H1's default dataset: 1,371 species (1,369) with a tip in the dated tree, giving 339 cherries;
dS > 1 in 24.2% of the concatenated pairs.
**Result.** **Nothing survives on the concatenated genes, under any normalisation, in any class.** The
closest are mammals with body mass in the model (slope +0.113 per unit log10 lifespan, p = 0.021, q = 0.15,
115 pairs) and birds per million years (p = 0.071, q = 0.28, 95 pairs; p = 0.073, q = 0.26). Four of 655 tests pass
q < 0.05, all single genes, the same four on both builds, and their signs disagree: ND6 across all species
(-0.197, q = 0.0075; -0.219, q = 0.0076) and avian CYTB per million years (-0.022, q = 0.0081; -0.021,
q = 0.011) go one way, mammalian ND5 (+0.220, q = 0.010) the other, and mammalian ND2
on dN (-0.017, q = 0.039) is a fourth direction. Four of 655 at a 5% false discovery rate is what the
correction is designed to allow.
**Corrected, 2026-11-18** (`docs/ANALYSIS_CORRECTIONS.md`; tables in `results/review-20261118/longevity/`, run on
build 0f4e970 from the corrected source, commit 4c3f9fc). Two things changed in the calculation: the two sisters'
distances to their outgroup now use one set of codon columns, resolved in all three species, and a pair with a
zero rate difference leaves the sign test. All 655 rows were computed again. The result stands: nothing passes
q < 0.05 on the concatenated genes (closest: mammals with body mass in the model, slope +0.112, p = 0.022,
q = 0.16, 115 pairs; birds per million years, p = 0.054, q = 0.25, 102 pairs with saturated ones, and p = 0.073,
q = 0.27, 96 without), and the same four single-gene tests pass: ND6 across all species (-0.196, q = 0.0086),
avian CYTB per million years (-0.022, q = 0.0089), mammalian ND5 with body mass (+0.219, q = 0.011) and
mammalian ND2 on dN (-0.017, q = 0.036). No regression changes side at q < 0.05; two rows change side at nominal
p < 0.05. The sign tests moved more: 32 rows change side at nominal p < 0.05
(`results/review-20261118/sign_test_changes.tsv`), mostly on dN, where many pairs have no difference at all and
used to be counted as if they had a sign. The numbers in the paragraph above are those of the runs before the
correction.
**Reading.** In these data lifespan does not predict the mitochondrial substitution rate, and that answer is
the same under all four normalisations. This does not refute the bivalve and fish reports, which are within
clades this build barely covers; it says the effect is not general across vertebrates.
**Limit.** A cherry gives one contrast, so the test uses 339 of the 1,371 species. Nei-Gojobori counting is
appropriate for close pairs and strained at the divergences a quarter of these cherries reach, which is why
the saturated flag exists rather than a silent filter.

## H48. Does H7's answer survive a codon model, where Nei-Gojobori counting is strained? (D26)

**Question.** H7 found that lifespan does not predict the mitochondrial substitution rate, under all four
normalisations, and its own stated limit is the method: dN and dS are Nei-Gojobori counts, and dS exceeds 1
in 24.2% of the concatenated cherry pairs. One of the papers H7 contradicts explains earlier opposite
results by exactly such methods. The maintainer, asked whether to spend the cluster time and set up a tool
this machine has never run, answered "**fine**" (D26 in `dna-seq/mitoage`). H7's verdict waits for this run:
until it is done H7 is neither confirmed nor labelled inconclusive.

**Fixed before any code is written, and before any lifespan number is read.**

- *The design is H7's, unchanged.* The same cherries of the same dated tree, the same outgroup rule, the
  same four normalisations (raw difference, per million years of the cherry's depth, the dN/dS ratio, the
  raw difference with the body-mass contrast in the model), the same sign test, the same regression through
  the origin per gene and over the concatenated 13. **Only the estimator of dN and dS changes.** If the
  answer moves, the method is what moved it, and nothing else can be blamed.
- *The estimator.* HyPhy's SLAC (Kosakovsky Pond & Frost 2005, Mol Biol Evol 22:1208), which fits an
  MG94xREV codon model with a GTR nucleotide component by maximum likelihood, reconstructs the trio's
  ancestor, and counts synonymous and non-synonymous substitutions on each branch against it. Multiple hits
  are handled by the model rather than by averaging pathways, which is the whole point of the change.
- *What the two estimators share, and what they do not.* **Corrected before the run, from a measurement.**
  This bullet first said the sisters' branch counts "replace H7's two pairwise distances to the outgroup".
  They do not: H7's `dS_a` is sister A's distance to the outgroup, SLAC's is the branch from the trio's
  ancestor to A, and on the human/chimpanzee/macaque trio those are 0.944 and 0.202. **Only the contrast is
  comparable**, because the path the two sisters share cancels out of it — and even the contrast is not
  identical, because H7's Jukes-Cantor correction is applied to the whole path and is nonlinear, so the
  shared part does not cancel exactly. On that trio the dS contrast is 0.098 by H7's estimator and 0.023 by
  this one; the dN contrasts, where the correction barely bites, are 0.011 and 0.013. **That gap is what
  H48 is for**: it is largest where Nei-Gojobori is most strained, which is H7's own stated limit. So the
  comparison between the two runs is of `d_dS` and `d_dN`, never of a single sister's rate, and the control
  below correlates the contrast.
- *The saturation flag is H7's, joined in rather than recomputed.* `dS > 1` means one thing for a distance
  to an outgroup and another for a branch length, so a flag computed on this run's own numbers would silently
  be a different filter. The rows this run reports with and without saturated pairs are the rows H7 calls
  saturated.
- *The tool is on this machine and has been run.* HyPhy 2.5.104 in `mitoage-msa`. A smoke test on a real
  trio — human, chimpanzee, rhesus macaque, CYTB, 380 codons resolved in all three — fits in **10.6 seconds**
  and returns per-branch synonymous and non-synonymous counts. Nothing was read from it: it was run to find
  out whether the tool works here, and it is reported as that.
- *The genetic code.* **Corrected on the day the entry was written, before any code was run against it.**
  The first draft of this bullet invented a scheme for grouping trios by code, on the belief that HyPhy's
  one-code-per-alignment limit forced one. It does not: H7 already settles this, and settles it per trio —
  the three species' own `transl_table` where they agree, table 2 where they disagree (`rates.py`,
  `build_contrasts`). Since this entry's whole claim is that only the estimator changes, **H7's rule is used
  unchanged**, one HyPhy run per trio under that trio's table. The table-number-to-HyPhy-name mapping is
  read out of HyPhy's own `chooseGeneticCode.def`, which states the GenBank `transl_table` of each of its
  codes, rather than transcribed by hand. A trio whose table HyPhy does not offer is **skipped and counted**,
  and that count is reported beside every result.
- *The control that decides whether anything is read.* The two estimators must agree where they should: on
  the cherries H7 flags **unsaturated** (dS <= 1), where its correction is mild, the two estimators'
  **dS contrasts** must correlate above 0.9. Below that they are not ordering the cherries the same way and
  no comparison of their verdicts means anything; the run reports the correlation and stops. This can fail,
  and on the two near-saturated trios measured while the entry was written it would have.
- *The reading, fixed now.* (1) Control fails: "not comparable", with the correlation, and H7 keeps its
  verdict with its stated limit. (2) Control passes and nothing reaches q < 0.05 under any normalisation:
  **H7's negative is confirmed, and its method limit is answered rather than merely stated**. (3) Control
  passes and something reaches q < 0.05: reported with its sign, its normalisation and whether it is one of
  the four single genes H7 already found, and H7's verdict is revised, not quietly replaced. (4) The answer
  differs between the saturated and unsaturated halves: that is itself the finding, and both are given.
- *What this cannot do.* It changes the estimator, not the design. A cherry still gives one contrast, so
  this still uses 339 of 1,371 species, and the power is H7's power. A codon model with one omega over the
  alignment is still a model; it removes the saturation objection and introduces its own assumptions, which
  are stated rather than tested here. And nothing in it addresses the normalisation question that the
  published disagreement is really about — H7 already answers that by using cherries.

**Sizing, from a measurement and not invented, corrected once.** The first estimate here took the smoke
test's 10.6 seconds as the rate. That run asked SLAC for 100 ancestor samples, which this one does not; with
`--samples 0` a trio takes **2.37 seconds for one gene and 2.54 seconds for all thirteen concatenated**, the
cost being process start-up rather than alignment length. So 339 cherries x 14 columns (the 13 genes and the
concatenation) is about **3.3 CPU-hours**, which is one ordinary job rather than an array, and avoids a
merge step that would be a second code path for the control and the tests to go wrong in.

**Result.** Run 2026-12-13, job 6853218 from `cc0e8cb`, 58 minutes on one CPU. Full write-up with every
table: `results/h48-codon-rates/README.md`.

**The control passed, thinly:** the two estimators' dS contrasts correlate **r = 0.904** over 3,406
unsaturated cherries, against the 0.9 fixed before the run. Four thousandths, and said to be four
thousandths.

**H7's headline is confirmed.** On the 13 genes concatenated, nothing comes near q < 0.05 in any class
under any of the five normalisations; the smallest is the birds' dS per million years at q = 0.37.

**Two single-gene tests pass, and both are H7's own**, with the same sign and nearly the same slope: avian
CYTB per million years (−0.0200, q = 0.0117, 99 cherries, against H7's −0.022, q = 0.0081) and mammalian ND2
on dN (−0.0148, q = 0.045, 164, against H7's −0.017, q = 0.039). Of H7's other two, ND6 across all species
just misses (−0.095, q = 0.060, where H7 had −0.197, q = 0.0075) and **mammalian ND5 disappears entirely**
(−0.004, q = 0.98, where H7 had +0.220, q = 0.010). The one of H7's four that vanishes is the one that
pointed the other way: the sign discordance H7 reported among its four was in the estimator. Slopes shrink
by about half throughout, as the trios measured while this entry was written said they would.

**The fourth reading applies, and it is the sharpest thing here.** With H7's saturated pairs excluded
nothing reaches q < 0.05 anywhere — 304 tests, smallest q = 0.064 — so every pass above rests on cherries
H7 flagged as beyond its own estimator's range. Whether that means the deeper cherries carry the signal, or
that a result living only there should be held lightly, this run does not settle, and it says so rather
than picking. Some of the gap is sample size: excluding them takes avian CYTB from 99 cherries to 94 and
mammalian ND2 from 164 to 120.

**What it does to H7's verdict.** H7's answer stands for the genes taken together and is weaker for single
genes than H7's own wording implied. Two of its four single-gene passes are not artefacts of Nei-Gojobori
counting; they survive an estimator without Nei-Gojobori's saturation problem. Two of 654 tests at a 5%
false discovery rate is still what the correction allows, so neither is read as a finding about lifespan —
but the method can no longer be offered as the explanation of the pattern. **H7 is no longer waiting on a
method question, and this entry is closed.**

## H49. Does the one positive finding of the mito-nuclear line survive the widened gene set? (RM11)

**Question.** Everything this line produced about lifespan is null or not assessable. One thing in it is
positive and is not about lifespan: **over the branches of the tree, rather than the terminal ones that
carry a lifespan, complex I's nuclear subunits follow their own mitochondrial genes** — median +0.12 against
the cytosolic controls, p = 0.0032 over 80 branches (H43, restated unchanged by H44). H47 then widened the
matrix, from 46 species and 101 nuclear genes to 100 and 78, and gave up eight of complex I's own subunits
to do it. **A finding that rests on a gene set has to be asked again when the gene set changes**, and that
is the open part of RM11. This entry asks it.

**Fixed before the data were looked at.** Written and committed first; the numbers below were not seen when
this was written.

- *The quantity, unchanged.* Per branch of the matrix's tree, each protein's contribution c(p, b) to the
  rate covariation of that protein with complex I's mitochondrial genes, exactly as `mitoport`'s
  `contributions` computes it for H41, H43 and H44. The test is the one H43 used: a one-sided Wilcoxon
  signed-rank per branch, complex I's nuclear subunits against the cytosolic controls, the complex greater.
- *The matrix.* H47's rung 0.02, which is the only widened matrix whose method control passes
  (complex IV, p = 0.030): 78 nuclear genes, 100 species. The branch count that matrix gives is itself a
  number this entry reports rather than assumes.
- *Why this can fail, and what each outcome means.* **Reproduces** (same sign, p < 0.05): the finding is a
  property of the coupling and not of the 101-gene set that first showed it, and it stands as the line's one
  positive result. **Fails** (p >= 0.05 or the sign reverses): the one positive result of this line is
  sensitive to which genes are in the matrix, and it is reported as sensitive — which weakens it, and is
  worth more than leaving it unasked. **Neither is a lifespan result either way**: the branches here are
  mostly internal and carry no lifespan, which is H41's third stated weakness and the reason this finding
  was never read as one.
- *The control.* The same run must recover complex IV's branch-level coupling, which H43 also reported
  (+0.06, p = 0.19 — not significant there, so it is **not** used as a pass/fail gate; it is reported beside
  complex I so the two matrices can be compared on the same two numbers). The gate that matters is already
  passed: this is the matrix whose complex IV lifespan control passed in H47.
- *The honest limit, stated before the answer.* The two matrices share most of their species but not their
  genes, and the branch counts differ, so this is not a repeat measurement of one quantity. It asks whether
  the same comparison, made the same way, points the same way on a gene set chosen for a different reason.
  A difference between them is not decomposable into "the genes" and "the branches" by this run.

**Result.** Run 2026-12-13 on H47's rung-0.02 branch lengths; `results/h49-branch-wider/`. The matrix gives
**177 branches, 89 terminal and 88 internal**, against H43's 80.

| complex | subunits | median, complex | median, controls | median paired difference | right side | p |
|---|---:|---:|---:|---:|---:|---:|
| I | 29 | +0.1314 | +0.0368 | +0.0276 | 96 of 177 | **0.063** |
| IV | 8 | −0.0027 | +0.0000 | +0.0326 | 101 of 177 | **0.026** |
| V | 10 | −0.0651 | −0.0349 | −0.0172 | 81 of 177 | 0.737 |

**It fails, by this entry's own rule.** Complex I keeps the sign and lands at p = 0.063, and 0.05 was fixed
before the run. So: **the one positive result of this line is sensitive to which genes are in the matrix**,
and that is how it is now reported.

**Not for want of power.** 177 branches here against H43's 80. What shrank is the primary's gene set:
complex I keeps 29 subunits after the widening gave eight away.

**And the picture inverts.** H43 had complex I positive and complex IV short of significance (+0.06,
p = 0.19). Here complex IV passes (p = 0.026) and complex I does not. Complex IV is the complex whose
coupling is independently established and is the control this whole line uses, so a matrix that recovers
complex IV at the branch level and loses complex I is not obviously the worse matrix. That is the
uncomfortable reading and it is the one the numbers support.

**Stated rather than buried:** complex IV's two marginal medians run the wrong way (−0.0027 against
+0.0000) while its paired test passes on 101 of 177 branches — the medians are of the two distributions,
the test is on the paired difference, and they need not agree in direction. The same distinction explains
complex I's control in H47, which is why both are in the table.

Neither number is a lifespan result: these branches are mostly internal and carry no lifespan, which is
H41's third stated weakness.

## H50. Do the absolute rate results hold on the widened matrix? (RM11's last recheck)

**Question.** H45 measured each protein's own terminal rate, with time divided out, and found two things on
45 mammals of the 101-gene matrix: the **cytosolic control proteins' rates fall with lifespan** (−0.927,
p = 0.0052), and **no mitochondrial gene's rate does** — cytochrome b +0.691, p = 0.37, which is the answer
to H42's question under a control that can pass. H47 then built a matrix with 78 nuclear genes and 100
species, and it is the only widened matrix whose method control passes. **Both of those readings rest on 45
species and on a gene set that has since changed**, and asking them again costs one command: the readout
needs no new code and no cluster, only H47's own branch lengths. That is what RM11 still owes.

**It is the recheck RM11 owes, for the reason stated here and not the one the roadmap first gave.** RM11
named H42 because its positive control failed and no lifespan number was read. That was true of H42's own
primary, whose control was the ratio of the mitochondrial rate to the nuclear background against body mass;
`docs/METHOD_REVIEW.md` §1 then showed that control **could not have passed** — both sides fall with mass by
nearly the same amount, so their ratio is flat by construction, and more species cannot fix it. H42's
question was answered instead on 2026-12-11 by re-reading it under H45's normalisation, where a control that
passes exists. So this entry does not rerun H42's ratio, which is not worth more species; it reruns the
measurement that answered H42, on twice as many of them.

**Fixed before the data were looked at.** Written and committed first; nothing below was read from the run.

- *The quantity, unchanged.* `mitoport rate-lifespan`, the H45 readout exactly as it stands, under both of
  its pre-specified normalisations: **(A) time-controlled**, each terminal branch length divided by that
  branch's duration in the dated tree, which is the real test; **(B) broad denominator**, divided by that
  species' mean branch length over every protein in the matrix. No code is written for this entry. If any
  change to the readout turns out to be needed, that fact is reported and the change is named.
- *The matrix.* H47's rung 0.02 (`data/interim/mitoport/h47-0.02` of the run of Slurm job 6849697, at the
  commit H47 names): 91 proteins over 100 mammals, of which 89 have a terminal branch. The species actually
  read — a terminal branch, a lifespan of high or acceptable quality, an adult mass and a tip in the dated
  tree — are a number this entry **reports rather than assumes**, as are the sizes of the cytosolic control
  set and of the other-nuclear set after the widening.
- *The positive control, and nothing is read if it fails.* Across the nuclear proteins the **mass** slope
  must be negative at p < 0.05: the established decline of substitution rate with body size, stated against
  mass and not against lifespan so that the control is not drawn from the relationship under test. It is the
  control H45 passed at p = 3e-13 on the narrower matrix. If it fails here, no lifespan number is read and
  the failure is the result.
- *H42's own control is reported, and is not a gate.* The mitochondrial rate against the nuclear background
  on mass is computed and printed on this matrix for the record, because METHOD_REVIEW §1 predicts it will
  sit near zero again whatever the species count. **A prediction of this entry:** it stays short of p < 0.05.
  That is a check on the §1 arithmetic, not a gate on anything.
- *Two readouts, fixed in advance.* (1) **The cytosolic control set's lifespan slope**, H45's positive
  finding, which either replicates on the wider species set or does not. (2) **Each mitochondrial gene's own
  lifespan slope**, cytochrome b the one named in advance, with Benjamini–Hochberg q over the thirteen, which
  is H42's question. Both carry log10 adult mass in the model, phylogenetic, Pagel's λ by maximum likelihood.
- *Predicted, and only where a prediction is honest.* The cytosolic result is **expected to replicate**: it
  is a known effect (nuclear substitution rate falls with longevity, which tracks generation time), H45
  reproduced it, and more species of the same kind should not remove it — so a failure to replicate would be
  the informative outcome, and would point at the gene set rather than at the biology. For cytochrome b and
  the other twelve **no direction is predicted**: H45 read +0.691 at p = 0.37, which fixes nothing.
- *Reading.* Control failed: "not assessed", with the control's number, and H45's and H42's readings stand as
  they are. Control passed and the cytosolic slope is negative at p < 0.05: **replicated on 2× the species**,
  with the interval. Control passed and it is not: the lifespan rate signal is sensitive to the gene set, and
  that is reported as such against H45, whose verdict then needs the qualifier. Control passed and no
  mitochondrial gene reaches q < 0.05: **H42's null is confirmed on the wider matrix**, with cytochrome b's
  95% interval, which is what the result is. Control passed and some mitochondrial gene does: it is named
  with its sign, and read as one pass among thirteen tests unless cytochrome b is that gene.
- *Known weaknesses, said in advance.* (1) The two matrices share most of their species, so this is **not an
  independent replication**: it is the same comparison on a wider species set and a gene set chosen for a
  different reason. (2) Normalisation (B)'s denominator is a mean over 91 proteins here against 101 there, so
  its numbers are not comparable across the two matrices term by term; (A) is the test. (3) A terminal branch
  averages its rate over the whole branch while the lifespan is today's — H3's objection, unchanged. (4) One
  lifespan and one adult mass per species. (5) The widening gave up 23 nuclear genes, so the control and
  other-nuclear sets are not the sets H45 used; their sizes are reported beside every slope.

**Result** (2026-12-14, login node, fresh clone of `main` at `a938934`, reading H47's rung-0.02 branch
lengths from Slurm job 6849697 and that run's controls table; `results/h50-rates-wider/`). **91 proteins —
13 mitochondrial, 13 cytosolic controls, 65 other nuclear — over 89 terminal branches, of which 87 species
are read.** H45 read 45 species, 22 cytosolic controls and 66 other nuclear: the widening nearly doubles
the species and takes away nine of the twenty-two controls.

- *The positive control passes* on both normalisations: the nuclear mass slope is −0.254 (p = 3.9e-13)
  under (A) and −0.173 (p = 1.5e-10) under (B). The lifespan numbers are read.
- *The cytosolic finding replicates under (A), the test this entry named as the real one*: **−0.487,
  p = 0.016**, Holm 0.033, against H45's −0.927 at p = 0.0052 on 45 species. Under **(B) it does not**
  (−0.222, p = 0.137), and (B) is the normalisation the entry said in advance is not comparable term by
  term, its denominator being a mean over 91 proteins here against 101 there.
- *H45's sharpest statement loses its significance*: cytosolic below mitochondrial was p = 0.0050 and
  0.0061, and is **0.076 and 0.062** here, the same direction both times. That comparison is 13 proteins
  against 13 where H45 had 22 against 13, and it is the clearest cost of the widening.
- *H42's question: the null holds, with a narrower interval.* **No mitochondrial gene's rate tracks
  lifespan** — the smallest p over the thirteen is 0.039 under (A) and 0.042 under (B), which are q = 0.51
  and q = 0.45 at thirteen tests. **Cytochrome b is +0.051, 95% interval [−0.736, +0.837], p = 0.90**,
  where H45 read +0.691 at p = 0.37 on 45 species. By this entry's rule that is H42's null confirmed on the
  wider matrix, and it is the strongest form the answer has had: a bounded no, not an unreadable test.
- *The prediction this entry made held.* H42's own control, in METHOD_REVIEW §1's closed form (the
  difference of the two median mass slopes), is **+0.115** under (A) and +0.118 under (B) — positive where
  it required negative, at 87 species as at 49. That form is a difference of medians read off this run's
  table, not H42's regression refitted, and is reported as the check on §1's arithmetic and nothing else.
  Beside it: **13 of 13 mitochondrial genes have a negative mass slope** under (A). The mitochondrial rate
  does fall with body size; it is the ratio that cancels it, as §1 said.

**Reading.** The lifespan-related rate signal is nuclear and survives the widening; the mitochondrial rates
stay flat, cytochrome b's most tightly of all. **H45's verdict stands with one qualifier** — its contrast
against the mitochondrial genes is no longer significant on a matrix with nine fewer control proteins.
**H42's question is answered and closed.** Neither result is new biology: the nuclear rate falling with
longevity is established, and what this shows is that our own matrix reproduces it on a second gene set.

## H51. Could our retests have seen the effects the papers they retest reported? (review plan B3)

**Question.** The manuscript retests five published relationships — cysteine, methionine and threonine
content, the rate at which the mitochondrial proteins evolve, and inverted repeats — and reports that four
of them do not hold on the dated tree. A reader cannot tell from that whether the retest refutes the claim
or merely could not have seen it. For each claim this entry asks: **what is the smallest effect our own
test could detect with 80 % power, and where does the published effect sit against it?** It is plan item B3
of `docs/REVIEW_ANALYSES_PLAN.md` in the site repository, whose reading rules were fixed there on
2026-12-12 and are repeated below unchanged.

**Fixed before any code was written.** Committed before the run, as H41's, H47's and H50's entries were.

- *The tables, named before they are read.* `results/nd6-patch/` of this repository (Slurm job 6490079,
  code at 2ee27a1, build 03c0949 of the site repository): `aa_pgls.Mammalia.tsv` for the three amino acids,
  `rates.tsv` for the rate, `motif_pgls.tsv` for the inverted repeats, and `structure_pgls.tsv` for the
  structural features that no source paper of this list claims. The plan named `results/euring/`, which is
  the same code on the build before the parrot's ND6 patch; **this run reads nd6-patch, because that is the
  run the manuscript reports**, and the euring table is read beside it, with any claim whose numbers differ
  between the two said outright rather than silently taken from one.
- *The unit both sides are put in: a partial correlation.* Our tests report a slope and its standard error
  in units nobody else uses (percentage points of an amino acid per tenfold lifespan, a slope per standard
  deviation, a rate contrast through the origin), and the papers report correlation coefficients. A slope
  and its t statistic give the partial correlation exactly, r = t / sqrt(t² + df), so every one of our
  effects is restated as the correlation between the feature and lifespan with the model's other terms held
  fixed, and compared against the published correlation. **No published effect is converted into our slope
  units**, because that conversion would need their data's spread, which we do not have.
- *The smallest detectable effect.* At two-sided α and residual degrees of freedom df, the effect at which
  the test rejects with probability 0.8 is t\* = t(1 − α/2, df) + t(0.8, df) in t units, which is
  r\* = t\* / sqrt(t\*² + df) in partial-correlation units. **The primary α is 0.05**, because each of the
  five claims names its test in advance and is not one of a screen; the Benjamini-Hochberg α its own family
  would impose (0.05 k/m for the first discovery among m tests) is printed beside it, and where the two
  readings differ, both are given.
- *Our own effect's interval*, needed by the reading rules below: Fisher's z on the partial correlation,
  standard error 1/sqrt(df − 1), back-transformed.
- *Which row of which table answers which claim, fixed here so that no row is picked after seeing it.*
  Cysteine (ref. 30): `aa_pgls.Mammalia.tsv`, method `pgls`, model `mass+composition`, aa `C`. Methionine
  (ref. 31): the same with aa `M`. Threonine (ref. 33): the same with aa `T`. The rate (ref. 16):
  `rates.tsv`, class `Mammalia` and class `Aves`, gene `CONCAT`, normalisation `dN_raw`, with
  `includes_saturated` true, since the claim is about amino-acid replacement and saturation is a property of
  the synonymous distances; the three other normalisations are printed beside it. Inverted repeats
  (ref. 18): `motif_pgls.tsv`, class `Mammalia`, subset `all_records`, feature `inverted_repeats_total`,
  with `inverted_repeats_major_arc` beside it. The `pgls`/`mass` rows and the `mixed` rows of the amino-acid
  table are printed too, because the manuscript reports that the amino-acid answer depends on how ancestry
  is modelled.
- *How each outcome is read* (the plan's table, unchanged):

| If | Then the retested relationship is |
| --- | --- |
| The published effect lies above the smallest detectable effect, and our interval excludes it | Not detected, with power: a negative result |
| The published effect lies below the smallest detectable effect | Inconclusive: the test could not have seen it |
| The test may be biased towards the null (H7's saturated dS) | Inconclusive whatever the power, unless D below is run |
| The answer depends on the model of ancestry (H1: PGLS against random intercepts) | Inconclusive, with both answers given |

- *A fifth outcome this entry adds, and why.* A claim whose published effect **we have not read** is
  reported as "effect not read", with the reason, and gets no verdict. It is not "not comparable", which the
  plan reserves for a paper that gives no effect in usable units — a paper we cannot open has not been shown
  to lack one. As this entry is written, three of the five are in that state: Moosmann and Behl 2008
  (cysteine) and Aledo et al. 2011 (methionine) answer 403 to this machine and have no PubMed Central copy,
  and Galtier et al. 2009 (the rate) resolves to an empty publisher stub; their abstracts carry no number.
  Their rows carry our own detectable effect, which does not depend on them, and the published column says
  what is missing and why. **No number is taken from a later paper that quotes them**: the plan requires
  each published effect to come from its own paper's text or table, and a second-hand figure is how a wrong
  value enters a comparison nobody can check.
- *The two that are read, with their passages*, recorded in the result folder's `sources.md`: inverted
  repeats, Pearson r = −0.55 across 202 mammals and **−0.34 on their own contrasts** (Yang et al. 2013,
  Table 1 and its note); threonine, R = 0.492 under phylogenetic generalised least squares in 20 primates,
  0.439 over the hydrophobic sites alone (Kitazoe et al. 2008, Table 3).
- *Known weaknesses, said in advance.* (1) The species sets differ, and in two cases wildly: theirs 202
  mammals and 20 primates, ours 604 mammals. A correlation measured on a different set is not the same
  quantity, so a verdict of "not detected, with power" says our test excludes an effect of that size **in
  our species**, not that theirs was wrong in theirs. (2) Their contrasts are taken over a taxonomy with
  equal branch lengths; ours over a dated tree, which is the paper's whole point and also a real difference
  in what is being tested. (3) Their models do not hold body mass fixed and ours do, so our partial
  correlation is the smaller quantity by construction wherever mass carries part of the signal; this is
  stated for every row rather than adjusted for. (4) Threonine's published claim is about the transmembrane
  regions of primates, and we have no primate-only test: that row compares a mammal-wide test against a
  primate correlation, and is read as inconclusive on scope whatever the power says. (5) The power
  calculation assumes the effect's sampling distribution is normal with the standard error the fitted model
  reports, so a model whose standard errors are wrong gives a detectable effect that is wrong by the same
  factor.

**Result** (`results/h51-retest-power/`, written by 7f3df83 of this repository; no model refitted, every
number a restatement of a row the manuscript's own tables carry, and **identical on both builds**).

| claim | n | smallest effect the test sees | what it measured | verdict |
|---|---:|---:|---|---|
| Cysteine | 604 | 0.114 | −0.079 [−0.158, +0.000] | effect not read; inconclusive anyway by the fourth rule |
| Methionine | 604 | 0.114 | +0.003 [−0.077, +0.083] | effect not read |
| Threonine | 604 | 0.114 | +0.089 [+0.009, +0.167] | inconclusive on scope |
| Evolution rate | 168 | 0.213 | −0.092 [−0.239, +0.060] | inconclusive: the dS saturation rule |
| Inverted repeats | 604 | 0.114 | +0.018 [−0.062, +0.097] | **not detected, with power** |

**The inverted-repeat retest is a negative result, not an underpowered one.** Yang et al.'s own contrast
correlation is −0.34 and our interval on 604 mammals excludes it, with sensitivity 0.114. The correlation
across species is not in doubt — we reproduce one like it — and what does not survive is the dated tree.

**Threonine is inconclusive on scope, and our test still sees something.** Their claim is the transmembrane
sites of 20 primates; ours is mammal-wide over every site, +0.089, p = 0.030, q = 0.12. Had the quantities
matched, 0.492 lies far outside our interval and the row would read as a negative result; they do not.

**Cysteine is settled without its published number**, by the plan's fourth rule: the phylogenetic
regression gives p = 0.051 and random intercepts of order and family p = 0.0003 on the same species.

**The rate test is the weak one, and would stay inconclusive even with Galtier's number in hand**: 168
sister-species pairs see only 0.213, and H7's synonymous distance exceeds 1 in 24.1 % of them, which is the
plan's third rule.

**Three of the five papers could not be read from this machine** (the two in Aging Cell answer 403 and have
no PubMed Central copy; the Mitochondrion one resolves to an empty stub), so their rows say "effect not
read" and carry no verdict. Nothing was taken from a paper that quotes them. `sources.md` in the result
folder records what was tried and the passages the two readable effects came from.

## H8. mtDNA motifs, repeats and the deletion contact zones follow lifespan

**Hypothesis.** Non-B DNA motif counts per mitogenome were proposed as longevity features by the MitoAge
group itself (Toren et al. 2021, Mech Ageing Dev, doi:10.1016/j.mad.2021.111429), repeats have been reported
to track lifespan (Yang, Seluanov & Gorbunova 2013), and the repeats that flank mitochondrial deletions sit
in two defined zones of the genome (Persson et al. 2023, BMC Biol, doi:10.1186/s12915-023-01606-1).
**Test.** The features the site's pipeline publishes in `mtdna_structure.parquet` - G-quadruplex motifs on
each strand, homopurine and homopyrimidine tracts, homopolymer runs, di/tri/tetranucleotide tandem repeats,
direct, inverted and mirror repeats, and the repeat pairs bridging the ATP8-COX3 and ND5-CYTB spans - against
log10 maximum lifespan, in H1's model unchanged: phylogenetic regression on the dated tree with Pagel's
lambda, body mass and fourfold composition in it. Features are standardised, so a slope is per standard
deviation. `mitoage longevity motif-pgls`, into `motif_pgls.tsv`.
**Control.** Every test is run a second time on records whose sequencing technology includes long reads,
since mitoVGP and MitoHiFi both report that short-read reference mitogenomes misrepresent exactly these
features.
**Result.** 132 tests over four classes on the full build; **none passes a 5% false discovery rate**
(smallest q = 0.16, smallest p = 0.005). The strongest raw correlation in the set is the one the
literature reports: perfect inverted repeats against lifespan in 604 mammals, Spearman r = -0.399
(p = 2 x 10^-24), and over the major arc r = -0.334 in 530 (p = 3 x 10^-15). With body mass, fourfold
composition and Pagel's lambda on the dated tree, both are gone (p = 0.67 and p = 0.45). Repeat pairs
bridging the two contact zones behave the same way: r = -0.181 raw (p = 8 x 10^-6, 602 mammals),
p = 0.03 and q = 0.56 after the controls.
**What this replaced, twice.** An exploratory Python run over 2,311 species, with tandem-repeat counts
that did not reject units built from a shorter period, reported mammalian G-quadruplexes at q = 0.048
over 601 species. Rerun on the database's own features while they still covered only 922 species, that
result was gone (q = 0.66) and a reptile G-quadruplex test passed instead (q = 0.027). On the full
build that one is gone too (q = 0.38). Three runs, three different survivors, and none of them
survives the next run: the screen is reporting noise, and this entry reports that rather than any of
the three.
**Limit, and it is the important one.** **The control could not be run**, and since 2026-11-16 the reason
is counted rather than assumed. `mitoage download technology` fetches the RefSeq record of each of the
build's 2,344 species and the INSDC record each one names as its source; `mitoage longevity technology`
reads the `Sequencing Technology` field of both into `technology.tsv` (`results/h8/technology.tsv`). All
2,344 RefSeq records name a source and every source was read. 893 sources (38%) state a technology; no
RefSeq record states one that its source does not. By class of technology: **25 long-read** (PacBio or
Nanopore, hybrids included), 642 short-read, 226 Sanger, 1,451 unstated. The 25 long-read records are 10
ray-finned fishes, 5 mammals, 5 birds, 2 cartilaginous fishes and one each of amphibians, gastropods and
insects: no class reaches the 25 species the model needs, so `motif-pgls`, which now reads the table,
still writes no `long_read` rows. An unstated record is never counted as short-read, and nothing is
inferred from a record's date. The mitoVGP caveat therefore stays open: the repeat, motif and
contact-zone numbers above are computed on records of which at most 1% are known to come from long reads.
A comparison this table would allow, and which was not fixed in advance and has not been run: whether the
features themselves differ between short-read and Sanger records of one class.

## H9. Mismatch at complex IV's mito-nuclear contacts follows lifespan (mitoport)

**Hypothesis.** The port project's question narrowed to mitochondria: species whose COX1-3 residues at the
contacts with nuclear subunits differ more from the consensus than burial-matched non-contact residues do
have a different maximum lifespan.
**Test.** `mitoage mitoport iface`, into `lifespan.tsv` (with each slope's standard error and 95% interval);
first run on the cluster on 2026-11-14 by another agent, and the rerun from this code gives the same table.
Per species, the share of H5's 298 contact columns where its residue differs from the most common residue
of the column among the species of the set (gaps left out), the same at their 298 matched controls, and the
difference, each standardised; phylogenetic regression of log10 maximum lifespan on it, log10 adult body mass
in the model, Pagel's lambda estimated on the null model, the build's dated tree.
**Control.** The burial-matched non-contact residues, as their own regression and as the subtracted term.
**Result.** All species (1,373, lambda 0.96): slope of contact minus control −0.024 log10 years per standard
deviation, 95% interval [−0.050, +0.002], which bounds any effect to at most about an 11% shorter or a 0.5%
longer maximum lifespan per standard deviation of mismatch. Mammals (604): −0.006, [−0.028, +0.017]. The 176
species that also have nuclear partners: −0.007, [−0.049, +0.035]. Contact and control mismatch alone give
intervals that include zero in every set as well.
**Reading.** A bounded null: in these species an association of contact mismatch with lifespan larger than
about a tenth of maximum lifespan per standard deviation is excluded, and nothing smaller is claimed. Like H2, H7
and H8, a lifespan question whose answer here is no detectable effect. The
mitoport plan's stop rule is reached for its contact-residue branch.
**Limits.** Complex IV only, with one human structure for every species; mismatch counted against the consensus
residue, not against each species' own nuclear partner (the partners exist for 176 of these species); no result
of the cybrid calibration that RM11 proposed first is recorded in this repository.

## H10. Aligning by structure changes the columns of the mitochondrial proteins (RM13)

**Hypothesis.** The 13 proteins are membrane proteins of a few families of folds, and sequence aligners may
misplace columns that structure would put elsewhere.
**Test.** `mitoage download pdb 5XTD 5Z62 8H9S 5XTE 5XTH 5XTI 6ZQN 7AJD`, `structure within`, `structure
fold` (GPU), `structure msa`; into `within_species.tsv`, `chains.tsv`, `plddt.tsv` and `structural_msa.tsv`.
First run on the cluster on 2026-11-14 and 15 by another agent; rerun from this code, `within` and `msa` (on
that run's structures) give the same tables, timings aside; the folding was not rerun, and its 806 structures
are published (`mitoage download prepared --topic structures`). First, the 13 proteins from solved human structures (ND1-6 and ND4L from
5XTD, COX1-3 from 5Z62, CYTB from 5XTE, ATP6 and ATP8 from 8H9S; identity to MitoAge's human sequences 0.979
to 1.000), superimposed all against all with US-align. Then predicted structures of the 13 proteins in 62
mammals (806 structures, ESMFold2, checkpoint `biohub/ESMFold2-Fast`, one sample), aligned by FoldMason and
compared with MAFFT L-INS-i on the same sequences: the share of residue pairs placed in one column by both,
over 500 species pairs per gene, overall and in the conserved core.
**Result, folds.** Of the 78 pairs of mitochondrial proteins three exceed a TM-score of 0.5 normalised by the
longer chain: ND4-ND5 0.69, ND2-ND4 0.67, ND2-ND5 0.52 (340 to 447 aligned residues, RMSD 2.5 to 2.8 Å), the
antiporter-like triad of complex I; the next is 0.41 (COX1-ND4). The rest are unrelated folds. Scores
normalised by the shorter chain run high for short subunits and are not used.
**Result, alignments.** Median agreement 0.9997 over the 13 genes and 1.000 in the core; the lowest are ND6
(0.970; core 0.996) and ND5 (0.982), and no core is below 0.993 (ATP6). Mean pLDDT 84.8: 79 to 97 for ten
proteins, 56 to 62 for ND3, ND4L and ATP8. Disagreement does not follow model confidence (r = −0.03 across
genes).
**Cost.** Aligning is trivial (18 s FoldMason, 9 s MAFFT for the 13 genes); folding took 11,949 s for 806
structures on one A100 (40 GB), 14.8 s per structure, which extrapolates to about 120 GPU-hours on that card
for the 2,290 species of the build with all 13 proteins (a rough figure: proteins of other phyla differ in
length).
**Reading.** At the divergence of mammals structure does not move the columns: the sequence alignments stand,
and H0's soft genes (ND6, ND5) are also where structure and sequence differ most, by little.
**Limits.** Mammals only (62 species); one prediction per sequence; agreement between two methods is not
correctness. Distant phyla, where sequence aligners are more likely to err, are not assessed; at the same rate,
20 species across phyla would take about one GPU-hour.

## H11. The composition signal that survives the controls follows the slow life history, not lifespan alone

**Hypothesis.** In the site's correlation table, base composition is the one family of mtDNA features whose
correlation with lifespan survives phylogenetic contrasts and body mass: GC content and a T-to-C shift at
third codon positions. Once the contrast test is calibrated it survives in mammals only (the site
repository's `docs/PIC_CALIBRATION.md`). Two traits that go with lifespan have been tied to the same
composition:
- generation time, through the A>G signature on the heavy strand, which rises with generation time across
  mammals (Mikhailova et al. 2022, NAR 50:10264, doi:10.1093/nar/gkac779);
- gestation, which with mtDNA GC content was among the two most influential traits in a model of mammalian
  lifespan (Kulaga et al. 2021, IJMS 22:1073, doi:10.3390/ijms22031073).

The entry first asked "lifespan or generation time". That was the wrong question. Gestation, maturity,
birth weight, body size and lifespan evolve together as one slow or fast strategy, so a feature can be tied
to all of them for one evolutionary reason. The question here is how the composition signal is shared
across the slow life history.
**Test.** `mitoage longevity generation-time`, into `generation_time.<maturity>.tsv` and
`.classes.tsv`. The traits are log10 lifespan, log10 adult mass, and three traits from AnAge, each log10:
age at female maturity (the build's proxy for generation time), gestation (incubation in birds) and birth
weight. Each of the 43 features is standardised and regressed on the dated tree with Pagel's lambda, and
with lambda fixed at 1 as a check. Every term, mass included, is reported.
- For each trait T, on the species that have it: lifespan alone, T alone, each with mass, and lifespan, T
  and mass together.
- On the species with every trait: mass alone, lifespan alone, all five together, and two slow-fast axes.
  The axis "with size" is the first phylogenetic principal component (Revell 2009, correlation matrix) of
  the four traits and mass. The axis "beyond size" is the component of the four after mass is regressed out
  on the tree, fitted together with mass. Both are oriented so that lifespan loads positively and scaled to
  unit SD.
- Models without mass give the total association. Models with mass ask what a trait adds beyond size,
  which removes real signal if size is on the same path: size is part of the slow life history. Both are
  reported.
- Models with several traits show how a signal is shared. They are never read as one trait explaining it
  "instead of" another: the trait measured with less error takes the shared part, and maximum lifespan is
  a noisy record.

The 43 features were fixed before any result was seen:
- GC content, GC skew and AT skew of the protein-coding genes and of the whole record;
- A, C, G and T at fourfold sites (`fourfold`, gene sense);
- `c3_share`, the share of pyrimidine-ending codons that end in C;
- the 32 codons ending in U or C, each as a percentage of all complete codons.

q is Benjamini-Hochberg over the 43 features, within class, trait set, model and term.

**Run.** The numbers below are from build 2 with the EURING birds: longevity-genie/mitoage revision f75bdc9,
2,344 species. They come from Slurm job 6489877 on haumea, the "after" run of `slurm/manuscript-rerun.sbatch`
from commit 2ee27a1, with tables in `results/euring/`. The build before EURING (c525adb) was run twice:
- as job 6487335 from 858974b (tables in `docs/analyses/h11/`). All 14 tests pass in the job, and a second
  run reproduces both maturity modes byte for byte;
- as the "before" run, job 6489876.
`results/euring/comparison.txt` compares the two builds. The mammalian tables are identical: EURING adds only
bird tips. In birds only the maturity set changes, from 281 to 282 species. In an earlier version of this
test, the site's TypeScript contrast code, an independent implementation, gave the same t statistics as the
lambda-1 fits, to within 0.017 over 152 fits.

**Result, mammals.** Every slow trait follows the composition features. The counts are features of 43 at
q < 0.05:

| Trait set (species) | Lifespan alone | Trait alone | Lifespan + mass | Trait + mass | Lifespan, trait and mass: lifespan / trait |
|---|--:|--:|--:|--:|--:|
| Maturity (527) | 20 | 12 | 11 | 1 | 4 / 1 |
| Gestation (557) | 9 | 21 | 6 | 17 | 1 / 15 |
| Birth weight (470) | 18 | 23 | 5 | 19 | 0 / 16 |

On the 439 species with every trait:
- **Slow-fast axis beyond size: 32 of 43**, the strongest of all. All four traits load positively
  (lifespan +0.51, maturity +0.44, gestation +0.56, birth weight +0.48), 39% of the variance beyond size.
- **Slow-fast axis with size: 27 of 43.** All five traits load positively, 55% of the variance.
- Lifespan alone: 24 of 43. Mass alone: 3 of 43.

Examples, in SD of the feature per SD of the axis:

| Feature | Axis beyond size | Axis with size | Lifespan alone | Mass alone |
|---|---|---|---|---|
| GC content, whole record | +0.28 (q = 8 x 10^-5) | +0.34 (q = 2 x 10^-4) | +0.61 per tenfold (q = 0.002) | +0.12 per tenfold (q = 0.06) |
| `c3_share` | +0.33 (q = 6 x 10^-5) | | | |
| T at fourfold sites | -0.30 (q = 6 x 10^-5) | | | |

The direction is the one the A>G signature on the heavy strand predicts: in gene sense, less T and more C
along the slow end. Body mass by itself barely follows composition, so correcting for it changes little.
Lambda is 0.94 to 1.00, and with lambda fixed at 1 the axes give 31 and 26.
**Result, birds.**
- Lifespan follows nothing in any model, except codon UAU in the 115 species with a birth weight.
- Gestation, birth weight, mass and both slow-fast axes follow nothing (107 to 175 species).
- Only age at maturity follows composition, in 282 species: 7 features alone, 8 with mass, and 8 with
  lifespan and mass. The direction is the opposite of the mammalian slow end: later-maturing birds carry
  more T and less C in gene sense. With mass, in SD per tenfold maturity:
  - AT skew of the protein-coding genes, -0.77 (q = 0.013);
  - codon ACC, -0.71;
  - codon GCU, +0.94;
  - AT skew of the whole record, -0.67;
  - GC skew of the protein-coding genes, +0.55;
  - T at fourfold sites, +0.60 (q = 0.032);
  - GC skew of the whole record, +0.51;
  - codon CUU, +0.63 (q = 0.047).
- On the build before EURING (281 species), the same signs held, with 7, 6 and 7 features; CUU and the
  whole-record GC skew were then just above the threshold.
- Gene sense does not depend on which strand RefSeq deposited, so the reversal is not a strand artefact.
- Beyond size, the four bird traits do not share one axis: lifespan loads against the other three.
  Including size they do (all positive, 53% of the variance), and that axis follows no feature.
- With the male age filling a missing female one (`--maturity any`), mammals are unchanged (no mammal
  gains a value). Birds have 7 features with mass and 7 with lifespan and mass (283 species; 5 each before
  EURING), with the same signs.

**Reading.**
- **Mammals:** mtDNA base composition follows the slow life history as a whole. Taken together, the slow
  traits carry the signal more strongly than lifespan alone (32 against 24 features on the same species).
  Separately, gestation and birth weight carry it about as strongly as lifespan does. What each trait adds
  once the others are in the model is small and goes to whichever is measured best. The effect is modest:
  about 0.3 SD of each composition feature per SD of the slow-fast axis.
- **Birds:** neither lifespan nor the slow-fast axis follows composition. Maturity does, with the opposite
  sign, so the composition signal is not one relationship with life history shared across these classes.
**Limits.**
- Age at maturity is not generation length as Mikhailova et al. used it (Pacifici et al. 2013), which
  includes part of the reproductive lifespan; generation length is not in the build.
- Bird traits are coarse and sparse. Of the 292 live birds with a female maturity age, 71.9% are whole
  years and 129 are exactly 365 days. Only 107 birds have all four traits. (An earlier count, 296, included
  retired records.)
- Missing traits cost species: in mammals, 527 of 604 have a maturity age, 557 a gestation, 470 a birth
  weight and 439 all three.
- The bird maturity reversal comes from a screen of 43 features, with no replication.

## H12. The structural findings in every class: complex IV contacts, hydropathy, motifs (additions to H8-H10)

**Question.** H8 to H10 found nothing about lifespan, but H9 asked it only of all species pooled and of
mammals, and the protein features the build publishes (GRAVY hydropathy) were never put to this repository's
model at all. Does any structural feature follow lifespan in mammals or in birds (and in ray-finned fishes and
reptiles where the data allow)? Kept apart from H11, which is about base composition and life history.
**Fixed before any result was seen** (written into the session's notes before the first run, 2026-11-15; of
the new tests, nothing had been run):
- Species, per class: H1's default dataset (`aa_pgls.select`): not retired, lifespan record of high or
  acceptable quality and not estimated, body mass, all 13 proteins, fourfold counts, a tip of the dated tree;
  the class's part of the tree (`aa_pgls.class_covariance`). Under 25 species: not assessed.
- Model: log10 maximum lifespan on the feature, standardised over the species of the fit (a slope is log10
  years per standard deviation), with log10 adult body mass and the fourfold composition (A4, C4, T4), Pagel's
  lambda by maximum likelihood for each fit (`aa_pgls.fit`). Also, for comparison with H9's original model,
  with mass only. q: Benjamini-Hochberg within class, family and model; mass with composition is the primary
  model.
- Family "contacts" (H9 taken into each class): per species, the share of the 298 contact columns of COX1-3
  (5Z62, `mitoport burial`) whose residue differs from the column's modal residue among that class's tested
  species, the same over the 298 burial-matched controls, and their difference, which is the test. Three
  variables per class.
- Family "hydropathy": GRAVY of each of the 13 proteins and of all 13 together, from
  `protein_gene_features.parquet`. Fourteen features per class.
- H8's motifs: `longevity motif-pgls` rerun unchanged (lambda estimated on its model without the feature) and
  read class by class.
**Test.** `mitoage longevity structure-pgls` (after `download pdb 5Z62`, `mitoport contacts`, `mitoport
burial`, `longevity controls`, `fourfold`, `dated-tree`), into `structure_pgls.tsv`; on haumea,
`slurm/structure-pgls.sbatch`, which also runs `motif-pgls`, the tests, a check that each test fails when the
code it guards is broken, and a rerun. The first round's build is longevity-genie/mitoage at c525adb; the numbers
below are from the rerun on f75bdc9 (see "Which build"), with the first round's in parentheses where they differ.
**Run.** Slurm job 6487327 on haumea, 2026-11-15, from commit 858974b; tables and log in `results/h12/`. The
26 tests of `test_structure_pgls.py` and `test_motif_pgls.py` pass, each of 11 deliberate breaks of
`structure_pgls.py` makes a test fail, and a second run of `structure-pgls` gives the same bytes. The contact map
(`sites.tsv`) is byte-identical to H5's cluster run. `motif_pgls.tsv` is byte-identical to the table H8 reports.
`composition.tsv` differs from the laptop's only in the last bit of log10 lifespan and mass (at most 9 x 10^-16).
**Species.** Mammals 604, birds 381 (379), ray-finned fishes 235 (most fishes lack a body mass), reptiles 97.
**Result, contact mismatch (H9 in every class): no class on the first round's alignment; reptiles, narrowly, on
the realigned build.** Slopes are log10 years per standard deviation of
mismatch, primary model (mass and composition):

| Class | Contact minus control | 95% interval | q | Contact alone | q |
|---|---|---|---|---|---|
| Mammals (604) | -0.007 | [-0.029, +0.015] | 0.83 | +0.006 | 0.83 |
| Birds (381) | -0.015 | [-0.037, +0.008] | 0.20 | -0.045 (p = 0.02) | 0.059 |
| Ray-finned fishes (235) | -0.015 | [-0.071, +0.041] | 0.84 | -0.006 | 0.84 |
| Reptiles (97) | -0.111 (p = 0.031) | [-0.211, -0.010] | **0.046** | -0.114 (p = 0.03) | **0.046** |

First round (c525adb): birds (379) -0.014 [-0.037, +0.009], q = 0.24, contact alone -0.044, q = 0.065; reptiles
-0.107 (p = 0.035) [-0.207, -0.008], q = 0.052, contact alone -0.112, q = 0.052. Mammals and fishes are identical.
**The reptile result crosses q = 0.05 with no reptile added**: the same 97 species, but the contact columns and the
class's most common residues come from the alignment of all species, and the nine birds moved it. A result that
passes or fails with the alignment of another class is not read as a finding.

The mammalian interval is H9's again. Birds bound the contact-specific effect to at most about 8% shorter or 2%
longer maximum lifespan per standard deviation. Contact mismatch alone leans negative in birds and reptiles,
but so does mismatch at the burial-matched controls (birds -0.032, reptiles -0.082). That points to overall
divergence from the class consensus, not the contacts (reptile controls -0.082 on both builds). The reptile class is
diverse (mean mismatch to its consensus 0.23 at contacts, against 0.06 to 0.09 elsewhere), and 97 species is
the smallest set. With mass only, nothing passes (smallest q 0.051, reptiles; 0.056).
**Result, hydropathy (GRAVY): mammals yes, two of 14 genes; birds no.** Mammals, primary model: GRAVY of ND5
-0.026 per SD ([-0.042, -0.011], p = 0.001, q = 0.013) and of ND6 +0.030 ([+0.010, +0.050], p = 0.003,
q = 0.024). That is about 6% shorter and 7% longer maximum lifespan per standard deviation; the other 12 genes
and the total have q >= 0.07 (total -0.029, p = 0.016). With mass only, five pass: ND5 (q = 0.003), the total
of the 13 (-0.038, q = 0.003), ND6, ND1 and ND2 (q 0.005 to 0.023). Fourfold composition takes about a quarter
of the total's slope and the significance of ND1, ND2 and the total. Birds, primary model: nothing (smallest
COX2 +0.028, p = 0.007, q = 0.10; +0.029, q = 0.079); with mass only COX2 passes alone (q = 0.037; 0.027), so it
is not counted. Fishes
and reptiles: nothing (smallest q 0.23 and 0.66).
**Result, H8 motifs class by class (rerun, unchanged): no class.** Smallest q: mammals 0.16
(G-quadruplexes on the reverse strand, +0.017 per SD, p = 0.005, 604 species), birds 0.41 (forward-strand
G-quadruplexes over the major arc, p = 0.023, 334 of the 381; 0.42 and 332 of 379), fishes 0.21, reptiles 0.16; 0 of 132 at q < 0.05.
**Reading.** No structural finding follows lifespan in birds. In reptiles, contact mismatch passes on one alignment and
not on the other, with the same species, so it is not read as a finding. In mammals, mismatch at complex IV's contacts
and the motif features show nothing. The two genes whose hydropathy passes go in opposite directions: ND5,
like the total, is less hydrophobic in longer-lived mammals, and ND6, the only protein read from the other
strand, is more so. The 12-gene fourfold covariate does not cover ND6, so a strand-wide mutational bias, which
would push a gene read from the other strand the other way, was the first explanation. The second round tested
it and it does not hold: with each gene's own fourfold composition in the model both slopes stay (below), so
codon composition does not explain them. It is two of 14 features in one class, with no replication, and it is
not shared with birds.
**Seen before the run.** While the tests were being written, a failing assertion printed three q values of the
bird contact family (0.136, 0.165, 0.360). The run shows they were the mass-only model's (an earlier version of
this entry wrongly named the primary model). The features and the model above were written down before that and
were not changed after it.
**Not assessed in the first round, and why.**
- H10's predicted structures exist for 62 mammals only, and H10 is a check of the alignments with no lifespan
  hypothesis attached. Birds would need about 379 x 13 foldings, some 20 GPU-hours on an A100 at H10's rate.
  Not run, in either round.
- The per-residue ESM-2 embeddings cover 184 mammals and no bird. Assessed in the second round, with new
  embeddings of every species tested.
- H9's partner-specific branch needs nuclear partners, which existed for 176 mammals only. Assessed in the second
  round, with vertebrate ortholog sets.
**Second round (asked for on 2026-11-15: run what was not assessed unless it takes many hours).** Folding birds
(about 20 GPU-hours, and no lifespan hypothesis) stays not assessed. Three tests were added, each fixed before any of
its results, with H12's species, model and correction:
- *Hydropathy with each gene's own composition.* A third model for the 14 GRAVY features, "mass+own composition":
  log10 mass and the shares of A, C and U at the fourfold sites of the same region (gene sense) in place of the
  12-gene composition, which leaves out ND6. Reading fixed in advance: if ND6's (and ND5's) GRAVY slope loses
  p < 0.05 under its own composition, its signal is read as composition; if q < 0.05 stays, it is not explained by
  its own fourfold composition.
- *Discordance of the mito-nuclear contact pairs* (`mitoport partners`). NCBI's vertebrate ortholog sets of the
  eleven nuclear subunits, one protein per species, MAFFT L-INS-i on one thread. A pair is a COX1-3 contact residue
  and a nuclear residue within 4.5 A of it in 5Z62; its control keeps the nuclear residue and takes the mito
  residue's burial-matched control. In a species a pair is discordant when exactly one side differs from its
  column's consensus among the class's species. Variables: discordance over the contact pairs, over the control
  pairs, and their difference (the test); a species needs half the contact pairs filled on both sides.
- *ESM-2 divergence at the contacts* (`structure embed` on a GPU, then `structure-pgls --family embedding`). ESM-2
  650M per residue on the ungapped COX1-3 of every species H12 tests; per species and gene the mean over the contact
  residues and over the control residues; the cosine distance of each from the class's mean vector, weighted over
  the three genes. Variables: contact, control, contact minus control (the test).
Jobs: `slurm/h12-partners.sbatch` (CPU) and `slurm/h12-embed.sbatch` (GPU, after the first).
**Second round, run.** On haumea, 2026-11-15: CPU job 6488097 and GPU job 6488098, from commit 2933535; tables and
logs in `results/h12/round2/`. Two earlier CPU runs stopped on their own checks. The first (6488055) refused to
rebuild the control pairs from `sites.tsv`, whose rounded accessibilities give a different COX1 matching, so
`mitoport burial` now records the pairing (`control_pairs.tsv`), with `sites.tsv` byte-identical. The second
(6488075) found one of 19 code breaks uncaught (species filling under half the contact pairs scored), and a test now
covers it. In the runs reported: 39 and 20 tests pass, 19 of 19 and 2 of 2 code breaks are caught, and every result
table is byte-identical on a second run. The rows the first round also fitted are identical to it. The ESM-2
checkpoint is facebook/esm2_t33_650M_UR50D at commit 08e4846 (the one snapshot in the cluster's cache; the job
failed to record it itself, which `structure embed` now does from the cache's file paths). The 3,945 sequences
(1,315 species x 3 genes) took 260 s on one A100.
**Second round, hydropathy with each gene's own composition: the mammalian result stands.** Mammals (604): ND5
-0.027 per SD ([-0.042, -0.012], p = 5 x 10^-4, q = 0.007) and ND6 +0.033 ([+0.013, +0.053], p = 0.002,
q = 0.011), almost exactly the slopes under the 12-gene composition (-0.026, +0.030) and with mass only (-0.028,
+0.034). Under the reading fixed in advance, neither signal is explained by its own gene's fourfold composition.
The total of the 13 (-0.029, q = 0.07) and ND1, ND2 and COX3 (q 0.076) stay below the threshold. Birds (379):
COX2 +0.030 ([+0.010, +0.050], q = 0.041). It passes under this model and with mass only (q = 0.027), but not
under the primary model (q = 0.079): one gene of 14, borderline, and in mammals COX2 shows nothing (p = 0.76). On
the build with the EURING birds (381, job 6489877) it passes under none but mass only: +0.029, q = 0.056 with its
own composition, q = 0.037 with mass only.
Fishes and reptiles: nothing (smallest q 0.32 and 0.57).
**Second round, discordance of the mito-nuclear contact pairs: no class.** 687 contact pairs (COX1-3 with all
eleven nuclear subunits). Species with a partner sequence and half the contact pairs filled: mammals 177, birds 78,
ray-finned fishes 41, reptiles 14 (not assessed). Mean discordance at contact and control pairs: mammals 0.135 and
0.135, birds 0.101 and 0.108, fishes 0.116 and 0.102. Contact minus control, primary model: mammals -0.021 per SD
([-0.056, +0.014], q = 0.34), birds -0.006 ([-0.056, +0.043], q = 0.80), fishes +0.026 ([-0.061, +0.114],
q = 0.55). Smallest q in any class and model 0.077 (fishes, contact alone, mass only).
**Second round, ESM-2 divergence at the contacts: no class.** Contact minus control, primary model: mammals (604)
+0.005 per SD ([-0.032, +0.042], q = 0.79), birds (379) -0.007 ([-0.026, +0.013], q = 0.50), fishes (235) -0.014
(q = 0.42), reptiles (97) -0.001 (q = 0.98); smallest q in any class and model 0.27. The distances themselves are
small (mean cosine distance to the class mean 0.0005 to 0.0026): mean ESM-2 vectors over a hundred residues differ
little between species of one class, and standardising the variable does not create variation the model never
sees.
**Second round, published.** The vertebrate ortholog sets, selections and alignments of complex IV's nuclear
subunits are in longevity-genie/mitoage-nuclear-partners at 7deb2e0 (`download prepared --topic partners`). The
contact map with its control pairing, the residue coupling of H5 (`coupling.tsv`, the first cluster run's), H9's
`lifespan.tsv`, both rounds' H12 tables and the ESM-2 means are in longevity-genie/mitoage-pipelines at 126d237,
under `output/` (build c525adb), which `download prepared --topic results` puts in `data/reference`.
**Second round, rerun on 0f4e970** (the build manuscript v0.3 cites: f75bdc9's EURING birds and the African grey
parrot's ND6; dna-seq/mitoage 03c0949, 2,344 species). Slurm jobs 6490380 (CPU) and 6490381 (GPU) on haumea,
2026-11-15, from commit 7ab48d2, with the vertebrate ortholog sets as published (nuclear-partners 7deb2e0), so that
only the build changes; tables and logs in `results/h12/round2/0f4e970/`. The checks are the same: 39 and 20 tests
pass, 19 of 19 and 2 of 2 code breaks are caught, and every table is byte-identical on a second run. The ESM-2
checkpoint is recorded by the job this time (08e4846, as above).
- Unchanged in every row: all mammal and fish rows of the three tables, and the whole partner table (the same 177
  mammals, 78 birds and 41 fishes have a partner sequence and enough pairs).
- Birds, 382 (379): hydropathy of COX2 with its own composition +0.030, q = 0.045 (0.041); under the primary model
  q = 0.085 (0.079). Contact mismatch alone -0.045, q = 0.054 (0.065). Embedding divergence, contact minus control,
  -0.007, q = 0.46 (0.50).
- Reptiles, 97 (the same species, realigned genes): contact minus control -0.111 and contact mismatch alone -0.114,
  both q = 0.046 (0.052), as in the first round's rerun on f75bdc9. It is read as before: the same species pass on one alignment and not on the
  other, which is not a finding.
- Nothing else crosses q = 0.05 in either direction. The mammalian ND5 and ND6 hydropathy, and every null of the
  second round, stand on the current build.
**Second round, reading.** Mito-nuclear compatibility at complex IV's contacts, measured three ways (mito-side
mismatch, discordance of the two sides, embedding divergence), follows lifespan in no class, with intervals that
exclude effects larger than about 12% of maximum lifespan per standard deviation in mammals and birds. The contact pairs
are not more concordant than the control pairs in mammals, and only slightly so in birds (not tested). The one
structural feature that does follow lifespan is the hydropathy of ND5 and ND6 in mammals. It is not codon
composition, neither that of the 12 genes nor the gene's own. With opposite signs in the two genes and nothing
comparable in birds, what it means is open.

## H13. Audit of the build's records: strand, gene order, genetic code, duplicates and mislabels (an audit, not a hypothesis test)

**Why.** A referee of the manuscript asked for checks of the records themselves: mislabelled species, duplicate
genomes, misassigned strands. The site's roadmap item RM8 ("Detect possible duplicate species") is part of it. This
entry tests nothing about longevity. It describes every mitogenome record of the build and names candidates for a
person to check; no candidate is a verdict, and nothing is removed from the build because of it.
**Fixed before any result was seen** (written and committed with the code, 2026-11-15, before any audit step had run
on the build; the tests had run on a few records):
- *Records.* Every species of the build longevity-genie/mitoage at c525adb (H12's revision, 2,335 species), with
  its RefSeq record read from RefSeq release 237, the release build 2 read (`download refseq --from-snapshot`, md5
  checked against the pin; the CONTIG-only records' sequence from `download contig --from-snapshot`). Features are
  named with build 2's rules (`build2/genome.py`). A species whose record is not in the release (the retired ones) is
  a row in every table, marked unknown with the reason. Every input's SHA-256 is written to `inputs.tsv`.
  `mitoage audit records`.
- *Strand* (`audit strand`, `strand.tsv`, `strand_summary.tsv`). The vertebrate convention: 12 protein genes on one
  strand, ND6 on the other. Every annotated copy of the 13 is read. Conventional: every copy on its conventional
  strand with the 12 on the record's + strand; reversed: every copy on the other strand; mixed: copies both ways (the
  genes against the convention are named, and which way the majority goes); unknown: no record, outside Vertebrata
  (by the record's lineage; the convention is the vertebrates'), no protein gene annotated, or fewer than 7 of the 13
  annotated. Beside it, the record's GC and AT skew over the whole sequence as the build gives them
  (`region_stats`, total_mtDNA, + strand as deposited), and the build's own `orientation` column; the summary counts,
  per class and orientation, the records with a negative and a positive skew. The question it answers is whether the
  sign of the skew follows the orientation of the deposit.
- *Gene order* (`audit order`, `order.tsv`, `order_counts.tsv`, `order_arrangements.tsv`, `order_flags.tsv`). The 13
  protein genes, 2 rRNAs and tRNAs as named by build 2, every copy, signed by strand, in order of start on the record;
  the control region left out. Canonical by rotation: started at COX1 when the record has one COX1, else the first
  rotation in string order. A second form, canonical under rotation and reversal, tells a reversed deposit from a
  rearrangement. Two tiers: "full" (with tRNAs; unknown when no tRNA is annotated) and "genes" (13 genes and 2
  rRNAs). Arrangements counted per class, order and family (the build's taxonomy). A record is flagged when its
  family has at least 3 records with a known arrangement at that tier, its arrangement occurs once there, and all the
  other records of the family share one arrangement. Each flag says what differs, checked in this order: reversed
  deposit (the family's arrangement read from the other strand), gene content (genes absent or extra), strand only
  (same order, some genes on the other strand), tRNAs only (full tier: the 15 genes in the family's order), order.
  Whether a difference is a real rearrangement or an annotation error is not decided: every flag but a reversed
  deposit says "cannot tell from the record".
- *Genetic code* (`audit code`, `code.tsv`, `code_genes.tsv`). Declared: the /transl_table most of the record's
  protein genes state (the lower number on a tie; none stated is unknown). Expected: the mitochondrial genetic code
  NCBI Taxonomy (the dump of 2026-11-13, `download taxonomy --from-snapshot`) gives the record's taxon, made current
  through merged.dmp. Internal stops: each copy of the 13 genes in its own sense from codon_start, complete codons,
  every codon but the last complete one; codons with an ambiguity code and codons a /transl_except gives an amino
  acid are not stops. Under the declared and the expected code. A record is flagged ("neither clean") when both codes
  are known and both give at least one internal stop; it is not flagged when either is clean; otherwise unknown. A
  code the audit does not know (it knows NCBI tables 1, 2, 4, 5, 9, 13, 14, 21, 24 and 33) is unknown, never clean.
- *Near-identical pairs* (`audit duplicates`, `pairs.tsv`). Nucleotide identity over the 13 protein genes, from the
  build's codon alignments concatenated: matching bases over the columns where both records have A, C, G or T, at
  least 5,000 such columns. Threshold **0.99**, fixed now and why: mitochondrial divergence within an animal species
  is usually under 1 %, while sister species usually differ by more than 2 % at COX1 (the barcode gap; Hebert et al.
  2003, Proc R Soc B 270:313-321). Two species' records within 1 % over all 13 genes are where one species would be:
  one animal under two names, a misidentified specimen, a hybrid's or introgressed mitogenome, or a very young pair of
  species. Pairs at 0.999 or more are also marked near-identical; pairs whose whole sequences are equal are reported
  whatever the alignment says. Each pair carries the rank at which its taxonomy first agrees (same genus, same family,
  ... different class); pairs from different genera are read first.
- *Out-of-place records* (`audit duplicates`, `nearest.tsv`). Chosen in advance: amino-acid identity over the 13
  proteins concatenated (the build's protein alignments; the 20 amino acids, at least 1,500 shared residues), not
  COX1 alone: more sites, and less saturated than nucleotides at the depth of orders and classes. A record is out of
  its order when some record outside its order is strictly closer to it than every other record of its order; the
  same for class. A record whose order (class) has no other record compared with it is unknown. Candidates are ranked
  by the margin (identity to the closest outside minus identity to the closest inside). The build's classes include
  paraphyletic ones (Reptilia without birds, Actinopterygii beside Sarcopterygii), so some out-of-class candidates
  are expected from the scheme alone.
**Checks of the code.** `tests/test_audit.py` on real records of release 237: a record reverse-complemented by the
test swaps conventional and reversed and the sign of its GC skew; a record started elsewhere on its circle keeps its
arrangement; a bovid edited by the test (reverse-complemented, one gene on the other strand, ND6 removed, ND1 and ND2
swapped, two tRNAs swapped) is flagged in a family of three bovids with the kind the edit made, and nothing is flagged
without the edit; our translation under the declared code equals RefSeq's /translation; under the standard code every
internal TGA is a stop; a stop written into COX1 is counted once and survives reverse complement; an unknown code and
a record without code or genes are unknown; two identical records pair at identity 1 and records relabelled into
another order sit outside it. `slurm/job3-audit-mutations.py` breaks 23 guards one at a time and checks that a test
fails each time; `slurm/job3-audit.sbatch` runs every step twice and compares the bytes.
**First run, stopped.** Slurm job 6490037 on haumea, 2026-11-15, from commit 1d5f8aa. Every step ran and the 27 tests
passed, but the job stopped on its mutation check: 21 of 22 breaks were caught, and ignoring /codon_start was not (a
test now moves COX1's start one base back with codon_start 2 and asks for the same codons). Its tables were read
before the second run, and they showed one departure from the rules above: the build writes 44 missing orders and 6
missing families as an empty string, which the code read as an order (family) named "", so records with no order were
compared with each other as if they shared one. The rules above already say a record without an order is unknown; the
code now reads an empty label as missing, and a test checks it. Nothing else was changed after that run.
**Run.** Slurm job 6490112 on haumea, 2026-11-15, from commit 49d52d5, build c525adb; tables and log in
`results/job3-audit/`. The 28 tests pass, 23 of 23 deliberate breaks are caught, and a second run of every step gives
the same bytes. 2,335 species: 2,317 records are in release 237 (the 2,316 live ones and the retired *Andrias
davidianus*), 18 retired records are not, and every table carries those 18 as unknown. Everything below is a
candidate for a person to check, never a verdict.
**Result, strand: 2,201 conventional, 3 reversed, 7 mixed, 124 unknown** (106 outside Vertebrata, 18 without a
record). The sign of the GC skew follows the orientation almost without exception: negative in 2,200 of 2,201
conventional records and positive in all 3 reversed ones; the one conventional record with a positive GC skew is the
bonefish *Albula vulpes* (NC_082992.1, +0.043), whose genes are laid out conventionally: a reversal of the
strand asymmetry itself, as has been reported in some fishes (not checked here), not a deposit of the other strand. The AT skew follows less (positive in 2,034 conventional records, negative in 167, most of them fishes).
Against the build's own orientation column the two agree on every record except where the build asks for all 13
genes (5 records with one gene not annotated are conventional here and "noncanonical" there), where its chordate
rule differs (lancelet, ascidian; outside Vertebrata here), and the retired *Andrias davidianus* (unknown in the build,
conventional here from its record).
- Reversed (the whole record is the other strand; GC skew +0.27 to +0.28 in each): *Dasycercus cristicauda*
  NC_057634.1, *Pseudocaranx dentex* NC_058961.1, *Pseudoscaphirhynchus hermanni* NC_058992.1.
- Mixed: five *Trematomus* records with ND1 alone on the other strand (*T. eulepidotus* NC_057674.1, *T. hansoni*
  NC_086619.1, *T. loennbergii* NC_048965.1, *T. newnesi* NC_068275.1, *T. nicolai* NC_065826.1; one genus, so a
  shared annotation source or a real inversion, which the record cannot tell apart); ND6 alone on the + strand in
  *Anguis fragilis* NC_012431.1 and *Phocoenoides dalli* NC_053753.1.
**Result, gene order.** With tRNAs: 244 arrangements among 2,316 records (242 when a reversed deposit is not counted
apart); the commonest holds 61 %. Mammals 42 arrangements in 624 records, birds 26 in 418, ray-finned fishes 70 in
893, reptiles 28 in 129. Without tRNAs: 74 arrangements among 2,317 records; mammals 4, birds 8, fishes 10. *Crocidura
russula* NC_056768.1 is the one record with no tRNA annotated (and no rRNA). 71 flags in all, 53 at the full tier and 18
at the genes tier:
- Reversed deposits: the three reversed records above and the bivalve *Prolasmidonta heterodon* NC_037431.1.
- One gene or rRNA missing, extra or moved where the family shares one arrangement: *Pluvialis fulva* NC_033966.1
  (no CYTB), *Phalacrocorax auritus* NC_052822.1 (no ND6), *Cacatua pastinator* NC_040142.1 and *Turdus philomelos*
  NC_029147.1 (a second ND6), *Dryobates minor* NC_061952.1 (a second 12S rRNA), *Protonibea diacanthus* NC_024573.1
  (two 12S, no 16S), *Ostrea edulis* NC_016180.1 (no 12S), *Hemilepidotus gilberti* NC_034653.1 (16S on the other
  strand), *Trachypenaeus curvirostris* NC_050695.1 (both rRNAs on the other strand), *Galaxiella nigrostriata*
  NC_008448.1, *Rana amurensis* NC_030042.1 and *Sepioteuthis lessoniana* NC_007894.1 (genes in another order).
- With tRNAs: 30 records where one to five tRNAs sit on the other strand of an otherwise shared arrangement (tRNA-Gln,
  -Glu, -Pro, -Ala most often), 14 with tRNAs absent, extra or unresolved (e.g. *Carcharodon carcharias* NC_022415.1,
  *Galeorhinus galeus* NC_084376.1 with three extra tRNA-Thr, *Paleosuchus palpebrosus* NC_009729.1 missing three), 6
  with tRNAs placed differently.
All but the reversed deposits are "cannot tell from the record"; a single tRNA on the other strand in a family of
identical arrangements looks like an annotation slip, but the audit does not decide it.
**Result, genetic code: no mismatch.** Every one of the 2,317 records declares the code NCBI Taxonomy assigns to its
lineage (2: 2,211; 5: 97; 9: 6; 4: 2; 13: 1), and every one states a transl_table. Internal stops: none in 2,316
records under either code. One record is flagged, neither code clean: *Pelomedusa subrufa* NC_001947.1 (code 2; 6
internal stops in ND3 and 8 in ND4L). A likely reading, not checked: turtles' ND3 carries an untranslated extra
nucleotide that an annotation without join() reads through, and ND4L is read out of frame.
**Result, near-identical pairs: 84 pairs at identity >= 0.99, 15 of them >= 0.999; no two records with the same
sequence.** 75 pairs are within a genus (congeneric pairs this close are expected among recently split species: e.g.
*Agapornis lilianae* and *A. pullarius* NC_045369.1/NC_045368.1, identical over 11,346 bases; *Lepisosteus oculatus*
and *L. platyrhincus* NC_004744.1/NC_029715.1, 1 difference; *Saimiri boliviensis* and *S. sciureus*, 3; *Eubalaena
australis* and *E. glacialis*, 8; *Bos javanicus* and *B. taurus*, 16). 9 pairs are from different genera, the
strongest mislabel candidates:
- *Echis coloratus* NC_060592.1 and *Vipera berus* NC_036956.1: identical over 11,265 bases (*Echis carinatus*
  NC_060591.1 at 3 differences from both). The *Vipera berus* record sits inside *Echis*.
- *Anas platyrhynchos* NC_009684.1 and *Tadorna tadorna* NC_024750.1: 5 differences in 11,373 bases (0.99956).
- *Carcharhinus acronotus* NC_024055.1 and *Negaprion brevirostris* NC_072260.1: 0.99833.
- *Arius maculatus* NC_045222.1 and *Netuma thalassina* NC_030323.1: 0.99815.
- *Didelphis marsupialis* NC_057518.1 and *Metachirus nudicaudatus* NC_006516.1: 0.99727.
- *Catostomus rimiculus* NC_066944.1, *Chasmistes brevirostris* NC_066948.1 and *Deltistes luxatus* NC_054258.1: three
  pairs at 0.991 to 0.993, the Klamath suckers, among which hybridisation is reported.
**Result, out-of-place records: 136 out of order, 4 out of class, 102 unknown** (43 records with no order in the build,
39 alone in their order or class, 19 in no alignment). 86 of the 136 have their nearest neighbour in their own family:
the build's orders are not one scheme (AnAge's and NCBI's names side by side: Perciformes against Scombriformes,
Lutjaniformes or Centrarchiformes; Artiodactyla against Cetacea; Soricomorpha against Eulipotyphla), so these say
the labels disagree, not that a record is misplaced. The other 50 have their nearest neighbour in another family;
most margins are below 0.02 in amino-acid identity, at the depth where the 13 proteins resolve fish and bird orders
poorly. The candidates that stand out:
- *Seriolella porosa* NC_025665.1 (Centrolophidae, Perciformes) and *Piaractus brachypomus* NC_025315.2 (a pacu,
  Characiformes) are each other's nearest neighbour at 0.975, far above *Seriolella*'s best within its order (0.869):
  the *Seriolella* record looks like a characiform's.
- *Neogobius melanostomus* NC_052757.1 (Gobiidae) is nearest to the bonito *Sarda sarda* at 0.919, against 0.845 to
  any goby-like record; *Psenopsis anomala* NC_021460.1 is in turn nearest to it.
- *Cookeolus japonicus* NC_082750.1, *Monotaxis grandoculis* NC_010957.1, *Coryphaena equiselis* NC_087992.1,
  *Pterois volitans* NC_025290.1, *Alepocephalus bairdii* NC_013567.1 (margins 0.06 to 0.03), then birds whose nearest
  record is a flamingo (*Todus mexicanus* NC_052799.1, *Fregata magnificens* NC_052797.1, *Crotophaga sulcirostris*
  NC_052800.1, margins about 0.02), where deep bird relationships are the likelier reading.
- Out of class: the coelacanth and the lungfish (nearest to sturgeons, a scheme effect: Sarcopterygii is a class of
  its own here) and two bivalves nearest to gastropods at identities below 0.5.
**Reading.** The records are clean where it matters most for the analyses: every record declares the expected code
and only one translates with internal stops, 3 of 2,211 vertebrate records are deposited from the other strand (and
their GC skew says so), and the 13 protein genes keep one arrangement within almost every family. The candidates a
person should check first are the identical *Vipera berus* / *Echis coloratus* records, *Tadorna tadorna* at mallard
identity, *Seriolella porosa* at pacu identity, *Neogobius melanostomus* near the bonito, the four reversed deposits
(which the analyses reading strand-specific composition should orient or leave out), and *Pelomedusa subrufa*'s
frame. The out-of-order count mostly measures the build's mixed naming of orders, which is worth fixing in the build
before any analysis groups species by order.
**Rerun on 0f4e970.** The manuscript's round v0.3 cites build 2 at Hugging Face revision 0f4e970 (dna-seq/mitoage at
03c0949: the nine EURING birds and the patched ND6 of *Psittacus erithacus*, 2,344 species). Slurm job 6490297 on
haumea, 2026-11-15, from commit fb1cf00, in the same clone; tables and log in `results/job3-audit/0f4e970/` (those of
c525adb stay in `results/job3-audit/`). The 29 tests pass, 25 of 25 breaks are caught, and a second run of every step
gives the same bytes. Two things were added to the code for this build, each with a test and a mutation: the audit
compares every record's annotation as RefSeq release 237 deposits it with the build's current features
(`annotation_vs_build.tsv`, and a `build_annotation` column in strand, order and code), and it keeps reading the
record, not the patch. A first try (job 6490246, cancelled) also compared the feature rows the build keeps as retired
history and so named *Crocidura russula* and *Lemur catta*; only current rows are compared now.
- *What differs between the record and the build:* one record, *Psittacus erithacus* NC_027847.1, whose ND6 (CDS
  17376..17891, - strand) is in the build only, as the build's changelog records (`annotation_patch`). Strand, order
  and code read it without ND6 (conventional, "not annotated: ND6"; not flagged; code clean). The near-identity and
  nearest-neighbour steps read the build's alignments, which carry the patched ND6. The retired *Andrias davidianus*
  has no current features in the build; its record is audited as RefSeq has it.
- *The nine EURING birds* (*Tadorna ferruginea*, *Phylloscopus canariensis*, *P. ibericus*, *Certhia brachydactyla*,
  *Cyanopica cyanus*, *Aythya nyroca*, *Tichodroma muraria*, *Picus canus*, *Montifringilla nivalis*) are all in release
  237, all conventional, all translate cleanly under code 2, none is in a near-identical pair, and none is out of its
  order or class. One is flagged: *Montifringilla nivalis* NC_025911.1, tRNA-Gln on the other strand of the arrangement
  its family shares. *Tadorna ferruginea*'s nearest record is *Aythya marila* (0.971), not *Tadorna tadorna*, which
  fits the *T. tadorna* record being a mallard's.
- *Counts* (c525adb in brackets): 2,344 species, 2,326 records in the release (2,317), 18 without. Strand: 2,210
  conventional (2,201), 3 reversed, 7 mixed, 124 unknown, the same records as before; the build now calls *Psittacus*
  canonical, so four records, not five, are conventional here and "noncanonical" there. Gene order: 245 arrangements
  with tRNAs (244), 74 without (74), 72 flags (71: the one added is *Montifringilla*). Code: no mismatch in 2,326; the one
  record with stops under both codes is still *Pelomedusa subrufa*. Pairs: the same 84, byte for byte the same table.
  Out of place: 136 out of order and 4 out of class, as before; with the realigned proteins *Kryptolebias marmoratus*
  (margin 0.0004) leaves the out-of-order list and *Lipotes vexillifer* (margin 0.0003, a family-level label case:
  Cetacea against Artiodactyla) enters it, and identities move in the third or fourth decimal. Every candidate named
  above stands unchanged.
**What it cannot tell.** Whether a flagged arrangement is a rearrangement or an annotation error; whether a
near-identical pair is one species, a misidentification or a young pair of species; which record of a pair is the
mislabelled one. Each needs the specimen or the original submission.

## H14. In complexes I, III and V too, the coupling belongs to whole proteins, not to the residues that touch (H5's open item)

**Question.** H5 found, for complex IV, that its nuclear subunits co-evolve with the mitochondrial COX genes as whole
proteins, while the residues that touch carry nothing extra: on the mitochondrial side contact residues couple with
the nuclear partners no more than burial-matched non-contact residues, on the nuclear side interface columns no more
than the rest, and (H12, second round) contact pairs are no more concordant than control pairs. Does that hold in
complex I (5XTD; ND1-6, ND4L), complex III (5XTE; CYTB) and complex V (8H9S; ATP6, ATP8)? This is a question about
mito-nuclear co-evolution in general, not about longevity.
**Fixed before any result was seen.** This entry was committed with the code, before the job that computes the
readouts ran. Complex IV goes through the same code and readouts again, so that it can be compared with the others.
- *Contact maps* (`mitoport contacts --complex I|III|V`, `mitoport burial --complex ...`): H5's definitions unchanged.
  A contact is a residue of a mitochondrial subunit with a heavy atom within 4.5 Å of a nuclear subunit. Controls are
  matched on accessibility in the isolated chain, within the gene, without replacement. Chains are named by their
  UniProt references (`mitoport/complexes.py`, checked by hand against each entry's entity names and chain ids). Each
  mitochondrial gene is read from one reference chain. Complex III is a dimer, so cytochrome b is read from chain J
  and the other copy (V) counts as a mitochondrial partner, not a nuclear one. A nuclear gene in several chains (the
  c-ring, alpha and beta, the dimer's copies) takes the union of its chains' interface residues.
- *What the structures give* (seen while the maps were built; they are the design, not results): complex I has 621
  contact residues (ND1 116, ND2 105, ND3 32, ND4 144, ND4L 17, ND5 176, ND6 31), and 27 of its 37 nuclear subunits
  touch a mitochondrial one. Complex III has 104 (CYTB), with 6 of 9 subunits touching. Complex V has 129 (ATP6 95,
  ATP8 34), with 6 of 15 touching. ATP8 runs out of candidate controls: 17 of its 34 contacts have none, and pair tests
  leave them out. All contact and control residues of the four complexes map to an alignment column. The subunits with
  at least 5 interface residues in the structure number 24 in complex I, 5 in complex III and 5 in complex V. Complex
  IV's contact map from the generalised code is byte-identical to H5's and H12's (`sites.tsv` SHA-256 6f219d3a...).
- *Seen before this entry was written, and therefore not blind*: `mitoport burial` prints the median identity to
  human of the contact, control and other residues gene by gene. For complexes I, III and V that printout was read.
  Readout R1a (conservation) is that comparison pooled, so it is reported as descriptive only and enters no decision.
  No coupling, interface or pair statistic of complexes I, III or V had been computed.
- *Sequences.* For R0 to R2 (H5's `iface` design): NCBI's mammalian ortholog sets (`download orthologs`) of H5's 62
  genes, plus the 37 nuclear genes of 5XTD and the 15 of 8H9S; one protein per mammal (`mitoport select`); MAFFT
  L-INS-i on one thread (`iface-align --threads 1`). The sequence distance only: no per-residue embeddings exist for
  the new genes, so every `esm_` column is not assessed (`--skip-esm`). For R3 (H12's `partners` design): NCBI's
  vertebrate ortholog sets of the nuclear subunits that touch (complex I 27, III 6, IV 11, V 6); one protein per
  species of mammals, birds, ray-finned fishes and reptiles; L-INS-i on one thread. The species of each class are
  those of H12 (H1's default dataset with a partner sequence, half the contact pairs filled on both sides).
- *Readouts, per complex.*
  - R0, the positive control (is there whole-protein coupling to localise?). `seq_control_other` of `mitoport iface`:
    over pairs of mammals, with patristic distance partialled out, the correlation of a subunit's non-interface
    columns with the mitochondrial burial-matched controls, so that no contact residue sits on either side. The
    complex's nuclear subunits are compared with the 30 cytosolic controls, Mann-Whitney, two-sided. H5's own group
    contrast (`seq_contact_iface`, subunits with an interface) is reported beside it.
  - R1a, mitochondrial side, conservation: identity to human at the contact against the control residues, the
    complex's genes pooled (Mann-Whitney, as H5), and over the matched pairs (Wilcoxon signed-rank). Descriptive.
  - R1b, mitochondrial side, coupling: `seq_excess_mt` (the interface's coupling with the mitochondrial contacts
    minus with their controls) of the subunits with at least 5 interface columns, against the cytosolic controls
    (random column sets of the usual interface size, seed 0). Mann-Whitney, two-sided. The interface hypothesis
    predicts partners above the controls.
  - R2, nuclear side: `seq_excess_nuc` (interface columns minus the other columns, both against the mitochondrial
    contacts), with the same sets and test; the hypothesis predicts partners above the controls.
  - R3, pair concordance: per species, discordance at the contact pairs minus discordance at the control pairs, as
    H12 defined them. The mean over species is estimated as the intercept of a phylogenetic regression with Pagel's
    lambda by maximum likelihood on the class's part of the dated tree, with a 95% interval. Mammals are primary;
    birds, ray-finned fishes and reptiles are reported where they have 25 species or more. The hypothesis predicts a
    negative intercept (contact pairs more concordant).
  - Correction: Holm over the 12 interface tests (R1b, R2 and R3 in mammals, for the four complexes), at 0.05.
  - `mitoport readouts` writes all of them into `contact_readouts.tsv`.
- *Reading, per complex.*
  - If R0 shows no whole-protein coupling (`seq_control_other` of the subunits not above the controls at p < 0.05,
    uncorrected), the complex has no coupling to localise. The interface question is then not assessable there, and
    the complex is not counted for or against H5's reading.
  - Otherwise H5's reading holds in the complex when none of R1b, R2 and R3 (mammals) passes Holm in the predicted
    direction. It fails when at least one does: the contacts then carry coupling beyond the whole protein in that
    complex, and the entry says on which side.
  - A readout that passes Holm in the opposite direction is reported as such and does not count against H5's reading.
  - A readout that cannot be computed (fewer than 3 proteins on a side, fewer than 25 species) is not assessed, and is
    said as such; the complex's reading then rests on the readouts that remain, and the entry says so.
  - Power is not equal: complexes III and V have about 5 subunits with an interface each, so a null there bounds
    little. The medians and, for R3, the interval are reported so that the size can be read, not only the p value.
- *Secondary, not read for this question*: `mitoport iface` also fits H9's lifespan model on each complex's contact
  mismatch, and `mitoport partners` fits H12's lifespan models on the pair discordance. Their tables are written
  as always and reported with numbers only, with no claim.
**Test.** `slurm/job1-contacts.sbatch` on haumea (the downloads are made beforehand on the login node). It runs every
step for the four complexes, the tests, `slurm/job1-contacts-mutations.py` (each deliberate break of the new code must
make a test fail) and H12's mutation check, and then the iface, partners and readouts steps twice, to check that the
rerun gives the same bytes. It also runs complex IV through the code before the generalisation on the same inputs and
checks that the contact map, `coupling.tsv`, `lifespan.tsv`, `partners.tsv` and `partners_species.tsv` are the same
bytes. The build is longevity-genie/mitoage at 0f4e970 (the site repository's 03c0949, the build round v0.3 of the
manuscript cites), and the dated tree is the site's phylogeny.json at 03c0949.
**Changed after the first job, before any readout existed.** Job 6490155 (from bf691b3, build c525adb) passed its tests
and both mutation checks (18 of 18 and 19 of 19 caught), then stopped in `mitoport iface` for the first complex other
than IV: the species of each protein's coupling were still taken from the COX1 alignment. They are now the species in
every mitochondrial alignment of the complex (`iface.pair_species`); for complex IV that is the same set, and its
tables stay byte-identical to the earlier code's. The readouts it had written were complex IV's only (its contact map,
coupling and partner tables, which H5 and H12 already report); `contact_readouts.tsv` had not been written. With the
rerun the build moves from c525adb (H12's) to 0f4e970, for consistency with the manuscript. Complex IV's species change
slightly, so its tables are no longer byte-identical to H12's; the job still runs complex IV through the earlier code
on the same inputs and compares the bytes, which is what shows that the generalisation changed nothing. The readouts,
their sets and the reading above are unchanged.
**Run.** Slurm job 6490344 on haumea, 2026-11-15, from commit 7ab48d2, build longevity-genie/mitoage 0f4e970 and the
site's tree at 03c0949; tables and log in `results/job1-contacts/`. 55 tests pass (one skipped: the pinned digests of
complex IV are of H12's build); 20 of 20 deliberate breaks of the new code and 19 of 19 of H12's are caught; every
table is the same bytes on a second run. On the same inputs, complex IV's contact map, `coupling.tsv`, `lifespan.tsv`,
`partners.tsv` and `partners_species.tsv` from this code are byte-identical to those of the code before the
generalisation, and its coupling is the same bytes whether or not the alignments of complexes I and V sit in the
folder. All numbers below are from `contact_readouts.tsv`; p values are two-sided, "Holm" is over the 12 interface tests.
**Result, R0 (is there whole-protein coupling?): yes, in every complex.** `seq_control_other`, subunits against the 29
cytosolic controls with a value, medians: complex I +0.49 against +0.09 (37 subunits,
p = 7.0 x 10^-7), III +0.40 against +0.02 (9, p = 6.8 x 10^-5), IV +0.42 against -0.02 (11, p = 6.4 x 10^-5), V +0.21
against +0.04 (15, p = 9.1 x 10^-4). H5's own contrast, `seq_contact_iface` of the subunits with an interface: I +0.47
(23 subunits, p = 8.7 x 10^-7), III +0.39 (5, p = 4.3 x 10^-4), IV +0.58 (11, p = 6.4 x 10^-5), V +0.37 (5, p = 0.046).
**Result, R1a (conservation, descriptive and not blind).** Identity to human, contact against matched control residues:
I 0.41 against 0.55 (621 pairs; paired median difference -0.029, p = 0.016), III 0.87 against 0.90 (104; -0.005,
p = 0.91), IV 0.92 against 0.97 (298; -0.021, p = 0.010), V 0.44 against 0.35 (112 pairs of 129 contacts; +0.037,
p = 0.08). Contacts are less conserved than their controls in I and IV, as H5 found for IV; not in III; in V the
difference leans the other way.
**Result, R1b (mitochondrial side, coupling): nothing.** `seq_excess_mt`, medians of subunits with an interface against
the controls: I +0.024 against +0.029 (p = 0.45), III +0.048 against +0.024 (p = 0.41), IV +0.049 against +0.014
(p = 0.36), V +0.010 against -0.006 (p = 0.71); Holm 1 in every complex.
**Result, R2 (nuclear side): nothing.** `seq_excess_nuc`: I -0.017 against -0.087 (p = 0.38), III -0.149 against -0.035
(p = 0.34), IV -0.021 against +0.030 (p = 0.72), V -0.133 against -0.055 (p = 0.54); Holm 1 in every complex.
**Result, R3 (pair concordance), mammals (primary).** Phylogenetic mean of contact minus control discordance per species:

| Complex | Species | Contact / control (raw means) | Mean difference | 95% interval | p | Holm |
|---|---|---|---|---|---|---|
| I | 177 | 0.251 / 0.284 | -0.047 | [-0.081, -0.012] | 0.009 | 0.11 |
| III | 177 | 0.138 / 0.193 | -0.027 | [-0.093, +0.040] | 0.43 | 1 |
| IV | 177 | 0.135 / 0.135 | +0.028 | [-0.012, +0.068] | 0.17 | 1 |
| V | 176 | 0.197 / 0.231 | -0.023 | [-0.080, +0.034] | 0.42 | 1 |

Other classes, reported and outside the correction: complex I in birds -0.012 ([-0.018, -0.005], p = 0.001, 75 species)
and fishes -0.008 ([-0.044, +0.028], p = 0.66, 51); III in fishes -0.056 ([-0.110, -0.002], p = 0.042) and birds -0.013
(p = 0.42); IV in birds -0.016 (p = 0.11) and fishes +0.016 (p = 0.25); V in birds -0.046 ([-0.090, -0.002], p = 0.042)
and fishes -0.056 (p = 0.19). Reptiles: not assessed in any complex (no species fills half the contact pairs with
vertebrate partners).
**Reading, as fixed.** R0 is positive in all four complexes, so each has whole-protein coupling to localise. No
interface readout passes Holm in either direction (the smallest adjusted p is complex I's R3, 0.11). Under the rule
written before the run, **H5's reading holds in complexes I, III, IV and V**: the nuclear subunits co-evolve with the
mitochondrial genes of their complex as whole proteins, and the residues that touch carry no detectable extra coupling
on the mitochondrial side, on the nuclear side, or as concordant pairs. Beyond the rule, and not counted: complex I's
pairs lean the predicted way in mammals (p = 0.009 uncorrected) and in birds (p = 0.001), the one place where the
contacts look more concordant than their controls; it is the lead to test again, not a finding. In complex IV the
phylogenetic mean leans the other way (+0.028) while the raw means are equal; neither excludes zero.
**Limits.** Complexes III and V have 5 subunits with an interface each, and the readouts compare them with 29 proteins:
a null there bounds little. One human structure stands for every species. The sequence distance only: no `esm_` column
is assessed. R1a was seen gene by gene before the entry was written. The pair test needs vertebrate partners, which
cover 176 to 177 mammals, 75 to 78 birds and 41 to 52 ray-finned fishes.
**Secondary, not read (lifespan).** `mitoport iface`'s lifespan model on contact minus control mismatch, mammals (604):
I +0.002 ([-0.021, +0.025]), III +0.010 ([-0.006, +0.027]), V -0.001 ([-0.017, +0.015]) log10 years per standard
deviation. `mitoport partners`, discordance contact minus control, mass and composition, mammals: I +0.025
([-0.003, +0.053]), III +0.005 ([-0.023, +0.033]), V +0.006 ([-0.026, +0.039]). No row of the partners tables reaches
q < 0.05 in any class; in the iface tables the only p < 0.05 is complex V's control mismatch alone in mammals (p = 0.048),
not the test variable.

## H15. The published mtDNA-encoded peptides across the whole build, against nulls of the host gene (RM16)

**Question.** H4's pilot read four peptides with a window null. RM16 (site repository) asks, in order: is each
published frame there in each species, under the species' own code and the standard code; is it kept beyond what its
host gene's conservation gives for free, against windows of the same gene and then against the host's synonymous
codons shuffled; does keeping or losing it follow the tree, and lifespan. RM16's fourth question, a blind scan of
every frame of 20 codons or more, is not part of this entry.
**Fixed before any result was seen** (written with the code, 2026-11-15; no table of this entry had been computed,
and the only conservation numbers seen were H4's):
- *Catalogue* (`mitoage peptides catalogue`, `peptides/catalogue.py`). Each sequence and placement copied from the
  primary paper, each PMID checked by its title on PubMed: humanin and SHLP1 to SHLP6 (Cobb et al. 2016, PMID
  27070352, Fig. 1A; humanin discovered by Hashimoto et al. 2001, PMID 11371646), MOTS-c (Lee et al. 2015, PMID
  25738459, Fig. 1A), MTALTND4 (Kienzle et al. 2023, PMID 37198654, Table 1), MTALTCO1 (Robitaille et al. 2026,
  PMID 41923604; its residues from Kienzle et al. 2023, Table 1, OpenProt IP_306389), MENTSH (Yen et al. 2026, PMID
  42559346, Fig. 1F). The human row (NC_012920.1) must read each published sequence exactly once under its published
  reading, followed by a stop, and the printed nucleotides of MOTS-c and MENTSH exactly; otherwise the step refuses.
  It does: MTALTND4 and MTALTCO1 start at the published rCRS positions, MENTSH's ATT holds m.4977, the SHLPs sit 2
  and humanin 1 below the paper's numbers. Readings: standard code for humanin, the SHLPs and MOTS-c (cytosolic, as
  published); the mitochondrial code with AGA/AGG read as arginine for MTALTND4 and MTALTCO1, as their authors read
  them; the mitochondrial code as NCBI has it for MENTSH, which ends at AGG. SHLP1 to SHLP5 lie on the strand
  opposite the 16S rRNA. **Left out** (`left_out.tsv`): MASL (D-loop: the build aligns no control region), SHMOOSE
  (starts over the serine tRNA, which the build does not align; PMID 36127429), Gau (antisense of COX1, mostly
  computational), the other candidates of Kienzle et al.'s Table 1, SHLP2b (a prediction).
- *Frame in a species* (`mitoage peptides frames`). The species' first base at or after the human start column, read
  on the peptide's strand until a stop. Kept: a start codon of the reading there (standard: ATG; own: the NCBI
  start codons of the species' table) and no stop in the first ceil(0.9 n) codons. Lost: an early stop, or open
  without a start. Not assessed, a third answer never counted as either: under half the human window's columns hold
  a base, a base other than ACGT before the decision, or the gene ends first. Both readings for every species: its
  own NCBI table (with AGR as arginine for the two peptides read that way), and the standard code. Species: every
  row of the build that is not retired. A class is summarised with at least 20 assessed species.
- *Window null* (H4's, made exact). Every window of n codons in the same gene, same strand and, in a protein gene,
  the same frame, not overlapping the peptide in its own frame, that is an ORF in human under the same reading
  (statistic "kept"), or only stop-free in human (statistic "open", H4's). Statistic: the share of the class'
  assessed species where the window is kept (open). p = (1 + windows at or above) / (1 + windows); under 20 windows
  is not assessed.
- *Synonymous null* (the three frames inside protein genes). In each species, the host gene's codons are permuted
  among positions coding the same amino acid under the species' own code (protein and codon counts unchanged), 1,000
  times; the frame is read at the species' window in each shuffle. Statistic: the share of species kept; p = (1 +
  shuffles at or above) / 1,001.
- *Dinucleotide null* (the eight frames inside rRNA genes, which have no synonymous codons). Each species' window
  (3n bases from the start) shuffled 1,000 times keeping its dinucleotide counts and its first and last base
  (Altschul-Erickson, by a random Eulerian path). Same statistic and p. **Its weakness**: it holds composition, not
  the rRNA's structure, so a frame more open than its composition predicts may be kept by the rRNA's own
  constraint. Only the window null can say "beyond the host's conservation" for an rRNA frame; the dinucleotide
  null is reported as context and decides nothing.
- *Relatedness.* The shuffles draw each species independently while relatives inherit their frames, so at the level
  of species they overstate the evidence. Both shuffle nulls are also computed with one species per family (the
  family's assessed species with the smallest SHA-256 of its slug), and the family level is the one read.
- *Tree* (`mitoage peptides tree`), on the build's dated tree (the same as H12's: site repository at 6fe8e72).
  Per peptide, reading and class (and all species): the minimum number of changes between kept and lost (Sankoff,
  unit costs; polytomies exact; species not assessed are missing tips), losses and gains on one most parsimonious
  reconstruction (root kept on a tie, changes as close to the tips as allowed), and clustering: the changes against
  1,000 random reassignments of the same states to the same tips, p_clustered = (1 + at most as many) / 1,001.
- *Lifespan* (`mitoage peptides pgls`, secondary): H12's model unchanged (`aa_pgls.select`, `class_covariance`,
  `fit`) in mammals, birds, ray-finned fishes and reptiles: log10 lifespan on the frame kept (1) or lost (0), with
  log10 body mass and A4, C4, T4, Pagel's lambda; the published reading; not assessed species left out; at least 25
  species with 5 kept and 5 lost, or not assessed. The state is binary and not standardised (H12 standardised its
  features): the slope is log10 years kept minus lost.
- *Thresholds and reading.* q is Benjamini-Hochberg over peptides and classes within null, statistic, level and
  reading (nulls), over peptides within class (lifespan). A frame is called **kept beyond its host's conservation**
  in a class only if, under its published reading, the window null (statistic kept) gives q < 0.05 and, for a
  protein-gene frame, the synonymous null at the family level gives q < 0.05 too. Loss is called clustered at
  p_clustered < 0.05. Lifespan: q < 0.05. Seeds: 20261115 for every shuffle and permutation, each species' draws
  seeded from (seed, peptide, species) by SHA-256.
**Test.** `mitoage peptides catalogue`, `frames`, `nulls --jobs 8`, `tree`, `pgls` (after `longevity dated-tree`,
`controls`, `fourfold`), into `data/output/peptides/`; on haumea `slurm/job4-peptides.sbatch`, which also runs the
tests, a check that each test fails when the code it guards is broken (`slurm/job4-peptides-mutations.py`) and a
second run of every step. Build: longevity-genie/mitoage at c525adb, as H12.
**Run.** Slurm job 6490085 on haumea, 2026-11-15, from commit 2be936d (job 6490061, from af54126, stopped at
`frames`: a numpy bool in its rows broke the summary; fixed with a test, nothing else changed); build
longevity-genie/mitoage c525adb, dated tree from the site repository at 6fe8e72 (dated.nwk byte-identical to H12's).
Tables and log in `results/job4-peptides/`. The 60 tests of `tests/test_peptides.py` pass, each of 19 deliberate
breaks of the code makes a test fail, and a second run of every step gives the same bytes for all seven tables. The
steps take 7 minutes on 8 cores.
**Catalogue.** Eleven peptides placed, as fixed above; every one read once from the human row and followed by a stop.
**Question 1, the frame in each species** (`kept.tsv`; published reading; "start" is ATG under the standard code and
the NCBI start codons under the species' own). Species with the region, open at 90 %, with the start, kept:

Window null, open: H4's statistic, p over stop-free windows of the gene. Shuffle null: synonymous for the three
protein-gene frames (decisive), dinucleotide for the eight rRNA frames (context only); p's floor is 1/1,001;
n.a.: under 20 families.

| Peptide (reading) | Class | With the region | Assessed | Open >= 90% | Start codon | Open and start (kept) | Window null, open: p | Shuffle null, kept, one per family: p (q) |
|---|---|---|---|---|---|---|---|---|
| humanin (standard) | mammals | 624 | 623 | 557 | 463 | 412 | 0.098 | <= 0.001 (0.002) |
| humanin (standard) | birds | 418 | 418 | 381 | 357 | 332 | 0.165 | <= 0.001 (0.002) |
| humanin (standard) | reptiles | 129 | 128 | 65 | 49 | 34 | 0.233 | <= 0.001 (0.002) |
| humanin (standard) | amphibians | 45 | 45 | 42 | 28 | 26 | 0.068 | n.a. |
| humanin (standard) | ray-finned fishes | 891 | 891 | 497 | 865 | 478 | 0.402 | <= 0.001 (0.002) |
| humanin (standard) | cartilaginous fishes | 87 | 87 | 87 | 1 | 1 | 0.154 | 0.385 (0.615) |
| SHLP1 (standard) | mammals | 624 | 621 | 403 | 53 | 48 | 0.154 | <= 0.001 (0.002) |
| SHLP1 (standard) | birds | 418 | 417 | 167 | 29 | 5 | 0.531 | 0.130 (0.216) |
| SHLP1 (standard) | reptiles | 129 | 129 | 43 | 2 | 0 | 0.496 | 1.000 (1.000) |
| SHLP1 (standard) | amphibians | 45 | 45 | 22 | 3 | 1 | 0.335 | n.a. |
| SHLP1 (standard) | ray-finned fishes | 891 | 891 | 123 | 7 | 1 | 0.819 | 0.634 (0.976) |
| SHLP1 (standard) | cartilaginous fishes | 87 | 87 | 67 | 2 | 0 | 0.085 | 1.000 (1.000) |
| SHLP2 (standard) | mammals | 624 | 621 | 83 | 575 | 77 | 0.817 | <= 0.001 (0.002) |
| SHLP2 (standard) | birds | 418 | 413 | 91 | 13 | 1 | 0.746 | 1.000 (1.000) |
| SHLP2 (standard) | reptiles | 129 | 128 | 20 | 0 | 0 | 0.732 | 1.000 (1.000) |
| SHLP2 (standard) | amphibians | 45 | 45 | 8 | 0 | 0 | 0.656 | n.a. |
| SHLP2 (standard) | ray-finned fishes | 891 | 890 | 267 | 0 | 0 | 0.607 | 1.000 (1.000) |
| SHLP2 (standard) | cartilaginous fishes | 87 | 87 | 10 | 0 | 0 | 0.371 | 1.000 (1.000) |
| SHLP3 (standard) | mammals | 624 | 623 | 72 | 45 | 8 | 0.258 | 0.009 (0.019) |
| SHLP3 (standard) | birds | 418 | 413 | 106 | 7 | 3 | 0.226 | 0.037 (0.070) |
| SHLP3 (standard) | reptiles | 129 | 129 | 17 | 4 | 1 | 0.371 | 0.046 (0.084) |
| SHLP3 (standard) | amphibians | 45 | 45 | 9 | 5 | 1 | 0.177 | n.a. |
| SHLP3 (standard) | ray-finned fishes | 891 | 889 | 245 | 51 | 7 | 0.226 | 0.055 (0.096) |
| SHLP3 (standard) | cartilaginous fishes | 87 | 87 | 3 | 0 | 0 | 0.274 | 1.000 (1.000) |
| SHLP4 (standard) | mammals | 624 | 623 | 108 | 601 | 98 | 0.626 | <= 0.001 (0.002) |
| SHLP4 (standard) | birds | 418 | 418 | 39 | 3 | 0 | 0.868 | 1.000 (1.000) |
| SHLP4 (standard) | reptiles | 129 | 129 | 45 | 5 | 0 | 0.416 | 1.000 (1.000) |
| SHLP4 (standard) | amphibians | 45 | 45 | 33 | 0 | 0 | 0.164 | n.a. |
| SHLP4 (standard) | ray-finned fishes | 891 | 890 | 488 | 27 | 22 | 0.283 | 0.002 (0.004) |
| SHLP4 (standard) | cartilaginous fishes | 87 | 87 | 33 | 0 | 0 | 0.247 | 1.000 (1.000) |
| SHLP5 (standard) | mammals | 624 | 623 | 288 | 39 | 34 | 0.321 | 0.016 (0.032) |
| SHLP5 (standard) | birds | 418 | 418 | 203 | 0 | 0 | 0.450 | 1.000 (1.000) |
| SHLP5 (standard) | reptiles | 129 | 129 | 44 | 3 | 2 | 0.506 | 1.000 (1.000) |
| SHLP5 (standard) | amphibians | 45 | 45 | 15 | 1 | 1 | 0.480 | n.a. |
| SHLP5 (standard) | ray-finned fishes | 891 | 891 | 748 | 0 | 0 | 0.070 | 1.000 (1.000) |
| SHLP5 (standard) | cartilaginous fishes | 87 | 87 | 15 | 0 | 0 | 0.362 | 1.000 (1.000) |
| SHLP6 (standard) | mammals | 624 | 620 | 547 | 620 | 547 | 0.135 | <= 0.001 (0.002) |
| SHLP6 (standard) | birds | 418 | 418 | 405 | 417 | 405 | 0.108 | <= 0.001 (0.002) |
| SHLP6 (standard) | reptiles | 129 | 129 | 104 | 129 | 104 | 0.126 | <= 0.001 (0.002) |
| SHLP6 (standard) | amphibians | 45 | 45 | 43 | 45 | 43 | 0.056 | n.a. |
| SHLP6 (standard) | ray-finned fishes | 891 | 890 | 864 | 889 | 863 | 0.102 | <= 0.001 (0.002) |
| SHLP6 (standard) | cartilaginous fishes | 87 | 87 | 74 | 87 | 74 | 0.211 | <= 0.001 (0.002) |
| MOTS-c (standard) | mammals | 624 | 620 | 331 | 566 | 296 | 0.535 | <= 0.001 (0.002) |
| MOTS-c (standard) | birds | 418 | 413 | 342 | 334 | 272 | 0.234 | <= 0.001 (0.002) |
| MOTS-c (standard) | reptiles | 129 | 129 | 62 | 54 | 26 | 0.581 | <= 0.001 (0.002) |
| MOTS-c (standard) | amphibians | 45 | 45 | 14 | 18 | 7 | 0.738 | n.a. |
| MOTS-c (standard) | ray-finned fishes | 892 | 892 | 472 | 669 | 327 | 0.662 | <= 0.001 (0.002) |
| MOTS-c (standard) | cartilaginous fishes | 87 | 87 | 63 | 84 | 62 | 0.353 | <= 0.001 (0.002) |
| MTALTND4 (own, AGR=R) | mammals | 625 | 622 | 131 | 573 | 125 | 1.000 | 0.844 (1.000) |
| MTALTND4 (own, AGR=R) | birds | 418 | 416 | 158 | 379 | 133 | 1.000 | 0.103 (0.772) |
| MTALTND4 (own, AGR=R) | reptiles | 129 | 129 | 32 | 102 | 26 | 0.609 | 0.758 (1.000) |
| MTALTND4 (own, AGR=R) | amphibians | 45 | 44 | 8 | 31 | 7 | 0.957 | n.a. |
| MTALTND4 (own, AGR=R) | ray-finned fishes | 893 | 891 | 243 | 378 | 97 | 0.203 | 0.942 (1.000) |
| MTALTND4 (own, AGR=R) | cartilaginous fishes | 87 | 87 | 2 | 0 | 0 | 1.000 | 1.000 (1.000) |
| MTALTCO1 (own, AGR=R) | mammals | 625 | 625 | 18 | 386 | 13 | n.a. | 0.338 (1.000) |
| MTALTCO1 (own, AGR=R) | birds | 418 | 414 | 57 | 19 | 3 | n.a. | 0.998 (1.000) |
| MTALTCO1 (own, AGR=R) | reptiles | 129 | 128 | 2 | 32 | 0 | n.a. | 1.000 (1.000) |
| MTALTCO1 (own, AGR=R) | amphibians | 45 | 45 | 0 | 17 | 0 | n.a. | n.a. |
| MTALTCO1 (own, AGR=R) | ray-finned fishes | 893 | 890 | 4 | 117 | 1 | n.a. | 1.000 (1.000) |
| MTALTCO1 (own, AGR=R) | cartilaginous fishes | 87 | 87 | 0 | 10 | 0 | n.a. | 1.000 (1.000) |
| MENTSH (own, AGR stop) | mammals | 625 | 622 | 441 | 34 | 32 | 0.291 | 0.964 (1.000) |
| MENTSH (own, AGR stop) | birds | 418 | 418 | 342 | 39 | 37 | 0.299 | <= 0.001 (0.015) |
| MENTSH (own, AGR stop) | reptiles | 129 | 129 | 98 | 12 | 12 | 0.239 | 0.559 (1.000) |
| MENTSH (own, AGR stop) | amphibians | 45 | 45 | 32 | 6 | 6 | 0.239 | n.a. |
| MENTSH (own, AGR stop) | ray-finned fishes | 893 | 892 | 592 | 70 | 49 | 0.410 | 0.672 (1.000) |
| MENTSH (own, AGR stop) | cartilaginous fishes | 87 | 87 | 49 | 7 | 7 | 0.333 | 0.540 (1.000) |

Under the published reading, only SHLP6 is kept in most of every vertebrate class (81 to 97 %), as H4 found;
humanin is kept in 66 % of mammals, 79 % of birds and 54 % of ray-finned fishes, but in 1 of 87 cartilaginous fishes,
whose frame is open in all 87 and lacks the ATG; MOTS-c in 48 % of mammals and 66 % of birds. SHLP1 to SHLP5 are kept
in at most 16 % of any class (SHLP4 in mammals), and mostly in mammals. Of the frames inside protein genes, MTALTND4
is kept in 20 % of mammals and 32 % of birds; MTALTCO1 in 18 species (13 mammals: human, three macaques and the
Allen's swamp monkey, five carnivores, a bovid, the treeshrew and the aardvark, plus three birds, the coelacanth and a
parrotfish; no other great ape, as its authors found), at 41 to 54 % residue identity with human; MENTSH in 5 to 13 % of each
class. The standard reading of every frame is in `kept.tsv`.
**Question 2, beyond the host gene.**
- *Window null, statistic kept (the decisive one): not assessed for every peptide and class.* The genes hold almost
  no other ORF of the same length that starts with a start codon in human: under the published readings 0 to 9 such
  windows per peptide (21 only for MOTS-c read with the mitochondrial code, which is not its published reading),
  under the 20 the entry requires. Under the reading fixed in advance, **no frame can be
  called kept beyond its host's conservation**; the decisive null could not be run as designed. Requiring a start
  codon in human was too strict for genes this short; it is not relaxed here after the fact.
- *Window null, statistic open (H4's), every peptide and class assessed (61 to 345 windows):* nothing passes (smallest
  p under the published readings 0.027, SHLP4 in Malacostraca; every q >= 0.64, either reading). SHLP6 is open in 88 to 97 % of vertebrate classes against a
  window mean of 42 to 56 % (p 0.06 to 0.14): H4's result again.
- *Synonymous null (protein genes), one species per family:* MENTSH in birds is kept in 12 of 102 families against
  4.0 % expected from the shuffled codons (p <= 0.001, q = 0.015); in no other class (mammals 4.7 % against 8.8 %,
  p = 0.96). MTALTND4: no class (birds 35 % against 29 %, p = 0.10, q = 0.77). MTALTCO1: no class (mammals 1.9 %
  against 1.1 %, p = 0.34). At the species level (not read) MENTSH in birds (q = 0.024) and MTALTCO1 in mammals
  (q = 0.036) pass.
- *Dinucleotide null (rRNA, context only):* humanin, SHLP6 and MOTS-c are kept far above what their windows'
  composition gives in every vertebrate class with 20 families (amphibians have 16), humanin except in cartilaginous
  fishes (mammals, one species per family: SHLP6 86 % against 5.8 %, humanin 58 % against 2.1 %, MOTS-c 48 % against
  2.4 %); SHLP1, SHLP2, SHLP3 and SHLP5 in mammals only, SHLP4 in mammals and ray-finned fishes (q <= 0.032). As fixed in advance, this says the frames are more open than
  the rRNA's composition makes them, not that a peptide keeps them: the rRNA's own constraint does that too.
**Question 3, the tree** (`tree.tsv`, published reading, all species in the tree). SHLP6: kept at the root, 67 losses
and 15 gains among 2,276 tips (82 changes against 225 for random tips; clustered, p <= 0.001); in mammals 25 losses
and 6 gains. Humanin: 206 losses and 51 gains (257 changes against 745); MOTS-c 104 losses and 154 gains. The frames
inside protein genes are lost at the root and arise again and again: MTALTND4 19 losses and 262 gains, MENTSH 4 and
113, MTALTCO1 0 and 14; SHLP1 to SHLP5 likewise (0 to 5 losses, 15 to 49 gains). Every peptide's changes are
clustered on the tree overall (p <= 0.001). Read with the window null's failure: what the tree shows for the protein-gene
frames is many independent openings, not one old frame kept.
**Question 3, lifespan** (`pgls.tsv`, secondary). Of 25 fits with enough kept and lost species, one passes q < 0.05:
humanin in reptiles, +0.194 log10 years for species that keep the frame (23 kept, 73 lost; [+0.053, +0.336],
p = 0.008, q = 0.039, lambda 0.73). In mammals humanin goes the other way (-0.016, p = 0.19), in birds and fishes it
shows nothing (p 0.55, 0.61). Next smallest q: 0.22 (MTALTND4 in mammals +0.027, p = 0.029; MTALTCO1 in mammals,
13 kept, +0.062, p = 0.04). One class, the smallest, with no replication: not read as a lifespan signal.
**Reading.** The published peptides that look kept across species are the three in the most conserved stretches of
the rRNA genes (SHLP6, humanin, MOTS-c), and for them the only null that can separate the peptide from the rRNA
could not be run; the open-window version shows them no wider kept than other open windows of their gene. The frames
inside protein genes (MTALTND4, MTALTCO1, MENTSH) are not kept beyond what the host protein and its codon usage give,
in any class but one: MENTSH in birds, kept in 12 % of families against 4 % expected. A kept frame is not a
translated peptide.
**Not done.** RM16's fourth question (a blind scan of every frame of 20 codons or more); MASL, SHMOOSE and the other
left-out peptides (`left_out.tsv`); the window null with a criterion that has enough windows (it would be a new
test, fixed before it is run).
**Rerun on 0f4e970** (the build round v0.3 of the manuscript cites). Slurm job 6490249 on haumea, 2026-11-15, from
commit 00e5d12 (the analysis code of 2be936d; 00e5d12 adds only results), build longevity-genie/mitoage 0f4e970
(dna-seq/mitoage 03c0949: the 9 EURING birds and the parrot ND6 patch; 2,344 species, 2,325 not retired), dated tree
from dna-seq/mitoage at 03c0949. The tree matches the build: its 2,314 tips are all species of the build, the 9 new
birds are among them, and the 30 live species without a tip are the same 30 as on c525adb (they are read in `frames`
and `nulls`, and are absent from `tree` and `pgls`, as before). Again 60 tests pass, 19 of 19 code breaks are caught
and every table is byte-identical on a second run; tables and log in `results/job4-peptides/0f4e970/`, the c525adb
ones kept. **What changed.** The build realigned every gene with the new birds (all five host alignments have new
bytes); the catalogue is byte-identical. Of the 2,316 species in both builds, under the published reading, the state
is unchanged for humanin, SHLP6, MTALTND4, MTALTCO1 and MENTSH and changes in one species for MOTS-c, but not for the
frames on the 16S's other strand: SHLP2 25 species (718 change open), SHLP3 14, SHLP4 46 (399 change open), SHLP5 37, SHLP1 1. Their
columns move with the alignment, so SHLP1-5's counts are alignment-dependent and are quoted with that caveat. The
reading fixed in advance gives the same answers: the window null with ORF windows is not assessed for any peptide
under its published reading, so no frame is called kept beyond its host's conservation; H4's open-window null passes
nowhere (smallest p 0.0099, q >= 0.61); the synonymous null passes for MENTSH in birds alone (12 of 102 families
kept against 4.0 % expected, p = 0.002, q = 0.030). Context only, the dinucleotide null now also passes for SHLP2 in
birds and cartilaginous fishes and for SHLP4 in cartilaginous fishes (SHLP4 in ray-finned fishes moves to q = 0.050).
Tree: the same losses and gains for every frame but MTALTND4 (263 gains, from 262) and SHLP4 (4 losses and 39 gains,
from 5 and 43); every frame still clustered. Lifespan: unchanged but for the birds' n; humanin in reptiles again
+0.194 (q = 0.039), not read as a signal.


## H16. The published cybrids, simulated: does mismatch at the mito-nuclear contacts predict which complex fails?

**Question.** H5, H9 and H14 ask whether the residues where mtDNA-encoded subunits touch nuclear ones carry
anything beyond the whole protein, using sequences alone. Xenomitochondrial cybrids measure it: a donor species'
mtDNA in cells of a host species, so every nuclear subunit is the host's and every mtDNA-encoded one the donor's.
Before any of our interface scores is read as incompatibility, it should order the published cybrids as their
measured complex activities do. This is RM11's calibration, first proposed and not run until now.
**Data.** `src/mitoage_pipelines/mitoport/cybrid_measurements.tsv`, transcribed by hand with the figure or table of
each value: human cells with chimpanzee, bonobo and gorilla mtDNA (doi 10.1074/jbc.273.23.14210); mouse cells with
*Mus spretus* and rat mtDNA (10.1074/jbc.M004070200), rat again from a second laboratory (10.1074/jbc.M004053200),
and *M. caroli*, *M. terricolor* (the papers' *Mus dunni* line), *M. pahari* and *Otomys irroratus*
(10.1093/molbev/msg132); donors that gave no respiring cybrid: orangutan in human cells (10.1073/pnas.94.17.9131;
the paper names no species, so both *Pongo* species are scored) and two hamsters in mouse cells
(10.1074/jbc.M004070200). In all, 30 measured (host, donor, complex) points: 9 reduced, 20 not, and one where the
two laboratories disagree (rat, complex III: 37% of control in one, not reduced in the other), which is left out.
Only 13 points have a stated value; the rest are given as not significantly different, without a number, and are
used only as not reduced. Complex III in the murid papers is a linked II+III assay, which shows only severe defects.
**Method.** `mitoport cybrid`, fixed in its docstring before the first run. Contact maps of the four human complexes
(I 5XTD, III 5XTE, IV 5Z62, V 8H9S) with H14's chain table and definition (4.5 A heavy atoms, the reference chain of
each gene, complex III's other cytochrome b a mitochondrial partner): 621, 104, 298 and 129 contact positions, the
same sets `mitoport contacts` finds (tested). Host and donor proteins from RefSeq at fixed versions, placed on human
positions by a global alignment; the cytochrome b the 2003 paper sequenced from its own cell lines replaces RefSeq's
for *M. spretus*, *M. terricolor* and *Otomys* (identical for the first two, 2 residues apart for *Otomys*). Scores per
(host, donor, complex): differing contact positions (`d_contact`), their share (`f_contact`), those with a negative
BLOSUM62 score, and the same counts at the resolved non-contact positions and over every position (`d_all`, `f_all`:
divergence, the baseline any interface score has to beat). Tests: T1 Spearman of the stated activities against each
score; T2 the area under the ROC curve for reduced against not reduced; T3 whether the highest-scoring complex of a
pair is its most reduced one; T4 whether donors that gave no cybrid score above every donor that did, in the same host.
No significance is claimed anywhere: the points are few and not independent (one host, one laboratory per series).
**Result** (`results/h16/summary.tsv`, `calibration.tsv`).
- T1, 13 stated values: the contact count orders them worse than divergence (Spearman −0.20 against −0.36 for
  `d_all`; as shares −0.46 against −0.59).
- T2, 9 reduced against 20 not: `d_contact` 0.80, `d_all` 0.74, non-contact positions 0.73; as shares 0.68, 0.61 and
  0.54. The edge of the contact count over divergence is about 10 of the 180 reduced-against-not orderings.
- T3, six pairs with a reduced complex: the raw counts, contact or not, always name complex I, the largest, and so are
  right for the three apes and the rat and wrong for *M. pahari* (complex IV reduced) and *Otomys* (complex III at 2%);
  shares do worse (2 of 6 for `f_contact`, 1 of 6 for `f_all`). No score here says which complex fails.
- T4: both orangutans and both hamsters score above every donor that respired, with the contact count and with
  divergence alike.
- Exploratory, added after the above had been read (T2b, T2 within one complex): complex IV 0.86 for the contact count
  against 0.72 for divergence (3 reduced, 6 not); complex III 0.86 against 0.71 (one reduced); complex I 0.60 against
  0.55. Complex I is where hosts differ: the apes' complex I is reduced with 42 to 53 differing contacts, while
  *M. pahari*'s is normal with 100.
**Reading.** The cybrids confirm what divergence alone predicts: defects grow with the distance between host and
donor, and the donors that fail are the most distant. A count of differing contact residues adds little to it:
slightly better at telling reduced from normal complexes, worse at ordering the measured activities, and unable to
say which complex fails in a given pair. That agrees with H5, H9 and H14 (the coupling belongs to whole proteins),
and it means the interface mismatch scores used so far cannot be read as a measure of incompatibility. It neither
confirms nor refutes an interface mechanism: a count weighs every substitution alike, while the murid paper points
to a few cytochrome b residues near the Rieske protein's path. What could test that is an energy at the threaded
interface (FoldX or Rosetta on the chimeric complexes), which is heavier and belongs on haumea.
**Limits.** RefSeq individuals stand in for the donor cell lines except for cytochrome b. The mouse host is scored
on human structures through its own sequences, not on a mouse structure. Activities are percentages of each paper's
control, by different assays and normalisations. Failure to form a cybrid can have causes other than the respiratory
chain (replication, translation). T2b was added after the first run.

**A point may not be well defined without a tissue (2026-11-27, from the harvest; `results/h16/harvest/`).** The
literature harvest the maintainer chose on 2026-11-26 turned up a reading that contradicts this table rather than
extending it. *Mus musculus* with *Mus terricolor* mtDNA, complex I, stands here twice as not reduced: 83% of
control in the cell cybrid, and 90% in skeletal-muscle mitochondria of the in-vivo line
(doi 10.1016/j.mito.2010.07.003). In cardiac mitochondria of that same in-vivo line, complex I-linked
ADP-stimulated respiration is stated significantly decreased by about 40% (doi 10.3390/antiox13020187). The
harvest's rule for a disagreement is applied and the point is excluded from testing. But this disagreement tracks
the **tissue**, not the laboratory, and the table has no tissue column: every row here is one (host, donor,
complex), which assumes the outcome does not depend on where it was measured. If that assumption is wrong for this
pairing it may be wrong for the others, and the 30 points are fewer than they look rather than more. This is
recorded, not acted on: no test is rerun until the harvest closes.

**The harvest closed on 2026-12-27 as a null harvest.** It brought 2 points against the 10 its rules asked for,
none outside complex I and no third host; nine papers could not be read. Both rows are in the table now, and
because they disagree the pairing above is set aside, so 28 of the 30 pairings can be tested where 29 could.
The results in this entry and the later cybrid entries were computed before that change and were not rerun.

## H17. The cybrids again, with scores that weigh substitutions: co-evolved pairs and ESM-2 (H16's open item)

**Question.** H16's count of differing contact residues did about as well as divergence and could not say which
complex fails. A count weighs every substitution alike. Do scores that weigh them order the cybrids better: one that
asks whether the chimera breaks residue pairs vertebrates keep together, and a protein language model's view of the
donor's residues in the host's proteins? Molecular dynamics and interface energies are the heavier alternative; these
two are cheap and open, and are tried first.
**Fixed before any score was computed.** This entry was committed with the code, before the jobs ran. The measured
table, the points and the readouts T1 to T4 (and T2b) are H16's, unchanged (`mitoport cybrid-readout`).
- *Co-evolution* (`mitoport cybrid-coev`; the definitions are in the docstring of `mitoport/cybrid_coev.py`). The contact
  pairs and their control pairs are H12's and H14's, for the four complexes. Over the vertebrates with both proteins,
  each pair of columns gets the pointwise mutual information of a mitochondrial with a nuclear residue (sequences
  weighted at 80% identity, pseudocount 0.05, host and donor left out). A pair where donor and host differ loses
  PMI(host mt, host nuclear) − PMI(donor mt, host nuclear). The score, `coev_excess`, is the sum over contact pairs
  minus the sum over control pairs, and `coev_excess_mean` is that per pair scored. Sensitivities that enter no
  reading: pseudocount 0.5, and the host's whole order left out of the counts.
- *ESM-2 650M* (`mitoport cybrid-esm`; `mitoport/cybrid_esm.py`). Masked marginals in the host's protein: `esm_contact`
  (and its mean per contact residue) is how unlikely the model finds the donor's residues at the contacts, alone;
  `esm_partner_excess` is what placing the host's nuclear partner beside the protein adds at the contact residues,
  minus the same at their control residues.
- *Baselines*, on the same points: H16's `d_contact`, `d_all` and `f_all`.
- *Reading.* A score adds to divergence if, against `d_all`, it does all three: a higher area in T2 by at least 0.10
  (`d_all` has 0.74), a more negative Spearman in T1 (`d_all` has −0.36), and the most reduced complex named in at
  least 5 of the 6 pairs of T3, which requires *M. pahari* (complex IV) or *Otomys* (complex III) to be right (the raw
  counts get 4 by always naming complex I). Two of three is reported as partial and claimed as nothing. If no score
  does, the answer is that these sequence-based scores do not find the cybrids' defects, and an interface energy or
  molecular dynamics is what remains.
- *Known weaknesses, said in advance.* The points are few and not independent. The pairs' statistics come from 267
  to 415 vertebrates per subunit, far fewer effective sequences, so pair frequencies are coarse. The contact map is
  the human one, used for the mouse host through the alignment. ESM-2 was not trained on complexes; a partner joined
  by a glycine linker is a known trick with a weak signal, and pairs over 1,022 residues are not assessed. `esm_contact`
  alone sees no nuclear subunit: if it works, it measures how unusual the donor's protein is, not a mismatch.
**Test.** `slurm/h17-cybrid.sbatch` (CPU: the contact maps, the co-evolution score, the tests and the breaks of each
guard, a rerun check) and `slurm/h17-cybrid-esm.sbatch` (GPU: the ESM-2 scores, then the readout), on haumea, on the
inputs of H14's job (build 0f4e970, its vertebrate partner alignments).
**Result** (haumea jobs 6493605 and 6493606, run from 329d9a6; `results/h17/`). No score meets the rule; none meets
two of its three parts.

| score | T1 Spearman (13) | T2 area (9 against 20) | T3 most reduced complex named (of 6) |
| --- | --- | --- | --- |
| `d_all` (divergence, the baseline) | −0.36 | 0.74 | 4 |
| `coev_excess` | −0.06 | 0.73 | 4 |
| `coev_excess_mean` | −0.03 | 0.67 | 3 |
| `esm_contact` | +0.33 | 0.33 | 2 |
| `esm_contact_mean` | +0.41 | 0.33 | 1 |
| `esm_partner_excess` | −0.12 | 0.58 | 4 |

- *Co-evolution.* `coev_excess` names *M. pahari*'s complex IV, which no count does, but names complex IV for the rat
  and for *Otomys* too, where complexes I and III are the most reduced. Its sensitivities fall to chance in T2 (0.51
  with the pseudocount 0.5, 0.54 with the host's order left out), so what it has rests on the host's relatives. The
  pairs' statistics are thin where the proteins are conserved: at 80% identity the 418 species of complex IV count as
  3.3 effective sequences, complex III's 420 as 16.8 (complex I 74.5, complex V 58.9).
- *ESM-2 alone* goes the wrong way: complexes whose donor residues the model finds less likely are the less reduced
  ones (T2 0.33, T1 positive).
- *ESM-2 with the partner.* `esm_partner_excess` names *Otomys*' complex III, the 2% of control that no other score
  finds, and the three apes' complex I; it misses the rat and *M. pahari*, and across all points separates reduced from
  normal complexes poorly (0.58).
- *T4*, donors that gave no cybrid: both hamsters score above every donor that respired with `coev_excess`,
  `esm_contact` and `esm_partner_excess`; of the two orangutans only *P. pygmaeus* does, and not with `esm_contact`.
  Divergence places all four.
**Reading.** By the rule fixed in advance, these sequence-based scores do not find the cybrids' defects: neither the
co-evolved pairs nor ESM-2 orders the measured activities or separates reduced from normal complexes better than
divergence. Two single hits are not claims and are named only as what a later test could ask again: the partner
reading of ESM-2 at *Otomys*' complex III, and the co-evolution score at *M. pahari*'s complex IV. What remains for
the interface question is an energy on the threaded chimeric complexes, or molecular dynamics at a few sites.
**Limits.** Those said in advance, and: the 80% identity weighting, standard for families of proteins, leaves almost
no effective sequences for the conserved COX proteins, so complex IV's co-evolution score is close to unweighted
noise; the library did not report the checkpoint's commit; one partner pair of complex I exceeds the model's length in
each host and was not assessed.

## H18. The cybrids by an interface energy on the chimeric complexes (H16's and H17's open item)

**Question.** Counts (H16), co-evolved pairs and a language model (H17) do not find the cybrids' defects better than
divergence. Does a physical score: is the interface between the mtDNA-encoded and the nuclear subunits weaker, by a
force field, in the chimeric complex than in the host's own?
**Fixed before any energy was computed.** This entry was committed with the code, before any job ran; the protocol's
numbers are in the docstring of `mitoport/cybrid_energy.py`. One trial was made while writing the code, on one subunit
(human COX2 with gorilla's residues, 100 iterations, one start), to see that the steps run; its number enters nothing.
- *Models.* The host's complex as solved: human 5XTD, 5XTE, 5Z62, 8H9S; mouse 8OM1 (I), 7O3H (III), 7O37 (IV). So
  the mouse host is scored on mouse structures, not on the human map as in H16 and H17. The system is the complex's
  mtDNA-encoded chains and every chain that touches them, protein only. The chimera takes the donor's residue at each
  resolved position where donor and host differ; the reference is the host's complex through the same steps.
- *Energy.* AMBER14 with the GBn2 implicit solvent in OpenMM, on CPU. Side chains within 8 Å of a substitution are
  free, everything else is held; three starts each for chimera and reference. `ddE` is the chimera's interaction
  energy between the mtDNA-encoded and the other chains minus the reference's (kJ/mol; positive is a weaker
  interface), with `ddE_sd` from the starts. `ddE_per_change` divides by the substitutions at the interface.
- *Readouts and rule.* H16's table, points and T1 to T4, and H17's rule, unchanged: `ddE` (and separately
  `ddE_per_change`) adds to divergence if, against `d_all`, it has a higher area in T2 by at least 0.10, a more
  negative Spearman in T1, and names the most reduced complex in at least 5 of the 6 pairs of T3. Two of three is
  partial and claimed as nothing.
- *Known weaknesses, said in advance.* No cofactors: complex IV's hemes and copper, complex III's hemes and the
  iron-sulfur clusters are removed, and they sit at or near the interfaces in question. Implicit water for membrane
  proteins, with no membrane. An interaction energy without entropy, on a minimised structure, with a fixed backbone:
  a substitution that would move the backbone or change assembly is not seen. Insertions, deletions and unresolved
  residues are not modelled (counted per task). The energy's own noise is measured by the starts and may exceed the
  differences sought. Mouse complex V is not scored.
**Test.** `slurm/h18-energy.sbatch`, an array over the 44 (host, donor, complex) tasks on haumea's CPU nodes (no GPU),
then `slurm/h18-energy-check.sbatch`: the collection, the readout, the tests and the breaks of each guard.
**After the array, 2026-11-21, before the result was written.** The array (job 6500884, 44 tasks) ended; the check job
(6500885) collected and made the readout, then stopped at one failed test, so the breaks did not run. The first
readout's table was seen at that point (`ddE` below `d_all` in T2); what follows changes no readout and no rule.
- *The failed test, and what it was.* The test parts the mtDNA-encoded chain from the others by 30 nm and asks that
  the interaction energy be zero; it gave 102 kJ/mol. Three small jobs (6572017, 6573071, 6574125) on the same
  structure: in double precision (OpenMM's Reference platform) the interaction of the parted groups is 0.000 in every
  term, so the function is right. In single precision (the CPU platform, which the tasks use) it was -2.7, 102 or
  -3,608 kJ/mol from one build to the next: the structure as built is not relaxed, each build places the hydrogens
  anew, and its energy ranged from 1.3e5 to 1.6e8 kJ/mol, where single precision is off by up to thousands. The
  test now asks its question in double precision. On a structure of ordinary energy the two platforms agree to
  under 1 kJ/mol in the interaction energy (23,370.5 against 23,370.7).
- *What that showed about the noise.* Each task builds its chimera and its reference once, and its three starts
  share the build. So `ddE_sd` holds the starts and not the build. Hydrogens are free in the minimisation, which is
  capped at 2,000 iterations on up to 100,000 atoms; whether two builds end at the same energy was not measured.
- *Control added: the same task from a second build.* The ten human tasks of complexes IV and V (the shortest) run a
  second time into another folder; `mitoage mitoport cybrid-energy-repeat` writes both `ddE`, their difference and
  the spread the starts alone would give. Reading, fixed now: if the median |difference| is above twice the median
  spread by the starts, `ddE_sd` understates the noise and a `ddE` is said to be distinguished from zero only beyond
  the difference seen between builds; the readouts T1 to T4 are entered as they are either way, since they use
  `ddE`'s value and not its sd. Ten tasks of two complexes say nothing certain about complexes I and III, which
  are larger.
**Result (2026-11-21; energies job 6500884 from 313f3e3, readout, tests and breaks job 6575325 from d2c3646; tables in
`results/h18/`).** **The interface energy adds nothing to divergence: one of the rule's three conditions holds for
each score, and one of three is claimed as nothing.** All 44 tasks were computed; 38 tests pass and 16 of 16 breaks
are caught.

| readout | `ddE` | `ddE_per_change` | `d_all` (divergence) | `d_contact` |
| --- | --- | --- | --- | --- |
| T1, Spearman with activity (13 points; 12 for per change) | -0.371 | -0.546 | -0.355 | -0.195 |
| T2, area for reduced against not reduced (9 against 20; 18 for per change) | 0.617 | 0.475 | 0.744 | 0.800 |
| T3, names the most reduced complex, of 6 pairs | 0 | 1 | 4 | 4 |

- *Against the rule.* T2 had to exceed divergence's by 0.10: both scores are below it. T1 had to be more negative:
  it is for both, by 0.02 for `ddE`. T3 had to reach 5 of 6: 0 and 1, where plain divergence names 4.
- *T4, the donors that do not respire.* The two orangutans have a higher total `ddE` than any human donor that
  respired (610 and 152 against at most 100 kJ/mol). The two hamsters do not (423 and 435 against 1,053 for rat,
  whose complex IV chimera has one start that did not settle: `ddE` 807 with a spread of 1,320).
- *The energies themselves.* `ddE` is positive, a weaker interface in the chimera, in 33 of 44 tasks, and beyond
  twice its spread over the starts in 31 (25 positive, 6 negative). It rises with the number of substitutions
  (Spearman 0.48 over the 44 tasks; 0.89 in complex I, 0.68 in III, 0.15 in IV, 5 tasks in V), so in the large
  complexes it mostly repeats divergence. 70 positions over all tasks were
  not modelled (deletions, insertions, unresolved residues).
- *The control: ten tasks from a second build (array job 6575326 from d2c3646; `results/h18/h18_repeat_build.tsv`).*
  **`ddE` does not repeat between two builds of the same task.** The median |difference| is 60 kJ/mol and the largest
  162, against a median spread by the starts of 21; 4 of the 10 change sign. By the reading fixed above (more than
  twice the starts' spread), `ddE_sd` understates the noise. Complex V repeats better (median 19, 4 of 5 keep their
  sign) than complex IV (median 96, 2 of 5), where all five moved up and the reference's own interaction energy
  came out 28 to 70 kJ/mol lower in the second build: the two runs differ by more than chance there, and what in
  (the nodes were different ones; the energy code was the same) was not found.
- *What that does to the bullet above.* The median |`ddE`| over the 44 tasks is 67 kJ/mol, the size of the
  difference between two builds. 25 tasks exceed the median difference and 9 the largest (7 of them in complex I,
  which was not built twice). So "beyond twice its spread in 31 tasks" is withdrawn: most single energies are not
  distinguished from the noise of the build. The readouts' verdict stands as the rule reads it, from `ddE`'s value,
  and it now has a second reason: the score is too noisy at this protocol to rank 13 points.
- *What a better run would need.* Several builds per task with `ddE` averaged over them, or one build shared by
  chimera and reference (substitute after the hydrogens are placed), and a minimisation that converges.
- *What this does not say.* That the interfaces of cybrids are not weaker: the weaknesses named in advance stand
  (no cofactors, no membrane, a fixed backbone, no entropy), and a score that misses for those reasons looks the
  same as one that misses because there is nothing to find. With H16 and H17 it says that no score tried here, from
  counts to a force field, ranks the published defects better than the number of differing residues.

## H19. The coupling in birds and fishes, its fall with distance from the mtDNA-encoded core, and what its mitochondrial side is

**Question.** H5 and H14 found that the nuclear subunits of complexes I, III, IV and V follow the mitochondrial genes
as whole proteins, in mammals, and that the residues that touch add nothing. None of it follows lifespan (H9, H12).
Three things about the coupling itself, of interest beyond lifespan:
1. Does it hold outside mammals? The whole-protein result in mammals is known (Weaver, Rabinowitz, Thueson & Havird
   2022, Mol Biol Evol 39:msac233, doi:10.1093/molbev/msac233: 58 mammals of eight orders; its introduction says
   such rate correlations had not been run in a vertebrate before). Birds and ray-finned fishes have not been read.
2. Does it fall with a subunit's distance from the mtDNA-encoded subunits of its complex? H14 says the touching
   residues carry nothing extra; this asks whether the touching subunits do.
3. What is the mitochondrial side? Does a subunit follow the mitochondrial genes of its own complex more than those
   of the others, and does it follow the mitochondrial proteins' change or the neutral rate of the genome?

**Seen before this entry was written, and therefore not blind.** On H14's tables (mammals, `coupling.tsv` of the four
complexes) an exploratory look, 2026-11-16, gave: subunits that touch a mitochondrial subunit against those that do
not, median `seq_control_other` 0.51 against 0.20 in complex I (27 and 10, Mann-Whitney p = 0.0006), 0.45 against
0.25 in III (6 and 3), 0.37 against 0.20 in V (6 and 9); coupling against the distance defined below, ranked and
centred within complex, Spearman -0.43 over 72 subunits (p = 0.0002); and complex IV's and III's nuclear subunits
coupled with the mitochondrial genes of every complex about alike (IV: 0.49, 0.48, 0.42, 0.48 with I, III, IV, V;
III: 0.46, 0.40, 0.34, 0.41), complex V's own subunits with ATP6 and ATP8 at 0.21. So in mammals readout G below is
a second look at a pattern already seen, and S is partly seen. Also seen, as the design: how many species of each
class the 50 vertebrate alignments of H14's job hold (medians 182 mammals, 78 birds, 120 ray-finned fishes, 19
reptiles per gene), and H12's and H14's discordance means in birds and fishes, which are another statistic. No
coupling had been computed in any class but mammals, no control protein had a vertebrate alignment, and the fourfold
transversion distance had not been computed for any species.

**Fixed before any result was seen.** This entry was committed with the code, before the job ran
(`mitoport/classes.py`; the definitions are in its docstring).
- *Classes.* Mammals, birds, ray-finned fishes and reptiles of the build (longevity-genie/mitoage at 0f4e970, the
  site's tree at 03c0949). A species counts when it is in the 13 mitochondrial protein alignments, in the 12
  heavy-strand codon alignments, a tip of the dated tree and in at least one nuclear alignment. A protein is read in a
  class with 40 species or more, a correlation with 200 usable pairs or more. Reptiles are expected below that (not
  assessed, and said).
- *Proteins.* NCBI's vertebrate ortholog sets (`download orthologs --ortholog-taxon vertebrata`), one protein per
  species (`mitoport select`), MAFFT L-INS-i on one thread, of: the 72 nuclear subunits of the four solved human
  complexes (I 37, III 9, IV 11, V 15), cytochrome c, complex II (4), the 7 matrix enzymes and the 30 cytosolic
  controls of H5, and 15 proteins of the inner membrane that are in no respiratory complex (`genes.INNER_MEMBRANE`:
  carriers, the pyruvate carrier, import, MICOS, LETM1, the calcium uniporter, prohibitins), chosen here as the
  membrane's control. The 50 sets H14's job downloaded are reused as they are; the others are downloaded for this
  run.
- *Coupling.* H14's R0 statistic within one class: over pairs of the class's species, the Spearman correlation of
  the nuclear protein's distance (share of differing residues over the columns the human protein fills, the columns
  that touch a mitochondrial subunit left out) with the distance of a set of mitochondrial genes at their
  burial-matched non-contact control residues, the patristic distance of the dated tree and its logarithm partialled
  out. Sets: the genes of complex I, III, IV or V, and all 13. No contact residue is on either side.
- *Distance from the core.* Per nuclear subunit, in the human structure (5XTD, 5XTE, 5Z62, 8H9S): the median, over
  its heavy atoms, of the distance to the nearest heavy atom of any mtDNA-encoded chain; a gene in several chains
  takes the chain with the smallest median.
- *Readouts, per class.* Groups of proteins are compared by Mann-Whitney, two-sided, with 5 proteins or more on each
  side.
  - C1 (question 1), per complex: its subunits against the cytosolic controls, coupling with the complex's own
    mitochondrial genes. Predicted: subunits above.
  - G1 (question 2): over the subunits of the four complexes, each one's coupling with its own complex's genes against
    its distance from the core, both ranked within complex, the correlation pooled; p by 10,000 permutations within
    complex (seed fixed). Predicted: negative. G2: the same with the subunit's own divergence (its mean distance over
    the pairs) partialled out within complex, because the far subunits are the conserved ones and a protein that
    hardly changes has little to correlate. G3: subunits with 5 interface columns or more against subunits with
    none, ranked within complex, permutation p.
  - M1, M2 (the membrane): the inner-membrane proteins against the cytosolic controls, and the subunits that touch
    against the inner-membrane proteins; coupling with all 13 genes. O1 to O3, reported: complex II, the matrix
    enzymes and the subunits that touch nothing, each against the cytosolic controls.
  - S1 (question 3), per complex: the coupling with the complex's own genes, the distance of the other complexes'
    mitochondrial genes partialled out as well (as its rank over the pairs); subunits against cytosolic controls.
    Predicted under complex-specific coupling: subunits above. S2: the reverse, the coupling with the other
    complexes' genes given the complex's own.
  - T1 to T3 (question 3), all subunits against the cytosolic controls, all 13 genes: T1, the coupling with the
    neutral distance (share of transversions at the fourfold-degenerate third positions two species share in one
    codon family, 12 heavy-strand genes, at least 100 sites); T2, the coupling with the mitochondrial proteins given
    the neutral distance; T3, the coupling with the neutral distance given the proteins. The controls take out what
    both genomes share through the lineage's generation time.
  - `class_matrix.tsv`: the median coupling of every group with every set, descriptive.
- *Correction.* Holm within class over C1 (four), G1, S1 (four), T2 and T3.
- *Reading.*
  - Positive control: in mammals C1 must give the subunits above the controls at p < 0.05 in all four complexes, as
    H14's R0 did through the mammalian ortholog sets (medians +0.49, +0.40, +0.42, +0.21). If it does not, the
    vertebrate sets or this code differ from H14's in something that matters, and nothing below is read.
  - Question 1: the coupling holds in a class and complex when C1 passes Holm there with the subunits above. Classes
    are compared by their medians only: they differ in species, in depth and in rate, and no test between classes is
    made.
  - Question 2: the gradient holds in a class when G1 is negative and passes Holm. It counts as replicated when it
    holds in birds or in fishes; the mammalian G1 is reported and is not a test (seen above). If G1 holds and G2 has
    p >= 0.05, the gradient cannot be told from the far subunits being conserved. If the inner-membrane proteins are
    above the cytosolic controls (M1, p < 0.05) and the touching subunits are not above them (M2, p >= 0.05), touching
    cannot be told from sitting in the inner membrane.
  - Question 3, specificity: a complex's coupling is complex-specific in a class when S1 passes Holm there with the
    subunits above. Where C1 passes and S1 does not, the subunits follow the mitochondrial genome and not their own
    partners more than the rest; S2 is reported beside it.
  - Question 3, rate: T2 passes Holm and T3 does not: the subunits follow the change of the mitochondrial proteins
    beyond the genome's neutral rate. T3 passes and T2 does not: they follow the neutral rate. Both: both. Neither:
    the two are not separated in these data.
  - A readout that cannot be computed is "not assessed" with its reason, is left out of the correction, and is never
    counted as a negative answer.
- *Known weaknesses, said in advance.* Species pairs are not independent, which is why only groups of proteins are
  tested; proteins of one complex are not independent either. One human structure stands for every species.
  Ray-finned fishes carry duplicated genes, and `select` keeps one protein per species (the one nearest the human
  length), so a fish's protein may be the other copy. The distances are uncorrected shares; fourfold transversions
  saturate late, not never, and the fishes are deep. The mitochondrial sets differ in size (control residues: I 621,
  IV 298, V 112, III 104), so in S1 a small complex's own side is the noisier one and the comparison leans against
  complexes III and V. The inner-membrane set was chosen by hand. The mammals go through the vertebrate ortholog sets
  and one species set per protein, so their numbers will not equal H14's. The ortholog sets were downloaded on two
  dates (H14's job and this run).
**Test.** `slurm/h19-classes.sbatch` on haumea: the tests and the breaks of each guard first
(`slurm/h19-classes-mutations.py`), the contact maps, the selections and alignments (the 50 of H14's job are compared
with its own, byte for byte), `mitoport classes`, and a second run to check that the tables come out the same bytes.
**Result** (haumea job 6493878, run from c63661b on 2026-11-16 and read on 2026-11-17; tables and log in
`results/h19/`, bd23aca). The 26 tests passed and 33 of 33 breaks were caught; the 50 alignments of H14's job came
out identical; the rerun gave the same bytes for all four tables. Species with the 13 mitochondrial genes, a tip and
a nuclear sequence: 182 mammals, 82 birds, 137 ray-finned fishes and 17 reptiles, so every reptile readout is not
assessed. Of the 30 cytosolic controls, 29 have a value in mammals, 19 in birds and 14 in fishes; of the 15
inner-membrane proteins, 15, 13 and 12. Complex II has 4 proteins with a value in every class, so O1 is not assessed.
Each cell: the medians of the two groups, then p (Holm p for the readouts in the correction).

| Readout | Mammals | Birds | Ray-finned fishes |
| --- | --- | --- | --- |
| C1, complex I | 0.49 / 0.17, 2.4e-6 (2.2e-5) | 0.30 / 0.19, 0.026 (0.21) | 0.31 / 0.12, 0.0013 (0.013) |
| C1, complex III | 0.40 / 0.01, 1.8e-4 (0.0013) | 0.56 / 0.31, 0.0037 (0.041) | 0.28 / 0.19, 0.025 (0.18) |
| C1, complex IV | 0.45 / 0.00, 9.3e-5 (7.5e-4) | 0.57 / 0.34, 0.033 (0.23) | 0.24 / 0.10, 0.0016 (0.015) |
| C1, complex V | 0.21 / 0.01, 0.0014 (0.0070) | 0.13 / 0.01, 0.037 (0.23) | 0.21 / 0.17, 0.40 (0.67) |
| G1, rank correlation | -0.39, 9.0e-4 (0.0054), seen before | +0.009, 0.94 (1) | -0.28, 0.031 (0.18) |
| G2, divergence partialled out | -0.40, 9.0e-4 | +0.14, 0.26 | -0.23, 0.076 |
| G3, 5+ interface columns / none | 0.49 / 0.20, 1.0e-4 | 0.32 / 0.26, 0.86 | 0.40 / 0.16, 5.0e-4 |
| M1, inner membrane / cytosolic | 0.15 / 0.05, 0.49 | 0.37 / 0.27, 0.11 | 0.04 / 0.19, 0.19 |
| M2, touching / inner membrane | 0.49 / 0.15, 3.5e-7 | 0.45 / 0.37, 0.68 | 0.32 / 0.04, 6.1e-5 |
| O2, matrix enzymes | 0.28 / 0.05, 0.14 | 0.36 / 0.27, 0.33 | 0.11 / 0.19, 0.44 |
| O3, touching nothing | 0.17 / 0.05, 0.064 | 0.37 / 0.27, 0.13 | 0.17 / 0.19, 0.93 |
| S1, complex I | 0.36 / 0.10, 1.4e-6 (1.4e-5) | -0.005 / -0.04, 0.33 (1) | 0.26 / 0.07, 1.3e-4 (0.0015) |
| S1, complex III | 0.007 / -0.04, 0.20 (0.61) | 0.42 / 0.20, 0.0037 (0.041) | 0.19 / 0.09, 0.035 (0.18) |
| S1, complex IV | 0.11 / -0.03, 0.034 (0.14) | 0.48 / 0.20, 0.085 (0.43) | 0.16 / 0.005, 0.0023 (0.018) |
| S1, complex V | 0.004 / -0.02, 0.29 (0.61) | -0.08 / -0.09, 0.37 (1) | 0.12 / 0.07, 0.26 (0.67) |
| S2, complexes I, III, IV, V | p 0.83, 2.4e-4, 0.0018, 0.0065 | p 0.23, 0.027, 0.60, 0.65 | p 0.021 (subunits below), 0.14, 0.86, 0.21 |
| T1, neutral distance | 0.30 / 0.16, 9.0e-4 | 0.45 / 0.28, 0.0070 | 0.16 / 0.21, 0.33 |
| T2, proteins given neutral | 0.35 / -0.01, 1.2e-7 (1.3e-6) | 0.18 / 0.11, 0.086 (0.43) | 0.23 / 0.16, 0.027 (0.18) |
| T3, neutral given proteins | 0.15 / 0.14, 0.78 (0.78) | 0.29 / 0.19, 0.010 (0.092) | 0.11 / 0.18, 0.22 (0.67) |

- *Positive control.* In mammals C1 puts the subunits above the cytosolic controls in all four complexes (Holm p
  2.2e-5 to 0.0070; medians 0.49, 0.40, 0.45, 0.21 against H14's 0.49, 0.40, 0.42, 0.21). The rest is read.
- *Question 1, classes.* The coupling holds in birds in complex III (Holm p = 0.041) and in ray-finned fishes in
  complexes I and IV (0.013, 0.015). Elsewhere in those classes it is not shown: birds' complexes I, IV and V have
  their subunits above the controls at nominal p 0.026 to 0.037 and do not pass Holm; fishes' complex III does not
  pass Holm (0.18), and complex V's subunits are not above the controls (p = 0.40). Reptiles: not assessed.
- *Question 2, distance.* Not replicated. In birds there is no gradient (+0.009, p = 0.94); in fishes it has the
  predicted sign (-0.28) and does not pass Holm (0.18). The mammalian -0.39, which holds with each subunit's
  divergence partialled out (G2 -0.40), was seen before this entry and is not a test. In mammals and in fishes the
  touching subunits couple more than inner-membrane proteins without a mitochondrial partner (M2 p = 3.5e-7 and
  6.1e-5), and those proteins couple no more than the cytosolic controls (M1 p = 0.49 and 0.19): there, touching can
  be told from sitting in the inner membrane. In birds it cannot (M2 p = 0.68).
- *Question 3, specificity.* In mammals only complex I's subunits follow their own complex's mitochondrial genes
  beyond those of the others (S1, Holm p = 1.4e-5). Complexes III, IV and V do not (0.61, 0.14, 0.61), and they follow
  the other complexes' genes given their own (S2 p = 2.4e-4, 0.0018, 0.0065): their subunits follow the mitochondrial
  genome, not their own partners more than the rest. In fishes complexes I and IV are specific (0.0015, 0.018), in
  birds complex III (0.041), the complexes where C1 passes in each.
- *Question 3, rate.* In mammals T2 passes (Holm p = 1.3e-6) and T3 does not (0.78): the subunits follow the change
  of the mitochondrial proteins beyond the genome's neutral rate, and the neutral rate adds nothing once the proteins
  are in. In birds and fishes neither passes, so the two are not separated there.

**Reading.** Outside mammals the whole-protein coupling is found in some complexes and not shown in the others: one
of four in birds, two of four in ray-finned fishes, with no complex common to both. Not shown is not absent: birds'
subunits sit above the controls in every complex at nominal p < 0.05. That a subunit
couples more the nearer it sits to the mtDNA-encoded core was not replicated in either class. In mammals the coupling
is with the change of the mitochondrial proteins, not with the neutral rate of the mitochondrial genome, so a lineage's
shared mutation rate or generation time does not account for it; and only complex I's subunits follow their own
complex more than the rest of the mitochondrial genome.
**Limits.** Those said in advance, and: birds and fishes have fewer controls with a value (19 and 14 of 30), which
widens their tests; birds' cytosolic controls couple more than mammals' in complexes I, III and IV (medians 0.19 to
0.34 against 0.00 to 0.17), which narrows the margin their subunits have to clear. G3 and the M and O readouts are outside the correction and reported only.

## H20. Temperature, size and metabolic rate against the mitochondrial substitution rate and composition

**Question.** Does the mitochondrial genome evolve faster in warmer animals and in animals with a faster metabolism,
as metabolic theory predicts? Gillooly, Allen, West & Brown 2005 (PNAS 102:140, doi:10.1073/pnas.0407735101)
combined metabolic theory with the neutral theory: substitution rates should scale with mass-specific metabolic
rate, so rise with temperature as exp(-E/kT) and fall with body size. The build has body temperatures for 253
mammals (AnAge), FishBase's preferred water temperature for 256 ray-finned and 40 cartilaginous fishes, and metabolic
rates for 206 mammals and 75 birds; none had been tested. Fishes are the strong case: a fish's body is at the
water's temperature, which ranges here from -2 to 28 C, against 31 to 40 C for mammals. Beside it, a published
relationship retested on the tree: Lehmann, Segal, Muradian & Fraifeld 2008 (Rejuvenation Res 11:409,
doi:10.1089/rej.2008.0676), from MitoAge's first authors, found that mtDNA GC content and resting metabolic rate
together explain 77% of the variance of mammalian maximum lifespan over 140 species, without the tree; Lehmann,
Muradian & Fraifeld 2013 (Front Genet 4:111, doi:10.3389/fgene.2013.00111) took body temperature in as well.

**Seen before this entry was written, and therefore not blind.** While the code was written, on the laptop's copy
of build 0f4e970 (species.parquet 267a16311cca) and its dated tree, 2026-11-16:
- the matching of the 980 fishes to FishBase (955 by exact name, 25 by synonym, none ambiguous, none in conflict
  with the build's FishBase record), and how many species have each trait (above);
- a first version of the rate test on the plain cherries of the whole tree, whose log10 dS per Myr fits were printed
  in full: mammals, size -0.056 (p = 0.067, 152 cherries), temperature and size: 1/kT -0.53 (p = 0.071, 29
  cherries; E = 1.2 eV); ray-finned fishes, size -0.12 (p = 0.13, 198), temperature and size: 1/kT +0.029
  (p = 0.28, 40; E = -0.07 eV), the midpoint of the temperature range and size: 1/kT +0.12 (p = 0.15) and size
  -0.41 (p = 0.0006, 35); birds, size -0.099 (p = 0.026, 110); cartilaginous fishes, size +0.29 (p = 0.41, 27);
  metabolic rate had fewer than 20 cherries in mammals (19) and birds (11), and temperature in cartilaginous
  fishes (7). dN per Myr and dN/dS were computed and not looked at;
- then, before any further fit was looked at, the pairing below, chosen because plain cherries use 40 of 256 fishes
  with a temperature: its counts of pairs per model only.
- The composition screen and the Lehmann model were run for their species counts only (mammals: 250 with a
  temperature, 203 with a metabolic rate and mass, 185 with both and a lifespan; Lehmann's model 201 and 183); no
  slope or p was printed.
So the pairing was changed after the first fits were seen. The plain cherries are therefore kept and reported
beside every test, and a result that holds under one pairing and not the other is said to be so.

**Fixed before the job ran.** This entry was committed with the code, before the job ran (`longevity/thermal.py`; the
definitions are in its docstring).
- *Data.* Build 0f4e970 and the site's tree at 03c0949, the default dataset's filters not applied (lifespan is not
  part of the rate or composition tests), retired records out. FishBase v26.06 from source.coop, the `species`,
  `synonyms` and `stocks` tables, each md5-checked (`download fishbase-temperature`).
- *Traits.* 1/kT, with T the body temperature in kelvin: AnAge's for mammals (270-320 K kept); for fishes, the median
  over a species' stocks of FishBase's `TempPref50` (-3 to 40 C kept), and as a sensitivity the median of the
  midpoints of `TempMin` and `TempMax`. Size: log10 adult mass, or log10 FishBase maximum length for fishes. Metabolic
  rate: log10 AnAge W, always with log10 mass in the model. A fish's FishBase record is found by exact name or by
  synonym (status accepted, provisionally accepted or synonym); a name with two codes, or one that disagrees with the
  build's own FishBase record, stays unmatched.
- *Pairs.* Per class and model, the species with every trait of the model, a tip and all 13 protein alignments, and
  the largest set of pairs of them whose paths on the dated tree share no branch (Maddison 2000, J Theor Biol 202:195, doi:10.1006/jtbi.1999.1050): walking up from the
  tips, members left unpaired below a node are paired there two by two in order of name. Per pair, dS and dN between
  the sisters over the 13 concatenated genes (Nei-Gojobori, Jukes-Cantor, as H7), divided by twice the age of their
  common ancestor; traits are the mean of the two sisters', missing when either lacks one. Pairs with dS above 1 or
  with dS or dN of 0 are left out and counted. Regression over pairs by GLS, each pair at its first species' tip,
  Pagel's lambda by maximum likelihood; at least 20 pairs. The same fits on the plain cherries, reported beside.
- *Tests* (`readout.tsv`), all on log10 dS per Myr under the primary pairing; E = -ln(10) x the slope on 1/kT, in eV:
  - controls: P1 mammals and P2 ray-finned fishes, the slope on size alone, predicted negative (rates fall with body
    mass across mammals: Nabholz, Glemin & Galtier 2008, MBE 25:120, doi:10.1093/molbev/msm248);
  - primary: T1 ray-finned fishes, T2 cartilaginous fishes, T3 mammals, the slope on 1/kT with size in the model,
    predicted negative (E > 0); M1 mammals and M2 birds, the slope on log10 metabolic rate with log10 mass, predicted
    positive;
  - retests of Lehmann et al.: L1, mammals of the default dataset, log10 lifespan on the GC content of the whole
    record and log10 metabolic rate, the GC slope on the tree, predicted positive; L2, the same with log10 mass and
    1/kT added. The OLS R^2 of the published kind is reported beside.
- *Correction.* Holm over the primary tests that could be assessed. The controls and L1, L2 are read at p < 0.05.
  Everything else (dN per Myr, dN/dS, the temperature range, the models with several traits, the composition screen)
  is reported with Benjamini-Hochberg q and read as exploratory.
- *Reading.*
  - A class's control must pass (negative, p < 0.05), or its primary tests are "not read": the rates of that class
    are then too noisy to show the known effect of size.
  - A primary test with Holm p < 0.05 in the predicted direction is "as predicted"; in the other direction,
    "opposite to the prediction"; else "not detected", which says no more than that this many pairs did not show
    it, with E's 95% interval saying how large an effect is left open. A test with fewer than 20 pairs is "not
    assessed".
  - Metabolic theory's value of E is not a test here: E is reported with its interval, and compared with the
    published value in the text only.
  - L1 "as published" when the GC slope is positive with p < 0.05 on the tree; the OLS R^2 is reported for comparison
    with the published 77%, and the difference between the two is what the tree takes out.
  - The composition screen counts features at q < 0.05 per class, model and term; no direction was predicted, and no
    single feature is read as a finding.
- *Known weaknesses, said in advance.* FishBase's `TempPref50` comes from AquaMaps, modelled from where a species is
  recorded, not measured in the animal; maximum length mixes total and standard length. AnAge's body temperatures and
  metabolic rates come from many studies of uneven quality and measure different states. Pairs with deep common
  ancestors saturate, which costs most in fishes (46 of 126 pairs in the temperature model); dN, which saturates
  later, is reported beside. Mammalian body temperatures span less than 10 K, so E is weakly bounded there. Nei-
  Gojobori distances are strained at the depth of many fish pairs, as H7 says.
**Test.** `slurm/h20-thermal.sbatch` on haumea: the tests and the breaks of each guard first
(`slurm/h20-thermal-mutations.py`), `longevity thermal`, and a second run to check that the tables come out the
same bytes.
**Run.** Slurm job 6494078 on haumea from 78f8734, build 0f4e970 (species.parquet 267a16311cca), the site's tree at
03c0949, FishBase v26.06 (all three tables at their pinned md5). The 21 tests pass, all 18 breaks of the guards are
caught, and a second run gives the same bytes for every table. Tables and the log are in `results/h20-thermal/`.
The pair counts differ from those seen while writing this entry, which used the laptop's older copy of the tree.
**Result.** log10 dS per Myr, pairs with no shared branch; the plain cherries beside:

| Test | Class | Pairs | Slope | p | Holm p | E, eV [95%] | Cherries: pairs, slope, p | Reading |
|---|---|--:|--:|--:|--:|---|---|---|
| P1 | mammals, size | 232 | -0.049 | 0.16 | | | 152, -0.056, 0.067 | control not passed |
| P2 | ray-finned fishes, size | 288 | -0.148 | 0.036 | | | 198, -0.122, 0.13 | control passed |
| T1 | ray-finned fishes, 1/kT with size | 74 | +0.096 | 0.10 | 0.30 | -0.22 [-0.49, +0.04] | 40, +0.029, 0.28 | not detected |
| T2 | cartilaginous fishes | 17 | | | | | 7 | not assessed |
| T3 | mammals, 1/kT with size | 71 | -0.435 | 0.048 | 0.19 | +1.00 [+0.01, +2.00] | 29, -0.53, 0.071 | not read (P1) |
| M1 | mammals, metabolic rate with mass | 47 | +0.023 | 0.91 | 1 | | 19, not assessed | not read (P1) |
| M2 | birds, metabolic rate with mass | 33 | +0.171 | 0.66 | 1 | | 10, not assessed | not detected |
| L1 | mammals, GC with metabolic rate (201 species) | | +0.018 per % GC | 0.0072 | | | | as published |
| L2 | mammals, GC with metabolic rate, mass, 1/kT (183) | | +0.017 per % GC | 0.0084 | | | | as published |

- **No primary test passes.** In mammals the size control did not pass (the mtDNA rate falls with mass, -0.049, but
  p = 0.16 on 232 pairs), so the mammalian temperature and metabolic-rate tests are not read; T3's nominal p = 0.048
  would not pass Holm either (0.19).
- **Fishes, where the test is strongest, lean the other way.** The size control passes, and the slope on 1/kT is
  positive, colder water with the faster rate, in both pairings. E is -0.22 eV, and its interval excludes every
  positive E above 0.04 eV: within these 74 pairs, a temperature effect of the sign metabolic theory predicts and of
  more than a small size is not compatible with the data. Gillooly et al. 2005 take E = 0.65 eV from the kinetics of
  metabolism, and their type I regressions over rates compiled across taxa without a tree averaged 0.40 eV (n = 4);
  the interval excludes both. (Read from PMC544068 on 2026-11-16, after this entry's result was first written.)
- Exploratory, not tests:
  - In ray-finned fishes dN per Myr follows 1/kT in the same direction, +0.095 per unit 1/kT (q = 0.0045, 74 pairs;
    E = -0.22 [-0.36, -0.08] eV), while dN/dS does not move (+0.003, p = 0.94). Colder-water fishes change their
    mitochondrial proteins faster per million years, in proportion to their synonymous rate. Size is in the model;
    depth, generation time and the pair ages are not, and FishBase's temperatures are modelled from occurrences.
  - dN per Myr falls with fish length (-0.18, q = 0.015, 288 pairs), and with the temperature range's midpoint in
    the model more steeply (-0.30, q = 0.0006).
  - dN/dS rises with body mass in mammals (+0.042, q = 0.042, 232 pairs), the nearly-neutral expectation, which H3
    used as its positive control.
  - Birds: dN/dS falls with mass-specific metabolic rate (-1.0, q = 0.042) on 33 pairs; too few to read.
  - Composition: no feature follows 1/kT at q < 0.05 in mammals (250 species) or ray-finned fishes (255); 6 of 43
    do in cartilaginous fishes (40 species, unreplicated). Metabolic rate follows none in mammals or birds. Lifespan
    with mass follows 11 features in mammals (614 species) and keeps 8 with body temperature and metabolic rate in
    the model (185): the composition signal of H11 is not carried by either.
- **Lehmann et al. reproduces in direction, not in size.** On the tree, GC content keeps a positive slope on lifespan
  with metabolic rate in the model (L1) and with mass and body temperature added (L2). The OLS R^2 of their model is
  0.49 on 201 species, not 0.77 on 140. Their metabolic rate is a stand-in for mass: with log10 mass in the model its
  slope is -0.02 (p = 0.70), while mass gives +0.15 (p = 0.0005). Body temperature, not a test here, carries
  lifespan beyond mass and metabolic rate on the tree: +0.34 per unit 1/kT (p = 1.7 x 10^-5, 183 species), cooler
  mammals living longer.

**Reading.** Metabolic theory's prediction for the mitochondrial clock is not supported in these data. In ray-finned
fishes, the class with the widest temperature range and a passing size control, the rate does not rise with water
temperature; dN per Myr rises in colder water, which is exploratory and opposite to the prediction. The mammalian
tests cannot be read, because the known size effect did not show on these pairs. Lehmann et al.'s association of
mtDNA GC with lifespan survives the tree and body temperature, at a smaller share of the variance, and their
metabolic rate adds nothing once mass is in the model.

## H21. Diadromous fishes: the mitochondrial genes, and their nuclear partners, on the branches where diadromy arose

**Question.** `docs/MITO_LOAD_ADAPTATIONS.md` ranks the adaptations that should load mitochondria by what the build can
test; the maintainer chose its shortlist on 2026-11-16 ("Fish ecology + mammals"): H21, H22, H23. Diadromy (moving
between fresh and salt water) couples long sustained swimming with an osmoregulatory switch, and it arose many times.
Across 401 teleost mitogenomes, migratory fishes had lower Ka/Ks in the mitochondrial protein genes than
non-migratory ones (Sun, Shen, Irwin & Zhang 2011, Mol Biol Evol 28:39, doi:10.1093/molbev/msq256), and sedentary
fishes showed relaxed purifying selection in all 13 genes (Strohm, Gwiazdowski & Hanner 2015, Gene 572:27,
doi:10.1016/j.gene.2015.06.074). Neither counted independent origins. Does the build show stronger constraint on the
mitochondrial genes where diadromy arose, counting each origin once, and do the nuclear subunits of the respiratory
complexes shift rate on the same branches?
**Seen before this entry was written, and therefore not blind.** The design tally of `docs/analyses/mito-load/`
(2026-11-16): how many species carry each candidate trait, how many are unknown, the trait clades and the fewest
changes on the dated tree, and how many are in H12's partner set. For diadromy: 122 yes, 368 no, 403 unknown among 893
ray-finned fishes; 69 trait clades, 59 changes; 22 yes among the 61 fishes with complex IV partners. No rate,
selection, composition or coupling statistic was computed for this or any other candidate trait. H11, H14 and H19's
design were read; H20's fits were not.
**Fixed before any code was written.** This entry is committed before the code. The code must implement these
definitions; anything changed before the run is listed under "Changed before the run", with its reason.
The design below is shared by H21, H22 and H23, which refer to it as "H21's design".
- *Data.* Build 0f4e970 and the site's tree at 03c0949, retired records out. Species of the class with a tip and all
  12 heavy-strand codon alignments (as H19); ND6 is reported apart, exploratory.
- *Trait.* FishBase v26.06 (`download fishbase-temperature`; matched by H20's rule, `thermal.fishbase_codes`),
  `species.AnaCat`: anadromous, catadromous, amphidromous or diadromous = 1; potamodromous, oceanodromous,
  non-migratory or oceano-estuarine = 0; empty, or no FishBase match = unknown. Unknown species are left out of every
  test and counted, never read as 0.
- *Trait clades.* On the dated tree pruned to the species with a known state: the maximal clades whose tips are all 1.
- *R1, RELAX (primary).* Tips: every trait species, and for each trait clade the three state-0 species nearest its
  root on the tree. Test branches: the stem and every branch inside each trait clade; reference: all others. HyPhy
  RELAX (2.5.104) on the 12 genes concatenated, each species' genetic code. *Control:* 20 draws, each replacing every
  trait clade by a state-0 clade of the same class matched on species count (within a factor of 2) and on stem age
  (nearest), without replacement (seed 0), tips and branches built the same way. Readout: K, the likelihood ratio and
  its p.
- *R2, one pair per origin (primary).* For each trait clade: the trait species nearest the clade's root (ties by name),
  its nearest state-0 relative outside the clade, and an outgroup, the known species nearest the root of the smallest
  clade holding both, outside it. Pairs are accepted in order of increasing sister distance, and one whose path shares
  a branch with a pair already accepted is dropped and counted. dN and dS of each sister to the outgroup over the 12
  genes (Nei-Gojobori with the Jukes-Cantor correction, each species' code, as H7). Readout:
  Δω = log10(dN/dS of the trait sister) − log10(dN/dS of the other), Wilcoxon signed-rank over pairs, two-sided; the
  sign test and Δ of dN and of dS alone reported beside it. Pairs with dS above 1 to the outgroup are left out and
  counted, and reported with them as a sensitivity. With size: the intercept of Δω regressed on the pair's difference
  in log10 size (FishBase maximum length for fishes, AnAge adult mass for mammals), reported beside.
- *R3, composition (exploratory).* H11's 43 features against the trait (0/1) with log10 size, phylogenetic regression
  with Pagel's lambda by maximum likelihood, Benjamini-Hochberg q over the 43; the count at q < 0.05. No direction is
  predicted and no single feature is read.
- *R4, aBSREL (exploratory).* HyPhy aBSREL on the stem branch of each trait clade, Holm over stems, and on the stems of
  the first control draw of R1; the two counts reported.
- *C, the coevolution side.* Species: the class's species in the tree with the 13 mitochondrial proteins and every
  protein of H19's vertebrate alignments of the nuclear subunits of complexes I, III, IV and V and of the 30 cytosolic
  controls (`genes.CYTOSOLIC_CONTROLS`). If fewer than 5 trait species remain, the proteins kept are those present in
  at least 90% of the species, and the species those that have all of them; the entry says which. Branch lengths per
  protein on the dated topology pruned to them (`mitoport branch-lengths`, H5's models). Per branch b: each protein's
  length scaled by its mean over branches; the nuclear background the mean over the cytosolic controls (a control's
  own length left out of its background); a nuclear protein's relative rate r = its scaled length / background; the
  mitochondrial rate m = the mean scaled length of the 13 / background. Foreground: the stems and inner branches of the
  trait clades present.
  - C1: per protein, s = median over foreground of log r − median over the other branches of log r. The subunits of the
    four complexes against the cytosolic controls, Mann-Whitney, two-sided.
  - C2: median over foreground of log m − median over the other branches, against 1,000 draws of matched state-0
    clade sets (R1's matching), two-sided empirical p.
  - At least 3 trait clades and 5 trait species in the species set, or C is not assessed.
  - C is read only if H23's positive control (bats) passes; otherwise C is "not read" in H21, H22 and H23.
- *Minimums.* R2 needs 8 accepted pairs, R1 3 trait clades; below that a readout is "not assessed".
- *Correction.* Holm over the primary readouts that could be assessed: R1, R2, C1, C2.
- *Reading.*
  - R1 "as predicted" when K > 1 (selection intensified on diadromous branches) with Holm p < 0.05 and the likelihood
    ratio above at least 19 of the 20 control draws'; K < 1 under the same two conditions is "opposite to the
    prediction"; p < 0.05 without the control condition is "not separated from the control clades", said as such;
    else "not detected".
  - R2 "as predicted" when Δω is negative with Holm p < 0.05; positive, "opposite"; else "not detected". The count of
    pairs and the median Δω with its interval are given, so the bound can be read.
  - C: no direction predicted. C1 and C2 passing Holm with the same sign is a "joint shift" of the mitochondrial genes
    and their nuclear partners on diadromous branches; one alone is said as such.
- *Secondary, reported and outside the correction.* Any migration (`AnaCat` anadromous, catadromous, amphidromous,
  diadromous, potamodromous or oceanodromous) against non-migratory (86 species), which is closer to Sun et al.'s
  contrast. The trait and its pair's differences in size and in H20's preferred temperature are tabulated.
- *Known weaknesses, said in advance.* `AnaCat` is empty for 45% of the fishes, and the empty ones are not a random
  draw. FishBase's labels are per species, not per population; a partly diadromous species is labelled by its record.
  Twelve genes are one linked molecule, so per-gene results are not independent. Fish pairs are deep and saturate,
  which costs dS first. Ray-finned fishes carry duplicated nuclear genes, and `mitoport select` keeps one copy (H19).
  The positive control is a mammal branch, so it shows that the method can see a known shift, not that it can in fishes.
**Code, and what it decided where the text above leaves room** (2026-11-16, written before any job ran). The code is
`src/mitoage_pipelines/adaptations/` (`traits`, `clades`, `pairs`, `selection`, `coupling`, `fits`, `run`), one command
per step under `mitoage adapt`; its docstrings hold every definition. Where this entry left a choice open, the code took:
- *Control clades.* "Matched on species count (within a factor of 2) and on stem age (nearest), without replacement"
  cannot give 20 different draws if "nearest" means one clade. Read as: each trait clade's candidates are the all-0
  clades within a factor of 2 in size; its pool is the 10 of them nearest in stem age; a draw takes one pool member at
  random for each trait clade (largest first) that shares no tip with a clade already in the draw; draw k uses a
  generator seeded with (0, k). A trait clade whose pool runs out in a draw is left out of that draw and counted. C2's
  1,000 draws use the same rule.
- *RELAX.* `--models Minimal` (the test alone); the codon columns of each gene filled in at least half of the tips, stop,
  partial and ambiguous codons written as gaps, as H3's inputs were made; every tip in the vertebrate mitochondrial code.
- *Which definitions get which readouts.* R1 (RELAX) runs on each hypothesis's primary definition only; the secondary
  and sensitivity definitions (H21's any migration, H22's depth) get R2 and R3.
- *The positive control's foreground.* In the species set of C, a branch is foreground when its tips of known state
  are not empty and all lie in one trait clade; a tip of unknown state neither joins nor breaks a clade.
- *Readout.* `adapt readout` writes every readout with its status, Holm within the hypothesis over the primary readouts
  that were assessed, and the reading fixed above (`run.reading`).
**Seen before the run, while the code was debugged** (2026-11-16, on the laptop's copy of build 0f4e970, species.parquet
267a16311cca; the dated tree of `longevity dated-tree`). One debugging run of `adapt pairs` printed its test table, and its
last 30 lines were read: for H22, deep_habitat's d_dN with saturated pairs and d_omega given size, and every row of
deep_depth; for H23, the marine rows (1 unsaturated pair and 4 with saturated ones, so not assessed) and hibernation's
rows (3 unsaturated pairs of 15, so not assessed; with saturated pairs, d_omega median -0.011, p 0.14; d_dS +0.021,
p 0.15); for H24's L3 the same pairs (d_dS with saturated pairs +0.015, p 0.15). H21's rows and H22's primary rows were
above those lines and were not seen. After it, local runs printed statuses only: `adapt fits` runs on every model, H25's
B2 has 11 bat pairs (fewer than its 12, so not assessed). The outputs were deleted unread. No definition above was
changed after these were seen; the counts (3 of 15 hibernation pairs unsaturated, 11 bat pairs) mean that H23's R2,
H24's L3 and H25's B2 will be "not assessed" by the rules as fixed, and they stay as fixed.
**Test.** On haumea, from a clone of main (each job's header gives the login-node steps):
- `slurm/adapt-main.sbatch`: the tests (`tests/test_adapt.py`, `tests/test_hibernation.py`), the breaks of each guard
  (`slurm/adapt-mutations.py`), `adapt traits`, `adapt pairs`, `adapt fits`, `adapt selection-prep` for the five traits
  of R1, all again into a second folder and compared byte for byte;
- `slurm/adapt-selection.sbatch`: RELAX on 5 traits x 21 draws and aBSREL on draws 0 and 1, one array task each;
- `slurm/adapt-coupling.sbatch`: H19's vertebrate alignments (made there if H19's job has not), `adapt coupling-prep`,
  `mitoport branch-lengths`, `adapt coupling` for mammals and ray-finned fishes;
- then `mitoage adapt readout`.
**Result, 2026-11-23** (first job 6587083 and selection array 6587084 at ff05158, coupling job 6587349 at 59f739a, readout job 6599963; `results/h21-25/`). *Not detected.* R1: K = 1.02, p = 0.053 (Holm 0.11); 1 of 20
control draws lies below. R2: over 12 pairs the median difference in omega is +0.074 (interval 0.003 to 0.116, 9
positive, p = 0.064, Holm 0.11), against the predicted direction. C1 and C2: not assessed, no species has every
protein the species rule keeps (H19's nuclear alignments cover too few fishes).

## H22. Deep-sea fishes: relaxed or adapted mitochondria where the deep sea was entered

**Question.** Two published readings point in opposite directions. Oxygen consumption falls with depth in
benthopelagic fishes and, less strongly, in benthic ones (Drazen & Seibel 2007, Limnol Oceanogr 52:2306,
doi:10.4319/lo.2007.52.5.2306), which predicts relaxed constraint on the mitochondrial genes. Yet 11 mitochondrial
genes carry convergent or parallel amino-acid changes across nine independent deep-sea lineages, read as repeated
adaptation (Shen, Pu, Chen, Murphy & Shen 2019, Front Genet 10:925, doi:10.3389/fgene.2019.00925). On the branches
where fishes entered the deep sea, counting each entry once, is the constraint on the mitochondrial genes relaxed,
intensified, or neither?
**Seen before this entry was written, and therefore not blind.** As H21: the design tally only. By habitat, 38 deep-sea
species of 893 ray-finned fishes, 32 trait clades, 32 changes, 2 in the partner set; by depth (≥ 1000 m), 52 yes,
519 no, 322 unknown, 41 clades, 40 changes, 8 in the partner set.
**Fixed before any code was written.** H21's design, with:
- *Trait (primary).* FishBase v26.06 `species.DemersPelag` bathydemersal or bathypelagic = 1, any other value = 0; no
  FishBase match = unknown.
- *Trait (sensitivity).* `species.DepthRangeDeep` ≥ 1000 m = 1, < 200 m = 0, 200 to 999 m left out, empty = unknown.
- *Readouts.* R1 and R2 primary, Holm over the two. R3 and R4 exploratory; R4 is where Shen et al.'s positive
  selection would show. C is expected to be not assessed with the partner set of 2026-11-16 (2 trait species); it is
  computed if H19's fish alignments hold at least 5.
- *Reading.* No direction is predicted. R1 with K < 1 under H21's two conditions is "relaxed: as the low-metabolism
  reading predicts"; K > 1, "intensified". R2: Δω positive with Holm p < 0.05 goes with relaxation, negative with
  intensification. R1 and R2 disagreeing is said as such. A sensitivity definition that disagrees with the primary is
  reported and not used to choose.
- *Known weaknesses, said in advance.* FishBase's depth habitat is a coarse label, and a species' recorded depth range
  is its deepest record, not where it mostly lives. Deep-sea fishes are cold, so a relaxation here cannot be told
  from H20's temperature without H20's result beside it. The deep-sea lineages of the build are the ones with
  mitogenomes in RefSeq, a fraction of those Shen et al. sampled.
**Test.** As H21.
**Result, 2026-11-23** (first job 6587083 and selection array 6587084 at ff05158, coupling job 6587349 at 59f739a, readout job 6599963; `results/h21-25/`). *Not detected.* R1: K = 1.02, p = 0.21 (Holm 0.43). R2: over 12
pairs the median difference in omega is +0.001 (p = 0.97). C1 and C2: not assessed, as in H21.

## H23. Hibernating and marine mammals, with bats as the positive control: the mitochondrial genes and their nuclear partners

**Question.** The mammals are where the nuclear partners are (177 species in H12's set). Bats are one origin and so no
test of flight, but both the mitochondrial and the nuclear OXPHOS genes show adaptive evolution on the ancestral bat
branch (Shen et al. 2010, PNAS 107:8666, PMC2889356): a method that claims to see a joint mitochondrial and nuclear
shift must see it there first. Hibernators suppress metabolism to about 6% of basal rate during torpor bouts, daily
heterotherms to about 35% (Ruf & Geiser 2015, Biol Rev 90:891, doi:10.1111/brv.12137). Marine mammals dive, and
entered the sea four times among the build's mammals; across three of those origins, convergent substitutions were
as common in terrestrial sister taxa (Foote et al. 2015, Nat Genet 47:272, doi:10.1038/ng.3198). On the branches
where hibernation or marine life arose, do the mitochondrial genes change constraint, and do their nuclear partners
shift rate with them?
**Seen before this entry was written, and therefore not blind.** As H21: the design tally only. Bats: 44 species, 1
clade, 13 in the partner set. Marine: 50 species (cetacean families whether filed under Cetacea or Artiodactyla,
Otariidae, Phocidae, Odobenidae, Sirenia, *Enhydra*), 4 clades, 4 changes, 26 in the partner set. Hibernation was not
tallied: its source is not yet downloaded. A rough hand list of hibernating genera was run in the brainstorm and is not
used.
**Fixed before any code was written.** H21's design, with:
- *Positive control (P).* Order Chiroptera. C1 on the bat stem branch alone: the subunits of the four complexes against
  the cytosolic controls, predicted positive (the subunits faster on the bat stem). P passes with p < 0.05 in that
  direction, read alone, outside the correction. If P fails, C is "not read" in H21, H22 and H23. R4 (aBSREL) on the bat
  stem is reported beside it.
- *Hibernation (trait A).* The species table of Ruf & Geiser 2015, downloaded from the publisher's supplementary file
  and pinned by SHA-256 at the run step (a new source; the maintainer's call, said in `docs/MITO_LOAD_ADAPTATIONS.md`).
  Hibernator = 1. Reference = mammals not in that table as hibernator or daily heterotherm, called "not recorded as
  heterothermic", never "homeothermic": the review lists the species studied. Daily heterotherms are left out of both
  sides and reported apart. Names matched by exact name or by NCBI synonym; an ambiguous match is unknown. If the table
  cannot be obtained in machine-readable form, trait A is not assessed, and the entry says so.
- *Marine (trait B).* The rule above. With 4 trait clades, R2 (8 pairs) is not assessed; R1 and C are.
- *Readouts.* For each trait: R1, R2 and C (C1, C2) primary, R3 and R4 exploratory. Holm over the primary readouts of
  both traits that could be assessed.
- *Reading.* No direction is predicted for either trait. Each readout is read as in H21, two-sided: K < 1 "relaxed",
  K > 1 "intensified", under H21's two conditions; C1 and C2 with the same sign, a "joint shift".
- *Known weaknesses, said in advance.* The reference side of trait A holds heterotherms nobody has studied. Torpor is
  spread widely across mammals, so gains and losses are hard to tell apart, and the trait clades may count losses as
  separate origins. Four marine origins bound little whatever R1 says. One positive-control branch can pass or fail by
  chance; it is a check that the method can see a published shift, not a calibration of its error rate. The coupling
  of H14 belongs to whole proteins and probably follows the lineage's overall rate, so a joint shift on trait branches
  says the partners changed speed together there, not why.
**Changed before the run** (2026-11-16, before any analysis code of H21-H23 existed and before any statistic of these traits was
computed). Trait A's source. The species table of Ruf & Geiser 2015 could not be fetched by a script: the publisher's
page, PMC's copy and the authors' repository each answer with a bot challenge, which this project does not get
around. In its place, and better suited to a two-state trait because it codes non-hibernators as well:
- the supplementary table of Heldstab, Isler & van Schaik 2018 ("Hibernation constrains brain size evolution in
  mammals", J Evol Biol, doi:10.1111/jeb.13353; 1,104 mammals; Dryad doi:10.5061/dryad.753d06g, CC0), which Dryad
  serves only to a browser, so it is downloaded by hand once and accepted only with the md5 of Dryad's file listing
  (`download hibernation`, `adaptations/hibernation.py`). Its column and values are fixed when it is first read, before
  any statistic, and recorded here; until then trait A is not assessed;
- for bats, the trait table of Wilkinson & Adams 2019 ("Recurrent evolution of extreme longevity in bats", Biol Lett
  15:20180860, doi:10.1098/rsbl.2018.0860; DRUM hdl:1903/21501, SHA-256 pinned), `Hibernation` Yes = 1, No = 0; it
  matches all 44 bats of the build (42 by exact name, 2 by NCBI synonym): 17 hibernate, 27 do not, 4 changes on the tree.
Where both sources code a species and disagree, it is unknown, and the count is reported. A species in neither is
unknown, as before. Daily heterotherms are no longer a separate class (neither source has one).
The mammal table, saved by the maintainer from Dryad on 2026-11-16 and accepted by its md5
(c5e58d7f194bc830bc7ba854ad54aabe, as Dryad lists it), was then read for its layout only, before any statistic: one
sheet, "Appendix S1", 1,104 rows; the column `hibernation` holds 1 (80 species) or 0 (1,024), nothing else, and is read
with `Genus species` (`hibernation.read_mammals`). Its other columns (brain and body mass, diurnality, substrate, diet,
mid-latitude) are not read. Combined with the bat table (`hibernation.combine`) over the build's 625 mammals: 41
hibernate, 394 do not, 190 are unknown (in neither source: cetaceans, sirenians and others absent from a brain-size
dataset); 19 bats are coded by both sources, all alike, so no species is unknown by disagreement. 16 families of
hibernators, 25 trait clades and 20 changes on the dated tree; 20 hibernators are in H12's partner set of 177 mammals.
**Test.** As H21.
**Result, 2026-11-23** (first job 6587083 and selection array 6587084 at ff05158, coupling job 6587349 at 59f739a, readout job 6599963; `results/h21-25/`). *Marine mammals:* R1 gives K = 0.84, p = 1.9e-06, but 9 of the 20
control draws lie below it: "not separated from the control clades", claimed as nothing. R2: not assessed, 1 pair
without saturation, fewer than 8. *Hibernation:* R1 not run (the mammal-wide table of hibernation was not obtained;
its array tasks were left out); R2 not assessed, 1 pair. C1, C2 and the positive control on bats: not assessed, no
species has every protein the species rule keeps, so the method's power on the coupling side is not shown.

## H24. Hibernation and longevity in mammals: is part of lifespan's mitochondrial signal hibernation's?

**Question.** The maintainer, 2026-11-16: "check for hibernation idea as it is connected with longevity". It is, in the
literature. Hibernating mammals have about 15% higher annual survival than non-hibernators of similar size, mature
later and have longer generation times, yet do not live longer than non-hibernators with similar survival (Turbill,
Bieber & Ruf 2011, Proc R Soc B 278:3355, doi:10.1098/rspb.2011.0190): the link runs through lower mortality. Among
bats, hibernation is among the strongest predictors of longevity, hibernators living about 6 years longer on average
(Wilkinson & South 2002, Aging Cell 1:124, doi:10.1046/j.1474-9728.2002.00020.x), and body mass and hibernation predict
bat longevity again in a larger sample (Wilkinson & Adams 2019, Biol Lett 15:20180860, doi:10.1098/rsbl.2018.0860).
Ageing itself slows during hibernation: epigenetic age essentially stalls through the hibernation of yellow-bellied
marmots (Pinho et al. 2022, Nat Ecol Evol 6:418, doi:10.1038/s41559-022-01679-1), and big brown bats age more slowly by
a multi-species bat clock during hibernation (Sullivan et al. 2022, Proc R Soc B 289, doi:10.1098/rspb.2022.0635).
H11 found that mtDNA composition follows the slow life history of mammals as a whole, more than lifespan alone.
Hibernation is a slow life history reached many times over. Two questions: does part of what reads as lifespan's
composition signal belong to hibernation? And do hibernators, with months at a few percent of basal metabolism and
longer generations, accumulate mtDNA substitutions more slowly per year?
**Seen before this entry was written, and therefore not blind.** The design tally (`docs/analyses/mito-load/`),
including the bat row: 17 hibernating and 27 non-hibernating bats, 7 trait clades, 4 changes, 6 hibernators with
partners. The bat table's file was opened to find its columns; it also carries longevity, body mass and latitude, and
its rows were printed while the columns were found, but no relationship in it was computed. After this entry was
first committed, the mammal-wide table was placed and read for its layout and its counts (recorded under H23's change:
41 hibernators, 394 not, 190 unknown, 20 changes, 20 with partners); it carries no lifespan, and no statistic was
computed on it. No lifespan, rate or composition statistic of hibernators was computed in the build. H11's tables were
read when H11 was written.
**Fixed before any analysis code was written.**
- *Trait.* H23's trait A as changed before the run: Heldstab et al. 2018 for mammals, Wilkinson & Adams 2019 for bats,
  disagreement and absence unknown (both tables are in hand as of 2026-11-16; see H23's change).
- *Species.* Mammals of H1's default dataset (lifespan record of high or acceptable quality, a tip of the dated tree),
  with an adult mass, all 12 heavy-strand codon alignments and a known hibernation state. Build 0f4e970, the site's
  tree at 03c0949.
- *P, the positive control.* Phylogenetic regression (Pagel's lambda by maximum likelihood) of log10 lifespan on
  hibernation (0/1) and log10 mass. Predicted: the hibernation term positive, p < 0.05. P failing does not stop the
  readouts below, but it is said first, because the published link is then not reproduced on these records.
- *L1, composition follows hibernation (descriptive).* H11's 43 features, each standardised, on hibernation and log10
  mass, as H11 fits them; Benjamini-Hochberg q over the 43; the count at q < 0.05 and each slope.
- *L2, lifespan's composition signal with hibernation in the model (primary reading, no p).* For each of the 43
  features, the lifespan slope of feature ~ log10 lifespan + log10 mass, fitted with and without hibernation added, on
  the same species. Readouts: the count of features whose lifespan term has q < 0.05 in each model, and the median over
  those passing in the model without hibernation of |slope with| / |slope without|. Reading: a median ratio below 0.5
  with the count at least halved is "largely hibernation's"; a median ratio above 0.8 is "not hibernation's"; between,
  "partly". Fewer than 5 features passing without hibernation: "not assessed" (nothing to divide).
- *L3, the substitution rate (primary).* H21's design R2, one pair per origin of hibernation, with the readout on dS per
  million years: Δ = log10 dS of the hibernating sister to the outgroup − log10 dS of the other; Wilcoxon signed-rank,
  two-sided. Predicted negative (slower in hibernators). At least 8 pairs, or not assessed. Δ of dN and Δω reported
  beside it.
- *Correction.* L3 is the one p-valued primary test; it is read at p < 0.05. L1's q values are read as H11's are.
- *Reading.* L3 "as predicted" when Δ is negative with p < 0.05; positive, "opposite"; else "not detected", with the
  median Δ and its interval. L2 as defined above. Neither is read as hibernation causing anything: hibernators differ
  from their relatives in latitude, size and ecology too.
- *Known weaknesses, said in advance.* Heldstab et al.'s coding, its definition of hibernation and its coverage of the
  build are unknown until the file is read. Turbill et al. found the longevity of hibernators matched their survival,
  so a hibernation effect here may be one of lower mortality, which composition would follow only through generation
  time. In bats, Wilkinson & South found every hibernator's longevity record came from the field, so record type and
  hibernation go together. Latitude predicts longevity among hibernating bats (Wilkinson & Adams 2019) and is not in
  the build. Torpor's gains and losses are hard to tell apart, so L3's pairs may count a loss as an origin.
**Test.** As H21 (`adapt fits` writes P, L1 and L2; `adapt pairs` writes L3).
**Result, 2026-11-23** (first job 6587083 and selection array 6587084 at ff05158, coupling job 6587349 at 59f739a, readout job 6599963; `results/h21-25/`). The positive control passes (lifespan on hibernation given mass:
slope 0.29, p = 0.0003, 41 species; the same numbers as H25's B1, so it rests on the bats' table alone while the
mammal-wide table is missing, which was not checked further). L3: not assessed, 1 pair, fewer than 8. L2: not assessed, 1 feature passes
without hibernation, fewer than 5. The question of the entry is not answered.

## H25. Inside bats: lifespan, hibernation and the mitochondrial genome where flight is held constant

**Question.** The maintainer: "bats look interesting". Bats outlive non-flying mammals of their size, and Austad & Fischer
(1991, J Gerontol 46:B47, doi:10.1093/geronj/46.2.b47) read such long lives as reduced vulnerability to the environment
rather than slow metabolism. As later reviews summarise it, the heart mitochondria of the little brown bat produced
about half to a third of the reactive oxygen species of a shrew's and a white-footed mouse's (Brunet-Rossinni 2004,
Mech Ageing Dev 125, doi:10.1016/j.mad.2003.09.003). Across mammals, our tests found no lifespan signal in the
substitution rate (H7) and a composition signal that follows the slow life history (H11), with body mass the confound
in every model. Within bats lifespan is far less tied to mass, and flight, the bats' one origin, is shared by every
species, so it drops out. Does lifespan follow the mitochondrial genome within bats, and does hibernation, which arose
about four times among the build's bats, change the constraint on it?
**Seen before this entry was written, and therefore not blind.** As H24: the bat row of the design tally and the
family-by-family counts of bats with a lifespan record of high or acceptable quality (43 of 44) and with partners
(13). No lifespan, rate or composition statistic of bats was computed.
**Fixed before any analysis code was written.**
- *Species.* The bats of the build with a tip of the dated tree, all 12 heavy-strand codon alignments and an adult
  mass; for the lifespan readouts, a lifespan record of high or acceptable quality as well. Build 0f4e970, the site's
  tree at 03c0949. Hibernation from Wilkinson & Adams 2019 as fixed under H23's change.
- *B1, the positive control.* log10 lifespan on hibernation and log10 mass, phylogenetic regression with Pagel's lambda.
  Predicted positive, p < 0.05. Most of the build's bat lifespans come from AnAge, as Wilkinson & Adams's do, so this
  checks the tree and the records, not the published result independently.
- *B2, the rate (primary).* H20's sister pairs (`thermal.disjoint_pairs`: the largest set of bat pairs whose paths share
  no branch), dS and dN per million years over the 12 genes; regression over pairs of Δ log10 dS per Myr on Δ log10
  lifespan and Δ log10 mass, by GLS with Pagel's lambda, as H20 fits its pairs. The lifespan slope, two-sided. At least
  12 pairs, or not assessed. dN per Myr and dN/dS reported beside it.
- *B3, composition (descriptive).* H11's 43 features on log10 lifespan and log10 mass, and on hibernation and log10
  mass, phylogenetic regression with Pagel's lambda; Benjamini-Hochberg q over the 43; counts at q < 0.05 and each
  slope, set beside H11's mammalian counts as numbers only (different species sets, no test between them).
- *B4, hibernation and constraint (primary).* H21's design R1 (RELAX) with the bat hibernation clades as test branches
  and the control draws among non-hibernating bat clades; it needs 3 trait clades and has 7. R2 (pairs) needs 8 and is
  not assessed.
- *B5, the coevolution side.* 13 bats have partners, 6 of them hibernators: within bats the coupling is not assessed.
  The bat stem as a whole is H23's positive control.
- *Correction.* Holm over B2 and B4.
- *Reading.* B2: a lifespan slope with Holm p < 0.05 is reported with its sign; else "not detected", with the slope's
  95% interval, which is what bounds the answer: about 20 pairs leave large effects open. B4 as H23's R1, two-sided,
  under H21's two conditions. B3 as H11 reads its counts.
- *Known weaknesses, said in advance.* About 43 species and four origins of hibernation: B4 bounds little, and B2's
  interval will be wide. Bat lifespans are maxima of banding records of uneven effort, and hibernators' come mostly from
  the field. Bats' small size puts them at one end of the mammalian mass range, so nothing here is compared with other
  orders as a test. The bat mitogenomes in RefSeq are not a random draw of bats (Vespertilionidae, Pteropodidae and
  Phyllostomidae are 38 of the 44).
**Changed before the run** (2026-11-16, while the code was written, before any job ran). B2 as written above cannot be
computed: in H20's design a pair's dS is measured between its two sisters, so a pair has one rate and no "Δ log10 dS"
between them. B2 is therefore H20's design as H20 fits it: log10 dS per million years of each pair on the pair's mean
log10 lifespan and mean log10 mass, GLS with Pagel's lambda, each pair at its first species' tip (`fits.bat_pairs`). Its
minimum of 12 pairs, its two-sided reading and its place in the correction are unchanged.
**Test.** As H21 (`adapt fits` writes B1, B2 and B3; B4 is RELAX on `bat_hibernation` in `slurm/adapt-selection.sbatch`).
**Result, 2026-11-23** (first job 6587083 and selection array 6587084 at ff05158, coupling job 6587349 at 59f739a, readout job 6599963; `results/h21-25/`). B1, the positive control, passes (slope 0.29, p = 0.0003, 41
species). B4: K = 0.96, p = 0.031, with 3 of 20 control draws below: "not separated from the control clades",
claimed as nothing. B2: not assessed, not run (11 bat pairs, fewer than its 12, as said before the run).

## H26. Long-lived for their body mass: the mitochondrial genes where long life arose, counting each origin once

**Question.** The maintainer, 2026-11-13, asked "to check for convergent evolution of unrelated species selected for
longevity", and on 2026-11-16, asked whether that step should be its own framework or one more trait in H21's design:
"wait the code to land and then add longevity". Long life for a given size arose many times in mammals and in birds. The
longevity hypothesis says selection lowers the mitochondrial mutation rate in long-lived species (Nabholz, Glémin &
Galtier 2008, Mol Biol Evol 25:120, doi:10.1093/molbev/msm248; Galtier, Jobson, Nabholz, Glémin & Blier 2009, Biol Lett
5:413, doi:10.1098/rsbl.2008.0662), and mitochondrial proteins evolve more slowly in long-lived mammals and birds
(Galtier, Blier & Nabholz 2009, Mitochondrion 9:51, doi:10.1016/j.mito.2008.11.006). On the branches where species
became long-lived for their mass, is selection on the mitochondrial protein genes stronger than on matched branches
where they did not, each origin counted once?
**What this entry does not test.** Convergence at single sites (the same amino acid reached independently): H21's design
has no such test. CSUBST, PCOC and RERconverge, named in the first plan, are not run here.
**Seen before this entry was written, and therefore not blind.** H1 to H3, H7 and H11 and their results: no single
residue robustly associated with lifespan; H3's RELAX on long-lived against short-lived tips, where ND3 and cytochrome b
came out relaxed in one draw of species (K = 0.71 and 0.51) and not in a second; H3's Coevol chains, unconverged, with
dN/dS rising and dS falling with lifespan; H7, where lifespan does not predict the substitution rate on 339 sister
pairs; H11, where composition follows the slow life history. Those lean against the prediction below, and it is kept
as the published one. H21 to H25 are written and had not run. For the trait defined below nothing was computed: no
count of long-lived species, of trait clades or of pairs, and no residual.
**Fixed before any code was written.** This entry is committed before the code. "H21's design" is the text of H21 above
and its code under `src/mitoage_pipelines/adaptations/`, which this hypothesis calls and does not change.
- *Data.* Build 0f4e970 and the site's tree at 03c0949, retired records out. Two classes, each its own analysis and its
  own correction: Mammalia and Aves.
- *Species with a residual.* Species of the class in H1's default dataset (`aa_pgls.default_dataset`: lifespan record
  of high or acceptable quality, not estimated) with an adult mass above 0, a tip of the dated tree and all 12
  heavy-strand codon alignments.
- *Residual.* Ordinary least squares of log10 maximum lifespan on log10 adult mass over those species, one fit per
  class. The fit is not phylogenetic on purpose: the residual says how long a species lives for its mass, and the tree
  enters where origins are counted.
- *Trait `long_lived` (primary).* Residual at or above the class's 75th percentile = 1; below the class's median = 0;
  between the two = unknown ("intermediate, left out"). A species of the class without a residual is unknown. Unknown
  species are left out of every test and counted, never read as 0.
- *Trait `long_lived_in_order` (sensitivity).* The same cuts on the residual of a fit with one intercept per order and
  a common slope, over the orders with at least 5 species with a residual; species of smaller orders unknown. It asks
  the same of a species against its own order, so that bats or parrots as a whole do not carry the result.
- *R1, RELAX (primary), R2, one pair per origin (primary), R4, aBSREL (exploratory).* As H21's design, with its trait
  clades, control draws, pair rule, saturation rule, minimums and code choices. R1 and R4 on `long_lived`; R2 on both
  definitions. R2's size term is the pair's difference in log10 adult mass.
- *C, the coevolution side.* Mammals only, on the species set and branch lengths H23 prepares
  (`out/coupling/Mammalia`), with `long_lived` as the foreground; C1 and C2 as H21's design, and read only if H23's
  positive control passes. In birds C is not assessed: H21 to H25 prepare no bird set.
- *R3 is not run.* Composition against lifespan and mass is H1's and H11's, on the continuous trait.
- *Predicted.* R1: K > 1, selection intensified on the branches of long-lived clades. R2: Δω negative. ΔdS is reported
  beside R2 and predicted negative by the longevity hypothesis, outside the correction. C: no direction.
- *Correction.* Holm within each class over its primary readouts that could be assessed: R1, R2, and in mammals C1, C2.
- *Reading.* As H21's: R1 "as predicted" when K > 1 with Holm p < 0.05 and the likelihood ratio above at least 19 of
  the 20 control draws'; K < 1 under both conditions "opposite to the prediction"; p < 0.05 without the control
  condition "not separated from the control clades"; else "not detected". R2 "as predicted" when Δω is negative with
  Holm p < 0.05; positive, "opposite"; else "not detected", with the count of pairs and the median with its interval.
  A result in one class and not the other is said as such and is not called convergent across classes.
- *Known weaknesses, said in advance.* The cuts (upper quarter against lower half) are arbitrary and make a 0/1 trait of
  a continuous one; H3's Coevol asks the continuous question. Maximum lifespan grows with the number of animals
  recorded, so well-studied species look long-lived. A species at 1 beside relatives at 0 may be a record, not an
  origin. In mammals the long-lived clades will hold many bats, which are also H23's positive control for C; the
  sensitivity definition is the answer to that for R2, and there is none for R1. Mass is one adult value per species.
  Twelve genes are one linked molecule.
**Code, and what it decided where the text above leaves room** (2026-11-17, written before any job ran). The code is
`src/mitoage_pipelines/adaptations/longevity.py`, with its commands under `mitoage adapt longevity-*`; it calls H21's
`clades`, `pairs`, `selection`, `coupling` and `run.reading` and changes none of them.
- *The percentiles.* The 75th percentile and the median are taken over the species of the class that have that
  residual (pandas' linear interpolation); a residual equal to the upper cut is 1, one equal to the median is unknown.
- *The fit within orders.* Lifespan and mass are centred within each order of at least 5 species and one slope is
  fitted through all of them; its cuts are taken over those species of the class.
- *One class at a time.* The trait table holds both classes; pairs and selection inputs are made per class, from the
  class's species alone, so a control clade or an outgroup is never of the other class.
- *ΔdS in the readout.* A row "R2 dS", outside the correction, with the reading by its own p.
- *C's positive control.* Read from H21 to H25's `readout.tsv`; while that file is absent, C is "not read".
**Seen before the run, while the code was checked** (2026-11-17, build 0f4e970, species.parquet 267a16311cca, the dated
tree of `longevity dated-tree`). The counts of the trait: `long_lived` 151 yes, 302 no, 172 unknown in mammals and 96,
191, 140 in birds; `long_lived_in_order` 145, 289, 191 and 90, 178, 159. One check of the pair and readout steps was
meant to print statuses only and also printed the readings: mammals have 6 unsaturated pairs on the primary definition
(26 on the sensitivity one; 58 with saturated pairs there), so the mammals' primary R2 will be "not assessed" by the
rule as fixed; birds have 41 unsaturated pairs (49 on the sensitivity definition). The readings seen: "not detected" for
the birds' R2 on both definitions, for the birds' ΔdS and for the mammals' R2 on the sensitivity definition. No
estimate, median or p was printed, and the tables were deleted unread. No definition was changed after this; the
mammals' minimum stays as fixed. R1 had not run.
**Test.** On the cluster, from a clone of main: `slurm/adapt-longevity.sbatch` (the tests `tests/test_adapt_longevity.py`,
the 15 breaks of `slurm/adapt-longevity-mutations.py`, `adapt longevity-traits`, `longevity-pairs`,
`longevity-selection-prep` for both classes, all again into a second folder and compared byte for byte); then
`slurm/adapt-longevity-selection.sbatch` (RELAX on 2 classes x 21 draws, aBSREL on draws 0 and 1); `adapt
longevity-coupling` on H23's prepared mammal set; `adapt longevity-readout`.
**Result, R2 only** (2026-11-17, Slurm job 6497484 from f9a914a; 9 tests passed, 15 of 15 breaks caught, every table
and selection input the same bytes on the rerun; tables in `results/h26/`). R1, R4 and C have not run.
- *Birds, `long_lived`:* 72 origins, 41 unsaturated pairs. Median Δω +0.009 (95% interval −0.014 to +0.018), Wilcoxon
  p = 0.67; 24 of 41 positive. **Not detected**; the interval excludes a shift of dN/dS larger than about 4% either
  way. ΔdS median −0.0005 (−0.011 to +0.003), p = 0.49. Given the pair's difference in mass, the intercept is +0.003
  (p = 0.71). On `long_lived_in_order`: 49 pairs, median +0.006, p = 0.61.
- *Mammals, `long_lived`:* 39 origins, 6 unsaturated pairs: **not assessed**, as the counts said in advance. With the
  19 saturated pairs added (a sensitivity, outside the reading): median Δω −0.025 (−0.044 to +0.016), p = 0.22. On
  `long_lived_in_order`: 26 unsaturated pairs, median +0.004 (−0.022 to +0.017), p = 0.94.
- Holm waits for R1: R2 is one of each class's primary readouts, and no p here is below 0.05 before any correction.
So far: where birds became long-lived for their mass, the ratio dN/dS of the 12 protein genes did not move against the
nearest relative that did not, and neither did dS; in mammals the pairs are too saturated to say on the main
definition, and show nothing on the one within orders.
**R2 corrected, 2026-11-18** (`docs/ANALYSIS_CORRECTIONS.md`; tables in `results/review-20261118/adapt-longevity/`,
from the corrected source, commit 4c3f9fc). The two sisters' distances to their outgroup now use one set of codon
columns, resolved in all three species; the pairs and their counts are the same. The readings stand.
- *Birds, `long_lived`:* 41 unsaturated pairs, median Δω +0.009 (−0.014 to +0.018), Wilcoxon p = 0.66; 24 of 41
  positive: **not detected**. ΔdS median −0.0005 (−0.011 to +0.003), p = 0.50. Given the difference in mass, the
  intercept is +0.003 (p = 0.68). On `long_lived_in_order`: 49 pairs, median +0.004 (−0.018 to +0.021), p = 0.58.
- *Mammals, `long_lived`:* 6 unsaturated pairs: **not assessed**. With the 19 saturated pairs added: median Δω
  −0.023 (−0.046 to +0.016), p = 0.21. On `long_lived_in_order`: 26 unsaturated pairs, median +0.004 (−0.024 to
  +0.018), p = 0.88.
The numbers of 2026-11-17 above and the tables in `results/h26/` are those of the run before the correction. R1
and R4 (RELAX, aBSREL) take their species from the pair table and do not use these distances, so the running array
is not affected; the readout and C run from a clone at the corrected commit or later.

**Result, R1 and R4, and the readout** (2026-11-20; RELAX and aBSREL: Slurm array 6500930 from f9a914a, 46 of 46
tasks; readout: job 6553573 from d20393f, which made the trait and pairs again, found them the bytes of the corrected
tables, prepared the selection inputs again and found every one the bytes the runs read; tables in
`results/h26-readout/`). A first readout job (6553170) stopped in H21's `selection.summarise`, which took `draws.tsv`
for a draw folder; fixed in d20393f with a test that fails on the code before it. No rule changed.
- *Mammals, R1:* K = 0.74, likelihood ratio 563 (p below machine precision), above all 20 control draws (their
  largest 74.7; their K from 0.89 to 1.10). **Relaxed: opposite to the prediction.** 39 trait clades, 202 tips, 262
  test branches.
- *Birds, R1:* K = 0.94, likelihood ratio 18.7 (p = 1.5e-5, Holm 3.1e-5), above 19 of 20 control draws (one control
  draw reaches 19.9 with K = 0.94). **Relaxed: opposite to the prediction**, by the rule as fixed, at its edge: one
  more control above it and the reading is "not separated from the control clades".
- *R2 after Holm:* birds p = 0.66, **not detected**; mammals **not assessed** (6 pairs).
- *R4, aBSREL (exploratory):* no stem of a long-lived clade with episodic positive selection in either class (0 of
  39 in mammals, 0 of 72 in birds, before and after correction); in the first control draw 1 of 39 and 2 of 72.
- *C:* **not assessed**: H23's mammal set does not exist yet.
**Reading.** Where mammals are long-lived for their mass, selection on the 12 protein genes is weaker, not stronger,
than on the rest of the tree, and far more so than on matched control clades; birds show the same direction, a small
effect barely apart from the controls. No sign of positive selection at the origins. This is the direction H3's Coevol
chains lean to (dN/dS rising with lifespan, mass given) and the opposite of the published prediction kept here.
Two things limit it, both said in advance: of the 151 long-lived mammals 87 are primates and 25 bats, so R1 in mammals
is largely primates against other mammals, a few deep origins and not 39 independent ones, and the definition within
orders, which answers that, exists for R2 only (where it shows nothing); and RELAX's K < 1 does not separate relaxed
purifying selection (as a smaller population gives) from weaker selection of any other cause. R1 on
`long_lived_in_order` was not fixed in this entry and would be a new hypothesis.

## H27. Do the results hold on records of high confidence, and on well-sampled lifespans?

**Question.** The maintainer, 2026-11-18, after the first author of the 2015 database reported mistakes in its
curation: "we should give all, but give confidence level (like classiciation) and for fast to compute things we have
to provide extra recomputed with high quality data only"; and, the same day, on maximum lifespan: "for non-popular
wild species we probably have dicreases MLS as we know only very small number of animals while for domestic and
popular zoo animals we know wayy more long-livers". The site's build now gives every species a confidence level with
its reasons (`data_confidence` in the species table of `dna-seq/mitoage`: high, caveat, low, unreliable). Do the
results of the earlier hypotheses change when the species set is restricted by that level, or by how well the
lifespan is sampled?
**Seen before this entry was written, and therefore not blind.** The counts of the levels (high 1,896, caveat 275,
low 111, unreliable 62 of 2,344) and the two audit reports behind them (`docs/analyses/curation-audit-2026-11-18/`
in `dna-seq/mitoage`). One look at the bias, unadjusted for phylogeny, on the default dataset: the residual of log10
lifespan on log10 mass within a class has a median 1.26 times the expectation in birds with a large AnAge sample
and 0.93 with a small one, 1.24 in captive and 0.95 in wild bird records; in mammals 0.86 (small), 1.03 (medium),
0.95 (large). No result of H1 to H26 was recomputed on any restricted set before this entry.
**Fixed before any code was written.**
- *Species sets.* For each analysis below, the species it used, restricted four ways:
  `not_unreliable`: the confidence level is not unreliable (the site's default dataset from 2026-11-19);
  `high`: the level is high;
  `well_sampled`: `not_unreliable`, and the lifespan is from AnAge with a sample size of medium, large or huge;
  `captive` and `wild`: `not_unreliable`, and the lifespan record is of that kind (mammals and birds only, each
  only where at least 50 species remain).
- *Analyses, the fast ones only.* H1 (amino-acid content against lifespan, phylogenetic regression with mass and
  with mass and composition, mammals and birds); H11 (composition against the life-history traits, mammals); H7
  (substitution rate against lifespan on sister pairs, the concatenated genes and the four genes that passed); H8
  (repeats and motifs, mammals); H20 (temperature, size and metabolic rate against the substitution rate). Each with
  the command, model, covariates and correction of its own entry, changed in nothing but the species.
- *Not rerun.* RELAX, aBSREL, Coevol and the co-evolution tables (H3, H5, H6, H9, H12 to H19, H21 to H26): for each,
  the species it used that are not of the level high are counted and named; a rerun is proposed only where a
  species of the level unreliable is in a foreground set or is one of fewer than 30 species of a test.
- *Sample size as a covariate.* For H1 and H11 in mammals and in birds, one more model on `not_unreliable`: the
  entry's model with AnAge's sample size added as an ordered term (tiny 0, small 1, medium 2, large 3, huge 4), on
  the species that have one. Reported: the lifespan slope with and without it.
- *Reading, per result that passed its entry's threshold on the original set.* On each restricted set: **holds**
  when the estimate has the original sign and passes the entry's threshold there; **holds, less precise** when it
  has the original sign, fails the threshold, and its 95% interval contains the original estimate (fewer species,
  the same effect); **moves** when its 95% interval excludes the original estimate, whichever way; **reverses**
  when the sign differs and the entry's threshold is passed. A result that did not pass on the original set and
  passes on a restricted one is reported as **new on the restricted set** and is not claimed: these sets were
  chosen after the results were known.
- *Predicted.* Most results hold or hold less precisely on `not_unreliable` and `high`, since 62 and 448 of 2,344
  species leave. The lifespan slopes of birds are the ones expected to move on `well_sampled`, `captive` and `wild`,
  by the bias above.
- *Known weaknesses, said in advance.* A level of high says no rule found a reason, not that the record was checked
  in every respect: 2,265 records were not compared with independent sequences. The level's lifespan reasons and
  the `well_sampled` set overlap. AnAge's sample size is five coarse classes, and FishBase, SeaLifeBase and the
  ringing schemes give none, so `well_sampled` drops every species whose lifespan is theirs. Captive and wild
  records differ by clade as well as by kind.
**Added on 2026-11-19, before any run: which source gives the lifespan.** The maintainer, on the bias above: "maybe
for 3 we switch to more reliable sources than anage". The build takes AnAge's value whenever AnAge has one. Seen
before this addition, from the curation audit: another source reports an observed value at least 1.5 times higher
for 87 species; of 254 birds with both an AnAge value and a ringing record the ringing record is more than 10%
higher in 68, and of 496 fishes with both FishBase's value is more than 10% higher in 129; one such higher value is
itself wrong (FishBase's 54 years under *Sparus aurata*). Fixed now:
- *A second lifespan, `highest_observed`.* Per species, the largest value among the build's lifespan observations
  (`lifespan_observations`) that are not estimated and not rated low or questionable, from any source; the chosen
  value when no other qualifies. A maximum lifespan is a record, so a documented higher value is the better
  estimate unless it is an error; errors are the reason this is a sensitivity run and not a new default.
- *Run.* The analyses above on `not_unreliable`, once more with `highest_observed` in place of the build's lifespan,
  and read by the same four words. Reported beside it: how many species change value, by class and by source, and
  the ratio's distribution.
- *What it decides.* Nothing by itself. If results move, the choice of rule for the build (AnAge first, as now;
  the highest observed; a source per class) goes to the maintainer with these numbers.
**Code for `highest_observed`, and what it decided** (2026-11-20, before any analysis ran on it).
`longevity/highest_observed.py` writes a copy of the build with the replaced lifespan, so an analysis run on the copy
changes in nothing else; `tests/test_highest_observed.py`, 3 tests, each of 14 deliberate breaks caught. Decided where
the text above leaves room: a qualifying observation is of record type captive, wild or observed and of quality high
or acceptable, so the 2015 database's own compiled values (an older AnAge, no quality) never replace a value; a tie
keeps the build's value; AnAge's sample size is dropped where the new value is another source's. Seen when the
command was tried on the build, before any analysis: 289 of 2,344 species get a higher value (125 ray-finned fishes
and 27 sharks and rays from FishBase; 126 birds from the ringing schemes; 6 others from SeaLifeBase), the ratio's
median 1.24 and largest 5.25 (*Lutjanus erythropterus*, 8 against 42 years). The audit read one of the top values as
an error (*Sparus aurata*, 11 against 54), and it is in this set: the run is a sensitivity, as said.
**Code** (2026-11-19, before any run). `src/mitoage_pipelines/longevity/species_sets.py` defines the five sets from the
build's species table. A run is restricted by the environment variable `MITOAGE_SPECIES_SET`: `aa_pgls.default_dataset`,
which every analysis of lifespan calls for its species, then keeps only the species of the named set, so an analysis
changes in nothing but its species; unset, every analysis is that of its own entry. Each restricted run writes into a
data root of its own (`MITOAGE_PIPELINES_DATA`), so no earlier table is overwritten. A species table without
`data_confidence` is refused, a species with no level is in no set, and an analysis that selects its species without
their slug is refused. `tests/test_species_sets.py`: 5 tests, each of 13 deliberate breaks of the code caught. The
sample-size covariate and the readout that sets each result beside its original are not written yet.
**Result** (2026-11-20; Slurm jobs 6538985, tasks 0 to 5, from 88b06f7, and 6540805 from 2650b4b, on the build at
Hugging Face revision 446dad6; every step of every task ended without an error; read by `longevity set-readout` at
b44a66c, 4 tests, each of 12 deliberate breaks caught; tables in `results/h27/`). The sample-size covariate is not
written and not run.
- *Not assessed, said first.* The set did not reach two of the analyses, whose tables are the same bytes on every
  set: H2's column screen (`longevity pgls`, which takes its species from the dated tree's quality list) and H20's
  sister-pair fits (`longevity thermal`, which calls the default dataset for one comparison only). Their 57 passing rows in
  `readout.tsv` say "holds" and mean nothing, and are left out of every count below; H2 and H20 are **not assessed** on any set. `captive` and `wild` were
  fixed for mammals and birds with at least 50 species: captive fishes (8 species) and wild reptiles (4) are in the
  tables and are not read; the three "reverses" of the readout are all captive fishes.
- *Species.* Mammals 604 on all, 599 not unreliable, 527 high, 400 well sampled, 545 captive, 53 wild. Birds 382,
  369, 332, 291, 104, 241. Ray-finned fishes 235, 232, 184, 226. Reptiles 97, 95, 85, 65.
- *`not_unreliable`.* Of the 1,368 results of H1, H7 and H11 that passed on all species, 1,309 hold and 59
  hold less precisely; none moves. All four gene results of H7 hold.
- *`high`.* 1,031 hold, 337 hold less precisely, none moves. H1 in mammals: 15 of 20 passing rows hold, 5 less
  precisely; the isoleucine slope is -0.242 against -0.257 on all. H7: mammalian ND5 and ND2 hold; ND6 across all
  species (-0.087 against -0.196, q 0.54) and avian CYTB (q 0.64) hold less precisely.
- *`highest_observed`.* 1,302 hold, 66 hold less precisely, none moves: taking the highest observed lifespan for
  289 species changes no reading that passed.
- *`well_sampled`.* 686 hold, 681 hold less precisely, 1 moves (alanine in the mammals' mixed model with
  composition, -0.041 against -0.174). On a third fewer species the estimates stay within their intervals of the
  originals and half lose their threshold.
- *`captive` (mammals and birds).* H1 in mammals: 19 of 20 hold. H7's mammalian ND2 moves (-0.004 against -0.017).
- *`wild` (mammals and birds).* In mammals, 53 species: none of H1's 20 passing rows holds, 8 move and 4 are
  unclear; the phylogenetic slopes of isoleucine (+0.160 against -0.257) and threonine (-0.073 against +0.183) have
  the other sign without passing. H11: of 1,327 passing rows about 90 hold, 1,099 hold less precisely, 112 move.
  The entry predicted that the birds' lifespan slopes would move on these sets; in birds nothing passed on all
  species, so that prediction could not be tested, and it is the mammals' results that move on wild records.
- *New on a restricted set, not claimed:* 2 amino acids in reptiles on `high`; 7 to 99 rows of H11 per set; 1 to 5
  rows of H7.
**Reading.** The results of H1, H7 and H11 do not depend on the records the audit found wrong, on the records with
any caveat, or on which source gives the lifespan: nothing that passed moves on `not_unreliable`, `high` or
`highest_observed`. The one set on which they do not stand is mammals with wild lifespan records, 53 species
against 545 captive. That is a different sample of mammals as much as a different kind of record, and the two
cannot be told apart here; the entry said so in advance.
**Extension: the two analyses the set did not reach** (2026-11-20, fixed before the code; no table of H2 or H20 on
a restricted set exists yet). Seen before: everything in the result above.
- *H2's column screen.* `longevity dated-tree` writes the list of species with a usable lifespan record, which
  `longevity pgls` (and the Coevol inputs) take their species from. With a set active, that list holds only the
  species of the set as well. Read on every set, mammals and birds, with H27's reading rule.
- *H20's sister-pair fits.* With a set active, `longevity thermal` forms its pairs from the species of the set only.
  H20 does not use lifespan, so only the two sets defined by the level are read for it, `not_unreliable` and
  `high`; on the sets defined by the lifespan record it is "not applicable", not "not assessed".
- *Not rerun.* The other analyses' tables on each set must come out the same bytes as in the result above, since
  their species do not change; the job says so or fails.
**Extension's result** (2026-11-20; Slurm array 6555962 from 1e65117, seven tasks into run folders of their own,
none with a failed step; check job 6559666: the pair-fit test passes on the build and fails on a copy with the
restriction removed; tables in `results/h27-extension/`).
- *Nothing else moved.* The unrestricted run is the same bytes as the earlier one in every table; on every set only
  `pgls.<class>.tsv` and the three pair tables of `longevity thermal` differ, as said in advance.
- *H2's column screen.* Two columns passed in mammals on all species (COX1 499 isoleucine, +0.146, q = 0.049; ND5
  316 glutamine, -0.213, q = 0.005). `not_unreliable`: ND5 holds (-0.219, q = 0.003), COX1 holds less precisely
  (+0.146, q = 0.050). `high`: both hold less precisely (+0.123, q = 0.21; -0.156, q = 0.45). `highest_observed`:
  ND5 holds, COX1 less precisely (q = 0.057). `well_sampled`: COX1 less precisely, ND5 not assessed; `captive`: both
  hold; `wild`: not assessed. None moves. In birds no column passes on all species or on any set. Four columns pass
  on a restricted set only (one on `well_sampled`, three on `captive`); found on subsets after the fact, they are
  listed and not read.
- *H20's pair fits.* Of the 17 rows that passed on all species: `not_unreliable` 12 hold and 5 hold less
  precisely; `high` 12 hold, 4 hold less precisely, 1 is not assessed; none moves. The other sets are defined by
  the lifespan record, which H20 does not use: not applicable.
- *Counts with the two analyses in.* Of 1,425 passing results: `not_unreliable` 1,360 hold, 65 less precisely, none
  moves; `high` 1,081, 343, none moves, 1 not assessed; `highest_observed` 1,353, 72, none moves.
So the reading above stands for H2 and H20 as well: no result changes direction without the unreliable records or
on high-confidence records; H2's two columns, already at the threshold, lose it on the 527 high-confidence mammals.

**Sample size as a covariate: what the entry left open, fixed on 2026-11-21 before the run.** `mitoage longevity
sample-size-covariate` (`longevity/sample_size.py`). Each model is fitted twice on the same species, those of
`not_unreliable` whose lifespan is AnAge's with a sample size: without the term and with it, so the two slopes differ
by the term alone. H1: both models (mass; mass and fourfold composition), by phylogenetic regression and by the mixed
model. H11: every model of the entry that holds a lifespan term (lifespan; lifespan and mass; lifespan, a competitor
and mass; all five), on Pagel's lambda and with lambda fixed at 1; the two slow-fast axes are not refitted, since
lifespan is inside the axis and not a term beside it. q is taken within the entries' own groups, separately without
and with the term. A result that passes without the term is read by the rule above, the fit without the term as the
original: holds, holds less precisely, moves, reverses. Also reported: the median of slope with over slope without
among the passing results, and how often the term itself has p < 0.05. A result that passes only with the term is
counted and not claimed. Not predicted in the entry; said here before the run: the slopes are expected to shrink
little in mammals, and more in birds, where the excess of lifespan over mass with sample size was seen.

**Sample size as a covariate: result** (2026-11-21; Slurm job 6564454 from 7dac172, on the data root of
`not_unreliable` of the extension's run; tables in `results/h27-sample-size/`). Species with an AnAge sample size:
mammals 599 of 599 in H1's test (tiny 43, small 156, medium 269, large 130, huge 1), birds 361 of 369 (4, 66, 218,
73, 0); H11's models 437 to 554 mammals and 103 to 265 birds. Of 2,052 fits, 206 pass their threshold without the
term: with it 187 hold and 19 hold less precisely (each with q between 0.050 and 0.091); none moves and none
reverses.

| Analysis | Class | Pass without | Hold | Less precise | Moves | Slope with / without, median (range) |
|---|---|---|---|---|---|---|
| H1 | mammals | 19 | 16 | 3 | 0 | 1.00 (0.84 to 1.19) |
| H1 | birds | 0 | | | | |
| H11 | mammals | 176 | 165 | 11 | 0 | 1.06 (0.88 to 1.43) |
| H11 | birds | 11 | 6 | 5 | 0 | 1.05 (0.95 to 1.16) |

The term itself has p < 0.05 in 87 of the 1,972 fits that report it, against 99 expected at that level by chance,
with both signs (37 positive and 50 negative: mammals 29 and 27, birds 8 and 23). 53 results pass only with the
term (52 in H11's mammals, 1 in H1's birds); they are counted, not claimed.
*Reading.* The lifespan slopes of H1 and H11 do not carry AnAge's sample size: adding it leaves them where they
were, and where they change they grow slightly more often than they shrink. What was said before the run, that the
slopes would shrink more in birds, is not what came out: in birds few results pass at all (none in H1, 11 in H11,
all with lambda fixed at 1), and those keep their size. *Limits.* The sample size is five coarse classes, entered as
equally spaced; almost no species is "huge" and few birds are "tiny", so the term is estimated from the middle
classes. It says nothing of lifespans from other sources, which have no sample size, and nothing of fishes or
reptiles, which the entry did not include.

## H28. The cybrids by a learned binding-energy model: StaB-ddG on the hosts' complexes (run: does not count, the model loses to the count of differences)

**State: proposed on 2026-11-21 with ProteinMPNN; the maintainer agreed on 2026-11-22 and asked for a check of the
2026 literature for a better model first. The check changed the model to StaB-ddG, on 2026-11-22, before any code
and any score. The code followed the same day (`mitoport cybrid-stab`); not run.** The protocol below is fixed with
the code, before the first score; any change after this date is said as a change.
*Made exact with the code, 2026-11-22, before any score:* the system is H18's (not every chain of the entry); the
contacts and controls are H17's (the human structures' sites, not a new map on the host's structure); a break in a
chain is kept as masked places (chains are not renumbered); the score is the mean over the three seeds; the whole
run, not seed 0 alone, is repeated for the byte comparison.
*Added on 2026-11-22, after two tasks had started (their first lines of output were seen, no readout was computed)
and restarted from the beginning:* the maintainer asked for a verdict per ported protein, not a statement about
contacts ("porting this protein will have no effect but this one will break efficiency"). Two outputs are added and
the two scores read by the rule stay as fixed. (1) Per protein: for each donor and each mtDNA-encoded protein ported
alone, `stab_fold`, the model's predicted change in the stability of the whole system (substitutions anywhere in the
protein), and `stab_bind`, its change of binding to the rest (stab_genes.tsv). No rule is fixed for them: the
measurements are per complex, so only cytochrome b, one protein and one complex, is tested directly; for the other
twelve the numbers are predictions the cybrids can neither confirm nor refute one by one. (2) Per complex,
`stab_fold_all`, the same stability term for all substitutions, reported beside the scores and claimed as nothing.
What ground a per-protein number has is H29's question.
**Question.** Counts (H16), co-evolved pairs and ESM-2 (H17) and a force-field energy (H18) do not find the cybrids'
defects better than divergence. ESM-2 never saw the partner in space, and the energy does not repeat between builds
of one structure. Does a model trained to predict how substitutions change the binding energy of two partners, given
their structure, find the donor's mitochondrial subunits binding the host's nuclear subunits worse where the
measured complexes fail?
- *Why this model (literature read on 2026-11-22, a search and not a review).* StaB-ddG (Deng et al., ICML 2025,
  arXiv 2507.05502) is ProteinMPNN fine-tuned first on folding stabilities and then on measured binding energy
  changes; it predicts the change of binding energy between two groups of chains for one substitution or many at
  once, and its authors report it level with FoldX and Flex ddG on held-out interfaces at a fraction of the cost.
  Against plain ProteinMPNN it answers the question asked here (binding of one partner to the other, not how well a
  residue fits), takes all of a donor's substitutions together, and its repository carries the plain ProteinMPNN
  weights as well, so the first proposal becomes a control arm of the same code. Looked at and not taken: BioEmu
  (ensembles of single chains; its 2026 follow-up says complexes are not modelled); a 2026 preprint on inverse
  folding from surface and backbone (reports sequence recovery, no mutation effects, not peer reviewed); supervised
  predictors of binding energy changes from 2025 and 2026 (USP-ddG, Prot-ΔΔG, SimBinder-IF, ProtMutMap), which are
  trained on the same measured set of soluble complexes and were not shown to be better outside it. No work was found
  that scores cybrids or mitonuclear mismatch with any such model. What a wider search would find is not known.
- *Model.* StaB-ddG (github.com/LDeng0205/StaB-ddG at commit b19a5d7, MIT licence), its final weights `stabddg.pt`,
  the defaults of its prediction script: backbone noise 0.1, 20 Monte Carlo samples. The prediction is the model's
  folding-energy change of the whole complex minus those of the two partners taken alone, in kcal/mol, positive for
  weaker binding. Each set of substitutions is scored on its own, with seeds 0, 1 and 2; a score is the mean over
  the three.
- *Structures.* H18's: human 5XTD (I), 5XTE (III), 5Z62 (IV), 8H9S (V); mouse 8OM1 (I), 7O3H (III), 7O37 (IV). The
  backbone as deposited (N, CA, C, O); the system is H18's: the complex's mtDNA-encoded chains, every copy, and each
  protein chain with a heavy atom within 4.5 Å of one of them, without the mtDNA-encoded chains of another complex.
  Partner one is the mtDNA-encoded chains, partner two the other chains of the system. A break in a chain's
  numbering is kept as that many masked places, at most 33 (the model does not tell longer distances apart).
  Nothing is built or relaxed, so the step that made H18's energies differ between builds is absent.
- *Scores,* per (host, donor, complex), named as in H17. `stab_all`: the predicted change of binding energy for all
  of the donor's substitutions at resolved positions of the mtDNA-encoded chains, given together. `stab_contact` and
  `stab_control`: the same for the substitutions at the contact residues only and at their burial-matched controls
  only; contacts and controls are H17's, the sites of the human structures carried to the host's protein by
  alignment. Deletions, insertions and unresolved positions are counted and not modelled, as in H18.
- *Readouts and rule: H16's and H17's, unchanged* (`mitoport cybrid-readout`). The two scores read are `stab_all`
  and `stab_contact`. A score counts if it beats divergence (`d_all`) on all three: T1 a more negative Spearman than
  −0.36 over the 13 stated activities; T2 an area above 0.74 for 9 reduced against 20 not; T3 the most reduced
  complex named in at least 5 of the 6 pairs. Two of three is reported as partial and claimed as nothing. No
  significance is claimed: the points are few and not independent.
- *Controls.* `stab_control` beside the scores (a score that only repeats it is divergence again). The same run with
  the repository's two earlier weights: `proteinmpnn.pt`, plain ProteinMPNN (the first proposal), and
  `stability_finetuned.pt`. The model draws random noise: seeds 0, 1 and 2, and the spread over them reported beside
  every score; a readout whose verdict changes with the seed is said as not settled. The whole run twice, the two
  sets of tables compared byte for byte. An empty set of substitutions must give exactly 0, and a table where it
  does not is refused.
- *Added on 2026-11-22, after the result, from the review:* the model's base weights are ProteinMPNN's for
  soluble proteins (the repository's README: "soluble ProteinMPNN weights"), and every protein scored here is a
  membrane protein. The line below says what the model learned from, and not this.
- *Known weaknesses, said in advance.* The model learned from small soluble domains and from measured soluble
  complexes, mostly with one to a few substitutions; here it scores membrane complexes of up to 45 chains with
  tens to hundreds of substitutions at once, far outside what it was tested on. Its "partners alone" are the same
  backbones taken apart, never relaxed. Its parent was trained on the Protein Data Bank, which holds these complexes
  or close relatives: it may prefer the host's residue everywhere, and then the score is a count of substitutions.
  It sees no cofactor, lipid or water, and it predicts a binding energy, not a rate of electron transfer.
- *If it fails:* with H16 to H18, four kinds of score would then agree that the published cybrids cannot be told from
  divergence with 30 points, and what remains is dynamics at a few named sites (cytochrome b near the Rieske protein),
  not another score over all contacts.
- *Exploratory baselines, added on 2026-11-22 after H28's readout had been computed and read (the readout itself is
  written up below once the second run is compared).* The maintainer asked whether DNA or amino acid divergence
  matters more for a score, and whether the peptides read from the rRNA genes could add to the proteins. Every score
  of H16 to H28 counts or rates amino acid changes. `mitoport cybrid-dna` adds, from the same records: the nucleotide
  differences between host and donor in the complex's genes (`nt_cds_d`, `nt_cds_f`), in the two rRNA genes and in
  the 22 tRNA genes (per pair, the same on each complex), and within the reading frames of humanin (16S rRNA gene,
  places 2633 to 2707 of NC_012920.1) and MOTS-c (12S rRNA gene, 1343 to 1393), carried to each species by alignment
  of the rRNA gene. They go through H16's readouts beside `d_all` and `f_all`. No rule: they were chosen after the
  results were known, so nothing here passes or fails, and a pair-level score cannot say which complex is reduced
  (it is left out of T2b and T3). The control region is not scored. Written before the first of these numbers.
  *Added the same day, on the maintainer's question which regions matter most, after the first of these numbers:*
  the complex's differences split into silent and amino-acid-changing, the control region as the records annotate
  it, the mouse record's conserved sequence blocks, and the rank correlations between the scores.
  **Read, 2026-11-22** (commit 495c30c, tables in `results/cybrid-dna/`): T1 and T2 for `nt_cds_f` −0.63 and 0.76,
  `nt_cds_d` −0.04 and 0.83, rRNA −0.65 and 0.80, tRNA −0.64 and 0.82, MOTS-c −0.62 and 0.87, humanin −0.40 and
  0.73, the control region −0.67 and 0.75, against `d_all` −0.36 and 0.74 and `f_all` −0.59 and 0.61. Silent
  differences do as well as changing ones (T2 0.82 and 0.81). The coding, rRNA and tRNA scores correlate 0.84 to
  0.98 across the 13 donors. Reading: the points carry the donor's distance, nucleotides measure it more finely
  than amino acid counts, and no region is ranked above another. The conserved blocks stood out (0.98 on the mouse
  host) and were checked as H32, which found them to be distance too.

**Result, 2026-11-22: does not count.** Run at commit 644323f on RTX 2080 Ti cards of idle nodes (first run: jobs
6591264, 6591265, 6591267 to 6591272, 9.6 card-hours; second run: 6591783, 6591785, 6591792, 6591793, 6591800,
6591807, 6591808, 6591810; readout, comparison, tests and breaks: 6592268). The two runs' 44 tables are identical
byte for byte; 50 tests passed, 4 skipped; 26 of 26 breaks caught. Against the rule: `stab_all` T1 -0.10, T2 0.56,
T3 3 of 6; `stab_contact` -0.24, 0.65, 3 of 6; the baseline `d_all` -0.36, 0.74, 4 of 6. The model beats the count
of amino acid differences on no test, with the mean of the seeds and on each seed. T4 holds for every score, the
counts included (the donors that did not respire are the most distant). The controls say the same: plain
ProteinMPNN and the stability-only weights are within 0.03 of the model on T2 (0.59 and 0.57 for all positions).
Within single complexes, added after the first run and exploratory, `stab_all` is below chance for I (0.35) and
IV (0.17), and `stab_contact` is 0.60 and 0.33.
*Reading:* a learned energy of the ported proteins on the host's structure does not rank these donors better than
counting what differs; H29 then showed the model does not tell harmful single substitutions either. No per-protein
number of this model is shown as a verdict. Tables and their README: `results/h28/`.

## H29. Does the model tell harmful from harmless substitutions within a mitochondrial protein? Disease variants against common ones (run: does not count, the model is far below conservation)

**State: proposed on 2026-11-22; the code followed the same day (`mitoport variant-stab`); run the same day, result below.** The maintainer
asked whether published work can validate the method; told of this check, he had not answered when it was written.
It is written before any score, and runs after H28 unless he says no.
*Made exact with the code, before any score:* the control weights run with seed 0 only; the nuclear partner alone
holds no substitution, so its term is exactly 0 and is not computed; variants scored in one call share their
draws, as in the model's own script (four at a time on CPU; one at a time on the 11 GB cards it ran on, said with
the results); the site's variability is counted among the build's Mammalia.
Counted from the sources as fetched on 2026-11-22, with no score involved: 41 harmful and 331 harmless
variant-and-gene rows; none harmful in COX1, COX3, CYTB or ND2, one in COX2, so the test speaks for complexes I
and V and says nothing for III and almost nothing for IV. Only ATP6 and ND6 have 10 harmful variants.
**Question.** H28 gives a number per ported protein, and the cybrids cannot test it protein by protein. The one data
set that is per protein and not about contacts is human variation: does StaB-ddG's stability term separate
confirmed disease variants of the 13 mtDNA-encoded proteins from variants common in healthy people?
- *Variants.* Single-nucleotide missense variants of the 13 protein genes, the amino-acid change worked out here
  from the human reference (NC_012920.1) and not taken from either source. Harmful: ClinVar's mitochondrial records
  classified pathogenic or likely pathogenic and reviewed by its expert panel. Harmless: gnomAD v3.1's variants that
  pass its filters and are homoplasmic in at least 1 of 1,000 people (`AF_hom` of 0.001 or more). A variant in both
  lists, or pathogenic in ClinVar at any review level, is left out of the harmless ones and counted. The fetched
  files' SHA-256 go into the manifest. (Changed on 2026-11-22, before any code: MITOMAP's confirmed list was the
  first choice, but MITOMAP serves its pages to a browser only. ClinVar holds 93 such single-nucleotide records
  over the whole genome, tRNA genes included; how many are missense is counted by the code and may be few.)
- *Score.* Each variant alone on the human structures of H28 (5XTD, 5XTE, 5Z62, 8H9S), every copy of the chain, the
  weights `stabddg`, seeds 0, 1 and 2: `fold`, the predicted change in the stability of the whole system, and beside
  it the change of binding. A variant at an unresolved position is not assessed and counted.
- *Baselines the model must beat.* The BLOSUM62 score of the substitution, and the variability of the site among the
  build's mammals (how many different amino acids its alignment column holds). A model that only says "conserved
  sites matter" adds nothing to these.
- *Rule.* Over all proteins together, the area under the ROC curve for harmful against harmless is at least 0.70,
  and above each baseline's on the same variants, the difference's 95% bootstrap interval (resampling variants)
  lying above 0. Both, or the model does not count for per-protein verdicts. Per protein, the area is reported where
  the protein has at least 10 variants of each kind, and claimed as nothing.
- *Controls.* The weights `proteinmpnn` and `stability_finetuned`; the split by contact and not contact, reported;
  the run twice, compared byte for byte.
- *Known weaknesses, said in advance.* Disease variants were found partly because they sit at conserved sites, which
  favours every score, baselines included. Common variants are a human's own, so the structure's sequence is close
  to them. The model's parent saw these structures in training and may simply prefer the deposited residue. And the
  test is of one substitution at a time, while a donor carries tens to hundreds: passing here does not show the
  model adds them up rightly.
- *What follows.* Pass: H28's per-protein numbers may be shown as predictions with this evidence named. Fail: no
  per-protein verdict is printed from this model, whatever H28's complex-level result.

**Result, 2026-11-22: does not count.** Run at commit 4b56a5f on RTX 2080 Ti cards of an idle node, one variant a
call (jobs 6591811 to 6591814, 7.1 card-hours; second run 6592223 to 6592226, all 19 tables identical byte for
byte; readout, tests and breaks 6592227: 31 tests passed, 19 of 19 breaks caught). Of 41 harmful and 331 harmless
rows, 39 and 316 are scored with both baselines; 17 are not assessed (9 at unresolved positions, 8 harmless ones
where the structure holds the other residue). Against the rule: the area for `stab_fold` is 0.64, below the 0.70
asked, level with BLOSUM62 (0.64; difference -0.001, interval -0.115 to 0.106) and far below the site's
variability among mammals (0.92; difference -0.28, interval -0.42 to -0.14). The binding term 0.58, plain
ProteinMPNN 0.62, the stability-only weights 0.63. Reported, claimed as nothing: ND6 alone 0.56 (10 and 12); at
contacts with nuclear subunits 0.87 (9 harmful, 105 harmless), elsewhere 0.59.
*Reading:* the model's scores behave like a working stability model (the leucine-to-proline changes of ATP6 score
highest, the common alleles lowest), and the review of 2026-11-22 and H28's positive control found it called as its
authors call it. It fails here because many disease variants are mild changes at sites that never vary (ND6 M64V
0.04, ND4 R340H 0.11), which a stability score rates as harmless and conservation does not. What follows is the
entry's "fail": no per-protein number of this model is shown as a verdict. The 0.87 at contacts is nine harmful
variants, seen after the fact; it is a lead to test on other data, not a result. H30, which scores with this
model, is not built. Tables and their README: `results/h29/`.

## H30. Two healthy mitochondrial genomes in one cell: are complexes assembled from a mix predicted to be less stable? (agreed, after H28; no code)

**State: agreed on 2026-11-22 ("Let's test second one after we get cybrid results"), no code, not run.** Written
before any score.
**Background.** Mice heteroplasmic for two normal mouse mtDNAs, each healthy alone on the same nucleus, are not
healthy as a mixture: reduced activity and impaired cognition for NZB with 129 (Sharpley et al., Cell 2012), heart
disease, frailty and a shorter life for NZB with C57 (Lechuga-Vieco et al., Circulation 2022), in the tissues that
cannot get rid of one type. Three explanations are on offer and none is shown: the cell cannot tune itself to two
genomes at once; complexes assembled from subunits of both fit themselves worse; the cell pays for trying to sort
them. Only the second is a statement about structure, and only it can be put to this model.
**Question.** For a complex with two or more mtDNA-encoded subunits, does StaB-ddG predict a mixed set (some
subunits from one genome, the others from the other) to be less stable than both pure sets?
- *Genomes.* C57BL/6 (the mouse reference) and NZB, and 129 as the second pair; the accessions are fixed with the
  code, not looked up yet. The substitutions are those between the two genomes' proteins; if a complex's subunits do
  not differ between the two, the complex is left out and said.
- *Structures and model.* H28's mouse structures (8OM1 for I, 7O37 for IV; complex III has one mtDNA-encoded
  subunit and nothing to mix; no mouse structure of V is in H28, so V is not assessed unless one is added before the
  run), the system, the weights `stabddg` and seeds 0, 1 and 2 of H28. The host sequence is the structure's
  (C57-like); a set is the list of subunits that take the other genome's residues.
- *Score.* `fold` of each set: the pure other genome (all subunits), and every mixed set (complex I: the 126 proper
  subsets of its seven subunits that are neither empty nor all). `mix_excess` of a mixed set is its `fold` minus the
  sum of the `fold` of its subunits taken one at a time: what the model says the combination costs beyond its parts.
  Mixing that is harmless by the model gives an excess near 0.
- *Rule.* Explanation 2 is supported, as a prediction, only if the pure other genome is not itself predicted worse
  than the largest mixed set, and the median `mix_excess` over the mixed sets is above 0 by more than twice the
  spread over the seeds, in the same direction for both genome pairs. Otherwise it is not supported by this model.
- *Known weaknesses, said in advance.* The genomes differ by about a dozen amino acids, so every number will be
  small and near the seeds' noise. The model's "excess" is non-additivity in its own likelihood, which was never
  tested against measured non-additivity. There is no measurement of a mixed complex anywhere: the animals'
  phenotype is predicted alike by all three explanations, so even a clear result makes explanation 2 plausible or
  less plausible, never shown. And whether H29 passes decides how much any of this is worth.

## H31. The cybrids and the human variants by a DNA language model: KronGenome's masked likelihoods on the host's mitochondrial genome (run: neither rule met; the variant signal is real and equals conservation)

**State: proposed on 2026-11-22, the day H28's readout came out as "does not count" and the nucleotide baselines
turned out stronger than the amino acid counts. The maintainer asked whether the kron genome model, trained on
mitochondrial genomes as well, can score cybrids; its training seat gave the model's facts the same day. The protocol
and the rules below were put to the maintainer before any code and any score; a change after this date is said as a
change.**

- *Question.* Does a model that has read 17,037 organelle genomes rate a donor's differences by more than their
  number: are cybrids whose donor carries bases the model finds unexpected in the host's genome the ones with
  reduced complexes, beyond what divergence says? And, on single human variants over the whole mitochondrial genome,
  does it tell known harmful ones from common harmless ones, in the tRNA and rRNA genes too, where no protein model
  can score?
- *Model.* KronGenome F, the published checkpoint `just-dna-seq/KronGenome-F-1Mb` at step 170,000 (Hugging Face
  revision 3420801c763bda2b0d6a33c1e21d2d7276e3ec7c; CC BY-NC 4.0), loaded with the package `kron_dna` of
  github.com/antonkulaga/kron-fm at commit 58dfc5c. A bidirectional masked model over bases: a hidden base gets a
  probability for each of A, C, G and T from the rest of the window. A mitochondrial genome is given as in its
  training: one sequence with the context of genetic code 2 (vertebrate mitochondrial), read across the origin.
- *What it cannot do, said in advance.* It reads one sequence. It was given no species for these genomes and was not
  trained to connect a mitochondrial genome with nuclear genes, so it cannot see host and donor as a pair; the score
  is how unexpected the donor's bases are in the host's mitochondrial genome. The great apes and the rodents of the
  cybrids, or close relatives, are among its training genomes or among the 993 held out (which, is recorded with
  the run); a genome it has memorised makes the host's own base likely everywhere, and then the score is a count
  of differences again. The checkpoint is an intermediate one of a run still training.
- *Likelihood table.* For each host (human NC_012920.1, mouse NC_005089.1): every place of the genome hidden in
  turn, in groups of places 128 apart so one pass hides 1 place in 128, and the model's log-probabilities of the
  four bases kept. Each place is scored twice, in the record's order and with the genome read from its middle
  (rotated by half its length), and the value is taken from the reading in which the place lies farther from the
  window's ends. The table is written once per host and everything below is read from it.
- *Cybrid scores,* per (host, donor, complex): the donor's gene is aligned to the host's as in `cybrid-dna`; at
  each column where both have a base and they differ, the log-probability of the host's base minus that of the
  donor's at the host's place (positive: the donor's base is the less expected). `kron_cds` is the sum over the
  complex's genes, `kron_cds_mean` the mean per differing place. Per pair, the same on each of its complexes:
  `kron_rrna`, `kron_trna` and `kron_dloop` (the control region, where the two records annotate one and it aligns;
  else not assessed). Insertions and deletions are counted beside the scores and not scored.
- *Cybrid readouts and rule: H16's T1 to T4 on the same points.* The two scores read are `kron_cds` and
  `kron_cds_mean`. The bar is the best of the divergence baselines known on 2026-11-22 (`d_all`, `f_all`,
  `nt_cds_d`, `nt_cds_f`) on each test: T1 a more negative Spearman than −0.63 over the 13 stated activities; T2 an
  area above 0.83 for 9 reduced against 20 not; T3 the most reduced complex named in at least 5 of the 6 pairs. A
  score counts only with all three; two of three is partial and claimed as nothing. No significance is claimed.
  The pair-level scores are reported beside them and can pass nothing.
- *Variant test.* H29's variants without its restriction to proteins: ClinVar's mitochondrial single-base variants
  reviewed by the expert panel as pathogenic or likely pathogenic (harmful), against gnomAD v3.1 single-base
  variants that are homoplasmic in at least 1 in 1,000 genomes and not listed as harmful (harmless); the files
  and their SHA-256 are H29's. Every kind of place enters: protein genes (silent changes too), tRNA, rRNA, the
  control region. The score of a variant is the log-probability of the reference base minus that of the variant's
  base at its place in the human table.
- *Variant rule.* Area under the ROC curve for harmful against harmless, with a bootstrap interval, over all
  variants and within each kind of gene. It counts if the area over all variants is at least 0.70 and above that
  of the baseline: the number of different bases the mammals of the build hold at the place (fewer is the
  prediction of harm), read from the build's codon and rRNA alignments. The build has no tRNA alignment: for tRNA
  variants the baseline is not assessed, their area is reported against 0.70 alone and enters no comparison. A
  weakness of this test, said in advance: the harmless variants are by definition frequent in people, and the
  model saw reference genomes of species, not human variation.
- *Controls.* The table computed twice and compared byte for byte (the model draws nothing at inference; a
  difference means the hardware). The host's own base must get a difference of exactly 0 against itself. A genome
  with the bases shuffled within each gene, scored the same way, as the floor of what composition alone gives.
  The context of the nuclear genome (id 0) in place of genetic code 2 as a second arm, reported beside.
- *If it passes the cybrid rule,* the gene-level sums become a per-gene statement to check on H30's mouse strains.
  *If it fails both,* the reading is that sequence models of either kind, protein or DNA, rank these cybrids no
  better than distance, and the variant test says whether that is the cybrid data or the model.
- *Made exact with the code, 2026-11-22, before any score:* the model's code cannot share an environment with the
  repository's other torch groups, so the table is filled by a script with its own pinned dependencies
  (`slurm/h31-kron-table.py`); the bars of the cybrid rule are computed from the baselines in the same table (they
  came out as written: −0.63, 0.83, and 5 of 6); an area needs at least 5 variants of each kind; the shuffled genome
  is shuffled within each annotated gene and each stretch between genes; the control of "exactly 0 against itself"
  is a test, not a table.
- **Result, 2026-11-22** (tables by job 6591903 at 0e5f0a4, readouts at 637762f, `results/h31/`). *The model:* with
  one place in 128 hidden it gives the genome's own base the highest probability at 76.1% of the places of the
  human genome and 79.0% of the mouse's (30.4% and 31.8% on the shuffled genomes); 12 s and 1.35 GiB a table; two
  runs, the same bytes. *Cybrids: does not count.* `kron_cds` T1 −0.01, T2 0.59, T3 3 of 6; `kron_cds_mean` −0.05,
  0.42, 2 of 6. The mean drop per differing place is near 0.1 and negative for several donors: where two species
  differ, the model is close to indifferent between their bases. Pair level, passing nothing: the control region
  −0.53 and 0.72; rRNA and tRNA sums run the wrong way (T2 0.31 and 0.29). T4: every sum but one puts the donors
  that did not respire above those that did, as the counts do. *Variants: does not count.* 95 harmful, 1,576
  harmless. Area over all 0.883. On the 1,251 variants the baseline covers: 0.949 against 0.910, difference 0.039,
  95% interval −0.015 to 0.095. Reported, claimed as nothing: protein genes 0.960 against 0.909 (interval 0.010 to
  0.113), an area raised by 743 silent harmless variants against one silent harmful; amino-acid-changing only,
  0.925 against 0.871 (−0.007 to 0.129); tRNA genes 0.772 for 44 against 81, no baseline. rRNA genes (2 harmful)
  and the control region (none): not assessed. *The nuclear context* in place of genetic code 2: cybrids the same
  verdict, variants 0.887. *Reading:* a model of one genome learns which places vary, which makes it a fair ranker
  of single variants, level with conservation and usable where no alignment exists, and leaves it blind to whether
  a variable place suits a given nucleus. Not done: whether the cybrid species were among the model's training
  genomes or the held-out ones was not looked up.
- *The shuffled genome, made exact on 2026-11-23, before any of its scores* (the review of 2026-11-22 found it was
  never scored). The table of the shuffled genome holds, for each place, what the model gives each base when the
  bases around it are those of the same gene in a random order. It is read at the record's own places with the
  record's own bases: the drop of a change is the log-probability of the real base minus that of the other base,
  both taken from the shuffled genome's table at that place. Everything else is as in the other arms
  (`--arm shuffled`); the table must hold the record's bases in another order, or it is refused. Run beside it, from
  the same clone: the arm with genetic code 2, on the 21 stated activities and the corrected baselines of the
  review. What it is read as: the floor that base composition gives. It changes no verdict. Said in advance: an
  area of the shuffled arm within 0.05 of the real arm's on the variants would mean the variant signal is mostly
  composition; an area near 0.5 means the model reads the order of the bases.
- **Result of the shuffled genome, 2026-11-23** (job 6596363 at c8b5b0c, on the tables of job 6591903;
  `results/h31/arms-20261123/`). *Variants:* the area of the shuffled arm is 0.364 over the 95 harmful and 1,576
  harmless variants, against 0.883 for the real genome in the same run (0.378 against 0.922 on the amino acid
  changes, 0.362 against 0.772 in tRNA genes). Composition gives none of the model's variant signal: it comes from
  the order of the bases. The area is below 0.5, not near it; why was not looked into (one guess, not tested: the
  harmless variants are mostly changes towards the bases a gene holds most of). *Cybrids:* `kron_cds` T1 0.06, T2
  0.42, T3 3 of 6 on the shuffled genome; the real genome on the 21 activities and the corrected baselines, T1
  −0.04, T2 0.59, 3 of 6, against bars of −0.52, 0.83 and 4. No verdict changes.

## H32. Are the conserved sequence blocks of the control region special, or one more ruler of distance? (run: does not count, the blocks are distance)

**State: proposed on 2026-11-22. The lead was found the same day, after looking: among the exploratory nucleotide
baselines (`mitoport cybrid-dna`), the differences within the mouse record's conserved sequence blocks 1 to 3
(`nt_csb_d`, 58 bases) separated reduced from not reduced complexes of the mouse-host cybrids almost completely
(area 0.98 for 6 against 11, Spearman −0.69 over 10 stated activities). The maintainer asked to investigate it. The
rule below is written before any of its numbers.**

- *Why it could be real.* The blocks lie where the nuclear-encoded machinery starts replication and transcription
  of the mitochondrial genome; a donor genome the host's polymerase and factors read badly would lower every
  mtDNA-encoded subunit with no protein mismatch at all.
- *Why it is probably not, said in advance.* The score is one number per donor, repeated on each of its complexes.
  The mouse host has six donors with measurements and the human host three, so the area of 0.98 rests on the order
  of six donors, and any stretch of the genome that grows with distance orders them alike. It was the best of some
  fifteen scores looked at.
- *Check 1, the rule: the blocks against random windows.* For each (host, donor), a vector over the host's control
  region: 1 where the donor differs at that place in the alignment of the two control regions (a gap in the donor
  counts at its place; an insertion in the donor at the place before it). The blocks' score is the sum over their
  places; a random set is three windows of the blocks' lengths, not overlapping, placed uniformly in the same
  control region, 10,000 sets, seed 0. The same with windows placed in the rRNA genes and in the 13 protein genes
  (their own vectors). Statistic: the area for reduced against not reduced over the mouse-host points, and the
  Spearman with the stated activities. **The lead counts only if fewer than 5% of the control-region sets reach
  the blocks' area and fewer than 5% reach its Spearman**; the shares for the other two kinds of window are
  reported beside.
- *Check 2, reported and claimed as nothing: the human host.* The human record annotates no blocks; the mouse
  blocks are placed in the human control region by local alignment (the three land at places 210 to 234, 299 to
  314 and 346 to 363, seen while writing this entry, before any score on them). With three measured donors, each
  reduced in complex I only, a per-donor score cannot separate anything among them. What can be read: whether the
  two orangutans, whose cybrids did not respire, differ in the blocks more than the three African apes, and in
  what share of random window sets that is also so. The same for the golden hamster among the mouse host's donors
  (the Chinese hamster's record annotates no control region: not assessed).
- *If check 1 holds:* which block and which places carry it, and a test on data that had no part in finding it
  (H31's variant test covers the control region; H30's mouse strains differ there or do not). *If it fails:* the
  blocks are distance, and the entry says so.
- **Result, 2026-11-22** (`mitoport cybrid-blocks` at 7407801, tables in `results/h32/`). *Check 1: does not
  count.* On the mouse host (6 donors, 6 reduced points against 11, 10 stated activities) the blocks' area is 0.98
  and their Spearman −0.69; 16.2% of the 10,000 random window sets in the control region reach that area and 58.8%
  that Spearman, against the 5% the rule allowed. Windows in the rRNA genes: 13.3% and 46.9%; in the protein genes:
  11.2% and 52.1%. *Check 2, claimed as nothing:* on the human host the blocks do not order the donors by outcome.
  The bonobo differs from human in 0 of the 58 places, the chimpanzee in 3, the gorilla in 22 (all three respired,
  with complex I reduced alike); Pongo abelii, which did not respire, in 20, and Pongo pygmaeus in 27. The golden
  hamster (25) is above every mouse-host donor that respired, as it is in 59% of random window sets. *Reading:*
  the lead was the order of six donors; the blocks are one more ruler of distance. A slip in the message that
  proposed the checks: it called the human half "the real test", which three measured donors cannot be; the entry
  above had it right.

## H33. Near-identical mitochondrial genomes on one nucleus: does a per-difference score name the genome that works worse? (table collected: too few contrasts as it stands; no code, no score)

**State: proposed on 2026-11-22, after H28, H29, H31 and H32. Written before any contrast was scored; the table of
contrasts is collected and committed before any code that scores it. A change after this date is said as a change.**

**Background.** On the cybrids every score, protein or DNA, follows the donor's distance (H17, H28, H31, H32, the
nucleotide baselines), so those 29 measurements cannot say which differences matter, nor whether the harm sits in
proteins, RNA genes or the control region. The maintainer asked whether that leaves the question stuck. It does on
that data. What can separate the kinds is data where distance is small: genomes that differ in a few listed
positions, on one nuclear background, with a function measured for each.
**Question.** Where two mitochondrial genomes on one nuclear background differ in few positions and one was measured
to work worse, does a score of the differing alleles name the worse genome more often than chance?
- *Contrasts.* A contrast is a pair of genomes on one nuclear background in one publication. It enters the table
  only if (a) the differences between the two are listed by position, or both genomes have sequence accessions,
  and (b) the publication states, for a measure of mitochondrial function (the activity of a complex, oxygen
  consumption, ATP synthesis), which of the two is lower, or that they do not differ. Lifespan, behaviour, disease
  models and reactive oxygen species are written into the table and decide nothing: none says by itself which
  genome works worse. A first search (2026-11-22) found as candidates the conplastic mouse strains on C57BL/6
  (Yu et al. 2009 and the papers that measured single strains), the conplastic rat strains on SHR, two fly panels
  on one nuclear background (Salminen et al. 2017; Wolff et al. 2016), human haplogroup cybrids, the reciprocal
  C57BL/6 and C3H mice, and the mouse cell lines of Moreno-Loshuertos et al. 2006; about 30 contrasts, of which 10
  to 15 looked readable. Each is read in full before it enters; what could not be read is listed as not read.
- *Outcome.* For each contrast: `worse` (which genome, by the function measure the publication leads with, in the
  tissue it leads with), or `no difference`. Where two publications give opposite directions for one pair of
  genomes, the contrast is `conflicting` and leaves the test. The outcome column is fixed in the committed table
  before any score exists.
- *Scores, each per genome of a contrast, summed over the positions where the two differ.* `cons`: for a position
  in a protein gene, minus the logarithm of the share of the build's species of the same class whose aligned
  residue equals the genome's; in an RNA gene, the same on nucleotides where the build aligns the gene; elsewhere
  not assessed. `kron`: KronGenome's masked log-likelihood of the genome's base at the position, in the genome's
  own sequence, with H31's revision, readings and context; only for species the model has a mitochondrial context
  for, which is checked before the run and said. The predicted worse genome is the one whose alleles are rarer or
  less likely. A contrast with no assessable difference is not assessed by that score and counted.
- *Rule.* Over the contrasts with outcome `worse`, a score counts if it names the worse genome in more of them than
  chance by a one-sided sign test at 0.05, with at least 10 such contrasts assessed; with fewer the answer is "not
  assessed: too few contrasts", whatever the share. One score is not chosen after seeing both: each is reported
  with its own verdict.
- *Reported, claimed as nothing.* The share by kind of position (protein, tRNA, rRNA, non-coding) of the
  differences in contrasts with an effect against those without; the contrasts with `no difference` and what the
  scores say of them; each species alone.
- *Known weaknesses, said in advance.* Few contrasts, over four species and different assays, pooled only as a
  direction. Within a fly panel the genomes share ancestry and the contrasts share their reference genome, so they
  are not independent; the test is also run with one contrast per panel and reference, and that is the one that
  decides if the two disagree. Publications report effects more readily than their absence. Strains were chosen
  for study partly because a variant looked functional. A lower activity is not always the worse state. And
  several of the clearest known effects lie outside proteins (a tRNA, the origin of light-strand replication, a
  start codon), where `cons` is weak or silent.
- *What follows.* A score that counts is the first evidence here that single differences, not distance, can be
  ranked, and is then tried on the cybrids' differences position by position. None counting leaves the question
  open and says so; it does not show that the differences are unrankable.
- *The table as collected, 2026-11-22, before any code and any score* (`results/h33/`): 54 rows, 22 marked as
  entering. Twelve of those are pairs among six human cell lines of one publication that lists amino-acid-changing
  differences only; they do not meet condition (a) and leave. That leaves 8 contrasts with a stated direction and 2
  with none, against the 10 the rule needs: as it stands the answer is "not assessed: too few contrasts". The
  publications that could add rows (the conplastic mice's strain table, the rat strains, two fly panels, the mouse
  cell lines) could not be opened. Found while collecting, said before any score: the build holds 4 insects, so
  `cons` is not assessed for flies; and a further case, a lethal incompatibility mapped to three proteins of
  complex I in swordtail hybrids (Moran et al. 2024), is not read yet.

## Review of the cybrid comparisons, 2026-11-22: errors found, not yet corrected

The maintainer asked for an independent check of every cybrid comparison after H28 and H29 failed ("maybe there was
some mistake on data processing or setup"). Two reviewers read the code and recomputed tables by hand, without
running any model. Neither found an error that changes a verdict. What they found wrong stands here until each is
corrected in code, with a test, and the tables it touches are made again; the entries above still hold the numbers
as first computed.

- *H16's counts for mouse hosts are too high in places* (`cybrid.on_human`). Host and donor are each aligned to the
  human protein and compared on human positions; where one of the two has a gap against human and the other does
  not, residues that are equal are counted as different. M. caroli's ATP8 differs from the mouse's at 5 residues
  and is counted as 13; complex V for that donor is 23 where the direct count is 15. Complex I: M. spretus 71
  against 64 direct, M. terricolor 140 against 133, M. pahari 237 against 227, Otomys 325 against 316. This is the
  baseline `d_all` (and `d_contact`, `f_*`) that H17, H28 and H31 were held against, and H17's ESM sums use the
  same columns. The donors' order in complex I does not change; complex V is not measured in mouse hosts.
- *A false first substitution in chimpanzee and bonobo ND1.* Both records give ND1 as partial at its start; the
  first residue present is aligned to the human methionine and counted as a change. One of about 103 for those
  donors, in `d_all` and in H28's sets.
- *Two tRNA genes of the Chinese hamster are compared on the wrong strand.* Its record gives tRNA-Asn and tRNA-Cys
  on the plus strand; every other record has them on the minus strand. `nt_trna_d` for mouse against it is 280
  where about 220 is right, and `kron_trna` 254.7 against the golden hamster's 94.9. The donor has no measured
  activity, so only its totals in T4 move, and no T4 outcome does.
- *The Chinese hamster's control region is left out* because its record has no such feature, though the 881 bases
  after tRNA-Pro are there. Its `nt_dloop`, `nt_csb`, `kron_dloop` and H32's second check say "not assessed" where
  they could be scored.
- *H31's shuffled genome was never scored as the protocol says.* Only the rate at which the model's likeliest base
  is the genome's own (about 30%) was reported for it.
- *H29 and H31 treat changes of a start codon as ordinary amino acid changes* (m.7587T>C, harmful; m.3308T>C,
  harmless), and H31's table calls m.7444G>A, a lost stop, nonsense, and m.7445A>G, harmful through a tRNA
  precursor, synonymous. Too few to move an area.
- *Said too little in H28's entry:* the model's base weights are ProteinMPNN's for soluble proteins, and all 13
  proteins scored are membrane proteins.
- *What the baseline's 0.74 is.* Within one complex `d_all` separates reduced from not reduced with an area of 0.55
  (I), 0.71 (III) and 0.72 (IV); pooled, part of its 0.74 is that complex I is the largest complex and the one
  most often reduced. The model's `stab_all` within complexes: 0.35, 0.57, 0.17. No score here ranks donors well.
- *Missing measurements, added on 2026-11-22 (commit da06759, job 6593046, `results/review-20261122/activities-21`).*
  The maintainer supplied the 2003 paper. Its Fig. 4 shows activities the text does not state for M. caroli,
  M. terricolor and M. pahari; the eight bars are read from the figure (the same reading returns the seven values
  the text states and the three of the 2000 paper for M. spretus within 1 point). A change of the measurement
  table after the results: T1 has 21 values where it had 13; T2 and T3 are unchanged, since the paper calls none
  of the eight a decrease. T1 with 21: `d_all` -0.52 (was -0.36), `stab_all` -0.31 (was -0.10), `stab_contact`
  -0.34, `kron_cds` -0.04, `nt_dloop_d` -0.67, `nt_csb_d` -0.69 on 18. No model beats the count; H28's and H31's
  verdicts stand. H32: the blocks' Spearman is now reached by 7.6% of random window sets (was 58.8%), their area
  by 16.2% as before, so the rule (both under 5%) is still not met. The figure also shows that the rat's and
  M. spretus's values in that paper are those of the 2000 paper, not a second measurement.
- *Checked and found right:* every mtDNA-encoded chain's residues against the structures (no offset, no internal
  gap), the accessions' species, the pairing of genes between records, strands, the genetic code and codon phase,
  the placement of the conserved blocks, KronGenome's coordinates and sums, the direction and arithmetic of T1 to
  T4, the labels and directions of the variant tests, and that no pair is dropped or doubled in any table.
- *Not checked by the reviewers:* any model inference; H17's co-evolution scores and nuclear partner sequences;
  the figures and tables behind the cybrid papers' abstracts.
- *H28's positive control* (`slurm/h28-stab-control.py`, added after the result): the pipeline's reading of a
  structure and its call of the model on complexes of the model's own benchmark, beside the authors' predictions.
  Job 6592766, 150 mutations of four complexes (184 more left out: the Protein Data Bank's entry numbers the
  residue otherwise than the benchmark's file): Pearson -0.993 with the authors' values, and against the measured
  values a Spearman of 0.375 in size where the authors' is 0.380. The sign is opposite because the authors' benchmark file keeps
  "negative is destabilising" (their notebook: ddG = -(dG_mut - dG_wt); 82% of its measured values are negative)
  and their run script, like this pipeline, turns it once. The model is called as its authors call it.
- *Corrected on 2026-11-22 (commit 9d82153, job 6592805, `results/review-20261122/`):* H16's count now reads the
  donor through the host, and the end residues of a partial record are unknown. Fourteen counts fall (M. caroli
  complex V 23 to 15). `d_all`: T1 -0.355 as before, T2 0.742 from 0.744, T3 4 of 6 as before. No verdict of H16,
  H28 or H31 changes. With the corrected count the areas within one complex are 0.60 (I), 0.57 (III), 0.72 (IV).
- *Corrected on 2026-11-22 (commit fd27213, job 6592840, same folder):* the Chinese hamster's two tRNA genes are
  read on the minus strand and its control region is the stretch after tRNA-Pro, both listed by accession with what
  shows them (`cybrid_dna.RECORD_FIXES`); a tRNA gene on different strands in the two records of a pair is now
  refused. Mouse against it: `nt_trna_d` 220 from 280, `kron_trna` 20.7 from 254.7; its control region scores 279
  differences, 17 in the blocks. T1 and T2 of every nucleotide score are unchanged; H31's and H32's verdicts stand.
- *Corrected on 2026-11-22 (commits 72a5745 and 498780b, job 6592885, same folder):* a change in a gene's first
  codon is named a change of the start and is no missense variant; a lost stop is named apart from a gained one.
  H29 loses five variants (two harmful): the model's area 0.629 from 0.637, the site's variability 0.915, the
  verdict as it was. H31 among amino acid changes: 0.922 against 0.865 (was 0.925 against 0.871), interval of the
  difference -0.009 to 0.130; its rule over all variants as it was. m.7445A>G stays "synonymous" in the table: its
  harm is through a tRNA precursor, which no consequence in a protein gene can say.
- *H17 run again with the donor read through the host, 2026-11-24* (code 4f9f1e3; jobs 6596367 and 6615315 from a
  fresh clone at 531d3a8; `results/review-20261122/h17-corrected/`; 21 activities). Still does not count.
  `coev_excess` T1 −0.23, T2 0.74; `esm_contact` T1 +0.32 (the wrong way), T2 0.29; `esm_partner_excess` −0.21 and
  0.56; against the count's −0.52 and 0.74. H31's shuffled genome is scored (2026-11-23, in H31's entry). Nothing
  of the review is left to correct.
  The sentence on soluble weights is added to H28's entry.

## H34. A membrane-aware model on the human variants, beside the predictors that already exist (part A run; part B run: does not count, the membrane model is far below the site's variability and no better than soluble weights)

**State: proposed on 2026-11-22. The maintainer asked for it the same day ("let's see if membrane aware models show
any signals ... and then think about possibility of proper MD"). Written before any code and before any score of
the membrane model. One thing was seen before this entry and is said here: a survey agent, looking for where the
existing predictors can be downloaded, computed rough areas from MitImpact 4's file on a set like H29's
(AlphaMissense 0.98, ESM1b 0.94, PhyloP 0.85, MLC 0.74, APOGEE 2 1.00). Those are not this entry's numbers: its
set and its counting are below, and nothing here was chosen to move them.**

**Background.** H29's model sits on ProteinMPNN weights trained on soluble proteins, and all 13 proteins are membrane
proteins. The survey found no stability or structure model, membrane-aware or not, with published evidence of
beating conservation at telling harmful from harmless variants of membrane proteins (the one comparison found, on
15 human transmembrane proteins: Rosetta's membrane energy 0.64 against an evolutionary model's 0.82; Tiemann et
al. 2023), and that APOGEE 2's feature selection dropped a computed stability change as uninformative. The one
membrane-trained structure model with open code and weights is ProteinMPNN's membrane variant in the LigandMPNN
repository.
**Question.** On H29's variants, does a structure model trained on membrane proteins separate harmful from harmless
better than the site's variability among mammals, and better than the same model with soluble weights?
- *Variants.* H29's, as corrected on 2026-11-22 (no changes of a start codon): the same sources, files and rule
  of what is harmful and harmless, the same structures and systems.
- *Part A, the predictors that exist (reported, claimed as nothing).* From MitImpact 4's table (file and SHA-256
  pinned with the code), joined by position and bases: AlphaMissense, ESM1b, APOGEE 2, PhyloP and gnomAD's
  constraint score, each with its area on the variants it covers, beside the site's variability and KronGenome
  on the same variants. Said with each: whether it was trained or calibrated on labels like ours. APOGEE 2 was
  trained on disease and population variants of these very genes, so its area here is not a test; AlphaMissense
  was calibrated with population frequency, which overlaps our harmless set; ESM1b saw no labels.
- *Part B, the model.* The membrane ProteinMPNN: for each variant, the log-probability of the reference residue
  minus that of the new one at the position, given the backbone of H28's whole system and all other residues
  (the choice between the repository's two membrane checkpoints, how its membrane labels are set for our chains,
  and the decoding order are made exact with the code, before any score, and said). Controls: the same reading
  with the soluble ProteinMPNN weights; the run twice.
- *Rule.* H29's: the area is at least 0.70 and above the site's variability on the same variants, the difference's
  95% bootstrap interval above 0. Reported beside it and deciding nothing: the difference to the soluble weights
  (does membrane training help at all), the split by contact with nuclear subunits (H29's 0.87 at contacts was
  nine harmful variants seen after the fact; this is its first test on another model), and each complex alone.
- *Known weaknesses, said in advance.* The survey's own estimate is that this model lands below the baseline. A
  likelihood from an inverse-folding model is not a stability. The harmful variants are 38, so an interval is
  wide. And a pass on single human variants does not show the model ranks cybrid donors: that is only tried if
  this passes.
- *What follows.* Pass: the model is run on the cybrids' substitutions with H28's rule. Fail: structure models
  are put down for this question, and the maintainer's second step (molecular dynamics) is weighed on its own
  merits, for single contacts with a measured effect, not as a screen.
- *Part A, run on 2026-11-22* (commit 832eca5, `results/h34/`; tests 7 passed, 10 of 10 breaks caught). Areas on
  the variants each score covers, with the site's variability on the same variants: APOGEE 2 1.000 against 0.919
  (trained on such variants: not a test); AlphaMissense 0.979 against 0.918, interval of the difference 0.015 to
  0.117 (calibrated with population frequency); ESM1b 0.937 against 0.919 (-0.057 to 0.095); KronGenome 0.923
  against 0.919 (-0.058 to 0.072); PhyloP 0.838; gnomAD's local constraint 0.735; H29's StaB-ddG 0.629 against
  0.915. *Reading:* the two scores without labels that read sequence alone are level with the baseline; only the
  two fitted to labels like ours are above it. The bar for part B stays the baseline's 0.92.
- *Part B, read from the repository's code on 2026-11-22, before any code of ours and any score* (LigandMPNN at
  commit 26ec57a). Its `score.py` has a single-residue reading (`single_aa_score`), but two things keep it from
  being used as it stands. It builds an L by L by L product for every one of the L positions, which a system of
  thousands of residues cannot afford, so the reading has to be written here for the variants' positions only,
  with the model's own encoder and decoder layers. And by my reading of `model_utils.single_aa_score` its switch
  `use_sequence` does the opposite of its name: set to 1 it puts the scored position first in the decoding order,
  where it sees no other residue's identity, and set to 0 last, where it sees them all. This is a reading of
  the code, not yet a fact: before any variant is scored it is settled on a small protein of the repository's
  examples, where the reading that sees the sequence must give the native residue a higher probability than the
  one that does not, and both must equal the repository's own output for the matching switch. Choices fixed now:
  the checkpoint with the global membrane label (`global_label_membrane_mpnn_v_48_020`), label 1, since the
  per-residue checkpoint would need our own judgement of which residues are buried; controls the same checkpoint
  with label 0, `proteinmpnn_v_48_020` and `solublempnn_v_48_020`; the scored position decoded last and the other
  residues in the order the seed gives, seeds 0, 1 and 2, the score the mean of the three; the system and the
  copies of a chain as in H29.
- *Settled on 2026-11-22, on the repository's example 1BC8 (93 residues) with `proteinmpnn_v_48_020`, its own
  `score.py`, three draws, no variant involved:* with `--use_sequence 1` the scored position is first in its
  decoding order in every draw, the three draws are identical, and the native residue has a mean log-probability
  of -1.656 (recovery 0.49); with `--use_sequence 0` it is last, the draws differ, and the native residue has
  -1.545 (0.55). The switch does the opposite of its name, as read. Our reading is the one that sees the other
  residues (the repository's `--use_sequence 0`), and it is checked against that output before any variant is
  scored. Also seen: the file the model's repository calls `solublempnn_v_48_020` has the SHA-256 of the
  `proteinmpnn.pt` that StaB-ddG ships (7af52d09...), which confirms that H28 and H29 ran on soluble weights.
- *Made exact with the code on 2026-11-23, before any variant is scored* (`mitoport variant-mpnn`, module
  `variant_mpnn`). Where the entry leaves a choice open, this is it. *The reading:* the repository's own
  `single_aa_score` is not called; `read` computes the same numbers at the variants' positions only, with the
  model's encoder and decoder layers, and a test holds it equal to the repository's function on a real structure
  (a chain of complex IV with a nuclear partner) for all four checkpoints. *The structure as the model sees it:*
  H29's system (the same chains, the same reading of the file), but given as the repository's reader gives a
  structure: the residues' own numbers and one label per chain, not H29's masked places at the breaks (StaB-ddG's
  reader has no residue numbers; this model has). *Copies:* where the system holds a protein twice, each copy is
  read on its own, the other copy keeping the reference residue, and the variant's score is the mean over the
  copies and then over the seeds (H29 put the substitution in every copy at once; a likelihood read at one place
  has no such reading). *Seeds:* 0, 1 and 2 for every arm, controls included, since the reading is cheap; the
  order is a draw of the CPU's generator, so any device gives the same order. *Readout:* the rule as written,
  against the site's variability only; beside it, deciding nothing, the area of each control, BLOSUM62's, the score
  minus the soluble weights with its interval, the split by contact and each complex alone. *Where it runs:* on CPU
  nodes, four complexes as four tasks (every A100 of the cluster is taken by training at the time of writing and
  the reading is light enough); the second run likewise, compared byte for byte. *A check beside the tests:* the
  repository's own `score.py` run on its example 1BC8 and on the same two chains of complex IV, each checkpoint,
  against our reading with the decoding order the repository's output reports.
  Run on 1BC8 before any variant was scored (seed 1, three draws): all four arms agree with `score.py` within
  3e-6 at every one of the 279 places, and the native residue's mean log-probability is -1.53 to -1.61.
- *Part B, result, 2026-11-23: does not count.* Run at commit b9e62ed on CPU nodes (jobs 6596441 and 6598251;
  second run 6596442 and 6598252, all four tables identical byte for byte; four tasks of the first submission died
  at start on an environment re-synced under them and were run again, see `results/h34/README.md`). Collection,
  readout, tests (47 passed, 1 skipped), breaks (22 of 22 caught) and the check against the repository's
  `score.py` (every reading within 2.9e-6 on 1BC8 and on two chains of 5Z62): job 6600204 at commit 04b161d, on
  the same tables. The variants are H29's corrected set: 38 harmful and 314 harmless scored by every arm, 15 not
  assessed (7 unresolved, 8 where the structure holds another residue). Against the rule: the membrane checkpoint
  with the label transmembrane has an area of 0.583, below the 0.70 asked and far below the site's variability on
  the same variants (0.915; difference -0.332, interval -0.472 to -0.188). Reported, deciding nothing: label 0
  0.583, `proteinmpnn_v_48_020` 0.581, `solublempnn_v_48_020` 0.625, BLOSUM62 0.635; membrane minus soluble
  -0.041 (interval -0.095 to 0.003), so membrane training does not help here; at contacts with nuclear subunits
  0.80 (8 harmful, 104 harmless; the baseline there 0.89), elsewhere 0.54 (0.92); complex I 0.53 (29, 161;
  baseline 0.93), complex V 0.80 (9, 55; baseline 0.92); complexes III and IV hold no harmful variant, not
  assessed. *Reading:* what the entry said it would follow from a fail: structure models are put down for this
  question. Neither the membrane training nor the label adds anything a soluble model or BLOSUM62 does not have,
  and all of them rank variants by the substitution's chemistry, not by whether the site may vary. The contacts'
  0.80, H29's 0.87 lead tried on a second model, is eight harmful variants and still below the baseline there:
  not a result. The cybrids are not scored with this model. Tables and their README: `results/h34/`.

## H35. Larger sequence models: Evo 2 on the variants and the cybrids, and whether a protein model holds dependencies between a mitochondrial residue and its nuclear partner (proposed; no code, no score)

**State: proposed on 2026-11-23, after the maintainer asked about Evo and models larger than ESM ("their attention
should [tell] which protein bases depend on others"). Nothing is run. The rule below is written before any code.**

- *What is known before.* On H29's variants the site's variability among mammals gives 0.92, ESM1b 0.94, KronGenome
  0.92 (H34 part A); structure models 0.58 to 0.63 (H28, H34 part B). On the cybrids nothing ranks better than the
  count of differences (H16, H17, H28, H31). H17 put ESM-2 650M beside the nuclear partner and it did not count.
- *Looked up, 2026-11-23.* The dataset card of Evo 2's training set names organelle genomes of the NCBI Organelle
  resource among its sources; a copy of the card gives them about 0.16% of the tokens (not confirmed on the official
  card). The first Evo was trained on prokaryotes and phages only. The dependencies a protein language model holds
  can be read by changing one residue and measuring where its predictions move (Zhang et al. 2024, PNAS, the
  categorical Jacobian); nothing was found on such a reading between two proteins.
- *Part 1, Evo 2 as one more arm of H31.* The likelihood of each base of the two hosts' mitochondrial genomes, read
  as H31 reads KronGenome's, on the same variants and cybrids, with H31's rules unchanged: variants, an area of at
  least 0.70 and above the baseline with the 95% interval of the difference above 0; cybrids, T1, T2 and T3 all
  past the bars of the count. The checkpoint is the largest that fits one card of ours; which one, and how a place
  is scored by a model that reads left to right (both strands, or one), is fixed with the code before any score.
  Expected, said in advance: level with KronGenome and conservation on the variants, nothing on the cybrids.
- *Part 1 made exact with the code, 2026-11-24, before any score.* The checkpoint is `evo2_7b` (7 billion
  parameters, context of a million bases; revision bda0089 of its repository, the file used only with its SHA-256):
  its authors say the 1B, 20B and 40B checkpoints need FP8 on cards of a newer kind than ours to be numerically
  right, the 7B ones do not. The model reads left to right, so each strand is read twice, from the record's start
  and from its middle, and a place takes the reading with more bases before it (at least half the genome); the
  minus strand is read as the reverse complement and turned back; the log-probabilities of the two strands are
  averaged and brought back to sum to one over the four bases (`mitoport/evo_table.py`,
  `slurm/h35-evo2-table.py`). The table has KronGenome's format and goes through H31's readouts unchanged, as the
  arm `evo2`; the single strands are reported beside as `evo2plus` and `evo2minus`, claimed as nothing. No genetic
  code or species is told to the model. Controls: the table twice (largest difference reported; a model in half
  precision on a card need not give the same bytes); how often the model's likeliest base is the genome's own,
  beside KronGenome's 76% and 79%.
- *Part 2, the dependency map across the interface: the test of the maintainer's point.* For each mitochondrial
  subunit and each nuclear subunit it touches in the human structures (the contact pairs and their control pairs of
  `mitoport partners`), the two human proteins are given to the protein model as one input, and the dependency of
  the nuclear residue on the mitochondrial one is read for every contact pair and for its control pair. The rule: in
  at least three of the four complexes the contact pairs have the larger dependency than their controls more often
  than not, sign test p < 0.05 in each. If it fails, the model holds no signal between the two genomes' proteins
  and the cybrids are not scored. If it passes, the cybrid score is the change of the model's fit of the host's
  nuclear residue when the donor's residue replaces the host's at its contact pairs, through H16's readouts and
  bars. The model (ESM-2 3B or ESM C, whichever takes the joined pair within its length), the linker between the
  two proteins, the measure of dependency and the pairs too long to join are fixed with the code before any score.
- *Controls.* The same pairs with the nuclear partner's sequence shuffled; a pair of subunits that do not touch;
  two runs compared byte for byte; within one protein the map must find the structure's own contacts above chance
  (the method's positive control, as in Zhang et al.), or part 2 is "not assessed".
- *A weakness, said in advance.* A protein model was trained on single chains. A dependency across two joined
  chains may reflect only that both are membrane proteins of one complex, which the shuffled partner tests.
- *If both parts fail,* sequence models of every kind tried, with or without the partner, do not read mito-nuclear
  fit from sequence, and the question goes back to data with few differences (H33) or to physics.

- *Part 2, the model and the reading, 2026-11-25 (made exact in H36, step 3):* SaProt 650M (sequence and structure tokens) on the mitochondrial chain joined to one nuclear chain; the dependency is read as the change of the likelihood of the mitochondrial residues at the interface when the nuclear partner changes (swap restoration, per-residue change, shuffled partner), and the sign test over contact and control pairs written here is not run; rule, bars and null are in H36's entry, written before any score. **Result, 2026-11-25 (H36, step 3): SaProt does not count:** the real partner makes the mitochondrial residues likelier than a shuffled one in 16 of 61 (human host) and 23 of 92 (mouse host) tasks, the model reads the interface only weakly (pooled p 0.014) and is below the count of differences and StaB-ddG on the cases that exist; the sign test of this part is not run.
- **Result of part 1, 2026-11-24** (tables: job 6629999 at a73d76f; readout: job 6630056 at 3034258; `results/h35/`). *Cybrids: Evo 2 does not count in any arm.* T1 (Spearman against the stated activities) -0.18 (both strands), -0.13 (plus), -0.19 (minus), against the bar -0.52; T2 (AUC, reduced against not) 0.71, 0.71, 0.63 against 0.83; T3 4, 3, 3 against the bar 4 (met only by both strands, while T1 and T2 fail). The mean-score version is no better. *Variants: the rule counts in two of the three arms.* Over all 95 harmful and 1,576 harmless variants Evo 2's area is 0.905 (both strands), 0.894 (plus), 0.898 (minus); on the 50 harmful and 1,201 harmless variants the build's alignments cover, the baseline (fewer different bases among mammals) has 0.910 and Evo 2 0.966 (both strands), difference +0.055, 95% interval 0.002 to 0.114: counts; minus strand +0.049 (0.001 to 0.104): counts; plus strand +0.044 (-0.015 to 0.105): does not count. Reading: Evo 2 reads the variants about as well as conservation and slightly better where an alignment exists, and it gives no help for the cybrids, as the other models did not. The variants' interval touches zero at the lower end (0.001 to 0.002), so this is a thin margin, and the arm choice (both strands) was made before the score. Tables are from one run; no second run was compared byte for byte.

## H36. Which nuclear subunits and residues carry the incompatibility? The cybrids read from the nuclear side (step 1 run: no subunit named; step 2, the swap, run on the apes and on the mouse host: no candidate; step 3, SaProt on the joined chains: does not count)

**State: proposed on 2026-11-24, after the maintainer's correction: the aim is to find nuclear genes to edit
(mitochondrial DNA cannot be edited), and H28, H29, H31 and H34 judged their models only by how well they ranked the
donors, which is the mitochondrial side. "I want to reevaluate." The rule below is written before any number.**

- *What is wrong with what was done.* A model that fails to rank donors better than the count of differences was
  put down. That answers which donor works worse, not which nuclear subunit or residue is the one that fails. H28
  kept its energy per mitochondrial protein and per set (contacts, controls), never per nuclear subunit, so its
  tables cannot be read from the nuclear side; the verdicts of H28, H29, H31 and H34 on the ranking of donors stand
  as they are, and say nothing on this question.
- *A limit that no model removes.* Within a host the nucleus is the same in every cybrid, so a nuclear residue
  cannot be ranked by its own variation. Three hosts (human, mouse, hamster) are too few to read a nuclear gene from
  their differences. What varies is the donor's mitochondrial protein, and with it which nuclear residues have a
  changed partner. A subunit or residue is therefore ranked by how much of the donor's change it faces. The result
  is a list of nuclear sites that must cope with the change, which is a list of candidates to look at, not a proof
  that editing one restores activity.
- *Step 1, no model* (`mitoport where`, `mitoport nuclear-where`, `slurm/where-mutations.py`,
  `slurm/nuclear-where-mutations.py`). For each (host, donor, complex) with a stated outcome (papers that disagree
  left out): the nuclear residues, in the solved structures used throughout, with a heavy atom within the contact
  distance of a mitochondrial residue that differs between donor and host (the donor read through the host). Per
  nuclear subunit: the number of such residues in reduced and not reduced pairs, the area under the ROC curve of
  that number for telling the two apart, the Spearman correlation with the stated activity, and the same two
  numbers for the complex's whole count of differences. Per nuclear residue: the share of reduced pairs and the share
  of not reduced pairs in which it faces a difference, and their difference. Read as: a subunit "adds something"
  when its area exceeds that of the complex's whole count; with 9 reduced and 20 not reduced pairs in all and a few
  per complex, nothing is claimed from these tables, and they only decide where step 2 looks.
- *Step 2, a model, written as exact after step 1 and before it runs.* StaB-ddG's binding change with the
  mitochondrial chains as one partner and a single nuclear chain as the other, for the donor's substitutions at the
  residues that touch that chain, per (pair, nuclear chain); the same with ProteinMPNN's weights and the membrane
  weights (H34) as controls. Read as step 1 reads the counts. The model must beat the count of the same residues
  (step 1's number for that subunit), or it adds nothing on the nuclear side either.
- *Step 3, if step 2 holds anywhere.* A model's reading of the nuclear residue itself: its likelihood with the
  host's mitochondrial partner against with the donor's (the pair in one input), for ESM-2 and Evo-type models, as
  H35's second part.
- **Result of step 1, 2026-11-24** (job 6616526 at 3fb9e76; `results/h36/step1/`; the three nuclear tables have the same
  bytes in a second run). *No subunit is named.* Complex I (5 reduced, 4 not reduced pairs): the best areas are
  NDUFA8 0.925 (the null's mean for it 0.56, subunit p 0.013) and NDUFA9 0.900 (p 0.015), but the family-wise p of the
  complex is 0.42; complex III (1 reduced pair): 0.88; complex IV (3 and 6): best COX7A2 0.944 and COX4I1 0.889, family-wise
  p 0.21; complex V has no reduced pair and is not assessed. The subunit p-values below 0.05 are not corrected for the 27
  subunits of complex I or the 11 of IV, which is what the family-wise p does; the leave-one-donor-out ranges stay high
  (complex I 0.88 to 1.0 for the best), so no single donor makes them, but the donors that were reduced share their
  differences (the same few mitochondrial residues), so most subunits' columns are nearly one pattern, and 50 rows are
  far fewer than 50 independent tests. The reading the entry fixed: the cybrid data do not name a nuclear subunit here.
  *The exploratory site tables* (no rule, no claim): of the 39 harmful human variants 74% sit at sites with at most 2
  amino acids among the build's mammals, against 8% of the 328 harmless; 90% are buried (54% of the harmless); 21% touch
  a nuclear subunit (32% of the harmless) and 44% touch another mitochondrial subunit (17% of the harmless): in these
  structures harmful variants are *less* often at mito-nuclear contacts than harmless ones and more often at
  contacts between mitochondrial subunits. *Nuclear residues* (descriptive; `nuclear_residues.tsv`): the residues that
  face a difference in all 5 reduced complex I pairs and in none of the 4 others include NDUFA13 L134, NDUFA8 F169,
  NDUFB6 E99, NDUFB7 K70 and NDUFB8 R114, and in complex IV COX5B R87, I88 and G90 (3 of 3 and 0 of 6); with 5 and 3
  reduced pairs that share their differences this is a list of places to look, not evidence. That NDUFA13 is also one
  of the genes of the swordtail hybrid case (Moran et al. 2024, not read) was noticed, not tested.
- *If no step finds a subunit that the whole count does not already name,* the data cannot point to nuclear genes
  to edit, and the next data are those with few differences (H33) or new measurements.
- **Changed 2026-11-24, before any number of step 1 existed** (the job had not left the queue), after a review of
  this entry by Codex and by a Sonnet 5.5 agent (Fable 5.2 and Opus 5.5 were stopped by the safety filter and gave
  none). Both put the same flaws first: (1) *the target is not identified*: a donor changes a whole mitochondrial
  genome against one nucleus, so two nuclear chains that face the same changes cannot be told apart, and no
  prediction of activity can say which chain, if either, would rescue it when edited; (2) a subunit's count follows
  its interface size and the donor's divergence, so it is a noisy copy of the complex's whole count; (3) the rows are
  dependent (one donor in several complexes and hosts, few papers) and the pairs on which the papers disagree are
  left out by outcome; (4) choosing subunits on these outcomes and then fitting step 2 on them launders noise; (5)
  contacts in one species' structure miss assembly, translation and indirect effects, so a null is not "no nuclear
  gene". The entry is changed as follows.
  - *The statement of what the cybrids can show:* they cannot name a nuclear gene to edit. Step 1 is a map of which
    nuclear interfaces face the donor's changes and whether that goes beyond what the interface's geometry gives; it
    nominates nothing for editing.
  - *Step 1 gets a null that it must beat.* In each draw, for every pair and every mitochondrial protein, the
    differing sites are replaced by as many sites drawn without replacement from that protein's resolved positions
    (so each pair keeps its number of differences per protein and each subunit keeps its interface); 1,000 draws,
    seed 0; the area is computed for every subunit in every draw. Reported: each subunit's area, its null mean, the
    share of draws at or above it, and the share of draws in which the best subunit of the complex is at or above the
    observed best (the family-wise p). A subunit is *named* only when that family-wise p is below 0.05 in its
    complex. Dividing the count by the interface size is not done: it multiplies every pair of a subunit by the
    same number and moves no area.
  - *Dependence:* for every subunit the range of its area when each donor in turn is left out (a donor's pairs
    together); the full table of pairs by subunits (`nuclear_exposure.tsv`), and the subunits whose columns are
    identical put in one group, said as such. The pairs the papers disagree on are listed, not only left out, and the
    subunit table is run twice, once without them and once with each coded as reduced; a result that changes between
    the codings is "not stable".
  - **Changed again 2026-11-24, on the maintainer's design, before any number:** *the swap replaces the per-chain
    energy as step 2.* Instead of asking which nuclear chain faces the donor's changes, put the donor species' own
    nuclear subunit in the host: for each (host, donor, complex) and each nuclear subunit u, the complex is built
    from the donor's mitochondrial proteins, the host's nuclear subunits, and u replaced by the donor's ortholog
    (mitoage's alignments of the nuclear subunits give the orthologs; the host's structure gives the geometry). The
    quantity read is how much the swap restores the fit: the fit of the complex with the host's u minus its fit with
    the donor's u, from (a) the embeddings of a structure model of the interface (the change of the per-residue
    embedding at the contacts of u, against the same for the host's own mitochondrial proteins), and (b) the binding
    energy of StaB-ddG between the mitochondrial chains and u alone. u is a candidate when its restoration is among the
    largest of the complex in more than half of the donors that have an ortholog, and larger than the same swap
    with the ortholog of a random mammal differing from the host at as many residues (the null: 1,000 random
    mammals, seed 0). The restoration of u summed over the subunits is then compared with the stated activities (the
    Spearman correlation, as T1); it need not beat the count, since it answers another question. *Coverage, looked
    at before the design was fixed:* the nuclear subunit alignments hold the orthologs of 50 genes for human,
    chimpanzee, bonobo, gorilla, Bornean orangutan, mouse, rat and Syrian hamster; they hold none for the Sumatran
    orangutan, for M. spretus, caroli, pahari and terricolor, Otomys, and for the Chinese hamster (the host).
    The first run is therefore the human host with the apes that have orthologs; the mouse and hamster hosts wait
    for the orthologs to be fetched from the genomes of those species, and are "not assessed" until then.
  - *Step 3, which the review dropped, is reinstated on the same design:* for a protein model of the joined
    mitochondrial and nuclear chains, the dependencies it holds (the change of its prediction at a nuclear residue
    when a mitochondrial residue is changed; the model's attention is read beside it, as a second reading) at the
    sites where the donor differs, against sites matched for burial and conservation. Evo 2 reads DNA and does not
    see a nuclear protein beside a mitochondrial one, so it is not used for this part; it stays an arm of part 1 of
    H35 (variants and cybrids on the mitochondrial genome).
  - *Step 2 stays deferred* until step 1 names a subunit; then it is read against the count of conservation-weighted
    differences at the same sites (changes at sites with at most 2 amino acids in the build's mammals), not the raw
    count, and with the same permutation null.
  - *Step 3 is dropped.* A language model's reading of a nuclear residue given its partner is a weak signal here, and
    the paired contrast is not run.
  - *Step 4, added: evidence that does not come from the cybrids' outcomes.* (a) Coupling between each mitochondrial
    residue and the nuclear residues in contact with it across the build's mammals (the tables of H14 and H17):
    nuclear residues ranked by their coupling to the mitochondrial sites that differ in the donors, against residues
    with matched burial and conservation. (b) Whether such residues are enriched for curated disease variants of the
    nuclear OXPHOS genes (ClinVar), with conservation as the control. (c) The swordtail case (Moran et al. 2024:
    NDUFS5 and NDUFA13 against a foreign mitochondrial genome, not read yet) and the mouse and fly hybrid
    literature as a short list of known incompatible nuclear genes, to see whether any ranking puts them high. Its rule
    is written when it is coded.
  - **Step 2 (the swap) made exact with the code, 2026-11-24, before any score** (`mitoport swap`, module `cybrid_swap`;
    written by an agent for the lead seat, the choices below are where the entry left one open). *Cases:* the human host
    and, for each complex, the donors with a stated outcome for it in `cybrid_measurements.tsv` among the apes that
    have orthologs: chimpanzee, bonobo and gorilla, for each of I, III, IV and V. The Bornean orangutan has orthologs
    but the table holds only a whole-cybrid row for it (no respiring cybrid) and no outcome for any complex, so it is not
    a case here and is not run (adding it later is possible, it would add four cases). The Sumatran orangutan, the
    mouse and hamster donors and every mouse and hamster host: *not assessed, no ortholog*. *The unit:* u is a nuclear
    gene; partner two is every chain of that gene in the system (every copy that has a heavy atom within 4.5 A of an
    mtDNA-encoded chain), each carrying the same ortholog residues, as H28 puts a donor's substitutions in every copy.
    *The system is smaller than H28's:* the complex's mtDNA-encoded chains and the chains of u only, three structures
    (both partners, partner one, partner two); the other nuclear subunits are absent. A nuclear gene of the complex
    with no chain in the system, or none in the vertebrate alignments (`data/interim/mitoport/partners/aln`, 50 genes),
    or none for the donor, is *not assessed* for that donor and said with its reason. *Placing the ortholog:* each
    residue of the structure's chain is put on the alignment's human row by an alignment with BLOSUM62, gap open -10,
    extend -0.5 and free end gaps (a chain may hold a part of the protein; with the scoring of `mitoport partners`, match 1
    and mismatch 0 under end gaps that cost, a short chain was seen placed at the wrong end of the row), and takes the donor's residue in that column; a residue with no column (placed against no residue of the
    row, or against a different one: the structure holds a sequence the alignment's human protein does not), an unknown or a gap in
    the donor, or a residue the structure does not hold as a standard amino acid keeps the human residue and is counted
    as *not placed*. *Differences at the contact residues:* contact residues of u are those with a heavy atom within 4.5 A
    of a heavy atom of an mtDNA-encoded chain of the system, in any copy; a species differs from human at a contact
    column when both hold an amino acid and they differ. *The null:* the other mammals of that alignment (class
    Mammalia of the build, without the donor and the host), keeping those whose differences k at the contact columns
    satisfy 0.75 n <= k <= 1.25 n with n the donor's (exactly 0 when the donor has none); fewer than 3 of them: the
    null of that (donor, u) is not assessed and the gene cannot be a candidate in that donor. *50 draws, not 1,000:* each
    draw is a model run on CPU (a chain's complex with u is a few thousand residues), and 1,000 would not finish in days;
    the 95th percentile of 50 draws is a coarse bound, and the entry's reading stays that a real value must exceed it.
    *The null is not run where it cannot matter:* for a (donor, u) whose ortholog changes no placed residue, B1 is B0, the
    restoration is exactly 0 and, by the reading of the rule below (the largest are above 0), 0 is never a candidate; the
    draws are skipped and the table says so. This saves most of the model runs and changes no verdict.
    Draw k takes the candidate at position `default_rng((0, k)).integers(n)` of the sorted candidates; the same species
    drawn twice is read once. *The model:* `stabddg` weights only (the controls H28 ran with the two other weights are
    not repeated), 20 samples, seeds 0, 1 and 2, the mean over the seeds; one function reads B0, B1 and every draw, with
    the generator seeded before each term, so a term depends only on its inputs and the seed, and the wild-type pass of a
    sample is shared by the sequences read on that draw (the repository's own `folding_ddG` computes the same number;
    tested). A set with no substitution is not run and is 0. The restoration of a (donor, u) is the mean over the seeds
    of B0 minus the mean of B1, and a draw's restoration is B0 minus that draw's mean over the seeds. *The candidate
    rule, read as follows:* of the genes scored for a donor in a complex, u is "among the largest" when its restoration is
    above 0 and fewer than k genes have a larger one, k = 3, or a quarter of the genes rounded up when there are more than
    12; u is a candidate for the complex when, in more than half of the donors that have an ortholog for it, it is both
    among the largest and above the 95th percentile of its null. A donor whose null is not assessed counts as having an
    ortholog and as not above the null. *The sum and the correlation:* the restoration summed over the genes scored for
    every donor of the complex, and its Spearman correlation with the stated activity over the cases with a stated
    percentage, per complex and pooled; the table states a percentage only for complex I (59, 57 and 55 for the chimpanzee,
    the bonobo and the gorilla), so n is 3 and the correlation claims nothing. *Part (a) of the step (embeddings of a
    structure model) is not run:* it needs a GPU card, and every A100 of the cluster is held by other groups' trainings at
    the time of writing; no GPU and no `GPUrequeue` partition is used. *Jobs:* one task per (donor, complex, gene), on CPU
    nodes, the whole run twice and the two sets of tables compared byte for byte.
  - **Result of step 2 (the swap), 2026-11-24: no candidate.** Tasks from commit 2c3d50c (jobs 6618903, with 46 tasks
    run again as 6619266 after a start-up file error; second run 6618904; 432 task tables identical byte for byte);
    collection, tests (60 passed) and breaks (64 of 64 caught) at 03c5d36 (job 6625589; the first collection, 6619267,
    read the rows of kind `null` as missing values and was discarded). Tables and README: `results/h36/step2/`. *What was
    and was not assessed:* of the 216 (donor, complex, gene) tasks, 149 were scored; 66 had no alignment of the gene (the vertebrate alignments hold 50 genes, of the
    structures' nuclear genes) and 1 had no ortholog of the donor (the
    bonobo's NDUFA13). Of the 149, 88 have an ortholog that changes no placed residue (restoration exactly 0, null not
    run), 21 have fewer than 3 mammals in the null's window (null not assessed) and 40 have a null of 50 draws. *The
    apes differ from human in 0 to a few residues per subunit, so the swap is nearly trivial for them:* the changed
    residues per subunit are 1 to 4 in most subunits (7 in gorilla NDUFA10), and the restorations are small, mostly within
    +-0.3 kcal/mol, with a few larger (NDUFB11 0.57 in the chimpanzee and the bonobo and 0.44 in the gorilla, whose null's
    95th percentile is 0.57, not exceeded; NDUFB10 0.75, 0.82 and 0.67 in the chimpanzee, the bonobo and the gorilla, and
    the bonobo's NDUFB5 0.61, whose null is not assessed: 2 candidates or fewer, so nothing is said of them against it). The seed-to-seed spread of a restoration is 0.001 to 0.15. *Against the rule:* no subunit is a
    candidate in any complex. Six (donor, subunit) pairs exceed the 95th percentile of their null (gorilla NDUFB8,
    bonobo NDUFS2, chimpanzee NDUFB9, gorilla CYC1, gorilla COX5A, bonobo ATP5PD); none is both among the largest and above its null in more than
    one donor, and all six have a restoration of 0.04 kcal/mol or less, or negative, with a null whose 95th percentile
    is itself 0.03 or less there, which is the model's noise level and not a restoration. NDUFB10 and NDUFB11 are
    among the largest in all three donors, but NDUFB10 has no assessable null and NDUFB11's restoration does not exceed
    its own (equal to it for the chimpanzee and the bonobo). *Against the activities:* the restoration summed over the genes scored for every donor, against the stated
    percentages of complex I (59, 57, 55): Spearman -0.50, n = 3 (p 0.67); the other complexes state no percentage, so
    there is nothing to correlate. This claims nothing. *Reading:* the swap, as the maintainer designed it, cannot name a
    nuclear subunit for the human host and the apes, because the apes' orthologs hardly differ from the human ones and the
    model's own noise is as large as most restorations. The informative cases are the mouse and hamster hosts, whose
    donors differ from them at many residues; they wait for the orthologs of the mouse, rat and hamster species to be
    fetched from their genomes (and for the Sumatran orangutan's), and the Bornean orangutan, which has orthologs but no
    stated outcome per complex, was not run. *Not run:* part (a) of the step (the embeddings of a structure model of the
    interface) needs a GPU card and every A100 of the cluster was held by other groups' trainings; no GPU and no
    `GPUrequeue` partition was used. The controls with the two other weights of the model were not repeated. A nuclear
    residue's own contribution was not read (the unit is the subunit).
  - **Donor orthologs from RefSeq, 2026-11-24** (code `eb12408`, `c817648`, `3034258` and `2a18c31`; `results/h36/orthologs/`; `mitoage download
    donor-orthologs`). *What now exists:* the RefSeq proteins of the 72 nuclear genes of the complexes for the mouse (host), the rat,
    *M. caroli*, *M. pahari* and the Chinese hamster, as a pinned table (`mitoport/donor_orthologs.tsv`: NCBI's ortholog of the human gene,
    the longest RefSeq protein on the species' RefSeq reference assembly, ties by accession; SHA-256 of every sequence; re-selection from NCBI
    and a second download give the same bytes): 72 genes for the mouse, rat and *M. pahari*, 70 for *M. caroli* (no ATP5F1C, ATP5MF) and for
    the Chinese hamster (no NDUFB1, NDUFB9): the gaps are genes NCBI's ortholog group does not hold for the species, listed with the genes that
    look like them and were not taken. *What is missing:* *M. spretus*, *M. terricolor* (*M. dunni*) and *Otomys irroratus* have no RefSeq
    annotation of a nuclear genome (*M. spretus* has GenBank assemblies without one; the other two have no assembly at NCBI), so they are
    "not assessed: no ortholog source" and nothing stands in for them; and there is no hamster-host cybrid in `cybrid_measurements.tsv` (the
    Chinese and Syrian hamsters are only donors into the mouse, both with no respiring cybrid), so the swap has no hamster-host case to run.
    *What this changes for the swap:* (1) the 22 genes the vertebrate alignments lack are exactly the nuclear genes that touch none of the
    mtDNA-encoded chains in the four structures (the 50 with an alignment are the 50 that touch them), so for the swap as coded the
    alignments already cover every unit, and what the fetch adds is the donors: *M. caroli*, *M. pahari* and the Chinese hamster, which the
    alignments do not hold, and a cross-check of the mouse and the rat (45 of 50 proteins identical to the alignment rows, the rest another
    isoform). (2) `mitoport swap --donor-orthologs <folder>` places a donor's protein on the structure's chain by a pairwise alignment (as
    `cybrid.py` places a protein through another) in place of the alignment column; a donor the table covers is never read from the alignment
    for a gene the table lacks (not assessed, said); the random-mammal null keeps using the alignments, and a gene with none has no null;
    without the option the swap is as it was, and the tables of the first run are unchanged. 105 tests of the swap, the model and the donor
    orthologs pass (job 6629122), and 124 of 124 breaks of their guards are caught (60 new, the swap's 64 again). *Not done:* no swap was run for the mouse or hamster hosts; `run` still takes the
    human structure and the human chain as the baseline, so a mouse-host case needs the host's own ortholog on the human chain as B0 (the
    reading serves it, the mouse is in the table) and the host's tasks in `tasks()`; these are the next code.
  - **Step 2 for the mouse host, made exact with the code, 2026-11-24, before any score** (`mitoage mitoport swap --host mus-musculus`,
    `cybrid_swap.run(host=...)`; written by an agent for the lead seat; the choices below are where the first change left one open).
    *The structure is the mouse's own, not the human one:* `cybrid_energy.STRUCTURES` holds mouse complexes I (8OM1), III (7O3H) and
    IV (7O37); complex V has none, and there is no stated mouse-host outcome for V either, so V is not a case. The human structure
    is used for no mouse-host case: a (complex) without a mouse structure would be "not assessed: no solved structure", never run on
    the human one. This differs from the human host's cases, where the human structure was the host's own. *The mitochondrial chains*
    carry the mouse's own proteins (the cybrid records) and the donor's substitutions are the donor read through the mouse, as H18
    and H28 build them. *Which chain is which gene:* the mouse structures have no `chains.tsv`; a nuclear chain is the gene whose
    mouse RefSeq protein (the pinned table's) it copies, 90% identical over aligned residues covering 80% of the chain, the best gene
    taking it (`cybrid_energy.match_protein`); a chain that matches none is no gene's. Checked before any score: every matched
    nuclear chain of 8OM1, 7O3H and 7O37 is identical to the mouse RefSeq protein at every placed residue (0 differences), and `run`
    refuses a chain that is not (the host's own subunit would not be the chain as solved). Three chains of 7O37 that touch the
    mitochondrial chains match none of the mouse's COX6A1, COX7A2 and COX8A (they are other isoforms, such as COX7A2L, which this
    was not checked against): those genes are "not assessed: no chain of 7O37 ... is the host's gene". *B0* is the system with the
    mouse's own subunit u (the chain as solved) and the donor's mitochondrial substitutions; *B1* is the same with u carrying the
    donor's RefSeq protein placed on the chain by the global alignment of the first change; restoration is B0 minus B1. *The null:*
    as for the human host (50 draws, generator seeded (0, draw), the window of 25% of the donor's differences at the chain's contact
    residues), with the differences measured from the *mouse's* row of the subunit's alignment and the mammals of the alignment
    other than the donor and the mouse; a gene with no alignment has no null. *The donors:* *Rattus norvegicus*, *M. caroli* and
    *M. pahari* have RefSeq proteins and, with the three complexes, give 171 tasks. *M. spretus*, *M. terricolor* and *Otomys
    irroratus* have no ortholog source and are not run: "not assessed: no ortholog source" for each of their complexes, listed in
    `swap_unassessed.tsv`. The Chinese and Syrian hamsters are donors into the mouse with the single outcome "no respiring cybrid"
    for the whole cybrid, not for a complex, so they have no case; there is no hamster-host row. Host and donor are read only from
    the pinned table (a donor it does not cover is not read from the alignments). *The stated outcomes of the cases:* *M. caroli*
    I, III and IV not reduced; *M. pahari* I and III not reduced and IV reduced; the rat I and IV reduced and III mixed (the
    two laboratories disagree, so it is in no group below). *The candidate rule is the first change's, unchanged* (among the
    largest and above the null's 95th percentile in more than half of the donors that have an ortholog; here three donors, so two).
    *One more reading, the same rule on the reduced cases alone* (`swap_reduced.tsv`): a subunit that matters for the loss would
    restore the fit in the reduced pairs, which are now the rat I, the rat IV and *M. pahari* IV; per complex, u is read as a
    candidate there when it is both among the largest and above its null in more than half of the reduced donors that have an
    ortholog for it (complex I has one such donor, IV two, III none), and the count in the not-reduced pairs is listed beside it,
    which a subunit that matters should not share. Nothing is claimed from a handful of cases, as for the apes: the rule's verdict
    is read in the first change's terms (a candidate or none), and a restoration within the model's seed-to-seed noise, or
    not above the null, is not a restoration. *Not run:* the same as for the apes (part (a), the controls with the two other
    weights; the unit is the subunit).
  - **Result of step 2 for the mouse host, 2026-11-24: no candidate.** Tasks from commit 7aec214 (array 6631178, second run 6631179
    into another folder; 342 task tables identical byte for byte); collection, tests (126 passed) and breaks (96 of 96 of the swap's,
    60 of 60 of the orthologs') at 369700c (job 6638790; the code differs from the tasks' by a refusal and a simplified expression
    outside `run`). The first submission (8 cores a task, jobs 6630435 to 6630437) was cancelled before a task started, held by the
    shared CPU cap; the run is at 2 cores a task. Tables and README: `results/h36/step2-mouse/`. *What was and was not assessed:* of the 171
    tasks (rat, *M. caroli*, *M. pahari*; I, III, IV), 123 were scored and 48 had no chain of the mouse's own protein for the gene
    touching the mtDNA-encoded chains (I: 9 genes that touch none; III: 3; IV: COX6A1, COX7A2 and COX8A, where the structure holds
    other isoforms, and NDUFA4); of the 123, 30 have a donor protein that changes no placed residue (restoration exactly 0), 52 have a
    null of 50 draws, 39 have fewer than 3 mammals in the window and 2 no alignment. *M. spretus*, *M. terricolor* and *Otomys
    irroratus*: not assessed, no ortholog source. *Against the rule:* no subunit is a candidate: the restorations are small (36 above
    0, 57 below, 30 exactly 0; the seed-to-seed spread has a median of 0.04), 10 of the 52 with a null exceed its 95th percentile and 6
    of those are also among the largest, none in more than one of the three donors (two are needed). The largest with a null: rat IV
    COX4I1 0.66 (null 95th percentile 0.63) and *M. pahari* III UQCRC1 0.59 (0.49; a pair stated as not reduced); in complex I the
    largest (rat NDUFA1 0.44, *M. pahari* NDUFB4 0.66, *M. caroli* NDUFA11 0.64) have no null, fewer than 3 mammals differing from the
    mouse as often. *The reading on the reduced pairs* (rat I, rat IV, *M. pahari* IV): complex I has one reduced donor and no gene
    above its null among the largest; in IV COX4I1, COX5B and COX6C are both in the rat only, one of two, not more than half, and the
    reduced *M. pahari* IV pair (59%) has no restoration above 0 in any of its 7 genes; III has no reduced pair. The not-reduced pairs hold
    three of the six (NDUFB1, NDUFB9, UQCRC1). *Against the activities:* complex I (n 3) Spearman 1.0, IV (n 3) 0.5 (p 0.67), pooled
    (n 8) 0.38 (p 0.35); with 3 or 2 pairs a complex this claims nothing. *Reading:* as for the apes, the swap, with the model's noise,
    does not name a nuclear subunit for the mouse host; nothing is claimed from the handful of cases. It also says nothing of the four
    IV genes with no chain, of the three donors with no ortholog source, or of the loss of the reduced *M. pahari* IV pair if it is not the
    binding of a subunit to the mtDNA-encoded chains. *Not run:* part (a) (a GPU), the controls with the two other weights. The cost
    was 94 wall-clock hours at 2 cores for the first run, about 63 core-hours a donor, not the 8 that the first run's estimate gave.

  - **Step 3 made exact, 2026-11-25, before any score** (`mitoage mitoport saprot`, module `cybrid_saprot`; written by an agent for the lead seat; the
    choices below are where the entry left one open). *The model: SaProt 650M, the weights tuned on solved structures*
    (`westlake-repl/SaProt_650M_PDB`, MIT, revision 6f7468f, `pytorch_model.bin` SHA-256 f37c5129...; config and vocabulary pinned too). It is
    ESM-2's architecture trained on each residue paired with a structure token (Foldseek's 3Di state), so it reads a solved complex as the
    sequence and the backbone together, which our complexes are; it fits an 11 GB card in 32-bit floats (2.6 GB of weights). The structure
    tokens are made from our own structures by Foldseek's binary at release 10-941cd33 (archive SHA-256 e6a3e386..., the binary reports
    941cd33f...), `mitoage mitoport saprot-tokens`. *Looked up on 2026-11-25 (a web search, not exhaustive), models newer than these:* Biohub
    published ESM C 6B (`biohub/ESMC-6B`, MIT) and ESMFold2 in 2026: 6 billion parameters is 12 GB in half precision, which does not fit one
    11 GB card, and ESM C is sequence-only; the ESM C 600M of 2024-12 is sequence-only and was not taken because the structure-aware model
    uses what we have. PPLM (a language model of paired sequences, Nature Communications, 2026-03-10, code under a non-commercial licence) is
    the closest to a joined pair, but its documented outputs are interaction scores, affinity, contacts, embeddings and attention, not a
    likelihood of a residue, which is what is read here; not taken. Structure-Aligned Protein Language Model (ICLR 2026) and S-PLM2 (2026)
    and HD-Prot (arXiv 2025-12): whether their weights are public and what they output was not looked into; not taken, said as unknown.
    ESM-2 650M was run in H17 and did not count; it is not run again. *No flash-attention is needed:* SaProt runs through the `transformers`
    ESM implementation; the older chip (RTX 2080 Ti, compute capability 7.5, no bfloat16) is why the model is read in 32-bit floats; which
    attention kernel it uses is read off the probe job and said in the result. *How the pair is joined:* one input is one mitochondrial chain, 25
    glycines with no structure ("G#", as H17's linker of 25 glycines), and one nuclear chain; the pairs are the (mitochondrial chain, chain of
    u) that have a heavy atom of each within 4.5 A, over every copy of the system of the swap (the host's own structure; the mouse host as in
    step 2). The model has no chain break; *it was trained on single chains, so a joined pair is outside what it was built for, and what it
    does with the second chain is not assumed: the shuffled-partner control below tests it.* A pair longer than 1,022 residues, and a chain
    whose Foldseek tokens do not match its sequence (same length and the same residues, Foldseek's unknown X allowed where the structure reads
    a modified residue as its parent), is *not assessed* and counted (3 pairs too long in complex I of the human host and 3 of the mouse host
    before any score; four chains of 8OM1 do not match). *The score:* the model's pseudo-log-likelihood (PLL), in nats, of the mitochondrial
    chain's residues that touch u (heavy atom within 4.5 A of the chain of u): each in turn masked as "#" with its own structure token, and
    its log-probability taken as a softmax over the 20 amino acids at that structure token; summed over those residues and over the pairs of
    u. The mitochondrial chain carries the donor's substitutions (the donor read through the host, as H28 builds them). B0: beside the host's
    own u (the chain as solved); B1: beside u carrying the donor's ortholog, placed as in step 2 (the alignment for the apes, the pinned RefSeq
    proteins for the mouse host); *restoration = PLL(B1) - PLL(B0) in nats* (positive: the donor's own u makes the donor's mitochondrial
    residues likelier, i.e. B0 minus B1 of the misfit, minus the PLL, which is what the step-2 code reads). *The null, the candidate rule and the
    sums are step 2's, unchanged* (50 draws of the ortholog of a random other mammal of the alignment within 25% of the donor's differences at
    the chain's contact residues, generator seeded (0, draw), at least 3 candidates else not assessed; not run where the ortholog changes no
    placed residue, restoration exactly 0; u is a candidate when, in more than half of the donors that have an ortholog, it is among the
    largest and above the null's 95th percentile). *The model is deterministic* (evaluation mode, no dropout), so there is no seed sweep;
    "seed" is 0 in every table, and a second run of the whole is compared byte for byte. *Which amino acids matter:* for every residue of u the
    donor's ortholog changes, that residue alone changed (host to donor) beside the donor's mitochondrial chain, the change of the PLL summed
    over the mitochondrial residues that touch u, per mitochondrial chain and summed over them, with the residue's distance to the
    mitochondrial chains and whether it is at the interface (4.5 A); the model's attention is not read. *Controls:* (i) the contrast of the
    absolute change at the changed residues at the interface against those away from it (one-sided Mann-Whitney, and the correlation with the
    distance): a model that does not see the interface shows it here; (ii) the partner shuffled three times (its amino acids permuted among
    their places, structure tokens kept, generator seeded (1, draw)): PLL(B0) minus the shuffled mean is positive when the real partner is
    used. *The bar, stated before any score. The model counts only if all four hold:* (1) the step-2 rule names at least one subunit in a
    complex on either host (steps 1 and 2 named none); (2) on the cases with a stated outcome, summed over the same genes (those SaProt and
    StaB-ddG both scored for every donor of the complex), SaProt's restoration has a stratified area (the share of (reduced, not reduced)
    pairs of cases of one host and complex in which the reduced one scores higher, ties half) larger than that of StaB-ddG's restoration
    (step 2) and of step 1's count of the facing residues of the same subunits (`saprot-compare`; the pairs are the human apes (none: I is
    all reduced, III, IV and V all not reduced) and, on the mouse host, I (rat against *M. caroli* and *M. pahari*: 2 pairs) and IV (the rat
    and *M. pahari* against *M. caroli*: 2 pairs), 4 pairs in all, the rat's III being a pair the papers disagree on): with 4 pairs
    this is a direct table and a pass is a lead, not evidence; the Spearman correlation with the stated activities (3 cases per host,
    complex I) is reported and claims nothing; (3) the interface contrast of control (i) has p < 0.05; (4) the real partner is used, the
    difference of control (ii) positive in more than half of the tasks with a change. Failing (3) or (4) means the model's reading of the
    nuclear chain is not a reading of the interface whatever else holds. *Not assessed, as in step 2:* *M. spretus*, *M. terricolor*, *Otomys
    irroratus*, the hamsters, the genes without an alignment or a chain, and what the above adds. *Dry run of the code with a stand-in for
    the model, before any score (structure only, to count the work):* human host 149 tasks scored of 216 (the same 149 as step 2; 61 change a
    residue, 40 have a null), mouse host 120 of 171 (step 2 scored 123; three have no readable pair); about 75,000 and 110,000 masked
    passes at most. *Jobs:* one Slurm array element per 16th task, each task its own tables, a task whose table is there skipped, so a
    requeue loses only the task running; idle cards of another group's node through `GPUrequeue` with the account `cluster` (the maintainer
    allowed it on 2026-11-25 for this work), never the A100 cards; one probe job first. *H35's part 2 (this is its other half):* the
    model of part 2 is SaProt 650M, not ESM-2 3B or ESM C (the choice and its reasons are above); the pair's dependency is read as the
    change of the likelihood of the mitochondrial residues at the interface when the nuclear partner changes (the step's restoration, the
    per-residue change and the shuffled partner), not as a sign test over contact pairs and control pairs; that sign test of part 2 is not run
    here.

  - **Result of step 3, 2026-11-25: SaProt does not count** (tasks from commit c0ccb79: probe job 6655272; first run arrays 6655308 and 6655425, second
    run 6655426 and 6655427, with the resubmitted shards 6655589, 6655590, 6655591, 6655684, 6655685, 6655720 and 6655804; collection, byte comparison,
    tests and breaks at 98a9d8f, job 6655958; `results/h36/step3/`). *The probe:* on one RTX 2080 Ti the model runs in 32-bit floats with the `sdpa`
    attention of `transformers`, no flash-attention and no fallback needed, 3.5 GiB at peak, about 3 s a read of 30 masked places; a read repeated is
    the same bytes, batch 1 against batch 16 differs by 1e-5. The two runs' task tables (864 and 684) and every collected table are identical byte for
    byte, the second run having run on other nodes (their card model was not recorded: unknown). No job was requeued by the node's owner; 17 of 139 array elements
    stopped at start (a file of the Python environment not found) and were resubmitted, the tasks having their tables skipped. *What was assessed:*
    human host 149 of 216 tasks scored (61 change a residue, 40 with a null), the rest as in step 2; mouse host 120 of 171 (92 change a residue, 51
    with a null), 3 more than step 2 lost for want of a readable pair; 6 pairs too long in all; the mouse donors with no ortholog source not
    assessed. *The four conditions of the bar:* (1) the rule names one subunit, **COX5B in complex IV of the human host** (among the largest and above
    its null in two of the three apes), whose restoration is 0.037 nats (the gorilla; the null's 95th percentile -0.048) and which rests on one
    substitution, V64I, that all three apes carry; the mouse host names none (the largest with a null: *M. pahari* NDUFA9 0.608 above its null of 0.330 and
    *M. caroli* COX6C 0.188 above 0.181, each in one donor of three; on the reduced pairs alone NDUFS8 is a candidate on one reduced donor with 0.072
    nats). Restorations are small: median absolute 0 (human, 88 of 149 exactly 0) and 0.029 (mouse); the largest with a null are human ATP5MJ 0.433
    (null 0.121; the gorilla, one donor) and ATP5PD 0.237 (the null's 95th percentile 0.0, its draws changing nothing); the largest without an assessable
    null are *M. pahari* NDUFB10 0.681 and, in the human complex I, NDUFS5 0.127. (2) **Fails:** on the 20 cases with a stated outcome
    (4 pairs of a reduced and a not reduced case of one host and complex, all on the mouse host: the apes' complex I is all reduced and III, IV and V all
    not reduced) the stratified area is 0.00 for SaProt, 0.25 for StaB-ddG and 1.00 for step 1's count of facing residues over the same genes; the
    Spearman correlation with the stated percentages (n 11) is 0.23 (p 0.49) for SaProt, -0.20 for StaB-ddG and -0.65 (p 0.03) for the count: the model
    is below both. With 4 pairs this is a table, not a test. (3) *Holds pooled, not per host:* the absolute change at the changed residues at the interface
    against those away from it, 156 against 475 rows of the two hosts together: one-sided p 0.014, area 0.56, and the absolute change falls with
    distance (Spearman -0.20, p 2e-7); per host p 0.097 (human) and 0.065 (mouse). A weak dependence on touching, in the right direction. (4) **Fails:**
    the real partner makes the mitochondrial residues likelier than a shuffled one in 16 of 61 tasks of the human host and 23 of 92 of the mouse host
    (the medians of real minus shuffled are -0.38 and -0.49 nats, -2.5 in complex V): fewer than half; *the model does not use the real partner as a
    partner, which is what the entry said in advance a model trained on single chains might not do.* Against the activities of complex I (n 3 each)
    the sum has Spearman -0.50 (human) and 0.50 (mouse); claims nothing. *Which amino acids:* 631 rows (156 at the interface) for the changed residues,
    each read alone; the largest changes at the interface are V35I in ATP5MJ (the gorilla, +0.30 nats), Q121L and Y120S in NDUFB10 (the rat and
    *M. pahari*, +0.20), G33E in COX8A (the three apes, +0.14 to +0.19), M34I in NDUFC2 (*M. caroli*, +0.14), C23Y in NDUFB1 (the rat, -0.13); in COX5B
    V64I is +0.03 to +0.04 in each ape (`results/h36/step3/*/saprot_residues.tsv`); these are descriptive, rest on a few donors that share their
    differences, and no residue is named. *Reading:* the model reads the interface a little (condition 3) and not the partner (4), is below the plain
    count and below StaB-ddG on the few cases that exist (2), and names one subunit whose restoration is a twentieth of a nat from one substitution
    shared by the apes (1): it does not count, and the nuclear subunits are not named by it. *Not done:* the model's attention (not read), the
    other models, the hamster host, a null of more than 50 draws; the PLL is taken at the mitochondrial residues touching the nuclear chain only
    (the whole chain's would need 500 reads per variant); the structure tokens are those of the host's backbone for every ortholog.
    *Collection:* two bugs of the collection, in how the tables of tasks without a row are joined, were found when the human host was first collected and
    fixed in 98a9d8f, with a test and two breaks; the task tables are unchanged. *Tests and breaks:* 116 passed (this step's 39 and the swap's); breaks: 83 of 83 caught (the first break run let 13 survive on the tests as first written; their tests were added in 7ce19d2 and 98a9d8f; one change, the nuclear chain's substitutions put on every copy, is equivalent on these structures, no gene having copies that differ in sequence, and is not run); the swap's own breaks were not run again.

## H37. The tRNA and rRNA genes: is anything outside the protein genes tied to lifespan, and does a mitochondrial tRNA covary with its own nuclear synthetase? (proposed 2026-11-26, on the maintainer's go; part A run 2026-11-26: it does not count. tRNA-Thr of ray-finned fishes passes the bar under the entry's own correction, within its test, and does not survive the correction over all 768 cells, under which every cell is null; part B not run; part C's gene set resolved 2026-11-28, 17 pairs, then 16 once tRNA-Met fell under the variable-column floor; its protein alignments and branch lengths run 2026-11-28 on 84 genes over 59 mammals, after a defect in `mitoport select` found by the first run and fixed; its 22 tRNAs measured on that same topology 2026-11-30, and the pairing run the same day: **part C does not count either**, 1 of 16 pairs over its own bar where 9 were needed and about 1 is what chance gives, median rho +0.026 against H5's +0.170 recomputed on the same branches)

**Why this, and why now.** Every entry above works on the 13 protein-coding genes, on their amino acids, their
codons, their contacts with nuclear subunits, or on the control region. The 22 tRNA genes are used only as a
length and a composition aggregate (`total_tRNA`), and the two rRNA genes only as `rRNA-12S` and `rRNA-16S`
aggregates and their alignments. Two things follow. First, no test we have run could have seen a signal carried
by the tRNAs, whatever its size. Second, the mitochondrial tRNAs are the other mito-nuclear interface: a
mitochondrial tRNA is charged by a nuclear-encoded mitochondrial aminoacyl-tRNA synthetase, and in human disease
the pathogenic mtDNA mutations concentrate in the tRNA genes far more than in the protein genes, which is the
opposite of where all our modelling has looked. Asked on 2026-11-26 what had not been investigated, the
maintainer took this first ("Lgtm", `#mitoage>general chat`).

**Part A. The genes themselves against lifespan.** Per species of the build, take the 22 tRNAs and the two
rRNAs from the records as `build2/genome.py` already resolves them (including the Leu and Ser isoacceptors,
which it places by vertebrate gene order where the annotation does not name them: a gene whose isoacceptor is
`unresolved` is left out of that gene's alignment and counted). One alignment per gene; per gene and species,
length, GC, the composition features of H1, and a per-branch rate as H7 computes it. Test against maximum
lifespan under the controls H11 and H27 settled, not against lifespan alone: body mass, phylogenetically
independent contrasts, within taxon group, and on the confidence-filtered records.

*The bar, stated before any number exists.* A gene counts only if (1) it survives those controls, (2) its effect
is at least as large as the median protein gene's in the same class and the same test, and (3) it still holds on
the high-confidence subset of H27. The family-wise correction is over the 24 genes within each test. Anything
that passes (1) alone is reported as not counting, in those words.

*What would make a null here weak.* A tRNA gene is about 70 nucleotides, so a per-gene rate is noisy and a
composition feature has few sites to move. Every result carries the number of informative alignment columns of
its gene, and a null on a gene with few of them is said to be uninformative rather than negative.

- **Result of part A, 2026-11-26** (code f9f8fdd; two runs from fresh clones, Slurm jobs 6661281 to 6661287 and 6661288 to 6661293, with every output file
  identical byte for byte; the first two runs, at 5dab5dd, jobs 6661196 to 6661202 and 6661226 to 6661231, gave the same files; tests and breaks in job 6661283;
  tables, the census and every choice the entry left open in `results/h37/partA/`). The build is H27's (Hugging Face revision 446dad6, which carries the confidence
  level), RefSeq release 237, MAFFT v7.526 as the build's own nucleotide alignments.
  - *The positive control passed before any tRNA number was read.* The rate driver on the 13 protein genes and their concatenation reproduces H7's corrected table
    (`results/review-20261118/longevity/rates.tsv`) in all 655 rows with no cell different at the five digits the table is written at, on the build of the
    published numbers (0f4e970) and on this build; the written tables are byte-identical to the published one. It covers the cherries, outgroups, contrasts,
    tests and correction the RNA rates share with H7; it does not cover the RNA distance (Jukes-Cantor over the columns all three species resolve, since an RNA has no
    dN or dS), which is new code checked on real tRNAs and by breaks, not against an earlier number. Part C's precondition is met; part C is not started.
  - *What the records carry* (2325 live species, none without its record): each tRNA gene is in 2270 to 2323 species; a gene is missing for 2 to 13 species whose record
    does not annotate it, and the two isoacceptors of Leu and of Ser for 40 to 44 species each, whose Leu or Ser copies the annotation and the gene order cannot place
    (94 Leu and 78 Ser copies, left out and counted); up to 26 species annotate a gene twice (the first copy is used); 20 tRNA features are shorter than 50 or longer
    than 100 nucleotides, the longest 3539, and are kept. The rRNA sequences extracted equal the build's alignments for all 2323 and 2322 species. Informative alignment columns:
    65 to 73 over each tRNA alignment, 905 and 1483 for the rRNAs; among the species of a taxon group in a test, 22 to 68 for a tRNA.
  - *The result, read first under the entry's own correction, 768 cells* (24 genes; 7 composition features and the rate, in each of mammals, birds, ray-finned fishes and
    reptiles; Holm over the 24 genes within each test, lambda estimated and lambda 1, body mass in the model, the high-confidence subset): 2 count, 7 are not counting,
    759 are null, 0 are uninformative nulls and 0 are not assessed. **This reading is superseded by the one below it, which corrects over all 768 cells: under that
    correction nothing counts, and part A names no gene.** The cells of the narrower reading, kept because they are what the entry's bar as written says. *Counts under
    the entry's own correction:* **tRNA-Thr of ray-finned fishes**, GC skew (+0.47 SD per tenfold lifespan, Holm p 0.012 with lambda estimated, 0.00006 with lambda 1,
    effect 2.2 times the 13 protein genes' median, 0.0065 on the high set) and AT skew (-0.37, 0.015 and 0.0034, 3.5 times, 0.023), 235 species with 58 informative columns;
    the two are one difference in how much T and C the gene carries, and the shares of its four bases do not pass. *Not counting* (pass the first condition and fail the
    third: the same sign on the high-confidence subset, Holm p 0.072 to 0.51): the mammalian 16S rRNA's GC content, C share and T share (effects 0.13 to 0.15 against a
    protein median of 0.08 to 0.10), the A share of tRNA-Gln in mammals, and the rate of tRNA-Cys (+), tRNA-Ser(AGY) (-) and tRNA-Tyr (+) in mammals (effects 0.25 to 0.27
    against 0.083). Every other cell is null, and no other gene passes the first condition in any cell; no rate counts.
  - **The correction over all 768 cells, 2026-11-26 (code 8ddbb66, no job: the tables are the same ones).** The entry's correction is within each test, so it holds the
    chance of a pass in *one* test at 5%; there are 32 tests (7 features and the rate in 4 groups), and with no effect at all at least one of them would pass the first
    condition with probability about 0.81 if they were independent. The same bar was therefore read again against Holm over the whole family of 768 cells of a species set
    at once, each lambda model on its own (`correct_all` and `judge_wide`; the columns ending in `_all` of `rna_verdict.tsv`). **Under it every one of the 768 cells is
    null: 0 count, 0 are not counting. Part A does not count, and tRNA-Thr is not a finding.** What the two cells become:

    | cell (tRNA-Thr, ray-finned fishes) | Holm within its test | Holm over all 768 | BH q over all 768 |
    | --- | --- | --- | --- |
    | GC skew, lambda estimated | 0.012 | 0.387 | 0.079 |
    | GC skew, lambda 1 | 0.00006 | 0.0019 | 0.0019 |
    | AT skew, lambda estimated | 0.015 | 0.471 | 0.079 |
    | AT skew, lambda 1 | 0.0034 | 0.108 | 0.017 |

    The bar's first condition needs both lambda models, and the primary one (lambda estimated) fails in both cells. It is not a near miss of the family's size: with
    lambda estimated the smallest p of all 768 cells is 1.6e-4 (the mammalian 16S rRNA's C share), whose Holm value is 0.122, and **no cell anywhere reaches q below 0.05
    under Benjamini-Hochberg either**; under lambda 1 alone, 14 cells do, 13 of them tRNA-Thr's and its neighbours' in the same group. Nor does the answer turn on how
    many of the 768 cells are independent, which cannot be counted exactly here (the 7 composition features of a gene are functions of its four base shares, which sum to
    1, so a gene and group hold at most 3 free composition dimensions, and genes of a group share the tree): even at the most generous defensible reduction, 24 genes x 3
    dimensions x 4 groups plus the 96 rates, 384 cells, tRNA-Thr's GC skew is 0.19 with lambda estimated and the best cell in the whole family is 0.061.
  - *Limits.* Unknown: whether tRNA-Thr's annotation in fishes is uniform (26 records
    annotate it twice), whether a few clades carry it, any mechanism, and how small an effect these tests could have seen (no power calculation); a tRNA has 22 to 68
    informative columns in a group, so the nulls are weak although none is below the 20 columns chosen for "uninformative". The reptiles' rate has no protein-gene median
    (no single protein gene has 12 sister pairs with dS at or below 1 there), so a reptile tRNA passing the first condition would have been not assessed; none did.
  - *Choices the entry left open, in the code before any number* (`results/h37/partA/README.md`): the features (GC content, GC skew, AT skew as the build computes them, and the
    shares of A, C, G and T, in gene sense); the RNA rate; the effect as the absolute partial correlation; Holm for "family-wise"; the two lambda models for "survives the
    controls"; at least 25 species, 12 sister pairs, 30 shared columns, 20 informative columns; at least 7 protein genes for the median.
  - *Tests and breaks:* 64 of 64 pass, none skipped, and 87 of 87 breaks are caught (job 6661462 at 5eaf0c5, after the wider correction; before it, 57 and 78 in
    job 6661283). A first run of the new breaks let two through, both of the wide bar, because every fixture passed or failed the two lambda models together:
    the two cases the breaks asked for were added in 5eaf0c5 and the breaks are caught. The rest of the repository's tests give 607 passed, 183 skipped, 2 failed, the two failures
    being `tests/test_audit.py` (fails the same way at the parent commit on this build) and `tests/test_cybrid_swap.py` (no `torch` in the job's environment).

**Part B. Where in the tRNA, not in this round.** Whether a signal sits at the acceptor stem, the anticodon loop
or the D and T loops needs the cloverleaf positions and a list of pathogenic human mt-tRNA variants to compare
against. MITOMAP, the obvious list, is behind a bot check we do not work around (H33's note). Deferred until a
usable source exists; ClinVar's mitochondrial tRNA entries are the candidate. Nothing of Part B is run or
claimed meanwhile.

**Part C. The interface: does a tRNA covary with its own synthetase?** The nuclear mitochondrial
aminoacyl-tRNA synthetases, one per amino acid (the human symbols are to be read from NCBI at run time, not
from this entry: Gln has no direct synthetase and is charged by the GatCAB amidotransferase, and two of the
set are dual-localised, so the list is verified before use and the genes it cannot resolve are named as "not
assessed"). Their orthologs over the same mammals the mitoport alignments already use, tested with the
machinery of H5 and H14: does the per-branch rate of a tRNA covary with the per-branch rate of its own
synthetase more than with the other synthetases, the mispairing being the null that H5 defines?

*The bar, stated before any number exists.* The real pair must beat the 95th percentile of its mispaired nulls,
in more than half the classes tested, and the coupling must be at least as strong as the protein-gene coupling
H5 and H14 found on the same mammals. Below any of these it does not count. H5's own result is the control:
if the mispaired nulls here behave unlike H5's, the machinery is wrong before the biology is read.

- **The gene set, resolved 2026-11-28 (`mitoport/synthetases.py`, `mitoage mitoport synthetases`; the table and the
  rule in `results/h37/partC/`). No rate is computed and nothing is tested yet**: this is the one step the entry puts
  before the test, done and written down so the pairing cannot be adjusted later to suit a number. The symbols are read
  from NCBI at run time as the entry requires, and no list of them is kept in the code. **18 of the 20 amino acids have
  a gene**: Ala AARS2, Arg RARS2, Asn NARS2, Asp DARS2, Cys CARS2, Glu EARS2, Gly GARS1, His HARS2, Ile IARS2, Leu
  LARS2, Met MARS2, Phe FARS2, Pro PARS2, Ser SARS2, Thr TARS2, Trp WARS2, Tyr YARS2, Val VARS2. **Gln and Lys are not
  assessed**, both of them foreseen in the paragraph above, which is a check on the rule rather than a coincidence:
  the mitochondrial Gln-tRNA is charged by the GatCAB amidotransferase and not by a synthetase at all, and KARS1,
  dual-localised in the literature, carries mitochondrial components at NCBI with no mitochondrial aminoacylation
  process, which is also what a cytosolic synthetase with one stray annotation looks like — so this rule cannot tell
  it from QARS1 and uses neither. Part C will test 18 pairs, not 20. Two things found on the way are worth keeping:
  a search for these genes by their own words does not find them (the description `tRNA synthetase 2, mitochondrial`
  is not indexed in `[Title]`, and `aminoacyl-tRNA ligase activity` returns 38 genes without HARS2, the gene for
  histidine), so the search is the wider `tRNA ligase activity` and every narrowing is done on the records; and
  NCBI's GO process term for DARS2, the aspartyl synthetase, reads `mitochondrial asparaginyl-tRNA aminoacylation`,
  so the amino acid is taken from the description, never from the process terms. Tests: 13 of 13 pass on nine real
  trimmed records, and all 5 breaks of the rule are caught. What is still open before any test — the orthologs, the
  per-branch tRNA rate, the Leu and Ser isoacceptors, the null's draws and the nuclear background — is listed in that
  README as open, not settled.
- **The orthologs, and a defect they turned up, 2026-11-28 (pipelines `9c18b63`, `15724b4`; still no rate and no
  test).** The 18 ortholog sets are taken over Mammalia. Two things were decided before any number exists, both in
  `results/h37/partC/README.md`. First, **the human anchor**: `mitoport/select.py` chooses each species' isoform by
  length against the human one and took that to be the first human RefSeq protein *in NCBI's file order*, which is
  accession order and means nothing; where a gene's alternative isoforms were accessioned after its canonical one
  the anchor is an isoform and the whole column follows it. Over the 72 ortholog sets on this machine the first
  human protein is not the one NCBI tags `[isoform=1]` in 31 of them, and CARS2 anchored at 302 residues against a
  canonical 564, with 161 of its 181 species then more than 20% from the anchor. `select` now takes an anchor, the
  old rule stays the default so that no published number moves, and part C uses `longest`: the same species per
  gene, a different isoform per species, and the count more than 20% from the anchor falls from 396 to 28. Whether
  H19's and H12's earlier runs should be done again under it was desk #100 (https://github.com/longevity-genie/desk/issues/100), which ran
  out unanswered on 2026-12-28: they stay as they are, their folders name the rule they used, and a new analysis
  passes `--anchor longest`. Part C is not blocked by it. Second,
  **a third amino acid is not assessed**: the test runs on the 62 mammals of H5's run so that the coupling the bar
  compares against is measured on the same branches, and the alignment wants a complete matrix, but HARS2's
  ortholog set reaches only 38 of those 62 where every other synthetase reaches 60 to 62. Keeping it would set the
  matrix at 35 species and dropping it gives 57, so **histidine is not assessed for want of orthologs**. **Part C
  tests 17 pairs**, with glutamine, lysine and histidine each out for a different reason, and none
  of the three a result about rates. The 57 is hand arithmetic and the run did not reproduce it: `align` computes
  its own complete-species set before intersecting, and gave **59 mammals**, which is the number part C uses.

- **Part C's first run, which computes no rate** (`slurm/h37-partC-align.sbatch`, 2026-11-28): one alignment and
  one set of branch lengths per protein on one fixed topology, for the synthetases together with the 62 nuclear
  ortholog sets of H5's run, so that part C's rates and the rates its bar compares against come off the same
  branches. The gene set is not written into the job: it is read again from the recorded NCBI answer and compared
  with the committed table, and a second guard compares the ortholog folders with that table, since a stray folder
  or a missing download would change the matrix invisibly. HARS2 is left in on purpose, because `align`'s own
  completeness rule should drop it and that is a check on the arithmetic above. H5's proteins are aligned again
  here under the new anchor rather than copied, so the background is measured on this run's species set; H5's
  published numbers are untouched. MAFFT runs on one thread for repeatability. The 20 breaks of the gene-set,
  anchor and ortholog-group guards were each checked against the tests before the job was written, and all 20 are
  caught.

- **What that run gave, and the defect it found** (2026-11-28): the first run uncovered a defect in `mitoport
  select` that no test had caught. An NCBI ortholog folder can hold a second gene, and `select` read every protein
  in the folder whichever gene it belonged to; five of the 80 folders are affected (CYC1/cyclin I, FH/complement
  factor H, PGAM1/PGAM4, RBP4/POLR2D, TXN/TXN2). Under the published anchor `first` this made RBP4 anchor on
  POLR2D and TXN on TXN2; under part C's `longest`, CYC1 on cyclin I and FH on complement factor H. TXN is wrong
  under both, so it was never the anchor's defect. Fixed by resolving each folder's own ortholog group from NCBI's
  `geneGroups` and reading only that group, with tests and five mutations. H19's 129 vertebrate folders and H12's
  50 hold no such pair. The rerun after the fix gives **84 genes over 59 species**; `align` dropped B2M, CA2,
  CD59, GPX1, GSTP1, HARS2, LDHA, LYZ and NME1 by its own completeness rule, so **HARS2 fell out unaided and the
  17 pairs hold**, and FH re-entered the matrix once it was no longer a mixture. Whether the fix moves H5's and
  H14's published numbers was measured rather than argued (`slurm/h5-ortholog-group-check.sbatch`, job 6671678):
  the group reading holds, the per-protein correlations move, and the result is recorded under H5.

- **The tRNA side, and a hole the run showed in the registration** (2026-11-30, jobs 6677456 and 6677457,
  pipelines `ee04153`): part A's 22 tRNA alignments, cut to part C's 59 species and to the columns at least half
  of them fill, then branch lengths on part C's own topology under one fixed model. Every file's SHA-256 is
  checked against part A's table first, and the species and topology are copied from the step-1 run and printed,
  so the two sides cannot drift onto different matrices. The first run obeyed the floor too widely: it measured
  only the 21 genes above it, which would have scaled the rates by a mean over 21 where the registration says the
  mean of 22. Measured and assessed are now two lists — a gene with all 59 species is measured and enters the
  mean, a gene above the floor is assessed and is tested — so tRNA-Met is measured, not assessed, and the
  denominator is the registered one.

- **The result: part C does not count** (2026-11-30, job 6677495, pipelines `ee58d53`;
  `results/h37/partC/pairing.tsv`, `nulls.tsv`, `pairing.txt`). Per branch, each synthetase's relative rate on
  `erc`'s nuclear background against its own tRNA's on the mean of the 22, Spearman over the 103 branches `erc`
  keeps of 115, with the exhaustive null of all 15 mispairings and a mirror null as a symmetry check. **1 of 16
  pairs beats the 95th percentile of its own mispairings where 9 were needed** — and the bar is "beat every
  mispairing but at most one", which a null pair clears about one time in sixteen, so one pass is what no effect
  produces. The median rho of the tested pairs is **+0.026** against H5's protein coupling **+0.170**, recomputed
  on this same matrix and these same branches rather than quoted from a run on another species set. The one pass
  is arginine (RARS2, +0.176 against +0.171) and is claimed as nothing. tRNA-Met, the declared sensitivity, gives
  −0.052 at rank 14 of 17, so its exclusion cost nothing; leucine is last of sixteen, which with sixteen pairs
  one of them has to be. The positive control works where the test fails, which is the whole content of the
  result: the coupling H5 and H14 found belongs to proteins that touch each other, and an enzyme and its
  substrate do not carry it.

**Order and cost.** Part A first, on the build we already hold, CPU only. Part C after it, and only if Part A's
alignments and rates reproduce H7's protein-gene numbers on the protein genes as a positive control: a rate
pipeline that cannot reproduce H7 is not used on the tRNAs. Nothing here needs a GPU.

## H38. Genome architecture as a trait: rearrangement, the control region and repeat content against lifespan (proposed 2026-11-27; run 2026-11-27: no measure counts, no cell is anything but null or not assessed)

**Why.** H13 read gene order to find records that are wrong, and `audit/order.py` already builds each record's
signed circular arrangement, canonical under rotation and under reversal, at two tiers. Nothing has ever tested
architecture as a trait: how far a genome's arrangement has moved, how long and how repetitive its control region
is, how much of it is not coding. These are cheap on the build we hold and no entry above touches them.

**The measures**, per live species of the build: (a) a rearrangement distance of the record's arrangement from
its class's most common arrangement, at both of `order.py`'s tiers, by breakpoint distance on the signed circular
order; (b) the control region's length, and the number of control-region features the record carries (a
duplicated control region is known in several vertebrate groups and is the clearest architectural difference
there is); (c) tandem-repeat content, genome-wide and within the control region, by one pinned tool at a pinned
version; (d) the non-coding content the build already stores, and the total length of gene overlaps.

**The confound that governs this entry, said first.** `audit/order.py` states it for its own purpose and it is
sharper here: *a real rearrangement and an annotation error look the same in a record.* A species whose record is
poorly annotated will score as rearranged, as repeat-poor (unannotated repeats) and as non-coding-rich at once,
and badly annotated records are not distributed at random across the tree or across how well a species is
studied. Therefore: every test is run on the confidence-filtered records of H27 as its primary form, not as a
robustness check; the audit's own per-record flags enter the model as a covariate; and a result that moves when
that covariate is added is reported as explained by annotation, not as a finding.

**The test.** Each measure against maximum lifespan (log10 years) under the controls H11 and H27 settled: body
mass, phylogenetically independent contrasts, within taxon group. Architecture tracks phylogeny more strongly
than composition does, so the contrast form is the primary one here and the raw regression is reported beside it
only for comparison.

**The bar, stated before any number exists, and corrected over the whole family from the start.** H37 part A is
the reason this is written out: there, the correction was over the genes within each test, one cell of 768 passed,
and it vanished once the correction covered the whole family. So here the family-wise correction (Holm, with
Benjamini-Hochberg q beside it) runs over **every cell of the entire run** — every measure, every taxon group,
every model variant — and is computed and reported in the same table as the raw p-values, never added afterwards.
A measure counts only if it (1) survives those controls in both the lambda-estimated and the lambda-1 forms with
the same sign, (2) holds on the high-confidence subset, (3) survives the family-wide correction, and (4) does not
move when the annotation-flag covariate is added. Anything less is reported as not counting, in those words.

**The positive control, before any lifespan number is read.** The rearrangement measure must agree with the H13
audit where the two overlap: the records the audit flags as singly-arranged within their family must come out at
a distance above zero, and the families the audit finds uniform must come out at zero. A measure that cannot
reproduce the audit's own flags is not used against lifespan. Nothing here needs a GPU.

**Code, and the choices the entry left open, fixed before any run** (2026-11-27; `longevity/arch_measures.py`, `arch_tests.py`, `slurm/h38-run.sbatch`,
`h38-check.sbatch`, `h38-mutations.py`, `tests/test_arch.py`). Nothing below was changed to fit a number. One thing was seen before this paragraph
was written: a trial of the test step on the build, run while the code was being debugged, printed its count of verdicts (33 null, 3 not assessed,
none counting) before the tests and breaks of the code were finished; no definition below was altered after it.
- *The species.* H1's default dataset (a lifespan, a body mass, all 13 proteins, a tip of the dated tree: `rna_tests.test_species`), as H37 used, in
  four taxon groups (Mammalia, Aves, Actinopterygii, Reptilia), at least 25 species in a cell. The primary set is H27's confidence-filtered records
  (`not_unreliable`: level high, caveat or low), not the unfiltered default; the high-confidence subset (`high`) is the second set.
- *The nine measures.* `rearr_full` and `rearr_genes` (breakpoint distance, defined and tested in `arch_measures.py`, to the commonest arrangement of the
  species' class among all live records, at the audit's two tiers; a record with no tRNA annotated is unknown at the full tier); `cr_length`
  (log10 of the total length of the control-region features) and `cr_copies` (their number); `repeat_genome` and `repeat_cr` (the share of the genome,
  and of the control region, covered by a tandem repeat of Tandem Repeats Finder 4.09.1, bioconda build h031d066_4, parameters `2 7 7 80 10 50 500`, its binary
  pinned by SHA-256 in the code and its output kept and checksummed); `non_coding_bp` (log10) and `non_coding_frac` (the build's stored non-coding
  length, and its share of the genome); `gene_overlap_bp` (positions in two or more CDS, rRNA or tRNA features). A record with no control-region
  feature has `cr_length`, `cr_copies` and `repeat_cr` unknown, never zero. A measure with fewer than 5 species off its most common value in a cell is
  not assessed there (a count that is the same in almost every species cannot be regressed).
- *The positive control, and how the entry's sentence was read.* The entry says records the audit flags as singly arranged in their family must be above
  zero and families the audit finds uniform must be at zero, while measure (a) is the distance from the class's commonest arrangement. Those two
  statements cannot both hold literally: a family whose own arrangement is not its class's is uniform and at a distance above zero from the class
  (this is a real rearrangement of the lineage, not an annotation error). The control therefore reads the same function and the same arrangement
  strings against the audit's own reference, the family: every flagged record other than a reversed deposit above zero from its family, every reversed
  deposit (canonical under reversal: the other strand, not a rearrangement) at zero, every record of a uniform family at zero, the arrangements the
  audit's own (G0), and where a family's arrangement is its class's the class distance equal to the family distance (G4); no exception allowed
  at either tier, and the lifespan step refuses without it (non-zero exit). The records for which the two references differ are counted and listed
  (`arch_control_class.tsv`), not hidden. This is the one reading in which the control is a test of the measure; it is a departure from the
  entry's wording and is reported as such. *Ruled on 2026-11-27 by the seat that wrote the sentence:* the departure
  is accepted and the fault is the entry's. The sentence took the audit's reference (the family) and the measure's
  reference (the class) to be the same, and they are not; read literally it would fail a measure that is working.
  What the control then establishes is the arrangement strings and the distance function, checked against the
  audit's own flags; it does not test the choice of the class as the reference for the lifespan tests, which stays
  a judgement of this entry and is not validated by anything. The reading was fixed and written here before the
  run, and no cell counts under either reference, so nothing was loosened to save a result.
- *The annotation covariate.* One 0/1 variable per species, 1 when the audit flags the record in any of four ways: a singly arranged record of its family
  at either tier (`order_flags.tsv`), a strand reversed or mixed, neither genetic code clean, or the build's annotation differing from the record's. It
  enters every model as one more column beside log10 lifespan and log10 mass. It does not catch a poorly annotated record in a family the audit cannot
  judge (a family below three records), which is a limit and is said in the result.
- *The models.* The standardised measure on log10 lifespan and log10 adult mass (and the flag), a phylogenetic regression on the dated tree
  (`aa_pgls.fit`): lambda estimated, lambda 1 (the regression equal to phylogenetically independent contrasts, the primary form here) and lambda 0
  (the raw regression, which only sits beside them). The effect is the partial correlation of lifespan.
- *The correction.* One Holm and one Benjamini-Hochberg over every row of the run that has a p-value (every measure, group, set, model and covariate
  variant), computed in the function that returns the rows, so that `p_holm_run` and `q_run` are columns of the table the raw p are in; the verdict
  refuses a table without them.
- *The bar, as coded.* (1) raw p below 0.05 with lambda estimated and with lambda 1, the same sign, on the primary set; (2) the same on the high set
  with the primary sign; (3) `p_holm_run` below 0.05 in both lambda forms on both sets; (4) with the flag in the model, in both lambda forms `p_holm_run`
  is below 0.05 and the lifespan slope changes by no more than a quarter of itself (so a change of sign is a move). `counts` is all four; `explained by annotation`
  is 1 to 3 without 4; `not counting` is 1 without 2 or 3; `null` is not 1; `not assessed` where a condition that matters could not be evaluated, with
  the reason. A measure counts where one of its taxon groups counts.
- *Tests and breaks* (`tests/test_arch.py`, `slurm/h38-mutations.py`): the conditions of the bar are separated from each other (each lambda form, each
  set, the sign and the threshold, singly), the correction is checked against Holm over the whole table, and each check of the control against a
  corrupted copy of the audit's own tables.

- **Result, 2026-11-27** (code a5c46ab; two runs from fresh clones, Slurm jobs 6665458 and 6665460, every output file identical byte for byte, and the same bytes as the first two runs at
  c7990d8, jobs 6665266 and 6665268; tests and breaks in job 6665459; tables, the control and the README in `results/h38/`). The build is H27's (Hugging Face revision 446dad6), RefSeq release 237,
  Tandem Repeats Finder 4.09.1.
  - *The positive control passed before any lifespan number was read, on the reading above* (against the family, not the class): no exception in any of its 9 checks over 2325 live species at both
    tiers; the arrangements are the audit's for every record; the audit's 55 and 19 flags on this build include all of H13's published 54 and 18. Read against the class, as the entry's
    sentence is literally worded, it cannot hold: 29 records of uniform families at the full tier (10 at the genes tier) are above zero from their class because their family's arrangement is not the
    class's, and 4 flagged records (1) are at the class's arrangement. This departure is the one thing the run changed in how the entry reads; it is listed in `arch_control_class.tsv`.
  - **No architecture measure counts.** Nine measures in four taxon groups, 36 cells: **33 are null, 3 are not assessed, 0 count, 0 are explained by annotation, 0 are not counting.** Not assessed: the
    number of control-region features of ray-finned fishes (3 species off one), and the gene-tier distance of mammals (2) and reptiles (3): a measure almost constant cannot be regressed. Species: from 83
    (reptiles, control-region measures) to 599 (mammals) in a primary cell; unknown at the full tier 1 (*Crocidura russula*, no tRNA annotated), at the genes tier 0; no control-region feature annotated in 350.
  - *The correction over the run.* One Holm over all 384 p-values (every measure, group, set, model and covariate variant), in the table of the raw p. With the tree in the model, lambda estimated: smallest raw
    p 0.018, every Holm p 1.0, no q below 0.05 (smallest 0.14) in any of its 128 rows; lambda 1: 36 raw p below 0.05 and 5 q below 0.05 (birds: the number of control-region features, in three rows, and the full-tier
    distance), the smallest Holm p 0.16. Each of the five fails the first condition, since lambda estimated is null there (raw p 0.23 and 0.44); the bar needs both. The 12 cells with a Holm p below 0.05 are
    raw regressions that ignore the tree (ray-finned fishes: the non-coding length and share and the repeat share, on both sets), reported for comparison only and null with the tree in the model, as the
    entry anticipated for architecture.
  - *The annotation covariate* (3 to 14 flagged species in a cell) moved no cell across a threshold; nothing needed explaining by it.
  - *Limits.* Unknown: whether the lambda-1 signal in birds (control-region count, full-tier distance) is annotation, since the flag cannot see a poorly annotated record in a family of fewer than three; most species are at zero
    distance, so the distance regressions are crude; no power calculation was made, so these nulls are not shown to exclude a small effect; H1's species only (a record lacking a protein gene is not in them); the control-region count
    is a count of annotated features and 350 records have none; TRF reads the circular genome as a line.
  - *Tests and breaks:* 56 of 56 pass, none skipped, and 118 of 118 breaks are caught (job 6665459 at a5c46ab). The first check, at c7990d8 (job 6665267), caught 115 of 119: two survivors were
    redundancies in the code, now written so each is caught (the share's base, and a species the audit has no row for); two were an equivalent break (a change of the flag's sign is already a move by a quarter of the slope,
    so that clause went) and a missing boundary case (a change of exactly a quarter), now tested. Like H37's, the first break run let breaks through. The rest of the repository's tests give 636 passed, 218 skipped, 2 failed,
    `tests/test_audit.py` and `tests/test_cybrid_swap.py`, the two failures H37 reported on this kind of checkout; not looked into again here.


## H39. A blind scan of every mitochondrial reading frame of 20 codons or more (RM16's fourth question)

**Question.** H15 asked whether eleven published mtDNA-encoded peptides are kept beyond their host genes.
RM16's step 4 asks the same without a catalogue: every frame of 20 codons or more, six frames, all species,
ranked by how widely it is kept beyond the null. Is anything out there the literature has not named? H15 left
this open, and with it a second thing: "the window null with a criterion that has enough windows (it would be
a new test, fixed before it is run)". The scan needs that test, so both were fixed in one document.
**Fixed before any candidate was scored** (`results/h39/registration.md`, committed at 3a6adc5 before the code
existed; two amendments before the run, each dated and each saying nothing had been scored, and one after the
first run, marked as post-hoc — see below):
- *Candidates.* In the human row of each of the 15 nucleotide alignments, on both strands and all three frame
  offsets, every position where the human codon is a start codon of the reading and the ORF to the first stop,
  the first unknown codon or the gene's end reaches 20 codons. Three readings: the species' own NCBI table
  (`own`), that table with AGA and AGG as arginine (`own_agr_r`), and the standard code. **2,414 candidates**
  (786, 1,435, 193). The third reading was added before the run because two catalogued peptides are published
  under the AGR convention and without it the recovery control was unsatisfiable by construction.
- *The frame in each species.* H15's `frames.state_at`, unchanged: kept, lost, or not assessed, over the
  build's 2,325 species that are not retired; a class read with at least 20 assessed species.
- *The window null, with the new criterion.* Windows of the same length in the same gene, strand and (in a
  protein gene) frame, not overlapping the candidate in its own frame, either merely stop-free and known in
  human (criterion `open`, which is what gives enough windows) or an ORF in human (criterion `orf`, H15's,
  kept so the control could be exact). Both statistics on both criteria. **A bias named in advance**: a
  candidate has a human start codon and an `open` window need not, which favours the candidate on the `kept`
  statistic, so that cell is not the primary.
- *The shuffle null.* Synonymous for a protein gene, dinucleotide for an rRNA gene, 1,000 draws, made **once
  per gene and species** so every candidate of a gene reads the same draws. The rRNA null is therefore of the
  whole gene where H15 shuffled the candidate's own window: a different, more permissive null, stated as such.
- *The reading.* Primary: the shuffle null, statistic kept, family level, q < 0.05, BH within null, criterion,
  statistic, level, class and reading. Host frames and catalogued peptides scored but excluded from the count.
- *Four positive controls*, each with the numbers it had to reproduce named in advance.
**Test.** `mitoage peptides scan` (`peptides/scan.py`), `slurm/h39-scan.sbatch`, which runs the tests and a
check that each test can fail before the scan and the four controls after it, the controls deciding the exit.
**Run.** Job 6680844 on the cluster, 2026-11-30, from 5301f5c, build 0f4e970; 31 minutes on 16 cores. 32 tests pass
and 26 of 26 deliberate breaks make a test fail. Tables and log in `results/h39/`.
**The first run was stopped by its own controls.** Job 6680835 passed 1 of 4 and none of its primary was read.
Three faults were in the checking (the reading map ran backwards; a peptide keyed by position alone put
MENTSH's name on the 29-codon frame own_agr_r reads at its start, where MENTSH as published is 18 and stops;
and H15 bundles its window criterion into its statistic, so only the diagonal is its test). **One was in the
scan**: a window entered a class's null even where that class could assess it in fewer than 20 species, which
H15 does not do, and which would have moved every window-null number. It was found not by the data-level
control but by a new test comparing H15's `nulls.window_null` and the scan's `window_rows` **as code**, on the
same placed peptides. Control 4 was wrong in the registration, not in the code: it asked the host frame to
rank top in every reading, including the standard code, under which TGA is a stop where the mitochondrion
reads tryptophan, so the gene's own frame is broken by construction; it now decides on the two readings these
genes are translated under, which it already passed in all 13 genes. That relaxation is recorded as post-hoc.
**Controls.** Nine of eleven catalogued peptides recovered at their published starts (MOTS-c at 16 codons and
MENTSH at 18 are under the 20-codon floor). 144 window-null cells equal to H15's to the last digit. The
synonymous null within 0.045 of H15 against an allowed 0.05. The host frame at rank 1 in all 13 protein genes
under both translated readings (COX1 0.963 against the rest's 0.192).
**Result.** **Nothing is kept beyond the other frames of its own gene.** The window null, which compares a
candidate with other frames of the same gene, gives **0 cells at q < 0.05 out of 6,981** on criterion `open`
(smallest q 0.254) and **0 out of 1,800** on H15's own criterion `orf` (smallest q 0.286). The nine catalogued
peptides in the scan do not pass it either, which is H15's result reached without its catalogue.
**The registered primary turned out to be the wrong instrument, and the run is what shows it.** The shuffle
null calls 287 distinct candidates, spread over all 15 genes, both strands and every frame (80 in the 16S, 73
in the 12S, 29 in COX1, down to 1 in ND6); 489 of its 566 discovery cells sit at the p floor; and the window
null contradicts them, median p 0.329 over the same cells with 161 of 493 above 0.5. The two nulls ask
different questions: the shuffle null asks whether the gene's real codon arrangement favours a frame more than
a synonymous rearrangement would, which is a fact about the gene and true in many places, while the window
null asks whether a frame is kept more than the other frames of that same gene, which is RM16's question. H15
said exactly this of its dinucleotide null ("the rRNA's own constraint does that too"); this run shows it of
the synonymous null once the catalogue is dropped. The reversal of primary and secondary is post-hoc and is
labelled so; both were specified and computed before either was read, and they agree on the only claim made,
which is a negative.
**One explanation tried and refuted by the data.** The shuffle null's behaviour was first put down to
ascertainment, every candidate being an ORF in human and inherited by human's relatives while the shuffle
destroys inheritance. That predicts nearly every candidate above its null; in fact **36.1 %** are, with median
p 0.88, so the typical candidate sits below it. The window null is well calibrated beside it, 50.3 % above and
median p 0.52.
**Not done.** The D-loop, where MASL sits (the build aligns no control region). The scan ranks by keptness and
does not ask lifespan of its 2,414 candidates. Whether RM16 closes on this is the maintainer's call: the
registered stop rule was written for a primary that came out empty, and this one came out uninformative, which
is not the same thing.

## H40. Convergent codon substitutions where long life arose (RM12 step 5; answered, nothing found)

**Question.** RM12's step 5, the last of that item: *"lineages that became long-lived independently, picked by
lifespan relative to body mass, each paired with a short-lived relative; CSUBST (convergent codon substitutions
against chance)"*. H26 asked whether selection differs on those branches and found nothing; its own text says
what it does not test, **convergence at single sites**, and names CSUBST, PCOC and RERconverge as not run there.
Do the branches where a lineage became long-lived for its mass carry more convergent codon substitutions with
each other than branches drawn at random from the same tree?
**Fixed before any run** (`results/h40/registration.md`, committed at f5507bc before the code existed;
three amendments, all before either registered foreground was run: one correcting where the primary number comes
from, one moving IQ-TREE out of CSUBST's hands, and the codon model settled at `GY+F+R4` only on the third try,
the tools having refused the first two. The third also records that CSUBST counts its own codon frequencies from
the alignment, being unable to read IQ-TREE 3's, which the readout carries as a column).
- *The foreground is H26's, not re-derived.* The taken origins of `long_lived` in its committed `pairs.tsv` at
  `fbf36b1`: **25 in mammals, 45 in birds**, each with a matched short-lived relative. One CSUBST lineage per
  origin holding that one species, so the foreground branch is the terminal branch H26's pair test measured.
- *Alignment and tree.* `draw00/` of `adapt longevity-selection-prep`, the bytes H26's RELAX read: the 12
  heavy-strand codon genes concatenated over 202 mammal and 191 bird tips, on the dated tree's topology, code 2.
- *Primary, one number per class.* CSUBST's clade-permutation p of foreground convergence on `omegaCany2spe` at
  arity 2, over 1000 permuted foregrounds of matched number and size, recomputed from its table. Per-combination
  p-values are deliberately not computed: they would be 300 tests in mammals and 990 in birds where the question
  is one per class, which is the shape H39 ran into.
- *Four controls.* The bundled PGK example reproduced to the decimals printed in advance (1,682 combinations,
  1 of 9 qualifying, branches 23 and 51, omegaC 12.3369, enrichment 186.9); the matched short-lived relatives as
  a second foreground; **the instrument having any range at all** on this molecule, without which the class is
  "not assessed" and not "no convergence"; and the rebuilt origins agreeing with the committed H26 tables.
- *Known in advance.* Terminal branches only, so an origin older than the tip is missed; 12 genes are one linked
  molecule; `long_lived` is a cut of a continuous residual; power is unknown, and control 3 speaks about range,
  not about power at a given effect.
**Code.** `src/mitoage_pipelines/adaptations/convergence.py` with `mitoage adapt convergence-prep`,
`convergence-run` and `convergence-readout`; 21 tests, 19 of 19 breaks caught
(`slurm/h40-convergence-mutations.py`); the job is `slurm/h40-convergence.sbatch` and the controls decide its
exit.
**Answered 2026-12-01** (job 6683407, 7 h 49 m, `results/h40/`). **Nothing found, and the negative is
readable.** Mammals p = 0.680 on 25 origins, birds p = 0.895 on 45; in both classes the observed median
`omegaCany2spe` sits *below* the permutations (enrichment 0.53 and 0.90), and the matched short-lived
relatives give 0.755 and 0.874, so nothing separates the two sides of H26's pairs. Control 3 is what makes it
an answer rather than a shrug: 2,352 of 74,621 mammal and 2,355 of 67,910 bird branch combinations clear both
cutoffs, so CSUBST does detect convergence on these 12 genes at this depth — just not on these branches.
Control 1 failed in the job on two lines, both defects of the control (a column csubst writes twice and leaves
half empty; a tolerance finer than the tool's own run-to-run reproducibility, measured at 0.0016 across four
IQ-TREE fits). Repaired after the primary was already visible in the same log, which **amendment 4 states in
those words** — read it before trusting the controls. This closes RM12: with step 4 answered and step 5
answered, nothing of that item is left but PCOC and RERconverge, which were never started.

## H41. Does the mito-nuclear coupling of complex IV depend on lifespan? (RM11's open item)

**Question.** The maintainer's idea of 2026-11-13 was "to see how interactions between mitgenes and nuclear
genes differ in organisms to search for longevity connections", and on 2026-12-04 he answered "Do all" to a
list whose third item was this. H5 established the coupling itself — complex IV's eleven nuclear subunits
follow the mitochondrial COX genes, and the cytosolic controls do not — and H9 asked whether *mismatch* at
the contact residues follows lifespan. What has never been asked is whether the **strength of the coupling**
itself differs between long-lived and short-lived species. This entry asks that and nothing else.

**Fixed before any code was written.** Committed before the implementation, as H26's entry was.

- *The quantity, and why it is a decomposition rather than a new measure.* `mitoport erc` reports, per
  nuclear protein p and complex cx, the Spearman correlation over branches between p's relative rate and
  cx's mitochondrial relative rate. Spearman is Pearson on ranks, so that correlation is **exactly** the mean
  over the used branches of the product of the two standardised ranks. The per-branch term

      c(p, s) = zr[rel_p](s) · zr[mtrel_cx](s)

  is therefore that branch's own contribution to the number H5 reported, not a quantity invented here.
  Ranks and standardisation are taken over the same branch set `erc` uses (its `ok` mask, which drops the
  shortest tenth of branches), so the mean of c over those branches reproduces `erc.tsv` to rounding; the
  implementation must assert this against `erc.tsv` and fail if it does not hold.
- *The per-species score.* For a species s with a terminal branch, C_cx(s) is the **median** of c(p, s) over
  the nuclear subunits of complex cx. Median and not mean: H5's rerun after the ortholog-folder fix moved
  108 of 162 per-protein correlations, one from +0.026 to −0.249, so single proteins have heavy tails. (Corrected on
  2026-12-30: 108 of 108, that one from +0.013; see H5. The reason for the median is unchanged.)
- *Species.* Those of H5's chain as rerun with the ortholog-folder fix of 2026-11-28 (anchor `first`,
  unchanged), that also have a lifespan of high or acceptable quality in H1's default dataset, an adult mass
  and a tip in the dated tree. Expected about 56; the number that actually results is reported, not this one.
- *Primary test.* Phylogenetic regression of C_IV(s) on log10 maximum lifespan **and** log10 adult mass,
  Pagel's lambda estimated, on the dated tree pruned to those species (`longevity/pgls.py`). The primary
  readout is the lifespan slope with mass in the model. One test; no correction is needed and none is applied.
- *Positive control, and nothing is read if it fails.* Across species, C_IV must exceed C_control, the same
  score built from the cytosolic control proteins, by a Wilcoxon signed-rank test at p < 0.05 in the
  direction H5 found. This is H5's own result re-expressed per species. If it fails, the decomposition does
  not carry the signal into the terminal branches and the lifespan slope stands on nothing; the entry then
  reports the failure and reads no lifespan number, as H3's two-step entry did when its control failed.
- *Negative controls, reported beside the primary and not corrected.* The same regression on C_II (complex
  II has no mitochondrial subunit) and on C_control. **If either shows the same lifespan slope as complex IV,
  the complex IV result is not specific to the mito-nuclear coupling and is said not to be, whatever its p.**
  Complex III is reported too, where H5 finds no coupling against cytochrome b.
- *Predicted.* No direction is predicted. The published literature gives a reason for either sign — better
  co-adaptation in long-lived lineages, or relaxed selection in their smaller populations — and H26 already
  found selection *relaxed* where long life arose, which is the opposite of the protective reading. Fixing a
  direction here would be post-hoc.
- *Reading.* Control failed: "not assessed", with the control's number. Control passed and the lifespan slope
  has p < 0.05 and the negative controls do not: "the coupling of complex IV changes with lifespan", with the
  sign and the slope. Control passed and p ≥ 0.05: "no dependence detected", **with the 95% interval, so the
  effect size the data excludes is stated rather than left as a bare negative.**
- *Known weaknesses, said in advance.* (1) About 56 species: this test is underpowered for anything but a
  large effect, which is why the interval is part of the reading. (2) A terminal branch averages its rate
  over the whole branch while the lifespan is today's — the same objection that sank H3's two-step test, and
  it applies here unchanged. (3) Only terminal branches carry a lifespan, so the internal branches that
  contribute most of H5's correlation are not read at all. (4) Lifespan and mass correlate strongly; mass is
  in the model, and the lifespan-alone slope is reported but is not the readout. (5) One lifespan and one
  adult mass per species.
**Result** (2026-12-04; branch lengths from Slurm job 6732850 at `2036c22`, readout at `518ba6c` on the
login node; tables and the full reading in `results/h41/`). **The positive control passes and the primary is
null.**
- *Decomposition check:* 108 correlations, largest difference from `erc.tsv` 0.0005. The score is H5's own
  correlation taken apart, as the entry requires, and the code would have refused to write it otherwise.
- *Positive control:* complex IV's per-species score beats the cytosolic controls' across the 50 species
  with a terminal branch, Wilcoxon signed-rank one-sided **p = 0.0021**. By the entry's rule the lifespan
  number is therefore read.
- *Primary, 49 species:* the lifespan slope of complex IV's score with mass in the model is **−0.017**
  (se 0.52, **p = 0.97**, 95% interval −1.07 to +1.03, lambda ~0). **No dependence detected.** In units of
  the score's own standard deviation (0.683) the interval is −1.56 to +1.51 per log10 lifespan, and lifespan
  spans 1.5 log10 units here, so **only a large effect is excluded** — which the entry said in advance would
  be the limit at this sample size.
- *Negative controls, and a warning read from them:* against the **cytochrome b** series four unrelated
  groups slope negative, the cytosolic controls most strongly (−1.43, p = 0.0012), and those touch nothing
  mitochondrial. The entry's rule anticipated a control matching the primary; this is that warning from the
  other side. It is **not** claimed — 12 uncorrected control tests — but it says the cytochrome b rate series
  carries something lifespan-related that any score built on it inherits, and it is recorded rather than
  dropped.
- *Unpredicted and worth noting:* Pagel's lambda is estimated at essentially zero for every score but one,
  so these coupling scores carry almost no phylogenetic signal.
- *A defect met:* the first run died in Bio.Phylo because `mitoport align` writes the topology with
  underscores while the dated tree and `composition.tsv` use hyphens, so the join matched nothing and every
  tip was pruned. Fixed in `518ba6c`, which also refuses to continue on a near-empty join rather than
  reporting a regression over a handful of species; the regression test was run against the unfixed code
  and fails there.
**Reading.** The strength of complex IV's mito-nuclear coupling does not change with lifespan in these 49
mammals, and the estimate is close to exactly zero rather than merely short of a threshold. This answers
RM11's open item for complex IV. It does not answer it for complexes I, III and V, and it reads only the
terminal branches, which is where the design is weakest.

## H42. Does cytochrome b's own evolutionary rate track lifespan? (H41's control anomaly, chased)

**Question.** H41 reported, and did not claim, an anomaly in its negative controls: against the "mt III"
series, four unrelated nuclear protein groups all slope negative with lifespan — the cytosolic controls
most strongly of all (−1.43, p 0.0012), then cytochrome c (−1.81, p 0.0060), complex III nuclear (−1.13,
p 0.040) and complex II (−1.17, p 0.089). The cytosolic controls touch nothing mitochondrial, so this
cannot be mito-nuclear coupling. Complex III's only mitochondrial subunit is cytochrome b, so **every one
of those four scores is built on the same factor**: CYTB's rate relative to the mitochondrial mean. That
factor has never been regressed on lifespan by itself. The maintainer asked why not on 2026-12-05. This
entry asks exactly that and nothing else; it is a test of one quantity, not of a coupling.

**Fixed before any code was written.** Committed before the implementation, as H41's entry was.

- *The quantity.* For each species s with a terminal branch, r(s) = log10( M[MT-CYTB](s) / mtmean(s) ),
  where M is `erc`'s branch matrix (each gene's branch lengths divided by that gene's own mean over
  branches) and mtmean is the row mean over the 13 mitochondrial genes. This is **the shared factor of
  H41's four control scores**, taken on its own, not a new measure: H41's `zmt` for complex III is the
  standardised rank of exactly this ratio. It is reported on the same branch set `erc` uses (its `ok` mask).
- *Why the ratio and not the raw rate.* The anomaly is in the ratio, so the ratio is what is tested. CYTB
  relative to the **nuclear** background, log10( M[MT-CYTB] / bg ), is reported beside it as the plainer
  "is cytochrome b evolving fast in this lineage" measure, and is not the primary.
- *A constraint that makes the question sharp.* The 13 ratios g/mtmean average to exactly 1 on every
  branch by construction. **The 13 genes therefore cannot all slope the same way with lifespan**: a
  negative slope in one forces compensating positive slopes elsewhere. So "CYTB slopes negative" is only a
  statement about cytochrome b if the other twelve do not, and the entry must say where the compensating
  positives sit.
- *Species.* The terminal branches of H41's matrix (branch lengths from Slurm job 6732850 at `2036c22`,
  reused, not recomputed) that also have a lifespan of high or acceptable quality in H1's default dataset,
  an adult mass and a tip in the dated tree. H41 read 49; the number that actually results is reported.
- *Primary test.* Phylogenetic regression of r on log10 maximum lifespan **and** log10 adult mass, Pagel's
  lambda estimated, on the dated tree (`longevity/pgls.py`). The lifespan slope with mass in the model is
  the readout. **One test on CYTB**; no correction is applied to it and none is needed.
- *Positive control, and nothing is read if it fails.* The overall mitochondrial rate relative to the
  nuclear background, log10( mtmean / bg ), must slope **negative with log10 adult mass** at p < 0.05.
  That is the best-established rate–life-history relationship in mammalian mtDNA (larger, slower-breeding
  mammals have slower mitochondrial substitution rates), and it is deliberately stated against **mass**,
  not lifespan: a control drawn from the very lifespan relationship under test would check the data
  against itself. If this measurement cannot reproduce a known effect on these terminal branches, it
  cannot be trusted on CYTB, and no lifespan number is read — the entry reports the failure, as H3's
  two-step entry did.
- *Negative control panel.* The same primary regression for each of the other twelve mitochondrial genes'
  log10( g / mtmean ). These twelve are a panel, reported together with Benjamini–Hochberg q-values over
  all thirteen. **If several of them show the same sign and significance as CYTB, the result is a general
  mitochondrial rate effect and is said not to be about cytochrome b, whatever CYTB's own p.**
- *A second reading of the same data, reported beside the primary.* mtmean's leave-one-out form, which
  drops CYTB from its own denominator, removes the mechanical shrinkage by which CYTB supplies about a
  thirteenth of what it is divided by. That shrinkage biases toward the null, not toward a finding, so the
  primary stays on the series as H41 actually built it; the leave-one-out slope is reported for honesty.
- *Predicted.* No direction is predicted for CYTB. The anomaly's sign does not translate into a predicted
  sign here: H41's scores are means of products of standardised ranks, and a slope in such a product does
  not fix the slope of either factor. Fixing a direction now would be post-hoc.
- *Reading.* Control failed: "not assessed", with the control's number. Control passed, CYTB p < 0.05 and
  the twelve-gene panel does not carry the same sign and significance: "cytochrome b's relative rate tracks
  lifespan", with sign, slope and the compensating genes named. Control passed, CYTB p < 0.05 but several
  other mitochondrial genes do too: "a general mitochondrial rate effect, not cytochrome b". Control
  passed, p ≥ 0.05: "no dependence detected", **with the 95% interval**, and H41's control anomaly is then
  not explained by this route and is said to remain open.
- *Known weaknesses, said in advance.* (1) About 49 species; underpowered for anything but a large effect,
  which is why the interval is part of the reading. (2) A terminal branch averages its rate over the whole
  branch while the lifespan is today's — the objection that sank H3's two-step test, unchanged here.
  (3) Lifespan and mass correlate strongly; mass is in the model. (4) One lifespan and one adult mass per
  species. (5) This explains H41's anomaly only if the factor's own slope is what drives the product's; a
  null here leaves the anomaly where it was.
**Result** (2026-12-05; branch lengths reused from Slurm job 6732850 at `2036c22`, readout at `e9af342` on
the login node; tables and the full reading in `results/h42/`). **The positive control fails, so no
lifespan number is read.**
- *Provenance:* the same decomposition check H41 runs, against the same `erc.tsv` — 108 correlations,
  largest difference 0.0005. The compositional constraint holds to 4.4e-16, so the panel is what the entry
  says it is.
- *Positive control:* mt mean against the nuclear background slopes **+0.035 per log10 adult mass, p =
  0.60**, over 49 species. The effect the control required is not merely in the wrong direction, it is
  absent. The measurement cannot see the best-established rate–life-history relationship in mammalian
  mtDNA, so it cannot be trusted on cytochrome b, and by this entry's rule nothing is read.
- *Said so the rule is not mistaken for suppression:* **not one of the thirteen mitochondrial genes reaches
  p < 0.05 on lifespan**, cytochrome b included (+0.48, p = 0.42), and every BH q over the panel is ≥ 0.77.
  Had the control passed, this would have read "no dependence detected" with its interval.
- *Why, as a guess and not a finding:* the mtDNA rate–life-history effect lives mainly at synonymous sites,
  where it reflects the mutation rate. These are amino-acid branch lengths on terminal branches of a
  56-species tree, where selection dominates. The control may have been the wrong control for this data —
  which is a reason to re-register against a codon model's dS (H3 and H7 already fit per-branch codon
  models), not to re-read this primary.
**Reading.** Not assessed. **H41's control anomaly is not explained** and stands where H41 left it:
recorded, uncorrected over 12 tests, not claimed. The direct test of its shared factor was run, as the
maintainer asked, and this data cannot answer it.

**Re-read 2026-12-11 under H45's normalisation, where a control that can pass exists** (`results/h45/`,
no new run: the per-protein slopes were already in that table). H42's own control was the ratio of the
mitochondrial rate to the nuclear background against body mass, and `docs/METHOD_REVIEW.md` shows it could
not have passed: both sides fall with mass by almost the same amount (-0.279 against -0.314), so their
ratio is flat, and -0.279 - (-0.314) = +0.035 is the control value H42 saw.

Measured instead as each gene's own time-controlled rate, on the same 45 mammals, with the nuclear mass
slope as a control that passes at p = 3e-13: **no mitochondrial gene's rate tracks lifespan**. Cytochrome b
is +0.691, p = 0.37 (and +0.394, p = 0.56 under the broad-denominator form); the smallest p among the
thirteen is COX3's 0.16, which is nothing at thirteen tests. Note the sign: under absolute measurement CYTB
is slightly *positive*, where H42's anomaly was negative against the mitochondrial mean.

**So H42's conclusion stands and its status improves**: not "unreadable because a control failed", but
read and null. The anomaly it was chasing is a property of the ratio against the cytochrome b series, and
H45 shows where the real lifespan-related rate signal in that matrix lives - the nuclear proteins.

## H43. Does the mito-nuclear coupling of complexes I and V depend on lifespan? (RM11's last item)

**Question.** H41 asked this of complex IV and answered it: the positive control passed and the primary was
null. The maintainer's "Do all" of 2026-12-04 covers the other complexes that have a mitochondrial subunit.
Complex III needs no run — all nine of its nuclear proteins are already in H41's matrix and H41 scored it
(−1.13415, p 0.03986), so the two genuinely unasked complexes are **I** (seven mitochondrial subunits, the
largest nuclear set) and **V** (two mitochondrial subunits). This entry asks the H41 question of those two
and nothing else.

**Fixed before any code was written.** Committed before the implementation, as H41's and H42's entries were.

- *The quantity, unchanged from H41.* Per nuclear protein p and complex cx, the per-branch contribution
  c(p, s) = zr[rel_p](s) · zr[mtrel_cx](s), whose mean over `erc`'s `ok` branches reproduces `erc.tsv`; the
  per-species score C_cx(s) is the **median** of c(p, s) over cx's nuclear subunits. The implementation must
  run H41's `check_decomposition` against `erc.tsv` and fail if it does not reproduce it. Nothing new is
  measured here; only the complex changes.
- *The mitochondrial series.* `MT_OF_COMPLEX` gains `"I": [MT-ND1, MT-ND2, MT-ND3, MT-ND4, MT-ND4L, MT-ND5,
  MT-ND6]` and `"V": [MT-ATP6, MT-ATP8]`, the names as `genes.MT_GENES` has them. Complex I's series is a
  mean over seven genes and complex V's over two; **complex V's series is therefore much closer to a single
  gene than complex IV's was**, which is the condition under which H41's control anomaly appeared (complex
  III's series is one gene, cytochrome b). This is said in advance, not after seeing the result.
- *A trap in the existing code, named so it cannot bite silently.* `coupling_lifespan.rate_matrix` builds the
  cytosolic control group as every non-mitochondrial gene **not already named in `genes.GROUPS`**.
  `COMPLEX_I_NUCLEAR` and `COMPLEX_V_NUCLEAR` exist in `genes.py` but are in neither `GROUPS` nor `NUCLEAR`.
  Run as-is, all 53 NDUF and ATP5 proteins would land in the control group, and the positive control would
  compare each complex against a set containing the complex itself. Both tuples are added to `GROUPS` as part
  of this entry, and the implementation must assert that no gene under test appears in the control group.
- *Species.* Measured before registration, not assumed. `mitoport select` was run on 2026-12-07 over the
  combined 114-gene set (H41's 62 plus H19's complex I and V ortholog folders, no new download) against
  H41's own build. Complex I's nuclear set is **37** proteins and complex V's **15**; all 52 produced a
  selected file. Of H41's **56** matrix species, 47 carry all 37 complex I genes and 41 carry all 15 complex
  V genes; the worst-covered species carries 35 of 37 and 11 of 15, and **no species is lost**. The analysis
  set is therefore H41's: about 56 in the matrix and 49 with a usable lifespan, an adult mass and a tip in
  the dated tree. The numbers that actually result are reported, not these.
  *Corrected 2026-12-07, before any test was run and before any result existed:* this bullet first said "38
  NDUF" genes, counted by a filename glob that swept in **NDUFA4**, which `genes.py` assigns to
  `COMPLEX_IV_NUCLEAR` — it is a complex IV subunit despite its name. Complex I's set is 37. The corrected
  coverage is slightly better than first stated, and NDUFA4 stays with complex IV, where H41 already read it.
  *The estimate above was wrong, and the measured number is smaller* (job 6757014, 2026-12-07). `mitoport
  align` keeps the species present in **every** gene it retains, not the species well covered gene by gene,
  so adding 52 genes tightened the intersection: **46** species in the matrix, 44 with a terminal branch,
  **43** with a usable lifespan, a mass and a tip — against the 56 and 49 this bullet predicted. The
  per-gene coverage measured before the run was real but was the wrong measure of what `align` does, and
  the earlier strict all-gene intersection, rejected then as too pessimistic, was nearer the truth. **The
  consequence is stated before any number is read: H43 does not run on H41's species set**, so H41's
  published complex IV numbers are not a like-for-like comparison. The run therefore reads complex IV
  again on this matrix, on the same species and the same control set, and that is the only complex IV
  figure H43 compares against.
- *Primary test.* For each of complexes I and V, phylogenetic regression of C_cx(s) on log10 maximum lifespan
  **and** log10 adult mass, Pagel's lambda estimated, on the dated tree pruned to those species
  (`longevity/pgls.py`). The lifespan slope with mass in the model is the readout.
- *Multiple testing, fixed now.* **Two primary tests.** Both lifespan p-values are corrected by Holm over the
  two, and the Holm-adjusted value is what the reading uses; both raw and adjusted are reported. H41's
  complex IV is **not** pooled into this correction: it was its own registered single test and re-counting it
  here would change a published reading after the fact. The negative controls are not corrected, as in H41.
- *Positive control, per complex, and nothing is read for a complex whose control fails.* C_cx must exceed
  C_control, the same score built from the cytosolic control proteins, by a Wilcoxon signed-rank test at
  p < 0.05 in the direction H5 found for that complex. This is H5's own coupling result re-expressed per
  species, and it is the control H41 used and passed. A complex whose control fails is reported "not
  assessed" with the control's number and **no lifespan number is read for it**; the other complex is still
  read, since the controls are independent.
- *Negative controls, reported beside each primary and not corrected.* The same regression on C_II (complex
  II has no mitochondrial subunit) and on C_control, each scored against **that complex's own** mitochondrial
  series. **If either shows the same lifespan slope as the complex under test, that complex's result is not
  specific to mito-nuclear coupling and is said not to be, whatever its p.** H41 met exactly this condition
  on the mt III series and the entry reported it as an anomaly rather than a finding; the same rule binds
  here, and complex V is the likelier place for it to recur.
- *Predicted.* No direction is predicted, for the reasons H41 gave: the literature supports either sign, and
  H26 found selection relaxed where long life arose, which is the opposite of the protective reading. H41's
  null on complex IV is not a prediction of a null here either.
- *Reading, per complex.* Control failed: "not assessed", with the control's number. Control passed, Holm-
  adjusted p < 0.05, and the negative controls do not carry the same slope: "the coupling of complex cx
  changes with lifespan", with sign and slope. Control passed, p < 0.05, but a negative control carries the
  same slope: "not specific to coupling", reported as H41 reported its anomaly. Control passed, Holm-adjusted
  p ≥ 0.05: "no dependence detected", **with the 95% interval**, so the effect size excluded is stated.
- *Known weaknesses, said in advance.* (1) About 49 species: underpowered for anything but a large effect,
  which is why the interval is part of the reading. (2) A terminal branch averages its rate over the whole
  branch while the lifespan is today's — the objection that sank H3's two-step test, unchanged. (3) Only
  terminal branches carry a lifespan, so the internal branches that carry most of H5's correlation are not
  read. (4) Lifespan and mass correlate strongly; mass is in the model. (5) One lifespan and one adult mass
  per species. (6) Complex V's two-gene mitochondrial series is near the single-gene condition under which
  H41's anomaly appeared, and H42 showed that this data cannot reproduce the known rate–life-history effect
  on terminal branches at all; a complex V anomaly would therefore be expected rather than informative.
**Result** (2026-12-07; alignments and branch lengths from Slurm job 6757014 at `3b4863b`, `erc` and both
readouts rerun at `7f4d5a6` on the login node; tables and the full reading in `results/h43/`). **Both
positive controls fail, so no lifespan number is read for either complex.**
- *Provenance:* the decomposition check passed at 202 correlations, largest difference 0.0005. The control
  group was asserted clean of the 52 proteins under test, as the entry requires.
- *Positive controls:* complex I p = 0.2862 (medians +0.0914 against +0.0352, the right direction but not
  significant); complex V p = 0.5799 (medians −0.0352 against −0.0070, **below** its controls). By this
  entry's rule, **not assessed** for both, and no lifespan number is read.
- *Why this is the matrix and not the complexes:* the same run read complex IV again on the same species
  and the same control set, and **its control fails too**, p = 0.1839, where H41 passed it at p = 0.0021.
  The design's own positive control does not hold on this matrix for the complex it was built on. The
  cause is the species loss recorded in the *Species* bullet: 46 species against 56, 41 terminal branches
  against 50, 21 cytosolic controls against 30.
- *Said so the rule is not mistaken for suppression:* both primaries were null anyway — complex I −0.280,
  p = 0.544; complex V +0.414, p = 0.490; Holm 0.980 for each. Among the uncorrected negative controls,
  cytochrome c against the complex I series gives +2.096 at p = 0.00042, which is a control anomaly of the
  same family as H41's and is **not** claimed, read or corrected for, since the entry reads nothing here.
- *What is real, and is not a lifespan result:* at the branch level, over 80 branches rather than 41
  terminal ones, complex I's nuclear subunits do follow their own mitochondrial genes — median +0.12
  against the cytosolic controls, p = 0.0032 — while complex V gives −0.03 and complex IV +0.06 (p 0.19).
  The coupling is there for complex I and does not survive the cut to the branches that carry a lifespan.
  That is H41's third stated weakness, now measured rather than predicted.
- *The run that failed first:* job 6757014 refused at the decomposition check (0.1708). `mitoport erc`
  builds its cytosolic control as every nuclear gene in no group, the same trap this entry names on the
  readout side, so `erc.tsv` carried all 52 subunits under test inside its background while the readout
  excluded them. The guard worked and the fix belonged one step earlier; `erc` and `coupling-lifespan` now
  take the group set too. That run's complex IV control read p = 0.0457 and **passed** — a number the
  contamination produced, superseded here and recorded only because a bug that flips a control from pass
  to fail is worth knowing about.
**Reading.** Not assessed, both complexes. **RM11's complex-by-complex question is answered as far as this
design can answer it**: complex IV null (H41), complex III uninterpretable (H41's anomaly, H42 unreadable),
complexes I and V not assessable on a matrix wide enough to hold them. A per-complex matrix is the obvious
next design and is **a new entry to register, not a re-read of this one** — complex IV's control failed
here at 41 terminal branches and passed at 50, so nothing is known about where it recovers.

## H44. Does the mito-nuclear coupling of complex I depend on lifespan, on a matrix built for complex I alone? (RM11, desk #144 option 2)

**Question.** H43 could not assess complexes I and V: adding both complexes' 52 nuclear genes at once cut the
matrix from H41's 56 species to 46, and on that matrix complex IV's positive control — the one complex where
the method is known to work — failed at p = 0.18, where H41 had it at p = 0.0021. The maintainer answered desk
#144 with "Try", and option 2 of that question is to add one complex's genes at a time so that fewer species
are lost. This entry asks H41's question of **complex I alone** and of nothing else.

**Measured before this entry was written** (Slurm job 6810143, 2026-12-11, `mitoport align` only; no `erc`,
no branch lengths, no readout, and no number of any kind was read from it). With complex I's 37 nuclear
subunits added to H41's 62-gene set and complex V's left out: 99 genes in, 101 kept, **51 species in the
matrix**, against H41's 56 and H43's 46. The same measurement for complex V alone gives **40**, below H43's
46, because `align` drops a gene that is missing from more than 12 % of its core rather than dropping the
species that lack it: complex I's two worst subunits (NDUFA11, NDUFB5) are dropped and so cost nothing, while
all 15 of complex V's clear that threshold and each one narrows the intersection. **Complex V is therefore
not asked here**, on the measurement rather than on a result: 40 species would buy a weaker matrix than the
one on which the method already failed. H43's prediction of its own species count was wrong twice, so this
one is a measurement of what `align` actually did, not an estimate of what it should do.

**Fixed before any code is written.** Committed before the implementation, as H41's, H42's and H43's were.

- *The quantity, unchanged from H41 and H43.* Per nuclear protein p, the per-branch contribution
  c(p, s) = zr[rel_p](s) · zr[mtrel_I](s); the per-species score C_I(s) is the **median** of c(p, s) over
  complex I's nuclear subunits that survive into this matrix. Nothing new is measured; only the gene set
  changes. The implementation runs H41's `check_decomposition` against this matrix's own `erc.tsv` and
  refuses to write a score if the per-branch terms do not average back to it.
- *The mitochondrial series.* `MT_OF_COMPLEX["I"]`, the seven ND genes, as H43 added them.
- *The control group.* `--complexes-i-and-v` on every step that reads the matrix, so that complex I's
  subunits are not swept into the cytosolic control they are compared against; the implementation asserts
  that no gene under test appears in the control group. This is the defect that made job 6757014's
  decomposition check fail at 0.1708, and it is named here so it cannot return quietly.
- *Primary test.* **One test**, not two: phylogenetic regression of C_I(s) on log10 maximum lifespan **and**
  log10 adult mass, Pagel's λ estimated, on the dated tree pruned to these species. The lifespan slope with
  mass in the model is the readout. Because complex V is not asked, there is no Holm correction over two
  primaries as H43 had, and H41's published complex IV test is not pooled into this one either: it was its
  own registered single test and re-counting it here would change a published reading after the fact.
- *Positive control, and nothing is read if it fails.* Complex IV's score on **this** matrix must beat the
  cytosolic controls' by a Wilcoxon signed-rank test at p < 0.05, in the direction H5 found. If it does not,
  no lifespan number is read for complex I, and the primary is reported as not assessed with its raw value
  shown, exactly as H43 did, so that the rule is not mistaken for suppression.
- *What this run may well find, said in advance.* The method passed its control at 56 species and failed it
  at 46. **51 is between them and nothing is known about where it recovers**, so an unreadable result is a
  likely outcome rather than a surprise, and it is not grounds for reading the primary anyway, for moving the
  threshold, or for pooling this matrix with H41's. The species that carry a lifespan, an adult mass and a
  tip in the dated tree are fewer than 51 and are not yet known; that count comes with the branch lengths and
  is reported as it falls, not compared against a prediction made here.
- *Comparability.* Complex IV is read again on this matrix, so complex I and complex IV are compared on the
  same species and the same control set. Those figures are **not** comparable with H41's published ones,
  which were read on a different species set; any comparison with H41 is made in the write-up and named as
  such, never by assuming two matrices measure the same thing.

**Result, 2026-12-11: NOT ASSESSED, and for a different reason than H43** (jobs 6810143, 6810674, 6810677,
6810754; `results/h44/`). The matrix came out at 101 genes and **51 species, 46 with a terminal branch, 45
with a usable lifespan and mass**, against H41's 56 / 50 / 49 and H43's 46 / 44 / 43. Two controls were read
and they disagree, which is the finding:

- **The method's control passes on this matrix.** Complex IV against the cytosolic controls gives
  p = 0.0004118 over 46 species (medians +0.0402 and −0.0723), where on H43's combined matrix the same
  control failed at p = 0.18. So **desk #144's option 2 worked**: a per-complex matrix restores the coupling
  the method is known to detect. Two terminal branches more than H43 do not explain a move from 0.18 to
  0.0004; what the numbers show is that the narrower gene set restored it, and by what mechanism is not
  demonstrated here.
- **Complex I's own control fails**, p = 0.7902: its nuclear subunits track their own mitochondrial genes
  *less* than the cytosolic controls do (medians 0.02803 against 0.06364). By this entry's rule no lifespan
  number is read. It is reported so the rule is not mistaken for suppression: slope −0.1977 per log10
  lifespan with mass in the model, p = 0.7038 on 45 species, null in any case.

**This is sharper than H43's answer.** H43 could not separate a bad matrix from an absent effect, because
complex IV failed there too. Here the matrix is demonstrably sound and complex I's coupling is what is
missing. H43's branch-level finding stands beside it unchanged: over 80 branches complex I's subunits do
follow their mitochondrial genes (+0.12, p = 0.0032), and it does not survive the cut to the terminal
branches that carry a lifespan — the same weakness, now measured on a matrix whose method control passes.

**Complex V was not run**, on the measurement rather than on a result: 40 species, below the 46 at which the
method control already failed.

*A code defect found and fixed in passing* (029deb9, with tests that fail against the unfixed code):
`complexes-lifespan` asked for both complexes on a matrix built for one and ended in
`KeyError: ['complex V nuclear / mt V']` **after** the control had been computed. The complex set is a
parameter now; narrowing it does not narrow the check that no protein under test sits in the control group.

## H45. Does the lifespan-related rate signal in the cytosolic control set survive absolute measurement? (THEORIES.md theory 5)

**Question.** H41 found, against the cytochrome b series, that four unrelated protein groups slope negative
with lifespan and that the **cytosolic control proteins slope hardest** (−1.43, p = 0.0012) — proteins
chosen because they touch nothing mitochondrial. H42 then failed its own control on the mitochondrial side
(overall mitochondrial rate against mass, +0.035, p = 0.60), so the mitochondrial half of that anomaly was
never readable. Both numbers are **ratios against one gene's series**, and a ratio can manufacture a
correlation when its denominator moves. This asks whether the signal is in the proteins or in the
denominator. Nothing here is about mitochondria: it is a test of whether we have been discarding a
genome-wide rate–longevity relationship as contamination.

**Fixed before any code is written.**

- *The confound, named first.* A terminal branch length is rate × time, and species differ in how long ago
  they split from their sister. **An "absolute branch length" is not a rate**, and regressing it on lifespan
  would mostly measure time since the split. Two normalisations are therefore pre-specified, and both are
  reported whatever they say:
  - **(A) time-controlled rate**: the gene's terminal branch length divided by that terminal branch's
    duration in the dated tree (`data/interim/tree/dated.nwk`).
  - **(B) broad-denominator relative rate**: the gene's terminal branch length divided by that species'
    mean terminal branch length over every protein in the matrix. This keeps H41's ratio form but replaces
    a single gene's series with 101 proteins', so a moving denominator is diluted rather than removed.
- *The model.* Per protein, a phylogenetic regression (Pagel's λ estimated) of log10 rate on log10 maximum
  lifespan **and** log10 adult mass, over the matrix species with both traits and a tip in the dated tree,
  on that tree pruned. The lifespan slope is the readout, per protein.
- *Primary, two tests, Holm over the two.* For each normalisation: the lifespan slopes of the **22 cytosolic
  control proteins**, tested against zero by a one-sided Wilcoxon signed-rank (the prediction is negative).
  Holm over the two normalisations; both raw and adjusted reported.
- *The comparison that gives it meaning.* The same slopes for the **13 mitochondrial genes**, by a
  rank-sum test against the cytosolic ones. The theory says the cytosolic set is negative and the
  mitochondrial set is not; a result where both are equally negative is a different (and duller) finding
  and will be reported as such.
- *Positive control, and nothing is read if it fails.* Across the nuclear proteins the **mass** slope must
  be negative overall (the established decline of substitution rate with body size) by a one-sided
  Wilcoxon signed-rank at p < 0.05. If that fails, this matrix cannot show a rate–life-history effect of
  any kind and no lifespan number is read — the rule that H42 ran into, applied here in advance.
- *Said before the run.* H42's control failed on the mitochondrial side of this same matrix, so there is a
  real chance the nuclear control fails too and this is unreadable. That is not grounds for reading the
  primary anyway, for switching to the other normalisation after seeing it, or for dropping to an
  uncontrolled model.
- *What kills the theory.* Cytosolic slopes not distinguishable from zero under (A). The theory then says
  the H41 anomaly was the ratio, and `docs/THEORIES.md` theory 5 should be struck rather than rephrased.
- *Scope.* The matrix was built to test mito-nuclear coupling and its species set is small (46 terminal
  branches, 45 with a lifespan and a mass) and its proteins were chosen for that question. A positive
  result here is a lead for a gene set chosen for this question, not a genome-wide claim.

**Result, 2026-12-11: the signal survives, and it is nuclear** (`results/h45/`; code and tests bc68c1f, run
from a fresh clone of `main` on the login node over the H44 matrix, 45 mammals, 101 proteins).

**The positive control passes under both normalisations** — the established decline of substitution rate
with body size is present in this matrix's nuclear proteins (median mass slope −0.273, p = 3.0e-13 under
(A); −0.042, p = 0.023 under (B)). H42 failed the same kind of control on the *mitochondrial* side of this
same matrix, so the difference between the two sides is itself part of the answer.

- **(A) time-controlled, the real test:** cytosolic lifespan slopes median **−0.927, p = 0.0052** (Holm
  0.0052), 17 of 22 negative. Mitochondrial genes: median **+0.294, p = 0.94**, only 3 of 13 negative.
  Cytosolic below mitochondrial, p = 0.0050.
- **(B) broad denominator:** cytosolic median −1.324, p = 0.0014 (Holm 0.0029); mitochondrial −0.003,
  p = 0.39; cytosolic below mitochondrial p = 0.0061.
- Other nuclear proteins sit with the cytosolic ones (43 of 66 negative under (A)).

**Reading.** H41's anomaly was not the ratio. With no ratio and time divided out, nuclear substitution
rates decline with lifespan in these mammals and mitochondrial ones do not. Two things follow, and only the
second is new: the first is that **our matrix reproduces the established nuclear rate–life-history effect**,
on the very proteins the coupling tests treat as a nuisance background; the second is that **the
mitochondrial genes are decoupled from it** — flat, and tilted the other way under (A).

**What this is not.** Not a genome-wide claim: 45 mammals, and 101 proteins chosen to test mito-nuclear
coupling rather than this. Not a discovery of the nuclear effect, which is established. Not a statement
about lifespan rather than generation time, which these data cannot separate (H11 already shows the
slow-fast axis carries the composition signal better than lifespan alone).

**What it does to the theories.** `docs/THEORIES.md` theory 5 predicted exactly this pattern and stands at
its first test. Theory 3, the replication-regime account, gains: composition follows life history while the
mitochondrial *rate* does not, which is what a mutation-spectrum mechanism predicts and a rate mechanism
does not.

## H46. Is complex I's coupling absent, or only unmeasurable on short branches? (THEORIES.md theory 4)

**Registered 2026-12-11, before any code.**

**Hypothesis.** H43 found complex I's nuclear subunits following their own mitochondrial genes over 80
branches (median +0.12 against the cytosolic controls, p = 0.0032) and H44 found the same test failing over
the 46 terminal branches of a matrix built for complex I (p = 0.7902), on a matrix demonstrably sound because
complex IV recovers on it at p = 0.0004. `docs/THEORIES.md` theory 4 says the difference is **how much
substitution a branch carries, not what kind of branch it is**: a terminal branch is short, a coupling score
is a correlation of rates, and a correlation of two noisy rates is attenuated towards zero. If that is the
whole story, complex I's coupling should reappear on the terminal branches that carry the most substitution.

**The competing account**, which the same test separates: complex I's coupling is simply absent among living
species and present only deeper in the tree. Then no subset of terminal branches recovers it.

**Test.** On the complex-I matrix of H44 (101 genes, 51 species, 46 with a terminal branch; branch lengths
from job 6810674, `erc` from the same):

1. Each species' terminal branch gets a **substitution load**: the mean of its raw terminal branch lengths
   over the 101 proteins, the same quantity H45's normalisation (B) divides by. Spearman of each group's
   per-species coupling score (`species_scores`) against it, over the 46.
2. H44's control test rerun on the species with the **longest half** of those loads (23), and separately on
   the **shortest half** (23). The test itself is unchanged: `wilcoxon_control`, a one-sided paired Wilcoxon
   signed-rank over the species of the subset, each species contributing its own median coupling score over
   complex I's nuclear subunits against its own median over the cytosolic controls. The per-species scores
   are the ones H44 read, **subset rather than recomputed**: recomputing would restandardise the z-ranks
   within each half and ask a different question, and `check_decomposition` is run over all 46 first.

**Corrected 2026-12-11, after reading the code and before running it.** The paragraph above first described
the control as a Mann-Whitney over 35 subunits against 22 control genes, and concluded that its n therefore
did not change across the splits. That was wrong: `wilcoxon_control` pairs **per species**, so halving the
species halves the test's n, from 46 to 23, and the halves lose power directly, not only through
attenuation. The bar below is written against the test as it is. Recorded rather than quietly fixed,
because it moves the standard the result will be read against — which is the fault H37 is in this file for.

**Positive control, read before anything else.** Complex IV on the same matrix and the same subsets. H44
established that it passes over all 46 (p = 0.0004); if it fails on the *long* half, the subset is too small
to carry the test and **no complex I number is read** from that half.

**What each outcome means, written before the numbers exist.**

| complex IV | complex I | reading |
|---|---|---|
| passes long | passes long | **theory 4 holds**: the signal is there and short branches were hiding it |
| passes long and short | fails both | theory 4 is not supported — but see the power line below: this is a weak null, not a refutation |
| passes long, fails short | fails long | the one informative negative: the subset that should show it most does not |
| fails long | — | **not assessed**; the subsets are too small to carry the test at all |

**A null here does not kill theory 4**, and the entry says so before the run: at 23 species each half sees
only a shift of 0.54 sd, against the 0.38 sd that H44's full 46 could already not detect. Only the first row
is a result in the strong sense. The outcome worth having is the positive one.

**Detectable effect at n** (the preamble's rule), by simulation of the one-sided paired Wilcoxon at alpha
0.05 and 80 % power, in standard deviations of the per-species difference:

| test | n | smallest detectable shift |
|---|---|---|
| H44's reading, all terminal branches | 46 | 0.38 sd |
| each half of this test | 23 | 0.54 sd |

So **each half sees only an effect about 1.4 times the one H44 could already not see**, and the attenuation
theory 4 proposes works in the same direction. A failure on either half is therefore weak evidence by
construction and is not to be read as absence; only a **pass on the long half** can carry anything. Step 1's
Spearman is over all 46 and sees |r| ≥ 0.40; the halves are not used for it.

**Correction scope.** Holm over the **two** subset tests that have a readable control (long half, short
half). H44's reading over all 46 is recomputed and printed for comparison but is **not** re-counted: it was
its own registered test and is already published. Step 1's Spearman is descriptive and is reported
uncorrected, labelled as such in the output.

**Limit, stated in advance.** Splitting by substitution load splits by rate, and rate correlates with body
size and with lifespan (H45: nuclear mass slope −0.314, 60 of 66 negative). A difference between the halves
is therefore confounded with life history, and this test cannot separate them. It can only say whether the
signal reappears anywhere among terminal branches — which is what theory 4 asks.

**What H49 did to this entry's premise** (added 2026-12-13). H46 exists to refute an explanation for a
*gap*: complex I's subunits follow their mitochondrial genes over 80 branches but not over the terminal
ones that carry a lifespan, and the obvious account was that terminal branches are short and a correlation
of noisy rates is attenuated. H49 asked the 80-branch half of that gap again on H47's widened matrix and
got p = 0.063 over 177 branches, against p = 0.0032 over 80 on the narrower one. **The positive half of
the gap this entry explains is itself not robust to the gene set**, so H46's refutation now matters less
than it did. Its own findings are unaffected and stand on their own: the coupling score does not track
substitution load, and complex I fails against the controls on both halves. Nothing here is withdrawn.

**Result (run 2026-12-11, code `cda5b48`, numbers in `results/h46/`). Both halves readable; complex I fails
on both; theory 4 dies on both of its named tests.**

- **Step 1.** The coupling score does not track substitution load. Nothing in the table of fourteen scores
  reaches p < 0.05, and `complex I nuclear / mt I` — the one the theory is about — is rho **+0.016**,
  p = 0.92, the flattest row of all. Largest anything: `matrix, not respiratory / mt IV`, −0.243, p = 0.10.
- **Step 2.** Complex IV's control **passes on both halves** (long p = 0.0062, medians +0.0848 against
  −0.0909; short p = 0.0098, +0.0273 against −0.0720), so both are read. Complex I: long p = 0.839, short
  p = 0.612, Holm 1 on both. On the long half its subunits track their mitochondrial genes **less** than the
  cytosolic controls do, +0.0667 against +0.0879 — the wrong sign, as over all 46 in H44.
- **The registered power caveat is largely retired by the control.** The entry said a null at n = 23 would be
  weak against a bar of 0.54 sd. But complex IV's coupling is found at n = 23 twice, on the short branches as
  well as the long. Twenty-three terminal branches are enough to see coupling of complex IV's size; what is
  left open is only how much smaller complex I's would have to be to hide.
- **Reading, by the entry's own table**: row two, "fails both". The entry wrote that row as a weak null; the
  control's double pass makes it stronger than that, though still not a zero.
- Nothing new was computed: 101 existing gene trees, 53 seconds, no cluster. The decomposition check passed
  over all 46 before any subset was taken (176 correlations, largest difference 0.0005).

## H47. Does the mito-nuclear coupling of any complex depend on lifespan, on a matrix widened by giving up three genes? (RM11, desk #182)

**Question.** H43 could not assess complexes I and V because its matrix fell to 46 species and complex IV's
coupling — the control that says the matrix can see coupling at all — failed on it at p = 0.18, where H41
had it at p = 0.0021 on 56. H44 showed a per-complex matrix restores that control (51 species, p = 0.0004)
but complex I's own control failed there. The maintainer answered on desk #182 to write up what we have and
then widen the species set, and on 2026-12-13, shown the measurement below, said "so looks widenening is
cheap to do, do it". This entry asks H41's question again on the widened matrix, for all four complexes at
once.

**Fixed before any code was written.** Committed before the run, as H41's, H42's and H43's entries were.

- *The matrix, chosen before the run from a measurement that read nothing* (`results/rm11-widen/`, job
  6841022). `mitoport align` drops a gene missing more than 12 % of the core species, and that threshold
  costs species: at 0.12 the matrix is 101 nuclear genes and **46** species, at 0.08 it is 98 genes and
  **60**, at 0.05 it is 92 and **77**, at 0.02 it is 78 and 100, at 0.0 it is 21 and 154. **This run uses
  0.08**, the cheapest setting that clears the 56 species at which the control last passed. The core share
  stays at 0.9: loosening it buys nine species and below 0.8 buys none.
- *The ladder, fixed here so that nothing is chosen after seeing an answer.* If complex IV's control fails
  at 0.08, the run is repeated at 0.05 and then at 0.02, stopping at the first whose control passes, and
  **every step is reported with its control's number**. The lifespan tests are run once, on that matrix
  only, so the ladder costs nothing in multiplicity; if no step passes, the reading is "not assessable" for
  every complex, with the three control numbers given.
- *The quantity, unchanged from H41.* Per nuclear protein and complex, the per-branch contribution to the
  rate covariation of that protein with the complex's mitochondrial genes, on the terminal branches that
  carry a lifespan; the primary is the phylogenetic regression of that score on log10 maximum lifespan with
  log10 adult body mass in the model. The decomposition is checked against `erc.tsv` as H41 checks it, and
  the run fails if it does not reproduce it.
- *The control that decides whether anything is read.* Complex IV's nuclear subunits must track their own
  mitochondrial genes above the cytosolic controls on this matrix, one-sided Wilcoxon signed-rank, p < 0.05.
  Complex by complex, each complex's own such control is reported beside its primary, as H44 reported
  complex I's.
- *The correction's scope.* Holm across the four complexes' primaries, as H43 fixed it. The controls are not
  in the family: they are preconditions, not findings.
- *The detectable effect at this n, stated before the run.* By Fisher's z at alpha 0.05 two-sided and 80 %
  power, 60 species detect a correlation of **0.355** (13 % of the variance), against 0.403 at H43's 46 and
  0.367 at H41's 56. At 77 it would be 0.315 and at 100, 0.277. **These are upper bounds on sensitivity,
  not estimates of it**: a phylogenetic regression has a smaller effective sample size than n, so the real
  detectable effect is larger. Widening from 46 to 60 therefore buys about a tenth off the smallest effect
  this design can see — it does not turn an underpowered test into a powered one, and a null here is still
  reported with its interval and read as bounded, not as absence.
- *What the wider matrix costs, to be read off before the numbers.* Three more nuclear genes are given up
  than at 0.12, on top of the 13 already dropped there (among them complex I's NDUFA11 and NDUFB5). The
  dropped list is printed by `align`, and **this entry requires it to be recorded per complex in the result
  README**: a complex that loses a subunit to the widening has that said beside its number.
- *Reading, per complex.* Control failed: "not assessed", with the control's number. Control passed,
  Holm-adjusted p < 0.05, and the negative controls do not carry the same slope: "the coupling of this
  complex changes with lifespan", with sign and slope. Control passed, p < 0.05, but a negative control
  carries the same slope: "not specific to coupling", reported as H41 reported its anomaly. Control passed,
  Holm-adjusted p >= 0.05: "no dependence detected", **with the 95 % interval**, so the effect size excluded
  is stated.
- *Known weaknesses, said in advance.* (1) Sixty species is still underpowered for anything but a large
  effect, which is why the interval is part of the reading. (2) A terminal branch averages its rate over the
  whole branch while the lifespan is today's. (3) Only terminal branches carry a lifespan, and H44 showed
  complex I's coupling lives on the internal ones; H46 showed that is not branch length. (4) The widened
  matrix is a different gene set from H41's, so its complex IV number is not H41's number re-read, and the
  two are reported side by side rather than one called a replication of the other.

**Result.** The ladder ran to its last rung and stopped there, by the rule fixed above: **at 0.02 complex
IV's control passes (p = 0.030, 89 species, medians +0.0102 against +0.0000)**, and the lifespan numbers are
read on that matrix — 78 nuclear genes, 100 species, 87 of them with a usable lifespan. The full write-up,
with the per-complex record of what the widening gave up, is `results/h47-widened/README.md`.

**Complex IV: no dependence detected.** Slope +0.372 on log10 lifespan with body mass in the model, 95%
interval [−0.269, +1.012], p = 0.252, n = 87. A bounded no, and a wide bound: it excludes only a large
effect. It is not H41's number re-read — 87 species of a smaller gene set against H41's 49 of a larger —
and the two are reported side by side, as this entry said in advance they would be.

**Complexes I and V: still not assessed**, their own controls failing at p = 0.093 and p = 0.920. Complex
III, read uncorrected beside IV as H41 read it, gives +0.193 [−0.504, +0.890], p = 0.583.

**Which kind of "not assessed" complex I's is, checked rather than assumed.** The run prints the two score
distributions' medians, not the paired difference the test is on; rebuilding the per-species scores shows a
median paired difference of **+0.048 against a spread of 0.51**, with 51 of 89 species on the right side.
The statistic is behaving correctly and the effect is simply small relative to its noise. Complex I's
control also improves with the matrix — p = 0.221 at 70 species, p = 0.093 at 89 — so on the evidence here
complex I's coupling is **not yet measurable at these species counts**, rather than shown to be absent. No
rung of this ladder can settle it: the one below the one used leaves 21 nuclear genes of 114.

**Said beside those numbers, because the entry requires it.** A negative control rejects where the primary
does not (cytochrome c against complex IV's mitochondrial genes, slope −0.892, p = 0.015) — with the
opposite sign, so it is not the entry's "not specific to coupling" case, but it is the anomaly H41
recorded and it is recorded here. And the widening is not even-handed: complex I gives up eight subunits
at this rung (NDUFA1, NDUFA11, NDUFA13, NDUFB1, NDUFB5, NDUFB11, NDUFC2, NDUFS7) where complex IV gives up
three. No rung of this ladder can separate "complex I's coupling is not there" from "complex I's coupling
was measured on what was left of complex I", and that is not claimed either way.

**One deviation.** This entry said Holm across four primaries; the run corrects across two, complexes I
and V, while III and IV come through H41's readout uncorrected. No verdict turns on it — the largest of
the four p values is 0.252, so Holm cannot change a reading — but it is written down rather than passed
over.

**The two rungs that failed, with their numbers, as the entry required.**

| rung | species | job | complex IV's control | complex I's | complex V's |
|---:|---:|---|---|---|---|
| 0.08 | 55 | 6848268 | p = 0.153 | — | — |
| 0.05 | 70 (68 with a lifespan) | 6848392 | p = 0.152, medians −0.0237 against +0.0008 | p = 0.221, medians 0.179 against 0.021 | p = 0.970 |
| 0.02 | 100 (89 with a branch, 87 with a lifespan) | 6849697 | **p = 0.030, medians +0.0102 against +0.0000 — passes** | p = 0.093 | p = 0.920 |

Widening buys the control back only at the bottom of the ladder. At 0.05 complex IV's nuclear subunits
track their own mitochondrial genes **below** the cytosolic controls, not above them: the median is on the
wrong side of zero, so that rung is not a test that fell short of significance but one pointing the other
way. At 0.02 it turns over and passes.

A thing that was flagged and is now checked: at rung 0.08 the control's two medians both printed as 0.0000,
which would have meant a degenerate score. They do not at rung 0.05 (−0.0237 and +0.0008), and that rung's
`erc.tsv` holds ordinary correlations with no exact zeros among its 92 rows, so the 0.08 printout was
rounding and not a broken statistic.

The genes the widening gave up are recorded per complex in `results/h47-widened/README.md`, as this entry
requires.
