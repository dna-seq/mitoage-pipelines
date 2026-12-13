# The inconclusive results, re-read for method

Most of our 44 tests ended null, and a dozen ended in "does not count" or "not assessed". A null and a
broken instrument look the same in a table. This file separates them, and names for each the cheapest
check that would tell which it was.

Written 2026-12-11, after H45. One finding here is demonstrated rather than suspected and is at the top.

---

## 1. H42's positive control could not have passed, and the arithmetic proves it

**What H42 did.** It asked whether cytochrome b's own rate tracks lifespan, and guarded it with a positive
control: *the overall mitochondrial rate against the nuclear background must slope negative with body
mass*. That control returned **+0.035, p = 0.60**, so no lifespan number was read.

**What H45 now shows.** Measured as absolute time-controlled rates on the same kind of matrix:

| set | median mass slope | negative |
|---|---|---|
| mitochondrial genes | **−0.279** | **13 of 13** |
| other nuclear proteins | −0.314 | 60 of 66 |
| cytosolic controls | −0.191 | 16 of 22 |

The mitochondrial rate **does** decline with body mass — unanimously. So does the nuclear rate, by about
the same amount. H42's control was the *ratio* of the two, and a ratio of two quantities that fall together
is flat: −0.279 − (−0.314) = **+0.035**, which is H42's observed control value to two decimals.

**So the control was mis-specified.** It asked a shared effect to show up in a quantity built to cancel
shared effects. It could not have passed in a world where everything behaves classically, and its failure
said nothing about the matrix.

**What follows, and what does not.** H42's primary was null on its face anyway (no mitochondrial gene
reaches p < 0.05 on lifespan; CYTB +0.48, p = 0.42), so the *conclusion* does not change. What changes is
the lesson: **a control expressed as a ratio must be shown capable of failing for the right reason and of
passing at all.** H45's control — nuclear mass slopes measured absolutely — passes at p = 3e-13 on the same
species.

**Fix, cheap:** re-read H42's primary under the H45 normalisation, where a working control exists. One
script, no cluster.

**Done, twice, and this section's arithmetic was then checked on a second matrix.** The re-read on H45's
own 45 mammals is in H42's entry (2026-12-11). H50 ran the same readout on H47's widened matrix, 87
species: the nuclear mass control passes at p = 3.9e-13, no mitochondrial gene's rate tracks lifespan
(cytochrome b +0.051, 95% interval [−0.736, +0.837]), and **the closed form above — the difference of the
two median mass slopes — is +0.115 at 87 species against H42's +0.035 at 49**, still positive where the
control required negative, while 13 of 13 mitochondrial mass slopes are themselves negative. The ratio
cancels the effect at either species count, which is what this section claimed.

---

## 2. "The model loses to a simpler baseline" is not a result about mitochondria

H28 (StaB-ddG), H29 (disease variants), H31 (KronGenome), H34 part B (membrane model), H36 step 3 (SaProt)
all ended "does not count" because a learned model failed to beat a count of differences or a conservation
score. **That is a statement about the instrument, not about the biology.** None of them tested whether
mito-nuclear mismatch causes dysfunction; they tested whether a particular model can see it.

H29 is the one that makes this explicit and it is the most useful of the five: given variants already known
to be pathogenic or benign, the model sat far below conservation. An instrument that cannot separate known
cases should not then be pointed at unknown ones — so H28, H34 part B and H36 step 3 are not evidence of
"no incompatibility signal", and the roadmap should stop counting them as such.

**Fix:** any future model-based probe must pass a calibration set with known answers *before* it is applied,
and the entry must say so in advance. H29 is that calibration set and it already exists.

## 3. Power, not biology

H33 ("too few contrasts as it stands"), H16/H17/H18 (29 cybrids, two usable hosts), H43 ("not assessable")
are sample-size limits reported as verdicts. H44 proved this class is sometimes fixable by design rather
than by more data: the same question on a matrix built for one complex restored a control that had failed
(p = 0.18 → 0.0004) on 46 terminal branches instead of 44.

**Fix:** before any further cybrid or per-complex work, state the detectable effect at the available n. If
the answer is "only a large effect", say that instead of running it.

**Done 2026-12-11: the numbers, so the rule has something to quote.** Smallest correlation detectable at
alpha 0.05 two-sided and 80 % power, by Fisher's z (`r = tanh((z_0.975 + z_0.80) / sqrt(n-3))`):

| set | n | smallest detectable \|r\| | share of variance |
|---|---|---|---|
| cybrids (H16, H36) | 29 | 0.50 | 0.25 |
| complex I and IV terminal branches (H43, H44) | 46 | 0.40 | 0.16 |
| complex IV species (H41) | 49 | 0.39 | 0.15 |
| the wide matrix (H41, H42) | 56 | 0.37 | 0.13 |
| H45, time-controlled | 62 | 0.35 | 0.12 |

**These are upper bounds on our sensitivity, not estimates of it.** They assume independent observations;
every test above is a phylogenetic regression, whose effective sample size is smaller than n, so the real
detectable effect is *larger* than each row. The two usable cybrid hosts support no correlation at all.

**What follows:** the cybrid set can see only an effect explaining a quarter of the variance in the trait.
A mito-nuclear incompatibility of that size would not have needed a learned model to find. So H16's and
H36's nulls are consistent with any real effect below a half correlation, and should be quoted that way.

## 4. Correction scope decided the verdict, and the wider one was chosen afterwards

**Checked 2026-12-11, in the entry's own words.** H37 registered "the family-wise correction is over the 24
genes within each test". Under that bar, **tRNA-Thr of ray-finned fishes counts**: GC skew +0.47 SD per
tenfold lifespan, Holm p 0.012 with λ estimated, 0.00006 with λ fixed at 1. The correction over all 768
cells, under which nothing counts, was applied on the same day *after* those numbers existed (code 8ddbb66,
no new job), for a stated and good reason: a within-test correction over 32 such tests holds its condition
with probability about 0.81 by chance alone.

So the tightening is defensible and the entry is honest about it — it keeps both readings and says plainly
that the narrow one "is what the entry's bar as written says". But it is still **a decision rule changed
after seeing the result**, in the direction of nullity. That is the mirror image of the usual fault, and it
deserves the same name.

**What follows:** tRNA-Thr in ray-finned fishes should be carried as a flagged candidate that passed the
registered bar, not as nothing. And the family-wise scope belongs in the entry before the run, which is
what every entry since has done.

## 5. The instrument answered a different question

H39 says it outright: the registered primary — a shuffle of the host gene's codons — asks whether the gene's
real arrangement favours a frame more than a rearrangement would, which is a fact about the gene, not the
frame. The window null asks the question that was meant. The entry records that preferring it is post hoc.

This is the healthiest entry of the set, because the fault is named by the run itself. It is listed here as
the model for what the others should look like.

---

## What this review does not claim

- No verdict above is overturned on the biology. One control (H42's) is shown to be incapable of passing;
  its primary was null regardless.
- Classes 2 and 3 say several "does not count" entries carry **no information about mitochondria either
  way**. That is weaker than a null and should be written as such wherever the roadmap summarises them.
- Nothing here was re-run except H45, whose numbers are in `results/h45/`.

## Order of work, cheapest first

1. ~~H42's primary under H45's normalisation~~ **done 2026-12-11**: no mitochondrial gene's rate tracks lifespan, CYTB +0.691 p = 0.37, smallest of thirteen 0.16. H42 moves from unreadable to read and null. It needed no new run: the slopes were already in `results/h45/`. **(1)**
2. ~~Read H37 part A's registered correction~~ **done 2026-12-11**: the registered bar was the within-test one, tRNA-Thr passed it, and the wider correction came after the numbers. Carry it as a flagged candidate. **(4)**
3. ~~Restate H28, H31, H34 part B and H36 step 3 in the roadmap as instrument failures, not nulls~~ **done 2026-12-11**: RM11 in `dna-seq/mitoage` now carries them as one item that says they carry no information about incompatibility either way, with H29 named as the calibration that shows it. **(2)**
4. ~~State the detectable effect at n for any further cybrid work before proposing it~~ **done 2026-12-11**: the table is in §3 above, and the rule is registered in the preamble of `docs/HYPOTHESES.md`. **(3)**
