# Theories over our own results, and where the next signal is

Forty-four registered tests, most of them null, and no account of what they mean together. This file is
that account: six theories that fit the results we have, each one carrying the cheapest test that could
kill it, using data already in these two repositories.

Written 2026-12-11 with Asta Theorizer (allenai/asta-theorizer, a checkout on the analysis host) under its
Workflow 5 — the
path for an agent that does the reading itself, with no model calls and no API key, which is what this
machine has. The run, kept with the other runs off this repository, is `theorizer/theories-2026-12-11`: 38
records drawn from
`docs/HYPOTHESES.md`, the v0.5 manuscript, the cleanup supplement and `results/h44/`, each theory's every
law citing the records it rests on, and an HTML export under `html/`. Every citation was checked against
the records — the library does not check them, and a uuid that matches nothing fails silently.

**These are the agent's readings, not the maintainer's, and not results.** Each is falsifiable as stated.

---

## 1. Composition without machinery

Every association between mtDNA and life history that survives a control for shared ancestry is a property
of **base composition** — GC, strand skews, codon third positions, fourfold sites. Every test of a
**protein-level mechanism** is null: single columns (H2), motifs and repeats (H8), contact mismatch (H9),
interface localisation (H14), encoded peptides (H15), the blind frame scan (H39), tRNA and rRNA with their
synthetases (H37), genome architecture (H38), convergent codons (H40), the cybrids from both sides (H16,
H36). The one robust protein-level phenomenon — whole-protein mito-nuclear coupling (H5, H14) — is real and
has no lifespan gradient (H41).

**Kill it with:** any contact-, cybrid- or peptide-level test that passes with its own positive control
intact.

## 2. The slow-fast axis is the predictor; lifespan is its proxy

On the same 439 mammals, the slow-fast axis beyond size carries **32 of 43** composition features, lifespan
alone **24**, body mass alone **3** (H11). On contrasts, GC against gestation is r = 0.18 where against
lifespan it is 0.17. In birds the relation runs the other way, so it is not one vertebrate law.

**Next test, no new data:** re-run the correlation screen against the axis instead of maximum lifespan, on
the same species. The prediction is *more* survivors, not fewer, and that partialling the axis out removes
most of the 522 while partialling lifespan out of the axis removes far fewer.

**Kill it with:** equal survivor counts and no asymmetry under partialling.

## 3. The replication-regime theory of the composition signal

A mechanism for 1 and 2. mtDNA replication leaves one strand single-stranded for a time proportional to its
distance from the origin, and single-stranded DNA deaminates — the accepted origin of vertebrate strand
asymmetry. If replications per unit organismal time fall with a slow life history, the mutation *spectrum*
is a function of the pace of life, with no selection on protein function anywhere in the chain. It predicts
exactly our pattern: composition follows life history, substitution **rate** does not (H7), temperature
does not drive the clock (H20), and mass alone explains almost nothing (H11).

**Next test, no new data:** the skew–life-history association should be **stronger over the major arc than
the minor arc**, and should grow with distance from the origin of heavy-strand replication. The build
defines the major arc for 1,916 species and carries region statistics; neither has been tested against life
history.

**Kill it with:** no difference between the arcs, or no gradient with distance from the origin.

## 4. Coupling is measured in branch length, not in lifespan

Complex I's subunits follow their mitochondrial genes over **80 branches** (+0.12, p = 0.0032; H43) and fail
their own control over the **46 terminal branches** of a matrix built for them (p = 0.7902; H44). Complex
IV's control fails at 44 terminal branches on the wide matrix (p = 0.18) and passes at 46 on the narrow one
(p = 0.0004). Where coupling is measurable it is flat against lifespan (H41). The differences between
complexes may be differences in power.

**Next test, no new data:** correlate each species' coupling score with the length of its terminal branch —
both numbers are in the H41, H43 and H44 run folders — and retry complex I on its longest terminal branches
alone.

**Kill it with:** no correlation with branch length, and complex I still failing on its longest branches.

> **Dead, 2026-12-11 (H46, `results/h46/`).** Both halves of the kill condition happened. The coupling score
> does not track substitution load at all — `complex I nuclear / mt I` gives rho **+0.016, p = 0.92**, the
> flattest of fourteen scores, and nothing in that table reaches p < 0.05. And complex I still fails on its
> longest terminal branches (p = 0.839), where its subunits track their mitochondrial genes *less* than the
> cytosolic controls do, +0.0667 against +0.0879.
>
> **The control is what makes this more than a null.** Complex IV's coupling is recovered at n = 23 on the
> long half *and* on the short half (p = 0.0062 and 0.0098). So short terminal branches are not too noisy to
> carry a coupling signal: complex IV's shows up in them. The attenuation account is refuted on its own
> ground, not merely unsupported.
>
> What survives: the difference between complex I's 80-branch result (H43, +0.12, p = 0.0032) and its
> terminal-branch failure is real and still unexplained — but it is **not** a matter of how much substitution
> a branch carries. A theory of it has to say what is different about terminal branches other than length.

## 5. The longevity signal sits in our control set

In the coupling matrix the strongest lifespan-related signal is not in any mitochondrial group: it is in the
**cytosolic controls**, the proteins chosen because they touch nothing mitochondrial, sloping negative with
lifespan at −1.43, p = 0.0012 (H41). Meanwhile the mitochondrial side fails to reproduce the established
rate–life-history effect at all (H42, control p = 0.60). We have been treating a possible genome-wide
rate–longevity relationship as contamination of a mitochondrial test.

**It is not a finding yet, and the reason matters:** every number above is a rate *relative to the
cytochrome b series*, and a ratio can manufacture a correlation when its denominator moves.

**Next test, no new data and no cluster time:** regress each nuclear protein's **absolute** terminal branch
length on log10 lifespan with body mass in the model. The prediction is negative slopes concentrated in the
cytosolic set with the mitochondrial genes flat. The branch lengths for 49–62 mammals already exist.

**Kill it with:** flat cytosolic slopes under absolute measurement — then the anomaly is the ratio.

## 6. A mammalian regime, not a vertebrate law

Every positive composition result is mammalian. Birds: nothing for lifespan or the axis, and maturity with
the **opposite sign** (H11). Fishes and reptiles: amino-acid and structural tests null (H1, H12). Several
fish clades reject on contrasts at five to ten times chance while nothing passes a false discovery rate —
measured to be heavy tails, not near-zero branches.

**Next test, no new data:** read the sign-flip p value, already computed for every row of the correlation
table, as the headline instead of beside the t test, and see whether the fish-clade excess disappears while
the mammalian results stand.

**Kill it with:** the excess surviving a heavy-tail-robust estimator.

---

## What these six say together

The database's life-history signal is **compositional, mammalian, and probably a replication-regime
phenomenon**; the mito-nuclear coupling is **real, constitutive, and not about longevity**; and the one
clearly non-null life-history rate signal we have is **in the nuclear control set, not the mitochondria**.

Three of the six (2, 4, 5) can be tested this week on data already committed, and none needs the cluster.
Theory 5 is the one that would change what the paper is about, and it is also the one most likely to die at
its first test, which is why it is worth running first.

## Where the six stand, 2026-12-11

| theory | tested | outcome |
|---|---|---|
| 1. Composition without machinery | not yet | stands; no protein-level test has passed with its control intact |
| 2. The slow-fast axis is the predictor | not yet | its screen is the cheapest test left |
| 3. Replication regime | not yet | gained indirectly from H45: composition follows life history, mitochondrial *rate* does not |
| 4. Coupling is branch length, not lifespan | **H46** | **dead**, on both halves of its own kill condition |
| 5. The longevity signal is in our control set | **H45** | stood at its first test |
| 6. A mammalian regime, not a vertebrate law | not yet | its sign-flip reading is already computed and unread |

Two down, and the two that were run are the two the file called most likely to die first. Theory 4 died;
theory 5, the one that would change what the paper is about, did not.
