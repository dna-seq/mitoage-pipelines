# H45 — the lifespan rate signal is real, it is nuclear, and it is not mitochondrial

Registered in `docs/HYPOTHESES.md` (H45) before the code (0b42a06); code and tests at bc68c1f; run on the
login node from a fresh clone of `main`, reading the branch lengths of the H44 matrix. Nothing new was
computed on the cluster.

## What was asked

H41 found that the **cytosolic control proteins** — chosen because they touch nothing mitochondrial —
slope hardest with lifespan (−1.43, p = 0.0012) against the cytochrome b series. That was a ratio against
one gene, and a ratio can manufacture a correlation. H45 measures each protein's own terminal rate instead,
with time controlled, and asks whether the signal survives.

## Result: it survives, under both normalisations

45 mammals, 101 proteins, 46 terminal branches.

| | nuclear mass slope (the control) | cytosolic lifespan slope | mitochondrial lifespan slope | cytosolic below mitochondrial |
|---|---|---|---|---|
| **(A) time-controlled** | −0.273, p = 3.0e-13 **passes** | **−0.927, p = 0.0052** (Holm 0.0052) | +0.294, p = 0.94 | p = 0.0050 |
| **(B) broad denominator** | −0.042, p = 0.023 **passes** | **−1.324, p = 0.0014** (Holm 0.0029) | −0.003, p = 0.39 | p = 0.0061 |

Per-protein, under (A): 17 of 22 cytosolic controls slope negative, 43 of 66 other nuclear proteins, and
only **3 of 13 mitochondrial genes**.

**The positive control passes**, which is itself worth noting: the established decline of substitution rate
with body size is present in the nuclear proteins of this matrix (p = 3e-13). H42 failed the same kind of
control on the *mitochondrial* side of this same matrix, and that difference is now the result rather than
an obstacle.

## What it means, and what it does not

- **The signal is not the ratio.** With no ratio at all and time divided out, nuclear substitution rates
  still decline with lifespan. H41's anomaly was real; the denominator was not creating it.
- **It is a replication of a known effect, not a discovery.** Nuclear substitution rate falling with
  longevity (or with generation time, which longevity tracks) is established. What this run shows is that
  **our own matrix reproduces it** — on the proteins we had been treating as a nuisance.
- **The mitochondrial genes do not share it.** Flat, and tilted the other way under (A): 3 of 13 negative,
  median +0.29. So in these species the mitochondrial substitution rate is decoupled from the
  life-history effect that governs the nuclear rate. That is the part worth following.
- **It is not a genome-wide claim.** 45 mammals, and the 101 proteins were chosen to test mito-nuclear
  coupling, not this. A gene set chosen for this question is the next step, not a louder statement of this
  one.
- (B) cannot answer (A)'s question and is reported only as the bridge to H41: dividing by the species' own
  mean over proteins makes every species' rates average to 1, which removes the whole-species rate that
  (A) exists to measure. The two agreeing is what says the denominator was not the signal.

## For `docs/THEORIES.md`

Theory 5 predicted "negative slopes concentrated in the cytosolic set, while the mitochondrial genes stay
flat". That is what came out, so the theory stands at its first test. Theory 3 (the replication-regime
account) gains from it: composition follows life history while the **mitochondrial** rate does not, which
is what a mutation-spectrum mechanism predicts and a rate mechanism does not.
