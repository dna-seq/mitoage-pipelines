# The embedding side of the interface test: the interface is not special, on a second measure

2026-11-30, job 6680787, pipelines 2bf2058, on embeddings rebuilt the same day (job 6680785, `mitoport
embed`). Read against `results/h6/iface-esm-registration.md`, committed before the run. Tables here:
`coupling-IV.tsv`, `coupling-III.tsv`, `summary.txt`.

## The answer

**No.** The registered primary is the median `esm_excess_mt` of a complex's nuclear subunits against the
cytosolic controls' — how much better a subunit's interface tracks the mitochondrial contact residues than it
tracks their burial-matched controls.

| complex | partner median | controls | n | Mann-Whitney |
| --- | --- | --- | --- | --- |
| IV | +0.0015 | −0.0011 | 11 against 29 | p = 0.303 |
| III | +0.0174 | +0.0095 | 5 against 29 | p = 0.274 |

The sequence measure on the same run gives +0.0486 against +0.0136 (p = 0.363) in complex IV and +0.0476
against +0.0241 (p = 0.408) in complex III. **Two independent measures of the same thing now agree**: the
coupling H5 and H14 found between a complex's nuclear and mitochondrial subunits is a whole-protein property,
not a property of the residues that touch. H5's stop rule for the contact-residue branch stood on one
measure; it stands on two.

## The positive control passed exactly

Every one of the 61 proteins has the same species count and the same `seq_excess_mt` as the published table
(`results/job1-contacts/iface/coupling.tsv`), to the last digit. This is the published run with the embedding
columns filled in, not a new one.

## What is reported and not claimed

The registration's secondary, `esm_excess_nuc` — a subunit's interface against **its own other columns**,
which is a contrast inside one protein rather than between proteins — is positive in both complexes:
complex IV +0.0514 against the controls' +0.0076 (p = 0.0119), complex III +0.0878 against −0.0037
(p = 0.000812). It is reported because the registration said it would be, and it is claimed as nothing:

- The sequence measure of the **same contrast** shows nothing: complex IV −0.0214 against +0.0295 (p = 0.72),
  complex III −0.1487 against −0.0353 (p = 0.34). Where the two measures agree on the primary, they disagree
  here, and the disagreement is on the contrast that is most exposed to how the measures differ. An ESM-2
  embedding of a residue carries its neighbourhood, and an interface is a structurally distinctive
  neighbourhood, so a within-protein interface-against-the-rest contrast can move for reasons that have
  nothing to do with the mitochondrial partner.
- Four columns were read per complex and no correction was applied across them.
- A believable version of this would show it in the primary too, in complex IV, where the whole-protein
  coupling exists. It does not.

## Complex III is not read

Four of its nine nuclear subunits lost every species (`UQCRC2`, `UQCRH`, `UQCR10`, `UQCR11`, "0 of N species
usable" in the log), leaving five, the registration's own floor. The reason is not random: `iface` skips a
species whose alignment row and whose embedding disagree in length, which is the right guard, and it fired
because the alignments of complex III's partners and the embedding set were not built from the same
sequences. So which five proteins were measured was decided by an artefact of the inputs. Complex III's
numbers above are printed for completeness and are not read either way; complex IV's are unaffected — 11 of
11 partners and 29 of 29 controls carry a value.

**Open, if complex III is ever wanted**: embeddings built from the same sequences as `iface-align` writes,
rather than from H5's mammal set. Complexes I and V cannot be asked at all without new embeddings: the set
covers H5's 62 genes, which hold no subunit of either.
