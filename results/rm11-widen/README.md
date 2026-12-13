# What a looser matrix rule buys in species (RM11, after desk #182)

Slurm job 6841022, run from commit cdff526 on `main` by `slurm/mitoport-widen-grid.sbatch`, on the 114
nuclear selections of the complexes run (`h43`) and the build's 13 mitochondrial alignments. 7 minutes.

**This is a measurement, not a result.** No branch lengths, no rates, no lifespan, nothing read. It exists
so that the entry of whatever run follows can state the species count and the detectable effect at it
before the run, instead of after.

## Why it was measured

Every mito-nuclear test so far stopped at the number of species that have every gene of the matrix. Two
thresholds of `mitoage mitoport align` set that number: a species is in the **core** when it has at least
`--core-share` of the nuclear genes, and a **gene is dropped** when it is missing more than `--drop-share`
of the core. Every published run used 0.9 and 0.12, and nobody had measured what other values give.

## The check that these are the right inputs

The first point of the grid is the published pair, and it gives **46 species** — exactly the matrix that
failed its safety check in the complexes run. The inputs are therefore that run's, and the rest of the grid
is comparable with it.

## The grid

`grid.tsv`. The mitochondrial alignments are not counted as nuclear genes and are never dropped; the
species column is the matrix, before the cut to species that also have a lifespan, a body mass and a tip on
the dated tree (in earlier runs that cut cost about 5 of 50).

| core share | drop share | nuclear genes kept | matrix species |
|---:|---:|---:|---:|
| 0.9 | **0.12** (published) | 101 | **46** |
| 0.9 | 0.08 | 98 | 60 |
| 0.9 | 0.05 | 92 | 77 |
| 0.9 | 0.02 | 78 | 100 |
| 0.9 | 0.00 | 21 | 154 |
| 0.8 | 0.12 | 99 | 55 |
| 0.8 | 0.08 | 92 | 72 |
| 0.8 | 0.05 | 89 | 79 |
| 0.8 | 0.02 | 56 | 123 |
| 0.8 | 0.00 | 6 | 181 |
| 0.7 | 0.12 | 99 | 55 |
| 0.7 | 0.05 | 89 | 79 |
| 0.7 | 0.00 | 3 | 182 |

## What it says

- **Three genes are worth fourteen species.** Moving the gene-drop share from 0.12 to 0.08 drops three more
  nuclear genes of 114 and raises the matrix from 46 species to 60. That is above the 56 the run whose
  safety check passed had, and well above the 46 at which it failed.
- **The next step down is nearly as cheap.** 0.05 costs nine more genes and gives 77 species.
- **Below that the gene set collapses.** At 0.02 the matrix is 78 nuclear genes and 100 species; at 0.0 it
  is 21 genes and 154, and loosening the core as well leaves three genes and 182 species, which is not a
  matrix for this question at all. The species count on its own is not the thing to maximise.
- **Loosening the core alone buys little, and loosening it below 0.8 buys nothing.** 0.9 to 0.8 adds 27
  species to the core and nine to the matrix; 0.8 to 0.7 adds one to the core and none to the matrix.

## What it does not say

Whether any of these settings passes the safety check — whether complex IV's coupling is recovered on the
wider matrix. That is the next run, and it is a run that reads something, so it gets an entry registered
before it, with the detectable effect at its species count stated in advance. Nor does it say what the
wider gene set costs in what the matrix is of: dropping NDUFA11 and NDUFB5 costs complex I two subunits,
and which subunits the further drops cost has to be read off the dropped list before any setting is chosen.
