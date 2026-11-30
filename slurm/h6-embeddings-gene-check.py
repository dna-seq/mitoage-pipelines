"""Does the published embedding dataset hold the gene each sequence claims to be?

The per-residue and mean ESM-2 embeddings of H6 (`longevity-genie/mitoage-embeddings`) were computed
before the ortholog-folder fix of 2026-11-28, when a gene set downloaded from NCBI could quietly hold a
second gene and the code took, per species, whichever sequence was closest in length to the human one.
This compares each gene's median sequence length in the embedding index with the median of the same gene
read by the fixed code, which takes only the sequences NCBI groups under that gene.

A length that differs by more than a tenth means the embeddings are of a different protein. The test is
one-sided in what it can show: it catches a swapped gene, not a swapped isoform of the same gene, so
"agrees in length" is weaker than "is the right sequence".

  uv run --frozen python slurm/h6-embeddings-gene-check.py INDEX.parquet SEL_DIR

INDEX.parquet is `nuclear-esm2_650m.index.parquet` of the dataset (`download prepared --topic residues`
or `--topic embeddings`), SEL_DIR the `sel/` folder of a run on the fixed code (`mitoport select`).
"""
import sys
from pathlib import Path

import pandas as pd

TOLERANCE = 0.1


def median_lengths(faa: Path) -> tuple[int, int]:
    lengths, n = [], 0
    for line in faa.open():
        if line.startswith(">"):
            if n:
                lengths.append(n)
            n = 0
        else:
            n += len(line.strip())
    lengths.append(n)
    lengths.sort()
    return lengths[len(lengths) // 2], len(lengths)


def main(index: Path, sel: Path) -> int:
    table = pd.read_parquet(index)
    table["gene"] = table.id.str.split("|").str[0]
    rows, missing = [], []
    for gene, part in table.groupby("gene"):
        faa = sel / f"{gene}.faa"
        if not faa.exists():
            missing.append(gene)
            continue
        fixed, n = median_lengths(faa)
        rows.append((gene, int(part.length.median()), len(part), fixed, n))
    rows.sort(key=lambda r: -abs(r[1] - r[3]))
    print(f"{'gene':10} {'embedded':>8} {'fixed':>6} {'diff':>6}   sequences (embedded, fixed)")
    differ = 0
    for gene, embedded, n_embedded, fixed, n_fixed in rows:
        mark = ""
        if abs(embedded - fixed) > TOLERANCE * fixed:
            differ += 1
            mark = "   <-- a different protein"
        if mark or embedded != fixed:
            print(f"{gene:10} {embedded:8} {fixed:6} {embedded - fixed:+6}   {n_embedded}, {n_fixed}{mark}")
    print(f"\n{len(rows)} genes compared, {differ} of them a different protein in the embeddings.")
    if missing:
        print(f"not compared, no fixed file: {', '.join(sorted(missing))}")
    return 1 if differ else 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
