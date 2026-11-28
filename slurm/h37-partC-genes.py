"""Check that the ortholog folders H37 part C aligns are exactly the genes its rule chose, and nothing else.

    python -I slurm/h37-partC-genes.py <synthetases.tsv> <ncbi folder>

The gene set of part C is resolved from NCBI at run time (`mitoport synthetases`), and the ortholog sets are
copied in by hand on the login node, where the network is. Those two can drift apart without anything noticing:
a folder left over from another run would enter the matrix as if part C had chosen it, and a gene the rule chose
but nobody downloaded would fall out of the matrix as if the rule had rejected it. Neither is visible in a
correlation. So the two lists are compared here, before any alignment is made, and a difference stops the job.

What may be in the folder: the genes the table marks `mitochondrial` or `dual` (the statuses part C uses), and
H5's nuclear set, whose proteins are the background the bar is read against. Nothing else.
"""
import sys
from pathlib import Path

from mitoage_pipelines.genes import NUCLEAR
from mitoage_pipelines.mitoport.synthetases import USED


def main(table: Path, ncbi: Path) -> int:
    rows = [l.split("\t") for l in table.read_text().splitlines()]
    head, body = rows[0], rows[1:]
    symbol, status = head.index("symbol"), head.index("status")
    chosen = {r[symbol] for r in body if r[status] in USED}
    background = set(NUCLEAR)
    if chosen & background:
        print(f"a gene is both a chosen synthetase and part of H5's background set: {sorted(chosen & background)}")
        return 1
    present = {p.name for p in ncbi.iterdir() if p.is_dir()}
    wanted = chosen | background
    missing, extra = sorted(wanted - present), sorted(present - wanted)
    print(f"synthetases chosen by the rule: {len(chosen)}; H5's nuclear set: {len(background)}; "
          f"ortholog folders present: {len(present)}")
    if missing:
        print(f"chosen but not downloaded, so they would silently leave the matrix: {missing}")
    if extra:
        print(f"downloaded but not chosen, so they would silently enter the matrix: {extra}")
    if not missing and not extra:
        print("the ortholog folders are exactly the genes the rule chose, plus H5's background set")
    return 1 if missing or extra else 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
