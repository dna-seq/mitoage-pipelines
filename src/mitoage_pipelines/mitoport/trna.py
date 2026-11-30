"""H37 part C: the mitochondrial tRNA alignments, cut down to the species of the mitoport matrix.

The alignments are **part A's, not new ones** (`results/h37/partC/README.md`, the choices of 2026-11-29). Part A
aligned each tRNA gene over every species of the build; here the rows are restricted to the matrix's species and
the columns to those at least half of them fill, which is exactly what `mitoport align` does to the proteins. A
fresh alignment of the matrix's species alone would be tidier and would make part A's and part C's tRNA numbers
two different measurements of the same gene.

Nothing here is allowed to pass silently:

- every file's SHA-256 is checked against the table part A recorded, and a file that moved is refused by name;
- a gene missing any species of the matrix is **named as not assessed**, never quietly dropped or quietly kept
  on fewer species, because a rate over a different species set is not comparable with the proteins';
- a gene with fewer variable columns than the floor is **not assessed as a pair**, and named so. The floor was
  fixed at 20 on 2026-11-29, before any count existed, and the reason is written there: a mitochondrial tRNA is
  about 70 bases, and below that many variable columns its branch lengths are mostly zero and a correlation over
  them is noise.

Measured and assessed are two different things, and the difference is the registered denominator. Part C scales
each tRNA by **the mean of the 22 mitochondrial tRNAs** (the choices of 2026-11-29), fixed before the floor's
ambiguity was found. A gene under the floor is too noisy to carry a correlation of its own, which is what the
floor says; it is not thereby excluded from a mean over all 22, where it adds noise and no bias. So every gene
that carries all of the matrix's species is written and measured, and the floor decides only which of them the
pairing tests. On 2026-11-30 that is 22 measured and 21 assessed, tRNA-Met at 19 variable columns being the one
left out of the pairs (and reported afterwards as a declared sensitivity).

Writes <GENE>.fna per gene measured, with the tip names the topology uses (a slug's hyphens as underscores), and
returns one record per gene so the caller can print every gene, with what it is and is not used for.
"""
import hashlib
from pathlib import Path

from ..seqio import read_fasta

OCCUPANCY = 0.5          # a column is kept when at least this share of the matrix's species have a base in it
FLOOR = 20               # variable columns below which a gene is not assessed (fixed 2026-11-29, before the counts)
BASES = set("ACGT")


def file_name(gene: str) -> str:
    """The stem part A wrote a gene under: `tRNA-Leu(CUN)` is on disk as `tRNA-Leu_CUN`."""
    return gene.replace("(", "_").replace(")", "")


def digests(table: Path) -> dict[str, str]:
    """{gene: SHA-256} from part A's `alignments.tsv`."""
    lines = table.read_text().splitlines()
    head = lines[0].split("\t")
    i_gene, i_sha = head.index("gene"), head.index("sha256")
    out = {}
    for l in lines[1:]:
        if not l.strip():
            continue
        f = l.split("\t")
        out[f[i_gene]] = f[i_sha]
    return out


def columns(rows: list[str]) -> tuple[list[int], int]:
    """(the columns at least OCCUPANCY of the rows fill, how many of those carry more than one base)."""
    width = len(rows[0])
    kept, variable = [], 0
    for i in range(width):
        col = [r[i].upper() for r in rows]
        res = [c for c in col if c in BASES]
        if len(res) < OCCUPANCY * len(rows):
            continue
        kept.append(i)
        if len(set(res)) > 1:
            variable += 1
    return kept, variable


def prepare(rna_dir: Path, table: Path, species_file: Path, out_dir: Path, floor: int = FLOOR) -> list[dict]:
    """Cut part A's tRNA alignments down to the matrix's species; one record per gene.

    `measured`: the alignment was written, so branch lengths are estimated for it and it joins the mean the
    rates are scaled by. `kept`: it is also above the floor, so the pairing tests it."""
    out_dir.mkdir(parents=True, exist_ok=True)
    want = species_file.read_text().split()
    if not want:
        raise ValueError(f"{species_file}: no species")
    sha = digests(table)
    genes = sorted(g for g in sha if g.startswith("tRNA-"))
    if not genes:
        raise ValueError(f"{table}: no tRNA gene in the table, so there is nothing to prepare")
    out = []
    for g in genes:
        p = rna_dir / f"{file_name(g)}.nt.fasta"
        if not p.exists():
            raise FileNotFoundError(f"{g}: no alignment at {p.name} in the folder given")
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        if got != sha[g]:
            raise ValueError(f"{g}: {p.name} is not the file part A recorded (SHA-256 {got[:16]}, "
                             f"expected {sha[g][:16]}); the alignments and the table have parted")
        a = read_fasta(p)
        missing = [s for s in want if s not in a]
        if missing:
            out.append({"gene": g, "measured": False, "kept": False,
                        "why": f"{len(missing)} of the matrix's species are not in the "
                               f"alignment: {', '.join(missing[:4])}",
                        "species": len(want) - len(missing), "columns": 0, "variable": 0})
            continue
        rows = [a[s].upper() for s in want]
        keep, variable = columns(rows)
        text = "".join(f">{s.replace('-', '_')}\n{''.join(r[i] for i in keep)}\n" for s, r in zip(want, rows))
        (out_dir / f"{file_name(g)}.fna").write_text(text)
        under = variable < floor
        out.append({"gene": g, "measured": True, "kept": not under,
                    "why": f"{variable} variable columns, under the floor of {floor}" if under else "",
                    "species": len(want), "columns": len(keep), "variable": variable})
    return out


def main(rna_dir: Path, table: Path, species_file: Path, out_dir: Path, genes_file: Path,
         measured_file: Path | None = None, floor: int = FLOOR) -> list[str]:
    """Prepare the alignments, print every gene, write the two lists, return the genes not assessed.

    `genes_file` holds the genes the pairing tests; `measured_file`, when given, holds every gene whose branch
    lengths are estimated, which is the set the registered denominator means. Branch lengths are run over the
    measured list: a gene under the floor still belongs in the mean the rates are scaled by."""
    recs = prepare(rna_dir, table, species_file, out_dir, floor)
    for r in recs:
        mark = "assessed" if r["kept"] else (f"measured, NOT ASSESSED ({r['why']})" if r["measured"]
                                             else f"NOT MEASURED ({r['why']})")
        print(f"{r['gene']:16}\tspecies {r['species']}\tcolumns {r['columns']}\tvariable {r['variable']}\t{mark}")
    kept = [file_name(r["gene"]) for r in recs if r["kept"]]
    measured = [file_name(r["gene"]) for r in recs if r["measured"]]
    genes_file.parent.mkdir(parents=True, exist_ok=True)
    genes_file.write_text("\n".join(kept) + "\n")
    if measured_file is not None:
        measured_file.parent.mkdir(parents=True, exist_ok=True)
        measured_file.write_text("\n".join(measured) + "\n")
    skipped = [r["gene"] for r in recs if not r["kept"]]
    print(f"tRNA genes: {len(measured)} measured, {len(kept)} assessed, "
          f"{len(skipped)} not assessed{': ' + ', '.join(skipped) if skipped else ''}")
    return skipped
