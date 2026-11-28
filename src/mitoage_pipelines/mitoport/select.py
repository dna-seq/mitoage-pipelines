"""One protein and its coding sequence per species for each nuclear gene, from NCBI's ortholog sets.
Per species: the isoform whose length is nearest the human reference's; ties to the first listed.

**An NCBI ortholog folder can hold more than one gene**, and five of the 80 downloaded for H37 part C do:
`FH` also holds complement factor H, `CYC1` also holds cyclin I, `TXN` also holds thioredoxin 2, `RBP4` also
holds POLR2D, `PGAM1` also holds PGAM4. Until 2026-11-28 nothing here looked at which gene a protein belonged
to: the human anchor could be the wrong gene's (`first` anchored RBP4 on POLR2D and TXN on TXN2; `longest`
anchored CYC1 on cyclin I and FH on complement factor H), and every species then contributed whichever of its
proteins was nearest that length, so the column was a mixture of two genes with nothing to show for it.

So the folder's own ortholog group is resolved first, from NCBI's `data_report.jsonl` (`geneGroups`, whose id
is the human gene's id), and only that group's proteins are read. The group is the one whose human gene carries
the folder's symbol; where no human gene does — `NDUFA4`'s folder holds `COXFA4`, the symbol it was renamed to —
the largest group is taken and the substitution is printed, never passed over in silence.

Writes <GENE>.faa and <GENE>.fna, headers `<species slug> <protein accession>`.
"""
import json
import re
from pathlib import Path

import polars as pl

from ..seqio import read_records
from .overlap import gene_dirs

B = "TCAG"; AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}


def tr(c):
    return "".join(CODE.get(c[i:i+3].upper(), "X") for i in range(0, len(c) - 2, 3)).rstrip("*")


def fasta(p: Path):
    """(whole header, sequence) of each record, in file order."""
    for name, description, seq in read_records(p):
        yield f"{name} {description}".strip(), seq


def gene_groups(report: Path) -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    """({gene id: its NCBI ortholog group}, {gene id: symbol}, {gene id: species}) from a `data_report.jsonl`.

    A gene in no ortholog group (a pseudogene NCBI did not group: `COXFA4P1` in `NDUFA4`'s folder) is left out
    of the first map, so it belongs to no group and is never read.
    """
    group, symbol, species = {}, {}, {}
    for line in report.read_text().splitlines():
        if not line.strip():
            continue
        r = json.loads(line)
        gid = r["geneId"]
        symbol[gid], species[gid] = r.get("symbol", ""), r.get("taxname", "")
        gg = r.get("geneGroups") or []
        if gg:
            group[gid] = gg[0]["id"]
    return group, symbol, species


def own_group(report: Path, gene: str) -> tuple[str, str]:
    """(the ortholog group of `gene`'s own folder, how it was chosen).

    The group whose *human* gene carries the folder's symbol. Where no human gene does, the largest group is
    taken and the reason says so with the symbol found instead, because a silent substitution here swaps one
    gene's whole column for another's and nothing downstream can see it. Refused when the folder holds no
    grouped gene at all, or when the fallback is ambiguous.
    """
    group, symbol, species = gene_groups(report)
    if not group:
        raise ValueError(f"{report}: no gene is in an NCBI ortholog group, so {gene}'s own group cannot be told")
    named = sorted({group[gid] for gid, s in species.items()
                    if s == "Homo sapiens" and gid in group and symbol[gid].upper() == gene.upper()})
    if len(named) == 1:
        return named[0], f"the human gene named {gene}"
    if len(named) > 1:
        raise ValueError(f"{report}: {len(named)} ortholog groups hold a human gene named {gene}: {named}")
    sizes: dict[str, set[str]] = {}
    for gid, g in group.items():
        sizes.setdefault(g, set()).add(species.get(gid, gid))
    ranked = sorted(sizes.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    if len(ranked) > 1 and len(ranked[0][1]) == len(ranked[1][1]):
        raise ValueError(f"{report}: no human gene is named {gene} and the two largest ortholog groups are the "
                         f"same size ({ranked[0][0]}, {ranked[1][0]}), so the folder's gene cannot be told")
    biggest = ranked[0][0]
    human = sorted({symbol[gid] for gid, s in species.items() if s == "Homo sapiens" and group.get(gid) == biggest})
    return biggest, (f"no human gene is named {gene}; the largest group ({len(ranked[0][1])} species) is taken "
                     f"instead, whose human gene is {'/'.join(human) or 'unnamed'}")


def human_length(prots: list[tuple[str, str, str, str]], anchor: str) -> int:
    """The length every species' isoform is chosen nearest to.

    `first` is the first human RefSeq protein in NCBI's file order, which is what every run before 2026-11-28 used;
    it is kept as the default so that no published number moves. It is arbitrary: NCBI's order is by accession, and
    a gene whose alternative isoforms were accessioned later than its canonical one (`NP_001...` sorts before
    `NP_0...`) anchors on an isoform. Measured over the 72 ortholog sets on this machine, the first human protein is
    not the one tagged `[isoform=1]` in 11 of the 18 synthetases and in 20 of the 54 genes of H5's set, and where it
    is a short isoform the per-species choice follows it: `CARS2` anchors at 302 aa against a canonical 564, and 161
    of its 181 species then come out more than 20% from the anchor.

    `longest` takes the longest human RefSeq protein instead. It does not depend on file order or on an isoform tag
    (NCBI writes `[isoform=1]`, `[isoform=a]`, `[isoform=X1]` or nothing at all, so no tag rule covers every gene),
    and the fullest annotated form is what an alignment of orthologs is for. H37 part C uses it.
    """
    human = [len(s) for a, o, gid, s in prots if o == "Homo sapiens" and a.startswith("NP_")]
    if not human:
        raise ValueError("no human RefSeq protein in the ortholog set")
    if anchor == "first":
        return human[0]
    if anchor == "longest":
        return max(human)
    raise ValueError(f"anchor: expected 'first' or 'longest', got {anchor!r}")


def main(data: Path, ncbi: Path, out: Path, classes: tuple[str, ...] = ("Mammalia",), anchor: str = "first") -> None:
    """`classes`: the classes of the build whose species are kept (the published run: mammals only).
    `anchor`: which human protein the per-species isoform is chosen nearest to, see `human_length`."""
    out.mkdir(parents=True, exist_ok=True)
    sp = pl.read_parquet(data / "species.parquet").filter(pl.col("class").is_in(list(classes)))
    slug = {" ".join(n.split()[:2]): s for n, s in zip(sp["scientific_name"], sp["slug"])}
    for g in gene_dirs(ncbi):
        d = ncbi / g / "ncbi_dataset" / "data"
        # the report does not link transcript to protein: match each CDS to a protein of the same gene by translation
        bygene = {}
        for h, c in fasta(d / "cds.fna"):
            bygene.setdefault(re.search(r"GeneID=(\d+)", h).group(1), []).append(c)
        proteins = list(fasta(d / "protein.faa"))
        cds = {}
        for h, s in proteins:
            gid = re.search(r"GeneID=(\d+)", h).group(1)
            for c in bygene.get(gid, []):
                if tr(c).replace("U", "*") == s or tr(c) == s: cds[h.split()[0]] = c; break
        prots = [(h.split()[0], re.search(r"\[organism=([^\]]+)\]", h).group(1), re.search(r"GeneID=(\d+)", h).group(1), s) for h, s in proteins]
        # the folder's own gene, before anything is anchored or chosen: an ortholog folder can hold a second gene
        group, _, _ = gene_groups(d / "data_report.jsonl")
        mine, why = own_group(d / "data_report.jsonl", g)
        other = sorted({gid for _, _, gid, _ in prots if group.get(gid) not in (mine, None)} |
                       {gid for _, _, gid, _ in prots if gid not in group})
        kept = [p for p in prots if group.get(p[2]) == mine]
        if not kept:
            raise ValueError(f"{g}: no protein belongs to the folder's own ortholog group {mine} ({why})")
        if other:
            dropped_sp = len({o for _, o, _, _ in prots} - {o for _, o, _, _ in kept})
            print(f"{g}\tortholog group {mine} ({why})\t{len(other)} gene ids of another gene left out, "
                  f"{len(prots) - len(kept)} proteins, {dropped_sp} species lost entirely")
        prots = kept
        hlen = human_length(prots, anchor)
        best, genes = {}, {}
        for a, o, gid, s in prots:
            k = " ".join(o.split()[:2]); genes.setdefault(k, set()).add(gid)
            if k not in slug or a not in cds: continue
            if k not in best or abs(len(s) - hlen) < abs(len(best[k][2]) - hlen): best[k] = (a, gid, s)
        multi = {k: v for k, v in genes.items() if len(v) > 1 and k in slug}
        bad = 0
        with open(out / f"{g}.faa", "w") as fa, open(out / f"{g}.fna", "w") as fn:
            for k, (a, gid, s) in sorted(best.items()):
                c = cds[a]
                if len(c) != 3 * (len(s) + 1) and len(c) != 3 * len(s): bad += 1; continue
                fa.write(f">{slug[k]} {a}\n{s}\n"); fn.write(f">{slug[k]} {a}\n{c[:3 * len(s)]}\n")
        lens = sorted(len(v[2]) for v in best.values())
        print(f"{g}\thuman {hlen} aa ({anchor})\tspecies {len(best)}\tlength min/median/max {lens[0]}/{lens[len(lens)//2]}/{lens[-1]}\toff by >20% {sum(abs(l-hlen) > 0.2*hlen for l in lens)}\tspecies with 2+ gene ids {len(multi)}\tCDS length mismatch dropped {bad}")
