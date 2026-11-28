"""An NCBI ortholog folder can hold more than one gene, and `select` must read only the folder's own.

The fixture is real: `tests/data/ncbi-ortholog-two-genes/CYC1/` holds NCBI's own records for human, mouse and
cow, from both ortholog groups the real `CYC1` folder carries — CYC1 (group 1537) and cyclin I (group 10983).
Before 2026-11-28 nothing looked at the group, so the human anchor could be cyclin I's 377-residue protein and
every species then contributed whichever of its proteins was nearest that, mixing two genes in one column.

`NDUFA4/` holds the report alone, for the one case where the folder's symbol names no human gene: NDUFA4 was
renamed COXFA4, and the folder also holds the human pseudogene COXFA4P1, which NCBI puts in no group at all.
"""
from pathlib import Path

import polars as pl
import pytest

from mitoage_pipelines.mitoport import select

FIXTURE = Path(__file__).parent / "data" / "ncbi-ortholog-two-genes"
CYC1 = FIXTURE / "CYC1" / "ncbi_dataset" / "data"
NDUFA4 = Path(__file__).parent / "data" / "ncbi-renamed-symbol" / "NDUFA4" / "ncbi_dataset" / "data"
SPECIES = [("Homo sapiens", "homo-sapiens"), ("Mus musculus", "mus-musculus"), ("Bos taurus", "bos-taurus")]


@pytest.fixture
def build(tmp_path):
    """A species table with the fixture's three mammals, as `select` reads it."""
    d = tmp_path / "build"
    d.mkdir()
    pl.DataFrame({"scientific_name": [n for n, _ in SPECIES], "slug": [s for _, s in SPECIES],
                  "class": ["Mammalia"] * len(SPECIES)}).write_parquet(d / "species.parquet")
    return d


def test_the_fixture_really_holds_two_genes():
    group, symbol, species = select.gene_groups(CYC1 / "data_report.jsonl")
    assert set(group.values()) == {"1537", "10983"}
    human = {symbol[g] for g, s in species.items() if s == "Homo sapiens"}
    assert human == {"CYC1", "CCNI"}


def test_the_group_is_the_one_whose_human_gene_carries_the_folders_symbol():
    assert select.own_group(CYC1 / "data_report.jsonl", "CYC1") == ("1537", "the human gene named CYC1")


def test_a_renamed_symbol_falls_back_to_the_largest_group_and_says_so():
    group, why = select.own_group(NDUFA4 / "data_report.jsonl", "NDUFA4")
    assert group == "4697"
    assert "no human gene is named NDUFA4" in why and "COXFA4" in why


def test_a_gene_in_no_ortholog_group_is_in_no_group():
    group, symbol, _ = select.gene_groups(NDUFA4 / "data_report.jsonl")
    pseudo = [g for g, s in symbol.items() if s == "COXFA4P1"]
    assert pseudo and all(g not in group for g in pseudo)


def test_a_folder_with_no_grouped_gene_is_refused(tmp_path):
    r = tmp_path / "data_report.jsonl"
    r.write_text('{"geneId":"1","symbol":"X","taxname":"Homo sapiens"}\n')
    with pytest.raises(ValueError, match="no gene is in an NCBI ortholog group"):
        select.own_group(r, "X")


def test_an_ambiguous_fallback_is_refused_rather_than_guessed(tmp_path):
    r = tmp_path / "data_report.jsonl"
    r.write_text("\n".join(
        f'{{"geneId":"{i}","symbol":"S{i}","taxname":"T{i}","geneGroups":[{{"id":"{g}"}}]}}'
        for i, g in enumerate(["a", "a", "b", "b"])) + "\n")
    with pytest.raises(ValueError, match="the two largest ortholog groups are the same size"):
        select.own_group(r, "NOTHERE")


def test_only_the_folders_own_gene_reaches_the_selection(build, tmp_path):
    """The real code path: every accession written for CYC1 belongs to ortholog group 1537."""
    out = tmp_path / "sel"
    select.main(build, FIXTURE, out, ("Mammalia",), "longest")
    group, _, _ = select.gene_groups(CYC1 / "data_report.jsonl")
    by_accession = {h.split()[0].lstrip(">"): gid for h, gid in
                    ((h, __import__("re").search(r"GeneID=(\d+)", h).group(1))
                     for h, _ in select.fasta(CYC1 / "protein.faa"))}
    written = [l.split()[1] for l in (out / "CYC1.faa").read_text().splitlines() if l.startswith(">")]
    assert written, "no sequence was written for CYC1"
    assert {group[by_accession[a]] for a in written} == {"1537"}


def test_without_the_group_filter_the_longest_anchor_takes_the_other_gene():
    """What the guard is for: cyclin I's human protein is the longest in the folder, so with no filter the
    anchor would be 377 residues — cyclin I's — and not CYC1's 325."""
    prots = [(h.split()[0].lstrip(">"), __import__("re").search(r"\[organism=([^\]]+)\]", h).group(1),
              __import__("re").search(r"GeneID=(\d+)", h).group(1), s)
             for h, s in select.fasta(CYC1 / "protein.faa")]
    group, _, _ = select.gene_groups(CYC1 / "data_report.jsonl")
    unfiltered = select.human_length(prots, "longest")
    filtered = select.human_length([p for p in prots if group.get(p[2]) == "1537"], "longest")
    assert unfiltered != filtered
    assert filtered == 325
