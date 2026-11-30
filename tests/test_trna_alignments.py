"""H37 part C: cutting part A's tRNA alignments down to the matrix's species.

Every guard the step rests on is checked by making it fail: a file that no longer matches the digest part A
recorded, a gene missing one of the matrix's species, a gene under the variable-column floor. The column rule
and the variable count are computed from the fixture by hand in the test, not read back from the code.
"""
import hashlib

import pytest

from mitoage_pipelines.mitoport import branch_lengths, trna

#        column:  0123456789
ALA = {"homo-sapiens":  "ACGTACGTAC",
       "mus-musculus":  "ACGTACGTAG",
       "bos-taurus":    "ACGTACGTAT",
       "canis-lupus":   "ACGTACGT--"}
# columns 0-7 are full; 8 and 9 are filled by 3 of 4 (0.75 >= 0.5), so all ten are kept.
# Only column 9 differs between the species (C/G/T), so one variable column.

CONSTANT = {s: "ACGTACGTAC" for s in ALA}      # no variable column at all
GAPPY = {"homo-sapiens": "AC--------", "mus-musculus": "AG--------",
         "bos-taurus": "AT--------", "canis-lupus": "AA--------"}
# columns 2-9 are empty and dropped; column 0 is constant, column 1 varies: one kept variable column.


def write(dirpath, gene, rows):
    p = dirpath / f"{trna.file_name(gene)}.nt.fasta"
    p.write_text("".join(f">{s}\n{r}\n" for s, r in rows.items()))
    return p


def fixture(tmp_path, genes: dict, species=("homo-sapiens", "mus-musculus", "bos-taurus", "canis-lupus")):
    """(rna_dir, alignments.tsv, species.txt) for the genes given, every digest correct."""
    rna = tmp_path / "rna"; rna.mkdir()
    lines = ["gene\tsource\taligner\tsequences\tcolumns\tinformative_columns\tsha256"]
    for g, rows in genes.items():
        p = write(rna, g, rows)
        sha = hashlib.sha256(p.read_bytes()).hexdigest()
        lines.append(f"{g}\taligned here\tMAFFT\t{len(rows)}\t{len(next(iter(rows.values())))}\t0\t{sha}")
    table = tmp_path / "alignments.tsv"; table.write_text("\n".join(lines) + "\n")
    sp = tmp_path / "species.txt"; sp.write_text("\n".join(species) + "\n")
    return rna, table, sp


def test_the_columns_kept_are_the_ones_half_the_species_fill(tmp_path):
    rna, table, sp = fixture(tmp_path, {"tRNA-Ala": ALA})
    recs = trna.prepare(rna, table, sp, tmp_path / "out", floor=1)
    assert [r["gene"] for r in recs] == ["tRNA-Ala"]
    r = recs[0]
    rows = [ALA[s] for s in sp.read_text().split()]
    keep, variable = trna.columns(rows)
    assert keep == list(range(10)) and variable == 1          # computed from the fixture, not from the code
    assert (r["columns"], r["variable"], r["kept"]) == (len(keep), variable, True)
    written = (tmp_path / "out" / "tRNA-Ala.fna").read_text()
    assert ">homo_sapiens" in written and ">canis_lupus" in written      # the tip names the topology uses
    assert "ACGTACGTAC" in written


def test_an_empty_column_is_dropped_and_the_count_follows(tmp_path):
    rna, table, sp = fixture(tmp_path, {"tRNA-Ala": GAPPY})
    recs = trna.prepare(rna, table, sp, tmp_path / "out", floor=1)
    assert (recs[0]["columns"], recs[0]["variable"]) == (2, 1)
    assert (tmp_path / "out" / "tRNA-Ala.fna").read_text().splitlines()[1] == "AC"


def test_a_file_that_no_longer_matches_the_recorded_digest_is_refused(tmp_path):
    rna, table, sp = fixture(tmp_path, {"tRNA-Ala": ALA})
    write(rna, "tRNA-Ala", CONSTANT)                           # same name, different bytes
    with pytest.raises(ValueError, match="not the file part A recorded"):
        trna.prepare(rna, table, sp, tmp_path / "out", floor=1)


def test_a_gene_missing_one_of_the_matrix_species_is_named_not_dropped(tmp_path):
    short = {s: r for s, r in ALA.items() if s != "canis-lupus"}
    rna, table, sp = fixture(tmp_path, {"tRNA-Ala": short})
    recs = trna.prepare(rna, table, sp, tmp_path / "out", floor=1)
    assert recs[0]["kept"] is False and "canis-lupus" in recs[0]["why"]
    assert not (tmp_path / "out" / "tRNA-Ala.fna").exists()


def test_a_gene_under_the_floor_is_measured_but_not_assessed(tmp_path):
    """The floor decides which pairs are tested, not which genes enter the mean the rates are scaled by:
    the registered denominator is the mean of all 22 tRNAs, so a gene under the floor is still measured."""
    rna, table, sp = fixture(tmp_path, {"tRNA-Ala": ALA})
    recs = trna.prepare(rna, table, sp, tmp_path / "out", floor=2)      # the fixture has one variable column
    assert recs[0]["kept"] is False and "under the floor of 2" in recs[0]["why"]
    assert recs[0]["measured"] is True
    assert (tmp_path / "out" / "tRNA-Ala.fna").exists()


def test_a_gene_with_no_variable_column_never_passes_the_default_floor(tmp_path):
    rna, table, sp = fixture(tmp_path, {"tRNA-Ala": CONSTANT})
    recs = trna.prepare(rna, table, sp, tmp_path / "out")
    assert recs[0]["kept"] is False and recs[0]["variable"] == 0


def test_the_two_lists_differ_by_exactly_the_genes_under_the_floor(tmp_path):
    rna, table, sp = fixture(tmp_path, {"tRNA-Ala": ALA, "tRNA-Leu(CUN)": CONSTANT})
    skipped = trna.main(rna, table, sp, tmp_path / "out", tmp_path / "genes.txt",
                        tmp_path / "measured.txt", floor=1)
    assert skipped == ["tRNA-Leu(CUN)"]
    tested = (tmp_path / "genes.txt").read_text().split()
    measured = (tmp_path / "measured.txt").read_text().split()
    assert tested == ["tRNA-Ala"]
    assert sorted(measured) == ["tRNA-Ala", "tRNA-Leu_CUN"]
    assert sorted(set(measured) - set(tested)) == [trna.file_name(g) for g in skipped]


def test_the_isoacceptor_file_name_is_the_one_part_a_wrote(tmp_path):
    rna, table, sp = fixture(tmp_path, {"tRNA-Leu(CUN)": ALA})
    assert trna.file_name("tRNA-Leu(CUN)") == "tRNA-Leu_CUN"
    recs = trna.prepare(rna, table, sp, tmp_path / "out", floor=1)
    assert recs[0]["kept"] is True
    assert (tmp_path / "out" / "tRNA-Leu_CUN.fna").exists()


def test_a_table_with_no_trna_gene_is_refused(tmp_path):
    rna, table, sp = fixture(tmp_path, {})
    table.write_text("gene\tsource\taligner\tsequences\tcolumns\tinformative_columns\tsha256\n"
                     "rRNA-12S\tbuild\tMAFFT\t4\t10\t0\tdeadbeef\n")
    with pytest.raises(ValueError, match="no tRNA gene"):
        trna.prepare(rna, table, sp, tmp_path / "out")


def test_the_trna_model_is_fixed_and_the_protein_models_do_not_move():
    assert branch_lengths.model("tRNA-Ala") == "GTR+G4"
    assert branch_lengths.model("tRNA-Leu_CUN") == "GTR+G4"
    assert branch_lengths.model("MT-COX1") == "mtMAM+G4"      # unchanged: a published run's model
    assert branch_lengths.model("AARS2") == "LG+G4"
