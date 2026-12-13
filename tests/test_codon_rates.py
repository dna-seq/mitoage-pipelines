"""H48: the codon-model estimator behind the rerun of H7's relative-rate test.

The tests that matter here are the ones that tie the new estimator to the old one: the site counts it
normalises by must be H7's own counts, and the columns it measures on must be H7's own columns. If those
drift, "only the estimator changed" stops being true and a moved answer cannot be blamed on the estimator.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mitoage_pipelines.longevity import codon_rates as cr
from mitoage_pipelines.longevity import rates as nei

# Where HyPhy is differs by machine, so it is named by the environment or found on the PATH, never written
# into the repository: a path here would be one machine's and would also carry its login name.
_env = os.environ.get("MITOAGE_HYPHY")
HYPHY = Path(_env) if _env else Path(shutil.which("hyphy") or "hyphy")


def _code_def(binary: Path) -> Path | None:
    """HyPhy's chooseGeneticCode.def, under the share folder beside the binary's prefix."""
    env = os.environ.get("MITOAGE_HYPHY_CODE_DEF")
    if env:
        return Path(env)
    if not binary.exists():
        return None
    guess = binary.resolve().parent.parent / "share/hyphy/TemplateBatchFiles/TemplateModels/chooseGeneticCode.def"
    return guess if guess.exists() else None


CODE_DEF = _code_def(HYPHY)
has_hyphy = HYPHY.exists() and CODE_DEF is not None and CODE_DEF.exists()


# --- the genetic codes, read from the tool rather than transcribed -------------------------------
@pytest.mark.skipif(not has_hyphy, reason="HyPhy is not installed here")
def test_hyphy_codes_are_read_from_hyphys_own_definition():
    codes = cr.hyphy_codes(CODE_DEF)
    # HyPhy's file states each code's GenBank transl_table, so these come from the tool, not from memory.
    assert codes[2] == "Vertebrate-mtDNA"
    assert codes[5] == "Invertebrate-mtDNA"
    assert codes[9] == "Echinoderm-mtDNA"
    # Every name it yields is one HyPhy actually offers, and every key is a real table number.
    text = CODE_DEF.read_text(errors="replace")
    for table, name in codes.items():
        assert isinstance(table, int) and table > 0
        assert f'"{name}"' in text


def test_a_file_with_no_codes_is_refused_rather_than_returning_nothing(tmp_path: Path):
    empty = tmp_path / "none.def"
    empty.write_text('"Universal", "the standard code with no table number"\n')
    with pytest.raises(ValueError, match="no genetic codes"):
        cr.hyphy_codes(empty)


# --- the site counts are H7's -------------------------------------------------------------------
def test_site_counts_match_h7s_own_counts_on_the_same_sequence():
    # H7's `sites` counts synonymous and non-synonymous sites over the codons of a pair; on a pair of
    # identical sequences it is counting one sequence's sites, which is what branch_rates normalises by.
    seq = ("ATGACCCCAATACGCAAAACTAACCCCCTAATAAAATTAATTAACCACTCATTCATCGAC"
           "CTCCCCACCCCATCCAACATCTCCGCATGATGAAACTTCGGCTCACTCCTTGGCGCCTGC")
    for table in (2, 5):
        s_h7, n_h7, codons = nei.sites(seq, seq, table)
        n_new, s_new = cr.site_counts([seq[i:i + 3] for i in range(0, len(seq), 3)], table)
        assert codons == len(seq) // 3
        assert n_new == pytest.approx(n_h7, rel=1e-12)
        assert s_new == pytest.approx(s_h7, rel=1e-12)
        # And they are a partition of the three positions of every counted codon.
        assert n_new + s_new == pytest.approx(3 * codons, rel=1e-12)


def test_site_counts_skip_stops_and_malformed_codons():
    # TGA is a stop under the universal code and tryptophan under the vertebrate mitochondrial one, so the
    # same row counts differently by code. That is the whole reason the code is passed in.
    row = ["ATG", "TGA", "AC"]
    n_mt, s_mt = cr.site_counts(row, 2)
    n_univ, s_univ = cr.site_counts(row, 1)
    assert n_mt + s_mt == pytest.approx(6.0)  # ATG and TGA counted, the 2-base fragment skipped
    assert n_univ + s_univ == pytest.approx(3.0)  # TGA is a stop here and is skipped too
    assert cr.site_counts([], 2) == (0.0, 0.0)


# --- the columns are H7's -----------------------------------------------------------------------
def test_resolved_columns_keeps_exactly_the_columns_h7_keeps():
    a = "ATGAAATTTCCC"
    b = "ATGAAATTTGGG"
    o = "ATGAAATAGCCC"  # TAG is a stop under table 2, so its column goes
    trio = cr.Trio("a", "b", "o", 2, a, b, o)
    ra, rb, ro, codons = cr.resolved_columns(trio)
    assert codons == 3
    assert (ra, rb, ro) == ("ATGAAACCC", "ATGAAAGGG", "ATGAAACCC")
    # H7 cuts the same columns in `outgroup_distances`; its codon count must agree.
    da, _ = nei.outgroup_distances(a, b, o, 2)
    assert da["codons"] == codons


def test_rows_of_unequal_length_are_refused():
    with pytest.raises(ValueError, match="equal lengths divisible by three"):
        cr.resolved_columns(cr.Trio("a", "b", "o", 2, "ATGAAA", "ATG", "ATGAAA"))
    with pytest.raises(ValueError, match="equal lengths divisible by three"):
        cr.resolved_columns(cr.Trio("a", "b", "o", 2, "ATGA", "ATGA", "ATGA"))


# --- a short trio is refused, not measured ------------------------------------------------------
def test_a_trio_with_too_few_resolved_codons_is_reported_not_rated():
    short = "ATGAAATTT"
    got = cr.run_slac(cr.Trio("a", "b", "o", 2, short, short, short), HYPHY, "Vertebrate-mtDNA", Path("/nonexistent"))
    assert "dN_a" not in got
    assert "codons resolved" in got["status"]


# --- the control --------------------------------------------------------------------------------
def _frames(codon_ds: list[float], nei_ds: list[float], saturated: list[bool]):
    """Two frames of the same cherries, carrying each estimator's dS contrast."""
    n = len(codon_ds)
    key = {"gene": ["CYTB"] * n, "sp_a": [f"a{i}" for i in range(n)],
           "sp_b": [f"b{i}" for i in range(n)], "outgroup": [f"o{i}" for i in range(n)]}
    codon = pd.DataFrame({**key, "d_dS": codon_ds})
    old = pd.DataFrame({**key, "d_dS": nei_ds, "saturated": saturated})
    return codon, old


def test_the_control_passes_only_when_the_two_estimators_agree():
    xs = list(np.linspace(0.05, 0.9, 12))
    same = cr.control(*_frames(xs, xs, [False] * 12))
    assert same["passed"] and same["r"] == pytest.approx(1.0)
    assert "means something" in same["reading"]

    rng = np.random.default_rng(7)
    noise = list(rng.permutation(xs))
    apart = cr.control(*_frames(xs, noise, [False] * 12))
    assert not apart["passed"]
    assert "no verdict is read" in apart["reading"]


def test_the_control_only_looks_at_the_pairs_h7_calls_unsaturated():
    # Sixteen cherries agree; the four H7 calls saturated disagree wildly and must not enter the
    # correlation. If they did, r would collapse.
    agree = [round(0.02 * (i + 1), 3) for i in range(16)]
    xs = agree + [9.0, 9.0, 9.0, 9.0]
    ys = agree + [0.0, 0.0, 0.0, 0.0]
    sat = [False] * 16 + [True] * 4
    got = cr.control(*_frames(xs, ys, sat))
    assert got["n_pairs"] == 16  # the sixteen cherries H7 calls unsaturated
    assert got["r"] == pytest.approx(1.0)
    # And the check that this test is testing something: with the saturated four left in, it fails.
    everything = cr.control(*_frames(xs, ys, [False] * 20))
    assert not everything["passed"]


def test_a_control_that_cannot_be_computed_is_unknown_and_not_a_pass():
    got = cr.control(*_frames([0.1, 0.2], [0.1, 0.2], [False, False]))
    assert not got["passed"]
    assert np.isnan(got["r"])
    assert "unknown, not a pass" in got["reading"]


# --- the estimator itself, on real sequence -----------------------------------------------------
@pytest.mark.skipif(not has_hyphy, reason="HyPhy is not installed here")
@pytest.mark.skipif(os.environ.get("MITOAGE_SLOW") != "1", reason="set MITOAGE_SLOW=1 to fit a codon model")
def test_slac_returns_rates_on_a_real_trio(tmp_path: Path):
    import gzip

    alignment = Path("data/input/mitoage/alignments/CYTB.codon.fasta.gz")
    if not alignment.exists():
        pytest.skip("the build's alignments are not in this clone")
    want = {"homo-sapiens", "pan-troglodytes", "macaca-mulatta"}
    seqs: dict[str, list[str]] = {}
    name = None
    with gzip.open(alignment, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in want:
                    seqs[name] = []
            elif name in seqs:
                seqs[name].append(line)
    joined = {k: "".join(v) for k, v in seqs.items()}
    trio = cr.Trio("homo-sapiens", "pan-troglodytes", "macaca-mulatta", 2,
                   joined["homo-sapiens"], joined["pan-troglodytes"], joined["macaca-mulatta"])
    got = cr.run_slac(trio, HYPHY, "Vertebrate-mtDNA", tmp_path / "work")
    assert got["status"] == "ok", got["status"]
    for key in ("dN_a", "dN_b", "dS_a", "dS_b"):
        assert np.isfinite(got[key]), f"{key} is not finite"
        assert got[key] >= 0
    # Human and chimpanzee are far closer to each other than either is to the macaque outgroup, so both
    # branches from the trio's ancestor are short.
    assert got["dS_a"] < 1 and got["dS_b"] < 1

    old_a, old_b = nei.outgroup_distances(trio.seq_a, trio.seq_b, trio.seq_o, 2)
    # The two estimators measure a sister's rate from different reference points: H7's is the distance to
    # the outgroup, this one's is the branch from the trio's ancestor. So the per-sister values differ by
    # the path the sisters share, and far more than any tolerance worth writing down. Asserted, because a
    # future change that made them agree would mean one of them had stopped being what it is.
    assert old_a["dS"] > got["dS_a"] * 2

    # What is comparable is the contrast, where the shared path cancels. It does not cancel exactly, since
    # H7 applies its Jukes-Cantor correction to the whole path and that is nonlinear — which is the gap
    # H48 exists to measure — so this asserts the sign and the scale, not a tolerance chosen to pass.
    d_codon = got["dS_a"] - got["dS_b"]
    d_nei = old_a["dS"] - old_b["dS"]
    assert np.sign(d_codon) == np.sign(d_nei)
    assert abs(d_codon) < abs(d_nei)  # the correction inflates the longer path more
    # The non-synonymous contrast, where the correction barely bites, agrees closely.
    dn_codon = got["dN_a"] - got["dN_b"]
    dn_nei = old_a["dN"] - old_b["dN"]
    assert abs(dn_codon - dn_nei) < 0.01
