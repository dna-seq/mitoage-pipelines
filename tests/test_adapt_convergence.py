"""H40's foreground, its primary number and its reading, against the registration.

`origins` and the two counts are checked on H26's committed tables, which are the foreground itself; the rest is
checked on small tables whose answer is computed here, including both edges of every cutoff.
"""
import math
from pathlib import Path

import pandas as pd
import pytest

from mitoage_pipelines.adaptations import convergence as cv

H26 = Path(__file__).resolve().parents[1] / "results" / "h26"
TAKEN = {"Mammalia": 25, "Aves": 45}  # the registration names these; they are read off the committed tables


def test_tip_spelling_is_the_builds():
    assert cv.tip("panthera-leo") == "panthera_leo"
    assert cv.tip("homo-sapiens") == "homo_sapiens"


def test_plain_tree_drops_labels_and_keeps_everything_else():
    labelled = "((a{Reference}:1.5,b{Test}:2){Reference}:3,c{Test}:4){Reference};"
    assert cv.plain_tree(labelled) == "((a:1.5,b:2):3,c:4);"
    assert "{" not in cv.plain_tree(labelled)


@pytest.mark.parametrize("cls", list(TAKEN))
def test_origins_are_h26s_taken_long_lived_rows(cls):
    o = cv.origins(H26 / cls / "pairs.tsv")
    assert len(o) == TAKEN[cls]
    assert (o.sp_trait != o.sp_other).all()
    assert o.sp_trait.is_unique
    raw = pd.read_csv(H26 / cls / "pairs.tsv", sep="\t")
    # nothing of the sensitivity definition, and nothing not taken, may enter the foreground
    assert set(o.sp_trait) <= set(raw[raw.trait.eq("long_lived") & raw.taken.astype(str).eq("True")].sp_trait)


def test_foreground_is_one_lineage_per_origin():
    text = cv.foreground(["panthera-leo", "homo-sapiens"])
    assert text == "1\tpanthera_leo\n2\thomo_sapiens\n"
    assert len(text.strip().splitlines()) == 2


def _draw(tmp_path: Path, tips: list[str]) -> Path:
    d = tmp_path / "draw00"
    d.mkdir()
    (d / "tips.txt").write_text("\n".join(tips) + "\n")
    (d / "tree.nwk").write_text("(" + ",".join(f"{cv.tip(t)}{{Test}}:1" for t in tips) + ");")
    (d / "concat.fna").write_text("".join(f">{cv.tip(t)}\nATGATG\n" for t in tips))
    return d


def _pairs(tmp_path: Path, rows: list[tuple[str, str]]) -> Path:
    p = tmp_path / "pairs.tsv"
    pd.DataFrame([{"clade": f"c{i}", "sp_trait": a, "sp_other": b, "outgroup": "x", "taken": True,
                   "trait": "long_lived"} for i, (a, b) in enumerate(rows)]).to_csv(p, sep="\t", index=False)
    return p


def test_prepare_writes_both_arms_and_a_plain_tree(tmp_path):
    draw = _draw(tmp_path, ["aa-one", "bb-two", "cc-three", "dd-four"])
    pairs = _pairs(tmp_path, [("aa-one", "bb-two"), ("cc-three", "dd-four")])
    out = tmp_path / "work"
    res = cv.prepare(draw, pairs, out)
    assert set(res.arm) == {"trait", "control"}
    assert res.lineages.tolist() == [2, 2] and res.missing.sum() == 0
    assert "{" not in (out / "tree.nwk").read_text()
    assert (out / "foreground_trait.txt").read_text() == "1\taa_one\n2\tcc_three\n"
    assert (out / "foreground_control.txt").read_text() == "1\tbb_two\n2\tdd_four\n"


def test_prepare_refuses_a_foreground_species_that_is_not_a_tip(tmp_path):
    draw = _draw(tmp_path, ["aa-one", "bb-two"])
    pairs = _pairs(tmp_path, [("aa-one", "bb-two"), ("zz-missing", "bb-two")])
    with pytest.raises(SystemExit, match="zz-missing"):
        cv.prepare(draw, pairs, tmp_path / "work")
    assert not (tmp_path / "work" / "foreground_trait.txt").is_file()


def test_prepare_refuses_a_foreground_species_that_the_alignment_does_not_hold(tmp_path):
    # a tip of the tree whose sequence is absent would be read by csubst as missing data, not as an error
    draw = _draw(tmp_path, ["aa-one", "bb-two"])
    (draw / "concat.fna").write_text(">aa_one\nATGATG\n")
    pairs = _pairs(tmp_path, [("aa-one", "bb-two")])
    with pytest.raises(SystemExit, match="bb-two"):
        cv.prepare(draw, pairs, tmp_path / "work")


def _stats(tmp_path: Path, observed: float, permuted: list[float], enrichment: float = 3.0) -> Path:
    # the column is named literally, never from cv.STAT: a fixture that follows the code cannot catch the code
    # taking the wrong column. `median_omegaCany2spe_all` is the whole tree's median and is here as a decoy.
    rows = [{"mode": "exhaustive", "median_omegaCany2spe_fg": observed, "median_omegaCany2spe_all": -1.0,
             "fg_enrichment_factor": enrichment}]
    rows += [{"mode": f"randomization_T_iter{i}", "median_omegaCany2spe_fg": v, "median_omegaCany2spe_all": 99.0,
              "fg_enrichment_factor": float("nan")} for i, v in enumerate(permuted, 1)]
    p = tmp_path / "csubst_cb_stats.tsv"
    pd.DataFrame(rows).to_csv(p, sep="\t", index=False)
    return p


def test_permutation_p_is_the_share_at_or_above_the_observation(tmp_path):
    # four of ten permutations are at or above 2.0 (two of them exactly equal, which count)
    r = cv.permutation_p(_stats(tmp_path, 2.0, [0.1, 0.5, 2.0, 2.0, 3.0, 9.0, 0.2, 0.3, 0.4, 0.6]))
    assert r["ge"] == 4 and r["permutations"] == 10 and r["p"] == 0.4
    assert r["observed"] == 2.0 and r["permutation_median"] == pytest.approx(0.55)
    assert r["status"] == "tested"


def test_permutation_p_drops_permutations_without_a_value(tmp_path):
    r = cv.permutation_p(_stats(tmp_path, 1.0, [float("nan"), 2.0, 0.5, float("nan")]))
    assert r["permutations"] == 2 and r["ge"] == 1 and r["p"] == 0.5


def test_permutation_p_says_not_assessed_when_no_permutation_gave_a_value(tmp_path):
    r = cv.permutation_p(_stats(tmp_path, 1.0, [float("nan"), float("nan")]))
    assert r["status"].startswith("not assessed") and math.isnan(r["p"])


def test_permutation_p_refuses_a_table_without_exactly_one_observation(tmp_path):
    p = _stats(tmp_path, 1.0, [0.5])
    d = pd.read_csv(p, sep="\t")
    pd.concat([d, d.iloc[[0]]]).to_csv(p, sep="\t", index=False)
    with pytest.raises(SystemExit, match="observed rows"):
        cv.permutation_p(p)


def test_logged_p_reads_the_line_csubst_prints(tmp_path):
    log = tmp_path / "csubst.log"
    log.write_text("something\nTrait X: P value of foreground convergence (omegaCany2spe) by clade "
                   "permutations = 0.11 (observation <= permutation = 11/100)\nmore\n")
    assert cv.logged_p(log) == 0.11
    (tmp_path / "empty.log").write_text("nothing here\n")
    assert math.isnan(cv.logged_p(tmp_path / "empty.log"))


def test_enrichment_is_read_although_csubst_writes_the_column_name_twice(tmp_path):
    # csubst 1.19.0 writes "fg_enrichment_factor" twice and leaves the first copy empty; this is the header of
    # the PGK run of 2026-12-01, cut to the three columns that matter (registration, amendment 4)
    p = tmp_path / "s.tsv"
    p.write_text("fg_enrichment_factor\tmode\tfg_enrichment_factor\n\texhaustive\t186.8889\n")
    d = pd.read_csv(p, sep="\t")
    assert cv.enrichment(d.iloc[[0]]) == pytest.approx(186.8889)
    # and the plain case, with one column of that name, still reads it
    one = pd.DataFrame([{"mode": "exhaustive", "fg_enrichment_factor": 3.5}])
    assert cv.enrichment(one) == 3.5
    # nothing to read is NaN, never a number
    assert math.isnan(cv.enrichment(pd.DataFrame([{"mode": "exhaustive"}])))


def test_codon_frequencies_says_which_source_csubst_used(tmp_path):
    # the three texts are csubst 1.19.0's own, copied from the probe of 2026-12-01 (registration, amendment 3)
    fell_back = tmp_path / "a.log"
    fell_back.write_text("Reading the state file: iq/mam.state\n\nCould not parse codon frequencies from IQ-TREE 3"
                         " output. Estimating empirical codon frequencies from alignment: concat.fna\n"
                         "Instantaneous substitution rate matrix will be generated using the base model: GY+F\n")
    assert cv.codon_frequencies(fell_back) == "counted by csubst from the alignment"
    refused = tmp_path / "b.log"
    refused.write_text("Failed to parse equilibrium frequencies from iqtree3 output. Missing codon(s): AAA,AAC\n")
    assert cv.codon_frequencies(refused).startswith("unknown:")
    silent = tmp_path / "c.log"
    silent.write_text("csubst analyze start\nElapsed time: 3 sec\n")
    # a version that reads them would print neither line: unknown, never collapsed into "IQ-TREE's"
    assert cv.codon_frequencies(silent).startswith("unknown:")


def _cb(tmp_path: Path, rows: list[tuple[float, float]]) -> Path:
    p = tmp_path / "csubst_cb_2.tsv"
    pd.DataFrame([{"OCNany2spe": a, "omegaCany2spe": b} for a, b in rows]).to_csv(p, sep="\t", index=False)
    return p


def test_has_range_takes_both_cutoffs_and_their_edges(tmp_path):
    # exactly at both cutoffs qualifies; one below either does not
    assert cv.has_range(_cb(tmp_path, [(2.0, 5.0)]))["qualified"] == 1
    assert cv.has_range(_cb(tmp_path, [(1.99, 9.0), (9.0, 4.99)]))["qualified"] == 0
    r = cv.has_range(_cb(tmp_path, [(1.0, 1.0), (3.0, 7.0), (0.0, 0.0)]))
    assert r == {"combinations": 3, "qualified": 1, "has_range": True}
    assert cv.has_range(_cb(tmp_path, [(1.0, 1.0)]))["has_range"] is False


RANGED = {"has_range": True}
TESTED = {"status": "tested"}


def _arm(p, observed=2.0, median=1.0):
    return {"status": "tested", "p": p, "observed": observed, "permutation_median": median}


def test_reading_detected_only_when_the_control_is_not_also_significant():
    assert cv.reading(_arm(0.01), _arm(0.4), RANGED) == "detected"
    assert cv.reading(_arm(0.01), _arm(0.01), RANGED) == "not separated from the matched relatives"


def test_reading_not_detected_above_alpha_or_below_the_permutation_median():
    assert cv.reading(_arm(0.2), _arm(0.4), RANGED) == "not detected"
    assert cv.reading(_arm(0.049), _arm(0.4), RANGED) == "detected"
    assert cv.reading(_arm(0.05), _arm(0.4), RANGED) == "not detected"
    # significant but the observation sits below the permutations: the direction is the other one
    assert cv.reading(_arm(0.01, observed=0.5, median=1.0), _arm(0.4), RANGED) == "not detected"


def test_reading_without_range_is_not_assessed_whatever_p_says():
    assert cv.reading(_arm(0.0001), _arm(0.9), {"has_range": False}).startswith("not assessed")


def test_reading_carries_a_not_assessed_arm_through():
    assert cv.reading({"status": "not assessed: not run"}, _arm(0.4), RANGED) == "not assessed: not run"


def test_readout_has_one_row_per_class_and_says_not_run(tmp_path):
    r = cv.readout(tmp_path)
    assert r["class"].tolist() == list(cv.CLASSES)
    assert set(r.reading) == {"not assessed: no branch combination of this class passes the cutoffs"}
