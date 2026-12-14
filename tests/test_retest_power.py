"""H51 (plan B3): the power readout of the retested relationships.

The arithmetic is checked against quantities computed another way (a simulated rejection rate, the t test's
own p value), not against numbers copied out of the module, and the reading rules are checked one by one.
"""
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from mitoage_pipelines.longevity import retest_power as rp

RESULTS = Path(__file__).resolve().parents[1] / "results"
RUN = RESULTS / "nd6-patch"
pytestmark = pytest.mark.skipif(not (RUN / "aa_pgls.Mammalia.tsv").exists(), reason="the manuscript's tables are not in this clone")


def test_detectable_effect_really_is_detected_eight_times_in_ten():
    """Simulate a correlation of exactly the detectable size and count how often the test rejects."""
    df, n = 60, 62
    r = rp.detectable_r(df)
    rng = np.random.default_rng(20261214)
    rejects = 0
    trials = 4000
    for _ in range(trials):
        x = rng.standard_normal(n)
        y = r * x + np.sqrt(1 - r * r) * rng.standard_normal(n)
        t = stats.pearsonr(x, y)
        rejects += t.pvalue < rp.ALPHA
    # 0.8 by construction; the simulation's own error at 4,000 trials is about 0.006, so 0.03 is loose
    # enough never to flake and tight enough to fail if the formula loses its power term.
    assert abs(rejects / trials - rp.POWER) < 0.03


def test_the_partial_correlation_is_the_t_statistic_in_other_units():
    """r = t/sqrt(t^2+df) inverts to the same t, and a t test on it gives back the row's own p value."""
    for t, df in [(2.178, 600), (-1.952, 600), (0.0733, 600), (-1.193, 167)]:
        r = rp.partial_r(t, df)
        back = r * np.sqrt(df / (1 - r * r))
        assert back == pytest.approx(t, rel=1e-10)
        p = 2 * stats.t.sf(abs(back), df)
        assert p == pytest.approx(2 * stats.t.sf(abs(t), df), rel=1e-10)


def test_a_bigger_sample_sees_a_smaller_effect():
    sizes = [rp.detectable_r(df) for df in (20, 60, 200, 600)]
    assert sizes == sorted(sizes, reverse=True)
    assert all(0 < s < 1 for s in sizes)


def test_the_interval_is_centred_on_the_estimate_and_narrows_with_the_sample():
    low, high = rp.r_interval(0.3, 600)
    assert low < 0.3 < high
    wide_low, wide_high = rp.r_interval(0.3, 30)
    assert (wide_high - wide_low) > (high - low)


def test_an_interval_cannot_be_computed_from_nothing():
    assert all(np.isnan(v) for v in rp.r_interval(0.3, 1))
    assert all(np.isnan(v) for v in rp.r_interval(float("nan"), 600))


def test_degrees_of_freedom_count_the_model_that_was_fitted():
    assert rp.degrees_of_freedom(604, 2, through_origin=False) == 600
    assert rp.degrees_of_freedom(168, 0, through_origin=True) == 167


def test_each_reading_rule_fires_on_its_own_case():
    # not read: no verdict, whatever the numbers are
    assert rp.verdict(-0.05, 0.05, 0.11, None).startswith("effect not read")
    # a caveat the plan makes decisive overrides the power reading
    assert rp.verdict(-0.05, 0.05, 0.11, -0.34, caveat="a reason").startswith("inconclusive: a reason")
    # the models of ancestry disagree
    assert "shared ancestry" in rp.verdict(-0.05, 0.05, 0.11, -0.34, ancestry_disagrees=True)
    # below what the test can see
    assert "below what this test can see" in rp.verdict(-0.05, 0.05, 0.11, -0.08)
    # big enough to see, but our own interval still covers it
    assert "still covers" in rp.verdict(-0.40, 0.05, 0.11, -0.34)
    # big enough to see and excluded: the negative result
    assert rp.verdict(-0.06, 0.10, 0.11, -0.34).startswith("not detected, with power")


def test_a_row_that_is_not_unique_is_refused():
    with pytest.raises(ValueError):
        rp.read_row(RUN / "aa_pgls.Mammalia.tsv", {"class": "Mammalia"})
    with pytest.raises(KeyError):
        rp.read_row(RUN / "aa_pgls.Mammalia.tsv", {"no_such_column": 1})


def test_every_claim_finds_exactly_one_row_and_its_t_matches_the_table():
    d = rp.table(RUN)
    primary = d[d.role == "the test that answers it"]
    assert sorted(primary.key) == sorted(c.key for c in rp.CLAIMS)
    for claim in rp.CLAIMS:
        row = rp.read_row(RUN / claim.table, claim.where)
        mine = primary[primary.key == claim.key].iloc[0]
        assert mine.n == int(row["n"])
        # The partial correlation must reproduce the row's own p value on the degrees of freedom this
        # module assumes. The tolerance is set by the tables, which keep four significant figures of t and
        # so cost about a part in a thousand here. That is loose: run against a version that ignores the
        # covariates (df 602 for 600) this assertion still passes, so it catches a df wrong by a large
        # factor, not by two. The exact bookkeeping is asserted by
        # `test_degrees_of_freedom_count_the_model_that_was_fitted`, which does fail on that version.
        t = mine.our_r * np.sqrt(mine.df / (1 - mine.our_r ** 2))
        assert 2 * stats.t.sf(abs(t), mine.df) == pytest.approx(float(row["p"]), rel=2e-3)


def test_the_two_builds_give_the_same_answer_for_every_claim():
    """The parrot's ND6 patch changes bird alignments; no claim of this list may move with it."""
    a = rp.table(RUN).set_index(["key", "row"])
    b = rp.table(RESULTS / "euring").set_index(["key", "row"])
    for key in [c.key for c in rp.CLAIMS]:
        ra, rb = a.xs(key, level="key").iloc[0], b.xs(key, level="key").iloc[0]
        assert ra.n == rb.n
        assert ra.our_r == pytest.approx(rb.our_r, abs=5e-4)


def test_the_inverted_repeat_claim_is_the_one_that_is_answered():
    """The only claim of the five with a published effect in our units and no decisive caveat."""
    d = rp.table(RUN)
    row = d[(d.key == "inverted_repeats") & (d.role == "the test that answers it")].iloc[0]
    assert row.published_r == -0.34
    assert abs(row.published_r) > row.detectable_r_80
    assert not (row.our_r_low <= row.published_r <= row.our_r_high)
    assert row.verdict.startswith("not detected, with power")
