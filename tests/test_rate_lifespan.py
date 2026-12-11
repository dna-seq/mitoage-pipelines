"""H45 rests on three things: the time half of the rate, the direction of the one-sided test, and the
fact that the two normalisations are different questions rather than the same one twice."""
import numpy as np
import pandas as pd
import pytest

from mitoage_pipelines.mitoport.rate_lifespan import one_sided_below_zero, terminal_durations


def test_terminal_durations_reads_each_tip_own_branch(tmp_path):
    """The denominator of normalisation (A). Reading the wrong branch would silently rescale every rate."""
    t = tmp_path / "dated.nwk"
    t.write_text("((a:1.0,b:3.0):2.0,c:7.0);")
    got = terminal_durations(t)
    assert got == {"a": 1.0, "b": 3.0, "c": 7.0}


def test_terminal_durations_reports_a_missing_length_as_zero_not_as_one(tmp_path):
    """A tip with no length must not quietly become a divisor of 1: zero is dropped with a reason."""
    t = tmp_path / "dated.nwk"
    t.write_text("((a:1.0,b):2.0,c:7.0);")
    assert terminal_durations(t)["b"] == 0.0


def test_the_broad_denominator_makes_each_species_rates_average_to_one():
    """The invariant of normalisation (B), and the reason it cannot answer (A)'s question.

    Dividing by the species' own mean over proteins makes every species' rates average to exactly 1, so
    (B) can only ever say which proteins are fast *for that species* -- it removes the whole-species rate
    that (A) is built to measure. The two are different questions and the entry reports both.
    """
    raw = pd.DataFrame([[1.0, 3.0], [2.0, 2.0]], index=["x", "y"], columns=["P", "Q"])
    b = raw.div(raw.mean(axis=1), axis=0)
    assert np.allclose(b.mean(axis=1).to_numpy(), 1.0)
    a = raw.div(pd.Series({"x": 1.0, "y": 4.0}), axis=0)
    assert not np.allclose(a.mean(axis=1).to_numpy(), 1.0)


def test_one_sided_test_points_below_zero():
    """H45 predicts negative slopes. A two-sided or flipped test would call a positive set significant."""
    below = np.array([-0.4, -0.3, -0.5, -0.2, -0.6, -0.35, -0.45])
    above = -below
    med_b, p_b = one_sided_below_zero(below)
    med_a, p_a = one_sided_below_zero(above)
    assert med_b < 0 < med_a
    assert p_b < 0.05, "a clearly negative set must pass the one-sided test"
    assert p_a > 0.5, "the mirror of it must not"


def test_too_few_slopes_gives_no_p_value_rather_than_a_confident_one():
    """Six proteins is the floor; below it the test returns unknown instead of a number."""
    med, p = one_sided_below_zero(np.array([-0.4, -0.3, -0.5]))
    assert med == pytest.approx(-0.4)
    assert np.isnan(p)
