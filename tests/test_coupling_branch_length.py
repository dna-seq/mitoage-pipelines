"""H46 rests on three things: that the split is a split, that the long half is the long one, and that a
subset whose positive control fails is reported as not assessed rather than as a negative result."""
import numpy as np
import pandas as pd
import pytest

from mitoage_pipelines.mitoport.coupling_branch_length import (CONTROL_COMPLEX, UNDER_TEST, read_subset,
                                                               split_by_load)


def test_the_long_half_holds_the_largest_loads_and_the_two_halves_are_disjoint():
    """If the sort ran the other way, every verdict in the entry would be read against the wrong half."""
    load = pd.Series({"a": 0.1, "b": 0.9, "c": 0.5, "d": 0.3, "e": 0.7})
    halves = split_by_load(load)
    assert set(halves["long"]) | set(halves["short"]) == set(load.index)
    assert not set(halves["long"]) & set(halves["short"])
    assert min(load[halves["long"]]) > max(load[halves["short"]])


def test_an_odd_count_puts_the_extra_species_in_the_long_half():
    """Five species must split 3/2, not 2/2 with one silently dropped."""
    halves = split_by_load(pd.Series({"a": 0.1, "b": 0.9, "c": 0.5, "d": 0.3, "e": 0.7}))
    assert len(halves["long"]) == 3 and len(halves["short"]) == 2


def test_a_species_with_no_finite_load_is_dropped_rather_than_sorted_as_the_longest():
    """NaN sorts unpredictably; left in, it would land in a half and be read as a real branch."""
    halves = split_by_load(pd.Series({"a": 0.1, "b": np.nan, "c": 0.5, "d": 0.3}))
    assert "b" not in halves["long"] and "b" not in halves["short"]
    assert len(halves["long"]) + len(halves["short"]) == 3


def _scores(n: int, test_shift: float, control_shift: float) -> pd.DataFrame:
    """A score table of the shape `species_scores` returns, with a known shift in each complex."""
    rng = np.random.default_rng(46)
    base = rng.normal(0.0, 0.05, n)
    return pd.DataFrame({
        "slug": [f"s{i}" for i in range(n)],
        f"complex {UNDER_TEST} nuclear / mt {UNDER_TEST}": base + test_shift,
        f"cytosolic control / mt {UNDER_TEST}": base,
        f"complex {CONTROL_COMPLEX} nuclear / mt {CONTROL_COMPLEX}": base + control_shift,
        f"cytosolic control / mt {CONTROL_COMPLEX}": base,
    })


def test_a_subset_whose_control_fails_is_not_readable_but_still_reports_its_test_value():
    """H46's rule is "not assessed", which is neither a pass nor a hidden number.

    A control that cannot pass must leave `readable` False while the complex I figures are still in the
    row, so the rule can never be mistaken for suppression.
    """
    row = read_subset(_scores(20, test_shift=0.4, control_shift=-0.4), [f"s{i}" for i in range(20)], "x")
    assert row["readable"] is False
    assert row["control_complex"] == CONTROL_COMPLEX and row["test_complex"] == UNDER_TEST
    assert np.isfinite(row["test_p"]) and np.isfinite(row["test_median"])


def test_a_passing_control_and_a_real_shift_are_both_seen():
    """The positive direction, so a test that only ever says "fails" would not pass this file."""
    row = read_subset(_scores(20, test_shift=0.4, control_shift=0.4), [f"s{i}" for i in range(20)], "x")
    assert row["readable"] is True
    assert row["test_p"] < 0.05


def test_an_empty_or_tiny_subset_refuses_instead_of_returning_a_p_value():
    """An empty subset is a join failure. Returning a number for it would publish a naming bug."""
    with pytest.raises(ValueError, match="species with a score"):
        read_subset(_scores(20, 0.4, 0.4), ["nothing-matches-this"], "x")
