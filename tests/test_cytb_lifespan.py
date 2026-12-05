"""H42's reading rests on three things: the panel's compositional constraint, a refusal where log10 is
undefined, and the PGLS returning both slopes correctly (the control is read on the mass one)."""
import io

import numpy as np
import pandas as pd
import pytest
from Bio import Phylo

from mitoage_pipelines.mitoport.cytb_lifespan import regress, species_rows


def test_species_rows_keeps_terminal_branches_only_and_normalises_the_slug():
    """Internal branches carry no lifespan; `mitoport align` writes underscores and the traits use hyphens."""
    used = [frozenset({"mus_musculus"}), frozenset({"homo_sapiens"}),
            frozenset({"mus_musculus", "homo_sapiens"})]
    f = pd.DataFrame({"MT-CYTB / mt mean": [0.1, 0.2, 0.3], "mt mean / nuclear background": [1.0, 2.0, 3.0]})
    got = species_rows(f, used)
    assert list(got.slug) == ["mus-musculus", "homo-sapiens"]
    assert got.loc[0, "MT-CYTB / mt mean"] == pytest.approx(0.1)
    assert got.loc[1, "mt mean / nuclear background"] == pytest.approx(2.0)


def test_the_panel_ratios_average_to_one_per_branch():
    """The constraint H42's reading rests on: the thirteen genes cannot all slope the same way."""
    rng = np.random.default_rng(20261205)
    M = pd.DataFrame(rng.lognormal(size=(40, 13)), columns=[f"MT-{i}" for i in range(13)])
    ratios = M.div(M.mean(axis=1), axis=0)
    assert np.allclose(ratios.mean(axis=1), 1.0)


def _star_tree(n: int):
    """A star: every tip at the same depth, no shared path, so PGLS at lambda 0 is ordinary least squares."""
    return Phylo.read(io.StringIO("(" + ",".join(f"t{i}:1" for i in range(n)) + ");"), "newick")


def test_regress_reproduces_ordinary_least_squares_on_a_star_tree():
    """Both slopes are checked against numpy, because the control is read on the mass slope, not lifespan."""
    rng = np.random.default_rng(7)
    n = 40
    d = pd.DataFrame({"slug": [f"t{i}" for i in range(n)],
                      "ll": rng.normal(size=n), "lm": rng.normal(size=n)})
    d["y"] = 0.8 * d.ll - 1.3 * d.lm + rng.normal(scale=0.3, size=n)
    C = np.eye(n)                      # a star tree's shared-path covariance
    got = regress(d, C, "y")
    X = np.column_stack([np.ones(n), d.ll, d.lm])
    want, *_ = np.linalg.lstsq(X, d.y.to_numpy(), rcond=None)
    assert got["slope_lifespan"] == pytest.approx(want[1], abs=1e-9)
    assert got["slope_mass"] == pytest.approx(want[2], abs=1e-9)


def test_regress_does_not_confuse_the_two_slopes():
    """A model where only mass matters must give a mass slope and no lifespan slope, not the reverse."""
    rng = np.random.default_rng(11)
    n = 60
    d = pd.DataFrame({"slug": [f"t{i}" for i in range(n)],
                      "ll": rng.normal(size=n), "lm": rng.normal(size=n)})
    d["y"] = -2.0 * d.lm + rng.normal(scale=0.2, size=n)
    got = regress(d, np.eye(n), "y")
    assert got["slope_mass"] == pytest.approx(-2.0, abs=0.15)
    assert got["p_mass"] < 1e-20
    assert abs(got["slope_lifespan"]) < 0.15
    assert got["p_lifespan"] > 0.05


def test_regress_interval_brackets_the_slope_and_matches_the_p_value():
    """The 95% interval is part of H42's reading of a null, so it must agree with the p it is printed beside."""
    rng = np.random.default_rng(3)
    n = 50
    d = pd.DataFrame({"slug": [f"t{i}" for i in range(n)],
                      "ll": rng.normal(size=n), "lm": rng.normal(size=n)})
    d["y"] = 0.4 * d.ll + rng.normal(scale=1.0, size=n)
    got = regress(d, np.eye(n), "y")
    assert got["lo_lifespan"] < got["slope_lifespan"] < got["hi_lifespan"]
    excludes_zero = got["lo_lifespan"] > 0 or got["hi_lifespan"] < 0
    assert excludes_zero == (got["p_lifespan"] < 0.05)
