"""H51 (plan item B3): could our retests have seen the effects the papers they retest reported?

Each retested claim is one named row of one of the manuscript's tables. This module restates our own effect
and the smallest effect our test can see at 80 % power in **partial-correlation units**, so that the
published correlation can be set beside it without converting anything into our slope units:

    r   = t / sqrt(t**2 + df)                       exactly, from the fitted model's own t statistic
    t*  = t(1 - alpha/2, df) + t(power, df)         the t at which a test of that size rejects with `power`
    r*  = t* / sqrt(t**2 + df)                      the smallest detectable effect, in the same units

`df` is the residual degrees of freedom of the model that produced the row, so a row with more covariates
is given the smaller df it really has. The interval on our own effect is Fisher's z with standard error
1 / sqrt(df - 1), which is the usual partial-correlation form (n - 3 - k covariates = df - 1).

The claims, the table rows that answer them and the reading rules are fixed in `docs/HYPOTHESES.md`, H51,
written before this file. Nothing here chooses a row, an alpha or a verdict.

    mitoage longevity retest-power [--run RESULTS_DIR] [--out DIR]
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
from scipy import stats

POWER = 0.8
ALPHA = 0.05


@dataclass(frozen=True)
class Claim:
    """One published claim, the row of ours that answers it, and what the paper reported."""

    key: str
    claim: str
    source: str
    table: str
    where: dict[str, object]
    covariates: int
    """Terms of the model besides the intercept and the feature itself: df = n - 2 - covariates."""
    published_r: float | None
    published_what: str
    beside: list[dict[str, object]] = field(default_factory=list)
    caveat: str = ""
    """A reason the plan's table makes the reading inconclusive whatever the power says; "" where none."""
    ancestry_pair: tuple[dict[str, object], dict[str, object]] | None = None
    """Two rows of the same test under different models of ancestry, compared by the fourth reading rule."""


# ---------------------------------------------------------------------------------------------------------
# The claims. Every field below was fixed in H51 before any number was read; `published_r` is None where the
# paper could not be read from this machine, which is not the same as a paper that reports no usable effect.
# ---------------------------------------------------------------------------------------------------------
AA_MODEL = {"method": "pgls", "model": "mass+composition", "class": "Mammalia"}

CLAIMS: tuple[Claim, ...] = (
    Claim(
        key="cysteine",
        claim="Cysteine content falls with lifespan",
        source="Moosmann and Behl 2008, Aging Cell 7:32-46 (ref. 30)",
        table="aa_pgls.Mammalia.tsv",
        where={**AA_MODEL, "aa": "C"},
        covariates=2,  # log10 body mass, fourfold-degenerate base composition
        published_r=None,
        published_what="not read: the publisher answers 403 here and there is no PubMed Central copy; the abstract gives no effect",
        beside=[{**AA_MODEL, "model": "mass", "aa": "C"}, {**AA_MODEL, "method": "mixed", "model": "mass", "aa": "C"}],
        ancestry_pair=({**AA_MODEL, "model": "mass", "aa": "C"}, {**AA_MODEL, "method": "mixed", "model": "mass", "aa": "C"}),
    ),
    Claim(
        key="methionine",
        claim="Methionine content falls with lifespan",
        source="Aledo, Li, de Magalhaes et al. 2011, Aging Cell 10:198-207 (ref. 31)",
        table="aa_pgls.Mammalia.tsv",
        where={**AA_MODEL, "aa": "M"},
        covariates=2,
        published_r=None,
        published_what="not read: the publisher answers 403 here, Europe PMC records it as not open access; the abstract gives no effect",
        beside=[{**AA_MODEL, "model": "mass", "aa": "M"}, {**AA_MODEL, "method": "mixed", "model": "mass", "aa": "M"}],
        ancestry_pair=({**AA_MODEL, "model": "mass", "aa": "M"}, {**AA_MODEL, "method": "mixed", "model": "mass", "aa": "M"}),
    ),
    Claim(
        key="threonine",
        claim="Threonine content rises with lifespan (reported in the transmembrane regions of primates)",
        source="Kitazoe, Kishino, Hasegawa et al. 2008, PLoS One 3:e3343 (ref. 33)",
        table="aa_pgls.Mammalia.tsv",
        where={**AA_MODEL, "aa": "T"},
        covariates=2,
        published_r=0.492,
        published_what="R = 0.492 (p = 0.025) under PGLS between threonine content and log(maximum lifespan) in 20 primates and a tree shrew, all sites of the 12 proteins, body mass not in the model (Table 3); R = 0.439 over the hydrophobic sites alone",
        beside=[{**AA_MODEL, "model": "mass", "aa": "T"}, {**AA_MODEL, "method": "mixed", "model": "mass", "aa": "T"}],
        caveat="the published claim is about the transmembrane sites of 20 primates and this test is mammal-wide over every site, so the two are not the same quantity",
        ancestry_pair=({**AA_MODEL, "model": "mass", "aa": "T"}, {**AA_MODEL, "method": "mixed", "model": "mass", "aa": "T"}),
    ),
    Claim(
        key="rate",
        claim="The rate at which the mitochondrial proteins evolve falls with longevity",
        source="Galtier, Blier and Nabholz 2009, Mitochondrion 9:51-57 (ref. 16)",
        table="rates.tsv",
        where={"class": "Mammalia", "gene": "CONCAT", "normalisation": "dN_raw", "includes_saturated": True},
        covariates=0,  # unused: a contrast regression through the origin spends one parameter, df = n - 1
        published_r=None,
        published_what="not read: the publisher's link resolves to an empty stub and no open copy was found from here; the abstract gives no effect",
        beside=[
            {"class": "Aves", "gene": "CONCAT", "normalisation": "dN_raw", "includes_saturated": True},
            {"class": "Mammalia", "gene": "CONCAT", "normalisation": "dNdS", "includes_saturated": True},
            {"class": "Mammalia", "gene": "CONCAT", "normalisation": "dS_per_myr", "includes_saturated": True},
            {"class": "Mammalia", "gene": "CONCAT", "normalisation": "dS_mass_adj", "includes_saturated": True},
            {"class": "Mammalia", "gene": "CYTB", "normalisation": "dN_raw", "includes_saturated": True},
        ],
        caveat="H7 measures these rates by Nei-Gojobori counting, and its synonymous distance exceeds 1 in 24.1 % of the pairs, so the test can be biased towards the null (the plan's third reading rule)",
    ),
    Claim(
        key="inverted_repeats",
        claim="Inverted repeats correlate with lifespan",
        source="Yang, Seluanov and Gorbunova 2013, PLoS One 8:e73318 (ref. 18)",
        table="motif_pgls.tsv",
        where={"class": "Mammalia", "subset": "all_records", "feature": "inverted_repeats_total"},
        covariates=2,
        published_r=-0.34,
        published_what="Pearson r = -0.55 across 202 mammals, and r = -0.34 (p = 7.2e-7) on their own contrasts over a taxonomy with equal branch lengths (Table 1 and its note); -0.21 for Chordata",
        beside=[{"class": "Mammalia", "subset": "all_records", "feature": "inverted_repeats_major_arc"}],
    ),
)

# A contrast regression through the origin spends one degree of freedom, not two: `covariates = -1` would be
# the literal bookkeeping, and this constant says it once instead.
THROUGH_ORIGIN = {"rates.tsv"}


def detectable_t(df: int, alpha: float = ALPHA, power: float = POWER) -> float:
    """The t statistic at which a two-sided test of size `alpha` rejects with probability `power`."""
    return float(stats.t.ppf(1 - alpha / 2, df) + stats.t.ppf(power, df))


def partial_r(t: float, df: int) -> float:
    """The partial correlation a t statistic on `df` degrees of freedom stands for."""
    return float(t / math.sqrt(t * t + df))


def detectable_r(df: int, alpha: float = ALPHA, power: float = POWER) -> float:
    """The smallest partial correlation detectable at `power`, in the units `partial_r` returns."""
    return partial_r(detectable_t(df, alpha, power), df)


def r_interval(r: float, df: int, level: float = 0.95) -> tuple[float, float]:
    """Fisher's z interval on a partial correlation with `df` residual degrees of freedom."""
    if df <= 1 or not math.isfinite(r) or abs(r) >= 1:
        return (float("nan"), float("nan"))
    z = math.atanh(r)
    half = stats.norm.ppf(1 - (1 - level) / 2) / math.sqrt(df - 1)
    return (float(math.tanh(z - half)), float(math.tanh(z + half)))


def degrees_of_freedom(n: int, covariates: int, through_origin: bool) -> int:
    """The residual degrees of freedom of the model that produced a row."""
    return n - 1 if through_origin else n - 2 - covariates


def read_row(path: Path, where: dict[str, object]) -> pd.Series:
    """The one row of a table that matches `where`; a match that is not unique is a bug, not a result."""
    d = pd.read_csv(path, sep="\t")
    mask = pd.Series(True, index=d.index)
    for column, value in where.items():
        if column not in d.columns:
            raise KeyError(f"{path.name} has no column {column!r}; it has {list(d.columns)}")
        mask &= d[column] == value
    hit = d[mask]
    if len(hit) != 1:
        raise ValueError(f"{path.name}: {where} matches {len(hit)} rows, and this readout needs exactly one")
    return hit.iloc[0]


def verdict(low: float, high: float, det_r: float, published_r: float | None,
            caveat: str = "", ancestry_disagrees: bool = False) -> str:
    """The plan's four reading rules (REVIEW_ANALYSES_PLAN.md B3, repeated in H51).

    The third and fourth rules say "inconclusive whatever the power", so they are tested before the two
    that read the power; a claim whose published effect we have not read gets no verdict at all.
    """
    if published_r is None:
        return "effect not read: no verdict"
    if caveat:
        return f"inconclusive: {caveat}"
    if ancestry_disagrees:
        return "inconclusive: the answer depends on how shared ancestry is modelled, and both answers are given"
    if abs(published_r) < det_r:
        return "inconclusive: the published effect is below what this test can see at 80 % power"
    if low <= published_r <= high:
        return "inconclusive: the test has the power, and its own interval still covers the published effect"
    return "not detected, with power: the published effect is larger than the smallest this test can see, and our interval excludes it"


def ancestry_disagrees(run: Path, claim: Claim) -> bool:
    """The fourth reading rule: do the two models of ancestry disagree about significance for this claim?"""
    if claim.ancestry_pair is None:
        return False
    a, b = (read_row(run / claim.table, where) for where in claim.ancestry_pair)
    return (float(a["p"]) < ALPHA) != (float(b["p"]) < ALPHA)


def rows_for(run: Path, claim: Claim) -> list[dict[str, object]]:
    """One output row for the claim's own test, then one for each test the entry names beside it."""
    out: list[dict[str, object]] = []
    disagrees = ancestry_disagrees(run, claim)
    for i, where in enumerate([claim.where, *claim.beside]):
        row = read_row(run / claim.table, where)
        n = int(row["n"])
        df = degrees_of_freedom(n, claim.covariates, claim.table in THROUGH_ORIGIN)
        t = float(row["t"])
        r = partial_r(t, df)
        low, high = r_interval(r, df)
        det = detectable_r(df)
        primary = i == 0
        out.append({
            "claim": claim.claim if primary else "",
            "key": claim.key,
            "role": "the test that answers it" if primary else "beside it",
            "table": claim.table,
            "row": ", ".join(f"{k}={v}" for k, v in where.items()),
            "n": n,
            "df": df,
            "slope": float(row["slope"]) if "slope" in row else float("nan"),
            "se": float(row["se"]) if "se" in row else float("nan"),
            "t": t,
            "p": float(row["p"]),
            "our_r": r,
            "our_r_low": low,
            "our_r_high": high,
            "detectable_r_80": det,
            "published_r": claim.published_r if primary else None,
            "published_effect": claim.published_what if primary else "",
            "source": claim.source if primary else "",
            "ancestry_models_disagree": ("yes" if disagrees else "no") if primary and claim.ancestry_pair else "",
            "verdict": verdict(low, high, det, claim.published_r, claim.caveat, disagrees) if primary else "",
        })
    return out


def table(run: Path) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for claim in CLAIMS:
        rows.extend(rows_for(run, claim))
    return pd.DataFrame(rows)


def main(run: Path, out: Path, also: Path | None = None) -> pd.DataFrame:
    """Write the power table of the retested relationships, and, with `also`, the same from a second run."""
    res = table(run)
    out.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(out, sep="\t", index=False, float_format="%.4g")
    print(res[["key", "role", "n", "df", "our_r", "our_r_low", "our_r_high", "detectable_r_80", "verdict"]]
          .to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    if also is not None:
        other = table(also)
        primary = res[res.role == "the test that answers it"].set_index("key")
        second = other[other.role == "the test that answers it"].set_index("key")
        for key in primary.index:
            a, b = primary.loc[key], second.loc[key]
            if abs(float(a.our_r) - float(b.our_r)) > 5e-4 or int(a.n) != int(b.n):
                print(f"differs between the two runs, {key}: r {a.our_r:.4g} on {a.n} against {b.our_r:.4g} on {b.n}")
            else:
                print(f"same on both runs, {key}: r {a.our_r:.4g} on {a.n}")
    return res
