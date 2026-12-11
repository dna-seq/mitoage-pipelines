"""H46: is complex I's terminal coupling absent, or only unmeasurable on short branches?

H43 found complex I's nuclear subunits following their own mitochondrial genes over 80 branches
(median +0.12 against the cytosolic controls, p = 0.0032); H44 found the same test failing over the 46
terminal branches of a matrix built for complex I (p = 0.7902) — on a matrix that is demonstrably sound,
because complex IV recovers on it at p = 0.0004. `docs/THEORIES.md` theory 4 says the difference is how
much substitution a branch carries: a coupling score is a correlation of two rates, and a correlation of
two noisy rates is attenuated towards zero. If that is the whole story, the signal should reappear on the
terminal branches that carry the most substitution.

**Nothing new is measured.** The per-species scores are H44's own — the per-branch decomposition of H5's
rate-covariation correlation, which `check_decomposition` must still reproduce from `erc.tsv` over all 46
species before any subset is read. The subsets select rows of that table; they never recompute it. A
recomputation would restandardise the z-ranks within each half and silently ask a different question.

The one quantity this module adds is each species' **substitution load**: the mean of its raw terminal
branch lengths over the proteins of the matrix, which is the denominator of H45's normalisation (B).

The reading is fixed in docs/HYPOTHESES.md (H46) before this file was written:

- The positive control is complex IV on the same subset, and **a subset whose control fails is NOT
  ASSESSED**: no complex I number is read from it. A failure on the long half means the subset is too
  small to carry the test, not that the coupling is absent.
- Holm over the two subset tests that have a readable control.
- Step 1's Spearman is descriptive and reported uncorrected, labelled so.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from .. import genes as gene_lists
from .complexes_lifespan import NUCLEAR_OF, check_control_is_clean, series_for, wilcoxon_control
from .coupling_lifespan import CONTROL, check_decomposition, contributions, rate_matrix, species_scores

#: Which complex is under test, and which is the positive control. The control is complex IV because H44
#: established it passes on this very matrix (p = 0.0004); any other choice would need its own evidence.
UNDER_TEST = "I"
CONTROL_COMPLEX = "IV"
SPLITS = ("long", "short")


def substitution_load(genes_file: Path, bl_dir: Path,
                      groups: dict[str, list[str]] | None = None) -> pd.Series:
    """Each species' mean raw terminal branch length over the matrix's proteins, by slug with hyphens.

    This is the quantity the split is made on. It is read from the same `rate_matrix` the scores come
    from, so a species can never be in one and not the other, and it is *not* divided by anything: the
    question is how much substitution the branch carries, not how fast it ran.
    """
    M, keys, _groups, _ctrl, _bg, _mtmean, ok = rate_matrix(genes_file, bl_dir, groups)
    rows = {}
    for i, k in enumerate(keys):
        if len(k) != 1 or not ok[i]:
            continue
        vals = M.iloc[i].to_numpy(dtype=float)
        vals = vals[np.isfinite(vals)]
        rows[next(iter(k)).replace("_", "-")] = float(vals.mean()) if len(vals) else np.nan
    load = pd.Series(rows, name="substitution_load")
    bad = int(load.isna().sum())
    if bad:
        print(f"WARNING: {bad} species have no finite branch length in the matrix and cannot be split; "
              "they are dropped from the subsets with this reason, not repaired")
    return load


def split_by_load(load: pd.Series) -> dict[str, list[str]]:
    """The species of the longest and the shortest half, by substitution load.

    An odd count puts the extra species in the *long* half, and a tie at the median is broken by the
    slug so the split is the same on every machine. The two halves are disjoint by construction, which
    the caller checks rather than assumes.
    """
    ordered = load.dropna().sort_values(ascending=False)
    ordered = ordered.reindex(sorted(ordered.index, key=lambda s: (-ordered[s], s)))
    half = (len(ordered) + 1) // 2
    return {"long": list(ordered.index[:half]), "short": list(ordered.index[half:])}


def read_subset(scores: pd.DataFrame, slugs: list[str], name: str) -> dict:
    """Complex I's control and complex IV's on one subset of species.

    Returns one row. `readable` is complex IV's verdict and nothing else: it is read first, and when it
    fails the complex I figures are still returned so the rule cannot be mistaken for suppression.
    """
    sub = scores[scores.slug.isin(slugs)]
    if len(sub) < 10:
        raise ValueError(f"subset '{name}' has {len(sub)} species with a score; below 10 the paired "
                         "Wilcoxon is not read at all, and an empty subset is a join failure, not a result")
    ctrl = wilcoxon_control(sub, CONTROL_COMPLEX)
    test = wilcoxon_control(sub, UNDER_TEST)
    return {"subset": name, "n": len(sub),
            "control_complex": CONTROL_COMPLEX, "control_p": ctrl["p_control"],
            "control_median": ctrl["median_primary"], "control_vs": ctrl["median_control"],
            "readable": ctrl["control_passed"],
            "test_complex": UNDER_TEST, "test_p": test["p_control"],
            "test_median": test["median_primary"], "test_vs": test["median_control"]}


def load_correlations(scores: pd.DataFrame, load: pd.Series) -> pd.DataFrame:
    """Step 1: Spearman of each group's per-species coupling score against the substitution load.

    Descriptive, uncorrected and labelled so in the output, as H46 registers.
    """
    joined = scores.set_index("slug").join(load, how="inner")
    rows = []
    for col in [c for c in scores.columns if c != "slug"]:
        pair = joined[[col, "substitution_load"]].dropna()
        if len(pair) < 10:
            rows.append({"score": col, "n": len(pair), "rho": np.nan, "p": np.nan,
                         "refused": "fewer than 10 species"})
            continue
        rho, p = stats.spearmanr(pair[col], pair.substitution_load)
        rows.append({"score": col, "n": len(pair), "rho": float(rho), "p": float(p),
                     "refused": ""})
    return pd.DataFrame(rows).sort_values("p")


def main(genes_file: Path, bl_dir: Path, erc_file: Path, out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    groups_in = gene_lists.groups_with_complexes_i_and_v()
    series = series_for((UNDER_TEST, CONTROL_COMPLEX))

    _M, _keys, groups, ctrl, _bg, _mtmean, _ok = rate_matrix(genes_file, bl_dir, groups_in)
    check_control_is_clean(groups, ctrl, (UNDER_TEST,))
    print(f"cytosolic control group: {len(ctrl)} proteins, none of them under test")

    frame, used = contributions(genes_file, bl_dir, groups_in, series)
    check_decomposition(frame, erc_file)   # over all species, before any subset is taken
    scores = species_scores(frame, used)
    load = substitution_load(genes_file, bl_dir, groups_in)
    print(f"{len(scores)} species have a terminal branch; {int(load.notna().sum())} have a substitution load")

    halves = split_by_load(load)
    overlap = set(halves["long"]) & set(halves["short"])
    if overlap:
        raise ValueError(f"the two halves share {len(overlap)} species ({sorted(overlap)[:3]}); the split "
                         "is not a split and nothing below can be read")
    print(f"substitution load: long half {len(halves['long'])} species "
          f"({load[halves['long']].min():.4g} and up), short half {len(halves['short'])} "
          f"(up to {load[halves['short']].max():.4g})")

    corr = load_correlations(scores, load)
    print("\nstep 1, descriptive and uncorrected: coupling score against substitution load")
    print(corr.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    rows = [read_subset(scores, halves[name], name) for name in SPLITS]
    rows.append(read_subset(scores, list(load.dropna().index), "all"))
    res = pd.DataFrame(rows)

    # Holm over the two halves only; "all" is H44's own reading, already published, and is not re-counted.
    res["test_p_holm"] = np.nan
    readable = res.readable.to_numpy() & res.subset.isin(SPLITS).to_numpy()
    if readable.any():
        res.loc[readable, "test_p_holm"] = multipletests(res.loc[readable, "test_p"], method="holm")[1]

    corr.to_csv(out.with_name(out.stem + "_load.tsv"), sep="\t", index=False, float_format="%.5g")
    res.to_csv(out, sep="\t", index=False, float_format="%.5g")
    print("\nstep 2, by subset (the control is read first):")
    print(res.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    for row in res.itertuples():
        if row.subset == "all":
            continue
        if not row.readable:
            print(f"\n{row.subset} half ({row.n} species): the positive control FAILS "
                  f"(complex {CONTROL_COMPLEX}, p = {row.control_p:.4g}). By H46's rule, NOT ASSESSED: the "
                  f"subset is too small to carry the test. Printed so the rule is not mistaken for "
                  f"suppression: complex {UNDER_TEST} p = {row.test_p:.4g}, medians {row.test_median:.4g} "
                  f"against {row.test_vs:.4g}.")
            continue
        verdict = ("complex I's coupling IS present here" if row.test_p_holm < 0.05
                   else "complex I's coupling is NOT detected here")
        print(f"\n{row.subset} half ({row.n} species): control passed (complex {CONTROL_COMPLEX}, "
              f"p = {row.control_p:.4g}, medians {row.control_median:.4g} against {row.control_vs:.4g}). "
              f"Complex {UNDER_TEST}: p = {row.test_p:.4g}, Holm {row.test_p_holm:.4g}, medians "
              f"{row.test_median:.4g} against {row.test_vs:.4g} -- {verdict}.")
    print(f"\nwrote {out} and {out.with_name(out.stem + '_load.tsv')}")
