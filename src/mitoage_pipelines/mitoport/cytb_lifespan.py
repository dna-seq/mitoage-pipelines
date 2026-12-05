"""H42: does cytochrome b's own relative rate track lifespan?

H41 found that four unrelated nuclear protein groups all slope negative with lifespan when scored against
the "mt III" series, the cytosolic controls among them. Those controls touch nothing mitochondrial, so the
pattern cannot be mito-nuclear coupling. Complex III's only mitochondrial subunit is cytochrome b, so all
four scores share exactly one factor: CYTB's rate relative to the mitochondrial mean. This module regresses
that factor on lifespan by itself.

The quantity is `erc`'s own, not a new one: H41's `zmt` for complex III is the standardised rank of

    r(s) = log10( M[MT-CYTB](s) / mtmean(s) )

taken over the same branch set (`erc`'s `ok` mask). `check_decomposition` is run against `erc.tsv` here too,
for provenance: it proves this module reads the same branch matrix H5 and H41 read, rather than a lookalike.

The thirteen ratios g/mtmean average to exactly 1 on every branch by construction, so the thirteen genes
cannot all slope the same way with lifespan. That is what makes "CYTB slopes negative" a statement about
cytochrome b at all, and it is why the other twelve are reported as a panel beside it.

The reading was fixed in docs/HYPOTHESES.md (H42) before this file was written, including a positive control
that can fail, stated against body mass rather than lifespan so that the relationship under test is not used
to check itself: the overall mitochondrial rate against the nuclear background must slope negative with mass.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

from ..longevity.pgls import gls, nll
from .coupling_lifespan import check_decomposition, contributions, rate_matrix, subset_covariance

PRIMARY_GENE = "MT-CYTB"
PRIMARY = f"{PRIMARY_GENE} / mt mean"
CONTROL = "mt mean / nuclear background"


def ratio_table(genes_file: Path, bl_dir: Path) -> tuple[pd.DataFrame, list, list]:
    """log10 rate ratios per used branch: each mt gene over the mt mean, plus the control and two extras.

    Returns the frame, the used branch keys in the frame's row order, and the mitochondrial gene names.
    """
    M, keys, _groups, _ctrl, bg, mtmean, ok = rate_matrix(genes_file, bl_dir)
    mt = sorted(g for g in M.columns if g.startswith("MT-"))
    if PRIMARY_GENE not in mt:
        raise ValueError(
            f"{PRIMARY_GENE} has no branch lengths under {bl_dir}; the mitochondrial genes present are "
            f"{mt}. H42 is a test of cytochrome b and must not fall back to another gene.")
    used = [k for k, flag in zip(keys, ok) if flag]
    sub, bgs, mtm = M.loc[ok].reset_index(drop=True), bg[ok].reset_index(drop=True), mtmean[ok].reset_index(drop=True)

    cols = {f"{g} / mt mean": sub[g] / mtm for g in mt}
    linear = pd.DataFrame(cols)
    # The defining constraint of the panel, asserted rather than trusted: the thirteen ratios average to 1
    # on every branch, so they cannot all move the same way with lifespan.
    off = float(np.abs(linear.mean(axis=1) - 1.0).max())
    if off > 1e-9:
        raise ValueError(f"the {len(mt)} ratios g/mtmean do not average to 1 per branch (worst {off:.3g}); "
                         "the panel's compositional constraint does not hold and the reading assumes it")
    print(f"{len(mt)} mitochondrial genes; the ratios average to 1 per branch to {off:.2g}")

    others = [g for g in mt if g != PRIMARY_GENE]
    cols[CONTROL] = mtm / bgs
    cols[f"{PRIMARY_GENE} / nuclear background"] = sub[PRIMARY_GENE] / bgs
    cols[f"{PRIMARY_GENE} / mt mean, leave-one-out"] = sub[PRIMARY_GENE] / sub[others].mean(axis=1)

    frame = pd.DataFrame(cols)
    bad = int((~np.isfinite(frame.to_numpy())).sum() + (frame.to_numpy() <= 0).sum())
    if bad:
        raise ValueError(f"{bad} rate ratios are zero, negative or not finite, so log10 is undefined for "
                         "them. A zero branch length is a real feature of the trees, not noise to drop; "
                         "decide what it means before reading a slope.")
    return np.log10(frame), used, mt


def species_rows(frame: pd.DataFrame, used: list) -> pd.DataFrame:
    """One row per species with a terminal branch, slugs normalised to the hyphens the traits use."""
    rows = []
    for i, k in enumerate(used):
        if len(k) != 1:
            continue
        row = {"slug": next(iter(k)).replace("_", "-")}
        row.update({c: float(frame.iloc[i][c]) for c in frame.columns})
        rows.append(row)
    return pd.DataFrame(rows)


def regress(d: pd.DataFrame, C: np.ndarray, column: str) -> dict:
    """PGLS of one column on log10 lifespan and log10 mass, Pagel's lambda estimated.

    Both slopes are returned: the lifespan slope is H42's readout, the mass slope is what its positive
    control is read on.
    """
    y = d[column].to_numpy(float)
    X = np.column_stack([np.ones(len(d)), d.ll.to_numpy(float), d.lm.to_numpy(float)])
    lam = float(optimize.minimize_scalar(nll, bounds=(0.0, 1.0), args=(X, y, C), method="bounded").x)
    b, se, df = gls(X, y, C, lam)
    out = {"score": column, "n": len(d), "lambda": lam}
    for name, j in (("lifespan", 1), ("mass", 2)):
        t = b[j] / se[j]
        half = stats.t.ppf(0.975, df) * se[j]
        out |= {f"slope_{name}": b[j], f"se_{name}": se[j], f"p_{name}": 2 * stats.t.sf(abs(t), df),
                f"lo_{name}": b[j] - half, f"hi_{name}": b[j] + half}
    return out


def main(genes_file: Path, bl_dir: Path, erc_file: Path, composition: Path, tree_file: Path,
         out: Path, quality_file: Path | None = None) -> None:
    """`out` is the table to write."""
    out.parent.mkdir(parents=True, exist_ok=True)

    frame, used, mt = ratio_table(genes_file, bl_dir)
    contrib, _ = contributions(genes_file, bl_dir)
    check_decomposition(contrib, erc_file)          # provenance: the same matrix H5 and H41 read

    scores = species_rows(frame, used)
    print(f"{len(scores)} species have a terminal branch in the matrix")

    traits = pd.read_csv(composition, sep="\t")[["slug", "ll", "lm"]]
    if quality_file is not None:
        okq = set(quality_file.read_text().split())
        traits = traits[traits.slug.isin(okq)]
        print(f"lifespan of high or acceptable quality: {len(traits)} species in the trait table")

    tree = Phylo.read(tree_file, "newick")
    on_tree = {t.name for t in tree.get_terminals()}
    d = scores.merge(traits, on="slug").dropna(subset=["ll", "lm"])
    d = d[d.slug.isin(on_tree)].reset_index(drop=True)
    print(f"species with a score, a usable lifespan, a mass and a tip on the tree: {len(d)} of {len(scores)}")
    if len(d) < 10:
        raise ValueError(
            f"only {len(d)} of {len(scores)} species carry a score, a lifespan, a mass and a tip. This is a "
            f"naming or coverage failure, not a result: the scores are named like {sorted(scores.slug)[:2]} "
            f"and the traits like {sorted(traits.slug)[:2]}.")

    C = subset_covariance(tree.root, {s: i for i, s in enumerate(d.slug)})
    rows = [regress(d, C, c) for c in frame.columns]
    res = pd.DataFrame(rows)

    ctrl = res[res.score == CONTROL].iloc[0]
    passed = bool(ctrl.slope_mass < 0 and ctrl.p_mass < 0.05)
    print(f"\npositive control: {CONTROL} against log10 adult mass, slope {ctrl.slope_mass:+.4g}, "
          f"p = {ctrl.p_mass:.4g} over {int(ctrl.n)} species")
    print("the positive control PASSES" if passed else
          "the positive control FAILS: by H42's reading no lifespan number is read")

    panel = [f"{g} / mt mean" for g in mt]
    res["in_panel"] = res.score.isin(panel)
    res["q_lifespan"] = np.nan
    res.loc[res.in_panel, "q_lifespan"] = multipletests(
        res.loc[res.in_panel, "p_lifespan"], method="fdr_bh")[1]
    res["is_primary"] = res.score == PRIMARY
    res["is_control"] = res.score == CONTROL
    res["control_passed"] = passed
    res = res.sort_values(["in_panel", "p_lifespan"], ascending=[False, True])
    res.to_csv(out, sep="\t", index=False, float_format="%.5f")

    print(f"\nlifespan slope with mass in the model ({'READ' if passed else 'NOT READ: the control failed'}):")
    print(res[["score", "n", "lambda", "slope_lifespan", "se_lifespan", "p_lifespan", "q_lifespan",
               "lo_lifespan", "hi_lifespan"]].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    same = res[res.in_panel & (res.score != PRIMARY) & (res.p_lifespan < 0.05)]
    prim = res[res.is_primary].iloc[0]
    same_sign = same[np.sign(same.slope_lifespan) == np.sign(prim.slope_lifespan)]
    print(f"\nof the {len(panel) - 1} other mitochondrial genes, {len(same)} reach p < 0.05 and "
          f"{len(same_sign)} do so with the same sign as {PRIMARY_GENE}"
          + (f": {', '.join(same_sign.score)}" if len(same_sign) else ""))
