"""H45: does the lifespan-related rate signal in the cytosolic control set survive absolute measurement?

H41 found, against the cytochrome b series, that the cytosolic control proteins slope hardest with lifespan
(-1.43, p = 0.0012). Those proteins touch nothing mitochondrial, so that is not mito-nuclear coupling; it
reads like a genome-wide rate-longevity relationship being treated as contamination. But every number there
is a ratio against one gene's series, and a ratio can manufacture a correlation when its denominator moves.

The confound this module exists to handle, named in the entry before the code: **a terminal branch length is
rate times time**, and species differ in how long ago they split from their sister, so an "absolute branch
length" is not a rate. Two normalisations are computed, both pre-specified in docs/HYPOTHESES.md (H45):

  (A) time-controlled:   branch length / that terminal branch's duration in the dated tree
  (B) broad denominator: branch length / that species' mean branch length over every protein in the matrix

(A) is the real test. (B) keeps H41's ratio form with a denominator of 101 proteins instead of one, so a
moving denominator is diluted rather than removed, and the two together say whether the denominator was
the signal.

The positive control can fail and is read before anything else: across the nuclear proteins the **mass**
slope must be negative (the established decline of substitution rate with body size). H42 hit exactly this
control on the mitochondrial side of this same matrix and could read nothing; if it fails here, no lifespan
number is read.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

from .. import genes as gene_lists
from ..longevity.pgls import gls, nll
from .coupling_lifespan import CONTROL, rate_matrix, subset_covariance

NORMALISATIONS = ("time_controlled", "broad_denominator")


def terminal_durations(tree_file: Path) -> dict[str, float]:
    """Each tip's own branch duration in the dated tree, by slug with hyphens.

    This is the time half of `rate = length / time`. A tip whose branch has no length, or zero length,
    is returned as-is and dropped later with its reason said out loud, never silently.
    """
    tree = Phylo.read(str(tree_file), "newick")
    return {t.name.replace("_", "-"): (0.0 if t.branch_length is None else float(t.branch_length))
            for t in tree.get_terminals()}


def rate_frames(genes_file: Path, bl_dir: Path, tree_file: Path) -> tuple[dict[str, pd.DataFrame], list[str], list[str]]:
    """One frame per normalisation: rows are species with a terminal branch, columns are proteins.

    Returns the frames, the cytosolic control proteins and the mitochondrial genes.
    """
    M, keys, groups, ctrl, _bg, _mtmean, ok = rate_matrix(genes_file, bl_dir,
                                                          gene_lists.groups_with_complexes_i_and_v())
    proteins = list(M.columns)
    mt = sorted(g for g in proteins if g.startswith("MT-"))
    cyto = [g for g in ctrl if g in proteins]
    if not cyto or not mt:
        raise ValueError(f"the matrix has {len(cyto)} cytosolic controls and {len(mt)} mitochondrial genes; "
                         "H45 compares the two sets and cannot run with either empty")

    rows, slugs = [], []
    for i, k in enumerate(keys):
        if len(k) != 1 or not ok[i]:
            continue
        slugs.append(next(iter(k)).replace("_", "-"))
        rows.append(M.iloc[i][proteins].to_numpy(float))
    raw = pd.DataFrame(rows, columns=proteins, index=slugs)
    print(f"proteins {len(proteins)} (mitochondrial {len(mt)}, cytosolic controls {len(cyto)}); "
          f"terminal branches used {len(raw)}")

    nonpositive = int((raw.to_numpy() <= 0).sum())
    if nonpositive:
        print(f"WARNING: {nonpositive} branch length(s) are zero or negative; the species holding them are "
              "dropped per protein, not repaired, and the per-protein n below says how many were used")

    durations = terminal_durations(tree_file)
    missing = [s for s in raw.index if s not in durations]
    if missing:
        print(f"WARNING: {len(missing)} species have no tip in the dated tree ({missing[:3]}); "
              "normalisation (A) cannot be computed for them and they are dropped from it")
    dur = pd.Series({s: durations.get(s, np.nan) for s in raw.index})
    dur[dur <= 0] = np.nan

    frames = {"time_controlled": raw.div(dur, axis=0),
              "broad_denominator": raw.div(raw.mean(axis=1), axis=0)}
    for name, f in frames.items():
        f[f <= 0] = np.nan
        frames[name] = np.log10(f)
    return frames, cyto, mt


def regress(d: pd.DataFrame, C: np.ndarray, column: str) -> dict:
    """PGLS of one protein's log10 rate on log10 lifespan and log10 mass, Pagel's lambda estimated."""
    use = d[d[column].notna()]
    if len(use) < 10:
        return {"protein": column, "n": len(use), "refused": "fewer than 10 species with a rate"}
    idx = [d.index.get_loc(i) for i in use.index]
    Cs = C[np.ix_(idx, idx)]
    y = use[column].to_numpy(float)
    X = np.column_stack([np.ones(len(use)), use.ll.to_numpy(float), use.lm.to_numpy(float)])
    lam = float(optimize.minimize_scalar(nll, bounds=(0.0, 1.0), args=(X, y, Cs), method="bounded").x)
    b, se, df = gls(X, y, Cs, lam)
    out = {"protein": column, "n": len(use), "lambda": lam, "refused": ""}
    for name, j in (("lifespan", 1), ("mass", 2)):
        t = b[j] / se[j]
        out |= {f"slope_{name}": b[j], f"se_{name}": se[j], f"p_{name}": 2 * stats.t.sf(abs(t), df)}
    return out


def one_sided_below_zero(slopes: np.ndarray) -> tuple[float, float]:
    """Wilcoxon signed-rank, one-sided, that the slopes sit below zero. Returns (median, p)."""
    slopes = np.asarray([s for s in slopes if np.isfinite(s)], dtype=float)
    if len(slopes) < 6:
        return float(np.median(slopes)) if len(slopes) else float("nan"), float("nan")
    return float(np.median(slopes)), float(stats.wilcoxon(slopes, alternative="less").pvalue)


def main(genes_file: Path, bl_dir: Path, composition: Path, tree_file: Path, out: Path,
         quality_file: Path | None = None) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    frames, cyto, mt = rate_frames(genes_file, bl_dir, tree_file)

    traits = pd.read_csv(composition, sep="\t")
    traits = traits[["slug", "max_longevity_years", "adult_weight_g"]].dropna()
    if quality_file is not None and Path(quality_file).exists():
        keep = {ln.strip() for ln in Path(quality_file).read_text().splitlines() if ln.strip()}
        traits = traits[traits.slug.isin(keep)]
        print(f"lifespan of high or acceptable quality: {len(traits)} species in the trait table")

    results, summaries = [], []
    for norm, frame in frames.items():
        d = frame.join(traits.set_index("slug"), how="inner")
        d = d[d.max_longevity_years.gt(0) & d.adult_weight_g.gt(0)].copy()
        d["ll"] = np.log10(d.max_longevity_years)
        d["lm"] = np.log10(d.adult_weight_g)
        tree = Phylo.read(str(tree_file), "newick")
        on_tree = {t.name for t in tree.get_terminals()}
        d = d[d.index.isin(on_tree)]
        if len(d) < 10:
            raise ValueError(
                f"only {len(d)} species carry a rate, a lifespan, a mass and a tip on the dated tree. That "
                f"is a naming or coverage failure, not a result: the rates are named like "
                f"{sorted(frame.index)[:2]} and the tree's tips like {sorted(on_tree)[:2]}.")
        print(f"\n== {norm}: {len(d)} species with a rate, a lifespan, a mass and a tip")
        C = subset_covariance(tree.root, {s: i for i, s in enumerate(d.index)})
        rows = [regress(d, C, p) for p in frames[norm].columns]
        r = pd.DataFrame(rows)
        r["normalisation"] = norm
        r["group"] = ["mitochondrial" if p in mt else "cytosolic control" if p in cyto else "other nuclear"
                      for p in r.protein]
        results.append(r)

        nuclear = r[(r.group != "mitochondrial") & r.slope_mass.notna()]
        ctrl_med, ctrl_p = one_sided_below_zero(nuclear.slope_mass.to_numpy())
        cy = r[(r.group == "cytosolic control") & r.slope_lifespan.notna()]
        mtr = r[(r.group == "mitochondrial") & r.slope_lifespan.notna()]
        cy_med, cy_p = one_sided_below_zero(cy.slope_lifespan.to_numpy())
        mt_med, mt_p = one_sided_below_zero(mtr.slope_lifespan.to_numpy())
        rank_p = (float(stats.mannwhitneyu(cy.slope_lifespan, mtr.slope_lifespan, alternative="less").pvalue)
                  if len(cy) and len(mtr) else float("nan"))
        summaries.append({"normalisation": norm, "n_species": len(d),
                          "control_mass_median": ctrl_med, "control_mass_p": ctrl_p,
                          "control_passed": bool(np.isfinite(ctrl_p) and ctrl_p < 0.05),
                          "cytosolic_median": cy_med, "cytosolic_p": cy_p, "n_cytosolic": len(cy),
                          "mitochondrial_median": mt_med, "mitochondrial_p": mt_p, "n_mitochondrial": len(mtr),
                          "cytosolic_below_mitochondrial_p": rank_p})

    res = pd.concat(results, ignore_index=True)
    summary = pd.DataFrame(summaries)
    readable = summary.control_passed.to_numpy()
    summary["cytosolic_p_holm"] = np.nan
    if readable.any():
        summary.loc[readable, "cytosolic_p_holm"] = multipletests(
            summary.loc[readable, "cytosolic_p"], method="holm")[1]

    res.to_csv(out, sep="\t", index=False, float_format="%.6g")
    summary.to_csv(out.with_name(out.stem + "_summary.tsv"), sep="\t", index=False, float_format="%.6g")
    print("\npositive control (nuclear mass slopes below zero) and the primaries:")
    print(summary.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    for row in summary.itertuples():
        print(f"\n--- {row.normalisation}")
        if not row.control_passed:
            print(f"the positive control FAILS (nuclear mass slopes, median {row.control_mass_median:.4g}, "
                  f"p = {row.control_mass_p:.4g}). By H45's rule, NOT ASSESSED: no lifespan number is read. "
                  f"The value, printed so the rule is not mistaken for suppression: cytosolic median "
                  f"{row.cytosolic_median:.4g}, p = {row.cytosolic_p:.4g}.")
            continue
        verdict = ("below zero" if row.cytosolic_p_holm < 0.05 else "NOT distinguishable from zero")
        print(f"control passed (mass median {row.control_mass_median:.4g}, p = {row.control_mass_p:.4g}). "
              f"Cytosolic lifespan slopes: median {row.cytosolic_median:.4g}, p = {row.cytosolic_p:.4g}, "
              f"Holm {row.cytosolic_p_holm:.4g} -- {verdict}. "
              f"Mitochondrial: median {row.mitochondrial_median:.4g}, p = {row.mitochondrial_p:.4g}. "
              f"Cytosolic below mitochondrial: p = {row.cytosolic_below_mitochondrial_p:.4g}.")
    print(f"\nwrote {out} and {out.with_name(out.stem + '_summary.tsv')}")
