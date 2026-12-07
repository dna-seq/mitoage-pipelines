"""H41: does complex IV's mito-nuclear coupling depend on lifespan?

H5 measures, per nuclear protein p and complex cx, the Spearman correlation over branches between p's
relative rate and cx's mitochondrial relative rate. Spearman is Pearson on ranks, so that correlation is
exactly the mean over the used branches of the product of the two standardised ranks:

    c(p, b) = zr[rel_p](b) * zr[mtrel_cx](b),      rho(p, cx) = mean over used branches of c(p, b)

`c` is therefore a branch's own contribution to the number H5 reported, not a quantity invented here, and
`check_decomposition` asserts it against `erc.tsv` rather than trusting the derivation.

A species' coupling score is the median of c(p, s) over the group's proteins at that species' terminal
branch — median, because H5's rerun after the ortholog-folder fix moved 108 of 162 per-protein
correlations, one of them from +0.026 to -0.249, so single proteins have heavy tails.

The score is then regressed on log10 lifespan and log10 adult mass with Pagel's lambda on the dated tree.
The reading was fixed in docs/HYPOTHESES.md (H41) before this file was written, including a positive
control that can fail: complex IV's score must beat the cytosolic controls' across species, or no lifespan
number is read at all.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy import optimize, stats

from .. import genes as gene_lists
from ..longevity.pgls import gls, nll
from .erc import branches

PRIMARY = "complex IV nuclear"
CONTROL = "cytosolic control"
MT_SERIES = {"IV": gene_lists.MT_OF_COMPLEX["IV"], "III": gene_lists.MT_OF_COMPLEX["III"]}


def rate_matrix(genes_file: Path, bl_dir: Path, groups: dict[str, list[str]] | None = None):
    """The branch matrix, groups and `ok` mask exactly as `erc.main` builds them.

    `groups` defaults to `genes.GROUPS`, which is what H5 and H41 ran on. A caller whose matrix carries
    further nuclear groups must pass them (H43 passes complexes I and V): the control group below is
    *every nuclear gene in no group*, so a group left out would silently become part of the control.
    """
    groups = {k: list(v) for k, v in (groups or gene_lists.GROUPS).items()}
    genes = genes_file.read_text().split()
    known = {g for v in groups.values() for g in v}
    groups[CONTROL] = [g for g in genes if not g.startswith("MT-") and g not in known]
    bl = {g: branches(bl_dir / f"{g}.treefile") for g in genes if (bl_dir / f"{g}.treefile").exists()}
    keys = sorted(set.intersection(*[set(b) for b in bl.values()]), key=lambda z: (len(z), sorted(z)))
    M = pd.DataFrame({g: [b[k] for k in keys] for g, b in bl.items()})
    M = M / M.mean()
    ctrl = [g for g in groups[CONTROL] if g in M]
    mt = [g for g in M if g.startswith("MT-")]
    bg, mtmean = M[ctrl].mean(axis=1), M[mt].mean(axis=1)
    ok = (bg > np.quantile(bg, 0.1)) & (mtmean > 0)
    return M, keys, groups, ctrl, bg, mtmean, np.asarray(ok)


def zrank(v: np.ndarray) -> np.ndarray:
    """Ranks standardised to mean 0 and population sd 1, so a mean of products is Spearman's rho."""
    r = stats.rankdata(v)
    return (r - r.mean()) / r.std()


def contributions(genes_file: Path, bl_dir: Path, groups: dict[str, list[str]] | None = None,
                  series: dict[str, list[str]] | None = None) -> tuple[pd.DataFrame, list]:
    """c(p, b) per protein and used branch, as a frame indexed by the used branch keys.

    `series` defaults to the complex IV and III series H41 read; H43 passes complexes I and V.
    """
    M, keys, groups, ctrl, bg, mtmean, ok = rate_matrix(genes_file, bl_dir, groups)
    used = [k for k, flag in zip(keys, ok) if flag]
    out = {}
    for cx, ms in (series or MT_SERIES).items():
        absent = [g for g in ms if g not in M]
        if absent:
            raise ValueError(
                f"complex {cx}'s mitochondrial series needs {ms} but {absent} have no branch lengths under "
                f"{bl_dir}. A series silently reduced to its surviving genes is a different measurement, "
                "not this one.")
        zmt = zrank((M[ms].mean(axis=1) / mtmean).to_numpy()[ok])
        for grp, gs in groups.items():
            for g in gs:
                if g not in M:
                    continue
                b = M[[c for c in ctrl if c != g]].mean(axis=1) if g in ctrl else bg
                out[(cx, grp, g)] = zrank((M[g] / b).to_numpy()[ok]) * zmt
    frame = pd.DataFrame(out, index=pd.Index([tuple(sorted(k)) for k in used], tupleize_cols=False))
    frame.columns = pd.MultiIndex.from_tuples(frame.columns, names=["complex", "group", "gene"])
    return frame, used


def check_decomposition(frame: pd.DataFrame, erc_file: Path, tol: float = 5e-3) -> None:
    """The per-branch terms must average back to `erc.tsv`, or the score means nothing."""
    pub = pd.read_csv(erc_file, sep="\t").set_index("gene")
    worst, n = 0.0, 0
    for (cx, _grp, gene), col in frame.items():
        want = pub.at[gene, f"B_complex_{cx}"] if gene in pub.index else None
        if want is None or not np.isfinite(want):
            continue
        d = abs(float(col.mean()) - float(want))
        worst, n = max(worst, d), n + 1
    if n == 0:
        raise ValueError(f"{erc_file} shares no gene with the branch matrix; the decomposition is unchecked")
    print(f"decomposition against {erc_file.name}: {n} correlations, largest difference {worst:.4f}")
    if worst > tol:
        raise ValueError(
            f"the per-branch terms do not average back to erc.tsv (largest difference {worst:.4f} > {tol}); "
            "the score is not a decomposition of H5's correlation and must not be read")


def species_scores(frame: pd.DataFrame, used: list) -> pd.DataFrame:
    """Median contribution per group at each species' terminal branch.

    The slug is normalised to hyphens: `mitoport align` writes the topology with underscores
    (`peromyscus_eremicus`), while the dated tree and `composition.tsv` use hyphens
    (`mus-musculus`). Joining the two forms silently gives an empty table, which is how job 6732850
    came to prune every tip off the tree before it failed.
    """
    terminal = {i: next(iter(k)) for i, k in enumerate(used) if len(k) == 1}
    rows = []
    for i, slug in terminal.items():
        row = {"slug": slug.replace("_", "-")}
        for (cx, grp) in sorted({(c, g) for c, g, _ in frame.columns}):
            vals = frame.iloc[i][(cx, grp)].to_numpy(dtype=float)
            row[f"{grp} / mt {cx}"] = float(np.median(vals)) if len(vals) else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def subset_covariance(root, tips: dict[str, int]) -> np.ndarray:
    """`shared_path_covariance` for a subset of the tree's tips, without pruning.

    The first version pruned every unwanted tip from a copy of the dated tree. That crashed job 6732850
    with "can't find a matching target below this root", and the cause was not the pruning loop itself:
    the species names did not match (see `species_scores`), the kept set was empty, and Bio.Phylo raises
    when the last tip of a tree is pruned. Pruning is dropped anyway because walking the tree and ignoring
    the tips that are not wanted gives the same matrix without mutating anything.
    """
    C = np.zeros((len(tips), len(tips)))

    def walk(cl, depth):
        for ch in cl.clades:
            d = depth + (ch.branch_length or 0.0)
            ids = [tips[t.name] for t in ch.get_terminals() if t.name in tips]
            if not ids:
                continue
            C[np.ix_(ids, ids)] = d          # top-down: a deeper clade overwrites its own block
            if not ch.is_terminal():
                walk(ch, d)
    walk(root, 0.0)
    return C


def regress(scores: pd.DataFrame, traits: pd.DataFrame, tree_file: Path, column: str) -> dict:
    """PGLS of one score column on log10 lifespan and log10 mass, Pagel's lambda estimated."""
    d = scores.merge(traits, on="slug").dropna(subset=[column, "ll", "lm"]).reset_index(drop=True)
    tree = Phylo.read(tree_file, "newick")
    on_tree = {t.name for t in tree.get_terminals()}
    d = d[d.slug.isin(on_tree)].reset_index(drop=True)
    if len(d) < 5:
        raise ValueError(f"{column}: only {len(d)} species have a score, traits and a tip on the tree")
    C = subset_covariance(tree.root, {s: i for i, s in enumerate(d.slug)})
    y = d[column].to_numpy(float)
    full = np.column_stack([np.ones(len(d)), d.ll.to_numpy(float), d.lm.to_numpy(float)])
    lam = float(optimize.minimize_scalar(nll, bounds=(0.0, 1.0), args=(full, y, C), method="bounded").x)
    b, se, df = gls(full, y, C, lam)
    t = b[1] / se[1]
    half = stats.t.ppf(0.975, df) * se[1]
    return {"score": column, "n": len(d), "lambda": lam, "slope_lifespan": b[1], "se": se[1],
            "t": t, "p": 2 * stats.t.sf(abs(t), df), "lo": b[1] - half, "hi": b[1] + half}


def main(genes_file: Path, bl_dir: Path, erc_file: Path, composition: Path, tree_file: Path,
         out: Path, quality_file: Path | None = None, groups: dict[str, list[str]] | None = None) -> None:
    """`out` is the table to write.

    `groups` must be the same set `mitoport erc` wrote `erc_file` with, or the decomposition check below
    fails: the two would be measuring every gene against a different background. It defaults, as that step
    does, to what H5 and H41 published on.
    """
    out.parent.mkdir(parents=True, exist_ok=True)
    frame, used = contributions(genes_file, bl_dir, groups)
    check_decomposition(frame, erc_file)
    scores = species_scores(frame, used)
    print(f"{len(scores)} species have a terminal branch in the matrix")

    traits = pd.read_csv(composition, sep="\t")[["slug", "ll", "lm"]]
    if quality_file is not None:
        okq = set(quality_file.read_text().split())
        traits = traits[traits.slug.isin(okq)]
        print(f"lifespan of high or acceptable quality: {len(traits)} species in the trait table")

    matched = set(scores.slug) & set(traits.slug)
    print(f"species with a score and a usable lifespan: {len(matched)} of {len(scores)}")
    if len(matched) < 10:
        raise ValueError(
            f"only {len(matched)} of {len(scores)} species with a coupling score have a lifespan in "
            f"{composition}. This is a naming or coverage failure, not a result: the scores are named like "
            f"{sorted(scores.slug)[:2]} and the traits like {sorted(traits.slug)[:2]}.")

    primary_col, control_col = f"{PRIMARY} / mt IV", f"{CONTROL} / mt IV"
    paired = scores.dropna(subset=[primary_col, control_col])
    stat, pc = stats.wilcoxon(paired[primary_col], paired[control_col], alternative="greater")
    print(f"\npositive control: complex IV against the cytosolic controls, per species, "
          f"Wilcoxon signed-rank one-sided greater: p = {pc:.4g} over {len(paired)} species "
          f"(medians {paired[primary_col].median():+.4f} and {paired[control_col].median():+.4f})")
    control_passed = pc < 0.05
    print("the positive control PASSES" if control_passed else
          "the positive control FAILS: by H41's reading no lifespan number is read")

    rows = [regress(scores, traits, tree_file, c) for c in scores.columns if c != "slug"]
    res = pd.DataFrame(rows)
    res["is_primary"] = res.score == primary_col
    res["control_passed"] = control_passed
    res.to_csv(out, sep="\t", index=False, float_format="%.5f")
    print("\nlifespan slope with mass in the model, per score "
          f"({'READ' if control_passed else 'NOT READ: the control failed'}):")
    print(res.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
