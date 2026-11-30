"""H37 part C: does a mitochondrial tRNA change rate on the same branches as its own nuclear synthetase?

Every choice below was fixed in `results/h37/partC/README.md` before any rate existed, on 2026-11-29 and
2026-11-30, and this module is written to those words rather than around them:

- **the synthetase side** is `erc`'s: its scaled branch length over the nuclear background, the mean over H5's
  cytosolic controls (a control's own length left out of its own background; no synthetase is a control, so the
  leave-one-out only ever applies to the comparison figure below);
- **the tRNA side** is its scaled branch length over **the mean of the 22 mitochondrial tRNAs**, never over the
  nuclear background: `erc`'s docstring records that two sides sharing a denominator correlate for that alone;
- **the branches** are the ones `erc` keeps: the shortest tenth by nuclear background dropped, and the
  mitochondrial protein mean above zero;
- **Leu and Ser** are tested against the mean of their two isoacceptors, because one synthetase charges both;
- **the null is exhaustive**: each synthetase against every other tested amino acid's tRNA set, no sampling and
  no seed. The bar is the entry's: the real pair beats the 95th percentile of its own mispaired nulls. With 15
  mispairings that percentile sits between the second-highest and the highest, so a pair passes only if it beats
  every mispairing but at most one; the rank is printed beside it so the reader sees which;
- **the mirror null**, each tRNA against every other tested synthetase, is a symmetry check on the machinery and
  is not a second test;
- **tRNA-Met is not a test.** It is below the floor of 20 variable columns, measured but not assessed; its row is
  computed and printed as a declared sensitivity and counts toward nothing.

The verdict needs all three of the entry's conditions, and this module reports each separately rather than
collapsing them: more than half the pairs over the bar, and a coupling at least as strong as the protein-gene
coupling of H5. That second number is **recomputed here from part C's own matrix** (the median Spearman of H5's
complex IV nuclear subunits against the mitochondrial complex IV mean), so the comparison is over the same 59
mammals and the same branches, not quoted from a run on another species set.

Writes pairing.tsv (one row per amino acid) and nulls.tsv (the full rho matrix).
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .. import genes as gene_lists
from .erc import branches

QUANTILE = 0.95          # the entry's bar: the real pair beats this percentile of its own mispaired nulls
SHORTEST = 0.1           # the share of branches `erc` drops, by nuclear background


def matrix(bl_dir: Path, names: list[str]) -> dict[str, dict]:
    """{gene: {bipartition: branch length}}, refusing a gene whose tree is missing rather than skipping it."""
    out = {}
    for g in names:
        p = bl_dir / f"{g}.treefile"
        if not p.exists():
            raise FileNotFoundError(f"{g}: no branch-length tree at {p.name}; the branch-lengths step did not "
                                    f"cover every gene this step was given")
        out[g] = branches(p)
    return out


def amino_acids(table: Path) -> dict[str, str]:
    """{three-letter code: synthetase symbol} for the amino acids the table gives a gene, in its own order."""
    df = pd.read_csv(table, sep="\t", dtype=str)
    return {r.code: r.symbol for r in df.itertuples() if isinstance(r.symbol, str) and r.symbol.strip()}


def trnas_of(code: str, stems: list[str]) -> list[str]:
    """The tRNA alignments of one amino acid: `tRNA-Ser` is on disk as tRNA-Ser_AGY and tRNA-Ser_UCN."""
    return sorted(s for s in stems if s == f"tRNA-{code}" or s.startswith(f"tRNA-{code}_"))


def main(genes_file: Path, bl_dir: Path, trna_genes_file: Path, trna_measured_file: Path, trna_bl_dir: Path,
         table: Path, out: Path) -> pd.DataFrame:
    """`out` is the table to write; nulls.tsv is written beside it."""
    out.parent.mkdir(parents=True, exist_ok=True)
    prot = genes_file.read_text().split()
    measured = trna_measured_file.read_text().split()
    assessed = trna_genes_file.read_text().split()
    if not set(assessed) <= set(measured):
        raise ValueError("a tRNA is assessed without being measured; the two lists did not come from one run")
    bl = matrix(bl_dir, prot)
    tbl = matrix(trna_bl_dir, measured)

    keys = sorted(set.intersection(*[set(b) for b in list(bl.values()) + list(tbl.values())]),
                  key=lambda z: (len(z), sorted(z)))
    if len(keys) < 2:
        raise ValueError("the proteins and the tRNAs share fewer than two branches; they were not measured on "
                         "one topology")
    M = pd.DataFrame({g: [b[k] for k in keys] for g, b in bl.items()}); M = M / M.mean()
    T = pd.DataFrame({g: [b[k] for k in keys] for g, b in tbl.items()}); T = T / T.mean()

    known = {g for v in gene_lists.GROUPS.values() for g in v}
    ctrl = [g for g in M if not g.startswith("MT-") and g not in known]
    mt = [g for g in M if g.startswith("MT-")]
    if not ctrl or not mt:
        raise ValueError(f"the matrix carries {len(ctrl)} cytosolic controls and {len(mt)} mitochondrial "
                         f"proteins; `erc`'s background cannot be formed from it")
    bg, mtmean, tmean = M[ctrl].mean(axis=1), M[mt].mean(axis=1), T.mean(axis=1)
    ok = (bg > np.quantile(bg, SHORTEST)) & (mtmean > 0) & (tmean > 0)
    print(f"proteins {M.shape[1]} (mt {len(mt)}, cytosolic controls {len(ctrl)}); tRNAs {T.shape[1]} measured, "
          f"{len(assessed)} assessed; branches {len(keys)}, used {int(ok.sum())}")

    syn = amino_acids(table)
    rows = {}
    for code, symbol in syn.items():
        ts = trnas_of(code, measured)
        if symbol not in M or not ts:
            continue
        rel = M[symbol] / bg                                   # no synthetase is a cytosolic control
        trel = (T[ts].div(tmean, axis=0)).mean(axis=1)         # Leu and Ser: the mean of their two isoacceptors
        rows[code] = {"symbol": symbol, "trnas": ts, "syn": rel, "trna": trel,
                      "tested": all(t in assessed for t in ts)}
    tested = [c for c, r in rows.items() if r["tested"]]
    held = [c for c, r in rows.items() if not r["tested"]]
    if len(tested) < 3:
        raise ValueError(f"only {len(tested)} pairs are testable; part C expects 16")

    rho = pd.DataFrame({a: {b: stats.spearmanr(rows[a]["syn"][ok], rows[b]["trna"][ok])[0]
                            for b in rows} for a in rows}).T    # rows: synthetase; columns: tRNA set
    rho.index.name = "synthetase_of"
    rho.to_csv(out.parent / "nulls.tsv", sep="\t", float_format="%.4f")

    res = []
    for code in list(tested) + held:
        true = rho.loc[code, code]
        nulls = [rho.loc[code, b] for b in tested if b != code]
        mirror = [rho.loc[a, code] for a in tested if a != code]
        bar = float(np.quantile(nulls, QUANTILE))
        res.append({"amino_acid": code, "synthetase": rows[code]["symbol"],
                    "trna": ",".join(rows[code]["trnas"]), "tested": rows[code]["tested"],
                    "rho": true, "nulls": len(nulls), "bar_p95": bar, "over_bar": bool(true > bar),
                    "rank": int(sum(1 for v in nulls if v >= true) + 1),
                    "mirror_rank": int(sum(1 for v in mirror if v >= true) + 1)})
    res = pd.DataFrame(res)
    res.to_csv(out, sep="\t", index=False, float_format="%.4f")

    t = res[res.tested]
    over = int(t.over_bar.sum())
    need = len(t) // 2 + 1
    cx4 = [g for g in gene_lists.GROUPS["complex IV nuclear"] if g in M]
    ms = [g for g in gene_lists.MT_OF_COMPLEX["IV"] if g in M]
    # H5's own test B, recomputed on part C's matrix: a nuclear complex IV subunit's relative rate against the
    # mitochondrial complex IV mean. None of these genes is a cytosolic control, so no leave-one-out arises.
    h5 = float(np.median([stats.spearmanr((M[g] / bg)[ok], (M[ms].mean(axis=1) / mtmean)[ok])[0]
                          for g in cx4])) if cx4 and ms else float("nan")
    res.attrs = {"pairs": len(t), "over_bar": over, "bar": need, "median_rho": float(t.rho.median()),
                 "h5_coupling": h5, "branches": int(ok.sum())}
    print(f"\npairs tested {len(t)}; over the 95th percentile of their own mispairings: {over}, "
          f"bar {need} of {len(t)} — {'MET' if over >= need else 'NOT MET'}")
    print(f"median rho of the tested pairs {t.rho.median():+.3f}; H5's protein coupling recomputed on these "
          f"same {int(ok.sum())} branches (complex IV nuclear, median) {h5:+.3f} — "
          f"{'at least as strong' if t.rho.median() >= h5 else 'weaker'}")
    if held:
        for _, r in res[~res.tested].iterrows():
            print(f"not a test, declared sensitivity: {r.amino_acid} {r.synthetase} rho {r.rho:+.3f}, "
                  f"rank {r['rank']} of {int(r.nulls) + 1}")
    with pd.option_context("display.width", 200, "display.max_rows", 100):
        print("\n" + res.to_string(index=False, float_format=lambda v: f"{v:+.3f}"))
    return res
