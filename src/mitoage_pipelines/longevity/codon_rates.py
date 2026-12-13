"""H48: H7's relative-rate test with dN and dS from a codon model instead of Nei-Gojobori counting.

H7 found that lifespan does not predict the mitochondrial substitution rate, and named its own method as
the limit: Nei-Gojobori counts with a Jukes-Cantor correction, with dS above 1 in 24.2% of the cherry
pairs. This module runs the same test with the same cherries, the same outgroups, the same normalisations
and the same regressions, changing one thing: each sister's dN and dS come from HyPhy's SLAC, which fits an
MG94xREV codon model by maximum likelihood, reconstructs the trio's ancestor, and counts substitutions on
each branch against it. Multiple hits are then the model's business rather than an average over mutational
pathways. The entry is H48 in `docs/HYPOTHESES.md`, registered before this file existed.

Everything else is imported from `rates.py` rather than rewritten, so "only the estimator changed" is a
fact about the code and not a claim in a document: the cherries, the outgroup rule, the genetic-code rule
and the regressions are the same objects H7 calls.

**Only the contrast is comparable between the two estimators.** H7's `dS_a` is sister A's distance to the
outgroup; SLAC's is the branch from the trio's reconstructed ancestor to A. On human/chimpanzee/macaque
those are 0.944 and 0.202. The path the two sisters share cancels out of the contrast, which is the whole
idea of a relative-rate test, so `d_dS` and `d_dN` are what the two runs may be compared on and a single
sister's rate is not.

**The control that decides whether anything is read.** On the cherries H7 calls unsaturated (dS <= 1),
where its Jukes-Cantor correction is mild, the two estimators' dS **contrasts** must correlate above 0.9.
Below that they are not ordering the cherries the same way and comparing their verdicts would mean nothing.
`control.tsv` carries the correlation whether it passes or fails.

    mitoage longevity codon-rates --data ... --composition ... --tree ... --out ...
"""
from __future__ import annotations

import json
import re
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo

from ..genes import MT_GENES
from ..seqio import read_fasta
from .rates import (
    CONCAT, MIN_CODONS, SATURATED_DS, cherries, code_tables, outgroup_for, parent_map, select, test_contrasts,
)

# MIN_CODONS, SATURATED_DS and CONCAT are H7's own, imported rather than restated: a threshold of this
# module's own would be a second thing changed, and then a moved answer could not be blamed on the
# estimator alone.


def hyphy_codes(definition: Path) -> dict[int, str]:
    """HyPhy's genetic-code names by GenBank `transl_table`, read out of HyPhy's own definition file.

    The file states the table number of each code in its description, so the mapping is read rather than
    transcribed; a hand-written table would be a second source that could silently drift from the tool.
    """
    text = definition.read_text(errors="replace")
    out: dict[int, str] = {}
    for name, table in re.findall(r'"([A-Za-z0-9-]+)",\s*"[^"]*transl_table=(\d+)\)', text):
        out[int(table)] = name
    if not out:
        raise ValueError(f"no genetic codes with a transl_table in {definition}")
    return out


@dataclass(frozen=True)
class Trio:
    """One cherry and its outgroup, as three aligned codon rows under one genetic code."""

    a: str
    b: str
    outgroup: str
    table: int
    seq_a: str
    seq_b: str
    seq_o: str


def resolved_columns(trio: Trio) -> tuple[str, str, str, int]:
    """The three rows cut to the codon columns that are a sense codon in all three, as H7 cuts them.

    Both sisters must be measured on one set of columns: with independent deletion, missing sequence alone
    would move a rate contrast.
    """
    rows = (trio.seq_a.upper(), trio.seq_b.upper(), trio.seq_o.upper())
    if len({len(r) for r in rows}) != 1 or len(rows[0]) % 3:
        raise ValueError("the three codon rows must have equal lengths divisible by three")
    aa, _ = code_tables(trio.table)
    sense = {c for c, a in aa.items() if a != "*"}
    keep = [i for i in range(0, len(rows[0]), 3) if all(r[i:i + 3] in sense for r in rows)]
    a, b, o = ("".join(r[i:i + 3] for i in keep) for r in rows)
    return a, b, o, len(keep)


def run_slac(trio: Trio, hyphy: Path, code_name: str, workdir: Path) -> dict:
    """SLAC on one trio; each sister's dN and dS against the reconstructed ancestor.

    Returns dN, dS and the codon count per sister, or nan where SLAC refused or the trio is too short. A
    refusal is reported as a refusal: it never becomes a zero rate, which would read as "no substitutions".
    """
    a, b, o, codons = resolved_columns(trio)
    if codons < MIN_CODONS:
        return {"codons": codons, "status": f"only {codons} codons resolved in all three"}
    workdir.mkdir(parents=True, exist_ok=True)
    fasta = workdir / "trio.fasta"
    fasta.write_text(f">a\n{a}\n>b\n{b}\n>o\n{o}\n")
    tree = workdir / "trio.nwk"
    tree.write_text("(a,b,o);\n")
    out = workdir / "slac.json"
    proc = subprocess.run(
        [str(hyphy), "slac", "--alignment", str(fasta), "--tree", str(tree),
         "--code", code_name, "--branches", "All", "--samples", "0", "--output", str(out)],
        capture_output=True, text=True, timeout=1800, check=False,
    )
    if proc.returncode != 0 or not out.exists():
        tail = (proc.stdout or proc.stderr or "").strip().splitlines()[-1:] or ["no output"]
        return {"codons": codons, "status": f"hyphy refused: {tail[0][:200]}"}
    return {"codons": codons, "status": "ok", **branch_rates(json.loads(out.read_text()), codons, trio.table)}


def branch_rates(result: dict, codons: int, table: int) -> dict:
    """Each sister's dN and dS from SLAC's per-branch substitution counts.

    SLAC gives, per branch and per codon, the number of synonymous and non-synonymous substitutions it
    reconstructed. The branch's dN and dS are those sums over the branch's non-synonymous and synonymous
    site counts, which are the same counts H7's `sites` computes, taken here from the trio's own sequence so
    that the two estimators are normalised the same way.
    """
    attrs = result.get("branch attributes", {}).get("0", {})
    out: dict[str, float] = {}
    for key, sister in (("a", "a"), ("b", "b")):
        node = attrs.get(key)
        if node is None:
            out[f"dN_{sister}"] = np.nan
            out[f"dS_{sister}"] = np.nan
            continue
        ns = float(np.sum(node.get("nonsynonymous substitution count", [[]])[0]))
        ss = float(np.sum(node.get("synonymous substitution count", [[]])[0]))
        codon_row = node.get("codon", [[]])[0]
        n_sites, s_sites = site_counts(codon_row, table)
        out[f"dN_{sister}"] = ns / n_sites if n_sites > 0 else np.nan
        out[f"dS_{sister}"] = ss / s_sites if s_sites > 0 else np.nan
    out["mg94_tree_length"] = float(
        result.get("fits", {}).get("Global MG94xREV", {}).get("tree length", np.nan)
    )
    return out


def site_counts(codons: list[str], table: int) -> tuple[float, float]:
    """Non-synonymous and synonymous site counts of a codon row, as H7 counts them."""
    aa, _ = code_tables(table)
    n = s = 0.0
    for codon in codons:
        if len(codon) != 3 or codon not in aa or aa[codon] == "*":
            continue
        for i in range(3):
            syn = 0
            for base in "ACGT":
                if base == codon[i]:
                    continue
                alt = codon[:i] + base + codon[i + 1:]
                if aa.get(alt, "*") == "*":
                    continue
                if aa[alt] == aa[codon]:
                    syn += 1
            s += syn / 3
            n += (3 - syn) / 3
    return n, s


def build_contrasts(
    data: Path, species: pd.DataFrame, tree_file: Path, hyphy: Path, codes: dict[int, str],
    genes: list[str] | None = None, workroot: Path | None = None,
) -> pd.DataFrame:
    """One row per cherry and gene, as H7's `build_contrasts` writes them, with SLAC's rates."""
    alignments = {g: read_fasta(data / "alignments" / f"{g}.codon.fasta.gz") for g in MT_GENES}
    aligned = set.intersection(*[set(a) for a in alignments.values()])
    usable = aligned & set(species.slug)
    tree = Phylo.read(tree_file, "newick")
    parents = parent_map(tree)
    info = species.set_index("slug")
    wanted = genes if genes is not None else [*MT_GENES, CONCAT]
    rows = []
    with tempfile.TemporaryDirectory(dir=workroot) as tmp:
        work = Path(tmp)
        for i, (node, a, b) in enumerate(cherries(tree, usable)):
            o = outgroup_for(tree, parents, node, {a, b}, usable)
            if o is None:
                continue
            # H7's own rule, unchanged: the three species' table where they agree, table 2 where they do not.
            tables = {int(info.loc[s, "transl_table"]) for s in (a, b, o)
                      if not pd.isna(info.loc[s, "transl_table"])}
            table = tables.pop() if len(tables) == 1 else 2
            code_name = codes.get(table)
            time_my = float(np.mean([k.branch_length or 0.0 for k in node.clades]))
            for gene in wanted:
                if gene == CONCAT:
                    sa, sb, so = ("".join(alignments[g][s] for g in MT_GENES) for s in (a, b, o))
                else:
                    sa, sb, so = alignments[gene][a], alignments[gene][b], alignments[gene][o]
                row = {"class": info.loc[a, "class"], "gene": gene, "sp_a": a, "sp_b": b, "outgroup": o,
                       "transl_table": table, "time_my": time_my,
                       "d_ll": info.loc[a, "ll"] - info.loc[b, "ll"],
                       "d_lm": info.loc[a, "lm"] - info.loc[b, "lm"]}
                if code_name is None:
                    # Skipped and counted, as the entry requires; never quietly run under another code.
                    rows.append({**row, "codons": 0, "status": f"hyphy has no code for transl_table {table}",
                                 "dN_a": np.nan, "dN_b": np.nan, "dS_a": np.nan, "dS_b": np.nan})
                    continue
                trio = Trio(a, b, o, table, sa, sb, so)
                rows.append({**row, **run_slac(trio, hyphy, code_name, work / f"{i}-{gene}")})
    c = pd.DataFrame(rows)
    if c.empty:
        return c
    for col in ("dN_a", "dN_b", "dS_a", "dS_b"):
        if col not in c:
            c[col] = np.nan
    c["d_dS"] = c.dS_a - c.dS_b
    c["d_dN"] = c.dN_a - c.dN_b
    c["w_a"] = c.dN_a / c.dS_a.replace(0, np.nan)
    c["w_b"] = c.dN_b / c.dS_b.replace(0, np.nan)
    c["d_w"] = c.w_a - c.w_b
    # Deliberately not a saturation flag: `dS > 1` means one thing for a distance to an outgroup and
    # another for a branch length. The flag the analysis filters on is H7's, joined in by `with_h7_flag`.
    c["branch_dS_over_1"] = c[["dS_a", "dS_b"]].max(axis=1) > SATURATED_DS
    return c


def with_h7_flag(codon: pd.DataFrame, nei: pd.DataFrame) -> pd.DataFrame:
    """H7's own `saturated` flag joined onto this run's rows, by cherry and gene.

    A row H7 has no flag for is dropped rather than defaulted: a missing flag silently read as "not
    saturated" would quietly widen the set the headline tests run on.
    """
    key = ["gene", "sp_a", "sp_b", "outgroup"]
    flags = nei[[*key, "saturated"]]
    out = codon.merge(flags, on=key, how="inner")
    return out


#: The correlation the two estimators must reach on the unsaturated pairs before anything is read.
CONTROL_MIN_R = 0.9


def control(codon: pd.DataFrame, nei: pd.DataFrame) -> dict:
    """Do the two estimators order the cherries the same way where Nei-Gojobori is in its range?

    Pearson r between the two estimators' dS **contrasts** over the cherries H7 calls unsaturated — the
    contrast, not a single sister's rate, because the two measure a sister's rate from different reference
    points. Returns the correlation, the number of cherries behind it, and whether it passes. A control that
    could not be computed is reported as unknown, never as a pass.
    """
    key = ["gene", "sp_a", "sp_b", "outgroup"]
    joined = codon.merge(nei, on=key, suffixes=("_codon", "_nei"))
    usable = joined[~joined["saturated"]] if "saturated" in joined else joined[~joined["saturated_nei"]]
    pairs = usable[["d_dS_codon", "d_dS_nei"]].rename(
        columns={"d_dS_codon": "codon", "d_dS_nei": "nei"}).dropna()
    if len(pairs) < 10:
        return {"n_pairs": len(pairs), "r": np.nan, "passed": False,
                "reading": "too few comparable pairs to compute the control: unknown, not a pass"}
    r = float(np.corrcoef(pairs["codon"], pairs["nei"])[0, 1])
    passed = bool(r >= CONTROL_MIN_R)
    return {"n_pairs": len(pairs), "r": r, "passed": passed,
            "reading": (f"the two estimators agree on the unsaturated pairs (r = {r:.3f}): the comparison of "
                        "their verdicts means something")
            if passed else
            (f"the two estimators disagree on the unsaturated pairs (r = {r:.3f} against the plan's "
             f"{CONTROL_MIN_R}): they are not measuring the same quantity and no verdict is read")}


def main(data: Path, composition: Path, fourfold: Path, tree_file: Path, out: Path, hyphy: Path,
         code_def: Path, nei: Path | None = None, genes: list[str] | None = None) -> pd.DataFrame:
    """Writes codon_rate_contrasts.tsv, control.tsv and, only if the control passes, codon_rates.tsv."""
    out.mkdir(parents=True, exist_ok=True)
    species = select(data, composition, fourfold, tree_file)
    codes = hyphy_codes(code_def)
    c = build_contrasts(data, species, tree_file, hyphy, codes, genes=genes)
    c.to_csv(out / "codon_rate_contrasts.tsv", sep="\t", index=False, float_format="%.6g")
    if nei is None or not Path(nei).exists():
        pd.DataFrame([{"n_pairs": 0, "r": np.nan, "passed": False,
                       "reading": f"H7's own contrasts were not given ({nei}), so the control could not run"}]
                     ).to_csv(out / "control.tsv", sep="\t", index=False)
        return c
    old = pd.read_csv(nei, sep="\t")
    ctrl = control(c, old)
    pd.DataFrame([ctrl]).to_csv(out / "control.tsv", sep="\t", index=False, float_format="%.6g")
    print(ctrl["reading"])
    if not ctrl["passed"]:
        print("NOT READ: the control failed, so no lifespan number is taken from this run.")
        return c
    # From here the frame carries H7's saturation flag, so "with and without saturated pairs" means the
    # same set of pairs in both runs.
    flagged = with_h7_flag(c, old)
    tests = []
    for scope, frame in [("all", flagged), *[(k, g) for k, g in flagged.groupby("class")]]:
        for saturated in (True, False):
            sub = frame if saturated else frame[~frame.saturated]
            for y, per_time, cov in [("d_dS", False, None), ("d_dS", True, None), ("d_dN", False, None),
                                     ("d_dN", True, None), ("d_w", False, None), ("d_dS", False, ["d_lm"]),
                                     ("d_dN", False, ["d_lm"])]:
                for gene, g in sub.groupby("gene"):
                    r = test_contrasts(g, y, per_time=per_time, covariates=cov)
                    if r is not None:
                        tests.append({"scope": scope, "gene": gene, "y": y, "per_time": per_time,
                                      "covariates": ",".join(cov or []), "with_saturated": saturated, **r})
    pd.DataFrame(tests).to_csv(out / "codon_rates.tsv", sep="\t", index=False, float_format="%.6g")
    return c
