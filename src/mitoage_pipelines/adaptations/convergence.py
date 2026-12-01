"""H40 (RM12 step 5): convergent codon substitutions on the branches where long life arose.

Registered in `results/h40/registration.md`, which this module does not decide anything beyond. The foreground is
H26's taken origins, read from its committed `pairs.tsv` and never re-derived here: one CSUBST lineage per origin
holding that origin's own species, so under `--fg_stem_only yes` the foreground branch is the terminal branch
H26's pair test measured.

The alignment, tree and tip set are `draw00/` of `mitoage adapt longevity-selection-prep`, the bytes H26's RELAX
and aBSREL read. Two foregrounds are run per class: the origins themselves (`trait`) and their matched short-lived
relatives (`control`, the registration's control 2).

IQ-TREE is run here rather than left to CSUBST, for two reasons named in the registration's amendment 2: CSUBST's
default model ECMK07 refuses a non-standard genetic code, and CSUBST calls IQ-TREE with `-T AUTO`, which aborts in
`testNumThreads` on this alignment. The fit is made once per class and read by both arms.
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .. import external

TRAIT = "long_lived"
CLASSES = ("Mammalia", "Aves")
ARMS = {"trait": "sp_trait", "control": "sp_other"}
SEED = 20261201
PERMUTATIONS = 1000
MODEL = "GY+F+R4"
CODE = 2
CUTOFF_STAT = "OCNany2spe,2.0|omegaCany2spe,5.0"
OCN_MIN, OMEGA_MIN = 2.0, 5.0
ALPHA = 0.05
STAT = "median_omegaCany2spe_fg"  # the quantity the permutation p is taken on


def tip(slug: str) -> str:
    """The build's tip spelling of a species slug: `panthera-leo` -> `panthera_leo`."""
    return slug.replace("-", "_")


def plain_tree(text: str) -> str:
    """The labelled tree HyPhy reads, with its `{Test}`/`{Reference}` labels taken off."""
    return re.sub(r"\{[A-Za-z]+\}", "", text)


def origins(pairs_file: Path) -> pd.DataFrame:
    """H26's taken origins of `long_lived`, one row each: the long-lived species and its matched relative."""
    p = pd.read_csv(pairs_file, sep="\t")
    p = p[p.trait.eq(TRAIT) & p.taken.astype(str).eq("True")]
    return p[["clade", "sp_trait", "sp_other", "outgroup"]].reset_index(drop=True)


def fasta_names(path: Path) -> list[str]:
    return [l[1:].strip() for l in Path(path).read_text().splitlines() if l.startswith(">")]


def foreground(slugs: list[str]) -> str:
    """CSUBST's format-1 foreground: one lineage per origin, holding that one species."""
    return "".join(f"{i}\t{tip(s)}\n" for i, s in enumerate(slugs, 1))


def prepare(draw00: Path, pairs_file: Path, out: Path) -> pd.DataFrame:
    """Writes <out>/tree.nwk and <out>/foreground_<arm>.txt from H26's draw00 and its pairs.

    The registration's control 4: every slug of every arm must be a tip of that tree and a sequence of that
    alignment, or nothing is written. A name missing is a different species set, not a smaller one.
    """
    out.mkdir(parents=True, exist_ok=True)
    tips = {tip(s) for s in Path(draw00 / "tips.txt").read_text().split()}
    names = set(fasta_names(draw00 / "concat.fna"))
    o = origins(pairs_file)
    rows = []
    missing = []
    for arm, col in ARMS.items():
        slugs = o[col].tolist()
        absent = sorted({s for s in slugs if tip(s) not in tips or tip(s) not in names})
        missing += [f"{arm}: {s}" for s in absent]
        rows.append({"arm": arm, "column": col, "lineages": len(slugs), "missing": len(absent)})
    if missing:
        raise SystemExit(f"{len(missing)} foreground species are not in {draw00}: " + ", ".join(missing[:10]))
    (out / "tree.nwk").write_text(plain_tree((draw00 / "tree.nwk").read_text()))
    for arm, col in ARMS.items():
        (out / f"foreground_{arm}.txt").write_text(foreground(o[col].tolist()))
    o.to_csv(out / "origins.tsv", sep="\t", index=False)
    return pd.DataFrame(rows)


def run_iqtree(align: Path, tree: Path, prefix: Path, threads: int = 1) -> Path:
    """The ancestral reconstruction CSUBST reads, on the given topology, with a fixed thread count."""
    prefix.parent.mkdir(parents=True, exist_ok=True)
    external.run([external.find("iqtree"), "-s", align, "-te", tree, "-m", MODEL, "--seqtype", f"CODON{CODE}",
                  "-T", str(threads), "--ancestral", "--rate", "--redo", "--prefix", prefix, "-seed", str(SEED)])
    return prefix


def run_csubst(align: Path, tree: Path, fg: Path, prefix: Path, outdir: Path, permutations: int = PERMUTATIONS,
               threads: int = 1) -> Path:
    """`csubst analyze` at arity 2 on one foreground, reading the IQ-TREE fit `prefix` names."""
    external.run([external.find("csubst"), "analyze", "--alignment_file", align, "--rooted_tree_file", tree,
                  "--foreground", fg, "--genetic_code", str(CODE), "--iqtree_model", MODEL, "--fg_format", "1",
                  "--fg_stem_only", "yes", "--fg_exclude_wg", "yes", "--exclude_sister_pair", "yes",
                  "--max_arity", "2", "--exhaustive_until", "2", "--cutoff_stat", CUTOFF_STAT,
                  "--fg_clade_permutation", str(permutations), "--random_seed", str(SEED),
                  "--threads", str(threads), "--blas_threads", "1",
                  "--iqtree_treefile", f"{prefix}.treefile", "--iqtree_state", f"{prefix}.state",
                  "--iqtree_rate", f"{prefix}.rate", "--iqtree_iqtree", f"{prefix}.iqtree",
                  "--iqtree_log", f"{prefix}.log", "--outdir", outdir])
    return outdir


def enrichment(row: pd.DataFrame) -> float:
    """The foreground enrichment factor of the observed row.

    csubst 1.19.0 writes the name `fg_enrichment_factor` twice in the header of `csubst_cb_stats.tsv`, and the
    first of the two is empty; pandas renames the second `fg_enrichment_factor.1`, so reading the name alone
    gives NaN and hides the number. Every column of that name is tried and the first that holds one is taken.
    Found after the run of 2026-12-01 (registration, amendment 4).
    """
    for c in [c for c in row.columns if str(c).split(".")[0] == "fg_enrichment_factor"]:
        v = pd.to_numeric(row[c], errors="coerce").iloc[0]
        if pd.notna(v):
            return float(v)
    return float("nan")


def permutation_p(stats_file: Path) -> dict:
    """The registration's primary, by amendment 1's definition.

    `csubst_cb_stats.tsv` holds one observed row (mode `exhaustive`) and one row per permuted foreground. The
    p-value csubst prints to its log is the share of permutation rows whose `median_omegaCany2spe_fg` is at or
    above the observed row's; it is recomputed here and control 1 checks the two agree.
    """
    d = pd.read_csv(stats_file, sep="\t")
    obs = d[~d["mode"].astype(str).str.startswith("randomization")]
    per = d[d["mode"].astype(str).str.startswith("randomization")]
    if len(obs) != 1:
        raise SystemExit(f"{stats_file} holds {len(obs)} observed rows, expected exactly 1")
    o = float(obs[STAT].iloc[0])
    v = per[STAT].astype(float).to_numpy()
    kept = v[~np.isnan(v)]
    if len(kept) == 0:
        return {"p": float("nan"), "observed": o, "permutations": 0, "ge": 0,
                "permutation_median": float("nan"), "status": "not assessed: no permutation gave a value"}
    ge = int((kept >= o).sum())
    return {"p": ge / len(kept), "observed": o, "permutations": int(len(kept)), "ge": ge,
            "permutation_median": float(np.median(kept)),
            "enrichment": enrichment(obs),
            "status": "tested"}


def logged_p(log_file: Path) -> float:
    """The p-value csubst printed, for control 1. NaN when the line is absent."""
    m = re.findall(r"P value of foreground convergence \(omegaCany2spe\) by clade permutations = ([0-9.eE+-]+)",
                   Path(log_file).read_text())
    return float(m[-1]) if m else float("nan")


def codon_frequencies(log_file: Path) -> str:
    """Where csubst's rate matrix got its codon frequencies (registration, amendment 3).

    csubst 1.19.0 cannot read them out of IQ-TREE 3's output and counts them from the alignment instead. It says
    so only in its log, so the run carries the answer into the readout: a silent substitution is not one.
    """
    text = Path(log_file).read_text()
    if "Estimating empirical codon frequencies from alignment" in text:
        return "counted by csubst from the alignment"
    if "Could not parse codon frequencies" in text or "Failed to parse equilibrium frequencies" in text:
        return "unknown: csubst could not read IQ-TREE's and did not say what it used instead"
    return "unknown: csubst printed neither of the lines this code knows"


def has_range(cb_file: Path) -> dict:
    """The registration's control 3: does any branch combination of this tree pass both cutoffs?

    Without one the statistic cannot be positive on this molecule at this depth, and the class is "not assessed",
    which is not the same answer as "no convergence".
    """
    d = pd.read_csv(cb_file, sep="\t")
    q = (d.OCNany2spe >= OCN_MIN) & (d.omegaCany2spe >= OMEGA_MIN)
    return {"combinations": int(len(d)), "qualified": int(q.sum()), "has_range": bool(q.sum() > 0)}


def reading(trait: dict, control: dict, ranged: dict) -> str:
    """The registration's reading, fixed before the run."""
    if not ranged["has_range"]:
        return "not assessed: no branch combination of this class passes the cutoffs"
    if trait["status"] != "tested":
        return trait["status"]
    if trait["p"] >= ALPHA or trait["observed"] <= trait["permutation_median"]:
        return "not detected"
    if control.get("status") == "tested" and control["p"] < ALPHA:
        return "not separated from the matched relatives"
    return "detected"


def read_run(outdir: Path) -> dict:
    """One arm's numbers, from the files `csubst analyze` wrote."""
    out = permutation_p(outdir / "csubst_cb_stats.tsv")
    out["logged_p"] = logged_p(outdir / "csubst.log")
    out["codon_frequencies"] = codon_frequencies(outdir / "csubst.log")
    out.update({f"range_{k}": v for k, v in has_range(outdir / "csubst_cb_2.tsv").items()})
    return out


def readout(work: Path) -> pd.DataFrame:
    """One row per class: the primary, the control arm beside it, and the reading."""
    rows = []
    for cls in CLASSES:
        arms = {}
        for arm in ARMS:
            d = work / cls / arm
            arms[arm] = read_run(d) if (d / "csubst_cb_stats.tsv").is_file() else {"status": "not assessed: not run"}
        ranged = {"has_range": bool(arms["trait"].get("range_has_range", False)),
                  "qualified": arms["trait"].get("range_qualified", 0),
                  "combinations": arms["trait"].get("range_combinations", 0)}
        rows.append({"hypothesis": "H40", "class": cls, "trait": TRAIT,
                     "p": arms["trait"].get("p", float("nan")),
                     "observed": arms["trait"].get("observed", float("nan")),
                     "permutation_median": arms["trait"].get("permutation_median", float("nan")),
                     "permutations": arms["trait"].get("permutations", 0),
                     "enrichment": arms["trait"].get("enrichment", float("nan")),
                     "control_p": arms["control"].get("p", float("nan")),
                     "control_observed": arms["control"].get("observed", float("nan")),
                     "combinations": ranged["combinations"], "qualified": ranged["qualified"],
                     "model": MODEL,
                     "codon_frequencies": arms["trait"].get("codon_frequencies", "unknown: the arm was not run"),
                     "reading": reading(arms["trait"], arms["control"], ranged)})
    return pd.DataFrame(rows)
