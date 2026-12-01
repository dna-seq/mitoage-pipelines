"""H40's controls 1 and 4, and the numbers the registration named in advance for them.

Arguments: WORK (H40's folder, one subfolder per class) REBUILT (a second `adapt longevity-pairs` folder) PGKDIR
(an empty folder for the bundled example). Prints one line per check and exits non-zero if any fails; the job
reads nothing of the primary before this has passed.

Control 1 is the tool reproducing its own published example, with the numbers measured on 2026-12-01 before the
registration was committed, plus amendment 1's equality: the p recomputed from the table equals the p csubst
prints. Control 4 is the foreground being H26's, columns compared against the committed `results/h26` tables.
Control 2 (the matched relatives) and control 3 (the range) are read beside the primary, by the readout.
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from mitoage_pipelines.adaptations import convergence as cv  # noqa: E402

# measured 2026-12-01 on csubst 1.19.0 / IQ-TREE 3.1.4, before the registration was committed
PGK = {"combinations": 1682, "num_fg": 9, "num_qualified_fg": 1, "enrichment": 186.9,
       "branches": ("23", "51"), "OCNany2spe": 5.0620, "ECNany2spe": 0.3553, "omegaCany2spe": 12.3369}
# How close the example comes back. Flat for the counts, the branch pair and the two substitution counts, which
# four fits reproduced to 4 decimals; 0.005 for omegaCany2spe, their ratio, because the example's numbers rest on
# an IQ-TREE fit csubst makes itself, and a fresh fit of the same data moves it: 12.3369 (the run the
# registration quoted), 12.3370, 12.3354, 12.3365, a spread of 0.0016. The tolerance is three times that spread.
# Measured on 2026-12-01 **after** the registered run, which this line's first version failed; see amendment 4.
OMEGA_TOLERANCE = 0.005
FOREGROUND_COLUMNS = ["clade", "sp_trait", "sp_other", "outgroup", "taken", "trait"]
H26 = Path("results/h26")


def say(ok: bool, text: str) -> bool:
    print(("PASS: " if ok else "FAIL: ") + text, flush=True)
    return ok


def control_1(pgkdir: Path) -> bool:
    """The tool reproduces its own published example, to the decimals the registration printed."""
    pgkdir.mkdir(parents=True, exist_ok=True)
    csubst = cv.external.find("csubst")
    subprocess.run([csubst, "dataset", "--name", "PGK", "--force", "yes"], cwd=pgkdir, check=True)
    subprocess.run([csubst, "analyze", "--alignment_file", "alignment.fa.gz", "--rooted_tree_file", "tree.nwk",
                    "--foreground", "foreground.txt", "--threads", "4", "--outdir", "run"], cwd=pgkdir, check=True)
    d = pd.read_csv(pgkdir / "run" / "csubst_cb_2.tsv", sep="\t")
    s = pd.read_csv(pgkdir / "run" / "csubst_cb_stats.tsv", sep="\t")
    fg = d[d.is_fg.astype(str).eq("Y")]
    ok = say(len(d) == PGK["combinations"], f"PGK: {len(d)} branch combinations, expected {PGK['combinations']}")
    ok &= say(len(fg) == PGK["num_qualified_fg"],
              f"PGK: {len(fg)} qualifying foreground combination(s), expected {PGK['num_qualified_fg']}")
    if len(fg) == 1:
        r = fg.iloc[0]
        ok &= say((str(r.branch_id_1), str(r.branch_id_2)) == PGK["branches"],
                  f"PGK: the qualifying pair is {r.branch_id_1} and {r.branch_id_2}, expected {PGK['branches']}")
        for k in ("OCNany2spe", "ECNany2spe"):
            ok &= say(abs(float(r[k]) - PGK[k]) < 5e-5, f"PGK: {k} = {float(r[k]):.4f}, expected {PGK[k]:.4f}")
        w = abs(float(r.omegaCany2spe) - PGK["omegaCany2spe"])
        ok &= say(w < OMEGA_TOLERANCE, f"PGK: omegaCany2spe = {float(r.omegaCany2spe):.4f}, expected "
                                       f"{PGK['omegaCany2spe']:.4f} +/- {OMEGA_TOLERANCE} (off by {w:.4f})")
    e = cv.enrichment(s.iloc[[0]])
    ok &= say(abs(e - PGK["enrichment"]) < 0.05, f"PGK: enrichment factor {e:.1f}, expected {PGK['enrichment']}")
    return ok


def control_1b(work: Path) -> bool:
    """Amendment 1: the p recomputed from the table equals the p csubst printed, in every run that was made."""
    ok = True
    for cls in cv.CLASSES:
        for arm in cv.ARMS:
            d = work / cls / arm
            if not (d / "csubst_cb_stats.tsv").is_file():
                ok &= say(False, f"{cls}/{arm}: no csubst output")
                continue
            r = cv.read_run(d)
            same = r["status"] != "tested" or abs(r["p"] - r["logged_p"]) < 5e-9
            ok &= say(bool(same), f"{cls}/{arm}: p recomputed {r['p']}, p csubst printed {r['logged_p']}")
    return ok


def control_4(work: Path, rebuilt: Path) -> bool:
    """The foreground is H26's: the pairs rebuilt here agree with the committed tables on the columns that
    define it. The distance columns are left out on purpose; they were corrected on 2026-11-18 and no origin,
    partner or outgroup moved with them."""
    ok = True
    for cls in cv.CLASSES:
        a = pd.read_csv(H26 / cls / "pairs.tsv", sep="\t")[FOREGROUND_COLUMNS]
        b = pd.read_csv(rebuilt / cls / "pairs.tsv", sep="\t")[FOREGROUND_COLUMNS]
        ok &= say(a.equals(b), f"{cls}: the rebuilt pairs agree with results/h26 on {len(FOREGROUND_COLUMNS)} "
                               f"columns ({len(a)} rows against {len(b)})")
        o = cv.origins(H26 / cls / "pairs.tsv")
        fg = (work / cls / "foreground_trait.txt").read_text().splitlines()
        ok &= say(len(fg) == len(o), f"{cls}: {len(fg)} foreground lineages, {len(o)} taken origins")
        ok &= say([l.split("\t")[1] for l in fg] == [cv.tip(s) for s in o.sp_trait],
                  f"{cls}: the foreground is those origins, in their order")
    return ok


def main(argv: list[str]) -> int:
    work, rebuilt, pgkdir = (Path(a) for a in argv[:3])
    ok = control_1(pgkdir)
    ok &= control_4(work, rebuilt)
    ok &= control_1b(work)
    print("controls: " + ("all pass" if ok else "AT LEAST ONE FAILED; the primary is not read"), flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
