"""The four positive controls of `results/h39/registration.md`, run on the scan's own output.

Takes paths as arguments, so it carries no machine path:
    h39-controls.py SCAN_DIR H15_NULLS BUILD_DIR
      SCAN_DIR    the folder holding candidates.tsv and scan.tsv
      H15_NULLS   H15's nulls.tsv for the same build (results/job4-peptides/0f4e970/nulls.tsv)
      BUILD_DIR   the build the scan ran on

Prints one block per control and exits non-zero if any fails. The registration says a failure stops the run and
is explained before any candidate is read, so the job runs this before it reports anything.
"""
import sys
from pathlib import Path

import polars as pl

sys.path.insert(0, "src")
from mitoage_pipelines.peptides import codes, frames, scan            # noqa: E402
from mitoage_pipelines.peptides.catalogue import PEPTIDES             # noqa: E402

# H15 names a peptide's own published reading "own"; the scan's three readings name it exactly.
PUBLISHED = {"standard": "standard", "mito": "own", "mito_agr_r": "own_agr_r"}
TOL_EXACT = 1e-6
TOL_MONTE_CARLO = 0.05


def recovery(data: Path, cand: pl.DataFrame) -> tuple[bool, list[str]]:
    """Control 1: every catalogued frame of at least MIN_CODONS codons is a candidate, at its published start."""
    sp = frames.species_table(data)
    meta = {r["slug"]: r for r in sp.iter_rows(named=True)}
    code_of = {s: int(r["transl_table"]) for s, r in meta.items()}
    hosts: dict = {}
    lines, ok = [], True
    for pep in PEPTIDES:
        pc = frames.placed(data, pep, set(meta), hosts)
        reading = PUBLISHED[pep.reading]
        hf = scan.human_frame(hosts[(pep.alignment, pep.strand)],
                              codes.tables(code_of["homo-sapiens"], reading))
        n = scan.orf_length(hf, pc.q0)
        hit = cand.filter((pl.col("gene") == pep.alignment) & (pl.col("strand") == pep.strand)
                          & (pl.col("reading") == reading) & (pl.col("human_index") == pc.q0))
        if n < scan.MIN_CODONS:
            lines.append(f"  {pep.name:10s} not a candidate: its ORF is {n} codons, under {scan.MIN_CODONS}")
            continue
        if hit.height != 1:
            lines.append(f"  {pep.name:10s} MISSING at {pep.alignment} {pep.strand} {reading} index {pc.q0}")
            ok = False
            continue
        row = hit.row(0, named=True)
        label = row["catalogued"] or ""
        mark = "" if label == pep.name else f"  LABELLED {label or 'nothing'}"
        if label != pep.name:
            ok = False
        lines.append(f"  {pep.name:10s} found, {row['codons']} codons, kept in "
                     f"{row['species_kept']} of {row['species_assessed']} assessed{mark}")
    return ok, lines


def window_matches_h15(scanned: pl.DataFrame, h15: pl.DataFrame, cand: pl.DataFrame) -> tuple[bool, list[str]]:
    """Control 2: the window null under criterion `orf` is H15's own number, to the last digit."""
    named = cand.filter(pl.col("catalogued") != "").select("candidate", "catalogued", "reading")
    pub = {p.name: PUBLISHED[p.reading] for p in PEPTIDES}
    mine = (scanned.filter((pl.col("null") == "window") & (pl.col("criterion") == "orf"))
            .join(named, on="candidate", how="inner"))
    lines, ok, compared = [], True, 0
    for row in mine.iter_rows(named=True):
        peptide = row["catalogued"]
        h15_reading = "own" if row["reading"] == pub[peptide] else "standard"
        if row["reading"] not in (pub[peptide], "standard"):
            continue
        other = h15.filter((pl.col("peptide") == peptide) & (pl.col("reading") == h15_reading)
                           & (pl.col("null") == "window") & (pl.col("statistic") == row["statistic"])
                           & (pl.col("class") == row["class"]))
        if other.height != 1:
            continue
        o = other.row(0, named=True)
        compared += 1
        same = (int(o["n"]) == int(row["n"]) and int(o["null_size"]) == int(row["null_size"])
                and _close(o["p"], row["p"], TOL_EXACT) and _close(o["observed"], row["observed"], TOL_EXACT)
                and _close(o["null_mean"], row["null_mean"], TOL_EXACT))
        if not same:
            ok = False
            lines.append(f"  DIFFERS {peptide} {row['statistic']} {row['class']}: "
                         f"scan n={row['n']} windows={row['null_size']} p={row['p']} obs={row['observed']} "
                         f"vs H15 n={o['n']} windows={o['null_size']} p={o['p']} obs={o['observed']}")
    lines.insert(0, f"  {compared} window-null cells compared with H15, {'all equal' if ok else 'SOME DIFFER'}")
    if compared == 0:
        ok = False
        lines.append("  nothing was compared: the control did not run")
    return ok, lines


def shuffle_matches_h15(scanned: pl.DataFrame, h15: pl.DataFrame, cand: pl.DataFrame) -> tuple[bool, list[str]]:
    """Control 3: the synonymous null agrees with H15 within Monte Carlo error (the draws are seeded apart)."""
    named = cand.filter(pl.col("catalogued") != "").select("candidate", "catalogued", "reading")
    pub = {p.name: PUBLISHED[p.reading] for p in PEPTIDES}
    mine = (scanned.filter((pl.col("null") == "synonymous") & (pl.col("level") == "family")
                           & (pl.col("statistic") == "kept") & (pl.col("status") == "tested"))
            .join(named, on="candidate", how="inner"))
    lines, ok, compared, worst = [], True, 0, 0.0
    for row in mine.iter_rows(named=True):
        peptide = row["catalogued"]
        h15_reading = "own" if row["reading"] == pub[peptide] else "standard"
        other = h15.filter((pl.col("peptide") == peptide) & (pl.col("reading") == h15_reading)
                           & (pl.col("null") == "synonymous") & (pl.col("level") == "family")
                           & (pl.col("statistic") == "kept") & (pl.col("class") == row["class"])
                           & (pl.col("status") == "tested"))
        if other.height != 1:
            continue
        o = other.row(0, named=True)
        compared += 1
        gap = abs(float(o["p"]) - float(row["p"]))
        worst = max(worst, gap)
        if gap > TOL_MONTE_CARLO:
            ok = False
            lines.append(f"  DIFFERS {peptide} {row['class']}: scan p={row['p']:.4f} vs H15 p={o['p']:.4f} "
                         f"(gap {gap:.4f} over {TOL_MONTE_CARLO})")
    lines.insert(0, f"  {compared} synonymous cells compared with H15, largest gap {worst:.4f} "
                    f"(allowed {TOL_MONTE_CARLO})")
    return ok, lines


def host_frame_ranks(cand: pl.DataFrame) -> tuple[bool, list[str]]:
    """Control 4: in every protein gene the host's own frame is among the best kept of that gene's candidates."""
    c = cand.filter(pl.col("species_assessed") > 0).with_columns(
        (pl.col("species_kept") / pl.col("species_assessed")).alias("kept_share"))
    lines, ok = [], True
    for (gene, reading), g in c.filter(pl.col("gene").str.ends_with(".codon")).group_by(
            ["gene", "reading"], maintain_order=True):
        host = g.filter(pl.col("host_frame"))
        rest = g.filter(~pl.col("host_frame"))
        if host.height == 0 or rest.height == 0:
            continue
        hm, rm = host["kept_share"].median(), rest["kept_share"].median()
        best = g.sort("kept_share", descending=True)
        rank = [i for i, r in enumerate(best.iter_rows(named=True), 1) if r["host_frame"]][0]
        good = hm > rm
        ok = ok and good
        lines.append(f"  {gene:12s} {reading:10s} host frames median {hm:.3f} against the rest {rm:.3f}, "
                     f"best host frame at rank {rank} of {g.height}{'' if good else '   NOT ABOVE'}")
    return ok, lines


def _close(a, b, tol) -> bool:
    if a is None or b is None:
        return a is None and b is None
    return abs(float(a) - float(b)) <= tol


def main(argv: list[str]) -> int:
    scan_dir, h15_path, build = Path(argv[0]), Path(argv[1]), Path(argv[2])
    cand = pl.read_csv(scan_dir / "candidates.tsv", separator="\t")
    scanned = pl.read_csv(scan_dir / "scan.tsv", separator="\t")
    h15 = pl.read_csv(h15_path, separator="\t")
    checks = [
        ("1. the catalogued peptides are recovered", *recovery(build, cand)),
        ("2. the window null reproduces H15 exactly", *window_matches_h15(scanned, h15, cand)),
        ("3. the synonymous null agrees within Monte Carlo error", *shuffle_matches_h15(scanned, h15, cand)),
        ("4. the host gene's own frame ranks at the top", *host_frame_ranks(cand)),
    ]
    bad = 0
    for title, ok, lines in checks:
        print(f"\n{title}: {'PASSED' if ok else 'FAILED'}")
        for line in lines:
            print(line)
        bad += 0 if ok else 1
    print(f"\n{len(checks) - bad} of {len(checks)} controls passed")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
