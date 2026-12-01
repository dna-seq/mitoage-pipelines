"""Break each guard of H40's convergence scan (`adaptations/convergence.py`) in turn and check that a test fails.

Run by slurm/h40-convergence.sbatch after the tests have passed on the unbroken code. Each mutation replaces one
line of the source, runs tests/test_adapt_convergence.py, and puts the file back byte for byte (from a copy in
memory: git is not installed on the compute nodes). Prints one line per mutation, "caught" or "SURVIVED", and
exits non-zero if any survived, was not applied, or the file did not come back.

A test that cannot fail guards nothing, so every claim of the registration that this code carries has a break
here: the foreground's identity and its refusals, the primary's definition down to the edge of its comparison,
the range control's two cutoffs and their edges, and each branch of the reading.
"""
import hashlib
import subprocess
import sys
from pathlib import Path

S = Path("src/mitoage_pipelines/adaptations/convergence.py")
TESTS = ["tests/test_adapt_convergence.py"]
MUTATIONS = [
    # the foreground
    (S, "the slug's hyphens left as they are, so no name matches a tip",
     'return slug.replace("-", "_")', "return slug"),
    (S, "the tree's HyPhy labels left on",
     'return re.sub(r"\\{[A-Za-z]+\\}", "", text)', "return text"),
    (S, "the sensitivity definition's rows taken into the foreground",
     'p = p[p.trait.eq(TRAIT) & p.taken.astype(str).eq("True")]',
     'p = p[p.taken.astype(str).eq("True")]'),
    (S, "origins that were not taken (no outgroup, overlapping) taken anyway",
     'p = p[p.trait.eq(TRAIT) & p.taken.astype(str).eq("True")]', "p = p[p.trait.eq(TRAIT)]"),
    (S, "every origin written under one lineage id, so they are one lineage and not many",
     'return "".join(f"{i}\\t{tip(s)}\\n" for i, s in enumerate(slugs, 1))',
     'return "".join(f"1\\t{tip(s)}\\n" for s in slugs)'),
    (S, "a foreground species missing from the tree written anyway",
     'raise SystemExit(f"{len(missing)} foreground species are not in {draw00}: " + ", ".join(missing[:10]))',
     "pass"),
    (S, "the alignment not checked, only the tree",
     "absent = sorted({s for s in slugs if tip(s) not in tips or tip(s) not in names})",
     "absent = sorted({s for s in slugs if tip(s) not in tips})"),
    # the primary
    (S, "a permutation equal to the observation not counted, where csubst counts it",
     "ge = int((kept >= o).sum())", "ge = int((kept > o).sum())"),
    (S, "permutations that gave no value counted in the denominator",
     'return {"p": ge / len(kept), "observed": o, "permutations": int(len(kept)), "ge": ge,',
     'return {"p": ge / len(v), "observed": o, "permutations": int(len(kept)), "ge": ge,'),
    (S, "a table with more than one observation read as if it had one",
     'raise SystemExit(f"{stats_file} holds {len(obs)} observed rows, expected exactly 1")', "pass"),
    (S, "the permutation taken on the whole tree's median, not the foreground's",
     'STAT = "median_omegaCany2spe_fg"', 'STAT = "median_omegaCany2spe_all"'),
    # the range control
    (S, "either cutoff enough, where the registration needs both",
     "q = (d.OCNany2spe >= OCN_MIN) & (d.omegaCany2spe >= OMEGA_MIN)",
     "q = (d.OCNany2spe >= OCN_MIN) | (d.omegaCany2spe >= OMEGA_MIN)"),
    (S, "a combination exactly at both cutoffs not counted",
     "q = (d.OCNany2spe >= OCN_MIN) & (d.omegaCany2spe >= OMEGA_MIN)",
     "q = (d.OCNany2spe > OCN_MIN) & (d.omegaCany2spe > OMEGA_MIN)"),
    # the reading
    (S, "the matched short-lived arm ignored, so its signal is read as the trait's",
     '    if control.get("status") == "tested" and control["p"] < ALPHA:\n'
     '        return "not separated from the matched relatives"',
     "    if False:\n        return \"not separated from the matched relatives\""),
    (S, "a class with no range read as a negative instead of not assessed",
     '    if not ranged["has_range"]:\n'
     '        return "not assessed: no branch combination of this class passes the cutoffs"',
     "    if False:\n        return \"not assessed\""),
    (S, "the direction dropped, so an observation below its permutations counts as convergence",
     'if trait["p"] >= ALPHA or trait["observed"] <= trait["permutation_median"]:',
     'if trait["p"] >= ALPHA:'),
    # what csubst substituted for itself (amendment 3)
    (S, "csubst's own count of the codon frequencies reported as IQ-TREE's fit",
     '        return "counted by csubst from the alignment"', '        return "the IQ-TREE fit"'),
    (S, "a log that says nothing about the frequencies read as if it said IQ-TREE's",
     '    return "unknown: csubst printed neither of the lines this code knows"',
     '    return "the IQ-TREE fit"'),
    (S, "only the first column of csubst's duplicated name read, which is the empty one",
     '    for c in [c for c in row.columns if str(c).split(".")[0] == "fg_enrichment_factor"]:',
     '    for c in [c for c in row.columns if str(c) == "fg_enrichment_factor"]:'),
]


def main() -> int:
    original = S.read_bytes()
    digest = hashlib.sha256(original).hexdigest()
    bad = 0
    try:
        for path, name, old, new in MUTATIONS:
            text = original.decode()
            if text.count(old) != 1:
                print(f"NOT APPLIED ({text.count(old)} matches): {name}")
                bad += 1
                continue
            path.write_text(text.replace(old, new, 1))
            r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-x", "-p", "no:cacheprovider",
                                "--show-capture=no", *TESTS], capture_output=True, text=True)
            failed = [l.split(" - ")[0].removeprefix("FAILED ") for l in r.stdout.splitlines()
                      if l.startswith(("FAILED", "ERROR"))]
            if r.returncode == 0:
                print(f"SURVIVED: {name}")
                bad += 1
            else:
                tail = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else "no output"
                print(f"caught: {name}: {', '.join(failed) or tail}")
            path.write_bytes(original)
    finally:
        S.write_bytes(original)
    back = hashlib.sha256(S.read_bytes()).hexdigest() == digest
    print(f"{len(MUTATIONS) - bad} of {len(MUTATIONS)} mutations caught; source restored: {back}")
    return 0 if bad == 0 and back else 1


if __name__ == "__main__":
    sys.exit(main())
