"""Break each guard of H39's blind scan (`peptides/scan.py`) in turn and check that a test fails.

Run by slurm/h39-scan.sbatch after the tests have passed on the unbroken code. Each mutation replaces one line
of the source, runs tests/test_peptides_scan.py, and puts the file back byte for byte (from a copy: git is not
installed on the compute nodes). Prints one line per mutation, "caught" or "SURVIVED", and exits non-zero if
any survived, was not applied, or the file did not come back.

A test that cannot fail guards nothing, so every claim the scan rests on has a break here: the two routines
scan.py reimplements for speed, the candidate enumeration, the window null's two criteria and its exclusions,
the shuffle's invariants, the family level, and the correction's family.
"""
import hashlib
import subprocess
import sys
from pathlib import Path

S = Path("src/mitoage_pipelines/peptides/scan.py")
TESTS = ["tests/test_peptides_scan.py"]
MUTATIONS = [
    # the candidate enumeration
    (S, "a frame shorter than MIN_CODONS taken as a candidate",
     "        if n < min_codons:\n            continue", "        if n < 0:\n            continue"),
    (S, "the ORF run past its first stop",
     'to_stop = (int(hf["next_stop"][q]) - q) // 3 if hf["next_stop"][q] < BIG else (L - q) // 3',
     "to_stop = (L - q) // 3"),
    (S, "the ORF run past an unknown codon",
     'to_bad = (int(hf["next_bad"][q]) - q) // 3 if hf["next_bad"][q] < BIG else (L - q) // 3',
     "to_bad = (L - q) // 3"),
    (S, "the host's own frame not marked as the host's",
     'host_frame=protein and strand == "+" and q % 3 == 0', 'host_frame=protein and strand == "+"'),
    (S, "a peptide on the light strand placed from the wrong end",
     'q0 = i if pep.strand == "+" else lengths[pep.alignment] - 1 - i', "q0 = i"),
    # the two routines reimplemented for speed
    (S, "the next stop accumulated forwards, so a stop behind the frame counts",
     "nxt = np.minimum.accumulate(arr[:, ::-1, :], axis=1)[:, ::-1, :]",
     "nxt = np.minimum.accumulate(arr, axis=1)"),
    (S, "the nearest stop taken as the farthest",
     "nxt = np.minimum.accumulate(arr[:, ::-1, :], axis=1)[:, ::-1, :]",
     "nxt = np.maximum.accumulate(arr[:, ::-1, :], axis=1)[:, ::-1, :]"),
    (S, "the window's coverage measured over the wrong span",
     'cov = (f.cum_cov[:, q + 3 * n] - f.cum_cov[:, q]) / (3 * n)',
     'cov = (f.cum_cov[:, q + 3 * n] - f.cum_cov[:, q]) / (3 * n + 3)'),
    (S, "the coverage counted from the gene's start, not the window's",
     'cov = (f.cum_cov[:, q + 3 * n] - f.cum_cov[:, q]) / (3 * n)',
     'cov = f.cum_cov[:, q + 3 * n] / (3 * n)'),
    (S, "a frame that runs off the end of a species' gene assessed anyway",
     "off = ~gap & ~early & ~amb & (avail < m)", "off = ~gap & ~early & ~amb & (avail < 0)"),
    (S, "an unknown codon before the stop ignored when calling the frame lost",
     "early = (k_stop < m) & (k_stop < k_bad)", "early = (k_stop < m)"),
    (S, "a frame with no start codon and no early stop left unassessed instead of lost",
     "st[decided & (early | ~start)] = frames.LOST", "st[decided & early] = frames.LOST"),
    # the window null
    (S, "the candidate's own window left in its null",
     "        if (q - c.q0) % 3 == 0 and abs(q - c.q0) < 3 * n:          "
     "# overlaps the candidate in its own frame\n            continue",
     "        if False:\n            continue"),
    (S, "null windows taken from any frame of a protein gene",
     "        if c.protein and q % 3 != c.q0 % 3:\n            continue",
     "        if False:\n            continue"),
    (S, "a window with a stop in human used as a null draw",
     '        if hf["next_stop"][q] - q < 3 * n or hf["next_bad"][q] - q < 3 * n:\n            continue',
     "        if False:\n            continue"),
    (S, "a window counted into a class's null although that class can hardly assess it",
     'drawn[st][name].append(share if k >= frames.SPECIES_MIN else float("nan"))',
     "drawn[st][name].append(share)"),
    (S, "a published peptide keyed without its reading, so another frame at its start wears its name",
     "out[(pep.alignment, pep.strand, PUBLISHED_READING[pep.reading], int(q0))] = pep.name",
     'out[(pep.alignment, pep.strand, "own", int(q0))] = pep.name'),
    (S, "criterion orf not requiring a start codon, so it is criterion open twice",
     'keep = np.ones(len(starts), dtype=bool) if criterion == "open" else is_orf',
     "keep = np.ones(len(starts), dtype=bool)"),
    # the shuffle null
    (S, "a gene whose length is not a multiple of three shuffled as codons anyway",
     '        if L % 3:\n            return "host length not a multiple of 3"', "        if False:\n            pass"),
    (S, "an unknown base in a protein gene ignored before shuffling",
     '        if (codes.codon_index(bases)[0::3][:L // 3] < 0).any():\n            return "unknown base in the host codons"',
     "        if False:\n            pass"),
    (S, "an unknown base in an rRNA gene ignored before shuffling",
     'return "unknown base in the gene" if (bases > 3).any() else ""', 'return ""'),
    (S, "the light strand not complemented, only reversed",
     "return np.where(bases[:, ::-1] < 4, 3 - bases[:, ::-1], 4).astype(np.int8)",
     "return bases[:, ::-1].astype(np.int8)"),
    (S, "the codon index built from the bases in reverse",
     "idx[:, :L - 2] = 16 * b[:, :-2] + 4 * b[:, 1:-1] + b[:, 2:]",
     "idx[:, :L - 2] = 16 * b[:, 2:] + 4 * b[:, 1:-1] + b[:, :-2]"),
    (S, "the family level keeping every species, not one per family",
     '"rep": usable & np.array([s in reps for s in slugs])', '"rep": usable'),
    (S, "p without the observation counted among the draws",
     '"p": float((1 + (v >= o - 1e-12).sum()) / (1 + replicates)), "status": "tested"})',
     '"p": float((v >= o - 1e-12).sum() / replicates), "status": "tested"})'),
    # the correction
    (S, "q corrected across the three readings together, not within each",
     '["null", "criterion", "statistic", "level", "class", "reading"], maintain_order=True):',
     '["null", "criterion", "statistic", "level", "class"], maintain_order=True):'),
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
