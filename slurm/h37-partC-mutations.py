"""Break each guard of H37 part C's gene set and of the isoform anchor in turn, and check that a test fails.

Run by slurm/h37-partC-align.sbatch after the tests have passed on the unbroken code. Each mutation replaces one
line of the source, runs the two test files (stopping at the first failure), and puts the file back byte for byte
from a copy (git is not installed on the compute nodes). Prints one line per mutation, "caught" or "SURVIVED", and
exits non-zero if any survived, was not applied, or the file did not come back.

The guards broken here are the ones part C's gene set and species set rest on: that the amino acid is read from
NCBI's description and never from its GO process terms (DARS2's process term names asparagine), that a gene is
used only when its localisation says mitochondrial or dual, that a set naming two genes for one amino acid is
refused rather than resolved, and that `select`'s isoform anchor is the one asked for, with `first` still the
default so that no published number moves.
"""
import hashlib
import signal
import subprocess
import sys
from pathlib import Path

SY = Path("src/mitoage_pipelines/mitoport/synthetases.py")
SE = Path("src/mitoage_pipelines/mitoport/select.py")
TESTS = ["tests/test_synthetases.py", "tests/test_select_anchor.py", "tests/test_select_ortholog_group.py"]
MUTATIONS = [
    (SY, "the amino acid is read from the GO process terms, not from the description",
     "        aa = amino_acid(description)",
     '        aa = next((amino_acid(p.split("mitochondrial ", 1)[-1].replace("-tRNA aminoacylation", "-tRNA synthetase"))\n'
     '                   for p in processes if p.lower().startswith("mitochondrial ") and "aminoacylation" in p.lower()),\n'
     "                  None) or amino_acid(description)"),
    (SY, "a mitochondrial component alone makes a gene dual",
     '    return "dual" if mito_process else "ambiguous"', '    return "dual"'),
    (SY, "a gene with no mitochondrial component at all is still classified",
     "    if not mito_component:\n        return \"other\"", "    if False:\n        return \"other\""),
    (SY, "the description's own ', mitochondrial' no longer decides",
     '    if description.strip().lower().endswith(", mitochondrial"):', "    if False:"),
    (SY, "a description without a hyphen is not read",
     'm = re.match(r"^([a-z]+yl)[- ]tRNA synthetase\\b", description.strip(), flags=re.IGNORECASE)',
     'm = re.match(r"^([a-z]+yl)-tRNA synthetase\\b", description.strip(), flags=re.IGNORECASE)'),
    (SY, "a fused two-amino-acid description resolves to its first half",
     'm = re.match(r"^([a-z]+yl)[- ]tRNA synthetase\\b", description.strip(), flags=re.IGNORECASE)',
     'm = re.match(r"^([a-z]+yl)[-a-z]*[- ]tRNA synthetase\\b", description.strip(), flags=re.IGNORECASE)'),
    (SY, "two used genes for one amino acid are taken, last one winning",
     '        if r["code"] in used:\n            raise ValueError(f"two genes for {r[\'code\']}: {used[r[\'code\']][\'symbol\']} and {r[\'symbol\']}")',
     "        if False:\n            raise ValueError(\"unreachable\")"),
    (SY, "a used gene that names no amino acid is kept",
     '        if not r["code"]:\n            raise ValueError(f"{r[\'symbol\']} ({r[\'status\']}) names no amino acid in its description: {r[\'description\']!r}")',
     "        if False:\n            raise ValueError(\"unreachable\")"),
    (SY, "an ambiguous or other gene is used too", '        if r["status"] not in USED:', "        if False:"),
    (SE, "'longest' silently gives NCBI's file order back",
     '    if anchor == "longest":\n        return max(human)', '    if anchor == "longest":\n        return human[0]'),
    (SE, "'first' gives the longest instead", '    if anchor == "first":\n        return human[0]',
     '    if anchor == "first":\n        return max(human)'),
    (SE, "a human protein that is not RefSeq anchors the gene",
     'human = [len(s) for a, o, gid, s in prots if o == "Homo sapiens" and a.startswith("NP_")]',
     'human = [len(s) for a, o, gid, s in prots if o == "Homo sapiens"]'),
    (SE, "an unknown anchor falls back instead of refusing",
     '    raise ValueError(f"anchor: expected \'first\' or \'longest\', got {anchor!r}")', "    return human[0]"),
    (SE, "an ortholog set with no human RefSeq protein is not refused",
     '    if not human:\n        raise ValueError("no human RefSeq protein in the ortholog set")',
     "    if not human:\n        return 0"),
    (SE, "the other gene in the ortholog folder is read too",
     "        kept = [p for p in prots if group.get(p[2]) == mine]", "        kept = list(prots)"),
    (SE, "the largest ortholog group wins even when a human gene carries the folder's symbol",
     "    if len(named) == 1:\n        return named[0], f\"the human gene named {gene}\"",
     "    if False:\n        return named[0], f\"the human gene named {gene}\""),
    (SE, "a fallback between two equally large groups is guessed instead of refused",
     '    if len(ranked) > 1 and len(ranked[0][1]) == len(ranked[1][1]):', "    if False:"),
    (SE, "a folder where no gene is grouped at all is not refused",
     '    if not group:\n        raise ValueError(f"{report}: no gene is in an NCBI ortholog group, so {gene}\'s own group cannot be told")',
     "    if False:\n        raise ValueError(\"unreachable\")"),
    (SE, "a gene NCBI puts in no ortholog group is given one anyway",
     "        if gg:\n            group[gid] = gg[0][\"id\"]", '        group[gid] = gg[0]["id"] if gg else "none"'),
    (SE, "the default anchor moves off the published rule",
     'classes: tuple[str, ...] = ("Mammalia",), anchor: str = "first"',
     'classes: tuple[str, ...] = ("Mammalia",), anchor: str = "longest"'),
]


def main() -> int:
    # Slurm's time limit (and kill) send SIGTERM: raise, so that `finally` puts the source back
    signal.signal(signal.SIGTERM, lambda *_: sys.exit("terminated: sources put back"))
    originals = {f: f.read_bytes() for f in {m[0] for m in MUTATIONS}}
    digests = {f: hashlib.sha256(b).hexdigest() for f, b in originals.items()}
    bad = 0
    try:
        for path, name, old, new in MUTATIONS:
            text = originals[path].decode()
            if text.count(old) != 1:
                print(f"NOT APPLIED (line found {text.count(old)} times): {name}"); bad += 1; continue
            path.write_text(text.replace(old, new, 1))
            r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-x", "-p", "no:cacheprovider", "--show-capture=no", *TESTS],
                               capture_output=True, text=True)
            failed = [l.split(" - ")[0].removeprefix("FAILED ") for l in r.stdout.splitlines() if l.startswith(("FAILED", "ERROR"))]
            if r.returncode == 0:
                print(f"SURVIVED: {name}"); bad += 1
            else:
                print(f"caught: {name}: {', '.join(failed) or r.stdout.strip().splitlines()[-1]}", flush=True)
            path.write_bytes(originals[path])
    finally:
        for f, b in originals.items():
            f.write_bytes(b)
    back = all(hashlib.sha256(f.read_bytes()).hexdigest() == d for f, d in digests.items())
    print(f"{len(MUTATIONS) - bad} of {len(MUTATIONS)} mutations caught; sources restored: {back}")
    return 0 if bad == 0 and back else 1


if __name__ == "__main__":
    sys.exit(main())
