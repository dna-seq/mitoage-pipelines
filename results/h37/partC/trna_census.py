"""Does part A's tRNA alignment carry part C's mammals, and how many variable columns has each gene there?

    python -I results/h37/partC/trna_census.py <part A rna/ folder> <its alignments.tsv> <part C species.txt>

The floor of 20 variable columns was fixed in results/h37/partC/README.md on 2026-11-29, before these counts
existed; this only applies it. Each alignment's SHA-256 is re-checked against the table part A recorded, so a
file that moved since is named rather than read as if it had not.
"""
import hashlib
import sys
from pathlib import Path

ALN, TSV, SPECIES = (Path(x) for x in sys.argv[1:4])   # part A's rna/ folder, its alignments.tsv, part C's species.txt


def read_fasta(p):
    out, name, buf = {}, None, []
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            if name: out[name] = "".join(buf)
            name, buf = line[1:].strip(), []
        else: buf.append(line.strip())
    if name: out[name] = "".join(buf)
    return out


def main():
    want = SPECIES.read_text().split()
    digests = {}
    for l in TSV.read_text().splitlines()[1:]:
        f = l.split("\t")
        digests[f[0]] = (f[-1], int(f[5]))
    print(f"part C species: {len(want)}")
    print(f"{'gene':16} {'digest':8} {'present':>7} {'missing':>7} {'cols':>5} {'variable':>8} {'informative':>11}  verdict")
    bad = []
    for g in sorted(x for x in digests if x.startswith("tRNA")):
        p = ALN / (g.replace("(", "_").replace(")", "") + ".nt.fasta")
        raw = p.read_bytes()
        ok = hashlib.sha256(raw).hexdigest() == digests[g][0]
        a = read_fasta(p)
        have = [s for s in want if s in a]
        rows = [a[s].upper() for s in have]
        L = len(rows[0])
        var = inf = 0
        for i in range(L):
            col = [r[i] for r in rows]
            res = [c for c in col if c in "ACGT"]
            if len({*res}) > 1: var += 1
            if len(res) >= 0.5 * len(rows) and len({*res}) > 1: inf += 1
        verdict = "tested" if var >= 20 else "NOT ASSESSED (under 20 variable columns)"
        if var < 20: bad.append(g)
        print(f"{g:16} {'ok' if ok else 'DIFFERS':8} {len(have):>7} {len(want)-len(have):>7} {L:>5} {var:>8} {inf:>11}  {verdict}")
    print(f"\ngenes under the pre-registered floor: {bad or 'none'}")
    return 0


sys.exit(main())
