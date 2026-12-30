"""Put H5's published rate-covariation table beside a rerun's, and say what moved.

    python -I slurm/h5-ortholog-group-compare.py <published erc.tsv> <rerun erc.tsv> \
        <published species.txt> <rerun species.txt>

Written for one question: does reading only the folder's own gene (the fix of 2026-11-28) move H5's numbers?
It reports three things and judges none of them, because the judgement is the maintainer's:

1. the species and proteins the two runs share, since a run on a different matrix is not a comparison;
2. every protein whose correlation moved, largest first, with the two contaminated controls named;
3. the group medians either side, which is what H5's reading actually rests on.

It prints and exits 0 whatever it finds: a difference here is a result, not a failure.
"""
import statistics
import sys
from pathlib import Path

CONTAMINATED = {"RBP4": "anchored on POLR2D before the fix", "TXN": "anchored on TXN2 before the fix",
                "CYC1": "folder also holds cyclin I", "FH": "folder also holds complement factor H",
                "PGAM1": "folder also holds PGAM4"}
VALUES = ["A_mt_rate", "B_complex_IV", "B_complex_III"]


def table(p: Path) -> tuple[dict[str, dict[str, float]], dict[str, str]]:
    """({gene: {column: value}}, {gene: its group}) from an erc.tsv."""
    lines = p.read_text().splitlines()
    head = lines[0].split("\t")
    rows, groups = {}, {}
    for l in lines[1:]:
        if not l.strip():
            continue
        f = l.split("\t")
        r = dict(zip(head, f))
        g = r["gene"]
        groups[g] = r["group"]
        rows[g] = {c: float(r[c]) for c in VALUES if c in r and r[c] not in ("", "nan")}
    return rows, groups


def main(pub: Path, new: Path, pub_sp: Path, new_sp: Path) -> int:
    a, ga = table(pub)
    b, gb = table(new)
    sa = set(pub_sp.read_text().split())
    sb = set(new_sp.read_text().split())
    print(f"species: published {len(sa)}, rerun {len(sb)}, shared {len(sa & sb)}")
    if sa != sb:
        print(f"  only published: {sorted(sa - sb)}")
        print(f"  only rerun:     {sorted(sb - sa)}")
        print("  the two runs are not on the same matrix, so every difference below mixes that in")
    print(f"proteins: published {len(a)}, rerun {len(b)}, shared {len(set(a) & set(b))}")
    for name, missing in (("only published", sorted(set(a) - set(b))), ("only rerun", sorted(set(b) - set(a)))):
        if missing:
            print(f"  {name}: {missing}")

    moved, compared = [], 0
    for g in sorted(set(a) & set(b)):
        for c in VALUES:
            if c in a[g] and c in b[g]:
                compared += 1
                d = b[g][c] - a[g][c]
                if d:
                    moved.append((abs(d), g, c, a[g][c], b[g][c]))
    moved.sort(reverse=True)
    print(f"\n{len(moved)} of the {compared} values both tables hold differ at all; largest first:")
    for _, g, c, x, y in moved[:25]:
        mark = f"   <- {CONTAMINATED[g]}" if g in CONTAMINATED else ""
        print(f"  {g:10} {c:14} {x:+.3f} -> {y:+.3f}  ({y - x:+.3f}){mark}")
    if len(moved) > 25:
        print(f"  ... and {len(moved) - 25} more, all smaller")

    print("\ngroup medians, which is what the reading rests on:")
    groups = sorted({*ga.values(), *gb.values()})
    print(f"  {'group':28} {'n':>4} {'column':14} {'published':>10} {'rerun':>8}")
    for grp in groups:
        for c in VALUES:
            xa = [a[g][c] for g in a if ga.get(g) == grp and c in a[g]]
            xb = [b[g][c] for g in b if gb.get(g) == grp and c in b[g]]
            if not xa or not xb:
                continue
            print(f"  {grp:28} {len(xa):>4} {c:14} {statistics.median(xa):>+10.3f} {statistics.median(xb):>+8.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])))
