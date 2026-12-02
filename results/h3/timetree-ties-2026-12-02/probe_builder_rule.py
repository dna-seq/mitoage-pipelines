"""What TimeTree says about the nine tied node pairs, before our monotonicity step touched them.

Reads the Coevol input tree for the nine zero-duration branches, maps each tie onto the full dated tree,
and re-queries TimeTree for the parent clade and the child clade with the builder's own rule (up to three
NCBI taxids from each of the first twelve children). Prints what TimeTree returns beside the age the
committed tree carries. Writes nothing into the repositories.
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd
from Bio import Phylo

REPO = Path(sys.argv[1])
OUT = Path(sys.argv[2])
API = "https://api.timetree.org"


def taxids() -> dict:
    d = pd.read_parquet(REPO / "data/input/mitoage/lifespan_observations.parquet")
    d = d.dropna(subset=["ncbi_species_taxid"])
    return {r.slug: int(r.ncbi_species_taxid) for r in d.itertuples()}


def ask(ids: list[int]):
    ids = sorted(set(ids))
    if len(ids) < 2:
        return None, "fewer than two taxids"
    url = f"{API}/mrca/id/{'+'.join(map(str, ids))}/json"
    req = urllib.request.Request(url, headers={"user-agent": "mitoage-pipelines"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                raw = r.read()
            break
        except Exception as e:
            if attempt == 3:
                return None, f"request failed: {type(e).__name__}"
            time.sleep(5)
    try:
        res = json.loads(raw)
    except ValueError:
        return None, "not JSON"
    if not res or len(res.get("found_ids") or []) < 2:
        return None, f"TimeTree found {len(res.get('found_ids') or []) if res else 0} of {len(ids)} ids"
    for key in ("adjusted_age", "precomputed_age"):
        v = res.get(key)
        try:
            age = float(v) if v is not None else None
        except (TypeError, ValueError):
            age = None
        if age is not None and age > 0:
            return age, key
    return None, "no positive age in the answer"


def reps(node, tax: dict) -> list[int]:
    """The builder's rule: up to three taxids from each of the first twelve children."""
    out = []
    kids = node.clades if node.clades else [node]
    for c in kids[:12]:
        got = [tax[t.name.replace("_", "-")] for t in c.get_terminals()
               if t.name.replace("_", "-") in tax]
        out += got[:3]
    return out


def main() -> int:
    tax = taxids()
    co = Phylo.read(REPO / "tests/data/coevol_dated106.nwk", "newick")
    full = Phylo.read(REPO / "data/interim/tree/dated.nwk", "newick")
    depth_full = full.depths()
    total_full = max(v for k, v in depth_full.items() if k.is_terminal())
    age_full = {c: total_full - depth_full[c] for c in full.find_clades()}

    par_co = {ch: c for c in co.find_clades() for ch in c.clades}
    rows = []
    n = 0
    for c in co.find_clades():
        if c is co.root or c.is_terminal() or c.branch_length != 0:
            continue
        n += 1
        p = par_co[c]
        c_tips = [t.name.replace("_", "-") for t in c.get_terminals()]
        p_tips = [t.name.replace("_", "-") for t in p.get_terminals()]
        c_full = full.common_ancestor([t for t in full.get_terminals() if t.name in set(c_tips)])
        p_full = full.common_ancestor([t for t in full.get_terminals() if t.name in set(p_tips)])
        print(f"\n--- tie {n}: committed age {age_full[c_full]:.6f} (child) and "
              f"{age_full[p_full]:.6f} (parent); {len(c_tips)} and {len(p_tips)} Coevol tips, "
              f"{len(c_full.get_terminals())} and {len(p_full.get_terminals())} in the full tree", flush=True)
        c_age, c_why = ask(reps(c_full, tax))
        time.sleep(3)
        p_age, p_why = ask(reps(p_full, tax))
        time.sleep(3)
        print(f"    TimeTree child : {c_age}  ({c_why})", flush=True)
        print(f"    TimeTree parent: {p_age}  ({p_why})", flush=True)
        verdict = "unknown: TimeTree gave no age for one of them"
        gap = None
        if c_age is not None and p_age is not None:
            gap = p_age - c_age
            verdict = ("contradiction: TimeTree puts the parent younger than the child"
                       if gap < 0 else
                       "no contradiction: TimeTree already puts the parent older")
        print(f"    -> {verdict}" + (f", by {abs(gap):.4f} My" if gap is not None else ""), flush=True)
        rows.append({"tie": n, "committed_child": age_full[c_full], "committed_parent": age_full[p_full],
                     "coevol_tips_child": len(c_tips), "full_tips_child": len(c_full.get_terminals()),
                     "full_tips_parent": len(p_full.get_terminals()),
                     "timetree_child": c_age, "timetree_child_note": c_why,
                     "timetree_parent": p_age, "timetree_parent_note": p_why,
                     "gap_parent_minus_child": gap, "verdict": verdict})
    pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
