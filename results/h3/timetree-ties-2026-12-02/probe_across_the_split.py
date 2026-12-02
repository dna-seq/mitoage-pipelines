"""Is the tie an artifact of which species we ask TimeTree about?

A parent node's age is the divergence between its child clade and that child's sibling. The builder asks
TimeTree with up to three taxids from each of the first twelve children, which for a parent whose extra
species sit beyond that window can resolve to the same TimeTree node as the child, returning the same age
and so a zero-duration branch. This asks the parent again with reps taken deliberately from BOTH sides of
its split, which is the divergence actually wanted, and compares.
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


def ask(ids):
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
        return None, "TimeTree found fewer than two of the ids"
    for key in ("adjusted_age", "precomputed_age"):
        v = res.get(key)
        try:
            age = float(v) if v is not None else None
        except (TypeError, ValueError):
            age = None
        if age is not None and age > 0:
            return age, key
    return None, "no positive age in the answer"


def main() -> int:
    d = pd.read_parquet(REPO / "data/input/mitoage/lifespan_observations.parquet").dropna(
        subset=["ncbi_species_taxid"])
    tax = {r.slug: int(r.ncbi_species_taxid) for r in d.itertuples()}
    co = Phylo.read(REPO / "tests/data/coevol_dated106.nwk", "newick")
    full = Phylo.read(REPO / "data/interim/tree/dated.nwk", "newick")
    dep = full.depths()
    total = max(v for k, v in dep.items() if k.is_terminal())
    age = {c: total - dep[c] for c in full.find_clades()}
    by_name = {t.name: t for t in full.get_terminals()}

    par = {ch: c for c in co.find_clades() for ch in c.clades}
    rows, n = [], 0
    for c in co.find_clades():
        if c is co.root or c.is_terminal() or c.branch_length != 0:
            continue
        n += 1
        p = par[c]
        c_tips = {t.name.replace("_", "-") for t in c.get_terminals()}
        p_tips = {t.name.replace("_", "-") for t in p.get_terminals()}
        c_full = full.common_ancestor([by_name[t] for t in c_tips if t in by_name])
        p_full = full.common_ancestor([by_name[t] for t in p_tips if t in by_name])
        inside = {t.name for t in c_full.get_terminals()}
        outside = [t.name for t in p_full.get_terminals() if t.name not in inside]
        a = [tax[s] for s in sorted(inside) if s in tax][:3]
        b = [tax[s] for s in sorted(outside) if s in tax][:3]
        committed = age[p_full]
        got, why = ask(a + b)
        time.sleep(3)
        verdict = "unknown: TimeTree gave no age"
        if got is not None:
            verdict = ("the tie is an artifact of which species were asked about: both sides give an older parent"
                       if got > age[c_full] + 1e-9 else
                       "still tied or younger even asking across the split")
        print(f"tie {n}: parent committed {committed:.4f}, child {age[c_full]:.4f}; "
              f"asking across the split with {len(a)} inside + {len(b)} outside -> {got} ({why})\n    {verdict}",
              flush=True)
        rows.append({"tie": n, "committed_parent": committed, "committed_child": age[c_full],
                     "n_inside": len(a), "n_outside": len(b), "timetree_across_split": got,
                     "note": why, "verdict": verdict})
    pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
