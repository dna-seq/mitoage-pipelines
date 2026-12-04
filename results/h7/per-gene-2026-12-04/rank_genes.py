"""Per-gene evidence across H7's 655 sister-pair tests, at a relaxed threshold.

Anton, 2026-12-04: get the signal instead of cutting it with too much threshold.
So this ranks genes by how often they are named at nominal p < 0.05 and asks
whether the directions agree, rather than reporting only what clears q < 0.05.
"""
import sys
from pathlib import Path
import pandas as pd

d = pd.read_csv(Path(sys.argv[1]), sep="\t")
print(f"{len(d)} tests, {d.gene.nunique()} genes, "
      f"classes {sorted(d['class'].unique())}, norms {sorted(d.normalisation.unique())}\n")

hit = d[d.p < 0.05]
print(f"nominal p < 0.05: {len(hit)} of {len(d)} rows "
      f"({len(hit)/len(d):.1%}; chance gives 5%)\n")

rows = []
for g, sub in hit.groupby("gene"):
    pos = (sub.slope > 0).sum()
    rows.append({"gene": g, "hits": len(sub), "pos": pos, "neg": len(sub) - pos,
                 "best_p": sub.p.min(), "best_q": sub.q.min(),
                 "classes": ",".join(sorted(sub["class"].unique())),
                 "norms": ",".join(sorted(sub.normalisation.unique()))})
t = pd.DataFrame(rows).sort_values(["hits", "best_p"], ascending=[False, True])
tests_per_gene = d.groupby("gene").size()
t["of"] = t.gene.map(tests_per_gene)
print(t[["gene", "hits", "of", "pos", "neg", "best_p", "best_q", "classes", "norms"]]
      .to_string(index=False))

print("\nGenes never named at nominal p < 0.05:",
      ", ".join(sorted(set(d.gene) - set(hit.gene))) or "none")
