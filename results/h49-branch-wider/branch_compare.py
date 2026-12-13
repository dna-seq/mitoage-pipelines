"""H49: the branch-level comparison on H47's widened matrix, as H43 made it.

Per branch, the median contribution over a group's proteins -- the same aggregation `species_scores` uses,
with every branch kept instead of only the terminal ones -- then a one-sided Wilcoxon signed-rank per
branch, the complex's nuclear subunits against the cytosolic controls.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, "src")
from mitoage_pipelines.mitoport import complexes_lifespan as cl
from mitoage_pipelines.mitoport.coupling_lifespan import CONTROL
from mitoage_pipelines import genes as gene_lists

P = Path("data/interim/mitoport/h47-0.02")
groups = gene_lists.groups_with_complexes_i_and_v()
series = cl.series_for(("I", "IV", "V"))
frame, used = cl.contributions(P/"genes.txt", P/"bl", groups, series)
terminal = sum(1 for k in used if len(k) == 1)
print(f"branches used: {len(used)}  ({terminal} terminal, {len(used)-terminal} internal)")

def per_branch(cx, grp):
    out = []
    for i in range(len(used)):
        vals = frame.iloc[i][(cx, grp)].to_numpy(dtype=float)
        vals = vals[np.isfinite(vals)]
        out.append(float(np.median(vals)) if len(vals) else np.nan)
    return np.array(out)

print(f"{'complex':8} {'subunits':>9} {'branches':>9} {'med primary':>12} {'med control':>12} {'med diff':>10} {'positive':>10} {'p':>9}")
for cx in ("I", "IV", "V"):
    nuc = cl.NUCLEAR_OF[cx]
    n_sub = len([c for c in frame.columns if c[0] == cx and c[1] == nuc])
    a, b = per_branch(cx, nuc), per_branch(cx, CONTROL)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    st, p = stats.wilcoxon(a, b, alternative="greater")
    d = a - b
    print(f"{cx:8} {n_sub:9d} {len(a):9d} {np.median(a):+12.4f} {np.median(b):+12.4f} {np.median(d):+10.4f} "
          f"{int((d>0).sum()):>5}/{len(d):<4} {p:9.5f}")
