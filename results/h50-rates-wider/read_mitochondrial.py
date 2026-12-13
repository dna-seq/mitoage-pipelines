"""H50's reading of the table `mitoport rate-lifespan` wrote: the BH correction over the thirteen
mitochondrial genes, cytochrome b's interval, and the difference of median mass slopes that
METHOD_REVIEW section 1 uses as H42's control in closed form. Reads, computes nothing new."""
import sys

import pandas as pd
from statsmodels.stats.multitest import multipletests

t = pd.read_csv(sys.argv[1], sep="\t")
for norm in ("time_controlled", "broad_denominator"):
    d = t[t.normalisation == norm]
    mt = d[d.group == "mitochondrial"].sort_values("p_lifespan").copy()
    mt["q"] = multipletests(mt.p_lifespan, method="fdr_bh")[1]
    print(f"== {norm}: the thirteen mitochondrial genes on lifespan, mass in the model")
    for _, r in mt.iterrows():
        lo, hi = r.slope_lifespan - 1.96 * r.se_lifespan, r.slope_lifespan + 1.96 * r.se_lifespan
        print(f"  {r.protein:9s} {r.slope_lifespan:+8.4f}  [{lo:+.3f}, {hi:+.3f}]  p={r.p_lifespan:.4f}  q={r.q:.3f}")
    mass = d.groupby("group").slope_mass.median()
    nuc = d[d.group != "mitochondrial"].slope_mass.median()
    print(f"  median mass slope: mitochondrial {mass['mitochondrial']:+.4f}, "
          f"cytosolic {mass['cytosolic control']:+.4f}, other nuclear {mass['other nuclear']:+.4f}, "
          f"all nuclear {nuc:+.4f}")
    print(f"  H42's control in METHOD_REVIEW's closed form (mitochondrial - all nuclear): "
          f"{mass['mitochondrial'] - nuc:+.4f}")
    neg = (d[d.group == "mitochondrial"].slope_mass < 0).sum()
    print(f"  mitochondrial mass slopes below zero: {neg} of 13\n")
