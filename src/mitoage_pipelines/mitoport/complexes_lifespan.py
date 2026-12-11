"""H43: does the mito-nuclear coupling of complexes I and V depend on lifespan?

H41 asked this of complex IV: the positive control passed and the primary was null. Complex III needs no
run, since all nine of its nuclear proteins are already in H41's matrix and H41 scored it. The two complexes
never asked are I (seven mitochondrial subunits, 37 nuclear) and V (two mitochondrial subunits, 15 nuclear).

Nothing new is measured. The quantity is H41's: the per-branch decomposition of H5's rate-covariation
correlation, whose per-species score is the median over a complex's nuclear subunits. Only the complex
changes, so `check_decomposition` still has to reproduce `erc.tsv` or the score means nothing.

Two things in the reading were fixed in docs/HYPOTHESES.md (H43) before this file was written:

- **Two primary tests, corrected by Holm over the two.** H41's complex IV is not pooled in: it was its own
  registered single test, and re-counting it here would change a published reading after the fact.
- **A positive control per complex, and no lifespan number is read for a complex whose control fails.**
  Each complex's score must beat the cytosolic controls' by a one-sided Wilcoxon signed-rank test, which is
  H5's own coupling result re-expressed per species. The controls are independent, so one complex may be
  read while the other is not.

The trap this module exists to not fall into: `rate_matrix` builds the cytosolic control group as every
nuclear gene *in no group*, and `genes.GROUPS` names neither complex I nor complex V. Run with the default
groups, all 52 subunits under test would land in the control set and each complex would be compared against
a control containing itself. `groups_with_complexes_i_and_v` adds them, and `check_control_is_clean`
asserts it rather than trusting it.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from .. import genes as gene_lists
from .coupling_lifespan import (CONTROL, check_decomposition, contributions, rate_matrix, regress,
                                species_scores)

COMPLEXES = ("I", "V")
#: The nuclear group of each complex `wilcoxon_control` can be asked about. I and V are what H43 and H44
#: test; III and IV are here so another module may use that same control with complex IV as its *positive*
#: control (H46). Adding keys changes nothing for H43 or H44: both pass `complexes` explicitly and neither
#: iterates this map.
NUCLEAR_OF = {"I": "complex I nuclear", "III": "complex III nuclear",
              "IV": "complex IV nuclear", "V": "complex V nuclear"}


def series_for(complexes=COMPLEXES) -> dict[str, list[str]]:
    """The mitochondrial series of each complex under test, from the one place that names them."""
    return {cx: list(gene_lists.MT_OF_COMPLEX[cx]) for cx in complexes}


def check_control_is_clean(groups: dict[str, list[str]], ctrl: list[str], complexes=COMPLEXES) -> None:
    """No protein under test may sit in the cytosolic control group.

    Without this the control is built from `GROUPS`, which names neither complex I nor complex V, and every
    subunit under test joins the control set: the positive control would then compare each complex against
    a set containing that complex, which cannot fail for the wrong reason because it cannot fail at all.
    """
    bad = sorted(set(ctrl) & {g for cx in complexes for g in groups[NUCLEAR_OF[cx]]})
    if bad:
        raise ValueError(
            f"{len(bad)} proteins under test are in the '{CONTROL}' group: {bad[:6]}... The control would "
            "contain the complexes it is meant to be independent of. Pass "
            "`genes.groups_with_complexes_i_and_v()` as `groups`.")
    for cx in complexes:
        if not groups.get(NUCLEAR_OF[cx]):
            raise ValueError(f"group '{NUCLEAR_OF[cx]}' is empty or missing; complex {cx} has nothing to score")


def wilcoxon_control(scores: pd.DataFrame, cx: str) -> dict:
    """H5's coupling result per species: the complex must beat the cytosolic controls on its own series."""
    primary, control = f"{NUCLEAR_OF[cx]} / mt {cx}", f"{CONTROL} / mt {cx}"
    paired = scores.dropna(subset=[primary, control])
    if len(paired) < 10:
        raise ValueError(f"complex {cx}: only {len(paired)} species have both a score and a control score")
    _stat, p = stats.wilcoxon(paired[primary], paired[control], alternative="greater")
    return {"complex": cx, "n": len(paired), "p_control": float(p),
            "median_primary": float(paired[primary].median()),
            "median_control": float(paired[control].median()), "control_passed": bool(p < 0.05)}


def main(genes_file: Path, bl_dir: Path, erc_file: Path, composition: Path, tree_file: Path,
         out: Path, quality_file: Path | None = None,
         complexes: tuple[str, ...] = COMPLEXES) -> None:
    """`out` is the table to write; a second table of the controls is written beside it.

    `complexes` is which complexes this run asks about. It is not always both: a matrix built for one
    complex alone (H44, desk #144 option 2) carries that complex's nuclear subunits and not the other's,
    and asking for a complex the matrix does not hold is a failure, not an empty row.
    """
    out.parent.mkdir(parents=True, exist_ok=True)
    groups_in = gene_lists.groups_with_complexes_i_and_v()
    series = series_for(complexes)

    _M, _keys, groups, ctrl, _bg, _mtmean, _ok = rate_matrix(genes_file, bl_dir, groups_in)
    check_control_is_clean(groups, ctrl, complexes)
    print(f"cytosolic control group: {len(ctrl)} proteins, none of them under test")

    frame, used = contributions(genes_file, bl_dir, groups_in, series)
    check_decomposition(frame, erc_file)          # the score must still be H5's correlation taken apart
    scores = species_scores(frame, used)
    print(f"{len(scores)} species have a terminal branch in the matrix")

    traits = pd.read_csv(composition, sep="\t")[["slug", "ll", "lm"]]
    if quality_file is not None:
        okq = set(quality_file.read_text().split())
        traits = traits[traits.slug.isin(okq)]
        print(f"lifespan of high or acceptable quality: {len(traits)} species in the trait table")
    matched = set(scores.slug) & set(traits.slug)
    print(f"species with a score and a usable lifespan: {len(matched)} of {len(scores)}")
    if len(matched) < 10:
        raise ValueError(
            f"only {len(matched)} of {len(scores)} species with a coupling score have a lifespan in "
            f"{composition}. This is a naming or coverage failure, not a result: the scores are named like "
            f"{sorted(scores.slug)[:2]} and the traits like {sorted(traits.slug)[:2]}.")

    controls = pd.DataFrame([wilcoxon_control(scores, cx) for cx in complexes])
    print("\npositive control, per complex (one-sided Wilcoxon signed-rank, the complex greater):")
    print(controls.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    rows = [regress(scores, traits, tree_file, c) for c in scores.columns if c != "slug"]
    res = pd.DataFrame(rows)
    primaries = [f"{NUCLEAR_OF[cx]} / mt {cx}" for cx in complexes]
    res["is_primary"] = res.score.isin(primaries)
    # Holm over the two primaries only; the negative controls are reported uncorrected, as in H41.
    res["p_holm"] = np.nan
    res.loc[res.is_primary, "p_holm"] = multipletests(
        res.loc[res.is_primary, "p"], method="holm")[1]
    passed = dict(zip(controls["complex"], controls.control_passed))
    res["complex"] = [next((cx for cx in complexes if s.endswith(f"/ mt {cx}")), "") for s in res.score]
    res["control_passed"] = [passed.get(cx, False) for cx in res.complex]
    res = res.sort_values(["is_primary", "p"], ascending=[False, True])
    res.to_csv(out, sep="\t", index=False, float_format="%.5f")
    controls.to_csv(out.with_name(out.stem + "_controls.tsv"), sep="\t", index=False, float_format="%.5f")

    print("\nlifespan slope with mass in the model, per score:")
    print(res.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    for cx in complexes:
        p = res[res.is_primary & (res.complex == cx)].iloc[0]
        if not passed[cx]:
            print(f"\ncomplex {cx}: the positive control FAILS "
                  f"(p = {float(controls.set_index('complex').at[cx, 'p_control']):.4g}). "
                  "By H43's reading, NOT ASSESSED: no lifespan number is read.")
            continue
        negatives = res[(res.complex == cx) & ~res.is_primary & (res.p < 0.05)
                        & (np.sign(res.slope_lifespan) == np.sign(p.slope_lifespan))]
        print(f"\ncomplex {cx}: control passed; lifespan slope {p.slope_lifespan:+.4g} "
              f"[{p.lo:+.4g}, {p.hi:+.4g}], p = {p.p:.4g}, Holm p = {p.p_holm:.4g}, n = {int(p.n)}")
        if len(negatives):
            print(f"  NOT SPECIFIC: {len(negatives)} negative control(s) carry the same sign and p < 0.05 "
                  f"({', '.join(negatives.score)}). Reported as H41 reported its anomaly, not as a finding.")
        elif p.p_holm < 0.05:
            print("  the coupling of this complex changes with lifespan")
        else:
            print("  no dependence detected; the interval above is the effect size the data excludes")
