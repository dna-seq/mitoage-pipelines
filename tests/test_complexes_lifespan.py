"""H43's reading rests on four things: the control group being clean of the proteins under test, the
mitochondrial series being complete, Holm covering exactly the two primaries, and the per-complex control
deciding each complex on its own."""
import numpy as np
import pandas as pd
import pytest

from mitoage_pipelines import genes as gene_lists
from mitoage_pipelines.mitoport.complexes_lifespan import (COMPLEXES, NUCLEAR_OF, check_control_is_clean,
                                                           series_for, wilcoxon_control)
from mitoage_pipelines.mitoport.coupling_lifespan import CONTROL


def test_groups_with_complexes_adds_both_and_leaves_the_originals():
    """The added groups must not disturb the five H5 and H41 ran on."""
    got = gene_lists.groups_with_complexes_i_and_v()
    for k, v in gene_lists.GROUPS.items():
        assert got[k] == list(v)
    assert got["complex I nuclear"] == list(gene_lists.COMPLEX_I_NUCLEAR)
    assert got["complex V nuclear"] == list(gene_lists.COMPLEX_V_NUCLEAR)
    assert len(got) == len(gene_lists.GROUPS) + 2


def test_ndufa4_belongs_to_complex_iv_not_complex_i():
    """Named by its gene symbol it looks like complex I; it is a complex IV subunit, and a filename glob
    over NDUF* gets this wrong. H43's registered coverage was corrected for exactly this."""
    assert "NDUFA4" in gene_lists.COMPLEX_IV_NUCLEAR
    assert "NDUFA4" not in gene_lists.COMPLEX_I_NUCLEAR
    assert len(gene_lists.COMPLEX_I_NUCLEAR) == 37
    assert len(gene_lists.COMPLEX_V_NUCLEAR) == 15


def test_the_two_series_are_the_mitochondrial_subunits_of_each_complex():
    """Complex I has seven mt subunits and complex V two; every name must be a real mt gene."""
    s = series_for()
    assert set(s) == set(COMPLEXES)
    assert len(s["I"]) == 7 and len(s["V"]) == 2
    for names in s.values():
        for g in names:
            assert g.startswith("MT-")
            assert g[3:] in gene_lists.MT_GENES


def test_check_control_is_clean_refuses_a_control_holding_the_proteins_under_test():
    """The trap: with the default GROUPS, every subunit under test falls into the control group."""
    groups = gene_lists.groups_with_complexes_i_and_v()
    dirty = list(gene_lists.CYTOSOLIC_CONTROLS) + ["NDUFS1", "ATP5F1A"]
    with pytest.raises(ValueError, match="under test are in the"):
        check_control_is_clean(groups, dirty)


def test_check_control_is_clean_passes_a_control_of_cytosolic_proteins_only():
    groups = gene_lists.groups_with_complexes_i_and_v()
    check_control_is_clean(groups, list(gene_lists.CYTOSOLIC_CONTROLS))


def test_check_control_is_clean_refuses_an_empty_group():
    """A group present but empty scores nothing, and a median over nothing is not a null result."""
    groups = gene_lists.groups_with_complexes_i_and_v() | {"complex V nuclear": []}
    with pytest.raises(ValueError, match="complex V has nothing to score"):
        check_control_is_clean(groups, list(gene_lists.CYTOSOLIC_CONTROLS))


def _scores(n, offset_i, offset_v, seed=5):
    rng = np.random.default_rng(seed)
    d = {"slug": [f"s{i}" for i in range(n)]}
    for cx, off in (("I", offset_i), ("V", offset_v)):
        base = rng.normal(scale=0.1, size=n)
        d[f"{CONTROL} / mt {cx}"] = base
        d[f"{NUCLEAR_OF[cx]} / mt {cx}"] = base + off
    return pd.DataFrame(d)


def test_wilcoxon_control_passes_where_the_complex_beats_the_controls():
    got = wilcoxon_control(_scores(40, 0.5, 0.5), "I")
    assert got["control_passed"] is True
    assert got["p_control"] < 0.05
    assert got["median_primary"] > got["median_control"]


def test_wilcoxon_control_is_one_sided_and_fails_on_the_wrong_direction():
    """A complex scoring *below* the controls is a failed control, not a passed one with a flipped sign."""
    got = wilcoxon_control(_scores(40, -0.5, -0.5), "I")
    assert got["control_passed"] is False
    assert got["p_control"] > 0.95


def test_wilcoxon_control_decides_each_complex_on_its_own():
    """The controls are independent: one complex may be read while the other is not."""
    s = _scores(40, 0.5, -0.5)
    assert wilcoxon_control(s, "I")["control_passed"] is True
    assert wilcoxon_control(s, "V")["control_passed"] is False


def test_holm_over_two_primaries_matches_the_closed_form():
    """Holm over two is p_(1)*2 then max with the larger; the registered correction is over 2, not over
    the whole table, and not over 3 with H41's complex IV pooled in."""
    from statsmodels.stats.multitest import multipletests
    raw = [0.01, 0.30]
    got = multipletests(raw, method="holm")[1]
    assert got[0] == pytest.approx(0.02)
    assert got[1] == pytest.approx(0.30)
    assert len(got) == 2


def test_mt_of_complex_agrees_with_the_structure_registry():
    """Two independently written sources for the same fact must agree.

    `genes.MT_OF_COMPLEX` was written by hand against `genes.MT_GENES`, naming the genes as the rate matrix
    carries them (an `MT-` prefix). `mitoport.complexes` names the same subunits from the solved structures,
    keyed by their chain in the PDB entry (5XTD for complex I, 8H9S for complex V). Neither is derived from
    the other, so this comparison is a real check rather than a tautology, and it is what catches a subunit
    added to one list and forgotten in the other.
    """
    from mitoage_pipelines.mitoport import complexes
    for cx, names in gene_lists.MT_OF_COMPLEX.items():
        want = {f"MT-{g}" for g in complexes.get(cx).mt}
        assert set(names) == want, f"complex {cx}: genes.py has {sorted(names)}, the structures give {sorted(want)}"


def test_the_nuclear_sets_are_the_ones_the_structure_registry_scores():
    """The same for the nuclear side: H43 scores exactly the subunits the solved complexes contain."""
    from mitoage_pipelines.mitoport import complexes
    for cx in COMPLEXES:
        assert list(complexes.get(cx).nuclear) == list(gene_lists.groups_with_complexes_i_and_v()[NUCLEAR_OF[cx]])


def test_erc_default_groups_sweep_the_subunits_under_test_into_the_control():
    """Why the whole chain must agree on the group set, pinned as the behaviour job 6757014 hit.

    `erc` and `rate_matrix` both build the cytosolic control as every nuclear gene in no group. With the
    default groups, which name neither complex I nor V, all 52 subunits under test land in the control and
    become part of the background every gene is divided by. The readout excludes them, so the two disagree
    and the decomposition check refuses the score. The fix is that both take the same groups, not that the
    check is loosened.
    """
    matrix_genes = (list(gene_lists.CYTOSOLIC_CONTROLS) + list(gene_lists.COMPLEX_I_NUCLEAR)
                    + list(gene_lists.COMPLEX_V_NUCLEAR) + ["MT-ND1", "MT-ATP6"])
    def control_for(groups):
        known = {g for v in groups.values() for g in v}
        return [g for g in matrix_genes if not g.startswith("MT-") and g not in known]

    dirty = control_for({k: list(v) for k, v in gene_lists.GROUPS.items()})
    clean = control_for(gene_lists.groups_with_complexes_i_and_v())

    under_test = set(gene_lists.COMPLEX_I_NUCLEAR) | set(gene_lists.COMPLEX_V_NUCLEAR)
    assert len(set(dirty) & under_test) == 52, "the default groups must be shown to contaminate the control"
    assert not (set(clean) & under_test), "the extended groups must leave the control clean"
    assert set(clean) == set(gene_lists.CYTOSOLIC_CONTROLS)
    # and the guard in complexes_lifespan is what stands between the dirty case and a published number
    with pytest.raises(ValueError, match="under test are in the"):
        check_control_is_clean(gene_lists.groups_with_complexes_i_and_v(), dirty)


def test_one_complex_alone_restricts_the_series_and_the_clean_control_check():
    """H44 runs on a matrix built for complex I alone, where complex V's subunits are simply absent.

    Asking for both complexes there is what job 6810677 did, and it ended in `KeyError: ['complex V
    nuclear / mt V']` after the positive control had already passed. The complex set is therefore a
    parameter, and restricting it must restrict both the series and the check that the control group is
    clean -- otherwise the run still looks for a group the matrix does not hold.
    """
    s = series_for(("I",))
    assert set(s) == {"I"} and len(s["I"]) == 7

    groups = gene_lists.groups_with_complexes_i_and_v() | {"complex V nuclear": []}
    # Both complexes: refused, because complex V has nothing to score.
    with pytest.raises(ValueError, match="complex V has nothing to score"):
        check_control_is_clean(groups, list(gene_lists.CYTOSOLIC_CONTROLS))
    # Complex I alone: fine, the empty complex V group is not this run's business.
    check_control_is_clean(groups, list(gene_lists.CYTOSOLIC_CONTROLS), ("I",))


def test_one_complex_alone_still_refuses_a_control_holding_its_own_proteins():
    """Narrowing the complex set must not narrow the trap it guards against."""
    groups = gene_lists.groups_with_complexes_i_and_v()
    dirty = list(gene_lists.CYTOSOLIC_CONTROLS) + ["NDUFS1"]
    with pytest.raises(ValueError, match="under test are in the"):
        check_control_is_clean(groups, dirty, ("I",))
    # ATP5F1A is complex V's: with complex I alone under test it is not a protein under test.
    check_control_is_clean(groups, list(gene_lists.CYTOSOLIC_CONTROLS) + ["ATP5F1A"], ("I",))
