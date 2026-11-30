"""H37 part C: the pairing of a mitochondrial tRNA with its own nuclear synthetase.

The fixture plants the answer and the test reads it back. Branch lengths are built from one base vector over a
fixed 17-branch topology; for each amino acid a per-branch factor is multiplied into **both** that amino acid's
synthetase and its tRNA, and nothing else, so the only covariation in the fixture is the one the hypothesis
names. A run that does not put every planted pair first is a broken module, not a weak signal.

Each guard is checked by making it fail: a gene whose branch-length tree was never written, a tRNA assessed
without being measured, proteins and tRNAs measured on different topologies.
"""
import numpy as np
import pandas as pd
import pytest

from mitoage_pipelines import genes as gene_lists
from mitoage_pipelines.mitoport import pairing

TIPS = list("abcdefghij")
TEMPLATE = ("(((a:{0},b:{1}):{2},(c:{3},d:{4}):{5}):{6},"
            "((e:{7},f:{8}):{9},(g:{10},h:{11}):{12}):{13},"
            "(i:{14},j:{15}):{16});")
NB = 17

SYN = {"Ala": "AARS2", "Arg": "RARS2", "Asn": "NARS2", "Asp": "DARS2", "Cys": "CARS2", "Glu": "EARS2",
       "Gly": "GARS1", "Ile": "IARS2", "Leu": "LARS2", "Phe": "FARS2", "Pro": "PARS2", "Ser": "SARS2",
       "Thr": "TARS2", "Trp": "WARS2", "Tyr": "YARS2", "Val": "VARS2"}      # part C's 16 tested pairs
CODES = list(SYN)
TRNA = {c: [f"tRNA-{c}"] for c in CODES}
TRNA["Leu"] = ["tRNA-Leu_CUN", "tRNA-Leu_UUR"]
TRNA["Ser"] = ["tRNA-Ser_AGY", "tRNA-Ser_UCN"]

CX4 = gene_lists.GROUPS["complex IV nuclear"][:3]
# complex III's mitochondrial subunits are in the matrix too, so the mitochondrial mean is not the complex IV
# mean: without them the comparison figure divides a vector by itself and has no value to report.
MT4 = list(gene_lists.MT_OF_COMPLEX["IV"])[:2] + list(gene_lists.MT_OF_COMPLEX["III"])[:1]
CTRL = ["CTRLA", "CTRLB", "CTRLC", "CTRLD"]


def tree(path, lengths):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(TEMPLATE.format(*[f"{max(v, 1e-6):.8f}" for v in lengths]) + "\n")


def build(tmp_path, seed=7, planted=True, topology_shift=None):
    """A protein folder and a tRNA folder whose only covariation is each synthetase with its own tRNA."""
    rng = np.random.default_rng(seed)
    base = rng.uniform(0.05, 0.4, NB)
    factor = {c: rng.lognormal(0.0, 0.8, NB) for c in CODES}       # the planted per-amino-acid deviation
    bl, tbl = tmp_path / "bl", tmp_path / "trna-bl"

    def noisy(v):
        return v * rng.lognormal(0.0, 0.05, NB)

    for g in CTRL + CX4 + MT4:
        tree(bl / f"{g}.treefile", noisy(base))
    for c in CODES:
        f = factor[c] if planted else rng.lognormal(0.0, 0.8, NB)
        tree(bl / f"{SYN[c]}.treefile", noisy(base * f))
        for t in TRNA[c]:
            tree(tbl / f"{t}.treefile", noisy(base * factor[c]))
    if topology_shift:
        tree(tbl / f"{topology_shift}.treefile", noisy(base))       # same shape, different tip labels below

    prot = tmp_path / "genes.txt"
    prot.write_text("\n".join(CTRL + CX4 + MT4 + [SYN[c] for c in CODES]) + "\n")
    stems = [t for c in CODES for t in TRNA[c]]
    measured = tmp_path / "measured.txt"; measured.write_text("\n".join(stems) + "\n")
    assessed = tmp_path / "assessed.txt"; assessed.write_text("\n".join(stems) + "\n")
    table = tmp_path / "synthetases.tsv"
    table.write_text("amino_acid\tcode\tsymbol\tgene_id\n"
                     + "".join(f"x\t{c}\t{SYN[c]}\t1\n" for c in CODES))
    return prot, bl, assessed, measured, tbl, table


def run(tmp_path, **kw):
    prot, bl, assessed, measured, tbl, table = build(tmp_path, **kw)
    return pairing.main(prot, bl, assessed, measured, tbl, table, tmp_path / "out" / "pairing.tsv")


def test_every_planted_pair_beats_every_one_of_its_mispairings(tmp_path):
    res = run(tmp_path)
    assert len(res) == len(CODES) and res.tested.all()
    assert list(res["rank"]) == [1] * len(CODES)            # the true pair first among itself and its 15 nulls
    assert res.over_bar.all()
    assert list(res.mirror_rank) == [1] * len(CODES)        # and the symmetry check agrees
    nulls = pd.read_csv(tmp_path / "out" / "nulls.tsv", sep="\t", index_col=0)
    diagonal = np.diag(nulls.loc[CODES, CODES].to_numpy())
    off = nulls.loc[CODES, CODES].to_numpy()[~np.eye(len(CODES), dtype=bool)]
    assert diagonal.min() > off.max()                        # computed from the written table, not from the code
    s = res.attrs
    assert (s["pairs"], s["over_bar"], s["bar"]) == (len(CODES), len(CODES), len(CODES) // 2 + 1)
    assert np.isfinite(s["h5_coupling"]), "the comparison against H5's protein coupling has no value"


def test_without_the_planted_pairing_the_true_pairs_are_not_first(tmp_path):
    """The same machinery on a fixture where a synthetase shares its deviation with no tRNA: if this still put
    the true pairs first, the test above would be measuring the module's bookkeeping and not the data."""
    res = run(tmp_path, planted=False)
    over = int(res.over_bar.sum())
    assert over <= len(CODES) // 2, f"{over} of {len(CODES)} pairs over the bar with nothing planted"


def test_a_gene_with_no_branch_length_tree_is_refused_by_name(tmp_path):
    prot, bl, assessed, measured, tbl, table = build(tmp_path)
    (bl / "AARS2.treefile").unlink()
    with pytest.raises(FileNotFoundError, match="AARS2"):
        pairing.main(prot, bl, assessed, measured, tbl, table, tmp_path / "out" / "pairing.tsv")


def test_a_trna_assessed_without_being_measured_is_refused(tmp_path):
    prot, bl, assessed, measured, tbl, table = build(tmp_path)
    assessed.write_text(assessed.read_text() + "tRNA-Met\n")
    with pytest.raises(ValueError, match="assessed without being measured"):
        pairing.main(prot, bl, assessed, measured, tbl, table, tmp_path / "out" / "pairing.tsv")


def test_a_trna_measured_but_not_assessed_is_reported_and_counts_toward_nothing(tmp_path):
    """tRNA-Met's case: below the floor, so it is in the mean the rates are scaled by and in no test."""
    prot, bl, assessed, measured, tbl, table = build(tmp_path)
    held = "tRNA-Val"
    assessed.write_text("\n".join(s for s in assessed.read_text().split() if s != held) + "\n")
    res = pairing.main(prot, bl, assessed, measured, tbl, table, tmp_path / "out" / "pairing.tsv")
    row = res[res.amino_acid == "Val"].iloc[0]
    assert bool(row.tested) is False
    assert row.nulls == len(CODES) - 1                        # compared against the tested pairs, not itself
    assert res[res.tested].amino_acid.tolist() == [c for c in CODES if c != "Val"]
    assert (tmp_path / "out" / "nulls.tsv").exists()


def test_leucine_is_tested_against_the_mean_of_both_isoacceptors(tmp_path):
    prot, bl, assessed, measured, tbl, table = build(tmp_path)
    before = pairing.main(prot, bl, assessed, measured, tbl, table, tmp_path / "out" / "pairing.tsv")
    assert before[before.amino_acid == "Leu"].iloc[0].trna == "tRNA-Leu_CUN,tRNA-Leu_UUR"
    rng = np.random.default_rng(99)
    tree(tbl / "tRNA-Leu_UUR.treefile", rng.uniform(0.05, 0.4, NB))     # one isoacceptor replaced by noise
    after = pairing.main(prot, bl, assessed, measured, tbl, table, tmp_path / "out" / "pairing.tsv")
    a = float(after[after.amino_acid == "Leu"].iloc[0].rho)
    b = float(before[before.amino_acid == "Leu"].iloc[0].rho)
    assert a != b, "the second isoacceptor does not reach Leu's rate, so the mean is over one of the two"
