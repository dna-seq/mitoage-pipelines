"""H41's score is only meaningful if it really decomposes H5's Spearman correlation."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from mitoage_pipelines.mitoport.coupling_lifespan import check_decomposition, species_scores, zrank


def test_zrank_products_average_to_spearman():
    """The identity the whole hypothesis rests on, checked against scipy on random data."""
    rng = np.random.default_rng(20261204)
    for _ in range(20):
        n = int(rng.integers(8, 60))
        x, y = rng.normal(size=n), rng.normal(size=n)
        mine = float((zrank(x) * zrank(y)).mean())
        assert mine == pytest.approx(float(stats.spearmanr(x, y)[0]), abs=1e-12)


def test_zrank_products_average_to_spearman_with_ties():
    """Ties are where a rank decomposition is most likely to drift from scipy's."""
    rng = np.random.default_rng(7)
    x = rng.integers(0, 4, size=40).astype(float)
    y = rng.integers(0, 3, size=40).astype(float)
    assert float((zrank(x) * zrank(y)).mean()) == pytest.approx(float(stats.spearmanr(x, y)[0]), abs=1e-12)


def _frame(values: dict[str, np.ndarray]) -> pd.DataFrame:
    cols = pd.MultiIndex.from_tuples([("IV", "complex IV nuclear", g) for g in values],
                                     names=["complex", "group", "gene"])
    return pd.DataFrame(np.column_stack(list(values.values())), columns=cols)


def test_check_decomposition_accepts_a_matching_table(tmp_path):
    f = _frame({"COX4I1": np.array([0.5, -0.1, 0.3]), "COX5A": np.array([0.2, 0.2, -0.4])})
    erc = tmp_path / "erc.tsv"
    pd.DataFrame({"gene": ["COX4I1", "COX5A"],
                  "B_complex_IV": [f[("IV", "complex IV nuclear", g)].mean() for g in ("COX4I1", "COX5A")]}
                 ).to_csv(erc, sep="\t", index=False)
    check_decomposition(f, erc)


def test_check_decomposition_refuses_a_table_that_does_not_match(tmp_path):
    """The guard must fail loudly: a score that is not a decomposition must not be read."""
    f = _frame({"COX4I1": np.array([0.5, -0.1, 0.3])})
    erc = tmp_path / "erc.tsv"
    pd.DataFrame({"gene": ["COX4I1"], "B_complex_IV": [0.9]}).to_csv(erc, sep="\t", index=False)
    with pytest.raises(ValueError, match="do not average back"):
        check_decomposition(f, erc)


def test_check_decomposition_refuses_when_no_gene_overlaps(tmp_path):
    """An empty comparison is not a passed comparison."""
    f = _frame({"COX4I1": np.array([0.1, 0.2])})
    erc = tmp_path / "erc.tsv"
    pd.DataFrame({"gene": ["SOMETHING_ELSE"], "B_complex_IV": [0.15]}).to_csv(erc, sep="\t", index=False)
    with pytest.raises(ValueError, match="shares no gene"):
        check_decomposition(f, erc)


def test_species_scores_takes_terminal_branches_only_and_uses_the_median():
    """Internal branches carry no lifespan, so they must not reach the per-species table."""
    used = [frozenset({"mus-musculus"}), frozenset({"homo-sapiens"}),
            frozenset({"mus-musculus", "homo-sapiens"})]
    f = _frame({"A": np.array([1.0, 4.0, 9.0]), "B": np.array([3.0, 6.0, 9.0]), "C": np.array([2.0, 5.0, 9.0])})
    got = species_scores(f, used)
    assert set(got.slug) == {"mus-musculus", "homo-sapiens"}
    col = "complex IV nuclear / mt IV"
    assert got.loc[got.slug == "mus-musculus", col].item() == pytest.approx(2.0)   # median of 1, 3, 2
    assert got.loc[got.slug == "homo-sapiens", col].item() == pytest.approx(5.0)   # median of 4, 6, 5


def _tree(newick: str):
    import io
    from Bio import Phylo
    return Phylo.read(io.StringIO(newick), "newick")


def test_subset_covariance_matches_the_full_tree_helper_when_nothing_is_left_out():
    """On the whole tip set it must agree with the helper the rest of the codebase uses."""
    from mitoage_pipelines.longevity.pgls import shared_path_covariance
    from mitoage_pipelines.mitoport.coupling_lifespan import subset_covariance
    t = _tree("((a:1,b:1):2,(c:2,d:2):1);")
    tips = {n: i for i, n in enumerate(["a", "b", "c", "d"])}
    assert np.allclose(subset_covariance(t.root, tips), shared_path_covariance(t.root, tips))


def test_subset_covariance_handles_a_strict_subset():
    """The case that crashed job 6732850: most tips of the tree are not wanted."""
    from mitoage_pipelines.mitoport.coupling_lifespan import subset_covariance
    t = _tree("((a:1,b:1):2,(c:2,d:2):1);")
    C = subset_covariance(t.root, {"a": 0, "c": 1})
    assert C[0, 0] == pytest.approx(3.0)   # root to a
    assert C[1, 1] == pytest.approx(3.0)   # root to c
    assert C[0, 1] == pytest.approx(0.0)   # their MRCA is the root
    assert C[1, 0] == pytest.approx(0.0)


def test_subset_covariance_keeps_shared_path_of_a_kept_sister_pair():
    from mitoage_pipelines.mitoport.coupling_lifespan import subset_covariance
    t = _tree("((a:1,b:1):2,(c:2,d:2):1);")
    C = subset_covariance(t.root, {"a": 0, "b": 1, "d": 2})
    assert C[0, 1] == pytest.approx(2.0)   # a and b share the 2.0 stem
    assert C[0, 2] == pytest.approx(0.0)
    assert C[2, 2] == pytest.approx(3.0)


def test_species_scores_normalises_underscores_to_hyphens():
    """`mitoport align` writes the topology with underscores; the dated tree and composition.tsv use
    hyphens. Job 6732850 joined the two forms, matched nothing and pruned the tree to death."""
    used = [frozenset({"peromyscus_eremicus"}), frozenset({"mus_musculus"}),
            frozenset({"peromyscus_eremicus", "mus_musculus"})]
    f = _frame({"A": np.array([1.0, 2.0, 3.0]), "B": np.array([1.0, 2.0, 3.0])})
    got = species_scores(f, used)
    assert set(got.slug) == {"peromyscus-eremicus", "mus-musculus"}
