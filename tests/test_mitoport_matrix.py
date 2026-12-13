"""The step that decides how many species the mito-nuclear matrix keeps (RM11, desk #182).

Its two thresholds are parameters so that what a looser rule would buy can be measured. The defaults are
the values every published run used, so nothing moves until a run asks for something else.
"""

import pytest

from mitoage_pipelines.mitoport.align import CORE_SHARE, DROP_SHARE, choose_matrix


def alns(**genes: str) -> dict[str, dict[str, str]]:
    """One alignment per gene, written as the species names it holds: "a b c" -> three species."""
    return {g: {s: "AAAA" for s in names.split()} for g, names in genes.items()}


def test_the_published_defaults_are_what_the_runs_used():
    assert (CORE_SHARE, DROP_SHARE) == (0.9, 0.12)


ALL = " ".join("s%d" % i for i in range(10))


def without(*drop: str) -> str:
    """The ten species, less the named ones."""
    return " ".join(s for s in ALL.split() if s not in drop)


def ten(**genes: str) -> dict[str, dict[str, str]]:
    """Ten nuclear genes, the named ones holding what is given and the rest holding every species. Ten is
    enough that the default thresholds mean what they say: the core needs 9 genes of 10, and a gene is
    dropped when it is missing more than 1.2 species of the core."""
    full = {"g%d" % i: ALL for i in range(10)}
    full.update(genes)
    return alns(**full)


def test_a_complete_matrix_keeps_every_species_every_gene_has():
    core, genes, species = choose_matrix(ten())
    assert core == set(ALL.split())
    assert len(genes) == 10
    assert species == sorted(ALL.split())


def test_a_gene_missing_too_much_of_the_core_is_dropped_and_costs_no_species():
    # g8 is missing two species of ten, over the 12% that keeps a gene.
    core, genes, species = choose_matrix(ten(g8=without("s7", "s8")))
    assert "g8" not in genes
    assert len(species) == 10


def test_a_gene_missing_a_little_is_kept_and_costs_the_species_it_lacks():
    # One species of ten missing: under the threshold, so the gene stays and the species goes instead.
    core, genes, species = choose_matrix(ten(g9=without("s9")))
    assert len(genes) == 10
    assert "s9" not in species
    assert len(species) == 9


def test_loosening_the_gene_drop_rule_buys_that_species_back():
    a = ten(g9=without("s9"))
    _, genes, species = choose_matrix(a, drop_share=0.05)
    assert "g9" not in genes          # now dropped instead of kept
    assert len(species) == 10         # and the species it lacked comes back

    # The trade is explicit: fewer genes for more species, never both.
    _, strict_genes, strict_species = choose_matrix(a, drop_share=DROP_SHARE)
    assert len(genes) < len(strict_genes)
    assert len(species) > len(strict_species)


def test_the_core_rule_decides_who_is_even_considered():
    # s9 is in one gene of the ten. At the default it is nowhere near the core.
    a = ten(**{"g%d" % i: without("s9") for i in range(1, 10)})
    core, _, species = choose_matrix(a)
    assert "s9" not in core
    assert "s9" not in species
    # Loosened to a tenth it enters the core — and the matrix still does not get it, because each gene
    # that lacks it is missing only one species of ten, under the threshold that would drop the gene. The
    # two thresholds have to move together to buy a species back, which is the thing worth knowing before
    # anyone loosens one of them.
    core_loose, genes_loose, species_loose = choose_matrix(a, core_share=0.1)
    assert "s9" in core_loose
    assert len(genes_loose) == 10
    assert "s9" not in species_loose
    _, genes_both, species_both = choose_matrix(a, core_share=0.1, drop_share=0.05)
    assert genes_both == ["g0"]
    assert species_both == sorted(ALL.split())


def test_mitochondrial_genes_do_not_vote_on_the_core_but_do_cut_the_matrix():
    # The MT- alignments are the build's own and are not part of the "share of nuclear genes" count.
    a = ten()
    a["MT-COX1"] = {s: "AAAA" for s in without("s9").split()}
    core, genes, species = choose_matrix(a)
    assert core == set(ALL.split())      # s9 is still in the core: the mitochondrial gene does not count
    assert "MT-COX1" in genes            # missing one species of ten is under the 12% that drops a gene
    assert "s9" not in species           # so it cuts the matrix instead
    assert len(species) == 9


def test_no_nuclear_gene_is_refused_rather_than_guessed():
    with pytest.raises(ValueError, match="no nuclear genes"):
        choose_matrix({"MT-COX1": {"a": "AAAA"}})


def test_every_gene_dropped_leaves_no_species_rather_than_crashing():
    # A core so large that no gene covers it: nothing is kept, and that is said as an empty matrix.
    core, genes, species = choose_matrix(alns(g1="a", g2="b"), core_share=0.0, drop_share=0.0)
    assert core == {"a", "b"}
    assert genes == []
    assert species == []


def test_the_command_line_offers_the_published_values_as_its_defaults():
    """cli.py spells the two thresholds out so that importing it stays cheap. This keeps them in step."""
    import inspect

    from mitoage_pipelines.cli import mitoport_align

    params = inspect.signature(mitoport_align).parameters
    assert params["core_share"].default == CORE_SHARE
    assert params["drop_share"].default == DROP_SHARE
    # And reusing an alignment is never the default: a run realigns unless asked not to.
    assert params["reuse_mafft"].default is False
