"""`diagnose` compares two arrangements and needs no build: these run on every machine.

The whole of test_audit.py is skipped without a downloaded build and RefSeq release, which is right
for the tests that read records -- and wrong for these, which are pure functions over two strings.
The bug below reached the published supplement precisely because nothing cheap exercised it.
"""
from mitoage_pipelines.audit import order


def _arr(order_genes: str) -> dict:
    """The two keys `diagnose` reads at the 'genes' tier, with an unoriented form that cannot collide."""
    return {"order_genes": order_genes, "order_genes_unoriented": order_genes + " |unique|",
            "order_full": None, "order_full_unoriented": None}


def test_a_gene_the_other_record_annotates_twice_is_not_reported_absent_here():
    """The real case: *Phalacrocorax auritus* NC_052822.1 against its Phalacrocoracidae relatives.

    It annotates ND6 once; *P. brasilianus* and *P. carbo* annotate it twice each. Subtracting the two
    multisets makes the normal record look like it is missing ND6, and that is how it reached the
    published supplement (v0.3 to v0.5) as a record with no ND6 features. Presence is about the set.
    """
    own = _arr("+COX1 +CYTB -ND6 +ND1")
    other = _arr("+COX1 +CYTB -ND6 -ND6 +ND1")
    kind, detail = order.diagnose(own, other, "genes")
    assert "absent here" not in detail, detail
    assert kind == "duplicate annotation"
    assert "ND6" in detail and "family's record" in detail


def test_a_gene_the_other_record_really_has_and_this_one_lacks_is_still_absent_here():
    """The guard must not silence the finding it exists for: a genuinely missing gene still reports."""
    kind, detail = order.diagnose(_arr("+COX1 +CYTB +ND1"), _arr("+COX1 +CYTB -ND6 +ND1"), "genes")
    assert kind == "gene content"
    assert "absent here: ND6" in detail


def test_a_gene_this_record_annotates_twice_is_named_as_the_duplicate_here():
    """The mirror: when the duplicate is in the record under test, the detail says so, not 'extra here'."""
    kind, detail = order.diagnose(_arr("+COX1 +CYTB -ND6 -ND6 +ND1"), _arr("+COX1 +CYTB -ND6 +ND1"), "genes")
    assert kind == "duplicate annotation"
    assert "more than once here: ND6" in detail
