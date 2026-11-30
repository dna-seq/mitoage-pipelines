"""H39's blind scan (`peptides/scan.py`), against the code it must agree with and against the data itself.

The scan reimplements two things H15 already does, for speed: the window's coverage (`scan.state` against
`frames.state_at`) and the next stop in a frame (`scan.next_in_frame` against `frames._next`). Those two are
tested by equality with the originals on the real alignments, not by example. Everything else is checked by
recomputing the answer from the sequence at run time.
"""
from pathlib import Path

import numpy as np
import polars as pl
import pytest

from mitoage_pipelines.peptides import codes, frames, scan
from mitoage_pipelines.peptides.catalogue import PEPTIDES

DATA = Path(__file__).resolve().parents[1] / "data" / "input" / "mitoage"
SMALL = "ATP8.codon"
pytestmark = pytest.mark.skipif(not (DATA / "species.parquet").exists(),
                                reason="the build is not downloaded (mitoage download build)")


@pytest.fixture(scope="module")
def meta():
    sp = frames.species_table(DATA)
    return {r["slug"]: r for r in sp.iter_rows(named=True)}


@pytest.fixture(scope="module")
def code_of(meta):
    return {s: int(r["transl_table"]) for s, r in meta.items()}


def host_of(gene, strand, meta):
    return frames.load_host(DATA / "alignments" / f"{gene}.fasta.gz", strand, set(meta))


# --- the two reimplementations ---------------------------------------------------------------------------


def test_next_in_frame_is_frames_next():
    rng = np.random.default_rng(7)
    for rows, length in ((1, 61), (5, 200), (3, 99)):
        flag = rng.random((rows, length)) < 0.1
        assert np.array_equal(scan.next_in_frame(flag), frames._next(flag))


@pytest.mark.parametrize("gene,strand", [(SMALL, "+"), (SMALL, "-"), ("rRNA-16S.nt", "+"), ("rRNA-16S.nt", "-")])
def test_state_is_state_at_on_the_real_alignment(gene, strand, meta, code_of):
    host = host_of(gene, strand, meta)
    f = scan.fast(host)
    rd = scan.readers(host, "own", code_of)
    rng = np.random.default_rng(3)
    checked = 0
    for _ in range(25):
        n = int(rng.integers(20, 40))
        if len(f.hcols) - 3 * n <= 0:
            continue
        q = int(rng.integers(0, len(f.hcols) - 3 * n))
        a = frames.state_at(host, rd, int(f.hcols[q]), f.hcols[q:q + 3 * n], n)
        b = scan.state(f, rd, q, n)
        assert np.array_equal(a["state"], b["state"])
        assert np.array_equal(a["open"], b["open"])
        assert np.array_equal(a["p"], b["p"])
        assert np.allclose(a["coverage"], b["coverage"])
        checked += 1
    assert checked >= 10


# --- the candidates --------------------------------------------------------------------------------------


def test_every_candidate_really_is_an_orf_of_its_length(meta, code_of):
    """Each candidate re-read from the human sequence: a start codon, then n codons with no stop."""
    for gene in (SMALL, "rRNA-16S.nt"):
        for strand in ("+", "-"):
            host = host_of(gene, strand, meta)
            h = host.row("homo-sapiens")
            seq = host.sequence(h)
            for reading in scan.READINGS:
                table = codes.tables(code_of["homo-sapiens"], reading)
                hf = scan.human_frame(host, table)
                for c in scan.candidates(gene, strand, reading, hf, host):
                    aa = codes.translate(seq[c.q0:c.q0 + 3 * c.n], table)
                    assert len(aa) == c.n
                    assert table.is_start(seq[c.q0:c.q0 + 3])
                    assert "*" not in aa and "X" not in aa
                    assert c.n >= scan.MIN_CODONS


def test_a_candidate_is_maximal_a_stop_or_the_gene_end_follows(meta, code_of):
    """n is not short of the first stop: the codon after the candidate is a stop, unknown, or off the gene."""
    host = host_of(SMALL, "+", meta)
    h = host.row("homo-sapiens")
    seq = host.sequence(h)
    table = codes.tables(code_of["homo-sapiens"], "own")
    hf = scan.human_frame(host, table)
    for c in scan.candidates(SMALL, "+", "own", hf, host):
        nxt = seq[c.q0 + 3 * c.n:c.q0 + 3 * c.n + 3]
        assert len(nxt) < 3 or table.is_stop(nxt) or any(b not in "ACGT" for b in nxt)


def test_the_minimum_length_is_what_min_codons_says(meta, code_of):
    host = host_of(SMALL, "+", meta)
    hf = scan.human_frame(host, codes.tables(code_of["homo-sapiens"], "own"))
    few = scan.candidates(SMALL, "+", "own", hf, host, min_codons=10)
    many = scan.candidates(SMALL, "+", "own", hf, host, min_codons=30)
    assert {c.name for c in many} <= {c.name for c in few}
    assert all(c.n >= 30 for c in many)
    assert any(c.n < 30 for c in few)


def test_the_host_frame_is_marked_only_in_a_protein_gene_on_its_own_strand(meta, code_of):
    for gene in (SMALL, "rRNA-16S.nt"):
        for strand in ("+", "-"):
            host = host_of(gene, strand, meta)
            hf = scan.human_frame(host, codes.tables(code_of["homo-sapiens"], "own"))
            for c in scan.candidates(gene, strand, "own", hf, host):
                want = gene.endswith(".codon") and strand == "+" and c.q0 % 3 == 0
                assert c.host_frame is want


def test_the_agr_reading_finds_strictly_more_and_longer_frames(meta, code_of):
    """AGA and AGG stop under the NCBI table and do not under own_agr_r, so the ORFs can only grow."""
    host = host_of("ND5.codon", "+", meta)
    got = {}
    for reading in ("own", "own_agr_r"):
        hf = scan.human_frame(host, codes.tables(code_of["homo-sapiens"], reading))
        got[reading] = {c.q0: c.n for c in scan.candidates("ND5.codon", "+", reading, hf, host)}
    assert len(got["own_agr_r"]) >= len(got["own"])
    for q0, n in got["own"].items():
        assert got["own_agr_r"][q0] >= n


# --- the catalogue's peptides, the scan's coordinates ------------------------------------------------------


def test_catalogued_maps_each_peptide_to_the_index_the_scan_uses(meta):
    """`scan.catalogued`'s key must be the q0 `frames.placed` gives the same peptide, under its own reading."""
    label = scan.catalogued(DATA)
    hosts = {}
    for pep in PEPTIDES:
        pc = frames.placed(DATA, pep, set(meta), hosts)
        reading = scan.PUBLISHED_READING[pep.reading]
        assert label[(pep.alignment, pep.strand, reading, pc.q0)] == pep.name


def test_a_frame_at_a_peptides_start_under_another_reading_is_not_that_peptide(meta, code_of):
    """MENTSH stops after 18 codons under the reading it was published with, and runs 29 under own_agr_r.
    Those are two different frames at one position, and only the first is MENTSH."""
    pep = next(p for p in PEPTIDES if p.name == "MENTSH")
    hosts = {}
    pc = frames.placed(DATA, pep, set(meta), hosts)
    host = hosts[(pep.alignment, pep.strand)]
    lengths = {}
    for reading in ("own", "own_agr_r"):
        hf = scan.human_frame(host, codes.tables(code_of["homo-sapiens"], reading))
        lengths[reading] = scan.orf_length(hf, pc.q0)
    assert lengths["own"] < lengths["own_agr_r"]
    label = scan.catalogued(DATA)
    assert label[(pep.alignment, pep.strand, "own", pc.q0)] == "MENTSH"
    assert (pep.alignment, pep.strand, "own_agr_r", pc.q0) not in label


def test_the_window_null_is_h15s_window_null(meta, code_of):
    """Positive control 2 of the registration, as a test of the code rather than of a coincidence in the data.

    `scan.window_rows` under criterion `orf` must be `nulls.window_null`: the same windows, the same statistic,
    the same p. Run on H15's own placed peptides, so nothing about the scan's candidate enumeration or its
    labels can make it agree or disagree.
    """
    from mitoage_pipelines.peptides import nulls
    hosts = {}
    compared = 0
    for pep in PEPTIDES:
        if pep.alignment != "rRNA-16S.nt":
            continue
        pc = frames.placed(DATA, pep, set(meta), hosts)
        reading = "own"
        cls = np.array([meta[s]["class"] for s in pc.host.slugs], dtype=object)
        classes = sorted(set(cls))
        theirs = {(r["statistic"], r["class"]): r for r in nulls.window_null(pc, reading, code_of, cls, classes)}
        c = scan.Candidate(pep.alignment, pep.strand, codes.species_reading(reading, pep.reading), pc.q0,
                           pc.n, "", False)
        f = scan.fast(pc.host)
        rd = scan.readers(pc.host, c.reading, code_of)
        hf = scan.human_frame(pc.host, codes.tables(code_of["homo-sapiens"], c.reading))
        mine = scan.window_rows(c, f, rd, hf, scan.state(f, rd, c.q0, c.n), cls, classes)
        for row in mine:
            # H15 bundles the window criterion into the statistic: its "kept" uses ORF windows and its "open"
            # uses stop-free ones. The scan separates the two, so only the diagonal of criterion x statistic
            # is H15's test; the off-diagonal pair is new and has nothing to be compared with.
            if (row["criterion"], row["statistic"]) not in (("orf", "kept"), ("open", "open")):
                continue
            other = theirs[(row["statistic"], row["class"])]
            assert row["null_size"] == other["null_size"], (pep.name, row["statistic"], row["class"])
            assert row["n"] == other["n"]
            assert row["status"] == other["status"]
            if row["status"] == "tested":
                assert row["p"] == pytest.approx(other["p"])
                assert row["observed"] == pytest.approx(other["observed"])
            compared += 1
    assert compared >= 40


def test_the_published_peptides_that_are_long_enough_are_candidates(meta, code_of):
    """Positive control 1 of the registration, as a test: each catalogued frame of at least MIN_CODONS codons
    under its own published reading is found by the blind enumeration, at its published start."""
    hosts = {}
    found, missing = [], []
    for pep in PEPTIDES:
        pc = frames.placed(DATA, pep, set(meta), hosts)
        reading = {"standard": "standard", "mito": "own", "mito_agr_r": "own_agr_r"}[pep.reading]
        host = hosts[(pep.alignment, pep.strand)]
        hf = scan.human_frame(host, codes.tables(code_of["homo-sapiens"], reading))
        n = scan.orf_length(hf, pc.q0)
        if n < scan.MIN_CODONS:
            missing.append((pep.name, n))
            continue
        names = {c.q0 for c in scan.candidates(pep.alignment, pep.strand, reading, hf, host)}
        assert pc.q0 in names, f"{pep.name} at {pc.q0} is not a candidate"
        found.append(pep.name)
    assert len(found) >= 9, f"only {found} recovered; too short: {missing}"


# --- the shuffle --------------------------------------------------------------------------------------------


def test_the_synonymous_shuffle_keeps_the_protein_and_the_codon_counts(meta, code_of):
    host = host_of(SMALL, "+", meta)
    i = host.row("homo-sapiens")
    L = int(host.length[i])
    bases = host.nt[i, :L]
    table = codes.tables(code_of["homo-sapiens"], "own")
    assert scan.why_not_shuffled(bases, True) == ""
    draws = scan.gene_draws(bases, True, table, 20, np.random.default_rng(1))
    assert draws.shape == (20, L)
    real = codes.codon_index(bases)[0::3][:L // 3]
    want_aa = codes.translate(host.sequence(i), table)
    for r in range(20):
        cod = codes.codon_index(draws[r])[0::3][:L // 3]
        assert sorted(cod.tolist()) == sorted(real.tolist())          # the same multiset of codons
        got = "".join(table.aa[c] for c in cod)
        assert got == want_aa                                          # the same protein, position by position


def test_the_human_16s_cannot_be_shuffled_because_the_rcrs_holds_a_placeholder(meta):
    """The revised Cambridge reference keeps one N, at position 3107, inside the 16S. The whole-gene shuffle
    refuses a sequence with a base that is not ACGT, so human is one of the species it refuses here, and it
    says so rather than shuffling something it cannot read."""
    host = host_of("rRNA-16S.nt", "+", meta)
    i = host.row("homo-sapiens")
    bases = host.nt[i, :int(host.length[i])]
    assert int((bases > 3).sum()) == 1
    assert scan.why_not_shuffled(bases, False) == "unknown base in the gene"


def test_the_dinucleotide_shuffle_keeps_the_dinucleotide_counts(meta):
    host = host_of("rRNA-16S.nt", "+", meta)
    i = next(k for k in range(len(host.slugs))
             if not scan.why_not_shuffled(host.nt[k, :int(host.length[k])], False))
    L = int(host.length[i])
    bases = host.nt[i, :L]
    draws = scan.gene_draws(bases, False, codes.tables(2, "own"), 5, np.random.default_rng(2))
    want = _dinucs("".join("ACGT"[b] for b in bases))
    for r in range(5):
        s = "".join("ACGT"[b] for b in draws[r])
        assert _dinucs(s) == want
        assert s[0] == "ACGT"[bases[0]] and s[-1] == "ACGT"[bases[-1]]


def _dinucs(s):
    out = {}
    for a, b in zip(s, s[1:]):
        out[a + b] = out.get(a + b, 0) + 1
    return out


def test_a_gene_that_cannot_be_shuffled_says_why():
    assert scan.why_not_shuffled(np.array([0, 1, 2, 3], np.int8), True) == "host length not a multiple of 3"
    assert scan.why_not_shuffled(np.array([0, 1, 4], np.int8), True) == "unknown base in the host codons"
    assert scan.why_not_shuffled(np.array([0, 1, 4], np.int8), False) == "unknown base in the gene"
    assert scan.why_not_shuffled(np.array([0, 1, 2], np.int8), False) == ""


def test_oriented_is_the_strand_frames_builds(meta):
    plus = host_of(SMALL, "+", meta)
    minus = host_of(SMALL, "-", meta)
    i = plus.row("homo-sapiens")
    L = int(plus.length[i])
    got = scan.oriented(plus.nt[i, :L][None, :], "-")[0]
    assert np.array_equal(got, minus.nt[minus.row("homo-sapiens"), :L])
    assert np.array_equal(scan.oriented(plus.nt[i, :L][None, :], "+")[0], plus.nt[i, :L])


def test_flags_of_agrees_with_translating_the_sequence(meta, code_of):
    host = host_of(SMALL, "+", meta)
    i = host.row("homo-sapiens")
    L = int(host.length[i])
    table = codes.tables(code_of["homo-sapiens"], "own")
    start, nxt = scan.flags_of(host.nt[i, :L][None, :], table)
    seq = host.sequence(i)
    for p in range(L - 2):
        assert bool(start[0, p]) is table.is_start(seq[p:p + 3])
    for p in range(L - 2):
        k = p
        while k < L - 2 and not table.is_stop(seq[k:k + 3]):
            k += 3
        want = k if k < L - 2 and table.is_stop(seq[k:k + 3]) else scan.BIG
        assert int(nxt[0, p]) == want


# --- the two paths that read the real sequence must agree ---------------------------------------------------


def test_the_shuffle_nulls_observed_share_is_the_share_state_reports(meta, code_of):
    """`scan.state` and the flags path both read the unshuffled gene; for an assessed, shuffleable species they
    must call the frame kept in exactly the same cases. This is what makes the null's `observed` the same
    number as the candidate table's kept share, and it is not asserted anywhere else."""
    gene = SMALL
    host = host_of(gene, "+", meta)
    f = scan.fast(host)
    rd = scan.readers(host, "own", code_of)
    hf = scan.human_frame(host, codes.tables(code_of["homo-sapiens"], "own"))
    cands = scan.candidates(gene, "+", "own", hf, host)[:4]
    for c in cands:
        obs = scan.state(f, rd, c.q0, c.n)
        m = frames.needed(c.n)
        agreed = 0
        for i, slug in enumerate(host.slugs[:150]):
            L = int(host.length[i])
            if scan.why_not_shuffled(host.nt[i, :L], True) or obs["state"][i] == frames.NOT_ASSESSED:
                continue
            start_f, nxt = scan.flags_of(host.nt[i, :L][None, :], codes.tables(code_of[slug], "own"))
            p = int(obs["p"][i])
            if p + 3 * m > L:
                continue
            kept = bool((nxt[0, p] - p >= 3 * m) and start_f[0, p])
            assert kept == bool(obs["state"][i] == frames.KEPT)
            agreed += 1
        assert agreed >= 20


# --- the window null's windows ------------------------------------------------------------------------------


def test_the_window_criteria_are_what_the_registration_says(meta, code_of):
    """Criterion `open`: stop-free and known in human. Criterion `orf`: that and a start codon. Recomputed
    from the human sequence, and the counts must match the null sizes the scan reports."""
    gene = "rRNA-16S.nt"
    host = host_of(gene, "+", meta)
    f = scan.fast(host)
    rd = scan.readers(host, "own", code_of)
    table = codes.tables(code_of["homo-sapiens"], "own")
    hf = scan.human_frame(host, table)
    seq = host.sequence(host.row("homo-sapiens"))
    c = max(scan.candidates(gene, "+", "own", hf, host), key=lambda x: x.n)
    cls = np.array([meta[s]["class"] for s in host.slugs], dtype=object)
    classes = sorted({x for x in set(cls) if int((cls == x).sum()) >= frames.SPECIES_MIN})
    rows = scan.window_rows(c, f, rd, hf, scan.state(f, rd, c.q0, c.n), cls, classes)
    want = {"open": 0, "orf": 0}
    for q in range(0, hf["length"] - 3 * c.n + 1):
        if (q - c.q0) % 3 == 0 and abs(q - c.q0) < 3 * c.n:
            continue
        aa = codes.translate(seq[q:q + 3 * c.n], table)
        if "*" in aa or "X" in aa:
            continue
        want["open"] += 1
        want["orf"] += int(table.is_start(seq[q:q + 3]))
    for criterion in ("open", "orf"):
        sizes = {r["windows_human"] for r in rows if r["criterion"] == criterion}
        assert sizes == {want[criterion]}, (criterion, sizes, want)
        # the null a class actually draws from is these windows minus the ones that class cannot assess
        assert all(r["null_size"] <= r["windows_human"] for r in rows if r["criterion"] == criterion)
    assert want["open"] > want["orf"]


def test_in_a_protein_gene_the_windows_stay_in_the_candidates_frame(meta, code_of):
    """A null window of a frame inside a protein gene must sit in that same frame: a window one base over is
    read against a different codon structure and is not a comparable draw. The count proves the restriction."""
    gene = "ND5.codon"
    host = host_of(gene, "+", meta)
    f = scan.fast(host)
    rd = scan.readers(host, "own", code_of)
    table = codes.tables(code_of["homo-sapiens"], "own")
    hf = scan.human_frame(host, table)
    seq = host.sequence(host.row("homo-sapiens"))
    c = next(x for x in scan.candidates(gene, "+", "own", hf, host) if not x.host_frame and x.n <= 30)
    cls = np.array([meta[s]["class"] for s in host.slugs], dtype=object)
    classes = sorted({x for x in set(cls) if int((cls == x).sum()) >= frames.SPECIES_MIN})
    rows = scan.window_rows(c, f, rd, hf, scan.state(f, rd, c.q0, c.n), cls, classes)
    size = {r["windows_human"] for r in rows if r["criterion"] == "open"}.pop()
    in_frame, any_frame = 0, 0
    for q in range(0, hf["length"] - 3 * c.n + 1):
        if (q - c.q0) % 3 == 0 and abs(q - c.q0) < 3 * c.n:
            continue
        aa = codes.translate(seq[q:q + 3 * c.n], table)
        if "*" in aa or "X" in aa:
            continue
        any_frame += 1
        in_frame += int(q % 3 == c.q0 % 3)
    assert in_frame == size
    assert any_frame > in_frame


def test_a_window_never_overlaps_the_candidate_in_its_own_frame(meta, code_of):
    """The null must not contain the candidate itself, nor a window sharing its codons in its own frame.

    The previous test fixes the null's size against a recount that excludes them; this one shows the exclusion
    is doing work, by counting what the null would hold without it.
    """
    gene = "rRNA-16S.nt"
    host = host_of(gene, "+", meta)
    f = scan.fast(host)
    rd = scan.readers(host, "own", code_of)
    table = codes.tables(code_of["homo-sapiens"], "own")
    hf = scan.human_frame(host, table)
    seq = host.sequence(host.row("homo-sapiens"))
    c = max(scan.candidates(gene, "+", "own", hf, host), key=lambda x: x.n)
    cls = np.array([meta[s]["class"] for s in host.slugs], dtype=object)
    classes = sorted({x for x in set(cls) if int((cls == x).sum()) >= frames.SPECIES_MIN})
    rows = scan.window_rows(c, f, rd, hf, scan.state(f, rd, c.q0, c.n), cls, classes)
    size = {r["windows_human"] for r in rows if r["criterion"] == "open"}.pop()
    without, overlapping = 0, 0
    for q in range(0, hf["length"] - 3 * c.n + 1):
        aa = codes.translate(seq[q:q + 3 * c.n], table)
        if "*" in aa or "X" in aa:
            continue
        without += 1
        if (q - c.q0) % 3 == 0 and abs(q - c.q0) < 3 * c.n:
            overlapping += 1
    assert overlapping >= 1                      # the candidate itself is one of them
    assert without - overlapping == size


# --- the whole gene ------------------------------------------------------------------------------------------


def test_scan_gene_is_deterministic(meta):
    a = scan.scan_gene(DATA, SMALL, replicates=15, seed=4)
    b = scan.scan_gene(DATA, SMALL, replicates=15, seed=4)
    assert a[0] == b[0]
    assert a[1] == b[1]
    assert a[2] == b[2]


def test_scan_gene_changes_with_the_seed(meta):
    a = scan.scan_gene(DATA, SMALL, replicates=15, seed=4)[1]
    b = scan.scan_gene(DATA, SMALL, replicates=15, seed=5)[1]
    ps = [(x["p"], y["p"]) for x, y in zip(a, b) if x["null"] != "window" and x["status"] == "tested"]
    assert ps and any(u != v for u, v in ps)


def test_the_candidate_table_counts_what_state_counts(meta, code_of):
    table, _, _ = scan.scan_gene(DATA, SMALL, replicates=5)
    host = host_of(SMALL, "+", meta)
    f = scan.fast(host)
    for row in table:
        if row["strand"] != "+":
            continue
        rd = scan.readers(host, row["reading"], code_of)
        st = scan.state(f, rd, row["human_index"], row["codons"])["state"]
        assert row["species_assessed"] == int((st != frames.NOT_ASSESSED).sum())
        assert row["species_kept"] == int((st == frames.KEPT).sum())


def test_every_null_row_either_has_a_p_or_says_why(meta):
    _, rows, _ = scan.scan_gene(DATA, SMALL, replicates=5)
    for r in rows:
        if r["status"] == "tested":
            assert r["p"] is not None and 0 < r["p"] <= 1
        else:
            assert r["p"] is None and r["status"].startswith("not assessed")


def test_the_shuffle_null_never_counts_more_species_than_can_be_shuffled(meta):
    table, rows, _ = scan.scan_gene(DATA, SMALL, replicates=5)
    cap = {r["candidate"]: r["shuffled_species"] for r in table}
    for r in rows:
        if r["criterion"] == "shuffle" and r["level"] == "species":
            assert r["n"] <= cap[r["candidate"]]


def test_the_family_level_never_counts_more_than_the_species_level(meta):
    _, rows, _ = scan.scan_gene(DATA, SMALL, replicates=5)
    by = {}
    for r in rows:
        if r["criterion"] == "shuffle":
            by[(r["candidate"], r["statistic"], r["class"], r["level"])] = r["n"]
    strictly_fewer = 0
    for (cand, st, cls_, lv), n in by.items():
        if lv == "family":
            assert n <= by[(cand, st, cls_, "species")]
            strictly_fewer += int(n < by[(cand, st, cls_, "species")])
    # one species per family must actually drop species: a level that keeps them all is not a family level
    assert strictly_fewer > 0


# --- the correction ------------------------------------------------------------------------------------------


def test_bh_corrects_within_a_reading_not_across_them():
    """One candidate under `own` at p = 0.004, and a hundred null ones under `standard`.

    Corrected within its own reading, the one candidate passes (q = 0.004); pooled with the other reading's
    hundred it would be multiplied by 101 and fail. The verdict itself has to flip, or the test cannot tell
    the two corrections apart — an earlier version of it used ten against ten and passed either way.
    """
    rows = [{"candidate": "G|+|own|1+30", "null": "synonymous", "criterion": "shuffle", "statistic": "kept",
             "level": "family", "class": "Mammalia", "n": 50, "observed": 0.5, "null_mean": 0.4,
             "null_size": 1000, "p": 0.004, "status": "tested"}]
    for k in range(100):
        rows.append({"candidate": f"G|+|standard|{k}+30", "null": "synonymous", "criterion": "shuffle",
                     "statistic": "kept", "level": "family", "class": "Mammalia", "n": 50, "observed": 0.4,
                     "null_mean": 0.4, "null_size": 1000, "p": 0.9, "status": "tested"})
    out = scan.bh(pl.DataFrame(rows))
    own = out.filter(pl.col("reading") == "own")["q"].to_list()
    std = out.filter(pl.col("reading") == "standard")["q"].to_list()
    assert len(own) == 1 and own[0] == pytest.approx(0.004)
    assert own[0] < 0.05 < min(std)


def test_bh_leaves_an_untested_row_without_a_q():
    rows = [{"candidate": "G|+|own|1+30", "null": "window", "criterion": "open", "statistic": "kept",
             "level": "species", "class": "Mammalia", "n": 5, "observed": None, "null_mean": None,
             "null_size": 0, "p": None, "status": "not assessed: under 20 assessed species"}]
    out = scan.bh(pl.DataFrame(rows))
    assert out["q"].to_list() == [None]
