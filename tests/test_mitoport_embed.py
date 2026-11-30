"""The rebuild of the per-residue ESM-2 embeddings: order, offsets, restart, truncation.

The model itself is not run: `main` takes the encoder, so every test here drives the real assembly
code on a stand-in whose values are known exactly. The stand-in fills each residue's row with the
letter's code point, which float16 holds exactly, so a round trip is compared without tolerance.
"""
import numpy as np
import pandas as pd
import pytest

from mitoage_pipelines.mitoport import embed


def stand_in(calls: list[list[str]]):
    def encode(seqs: list[str]) -> list[np.ndarray]:
        calls.append(list(seqs))
        return [np.array([[float(ord(c))] * embed.WIDTH for c in s], dtype=np.float32) for s in seqs]
    return encode


def write(folder, gene: str, records: list[tuple[str, str]]) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{gene}.faa").write_text("".join(f">{n} XP_1\n{s}\n" for n, s in records))


@pytest.fixture
def tiny(tmp_path):
    faa = tmp_path / "sel"
    write(faa, "BBB", [("mus-musculus", "MKT"), ("acinonyx-jubatus", "MKTA")])   # out of slug order on purpose
    write(faa, "AAA", [("acinonyx-jubatus", "MK-TW"), ("mus-musculus", "MKTC")])  # with a gap, which is dropped
    return faa


def run(faa, tmp_path, out="out", work="work", **kw):
    calls: list[list[str]] = []
    index = embed.main(faa, "nuclear", tmp_path / out, tmp_path / work, encode=stand_in(calls), batch=1, **kw)
    return index, calls


def test_the_order_is_gene_then_slug_whatever_the_file_order(tiny, tmp_path):
    index, _ = run(tiny, tmp_path)
    assert list(index.id) == ["AAA|acinonyx-jubatus", "AAA|mus-musculus",
                              "BBB|acinonyx-jubatus", "BBB|mus-musculus"]


def test_every_sequence_reads_back_at_its_own_offset(tiny, tmp_path):
    index, _ = run(tiny, tmp_path)
    X = np.load(tmp_path / "out" / "nuclear-esm2_650m.residues.npy")
    means = np.load(tmp_path / "out" / "nuclear-esm2_650m.mean.npy")
    wanted = {"AAA|acinonyx-jubatus": "MKTW", "AAA|mus-musculus": "MKTC",     # the gap of MK-TW is gone
              "BBB|acinonyx-jubatus": "MKTA", "BBB|mus-musculus": "MKT"}
    assert int(index.length.sum()) == X.shape[0] == sum(len(s) for s in wanted.values())
    for i, r in enumerate(index.itertuples()):
        seq = wanted[r.id]
        assert r.length == len(seq)
        block = X[r.offset:r.offset + r.length]
        assert block.shape == (len(seq), embed.WIDTH)
        assert [int(v) for v in block[:, 0]] == [ord(c) for c in seq]
        # the mean is stored as float16, which holds about three decimal digits
        assert float(means[i][0]) == pytest.approx(np.mean([ord(c) for c in seq]), rel=1e-3)


def test_both_arrays_are_written_in_the_dtype_the_published_ones_use(tiny, tmp_path):
    """float16 for both, so a rebuilt number is comparable with a published one."""
    run(tiny, tmp_path)
    for kind in ("residues", "mean"):
        assert np.load(tmp_path / "out" / f"nuclear-esm2_650m.{kind}.npy").dtype == np.float16


def test_a_gene_already_done_is_not_embedded_again_and_the_tables_are_the_same(tiny, tmp_path):
    whole, first_calls = run(tiny, tmp_path)
    # a second run over the same work folder, into a fresh output folder
    again, second_calls = run(tiny, tmp_path, out="out2")
    assert [s for c in first_calls for s in c], "the first run embedded nothing"
    assert second_calls == [], "a finished gene was embedded again"
    pd.testing.assert_frame_equal(whole, again)
    for kind in ("residues", "mean"):
        a = np.load(tmp_path / "out" / f"nuclear-esm2_650m.{kind}.npy")
        b = np.load(tmp_path / "out2" / f"nuclear-esm2_650m.{kind}.npy")
        assert np.array_equal(a, b)


def test_only_the_genes_that_are_missing_are_run(tiny, tmp_path):
    (tmp_path / "work" / "nuclear").mkdir(parents=True)
    done = np.array([[float(ord(c))] * embed.WIDTH for c in "MKTWMKTC"], dtype=np.float16)
    np.save(tmp_path / "work" / "nuclear" / "AAA.npy", done)
    _, calls = run(tiny, tmp_path)
    assert sorted(s for c in calls for s in c) == ["MKT", "MKTA"], "a gene was run that was already there"


def test_a_checkpoint_of_the_wrong_size_is_refused_by_name(tiny, tmp_path):
    (tmp_path / "work" / "nuclear").mkdir(parents=True)
    np.save(tmp_path / "work" / "nuclear" / "AAA.npy", np.zeros((3, embed.WIDTH), dtype=np.float16))
    with pytest.raises(ValueError, match="AAA"):
        run(tiny, tmp_path)


def test_a_sequence_longer_than_the_model_takes_is_truncated_and_kept(tmp_path):
    faa = tmp_path / "sel"
    write(faa, "AAA", [("long-one", "M" * 10), ("short-one", "MK")])
    index, _ = run(faa, tmp_path, max_residues=4)
    assert list(index.id) == ["AAA|long-one", "AAA|short-one"], "the long sequence was dropped, not truncated"
    assert list(index.length) == [4, 2]
    assert list(index.truncated) == [True, False]


def test_a_slug_twice_in_one_file_is_refused(tmp_path):
    faa = tmp_path / "sel"
    write(faa, "AAA", [("mus-musculus", "MK"), ("mus-musculus", "MKT")])
    with pytest.raises(ValueError, match="mus-musculus"):
        run(faa, tmp_path)


def test_an_empty_folder_is_refused(tmp_path):
    (tmp_path / "sel").mkdir()
    with pytest.raises(FileNotFoundError):
        run(tmp_path / "sel", tmp_path)


def test_an_encoder_that_returns_fewer_embeddings_than_sequences_is_refused(tiny, tmp_path):
    """Dropping one silently would leave the gene's block short, and `zip` does drop it silently."""
    def short(seqs):
        return [np.zeros((len(s), embed.WIDTH), dtype=np.float32) for s in seqs][:-1]
    with pytest.raises(ValueError, match="returned"):
        embed.main(tiny, "nuclear", tmp_path / "out", tmp_path / "work", encode=short, batch=2)


def test_an_encoder_that_returns_the_wrong_shape_is_refused(tiny, tmp_path):
    def wrong(seqs):
        return [np.zeros((len(s) + 1, embed.WIDTH), dtype=np.float32) for s in seqs]
    with pytest.raises(ValueError, match="shape"):
        embed.main(tiny, "nuclear", tmp_path / "out", tmp_path / "work", encode=wrong, batch=2)
