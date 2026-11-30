"""ESM-2 650M per-residue embeddings of a set of proteins, in the layout `iface` and `coembed` read.

The published embeddings of H6 (`longevity-genie/mitoage-embeddings`) were computed before the
ortholog-folder fix of 2026-11-28, and two of their 62 genes are a different protein: TXN is TXN2 and
RBP4 is POLR2D (`results/h6/embeddings-gene-check.txt`). This rebuilds them from sequences the fixed
`mitoport select` wrote, so the `esm_` side of `mitoport iface` has a null that is not wrong by
construction.

Three files per set, named `<set>-esm2_650m.<kind>`, exactly as the published ones:

- `index.parquet`: one row per sequence, in a fixed order (gene, then species slug), with `id`
  (`GENE|slug`), `length` (residues embedded), `offset` (its first row in residues.npy) and
  `truncated`.
- `residues.npy`: float16, (sum of lengths, 1280). Sequence i is rows [offset, offset + length).
- `mean.npy`: float16, (sequences, 1280), the mean over the sequence's residues, taken in float32.

The order is fixed and never that of a set or a dictionary, because the offsets and both arrays are
read back by position. Both arrays are float16 because the published ones are, which halves 12 GB to 6
and, more to the point, keeps a rebuilt number comparable with a published one; the mean itself is
accumulated in float32 and only then rounded.

**Restartable**, which is what the requeue partition's allowance requires: each gene's residues are
written to `work/<set>/<GENE>.npy` with its ids beside them as they are computed, and a rerun skips
every gene already there. Only the last, cheap assembly step needs them all.

A sequence longer than the model takes is truncated and flagged, never dropped: dropping it would
remove a species from one gene and from no other, which moves a comparison between genes.

Needs a CUDA GPU (or patience on a CPU) and `uv sync --group fold`, which brings torch and transformers.
"""
import json
import time
from collections.abc import Callable, Iterable
from pathlib import Path

import numpy as np
import pandas as pd

from ..seqio import read_records

MODEL = "facebook/esm2_t33_650M_UR50D"
WIDTH = 1280
MAX_RESIDUES = 1022          # ESM-2 takes 1024 positions, two of them <cls> and <eos>
ESM_LETTERS = set("LAGVSERTIDPKQNFYMHWCXBUZO")


def clean(seq: str) -> tuple[str, int]:
    """The sequence upper-cased and ungapped, every letter ESM-2 does not know read as X, and how many."""
    raw = seq.upper().replace("-", "").replace(".", "")
    out = "".join(c if c in ESM_LETTERS else "X" for c in raw)
    return out, sum(a != b for a, b in zip(raw, out))


def sequences(faa_dir: Path, max_residues: int = MAX_RESIDUES) -> list[tuple[str, str, str, bool]]:
    """(gene, slug, sequence, truncated) for every record of every `*.faa` in the folder, gene then slug.

    The gene is the file's stem. A slug that occurs twice in one file is refused: which of the two was
    embedded could not be told from the index afterwards.
    """
    out: list[tuple[str, str, str, bool]] = []
    files = sorted(p for p in Path(faa_dir).glob("*.faa"))
    if not files:
        raise FileNotFoundError(f"no .faa file in {faa_dir}")
    for path in files:
        gene, seen = path.stem, set()
        rows = []
        for slug, _, seq in read_records(path):
            if slug in seen:
                raise ValueError(f"{path}: {slug} occurs twice")
            seen.add(slug)
            text, _ = clean(seq)
            rows.append((gene, slug, text[:max_residues], len(text) > max_residues))
        out.extend(sorted(rows, key=lambda r: r[1]))
    return out


def gene_file(work: Path, name: str, gene: str) -> Path:
    return Path(work) / name / f"{gene}.npy"


def done_genes(work: Path, name: str) -> set[str]:
    folder = Path(work) / name
    return {p.stem for p in folder.glob("*.npy")} if folder.is_dir() else set()


def embed_gene(rows: list[tuple[str, str, str, bool]], encode: Callable[[list[str]], Iterable[np.ndarray]],
               batch: int) -> np.ndarray:
    """The residues of one gene's sequences, in the order given, stacked. `encode` returns one
    (residues, WIDTH) array per sequence of the batch it is given."""
    parts: list[np.ndarray] = []
    for i in range(0, len(rows), batch):
        part = rows[i:i + batch]
        got = list(encode([r[2] for r in part]))
        if len(got) != len(part):
            raise ValueError(f"the model returned {len(got)} embeddings for {len(part)} sequences")
        for (_, slug, seq, _), v in zip(part, got):
            if v.shape != (len(seq), WIDTH):
                raise ValueError(f"{slug}: embedding has shape {v.shape}, expected {(len(seq), WIDTH)}")
            parts.append(np.asarray(v, dtype=np.float16))
    return np.concatenate(parts) if parts else np.zeros((0, WIDTH), dtype=np.float16)


def assemble(rows: list[tuple[str, str, str, bool]], work: Path, name: str, out: Path) -> pd.DataFrame:
    """Write the three files from the per-gene checkpoints, in the order of `rows`."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    index = pd.DataFrame({"id": [f"{g}|{s}" for g, s, _, _ in rows],
                          "length": [len(seq) for _, _, seq, _ in rows],
                          "offset": np.cumsum([0] + [len(seq) for _, _, seq, _ in rows])[:-1],
                          "truncated": [t for _, _, _, t in rows]})
    total = int(index.length.sum())
    residues = np.lib.format.open_memmap(out / f"{name}-esm2_650m.residues.npy", mode="w+",
                                         dtype=np.float16, shape=(total, WIDTH))
    means = np.zeros((len(rows), WIDTH), dtype=np.float32)      # accumulated here, written as float16 below
    at, row = 0, 0
    for gene in dict.fromkeys(g for g, _, _, _ in rows):      # the order of `rows` itself, never a set's
        block = np.load(gene_file(work, name, gene), mmap_mode="r")
        want = sum(len(seq) for g, _, seq, _ in rows if g == gene)
        if block.shape != (want, WIDTH):
            raise ValueError(f"{gene}: the checkpoint holds {block.shape}, expected {(want, WIDTH)}; "
                             "delete it and run the gene again")
        residues[at:at + want] = block
        for _, _, seq, _ in [r for r in rows if r[0] == gene]:
            means[row] = np.asarray(residues[at:at + len(seq)], dtype=np.float32).mean(axis=0)
            at += len(seq); row += 1
    residues.flush()
    np.save(out / f"{name}-esm2_650m.mean.npy", means.astype(np.float16))
    index.to_parquet(out / f"{name}-esm2_650m.index.parquet", index=False)
    return index


def esm_encoder(model_name: str, batch_note: dict) -> Callable[[list[str]], list[np.ndarray]]:
    """The real ESM-2 encoder, and the checkpoint it loaded recorded in `batch_note`."""
    import torch
    from transformers import AutoModel, AutoTokenizer

    device = "cuda" if torch.cuda.is_available() else "cpu"
    tok = AutoTokenizer.from_pretrained(model_name)
    model = AutoModel.from_pretrained(model_name, add_pooling_layer=False).to(device).eval()
    try:                       # the snapshot folder of the Hugging Face cache is named by the checkpoint's commit
        from huggingface_hub import try_to_load_from_cache
        cached = try_to_load_from_cache(model_name, "config.json")
        if not isinstance(cached, str):
            raise FileNotFoundError("config.json is not in the cache")
        commit = Path(cached).parent.name
    except Exception as e:     # unknown is said as unknown, never passed over
        commit = f"unknown ({type(e).__name__})"
        print(f"NOTE: the commit of {model_name} could not be read from the cache: {commit}")
    batch_note.update(model=model_name, commit=str(commit), torch=torch.__version__, device=device)
    print(f"{model_name} at {commit} on {device}; torch {torch.__version__}")

    def encode(seqs: list[str]) -> list[np.ndarray]:
        with torch.no_grad():
            enc = tok(seqs, return_tensors="pt", padding=True).to(device)
            h = model(**enc).last_hidden_state.float().cpu().numpy()
        return [h[k, 1:1 + len(s)] for k, s in enumerate(seqs)]       # drop <cls>; <eos> and padding lie beyond

    return encode


def main(faa_dir: Path, name: str, out: Path, work: Path, model_name: str = MODEL, batch: int = 8,
         encode: Callable[[list[str]], Iterable[np.ndarray]] | None = None,
         max_residues: int = MAX_RESIDUES) -> pd.DataFrame:
    rows = sequences(faa_dir, max_residues)
    genes = sorted({g for g, _, _, _ in rows})
    cut = sum(1 for r in rows if r[3])
    print(f"{name}: {len(rows)} sequences, {len(genes)} genes, {sum(len(r[2]) for r in rows)} residues"
          f"{f'; {cut} truncated at {max_residues}' if cut else ''}")
    already = done_genes(work, name)
    todo = [g for g in genes if g not in already]
    if already:
        print(f"{len(already)} genes are already done and are not run again: {', '.join(sorted(already))}")
    note: dict = {}
    if todo and encode is None:
        encode = esm_encoder(model_name, note)
    for i, gene in enumerate(todo, 1):
        t0 = time.time()
        block = embed_gene([r for r in rows if r[0] == gene], encode, batch)
        path = gene_file(work, name, gene)
        path.parent.mkdir(parents=True, exist_ok=True)
        np.save(path, block)                               # written whole, so a half-written gene cannot be read back
        print(f"  [{i}/{len(todo)}] {gene}: {block.shape[0]} residues in {time.time() - t0:.0f} s", flush=True)
    index = assemble(rows, work, name, out)
    if note:
        (Path(out) / f"{name}-esm2_650m.model.json").write_text(json.dumps(note, indent=2) + "\n")
    print(f"wrote {out}/{name}-esm2_650m.{{index.parquet,residues.npy,mean.npy}}: "
          f"{len(index)} sequences, {int(index.length.sum())} residues")
    return index
