"""Break each guard of the embedding rebuild (`mitoport/embed.py`) in turn and check that a test fails.

Prints one line per break, "caught" or "SURVIVED", and exits non-zero if any survived or was not applied.
Needs only the dev group, since the tests drive the assembly on a stand-in encoder:
  uv run --frozen python slurm/h6-embed-mutations.py
"""
import subprocess
import sys
from pathlib import Path

E = "src/mitoage_pipelines/mitoport/embed.py"
T = ["tests/test_mitoport_embed.py"]
breaks = [
 (E, T, "the sequences of a gene left in file order", "out.extend(sorted(rows, key=lambda r: r[1]))", "out.extend(rows)"),
 (E, T, "the genes left in the order the filesystem lists them", "files = sorted(p for p in Path(faa_dir).glob(\"*.faa\"))", "files = list(Path(faa_dir).glob(\"*.faa\"))"),
 (E, T, "a gap kept in the sequence", 'raw = seq.upper().replace("-", "").replace(".", "")', "raw = seq.upper()"),
 (E, T, "the offsets one sequence out", '"offset": np.cumsum([0] + [len(seq) for _, _, seq, _ in rows])[:-1]',
  '"offset": np.cumsum([len(seq) for _, _, seq, _ in rows])'),
 (E, T, "the mean taken over the whole array", "means[row] = np.asarray(residues[at:at + len(seq)], dtype=np.float32).mean(axis=0)",
  "means[row] = np.asarray(residues[:at + len(seq)], dtype=np.float32).mean(axis=0)"),
 (E, T, "a checkpoint of the wrong size accepted", "        if block.shape != (want, WIDTH):", "        if False:"),
 (E, T, "a finished gene embedded again", "todo = [g for g in genes if g not in already]", "todo = list(genes)"),
 (E, T, "a gene's checkpoint read for another gene", "block = np.load(gene_file(work, name, gene), mmap_mode=\"r\")",
  "block = np.load(sorted(Path(work).joinpath(name).glob('*.npy'))[0], mmap_mode=\"r\")"),
 (E, T, "a sequence too long dropped instead of truncated", "rows.append((gene, slug, text[:max_residues], len(text) > max_residues))",
  "rows.append((gene, slug, text, False)) if len(text) <= max_residues else None"),
 (E, T, "truncation not recorded", "len(text) > max_residues))", "False))"),
 (E, T, "a slug twice in one file accepted", "            if slug in seen:\n                raise ValueError", "            if False:\n                raise ValueError"),
 (E, T, "an empty folder accepted", "    if not files:\n        raise FileNotFoundError", "    if False:\n        raise FileNotFoundError"),
 (E, T, "an embedding of the wrong shape accepted", "            if v.shape != (len(seq), WIDTH):", "            if False:"),
 (E, T, "fewer embeddings than sequences accepted", "        if len(got) != len(part):", "        if False:"),
]
only = sys.argv[1:]                       # names (or parts of names) of the breaks to run, all when none is given
breaks = [b for b in breaks if not only or any(o in b[2] for o in only)]
caught = 0
for name_file, tests, name, a, b in breaks:
    path = Path(name_file)
    orig = path.read_text()
    if orig.count(a) != 1:
        print("NOT APPLIED", name, flush=True)
        continue
    try:
        path.write_text(orig.replace(a, b))
        r = subprocess.run(["uv", "run", "--frozen", "--no-sync", "pytest", "-q", "-x", "-p", "no:cacheprovider", *tests],
                           capture_output=True, text=True)
    finally:
        path.write_text(orig)
    ok = r.returncode != 0
    caught += ok
    print("caught  " if ok else "SURVIVED", name, flush=True)
print(caught, "of", len(breaks))
sys.exit(0 if caught == len(breaks) else 1)
