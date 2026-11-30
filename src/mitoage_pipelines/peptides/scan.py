"""RM16's fourth question (H39): a blind scan of every reading frame of the mitochondrial genes.

The catalogue is dropped. In the human row of each nucleotide alignment, on both strands and all three frame
offsets, every start codon whose ORF reaches MIN_CODONS is a candidate; each is then read in every species
exactly as `frames.state_at` reads a published peptide, and scored against two nulls of its own host gene:

window    windows of the same length in the same gene, strand and (in a protein gene) frame, not overlapping the
          candidate in its own frame. Two criteria: `open`, the window is merely stop-free in human (H4's, and
          the one with enough windows), and `orf`, the window is an ORF in human (H15's, almost never assessed
          and kept here so the positive control can be exact).
shuffle   synonymous for a protein gene, dinucleotide for an rRNA gene, REPLICATES draws. The draws are made
          once per gene and species and every candidate of that gene reads the same draws, which is what makes
          a scan of thousands of candidates affordable; H15 drew per peptide. The rRNA shuffle is therefore of
          the whole gene, where H15 shuffled the candidate's own window: a different, more permissive null.

The reading of the numbers is fixed in `results/h39/registration.md`, written before any candidate was scored.
Nothing here chooses a reading: this module computes, `nulls.bh` corrects, and the registration decides.
Writes candidates.tsv and scan.tsv.
"""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from . import codes, frames, nulls, shuffle
from .catalogue import PEPTIDES, place

MIN_CODONS = 20
REPLICATES = 1000
SEED = 20261130
READINGS = ("own", "own_agr_r", "standard")
STATISTICS = ("kept", "open")
LEVELS = ("species", "family")
BIG = frames.BIG


@dataclass(frozen=True)
class Candidate:
    """One human ORF of at least MIN_CODONS codons, in one gene, strand, frame and reading."""
    gene: str            # the alignment's name without .fasta.gz, e.g. "ND5.codon"
    strand: str          # "+" the gene's sense strand, "-" its complement
    reading: str         # own, own_agr_r, standard
    q0: int              # the start codon's index in the strand-oriented, ungapped human sequence
    n: int               # codons from the start to the first stop, the first unknown codon, or the gene's end
    start_codon: str
    host_frame: bool     # the host protein's own reading frame: the protein itself, never a discovery

    @property
    def name(self) -> str:
        return f"{self.gene}|{self.strand}|{self.reading}|{self.q0}+{self.n}"

    @property
    def protein(self) -> bool:
        return self.gene.endswith(".codon")


def next_in_frame(flag: np.ndarray) -> np.ndarray:
    """For each position, the nearest position at or after it in the same frame where `flag` holds (BIG if none).

    `frames._next` with the same result and without its (rows, length) index array, which on the scan's
    (REPLICATES, length) input costs more than the answer does.
    """
    R, L = flag.shape
    L3 = -(-L // 3) * 3
    f = np.zeros((R, L3), dtype=bool)
    f[:, :L] = flag
    pos = np.arange(L3, dtype=np.int32).reshape(1, -1, 3)
    arr = np.where(f.reshape(R, -1, 3), pos, np.int32(BIG))
    nxt = np.minimum.accumulate(arr[:, ::-1, :], axis=1)[:, ::-1, :]
    return nxt.reshape(R, L3)[:, :L]


# ---------------------------------------------------------------------------------------------------------
# the candidates, read off the human row


def human_frame(host: frames.Host, table: codes.Table) -> dict:
    """The human row's reading: per position, a start codon, the next stop and the next unknown codon in frame."""
    h = host.row("homo-sapiens")
    L = int(host.length[h])
    cidx = codes.codon_index(host.nt[h, :L])
    ok = cidx >= 0
    stop = np.zeros(L, dtype=bool)
    start = np.zeros(L, dtype=bool)
    stop[ok] = table.stop[cidx[ok]]
    start[ok] = table.start[cidx[ok]]
    return {"length": L, "start": start, "stop": stop,
            "next_stop": next_in_frame(stop[None, :])[0], "next_bad": next_in_frame((cidx == -1)[None, :])[0]}


def orf_length(hf: dict, q: int) -> int:
    """Codons from q to the first stop, the first unknown codon, or the gene's end, whichever comes first."""
    L = hf["length"]
    to_stop = (int(hf["next_stop"][q]) - q) // 3 if hf["next_stop"][q] < BIG else (L - q) // 3
    to_bad = (int(hf["next_bad"][q]) - q) // 3 if hf["next_bad"][q] < BIG else (L - q) // 3
    return int(min(to_stop, to_bad, (L - q) // 3))


def candidates(gene: str, strand: str, reading: str, hf: dict, host: frames.Host,
               min_codons: int = MIN_CODONS) -> list[Candidate]:
    """Every start codon of the human row whose ORF reaches `min_codons`, in this gene, strand and reading."""
    protein = gene.endswith(".codon")
    h = host.row("homo-sapiens")
    out = []
    for q in np.flatnonzero(hf["start"]):
        q = int(q)
        n = orf_length(hf, q)
        if n < min_codons:
            continue
        out.append(Candidate(gene, strand, reading, q, n,
                             "".join("ACGTN"[b] for b in host.nt[h, q:q + 3]),
                             host_frame=protein and strand == "+" and q % 3 == 0))
    return out


# a peptide's published reading, in the names the scan's three readings carry
PUBLISHED_READING = {"standard": "standard", "mito": "own", "mito_agr_r": "own_agr_r"}


@lru_cache(maxsize=None)
def _catalogued(data_str: str) -> dict[tuple[str, str, str, int], str]:
    return catalogued(Path(data_str))


def catalogued(data: Path) -> dict[tuple[str, str, str, int], str]:
    """{(alignment, strand, reading, the human index the scan gives it): the published peptide's name}.

    `catalogue.place` gives the start's index in the gene's own orientation; a "-" peptide's index in the
    strand-oriented sequence `frames.load_host` builds is counted from the other end, as `frames.placed` does.

    **The reading is part of the key, and must be.** A frame is a start position *and* a way of reading it: at
    MENTSH's start the published reading (AGA and AGG as stops) runs 18 codons and stops, while own_agr_r runs
    29 and keeps going. Keyed by position alone, the label put MENTSH's name on that 29-codon frame, which is
    not MENTSH, and the run's control then compared it against H15's MENTSH and called the scan wrong.
    """
    out: dict[tuple[str, str, str, int], str] = {}
    lengths: dict[str, int] = {}
    for pep in PEPTIDES:
        if pep.alignment not in lengths:
            from ..seqio import read_fasta
            aln = read_fasta(data / "alignments" / f"{pep.alignment}.fasta.gz")
            lengths[pep.alignment] = len(aln["homo-sapiens"].upper().replace("-", ""))
        i = place(pep, data)["human_index"]
        q0 = i if pep.strand == "+" else lengths[pep.alignment] - 1 - i
        out[(pep.alignment, pep.strand, PUBLISHED_READING[pep.reading], int(q0))] = pep.name
    return out


# ---------------------------------------------------------------------------------------------------------
# reading a candidate in every species


@dataclass
class Fast:
    """`frames.state_at` with the window's coverage in constant time.

    state_at spends all its time in `nongap[:, cols].mean(1)`, a gather of 3n columns over every species. Those
    columns are always a run of the human row's non-gap columns, so the same number comes from one cumulative
    sum taken once per alignment. Everything else state_at does is already one lookup per species.
    """
    host: frames.Host
    hcols: np.ndarray        # the human row's columns, strand-oriented
    cum_cov: np.ndarray      # (species, len(hcols) + 1): bases held among the human columns before each index
    pos: np.ndarray          # (species, len(hcols)): the ungapped position of each human column


def fast(host: frames.Host) -> Fast:
    h = host.row("homo-sapiens")
    hcols = np.flatnonzero(host.nongap[h])
    sub = host.nongap[:, hcols]
    cum = np.zeros((sub.shape[0], sub.shape[1] + 1), dtype=np.int32)
    np.cumsum(sub, axis=1, out=cum[:, 1:])
    return Fast(host, hcols, cum, host.cum[:, hcols].astype(np.int32))


def state(f: Fast, rd: frames.Reader, q: int, n: int) -> dict[str, np.ndarray]:
    """`frames.state_at` for the frame of n codons whose human start is at human index q, in every species.

    The same three answers; only `coverage` is reached by another road, and the reasons are not rebuilt (the
    scan reports counts, not a reason per species).
    """
    host = f.host
    S = len(host.slugs)
    m = frames.needed(n)
    r = np.arange(S)
    cov = (f.cum_cov[:, q + 3 * n] - f.cum_cov[:, q]) / (3 * n)
    p = f.pos[:, q]
    inside = p < host.length
    pp = np.where(inside, p, 0)
    k_stop = np.where(rd.next_stop[r, pp] >= BIG, BIG, (rd.next_stop[r, pp] - pp) // 3)
    k_bad = np.where(rd.next_bad[r, pp] >= BIG, BIG, (rd.next_bad[r, pp] - pp) // 3)
    avail = (host.length - pp) // 3
    start = rd.start[r, pp] & inside
    early = (k_stop < m) & (k_stop < k_bad)
    gap = (cov < frames.COVERAGE_MIN) | ~inside
    amb = ~gap & ~early & (k_bad < m)
    off = ~gap & ~early & ~amb & (avail < m)
    decided = ~gap & ~amb & ~off
    st = np.full(S, frames.NOT_ASSESSED, dtype=np.int8)
    st[decided & ~early & start] = frames.KEPT
    st[decided & (early | ~start)] = frames.LOST
    return {"state": st, "open": decided & ~early, "p": p, "coverage": cov}


def readers(host: frames.Host, reading: str, code_of: dict[str, int]) -> frames.Reader:
    """One Reader for the whole alignment under one reading, every species read with its own NCBI table."""
    return frames.reader(host, [codes.tables(code_of[s], reading) for s in host.slugs])


# ---------------------------------------------------------------------------------------------------------
# the window null


def window_rows(c: Candidate, f: Fast, rd: frames.Reader, hf: dict, obs: dict, cls: np.ndarray,
                classes: list[str]) -> list[dict]:
    """The window null of one candidate: both criteria, both statistics, per class."""
    L, n = hf["length"], c.n
    starts, is_orf = [], []
    for q in range(0, L - 3 * n + 1):
        if c.protein and q % 3 != c.q0 % 3:
            continue
        if (q - c.q0) % 3 == 0 and abs(q - c.q0) < 3 * n:          # overlaps the candidate in its own frame
            continue
        if hf["next_stop"][q] - q < 3 * n or hf["next_bad"][q] - q < 3 * n:
            continue                                               # criterion `open`: stop-free and known in human
        starts.append(q)
        is_orf.append(bool(hf["start"][q]))
    is_orf = np.array(is_orf, dtype=bool)
    drawn = {st: {name: [] for name in classes} for st in STATISTICS}
    for q in starts:
        sw = state(f, rd, q, n)
        for st in STATISTICS:
            for name, (k, share) in nulls.class_shares(sw["state"], sw["open"], cls, classes, st).items():
                # H15 counts a window into the null only where the window itself is assessed in at least
                # SPECIES_MIN species of that class; a share taken over five species is not a draw from the
                # same quantity. NaN here, dropped below, is that same rule.
                drawn[st][name].append(share if k >= frames.SPECIES_MIN else float("nan"))
    rows = []
    for criterion in ("open", "orf"):
        keep = np.ones(len(starts), dtype=bool) if criterion == "open" else is_orf
        for st in STATISTICS:
            o = nulls.class_shares(obs["state"], obs["open"], cls, classes, st)
            for name in classes:
                k, s = o[name]
                v = np.array(drawn[st][name], dtype=float)[keep] if len(starts) else np.zeros(0)
                v = v[~np.isnan(v)]
                # null_size is H15's: the windows that entered this class's null. windows_human is how many
                # passed the human criterion at all, before the rule that a window must itself be assessed in
                # SPECIES_MIN species of the class; the two apart say whether a small null is the criterion's
                # doing or the class's coverage.
                base = {"candidate": c.name, "null": "window", "criterion": criterion, "statistic": st,
                        "level": "species", "class": name, "n": k,
                        "observed": None if s != s else float(s), "null_size": int(len(v)),
                        "windows_human": int(keep.sum())}
                if k < frames.SPECIES_MIN:
                    rows.append({**base, "null_mean": None, "p": None,
                                 "status": f"not assessed: under {frames.SPECIES_MIN} assessed species"})
                elif len(v) < nulls.WINDOWS_MIN:
                    rows.append({**base, "null_mean": float(v.mean()) if len(v) else None, "p": None,
                                 "status": f"not assessed: {len(v)} null windows, under {nulls.WINDOWS_MIN}"})
                else:
                    rows.append({**base, "null_mean": float(v.mean()),
                                 "p": float((1 + (v >= s - 1e-12).sum()) / (1 + len(v))), "status": "tested"})
    return rows


# ---------------------------------------------------------------------------------------------------------
# the shuffle null, drawn once per gene and species


def why_not_shuffled(bases: np.ndarray, protein: bool) -> str:
    """"" when this species' gene can be shuffled, else the reason, which is counted and reported."""
    L = len(bases)
    if protein:
        if L % 3:
            return "host length not a multiple of 3"
        if (codes.codon_index(bases)[0::3][:L // 3] < 0).any():
            return "unknown base in the host codons"
        return ""
    return "unknown base in the gene" if (bases > 3).any() else ""


def gene_draws(bases: np.ndarray, protein: bool, table: codes.Table, replicates: int,
               rng: np.random.Generator) -> np.ndarray:
    """`replicates` shuffles of one species' whole gene -> (replicates, L) bases. `why_not_shuffled` first."""
    L = len(bases)
    if protein:
        cod = codes.codon_index(bases)[0::3][:L // 3]
        aa = shuffle.residues(cod, table)
        return shuffle.codons_to_bases(shuffle.synonymous(cod, aa, replicates, rng)).astype(np.int8)
    return shuffle.dinucleotide_many("".join("ACGT"[b] for b in bases), replicates, rng).astype(np.int8)


def flags_of(bases: np.ndarray, table: codes.Table) -> tuple[np.ndarray, np.ndarray]:
    """(R, L) bases, all of them known -> (a start codon begins here, the next stop at or after here in frame)."""
    R, L = bases.shape
    b = bases.astype(np.int16)
    idx = np.full((R, L), -1, dtype=np.int16)
    if L >= 3:
        idx[:, :L - 2] = 16 * b[:, :-2] + 4 * b[:, 1:-1] + b[:, 2:]
    ok = idx >= 0
    stop = np.zeros((R, L), dtype=bool)
    start = np.zeros((R, L), dtype=bool)
    stop[ok] = table.stop[idx[ok]]
    start[ok] = table.start[idx[ok]]
    return start, next_in_frame(stop)


def oriented(bases: np.ndarray, strand: str) -> np.ndarray:
    """The gene's own orientation, or its reverse complement, as `frames.load_host` orients a "-" peptide."""
    if strand == "+":
        return bases
    return np.where(bases[:, ::-1] < 4, 3 - bases[:, ::-1], 4).astype(np.int8)


def selections(cands: list[Candidate], obs: dict, shuffleable: np.ndarray, slugs: list[str],
               meta: dict) -> dict:
    """Which species each candidate's shuffle null counts, decided before any draw.

    A species counts when the candidate is assessed in it and its gene could be shuffled; the family level
    keeps one species per family among exactly those, as `nulls.representatives` picks it. A family lies in one
    class, so one representative set per candidate serves every class.
    """
    out = {}
    for c in cands:
        usable = (obs[c.name]["state"] != frames.NOT_ASSESSED) & shuffleable
        reps = nulls.representatives([slugs[i] for i in np.flatnonzero(usable)], meta)
        out[c.name] = {"usable": usable,
                       "rep": usable & np.array([s in reps for s in slugs])}
    return out


# ---------------------------------------------------------------------------------------------------------
# one gene


def scan_gene(data: Path, gene: str, replicates: int = REPLICATES, seed: int = SEED,
              min_codons: int = MIN_CODONS) -> tuple[list[dict], list[dict], str]:
    """Every candidate of one alignment: its row of candidates.tsv, its null rows, and a note on skipped species."""
    sp = frames.species_table(data)
    meta = {r["slug"]: r for r in sp.iter_rows(named=True)}
    code_of = {s: int(r["transl_table"]) for s, r in meta.items()}
    protein = gene.endswith(".codon")
    path = data / "alignments" / f"{gene}.fasta.gz"

    hosts = {s: frames.load_host(path, s, set(meta)) for s in ("+", "-")}
    fasts = {s: fast(h) for s, h in hosts.items()}
    slugs = hosts["+"].slugs
    cls = np.array([meta[s]["class"] for s in slugs], dtype=object)
    classes = sorted({c for c in set(cls) if int((cls == c).sum()) >= frames.SPECIES_MIN})

    rds = {(s, r): readers(hosts[s], r, code_of) for s in ("+", "-") for r in READINGS}
    hfs = {(s, r): human_frame(hosts[s], codes.tables(code_of["homo-sapiens"], r))
           for s in ("+", "-") for r in READINGS}

    cands: list[Candidate] = []
    for s in ("+", "-"):
        for r in READINGS:
            cands += candidates(gene, s, r, hfs[(s, r)], hosts[s], min_codons)

    obs = {c.name: state(fasts[c.strand], rds[(c.strand, c.reading)], c.q0, c.n) for c in cands}
    rows: list[dict] = []
    for c in cands:
        rows += window_rows(c, fasts[c.strand], rds[(c.strand, c.reading)], hfs[(c.strand, c.reading)],
                            obs[c.name], cls, classes)

    # the shuffle null: one set of draws per species, read by every candidate of this gene
    host_plus = hosts["+"]
    skipped: dict[str, int] = {}
    shuffleable = np.zeros(len(slugs), dtype=bool)
    for i, slug in enumerate(slugs):
        why = why_not_shuffled(host_plus.nt[i, :int(host_plus.length[i])], protein)
        shuffleable[i] = not why
        if why:
            skipped[why] = skipped.get(why, 0) + 1
    sels = selections(cands, obs, shuffleable, slugs, meta)

    by_key: dict[tuple[str, str], list[Candidate]] = {}
    for c in cands:
        by_key.setdefault((c.strand, c.reading), []).append(c)
    order = {c.name: i for i, c in enumerate(cands)}
    keys = [(st, name, lv) for st in STATISTICS for name in classes for lv in LEVELS]
    acc = {k: np.zeros((len(cands), replicates), dtype=np.int32) for k in keys}
    real = {k: np.zeros(len(cands), dtype=np.int32) for k in keys}

    for i, slug in enumerate(slugs):
        if not shuffleable[i] or cls[i] not in classes:
            continue
        L = int(host_plus.length[i])
        draws = gene_draws(host_plus.nt[i, :L], protein, codes.tables(code_of[slug], "own"), replicates,
                           shuffle.rng_for(seed, gene, slug))
        both = np.concatenate([host_plus.nt[i, :L][None, :], draws], axis=0)   # row 0: the real gene
        for (strand, reading), group in by_key.items():
            b = oriented(both, strand)
            start_f, nxt = flags_of(b, codes.tables(code_of[slug], reading))
            name = cls[i]
            for c in group:
                sel = sels[c.name]
                if not sel["usable"][i]:
                    continue
                j = order[c.name]
                p, m = int(obs[c.name]["p"][i]), frames.needed(c.n)
                if p + 3 * m > b.shape[1]:
                    continue
                opened = (nxt[:, p] - p) >= 3 * m
                got = {"open": opened, "kept": opened & start_f[:, p]}
                levels = ("species", "family") if sel["rep"][i] else ("species",)
                for st in STATISTICS:
                    for lv in levels:
                        acc[(st, name, lv)][j] += got[st][1:]
                        real[(st, name, lv)][j] += int(got[st][0])

    kind = "synonymous" if protein else "dinucleotide"
    for c in cands:
        j = order[c.name]
        for st in STATISTICS:
            for lv in LEVELS:
                for name in classes:
                    k = int((sels[c.name]["usable" if lv == "species" else "rep"] & (cls == name)).sum())
                    base = {"candidate": c.name, "null": kind, "criterion": "shuffle", "statistic": st,
                            "level": lv, "class": name, "n": k, "null_size": replicates}
                    if k < frames.SPECIES_MIN:
                        rows.append({**base, "observed": None, "null_mean": None, "p": None,
                                     "status": f"not assessed: under {frames.SPECIES_MIN} species"})
                        continue
                    o = real[(st, name, lv)][j] / k
                    v = acc[(st, name, lv)][j] / k
                    rows.append({**base, "observed": float(o), "null_mean": float(v.mean()),
                                 "p": float((1 + (v >= o - 1e-12).sum()) / (1 + replicates)), "status": "tested"})

    label = _catalogued(str(data))
    table = [{"candidate": c.name, "gene": gene, "strand": c.strand, "reading": c.reading, "human_index": c.q0,
              "codons": c.n, "start_codon": c.start_codon, "host_frame": c.host_frame,
              "catalogued": label.get((c.gene, c.strand, c.reading, c.q0), ""),
              "species_assessed": int((obs[c.name]["state"] != frames.NOT_ASSESSED).sum()),
              "species_kept": int((obs[c.name]["state"] == frames.KEPT).sum()),
              "shuffled_species": int(((obs[c.name]["state"] != frames.NOT_ASSESSED) & shuffleable).sum())}
             for c in cands]
    return table, rows, "; ".join(f"{why}: {k}" for why, k in sorted(skipped.items()))


def _task(args):
    data, gene, replicates, seed, min_codons = args
    return (gene, *scan_gene(data, gene, replicates, seed, min_codons))


def genes(data: Path) -> list[str]:
    """The nucleotide alignments of the build, in a fixed order: the 13 codon alignments and the two rRNAs."""
    names = [p.name[: -len(".fasta.gz")] for p in sorted((data / "alignments").glob("*.fasta.gz"))]
    return sorted(n for n in names if not n.endswith(".aa"))


def main(data: Path, out: Path, replicates: int = REPLICATES, seed: int = SEED, jobs: int = 1,
         min_codons: int = MIN_CODONS, only: list[str] | None = None) -> tuple[pl.DataFrame, pl.DataFrame]:
    out.mkdir(parents=True, exist_ok=True)
    names = [g for g in genes(data) if only is None or g in only]
    tasks = [(data, g, replicates, seed, min_codons) for g in names]
    if jobs > 1:
        with ProcessPoolExecutor(jobs) as ex:
            results = list(ex.map(_task, tasks))
    else:
        results = [_task(t) for t in tasks]
    table, rows = [], []
    for gene, t, r, note in results:
        table += t
        rows += r
        print(f"{gene}: {len(t)} candidates; shuffle skipped species: {note or 'none'}", flush=True)
    cand = pl.DataFrame(table, infer_schema_length=None).sort(["gene", "strand", "reading", "human_index"])
    cand.write_csv(out / "candidates.tsv", separator="\t")
    res = pl.DataFrame(rows, infer_schema_length=None).with_columns(pl.lit(seed).alias("seed"))
    res = bh(res)
    res = res.sort(["null", "criterion", "statistic", "level", "class", "candidate"])
    res.write_csv(out / "scan.tsv", separator="\t", float_precision=6)
    return cand, res


def bh(res: pl.DataFrame) -> pl.DataFrame:
    """q within null, criterion, statistic, level, class and the candidate's reading, over the tested rows.

    The reading is part of the family because a candidate exists only under the reading that found it, so the
    three readings are three scans and each is corrected on its own.
    """
    from statsmodels.stats.multitest import multipletests
    res = res.with_columns(pl.col("candidate").str.split("|").list.get(2).alias("reading"))
    q = np.full(res.height, np.nan)
    pdf = res.with_row_index("_i")
    for _, g in pdf.filter(pl.col("status") == "tested").group_by(
            ["null", "criterion", "statistic", "level", "class", "reading"], maintain_order=True):
        q[g["_i"].to_numpy()] = multipletests(g["p"].to_numpy(), method="fdr_bh")[1]
    return res.with_columns(pl.Series("q", q).fill_nan(None))
