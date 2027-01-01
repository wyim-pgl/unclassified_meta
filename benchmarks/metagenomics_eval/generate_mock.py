"""Ground-truth mock metagenomic benchmark generator with held-out & divergent spike-in splits.

Creates paired-end FASTQ reads, ground-truth abundance tables (`truth.tsv`, `truth_counts.tsv`,
`truth_decoys.tsv`), NCBI-style taxonomy dumps (`nodes.dmp`, `names.dmp`, `ktaxonomy.tsv`), sealed
`unclassified_meta` reference folders (`refs/`), a host decoy FASTA (`host.fa`), explicit DB splits
(`db_split/core_db.fa` vs `db_split/held_out.fa`), optional offline Kraken2 DB construction & execution,
and optional k-mer-derived Centrifuger per-read outputs (`.cfr.tsv`).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import random
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from unclassified_meta import manifest

BASES = "ACGT"
CODONS = sorted(a + b + c for a in BASES for b in BASES for c in BASES)
AA = "ACDEFGHIKLMNPQRSTVWY"
CODON_TABLE = dict(
    zip(CODONS, "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF")
)


@dataclass(frozen=True)
class TaxonSpec:
    taxon_id: str
    name: str
    parent_id: str
    rank: str
    category: str
    db_status: str  # in_db | held_out | viral_known | viral_nt_divergent | viral_protein_only | viral_novel | host_decoy | rrna_decoy | plant_protein_decoy
    sister_taxid: str = ""
    ref_accession: str = ""
    base_pairs: int = 0
    group_b_fold: float = 1.0


TAXONOMY_TREE: tuple[tuple[str, str, str, str], ...] = (
    ("1", "1", "no rank", "root"),
    ("131567", "1", "no rank", "cellular organisms"),
    ("2", "131567", "superkingdom", "Bacteria"),
    ("1224", "2", "phylum", "Pseudomonadota"),
    ("1239", "2", "phylum", "Bacillota"),
    ("9101", "1224", "genus", "Mockbacter"),
    ("9201", "1224", "genus", "Simulibacter"),
    ("9301", "1239", "genus", "Bacilloid"),
    ("91001", "9101", "species", "Mockbacter alpha"),
    ("91002", "9101", "species", "Mockbacter beta"),
    ("91003", "9101", "species", "Mockbacter gamma"),
    ("92001", "9201", "species", "Simulibacter primus"),
    ("92002", "9201", "species", "Simulibacter secundus"),
    ("93001", "9301", "species", "Bacilloid delta"),
    ("93002", "9301", "species", "Bacilloid epsilon"),
    ("10239", "1", "superkingdom", "Viruses"),
    ("7101", "10239", "genus", "Mockvirus"),
    ("71001", "7101", "species", "Mockvirus known"),
    ("71002", "7101", "species", "Mockvirus divergent"),
    ("71003", "7101", "species", "Mockvirus cryptic"),
    ("71004", "7101", "species", "Mockvirus novel"),
    ("2759", "131567", "superkingdom", "Eukaryota"),
    ("33090", "2759", "kingdom", "Viridiplantae"),
    ("33091", "33090", "genus", "Testplant"),
    ("33092", "33091", "species", "Testplant host"),
    ("33208", "2759", "kingdom", "Metazoa"),
    ("9606", "33208", "species", "Homo sapiens"),
)


MOCK_TAXA: tuple[TaxonSpec, ...] = (
    TaxonSpec("91001", "Mockbacter alpha", "9101", "species", "bacteria", "in_db", base_pairs=320),
    TaxonSpec("91002", "Mockbacter beta", "9101", "species", "bacteria", "in_db", base_pairs=260),
    TaxonSpec("91003", "Mockbacter gamma", "9101", "species", "bacteria", "held_out",
              sister_taxid="91002", base_pairs=260, group_b_fold=2.0),
    TaxonSpec("92001", "Simulibacter primus", "9201", "species", "bacteria", "in_db", base_pairs=540),
    TaxonSpec("92002", "Simulibacter secundus", "9201", "species", "bacteria", "in_db", base_pairs=54),
    TaxonSpec("93001", "Bacilloid delta", "9301", "species", "bacteria", "in_db", base_pairs=240),
    TaxonSpec("93002", "Bacilloid epsilon", "9301", "species", "bacteria", "held_out",
              sister_taxid="93001", base_pairs=220),
    TaxonSpec("71001", "Mockvirus known", "7101", "species", "virus", "viral_known",
              ref_accession="NC_71001.1", base_pairs=240),
    TaxonSpec("71002", "Mockvirus divergent", "7101", "species", "virus", "viral_nt_divergent",
              ref_accession="NC_71002.1", base_pairs=180, group_b_fold=3.0),
    TaxonSpec("71003", "Mockvirus cryptic", "7101", "species", "virus", "viral_protein_only",
              ref_accession="YP_710031.1", base_pairs=220),
    TaxonSpec("71004", "Mockvirus novel", "7101", "species", "virus", "viral_novel", base_pairs=220),
)

IN_DB_CORE_TAXIDS = frozenset({"91001", "91002", "92001", "92002", "93001", "71001"})
WITHHELD_FROM_CORE_TAXIDS = frozenset({"91003", "93002", "71002", "71003", "71004"})
DIVERGENT_STRAIN_TAXIDS = frozenset({"94001", "94002", "72001"})
DIVERGENT_STRAIN_TAXONOMY_TREE: tuple[tuple[str, str, str, str], ...] = (
    ("9401", "1224", "genus", "Divergibacter"),
    ("94001", "9401", "species", "Divergibacter alpha"),
    ("94002", "9401", "species", "Divergibacter beta"),
    ("7201", "10239", "genus", "Divergivirus"),
    ("72001", "7201", "species", "Divergivirus alpha"),
)
DIVERGENT_STRAIN_TAXA: tuple[TaxonSpec, ...] = (
    TaxonSpec("94001", "Divergibacter alpha", "9401", "species", "bacteria", "divergent_strain",
              base_pairs=320, group_b_fold=1.5),
    TaxonSpec("94002", "Divergibacter beta", "9401", "species", "bacteria", "divergent_strain",
              base_pairs=280),
    TaxonSpec("72001", "Divergivirus alpha", "7201", "species", "virus", "divergent_strain",
              ref_accession="NC_72001.1", base_pairs=260, group_b_fold=2.0),
)
DECOY_SOURCES = {
    "host": ("host_decoy", "Testplant host genome"),
    "rrna": ("rrna_decoy", "Testplant rRNA"),
    "plant_gene": ("plant_protein_decoy", "Testplant unanchored gene"),
}


def rand_seq(rng: random.Random, n: int, gc: float = 0.45) -> str:
    weights = [(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0]
    return "".join(rng.choices(BASES, weights=weights, k=n))


def orf_genome(rng: random.Random, n_codons: int) -> str:
    """Random coding sequence free of internal stop codons."""
    stops = {"TAA", "TAG", "TGA"}
    codons = ["ATG"]
    while len(codons) < n_codons:
        c = rand_seq(rng, 3, 0.5)
        if c not in stops:
            codons.append(c)
    return "".join(codons)


def translate(nt: str) -> str:
    return "".join(CODON_TABLE[nt[i:i + 3]] for i in range(0, len(nt) - 2, 3))


def mutate(rng: random.Random, seq: str, rate: float) -> str:
    out = list(seq)
    for i, ch in enumerate(out):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in BASES if b != ch])
    return "".join(out)


def synonymous_mutate(rng: random.Random, nt: str, rate: float) -> str:
    """Mutate degenerate codon positions while preserving the amino-acid sequence."""
    codons = [nt[i:i + 3] for i in range(0, len(nt), 3)]
    for idx, codon in enumerate(codons):
        if idx and len(codon) == 3 and rng.random() < rate:
            alts = [codon[:2] + b for b in BASES if b != codon[2] and CODON_TABLE[codon[:2] + b] == CODON_TABLE[codon]]
            if alts:
                codons[idx] = rng.choice(alts)
    return "".join(codons)


def revcomp(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def sample_fragments(
    rng: random.Random,
    genome: str,
    n_pairs: int,
    read_len: int = 150,
    insert_min: int = 280,
    insert_max: int = 360,
    err_rate: float = 0.003,
):
    g_len = len(genome)
    for _ in range(n_pairs):
        frag_len = min(g_len, rng.randint(insert_min, insert_max))
        start = rng.randint(0, g_len - frag_len)
        frag = genome[start:start + frag_len]
        if rng.random() < 0.5:
            frag = revcomp(frag)
        r1 = mutate(rng, frag[:read_len], err_rate)
        r2 = mutate(rng, revcomp(frag)[:read_len], err_rate)
        yield r1, r2


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_taxonomy_files(tax_dir: Path, *, include_divergent_strains: bool = False) -> tuple[Path, Path, Path]:
    """Write NCBI-style nodes.dmp, names.dmp, and Kraken2 ktaxonomy.tsv."""
    tax_tree = TAXONOMY_TREE + (DIVERGENT_STRAIN_TAXONOMY_TREE if include_divergent_strains else ())
    tax_dir.mkdir(parents=True, exist_ok=True)
    nodes_lines = [f"{tid}\t|\t{parent}\t|\t{rank}\t|\t\t|\n" for tid, parent, rank, _ in tax_tree]
    names_lines = [f"{tid}\t|\t{name}\t|\t\t|\tscientific name\t|\n" for tid, _, _, name in tax_tree]
    depth_map: dict[str, int] = {}
    parent_map = {tid: p for tid, p, _, _ in tax_tree}
    for tid, _, _, _ in tax_tree:
        d, cur = 0, tid
        while cur != "1" and d < 50:
            cur = parent_map[cur]
            d += 1
        depth_map[tid] = d
    ktax_lines = [
        f"{tid}\t|\t{parent}\t|\t{rank}\t|\t{depth_map[tid]}\t|\t{name}\n"
        for tid, parent, rank, name in tax_tree
    ]
    nodes_p = tax_dir / "nodes.dmp"
    names_p = tax_dir / "names.dmp"
    ktax_p = tax_dir / "ktaxonomy.tsv"
    nodes_p.write_text("".join(nodes_lines))
    names_p.write_text("".join(names_lines))
    ktax_p.write_text("".join(ktax_lines))
    return nodes_p, names_p, ktax_p


def _seal_refs(out: Path) -> None:
    for sub in ("rrna", "viral", "protein"):
        d = out / "refs" / sub
        files = sorted(f.name for f in d.iterdir() if f.is_file() and f.name != manifest.NAME)
        manifest.seal(d, files, {"step": "mock benchmark fixture"})


def build_kraken2_db(core_fa: Path, tax_dir: Path, db_dir: Path, threads: int = 1) -> Path:
    """Build an offline Kraken2 database from core_db.fa and custom taxonomy dumps."""
    if shutil.which("kraken2-build") is None:
        raise FileNotFoundError("kraken2-build not found on PATH")
    if db_dir.exists():
        shutil.rmtree(db_dir)
    (db_dir / "taxonomy").mkdir(parents=True, exist_ok=True)
    shutil.copyfile(tax_dir / "nodes.dmp", db_dir / "taxonomy" / "nodes.dmp")
    shutil.copyfile(tax_dir / "names.dmp", db_dir / "taxonomy" / "names.dmp")
    shutil.copyfile(tax_dir / "ktaxonomy.tsv", db_dir / "ktaxonomy.tsv")

    subprocess.run(
        ["kraken2-build", "--db", str(db_dir), "--no-masking", "--add-to-library", str(core_fa)],
        check=True, capture_output=True, text=True,
    )
    subprocess.run(
        ["kraken2-build", "--db", str(db_dir), "--build", "--threads", str(threads), "--no-masking"],
        check=True, capture_output=True, text=True,
    )
    return db_dir


def run_kraken2_sample(
    db_dir: Path,
    r1: Path,
    r2: Path,
    out_per_read: Path,
    out_report: Path,
    threads: int = 1,
) -> None:
    if shutil.which("kraken2") is None:
        raise FileNotFoundError("kraken2 not found on PATH")
    out_per_read.parent.mkdir(parents=True, exist_ok=True)
    out_report.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            "kraken2", "--db", str(db_dir), "--threads", str(threads),
            "--paired", "--output", str(out_per_read), "--report", str(out_report),
            str(r1), str(r2),
        ],
        check=True, capture_output=True, text=True,
    )


class KmerMatcher:
    """Fast exact k-mer matcher producing Centrifuge/Centrifuger-compatible per-read hits."""

    def __init__(self, ref_fasta: Path, k: int = 25):
        self.k = k
        self.index: dict[str, list[tuple[str, str]]] = defaultdict(list)
        self._load(ref_fasta)

    def _load(self, ref_fasta: Path) -> None:
        records = _read_fasta_records(ref_fasta)
        for header, seq in records:
            seqid = header.split()[0]
            taxid = _parse_kraken_taxid(header)
            if not taxid:
                continue
            s = seq.upper()
            seen_kmers: set[str] = set()
            for i in range(0, len(s) - self.k + 1):
                km = s[i:i + self.k]
                if "N" in km or km in seen_kmers:
                    continue
                seen_kmers.add(km)
                self.index[km].append((seqid, taxid))

    def query_sequence_hits(
        self,
        seqs: list[str],
        max_assignments: int = 5,
        hitk_factor: int = 40,
    ) -> list[tuple[str, str, int, int, int, int]]:
        """Return up to max_assignments (seqid, taxid, score, second_score, hitlen, num_matches) tuples."""
        k = self.k
        pos_by_target: dict[tuple[str, str], list[tuple[int, int, int]]] = defaultdict(list)
        for s_idx, raw in enumerate(seqs):
            up = raw.upper()
            for st_idx, strand_seq in enumerate((up, revcomp(up))):
                for i in range(0, len(strand_seq) - k + 1):
                    hits = self.index.get(strand_seq[i:i + k])
                    if hits:
                        for target in hits:
                            pos_by_target[target].append((s_idx, st_idx, i))
        if not pos_by_target:
            return []

        best_by_tax: dict[str, tuple[str, int, int]] = {}
        for (seqid, taxid), occs in pos_by_target.items():
            # Merge overlapping k-mer hits per mate and strand into contiguous exact-match blocks,
            # selecting the higher-scoring orientation per mate and summing matched bp across blocks/mates
            # (matching Centrifuger's hitLength semantics).
            by_mate_strand: dict[tuple[int, int], set[int]] = defaultdict(set)
            for s_idx, st_idx, pos in occs:
                by_mate_strand[(s_idx, st_idx)].add(pos)
            mate_best: dict[int, tuple[int, int]] = {}
            for (s_idx, _st_idx), starts in by_mate_strand.items():
                ordered = sorted(starts)
                cur_s = ordered[0]
                cur_e = cur_s + k
                m_score = 0
                m_hl = 0
                for p in ordered[1:]:
                    if p <= cur_e:
                        cur_e = max(cur_e, p + k)
                    else:
                        blk = cur_e - cur_s
                        m_score += max(1, blk - 15) ** 2
                        m_hl += blk
                        cur_s, cur_e = p, p + k
                blk = cur_e - cur_s
                m_score += max(1, blk - 15) ** 2
                m_hl += blk
                prev_m = mate_best.get(s_idx)
                if prev_m is None or (m_score, m_hl) > prev_m:
                    mate_best[s_idx] = (m_score, m_hl)
            score = sum(v[0] for v in mate_best.values())
            total_hl = sum(v[1] for v in mate_best.values())
            prev = best_by_tax.get(taxid)
            if prev is None or (score, total_hl) > (prev[1], prev[2]):
                best_by_tax[taxid] = (seqid, score, total_hl)

        ranked = sorted(
            ((seqid, tid, sc, hl) for tid, (seqid, sc, hl) in best_by_tax.items()),
            key=lambda x: (-x[2], -x[3], x[1]),
        )
        top_score = ranked[0][2]
        cutoff = top_score - hitk_factor if hitk_factor > 0 else top_score
        kept = [r for r in ranked if r[2] >= cutoff][:max_assignments]
        second_score = ranked[1][2] if len(ranked) > 1 else 0
        n_matches = len(kept)
        return [(seqid, tid, sc, second_score if idx == 0 else 0, hl, n_matches)
                for idx, (seqid, tid, sc, hl) in enumerate(kept)]


def _parse_kraken_taxid(header: str) -> str:
    tok = header.split()[0]
    if "kraken:taxid|" in tok:
        return tok.split("kraken:taxid|", 1)[1].split("|", 1)[0]
    return ""


def _read_fasta_records(path: Path) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    recs.append((header, "".join(chunks)))
                header = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        recs.append((header, "".join(chunks)))
    return recs


def kmer_classify_fastq_to_cfr(
    matcher: KmerMatcher,
    r1: Path,
    r2: Path | None,
    out_cfr: Path,
    max_assignments: int = 5,
    hitk_factor: int = 40,
) -> None:
    """Classify paired or single FASTQ reads with KmerMatcher and write Centrifuger 8-column TSV."""
    out_cfr.parent.mkdir(parents=True, exist_ok=True)
    open1 = gzip.open if str(r1).endswith(".gz") else open
    open2 = (gzip.open if str(r2).endswith(".gz") else open) if r2 else None
    with open1(r1, "rt") as f1, (open2(r2, "rt") if r2 and open2 else open(r1, "rt")) as f2, open(out_cfr, "w") as fo:
        fo.write("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n")
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().strip()
            f1.readline()
            f1.readline()
            rid = h1[1:].strip().split()[0]
            if rid.endswith(("/1", "/2")):
                rid = rid[:-2]
            seqs = [s1]
            qlen = len(s1)
            if r2:
                f2.readline()
                s2 = f2.readline().strip()
                f2.readline()
                f2.readline()
                seqs.append(s2)
                qlen += len(s2)
            hits = matcher.query_sequence_hits(seqs, max_assignments=max_assignments, hitk_factor=hitk_factor)
            if not hits:
                fo.write(f"{rid}\tunclassified\t0\t0\t0\t0\t{qlen}\t0\n")
            else:
                for seqid, tid, sc, sc2, hl, nm in hits:
                    fo.write(f"{rid}\t{seqid}\t{tid}\t{sc}\t{sc2}\t{hl}\t{qlen}\t{nm}\n")


def kmer_classify_fasta_to_cfr(
    matcher: KmerMatcher,
    fasta_path: Path,
    out_cfr: Path,
    max_assignments: int = 5,
    hitk_factor: int = 40,
) -> None:
    """Classify FASTA sequences (e.g. panel-taxonomy target contigs) in Centrifuger TSV format."""
    out_cfr.parent.mkdir(parents=True, exist_ok=True)
    with open(out_cfr, "w") as fo:
        fo.write("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n")
        for header, seq in _read_fasta_records(fasta_path):
            rid = header.split()[0]
            hits = matcher.query_sequence_hits([seq], max_assignments=max_assignments, hitk_factor=hitk_factor)
            if not hits:
                fo.write(f"{rid}\tunclassified\t0\t0\t0\t0\t{len(seq)}\t0\n")
            else:
                for seqid, tid, sc, sc2, hl, nm in hits:
                    fo.write(f"{rid}\t{seqid}\t{tid}\t{sc}\t{sc2}\t{hl}\t{len(seq)}\t{nm}\n")


def verify_db_split(core_fa: Path, held_out_fa: Path, kraken2_db: Path | None = None) -> dict[str, Any]:
    """Verify strict separation between core classifier DB and held-out / novel spike-in genomes."""
    core_recs = _read_fasta_records(core_fa)
    held_recs = _read_fasta_records(held_out_fa)
    core_taxids = {_parse_kraken_taxid(h) for h, _ in core_recs}
    held_taxids = {_parse_kraken_taxid(h) for h, _ in held_recs}
    core_seqs = {seq for _, seq in core_recs}
    held_seqs = {seq for _, seq in held_recs}

    if "" in core_taxids or "" in held_taxids:
        raise AssertionError("missing kraken:taxid|<id> tag in db_split FASTA")
    overlap_tax = core_taxids & held_taxids
    if overlap_tax:
        raise AssertionError(f"core_db and held_out overlap on taxIDs: {sorted(overlap_tax)}")
    bad_withheld = core_taxids & WITHHELD_FROM_CORE_TAXIDS
    if bad_withheld:
        raise AssertionError(f"withheld taxa leaked into core_db: {sorted(bad_withheld)}")
    if core_seqs & held_seqs:
        raise AssertionError("identical sequence found in both core_db and held_out")

    k2_taxids: set[str] = set()
    if kraken2_db is not None and (kraken2_db / "seqid2taxid.map").exists():
        for line in (kraken2_db / "seqid2taxid.map").read_text().splitlines():
            parts = line.split("\t")
            if len(parts) >= 2:
                k2_taxids.add(parts[1].strip())
        if k2_taxids & WITHHELD_FROM_CORE_TAXIDS:
            raise AssertionError(f"withheld taxa leaked into kraken2_db: {sorted(k2_taxids & WITHHELD_FROM_CORE_TAXIDS)}")
        if k2_taxids != core_taxids:
            raise AssertionError(f"kraken2_db taxids {sorted(k2_taxids)} != core_db taxids {sorted(core_taxids)}")

    return {
        "core_taxids": sorted(core_taxids),
        "held_out_taxids": sorted(held_taxids),
        "kraken2_taxids": sorted(k2_taxids),
    }


def _divergent_strain_pair(
    rng: random.Random,
    length: int = 4000,
    island_len: int = 25,
    spacing: int = 390,
    gc: float = 0.50,
) -> tuple[str, str]:
    """Synthesize (sample_strain, db_reference) at ~91.5% ANI with isolated 25-bp conserved islands.

    Background regions mutate every 11th base (so even a single sequencing-error back-mutation yields at most
    21 bp < 25 bp) and 3-bp mutated flanks bound each 25-bp island (< Kraken2's 35-mer and < min_hitlen 28),
    while contig windows span multiple islands (spacing 390 bp > paired insert length 360 bp) and recover
    the species taxID.
    """
    ref_seq = rand_seq(rng, length, gc)
    chars = list(ref_seq)
    islands: set[int] = set()
    flanks: set[int] = set()
    for pos in range(180, length - island_len - 3, spacing):
        islands.update(range(pos, pos + island_len))
        for offset in (1, 2, 3):
            if pos - offset >= 0:
                flanks.add(pos - offset)
            if pos + island_len + offset - 1 < length:
                flanks.add(pos + island_len + offset - 1)
    for i in range(length):
        if i in flanks or (i not in islands and (i % 11 == 5)):
            chars[i] = rng.choice([b for b in BASES if b != chars[i]])
    return "".join(chars), ref_seq


def _build_mock_genomes(
    rng: random.Random,
    *,
    include_divergent_strains: bool = False,
    strain_seed: int = 104729,
) -> dict[str, Any]:
    """Synthesize genomes with realistic homology, held-out sisters, divergent viruses, and decoy motifs."""
    # Host and rRNA decoys carry short conserved motifs shared with in-DB microbes (92% id)
    motif_host_bact = rand_seq(rng, 250, 0.52)
    motif_rrna_bact = rand_seq(rng, 160, 0.55)

    host_seq = (
        rand_seq(rng, 12000, 0.38)
        + mutate(rng, motif_host_bact, 0.04)
        + rand_seq(rng, 12750, 0.38)
    )
    rrna_seq = rand_seq(rng, 800, 0.55) + mutate(rng, motif_rrna_bact, 0.04) + rand_seq(rng, 840, 0.55)
    plant_gene_seq = orf_genome(rng, 450)

    # In-DB bacteria
    bact_alpha = rand_seq(rng, 1600, 0.54) + motif_host_bact + rand_seq(rng, 1750, 0.54)
    bact_beta = rand_seq(rng, 3600, 0.52)
    shared_operon = rand_seq(rng, 1000, 0.56)
    sim_primus = rand_seq(rng, 1200, 0.55) + shared_operon + rand_seq(rng, 1200, 0.55)
    sim_secundus = rand_seq(rng, 1200, 0.55) + shared_operon + rand_seq(rng, 1200, 0.55)
    bac_delta = rand_seq(rng, 1600, 0.44) + motif_rrna_bact + rand_seq(rng, 1640, 0.44)

    # Held-out sisters: diverged genome with a conserved 500/400 bp island (~96% id) to DB sister
    bact_gamma_held = (
        mutate(rng, bact_beta[:1500], 0.18)
        + mutate(rng, bact_beta[1500:2000], 0.04)
        + mutate(rng, bact_beta[2000:], 0.18)
    )
    bac_epsilon_held = (
        mutate(rng, bac_delta[:1400], 0.18)
        + mutate(rng, bac_delta[1400:1800], 0.04)
        + mutate(rng, bac_delta[1800:], 0.18)
    )

    # Viral spike-ins
    vir_known_true = orf_genome(rng, 1100)            # 3.3 kb
    vir_known_core_ref = mutate(rng, vir_known_true, 0.05)  # ~95% id in core DB -> partial classification
    vir_known_panel_ref = mutate(rng, vir_known_true, 0.02) # ~98% id in RefSeq viral -> "same" bin

    vir_div_true = orf_genome(rng, 1100)              # 3.3 kb
    vir_div_panel_ref = mutate(rng, vir_div_true, 0.12)     # ~88% id in RefSeq viral -> "like" bin

    vir_cryptic_ref = orf_genome(rng, 1000)           # 3.0 kb
    vir_cryptic_true = synonymous_mutate(rng, vir_cryptic_ref, 0.95)  # nt divergent, protein kept -> protein_like
    vir_cryptic_prot = translate(vir_cryptic_ref).rstrip("*")

    vir_novel_true = orf_genome(rng, 950)             # 2.85 kb, absent from every DB -> unmatched cluster

    genomes = {
        "91001": bact_alpha,
        "91002": bact_beta,
        "91003": bact_gamma_held,
        "92001": sim_primus,
        "92002": sim_secundus,
        "93001": bac_delta,
        "93002": bac_epsilon_held,
        "71001": vir_known_true,
        "71002": vir_div_true,
        "71003": vir_cryptic_true,
        "71004": vir_novel_true,
    }
    core_db_refs = {
        "91001": bact_alpha,
        "91002": bact_beta,
        "92001": sim_primus,
        "92002": sim_secundus,
        "93001": bac_delta,
        "71001": vir_known_core_ref,
    }
    panel_refs = {
        "vir_known": vir_known_panel_ref,
        "vir_div": vir_div_panel_ref,
        "vir_cryptic_prot": vir_cryptic_prot,
        "plant_prot": translate(plant_gene_seq).rstrip("*"),
        "unrelated_viral_nt": rand_seq(rng, 4000, 0.45),
        "unrelated_viral_aa": "".join(rng.choices(AA, k=300)),
        "unrelated_plant_aa": "".join(rng.choices(AA, k=250)),
    }
    if include_divergent_strains:
        srng = random.Random(strain_seed)
        s_94001, r_94001 = _divergent_strain_pair(srng, length=4200, gc=0.52)
        s_94002, r_94002 = _divergent_strain_pair(srng, length=4200, gc=0.46)
        s_72001, r_72001 = _divergent_strain_pair(srng, length=3900, gc=0.48)
        genomes["94001"] = s_94001
        genomes["94002"] = s_94002
        genomes["72001"] = s_72001
        core_db_refs["94001"] = r_94001
        core_db_refs["94002"] = r_94002
        core_db_refs["72001"] = r_72001
        panel_refs["vir_div_strain"] = r_72001

    return {
        "genomes": genomes,
        "decoys": {
            "host": host_seq,
            "rrna": rrna_seq,
            "plant_gene": plant_gene_seq,
        },
        "core_db_refs": core_db_refs,
        "panel_refs": panel_refs,
    }


def generate_mock_dataset(
    outdir: str | Path,
    *,
    n_groups: int = 2,
    replicates: int = 2,
    depth: float = 1.0,
    read_len: int = 150,
    insert_min: int = 280,
    insert_max: int = 360,
    error_rate: float = 0.003,
    seed: int = 42,
    build_k2_db: bool = True,
    run_k2: bool = True,
    emit_cfr: bool = True,
    cfr_kmer_len: int = 25,
    threads: int = 1,
    include_divergent_strains: bool = False,
) -> dict[str, Any]:
    """Generate a full mock benchmark workspace under `outdir` and return manifest metadata."""
    rng = random.Random(seed)
    out = Path(outdir).resolve()
    for d in ("reads", "taxonomy", "db_split", "truth_genomes", "refs/rrna", "refs/viral", "refs/protein"):
        (out / d).mkdir(parents=True, exist_ok=True)

    synth = _build_mock_genomes(
        rng,
        include_divergent_strains=include_divergent_strains,
        strain_seed=seed + 104729,
    )
    genomes = synth["genomes"]
    decoys = synth["decoys"]
    core_refs = synth["core_db_refs"]
    panel_refs = synth["panel_refs"]
    active_taxa = MOCK_TAXA + (DIVERGENT_STRAIN_TAXA if include_divergent_strains else ())

    nodes_p, names_p, ktax_p = write_taxonomy_files(
        out / "taxonomy",
        include_divergent_strains=include_divergent_strains,
    )

    # Host & unclassified_meta refs/
    host_fa = out / "host.fa"
    write_fasta(host_fa, [("chr1", decoys["host"])])
    write_fasta(out / "refs/rrna/plant_rrna.fasta",
                [("RRNA1 Eukaryota;Viridiplantae;Testplant 18S", decoys["rrna"])])
    viral_ref_records = [
        ("NC_71001.1 Mockvirus known, complete genome", panel_refs["vir_known"]),
        ("NC_71002.1 Mockvirus divergent, complete genome", panel_refs["vir_div"]),
        ("NC_79999.1 Unrelated virus Z, complete genome", panel_refs["unrelated_viral_nt"]),
    ]
    if include_divergent_strains:
        viral_ref_records.append(("NC_72001.1 Divergivirus alpha, complete genome", panel_refs["vir_div_strain"]))
    write_fasta(out / "refs/viral/refseq_viral.fna", viral_ref_records)
    half = len(panel_refs["vir_cryptic_prot"]) // 2
    write_fasta(
        out / "refs/viral/refseq_viral_protein.faa",
        [
            ("YP_710031.1 replicase [Mockvirus cryptic]", panel_refs["vir_cryptic_prot"][:half]),
            ("YP_710032.1 coat protein [Mockvirus cryptic]", panel_refs["vir_cryptic_prot"][half:]),
            ("YP_799991.1 capsid [Unrelated virus Z]", panel_refs["unrelated_viral_aa"]),
        ],
    )
    write_fasta(
        out / "refs/protein/sprot_viridiplantae.faa",
        [
            ("sp|P99999|TEST_PLANT Test plant protein OS=Testplant OX=33092", panel_refs["plant_prot"]),
            ("sp|P99998|OTHER_PLANT Other protein OS=Testplant OX=33092", panel_refs["unrelated_plant_aa"]),
        ],
    )
    (out / "refs" / "REFS_VERSION.tsv").write_text(
        "name\tversion\tsource\n"
        "refseq_viral_genomic\tRefSeq release 999\tmock fixture\n"
        "refseq_viral_protein\tRefSeq release 999\tmock fixture\n"
        "sprot_viridiplantae\tfetched 2026-12-01\tmock fixture\n"
    )
    _seal_refs(out)

    # DB split FASTAs + reference-to-taxon lookup
    taxa_by_id = {t.taxon_id: t for t in active_taxa}
    core_fa = out / "db_split" / "core_db.fa"
    held_fa = out / "db_split" / "held_out.fa"
    spike_fa = out / "db_split" / "viral_spikeins.fa"
    write_fasta(
        core_fa,
        [(f"core_{tid}|kraken:taxid|{tid} {taxa_by_id[tid].name}", seq) for tid, seq in core_refs.items()],
    )
    write_fasta(
        held_fa,
        [(f"held_{t.taxon_id}|kraken:taxid|{t.taxon_id} {t.name}", genomes[t.taxon_id])
         for t in active_taxa if t.db_status == "held_out"],
    )
    write_fasta(
        spike_fa,
        [(f"spike_{t.taxon_id}|kraken:taxid|{t.taxon_id} {t.name}", genomes[t.taxon_id])
         for t in active_taxa if t.category == "virus"],
    )
    write_fasta(
        out / "truth_genomes" / "truth_microbial.fa",
        [(f"truth_{t.taxon_id} taxid={t.taxon_id} {t.name}", genomes[t.taxon_id]) for t in active_taxa],
    )
    write_fasta(
        out / "truth_genomes" / "truth_decoys.fa",
        [(f"decoy_{k}", seq) for k, seq in decoys.items()],
    )

    ref_map_rows = []
    for t in active_taxa:
        if t.ref_accession:
            ref_map_rows.append({
                "ref_accession": t.ref_accession,
                "organism": t.name,
                "taxon_id": t.taxon_id,
                "taxon_name": t.name,
                "db_status": t.db_status,
            })
            if t.db_status == "viral_protein_only":
                ref_map_rows.append({
                    "ref_accession": "YP_710032.1",
                    "organism": t.name,
                    "taxon_id": t.taxon_id,
                    "taxon_name": t.name,
                    "db_status": t.db_status,
                })
    pd.DataFrame(ref_map_rows).to_csv(out / "db_split" / "ref_taxid_map.tsv", sep="\t", index=False)

    k2_db: Path | None = None
    if build_k2_db and shutil.which("kraken2-build"):
        k2_db = build_kraken2_db(core_fa, out / "taxonomy", out / "kraken2_db", threads=threads)

    split_info = verify_db_split(core_fa, held_fa, k2_db)

    # Generate samples and truth tables
    group_names = [chr(ord("A") + i) for i in range(n_groups)]
    meta_rows = []
    truth_rows = []
    count_wide: dict[str, dict[str, int]] = defaultdict(dict)
    decoy_wide: dict[str, dict[str, int]] = defaultdict(dict)
    raw_sheet_rows = []
    # Unambiguous Phred+33 quality profile (tail drops to '<'/ASCII 60 so SPAdes never confuses Phred+33/+64)
    tail_len = min(10, max(2, read_len // 15))
    qual = ("I" * (read_len - tail_len)) + ("HGGFFEEDDC"[:tail_len] if tail_len <= 10 else "F" * tail_len)
    if len(qual) < read_len:
        qual = qual.ljust(read_len, "F")
    qual = qual[:-1] + "<"

    for g_idx, g in enumerate(group_names):
        for r_idx in range(1, replicates + 1):
            sample = f"{g}{r_idx}"
            s_depth = depth * rng.uniform(0.85, 1.15)
            parts: list[tuple[str, str, int]] = []
            sample_microbial: dict[str, int] = {}
            for t in active_taxa:
                fold = t.group_b_fold if g_idx > 0 else 1.0
                n_pairs = max(1, int(round(t.base_pairs * s_depth * fold * rng.lognormvariate(0.0, 0.12))))
                sample_microbial[t.taxon_id] = n_pairs
                count_wide[t.taxon_id][sample] = n_pairs
                parts.append((f"tax{t.taxon_id}", genomes[t.taxon_id], n_pairs))

            decoy_counts = {
                "host": max(1, int(round(450 * s_depth))),
                "rrna": max(1, int(round(140 * s_depth))),
                "plant_gene": max(1, int(round(75 * s_depth))),
            }
            for src_key, n_pairs in decoy_counts.items():
                decoy_wide[DECOY_SOURCES[src_key][0]][sample] = n_pairs
                parts.append((src_key, decoys[src_key], n_pairs))

            reads = []
            for src_tag, seq, n_pairs in parts:
                for idx, (r1_seq, r2_seq) in enumerate(
                    sample_fragments(rng, seq, n_pairs, read_len, insert_min, insert_max, error_rate)
                ):
                    reads.append((f"{sample}_{src_tag}_{idx}", r1_seq, r2_seq))
            rng.shuffle(reads)

            r1_path = out / "reads" / f"{sample}_R1.fastq.gz"
            r2_path = out / "reads" / f"{sample}_R2.fastq.gz"
            with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
                for rid, s1, s2 in reads:
                    f1.write(f"@{rid}/1\n{s1}\n+\n{qual}\n")
                    f2.write(f"@{rid}/2\n{s2}\n+\n{qual}\n")

            total_microbial = sum(sample_microbial.values())
            total_all = total_microbial + sum(decoy_counts.values())
            for t in active_taxa:
                c = sample_microbial[t.taxon_id]
                truth_rows.append({
                    "sample": sample,
                    "group": g,
                    "taxon_id": t.taxon_id,
                    "taxon_name": t.name,
                    "rank": "S",
                    "category": t.category,
                    "db_status": t.db_status,
                    "sister_taxid": t.sister_taxid,
                    "ref_accession": t.ref_accession,
                    "true_read_pairs": c,
                    "true_prop_total": round(c / total_all, 8),
                    "true_prop_microbial": round(c / total_microbial, 8),
                })

            meta_rows.append({
                "sample": sample,
                "group": g,
                "unit": f"unit_{sample}",
                "depth_factor": round(s_depth, 4),
            })
            raw_sheet_rows.append({"sample": sample, "r1": str(r1_path), "r2": str(r2_path)})

    meta_df = pd.DataFrame(meta_rows)
    truth_df = pd.DataFrame(truth_rows)
    samples_order = list(meta_df["sample"])

    meta_df.to_csv(out / "metadata.tsv", sep="\t", index=False)
    truth_df.to_csv(out / "truth.tsv", sep="\t", index=False)

    wide_rows = [{"taxon_id": t.taxon_id, **{s: count_wide[t.taxon_id][s] for s in samples_order}} for t in active_taxa]
    pd.DataFrame(wide_rows).to_csv(out / "truth_counts.tsv", sep="\t", index=False)

    dec_rows = [
        {"decoy_id": d_id, **{s: decoy_wide[d_id][s] for s in samples_order}}
        for d_id, _ in DECOY_SOURCES.values()
    ]
    pd.DataFrame(dec_rows).to_csv(out / "truth_decoys.tsv", sep="\t", index=False)
    pd.DataFrame(raw_sheet_rows).to_csv(out / "samplesheet.raw.tsv", sep="\t", index=False)

    k2_reports: dict[str, str] = {}
    if run_k2 and k2_db is not None and shutil.which("kraken2"):
        k2_dir = out / "kraken2_out"
        k2_dir.mkdir(exist_ok=True)
        k2_sheet_rows = []
        for row in raw_sheet_rows:
            s = row["sample"]
            k_out = k2_dir / f"{s}.kraken2"
            k_rep = k2_dir / f"{s}.kreport"
            run_kraken2_sample(k2_db, Path(row["r1"]), Path(row["r2"]), k_out, k_rep, threads=threads)
            k2_reports[s] = str(k_rep)
            k2_sheet_rows.append({
                "sample": s, "r1": row["r1"], "r2": row["r2"],
                "classifier_output": str(k_out), "classifier": "kraken2",
            })
        pd.DataFrame(k2_sheet_rows).to_csv(out / "samplesheet.kraken2.tsv", sep="\t", index=False)

    cfr_reports: dict[str, str] = {}
    if emit_cfr:
        cfr_dir = out / "cfr_out"
        cfr_dir.mkdir(exist_ok=True)
        matcher = KmerMatcher(core_fa, k=cfr_kmer_len)
        cfr_sheet_rows = []
        cfr_rep_rows = []
        for row in raw_sheet_rows:
            s = row["sample"]
            c_out = cfr_dir / f"{s}.cfr.tsv"
            kmer_classify_fastq_to_cfr(matcher, Path(row["r1"]), Path(row["r2"]), c_out)
            cfr_reports[s] = str(c_out)
            cfr_sheet_rows.append({
                "sample": s, "r1": row["r1"], "r2": row["r2"],
                "classifier_output": str(c_out), "classifier": "centrifuger",
            })
            cfr_rep_rows.append({"sample": s, "report": str(c_out)})
        pd.DataFrame(cfr_sheet_rows).to_csv(out / "samplesheet.cfr.tsv", sep="\t", index=False)
        pd.DataFrame(cfr_rep_rows).to_csv(out / "reports.cfr.tsv", sep="\t", index=False)

    mock_manifest = {
        "seed": seed,
        "read_len": read_len,
        "include_divergent_strains": include_divergent_strains,
        "samples": samples_order,
        "in_db_taxids": sorted(IN_DB_CORE_TAXIDS | (DIVERGENT_STRAIN_TAXIDS if include_divergent_strains else set())),
        "held_out_taxids": {
            t.taxon_id: {"name": t.name, "sister_taxid": t.sister_taxid, "sister_name": taxa_by_id[t.sister_taxid].name}
            for t in active_taxa if t.db_status == "held_out"
        },
        "viral_spikein_taxids": {
            t.taxon_id: {"name": t.name, "db_status": t.db_status, "ref_accession": t.ref_accession}
            for t in active_taxa if t.category == "virus"
        },
        "decoy_ids": [d[0] for d in DECOY_SOURCES.values()],
        "db_split_verification": split_info,
        "core_db_sha256": sha256_file(core_fa),
        "held_out_sha256": sha256_file(held_fa),
        "kraken2_db": str(k2_db) if k2_db else None,
        "kraken2_reports": k2_reports,
        "cfr_reports": cfr_reports,
        "cfr_kmer_len": cfr_kmer_len,
    }
    (out / "truth_genomes" / "mock_manifest.json").write_text(json.dumps(mock_manifest, indent=2) + "\n")
    return mock_manifest


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True, help="Output directory for generated mock dataset")
    ap.add_argument("--n-groups", type=int, default=2)
    ap.add_argument("--replicates", type=int, default=2)
    ap.add_argument("--depth", type=float, default=1.0)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--no-kraken2-db", action="store_true", help="Skip building offline Kraken2 DB")
    ap.add_argument("--no-run-kraken2", action="store_true", help="Skip running Kraken2 on mock reads")
    ap.add_argument("--no-cfr", action="store_true", help="Skip k-mer Centrifuger per-read outputs")
    ap.add_argument("--kmer-len", type=int, default=25)
    ap.add_argument("-t", "--threads", type=int, default=1)
    ap.add_argument("--include-divergent-strains", action="store_true",
                    help="Include 3 same-species divergent-strain taxa (~94%% ANI) in the mock dataset")
    args = ap.parse_args(argv)
    info = generate_mock_dataset(
        args.outdir,
        n_groups=args.n_groups,
        replicates=args.replicates,
        depth=args.depth,
        read_len=args.read_len,
        seed=args.seed,
        build_k2_db=not args.no_kraken2_db,
        run_k2=not args.no_run_kraken2,
        emit_cfr=not args.no_cfr,
        cfr_kmer_len=args.kmer_len,
        threads=args.threads,
        include_divergent_strains=args.include_divergent_strains,
    )
    print(f"Generated mock dataset in {args.outdir} ({len(info['samples'])} samples)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
