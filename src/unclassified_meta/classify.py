"""Assign each contig one category by an ordered list of evidence layers (first match wins).

Layers (each skipped when its reference is not configured):
  rrna       BLASTN (dc-megablast) to an rRNA FASTA; >= min_cover of the contig at >= min_identity
  organelle  the same against plastid / mitochondrial genomes
  host       minimap2 to each host genome, in list order; >= min_cover of the contig aligned
  virus      BLASTN (>= blastn_min_len bp) to RefSeq viral genomes [+ extra virus FASTA, + viroid FASTA],
             then DIAMOND blastx of the rest to RefSeq viral proteins; optional TBLASTX against the extra virus FASTA
  kraken2    Kraken2 on the contigs; category from the taxonomy lineage (virus, bacteria, ...)
  protein    DIAMOND blastx to Swiss-Prot Viridiplantae (+ optional host proteome)
Contigs left after all layers are 'unclassified'.
"""
from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import time
from collections import defaultdict
from pathlib import Path

from . import manifest, native
from .io_utils import make_staging_dir, open_text, read_fasta, remove_staging_dir, staged, write_fasta
from .runner import StepError, require, sh

log = logging.getLogger("unclassified_meta")

BLAST_FMT = "6 qseqid sseqid pident length qlen qstart qend evalue bitscore stitle"

PROTOZOA_TAXIDS = (
    "2698737",  # Sar
    "2611352",  # Discoba
    "554915",   # Amoebozoa
    "2611341",  # Metamonada
    "3027",     # Cryptophyceae
    "2608109",  # Haptista
    "2608240",  # CRuMs
    "554296",   # Apusozoa
    "1401294",  # Breviatea
    "38254",    # Glaucocystophyceae
)
# Kraken2 / Centrifuger lineage -> category; checked from the leaf upwards, first match wins.
KRAKEN_TAXA = [
    ("9606", "human"),
    ("10239", "virus"), ("12884", "virus"),
    ("2", "bacteria"), ("2157", "archaea"),
    ("4751", "fungi"), ("33090", "plant"), ("33208", "animal"),
    *((tid, "protozoa") for tid in PROTOZOA_TAXIDS),
    ("2759", "other_eukaryote"),
]


def merged_cover(intervals: list[tuple[int, int]]) -> int:
    """Total length covered by 1-based inclusive intervals (any orientation), overlaps merged."""
    iv = sorted((min(a, b), max(a, b)) for a, b in intervals)
    total, cur_s, cur_e = 0, None, None
    for s, e in iv:
        if cur_s is None or s > cur_e + 1:
            if cur_s is not None:
                total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_s is not None:
        total += cur_e - cur_s + 1
    return total


def detect_circular_overlap(seq: str, min_overlap: int = 20, min_unit: int = 120,
                            max_unit: int = 2000) -> tuple[int, int]:
    """Detect exact terminal direct overlap typical of assembled circular viroids / small circular RNAs.

    Searches for the longest suffix of `seq` that equals its prefix (`k >= min_overlap`), implying a closed
    circular unit length `len(seq) - k` within `[min_unit, max_unit]`. Returns `(overlap_bp, unit_len)` or
    `(0, 0)`. Homopolymer / ambiguous-N overlaps are ignored.
    """
    s = seq.strip().upper()
    n = len(s)
    min_k = max(min_overlap, n - max_unit)
    max_k = min(n - min_unit, n // 2)
    if min_k > max_k:
        return 0, 0
    for k in range(max_k, min_k - 1, -1):
        if s[:k] == s[-k:] and len(set(s[:k]) - {"N"}) >= 2:
            return k, n - k
    return 0, 0


def parse_blast(path: Path, min_identity: float = 0.0, max_evalue: float = 10.0,
                min_len: int = 0) -> dict[str, dict]:
    """Per query: best hit (by bitscore), its identity and title, and merged query cover of passing HSPs."""
    hsps = defaultdict(list)
    best: dict[str, dict] = {}
    if not Path(path).exists():
        return {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        q, s, pid, alen, qlen, qs, qe, ev, bits = f[:9]
        title = f[9] if len(f) > 9 else s
        if float(pid) < min_identity or float(ev) > max_evalue or int(alen) < min_len:
            continue
        hsps[q].append((int(qs), int(qe)))
        if q not in best or float(bits) > best[q]["bitscore"]:
            best[q] = {"hit": s, "title": title, "identity": float(pid), "bitscore": float(bits),
                       "qlen": int(qlen)}
    for q, b in best.items():
        b["cover"] = merged_cover(hsps[q]) / b["qlen"] if b["qlen"] else 0.0
    return best


UM_PAF_DATA_ERROR = 65      # exit status of um-paf for malformed input; its stderr is the ValueError message


def run_um_paf(mode: str, path: Path) -> list[str] | None:
    """Table rows of the native helper `um-paf <mode> <path>` (native/um-paf), or None when the Python code
    must read the file: the helper is not built or switched off (native.find), or it hands the file back
    (anything but plain ASCII text with plain decimal integers, or a file it cannot read), so that the values
    and the errors for such a file are Python's own. Malformed input is the ValueError the Python parser
    raises, with the same message; any other failure of the helper is an error, never a fallback."""
    exe = native.find("um-paf")
    if exe is None:
        return None
    done = subprocess.run([str(exe), mode, str(path)], capture_output=True)
    err = done.stderr.decode("utf-8", "replace")
    if done.returncode == UM_PAF_DATA_ERROR:
        raise ValueError(err.removesuffix("\n"))
    if done.returncode != 0:
        raise StepError(f"um-paf {mode} {path} failed (exit {done.returncode}): {err.strip()}")
    rows = done.stdout.decode("ascii").split("\n")
    trailer = rows[-2].split("\t") if len(rows) >= 2 and rows[-1] == "" else []
    if trailer[:2] == ["#um-paf", "defer"]:
        log.debug("um-paf %s %s: read by the Python parser (%s)", mode, path, trailer[-1])
        return None
    if trailer != ["#um-paf", "ok", str(len(rows) - 2)]:
        raise StepError(f"um-paf {mode} {path}: incomplete output (no closing line for {len(rows) - 2} rows)")
    return rows[:-2]


def parse_paf_cover(path: Path) -> dict[str, dict]:
    """minimap2 PAF -> per query merged cover fraction, best target and identity (matches / block length).

    Uses the native helper um-paf when it is built; `parse_paf_cover_python` is the reference and gives the
    same dict (same keys, order and floats: the helper returns integers, the ratios are computed here)."""
    if not Path(path).exists():
        return {}
    rows = run_um_paf("cover", path)
    if rows is None:
        return parse_paf_cover_python(path)
    best: dict[str, dict] = {}
    for row in rows:
        q, t, matches, block, qlen, covered = row.split("\t")
        matches, block, qlen = int(matches), int(block), int(qlen)
        best[q] = {"hit": t, "title": t, "matches": matches,
                   "identity": round(100 * matches / block, 2) if block else 0.0, "qlen": qlen,
                   "cover": int(covered) / qlen if qlen else 0.0}
    return best


def parse_paf_cover_python(path: Path) -> dict[str, dict]:
    """parse_paf_cover in pure Python: the reference implementation and the fallback without um-paf."""
    iv = defaultdict(list)
    best: dict[str, dict] = {}
    if not Path(path).exists():
        return {}
    for line in open(path):
        f = line.split("\t")
        if len(f) < 12:
            continue
        q, qlen, qs, qe, t = f[0], int(f[1]), int(f[2]), int(f[3]), f[5]
        matches, block = int(f[9]), int(f[10])
        iv[q].append((qs + 1, qe))
        if q not in best or matches > best[q]["matches"]:
            best[q] = {"hit": t, "title": t, "matches": matches,
                       "identity": round(100 * matches / block, 2) if block else 0.0, "qlen": qlen}
    for q, b in best.items():
        b["cover"] = merged_cover(iv[q]) / b["qlen"] if b["qlen"] else 0.0
    return best


def load_ktaxonomy(path: Path) -> tuple[dict, dict]:
    """Kraken2 ktaxonomy.tsv ('taxid | parent | rank | depth | name') -> (parent, name)."""
    parent, name = {}, {}
    for line in open(path):
        f = [x.strip() for x in line.split("|")]
        if len(f) >= 2:
            parent[f[0]] = f[1]
            name[f[0]] = f[4] if len(f) > 4 else f[0]
    return parent, name


def kraken_category(taxid: str, parent: dict) -> str:
    seen, t = 0, taxid
    while t in parent and seen < 200:
        for tid, cat in KRAKEN_TAXA:
            if t == tid:
                return cat
        if parent[t] == t:
            break
        t, seen = parent[t], seen + 1
    return "other"


def parse_blast_ox_lca(
    paths: Path | list[Path],
    *,
    parent: dict[str, str],
    merged: dict[str, str],
    min_identity: float = 0.0,
    max_evalue: float = 10.0,
    min_len: int = 0,
    min_cover: float = 0.0,
    top_fraction: float = 0.95,
    default_category: str = "other",
) -> dict[str, dict]:
    """Resolve per-contig BLAST/DIAMOND hits using top-fraction bitscore OX=<taxid> LCA.

    Near-tied hits (`bitscore >= top_fraction * best_bitscore`) across distinct kingdoms/lineages climb to their
    lowest common ancestor in `parent` (e.g. Bacteria + Fungi -> cellular organisms -> 'other'), preventing
    cross-kingdom homolog misassignment while preserving genus/family/phylum fungal or protozoan support.
    """
    from .taxa import Taxonomy

    src_paths = [paths] if isinstance(paths, Path) else list(paths)
    hsps_qs: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    best_qs: dict[str, dict[str, dict]] = defaultdict(dict)
    for p in src_paths:
        if not Path(p).exists():
            continue
        with open(p) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 9:
                    continue
                q, s, pid, alen, qlen, qs, qe, ev, bits = f[:9]
                title = f[9] if len(f) > 9 else s
                pid_f, ev_f, alen_i, qlen_i, bits_f = float(pid), float(ev), int(alen), int(qlen), float(bits)
                if pid_f < min_identity or ev_f > max_evalue or alen_i < min_len:
                    continue
                hsps_qs[(q, s)].append((int(qs), int(qe)))
                prev = best_qs[q].get(s)
                if prev is None or bits_f > prev["bitscore"]:
                    best_qs[q][s] = {
                        "hit": s,
                        "title": title,
                        "identity": pid_f,
                        "bitscore": bits_f,
                        "qlen": qlen_i,
                    }
    out: dict[str, dict] = {}
    frac = max(0.0, min(1.0, float(top_fraction)))
    tax = Taxonomy.from_parent(parent)
    for q, by_s in best_qs.items():
        passing: list[dict] = []
        for s, r in by_s.items():
            qlen = r["qlen"]
            cov = merged_cover(hsps_qs[(q, s)]) / qlen if qlen else 0.0
            if cov >= min_cover:
                passing.append({**r, "cover": cov})
        if not passing:
            continue
        best = max(passing, key=lambda r: r["bitscore"])
        cutoff = frac * best["bitscore"]
        top_tids: set[str] = set()
        for r in passing:
            if r["bitscore"] >= cutoff:
                ox = protein_ox_taxid(r["title"])
                if ox:
                    tid = merged.get(ox, ox)
                    if tid in parent:
                        top_tids.add(tid)
        known = sorted(top_tids)
        if len(known) == 1:
            resolved = known[0]
        elif len(known) > 1:
            resolved = tax.lca(known)
        else:
            raw_ox = protein_ox_taxid(best["title"])
            cand_tid = merged.get(raw_ox, raw_ox) if raw_ox else None
            resolved = cand_tid if (cand_tid and cand_tid in parent) else None
        cat = kraken_category(resolved, parent) if (resolved and resolved in parent) else default_category
        title = best["title"]
        if len(known) > 1 and resolved:
            title = f"{title} [OX_LCA={resolved};n={len(known)}]"
        out[q] = {
            "hit": best["hit"],
            "title": title,
            "identity": best["identity"],
            "bitscore": best["bitscore"],
            "qlen": best["qlen"],
            "cover": best["cover"],
            "ox_taxid": resolved or "",
            "ox_category": cat,
        }
    return out


def protein_ox_taxid(title: str) -> str | None:
    """Extract NCBI taxID from a UniProt/Swiss-Prot OX=<taxid> field, if present."""
    m = re.search(r"\bOX=(\d+)\b", title or "")
    return m.group(1) if m else None


def _load_nodes_and_merged(nodes_path: Path) -> tuple[dict[str, str], dict[str, str]]:
    from .taxa import Taxonomy
    parent = Taxonomy(nodes_path).parent
    merged: dict[str, str] = {}
    merged_path = nodes_path.with_name("merged.dmp")
    if merged_path.exists():
        with open_text(merged_path) as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 2 and parts[0] and parts[1]:
                    merged[parts[0]] = parts[1]
    return parent, merged


def _protein_taxonomy_parent(refs: dict) -> tuple[dict[str, str], dict[str, str]]:
    from .config import centrifuger_taxonomy_files, protein_taxonomy_nodes

    pt_nodes = protein_taxonomy_nodes(refs.get("protein_taxonomy"))
    if pt_nodes is not None:
        return _load_nodes_and_merged(pt_nodes)
    cfr_tax = centrifuger_taxonomy_files(refs.get("centrifuger_taxonomy"))
    if cfr_tax is not None:
        return _load_nodes_and_merged(cfr_tax[0])
    k2_tax = refs.get("kraken2_taxonomy") or (
        str(Path(refs["kraken2_db"]) / "ktaxonomy.tsv") if refs.get("kraken2_db") else None
    )
    if k2_tax and Path(k2_tax).exists():
        parent, _ = load_ktaxonomy(Path(k2_tax))
        return parent, {}
    raise ValueError("protein OX taxonomy classification requires protein_taxonomy, centrifuger_taxonomy, "
                     "or Kraken2 taxonomy")


def _sources_record(sources) -> list[dict]:
    return [{"path": str(Path(s).resolve()), "bytes": Path(s).stat().st_size, "sha256": manifest.sha256(s)}
            for s in sources]


def sidecar_matches(db_file: str | Path, sources) -> bool:
    """True when `<db>.source.json` records exactly these source files with their current content."""
    side = Path(str(db_file) + ".source.json")
    if not side.exists():
        return False
    try:
        rec = json.loads(side.read_text())
    except ValueError:
        return False
    if not isinstance(rec, dict):
        return False
    want = _sources_record(sources)
    got = rec["sources"] if "sources" in rec else [rec]                 # several sources, or one
    return [(g.get("bytes"), g.get("sha256")) for g in got] == [(w["bytes"], w["sha256"]) for w in want]


def write_sidecar(db_file: str | Path, sources) -> None:
    """Bind a database to the content of its source(s); written last, after the database is complete."""
    rec = _sources_record(sources)
    body = rec[0] if len(rec) == 1 else {"sources": rec}
    side = Path(str(db_file) + ".source.json")
    with staged(side) as tmp:
        tmp.write_text(json.dumps(body, indent=1))


def blast_db_complete(prefix: str | Path) -> bool:
    """The files of a nucleotide BLAST database: an alias (.nal) or the header, index and sequence files."""
    prefix = str(prefix)
    return Path(prefix + ".nal").exists() or all(Path(prefix + e).exists() for e in (".nhr", ".nin", ".nsq"))


def build_blast_db(fasta: str | Path, prefix: str | Path) -> Path:
    """makeblastdb into a temporary folder, move the files to `prefix`.*, then write the sidecar. An interrupted
    build leaves no sidecar, so its files are never used."""
    fasta, prefix = Path(fasta), Path(prefix)
    Path(str(prefix) + ".source.json").unlink(missing_ok=True)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    tmpdir = make_staging_dir(prefix.parent, "makeblastdb")
    sh(["makeblastdb", "-in", str(fasta), "-dbtype", "nucl", "-out", str(tmpdir / prefix.name)])
    if not blast_db_complete(tmpdir / prefix.name):
        raise StepError(f"makeblastdb wrote an incomplete database for {fasta}")
    for old in prefix.parent.glob(prefix.name + ".n*"):
        old.unlink()
    for f in tmpdir.iterdir():
        if f.name != ".owned_by_unclassified_meta":
            os.replace(f, prefix.parent / f.name)
    remove_staging_dir(tmpdir)
    write_sidecar(prefix, [fasta])
    return prefix


def dust_mask_fasta(src: Path, dst: Path) -> Path:
    """Hard-mask low-complexity nucleotide intervals to 'N' with `sdust` (or `dustmasker`) before Kraken2."""
    sdust_bin = shutil.which("sdust")
    dustmasker_bin = None if sdust_bin else shutil.which("dustmasker")
    if not sdust_bin and not dustmasker_bin:
        log.warning("neither sdust nor dustmasker found on PATH; running Kraken2 without query low-complexity masking")
        return src
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    if sdust_bin:
        proc = subprocess.run([sdust_bin, str(src)], capture_output=True, text=True)
        if proc.returncode != 0:
            raise StepError(f"sdust failed on {src} (exit {proc.returncode}): {proc.stderr.strip()}")
        for line in proc.stdout.splitlines():
            p = line.split("\t")
            if len(p) >= 3:
                intervals[p[0]].append((int(p[1]), int(p[2])))
    else:
        assert dustmasker_bin is not None
        proc = subprocess.run([dustmasker_bin, "-in", str(src), "-outfmt", "interval"], capture_output=True, text=True)
        if proc.returncode != 0:
            raise StepError(f"dustmasker failed on {src} (exit {proc.returncode}): {proc.stderr.strip()}")
        cur_id = ""
        for line in proc.stdout.splitlines():
            s = line.strip()
            if s.startswith(">"):
                cur_id = s[1:].split()[0]
            elif cur_id and " - " in s:
                a, _, b = s.partition(" - ")
                intervals[cur_id].append((int(a), int(b) + 1))
    masked_records: list[tuple[str, str]] = []
    for name, seq in read_fasta(src):
        ivs = intervals.get(name)
        if not ivs:
            masked_records.append((name, seq))
            continue
        buf = list(seq)
        n = len(buf)
        for a, b in ivs:
            lo, hi = max(0, a), min(n, b)
            if hi > lo:
                buf[lo:hi] = ["N"] * (hi - lo)
        masked_records.append((name, "".join(buf)))
    with staged(dst) as tmp:
        write_fasta(masked_records, tmp)
    return dst


def blast_db(fasta: str | Path, fallback: Path) -> Path:
    """A BLAST database built from exactly this FASTA content: the one next to the FASTA (download-refs) when its
    sidecar matches, else one in the workdir (reused only while its sidecar matches the FASTA)."""
    fasta = Path(fasta)
    if blast_db_complete(fasta) and sidecar_matches(fasta, [fasta]):
        return fasta
    fallback = Path(fallback)
    fallback.parent.mkdir(parents=True, exist_ok=True)
    if blast_db_complete(fallback) and sidecar_matches(fallback, [fasta]):
        return fallback
    return build_blast_db(fasta, fallback)


LARGE_BLAST_DB_BYTES = 2_000_000_000
LARGE_BLAST_QUERY_BYTES = 150_000_000
LARGE_BLAST_PRODUCT = 20_000_000_000_000_000
LARGE_DIAMOND_QUERY_BYTES = 200_000_000


def _blast_ref_bytes(ref: str | Path) -> int:
    p = Path(ref)
    if p.is_file():
        return p.stat().st_size
    nsq = sorted(p.parent.glob(p.name + "*.nsq")) if p.parent.exists() else []
    return sum(f.stat().st_size for f in nsq) * 4


def resolve_blast_task(configured_task: str, query: Path, ref: str | Path, default_task: str = "dc-megablast") -> str:
    """Resolve BLASTN `-task` ('megablast' on >=2 GB DB or >=150 MB contig pool in 'auto' mode; 'blastn' for viroids)."""
    if default_task == "blastn":
        return "blastn"
    mode = (configured_task or "auto").strip()
    if mode != "auto":
        return mode
    q_bytes = query.stat().st_size if Path(query).is_file() else 0
    r_bytes = _blast_ref_bytes(ref)
    if (
        r_bytes >= LARGE_BLAST_DB_BYTES
        or q_bytes >= LARGE_BLAST_QUERY_BYTES
        or (q_bytes * r_bytes) >= LARGE_BLAST_PRODUCT
    ):
        return "megablast"
    return default_task


class Classifier:
    """Runs the layers on the contigs still unassigned, so later (slower) layers see fewer contigs."""

    def __init__(self, cfg: dict, workdir: Path, threads: int):
        self.cfg, self.work, self.threads = cfg, workdir, threads
        self.work.mkdir(parents=True, exist_ok=True)
        self._searched_markers: dict[str, tuple[set[str], list[Path]]] = {}
        self.marker_cross_check_rows: list[dict] = []
        self._ox_taxonomy: tuple[dict[str, str], dict[str, str]] | None = None

    def _get_ox_taxonomy(self) -> tuple[dict[str, str], dict[str, str]]:
        if self._ox_taxonomy is None:
            self._ox_taxonomy = _protein_taxonomy_parent(self.cfg["references"])
        return self._ox_taxonomy

    def _blast(self, query: Path, ref: str, tag: str, task: str = "dc-megablast",
               program: str = "blastn", evalue: float = 1e-10, max_target_seqs: int = 5) -> Path:
        require(program, "makeblastdb")
        db = blast_db(ref, self.work / f"{tag}_db")
        out = self.work / f"{tag}.{program}.tsv"
        cmd = [program, "-query", str(query), "-db", str(db), "-evalue", str(evalue),
               "-max_target_seqs", str(int(max_target_seqs)), "-num_threads", str(self.threads), "-outfmt", BLAST_FMT,
               "-out", str(out)]
        actual_task = program
        if program == "blastn":
            actual_task = resolve_blast_task(self.cfg.get("blast_task", "auto"), Path(query), ref, default_task=task)
            if actual_task != task and self.cfg.get("blast_task", "auto") == "auto":
                log.info(
                    "blastn %s: auto-switched task %s -> %s for large input (query %.1f MB, ref %.1f MB)",
                    tag, task, actual_task,
                    Path(query).stat().st_size / 1e6 if Path(query).is_file() else 0.0,
                    _blast_ref_bytes(ref) / 1e6,
                )
            cmd[1:1] = ["-task", actual_task]
        t0 = time.monotonic()
        sh(cmd)
        log.info("finished %s (%s) in %.1fs", tag, actual_task, time.monotonic() - t0)
        return out

    def _diamond(self, query: Path, db: str | list[str], tag: str, evalue: float,
                 max_target_seqs: int = 1) -> Path:
        """DIAMOND blastx; `db` is a .dmnd, a protein FASTA, or a list of them (FASTA/.dmnd mixed is built into one)."""
        require("diamond")
        dbs = [db] if isinstance(db, str) else [d for d in db if d]
        if len(dbs) == 1 and str(dbs[0]).endswith(".dmnd"):
            dmnd = Path(dbs[0])
        else:
            # bound to its sources by a sidecar written after the database is complete; a database without a
            # matching sidecar (other sources, or an interrupted build) is rebuilt
            dmnd = self.work / f"{tag}.dmnd"
            if not (dmnd.exists() and sidecar_matches(dmnd, dbs)):
                Path(str(dmnd) + ".source.json").unlink(missing_ok=True)
                fasta = self.work / f"{tag}.faa"
                with open(fasta, "w") as fo:
                    for d in dbs:
                        if str(d).endswith(".dmnd"):
                            sh(["diamond", "getseq", "-d", str(d)], stdout=self.work / "_getseq.faa")
                            fo.write((self.work / "_getseq.faa").read_text())
                        else:
                            # open_text reads .gz; a file without a final newline must not run into the next one.
                            # Lines are copied, not parsed: DIAMOND's stitle needs the whole header.
                            with open_text(d) as fi:
                                line = ""
                                for line in fi:
                                    fo.write(line)
                                if line and not line.endswith("\n"):
                                    fo.write("\n")
                tdir = make_staging_dir(self.work, "diamond makedb")
                sh(["diamond", "makedb", "--in", str(fasta), "-d", str(tdir / tag), "-p", str(self.threads)])
                os.replace(tdir / f"{tag}.dmnd", dmnd)
                remove_staging_dir(tdir)
                write_sidecar(dmnd, dbs)
        out = self.work / f"{tag}.diamond.tsv"
        q_bytes = Path(query).stat().st_size if Path(query).is_file() else 0
        sens = [] if q_bytes >= LARGE_DIAMOND_QUERY_BYTES else ["--sensitive"]
        if not sens:
            log.info("diamond %s: using fast default mode for large contig pool (%.1f MB)", tag, q_bytes / 1e6)
        t0 = time.monotonic()
        sh(["diamond", "blastx", "-q", str(query), "-d", str(dmnd), "-p", str(self.threads),
            "-e", str(evalue), "-k", str(int(max_target_seqs)), *sens, "--quiet",
            "-f", "6", "qseqid", "sseqid", "pident", "length", "qlen", "qstart", "qend", "evalue",
            "bitscore", "stitle", "-o", str(out)])
        log.info("finished diamond %s in %.1fs", tag, time.monotonic() - t0)
        return out

    def layer(self, name: str, query: Path) -> list[tuple[str, dict]]:
        """Return [(category, hits)] for one configured layer (host can return several)."""
        refs, th = self.cfg["references"], self.cfg["thresholds"]
        if name in ("rrna", "organelle"):
            if name == "organelle":
                from .config import organelle_fastas
                ofas = organelle_fastas(refs)
                if not ofas:
                    return []
                if len(ofas) == 1:
                    ref_target = ofas[0]
                else:
                    comb = self.work / "organelle_combined.fna"
                    if not (comb.exists() and sidecar_matches(comb, ofas)):
                        Path(str(comb) + ".source.json").unlink(missing_ok=True)
                        with staged(comb) as tmp, open(tmp, "w", encoding="utf-8") as fo:
                            for src_f in ofas:
                                with open_text(src_f) as fi:
                                    line = ""
                                    for line in fi:
                                        fo.write(line)
                                    if line and not line.endswith("\n"):
                                        fo.write("\n")
                        write_sidecar(comb, ofas)
                    ref_target = str(comb)
            else:
                if not refs.get(name):
                    return []
                ref_target = refs[name]
            t = th[name]
            out = self._blast(query, ref_target, name, evalue=t["evalue"])
            hits = {q: {**b, "method": "blastn"} for q, b in parse_blast(out, t["min_identity"], t["evalue"]).items()
                    if b["cover"] >= t["min_cover"]}
            return [("rRNA" if name == "rrna" else "organelle", hits)]
        if name == "host":
            res = []
            for h in refs.get("host") or []:
                require("minimap2")
                paf = self.work / f"host_{h['name']}.paf"
                sh(["minimap2", "-x", th["host"]["preset"], "-t", str(self.threads), "--secondary=no", "-c",
                    str(h["fasta"]), str(query)], stdout=paf)
                hits = {q: {**b, "method": "minimap2"} for q, b in parse_paf_cover(paf).items()
                        if b["cover"] >= th["host"]["min_cover"]}
                res.append((f"host:{h['name']}", hits))
            return res
        if name == "virus":
            t = th["virus"]
            hits: dict[str, dict] = {}
            if refs.get("virus"):
                for q, h in parse_blast(self._blast(query, refs["virus"], "virus_genomes", evalue=t["evalue"]),
                                        max_evalue=t["evalue"], min_len=t["blastn_min_len"]).items():
                    hits[q] = {**h, "method": "blastn"}
            if refs.get("extra_virus_fasta"):
                for q, h in parse_blast(self._blast(query, refs["extra_virus_fasta"], "virus_extra",
                                                    evalue=t["evalue"]),
                                        max_evalue=t["evalue"], min_len=t["blastn_min_len"]).items():
                    if q not in hits or h["bitscore"] > hits[q]["bitscore"]:
                        hits[q] = {**h, "method": "blastn_extra"}
            if refs.get("viroid"):
                viroid_min_len = min(int(t["blastn_min_len"]), 80)
                for q, h in parse_blast(self._blast(query, refs["viroid"], "virus_viroid", task="blastn",
                                                    evalue=t["evalue"]),
                                        max_evalue=t["evalue"], min_len=viroid_min_len).items():
                    if q not in hits or h["bitscore"] > hits[q]["bitscore"]:
                        hits[q] = {**h, "method": "blastn_viroid"}
            if refs.get("virus_protein"):
                rest = self._subset(query, set(hits), "virus_blastx_query.fa")
                if rest:
                    for q, h in parse_blast(self._diamond(rest, refs["virus_protein"], "virus_protein", t["evalue"]),
                                            max_evalue=t["evalue"]).items():
                        hits.setdefault(q, {**h, "method": "diamond_blastx"})
                self._drop_cellular_homologs(hits, query)
            if refs.get("extra_virus_fasta") and t.get("tblastx_extra"):
                rest = self._subset(query, set(hits), "virus_tblastx_query.fa")
                if rest:
                    for q, h in parse_blast(self._blast(rest, refs["extra_virus_fasta"], "virus_extra",
                                                        program="tblastx", evalue=t["evalue"]),
                                            max_evalue=t["evalue"]).items():
                        hits.setdefault(q, {**h, "method": "tblastx_extra"})
            return [("virus", hits)] if (refs.get("virus") or refs.get("virus_protein")
                                         or refs.get("extra_virus_fasta") or refs.get("viroid")) else []
        if name == "centrifuger":
            return self._centrifuger(query)
        if name == "kraken2":
            db = refs.get("kraken2_db")
            if not db:
                return []
            require("kraken2")
            kt = th.get("kraken2", {})
            k2_query = (
                dust_mask_fasta(query, self.work / "kraken2_query.dust_masked.fa")
                if kt.get("dust_mask", True) else query
            )
            out = self.work / "kraken2_contigs.tsv"
            cmd = ["kraken2", "--db", str(db), "--threads", str(self.threads)]
            if kt.get("min_hit_groups") is not None:
                cmd += ["--minimum-hit-groups", str(int(kt["min_hit_groups"]))]
            if float(kt.get("confidence", 0.0) or 0.0) > 0.0:
                cmd += ["--confidence", str(float(kt["confidence"]))]
            cmd += ["--output", str(out), "--report", str(self.work / "kraken2_contigs.report"), str(k2_query)]
            sh(cmd)
            tax = refs.get("kraken2_taxonomy") or str(Path(db) / "ktaxonomy.tsv")
            parent, tname = load_ktaxonomy(Path(tax)) if Path(tax).exists() else ({}, {})
            if not parent:
                log.warning("no Kraken2 taxonomy file at %s; Kraken2 contig hits are reported as 'kraken2_hit'", tax)
            per_cat = defaultdict(dict)
            for line in open(out):
                f = line.split("\t")
                if f[0] == "C":
                    cat = kraken_category(f[2], parent) if parent else "kraken2_hit"
                    per_cat[cat][f[1]] = {"hit": f[2], "title": tname.get(f[2], f[2]), "method": "kraken2"}
            merged = {}
            for cat, hits in per_cat.items():
                for q, h in hits.items():
                    merged[q] = {**h, "kraken_category": cat}
            return [("kraken2", merged)]
        if name in ("microbial_organelle", "its", "euk_markers"):
            ref_key = "its_fasta" if name == "its" else name
            ref_path = refs.get(ref_key)
            if not ref_path:
                return []
            t = th[name]
            out = self._blast(query, ref_path, name, task="dc-megablast", evalue=t["evalue"], max_target_seqs=25)
            if name in ("its", "euk_markers"):
                qnames = {n for n, _ in read_fasta(query)}
                prev_q, prev_p = self._searched_markers.get(name, (set(), []))
                self._searched_markers[name] = (prev_q | qnames, [*prev_p, out])
            parent, merged = self._get_ox_taxonomy()
            parsed = parse_blast_ox_lca(
                out,
                parent=parent,
                merged=merged,
                min_identity=float(t.get("min_identity", 0.0)),
                max_evalue=float(t["evalue"]),
                min_len=int(t.get("min_len", 0)),
                min_cover=float(t.get("min_cover", 0.0)),
                top_fraction=float(t.get("top_fraction", 0.95)),
                default_category="other",
            )
            per_cat: dict[str, dict] = defaultdict(dict)
            method_name = f"blastn_{name}"
            for q, h in parsed.items():
                cat = h.pop("ox_category")
                if cat in ("other", "other_eukaryote"):
                    continue  # leave unresolved cross-kingdom/conserved ties for later layers
                per_cat[cat][q] = {**h, "method": method_name}
            return sorted(per_cat.items())
        if name == "protein":
            from .config import extra_protein_dbs
            dbs = [refs.get("protein"), *extra_protein_dbs(refs), refs.get("host_proteome")]
            dbs = [d for d in dbs if d]
            if not dbs:
                return []
            pt = th["protein"]
            use_ox = bool(pt.get("assign_ox_category"))
            min_cov = float(pt.get("min_cover", 0.0))
            out = self._diamond(
                query,
                dbs[0] if len(dbs) == 1 else dbs,
                "protein",
                pt["evalue"],
                max_target_seqs=25 if use_ox else 1,
            )
            if not use_ox:
                hits = {
                    q: {**h, "method": "diamond_blastx"}
                    for q, h in parse_blast(out, max_evalue=pt["evalue"]).items()
                    if h["cover"] >= min_cov
                }
                return [("protein", hits)]
            parent, merged = self._get_ox_taxonomy()
            parsed = parse_blast_ox_lca(
                out,
                parent=parent,
                merged=merged,
                max_evalue=float(pt["evalue"]),
                min_cover=min_cov,
                top_fraction=float(pt.get("top_fraction", 0.95)),
                default_category="protein",
            )
            per_cat = defaultdict(dict)
            for q, h in parsed.items():
                cat = h.pop("ox_category")
                per_cat[cat][q] = {**h, "method": "diamond_blastx"}
            return sorted(per_cat.items())
        raise ValueError(name)

    def _centrifuger(self, query: Path) -> list[tuple[str, dict]]:
        """Classify remaining contigs across one or more Centrifuger indexes, keeping highest-scoring hit(s)."""
        from .config import centrifuger_dbs, centrifuger_taxonomy_files
        from .taxa import Taxonomy, scan_names

        dbs = centrifuger_dbs(self.cfg["references"])
        if not dbs:
            return []
        tax_files = centrifuger_taxonomy_files(self.cfg["references"].get("centrifuger_taxonomy"))
        if not tax_files:
            raise ValueError("references.centrifuger_taxonomy is required when references.centrifuger_db is set")
        require("centrifuger")
        nodes_path, names_path = tax_files
        t = self.cfg["thresholds"].get("centrifuger", {})
        min_hitlen = int(t.get("min_hitlen", 60))
        min_score = int(t.get("min_score", 0))
        k = int(t.get("k", 5))
        hitk_factor = int(t.get("hitk_factor", 40))

        best: dict[str, tuple[float, int, int, set[str]]] = {}
        for idx, prefix in enumerate(dbs):
            out = self.work / f"centrifuger_{idx}_{query.stem}.tsv"
            sh(["centrifuger", "-x", str(prefix), "-k", str(k), "--hitk-factor", str(hitk_factor),
                "-t", str(self.threads), "-u", str(query)], stdout=out)
            with open(out) as fh:
                for line in fh:
                    if not line or line.startswith("readID\t"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 7:
                        continue
                    qid, seqid, tid = f[0], f[1], f[2]
                    if tid == "0" or seqid == "unclassified":
                        continue
                    score = float(f[3])
                    hitlen = int(float(f[5]))
                    qlen = int(float(f[6]))
                    if score < min_score or hitlen < min_hitlen:
                        continue
                    cur = best.get(qid)
                    if cur is None or score > cur[0]:
                        best[qid] = (score, hitlen, qlen, {tid})
                    elif score == cur[0]:
                        best[qid] = (score, max(cur[1], hitlen), max(cur[2], qlen), cur[3] | {tid})

        if not best:
            return []
        tax = Taxonomy(nodes_path)
        resolved: dict[str, str] = {}
        for qid, (_, _, _, tids) in best.items():
            known = [tid for tid in sorted(tids) if tax.path(tid)]
            if len(known) == 1:
                resolved[qid] = known[0]
            elif len(known) > 1:
                resolved[qid] = tax.lca(known) or known[0]
            else:
                resolved[qid] = sorted(tids)[0]
        tname, _ = scan_names(names_path, want_ids=set(resolved.values()))
        per_cat: dict[str, dict] = defaultdict(dict)
        for qid, (score, hitlen, qlen, _) in best.items():
            tid = resolved[qid]
            cat = kraken_category(tid, tax.parent)
            per_cat[cat][qid] = {
                "hit": tid,
                "title": tname.get(tid, tid),
                "method": "centrifuger",
                "cover": min(1.0, hitlen / qlen) if qlen > 0 else None,
            }
        return sorted(per_cat.items())

    def _drop_cellular_homologs(self, hits: dict[str, dict], query: Path) -> None:
        """Viral protein sets (giant viruses especially) carry homologs of cellular genes. A contig assigned to a
        virus only by DIAMOND keeps the label when its viral bitscore beats its best cellular-protein bitscore."""
        from .config import extra_protein_dbs
        cand = {q for q, h in hits.items() if h.get("method") == "diamond_blastx"}
        refs = self.cfg["references"]
        dbs = [d for d in (refs.get("protein"), *extra_protein_dbs(refs), refs.get("host_proteome")) if d]
        if not cand or not dbs:
            return
        sub = self.work / "virus_blastx_hits.fa"
        write_fasta([(n, s) for n, s in read_fasta(query) if n in cand], sub)
        out = self._diamond(sub, dbs[0] if len(dbs) == 1 else dbs, "virus_vs_plant",
                            self.cfg["thresholds"]["protein"]["evalue"])
        plant = parse_blast(out, max_evalue=self.cfg["thresholds"]["protein"]["evalue"])
        for q in cand:
            if q in plant and plant[q]["bitscore"] >= hits[q]["bitscore"]:
                log.info("%s: plant protein %s (bits %.0f) beats viral %s (bits %.0f); not called virus",
                         q, plant[q]["hit"], plant[q]["bitscore"], hits[q]["hit"], hits[q]["bitscore"])
                del hits[q]

    def _subset(self, fasta: Path, exclude: set[str], name: str) -> Path | None:
        recs = [(n, s) for n, s in read_fasta(fasta) if n not in exclude]
        if not recs:
            return None
        path = self.work / name
        write_fasta(recs, path)
        return path

    def _cross_check_markers(self, contigs: Path, names: list[str], out: dict[str, dict]) -> list[dict]:
        """Run independent UNITE ITS / EukDetect2 marker cross-validation across all contigs without duplicate BLASTs."""
        refs, th = self.cfg["references"], self.cfg["thresholds"]
        configured = [
            (mname, refs.get("its_fasta" if mname == "its" else "euk_markers"))
            for mname in ("its", "euk_markers")
        ]
        active = [(mname, rpath) for mname, rpath in configured if rpath]
        if not active or not names:
            return []
        parent, merged = self._get_ox_taxonomy()
        marker_hits: dict[str, dict[str, dict]] = {"its": {}, "euk_markers": {}}
        prok_or_viral = {n for n in names if out[n]["category"] in ("virus", "bacteria", "archaea")}
        for mname, rpath in active:
            already_q, tsv_paths = self._searched_markers.get(mname, (set(), []))
            rest = self._subset(contigs, already_q | prok_or_viral, f"{mname}_crosscheck_query.fa")
            all_tsvs = list(tsv_paths)
            t = th[mname]
            if rest is not None:
                extra_tsv = self._blast(
                    rest, rpath, f"{mname}_crosscheck", task="dc-megablast", evalue=t["evalue"], max_target_seqs=25
                )
                all_tsvs.append(extra_tsv)
            marker_hits[mname] = parse_blast_ox_lca(
                all_tsvs,
                parent=parent,
                merged=merged,
                min_identity=float(t.get("min_identity", 0.0)),
                max_evalue=float(t["evalue"]),
                min_len=int(t.get("min_len", 0)),
                min_cover=float(t.get("min_cover", 0.0)),
                top_fraction=float(t.get("top_fraction", 0.95)),
                default_category="other",
            )

        domain = self.cfg.get("domain", "plant")
        host_equiv = {"plant": {"plant"}, "human": {"human", "animal"}, "animal": {"animal", "human"}}.get(domain, set())
        rows: list[dict] = []
        for n in names:
            rec = out[n]
            acat = rec["category"]
            alayer = rec.get("layer", "-")
            ih = marker_hits["its"].get(n)
            eh = marker_hits["euk_markers"].get(n)
            icat = ih["ox_category"] if ih else ""
            ecat = eh["ox_category"] if eh else ""

            def _matches_assigned(mcat: str) -> bool:
                if acat == mcat:
                    return True
                if acat.startswith("host:") and mcat in host_equiv:
                    return True
                if acat == "organelle" and mcat in (host_equiv | {"plant", "animal", "human"}):
                    return True
                return False

            informative = [
                (mlabel, mcat)
                for mlabel, mcat in (("its", icat), ("euk_marker", ecat))
                if mcat and mcat not in ("other", "other_eukaryote")
            ]
            notes = [x for x in str(rec.get("reliability_note", "")).split(";") if x]
            if not informative:
                concordance = "no_marker_hit"
            elif acat in ("unclassified", "other", "other_eukaryote", "protein"):
                concordance = "marker_only"
            elif all(_matches_assigned(mcat) for _, mcat in informative):
                concordance = "concordant"
                for mlabel, _ in informative:
                    tag = f"{mlabel}_confirmed"
                    if tag not in notes:
                        notes.append(tag)
            else:
                concordance = "discordant"
                for _, mcat in informative:
                    if not _matches_assigned(mcat):
                        tag = f"marker_discordant:{mcat}"
                        if tag not in notes:
                            notes.append(tag)
            rec["reliability_note"] = ";".join(notes)
            if ih is None and eh is None:
                continue
            rows.append({
                "contig": n,
                "assigned_category": acat,
                "assigned_layer": alayer,
                "its_hit": ih["hit"] if ih else "",
                "its_taxid": ih["ox_taxid"] if ih else "",
                "its_category": icat,
                "its_identity": f"{ih['identity']:.2f}" if ih else "",
                "its_cover": f"{ih['cover']:.3f}" if ih else "",
                "euk_marker_hit": eh["hit"] if eh else "",
                "euk_marker_taxid": eh["ox_taxid"] if eh else "",
                "euk_marker_category": ecat,
                "euk_marker_identity": f"{eh['identity']:.2f}" if eh else "",
                "euk_marker_cover": f"{eh['cover']:.3f}" if eh else "",
                "concordance": concordance,
            })
        return rows

    def run(self, contigs: Path) -> dict[str, dict]:
        recs = list(read_fasta(contigs))
        names = [n for n, _ in recs]
        lengths = {n: len(s) for n, s in recs}
        circular = {n: detect_circular_overlap(s) for n, s in recs}
        assigned: dict[str, dict] = {}
        query = contigs
        from .config import centrifuger_dbs
        prio = list(self.cfg["priority"])
        if centrifuger_dbs(self.cfg["references"]) and "centrifuger" not in prio:
            log.warning("references.centrifuger_db is set but 'centrifuger' is not in priority %s; "
                        "Centrifuger will not run", prio)
        if "protein" in prio and (self.cfg.get("thresholds") or {}).get("protein", {}).get("assign_ox_category"):
            p_idx = prio.index("protein")
            nt_after = [
                nt for nt in ("centrifuger", "kraken2")
                if nt in prio and prio.index(nt) > p_idx and (
                    (nt == "centrifuger" and centrifuger_dbs(self.cfg["references"]))
                    or (nt == "kraken2" and self.cfg["references"].get("kraken2_db"))
                )
            ]
            if nt_after:
                log.warning(
                    "priority places 'protein' (--protein-ox-taxonomy) before nucleotide taxonomy layer(s) %s; "
                    "keep nucleotide classification ahead of protein homology to avoid conserved-protein leakage",
                    nt_after,
                )
        for layer in prio:
            if query is None:
                break
            for category, hits in self.layer(layer, query):
                for q, info in hits.items():
                    if q in assigned:
                        continue
                    cat = info.pop("kraken_category", None) if category == "kraken2" else None
                    assigned[q] = {"category": cat or category, "layer": layer, **info}
                log.info("layer %-9s %-22s %6d contigs", layer, category, len(hits))
            query = self._subset(contigs, set(assigned), f"remaining_after_{layer}.fa")
        out = {}
        circ_unclassified = 0
        for n in names:
            info = assigned.get(n, {"category": "unclassified", "layer": "-"})
            ov, unit = circular[n]
            length = lengths[n]
            method = info.get("method", info.get("layer", "-"))
            short = length < 1000
            protein_only = method == "diamond_blastx"
            notes = []
            if ov:
                notes.append(f"circular_overlap:{ov}bp(unit:{unit}bp)")
            if short:
                notes.append("short<1kb")
            if protein_only:
                notes.append("protein_only")
            if ov and 120 <= unit <= 600 and info.get("category") == "unclassified":
                circ_unclassified += 1
            out[n] = {"length": length, "circular_overlap_bp": ov, "circular_unit_len": unit,
                      "short_contig": short, "protein_only": protein_only,
                      "reliability_note": ";".join(notes), **info}
        self.marker_cross_check_rows = self._cross_check_markers(contigs, names, out)
        if circ_unclassified:
            log.warning("%d unclassified contig(s) show terminal circularity (120-600 nt unit; possible viroid "
                        "or circular RNA — consider --viroid FASTA)", circ_unclassified)
        return out


def write_contig_table(result: dict[str, dict], path: Path) -> None:
    cols = ["contig", "length", "category", "layer", "method", "best_hit", "best_hit_title", "identity", "cover",
            "circular_overlap_bp", "circular_unit_len", "short_contig", "protein_only", "reliability_note"]
    with open(path, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for c, r in result.items():
            ident = r.get("identity")
            cov = r.get("cover")
            ov = int(r.get("circular_overlap_bp", 0) or 0)
            unit = int(r.get("circular_unit_len", 0) or 0)
            short = r.get("short_contig", int(r["length"]) < 1000)
            prot = r.get("protein_only", r.get("method", r.get("layer", "-")) == "diamond_blastx")
            note = str(r.get("reliability_note", "")).replace("\t", " ")
            fo.write("\t".join([
                c, str(r["length"]), r["category"], r.get("layer", "-"),
                r.get("method", r.get("layer", "-")), str(r.get("hit", "")), str(r.get("title", "")).replace("\t", " "),
                f"{ident:.2f}" if isinstance(ident, float) else "", f"{cov:.3f}" if isinstance(cov, float) else "",
                str(ov), str(unit), str(bool(short)).lower(), str(bool(prot)).lower(), note,
            ]) + "\n")


MARKER_CROSS_CHECK_COLS = (
    "contig",
    "assigned_category",
    "assigned_layer",
    "its_hit",
    "its_taxid",
    "its_category",
    "its_identity",
    "its_cover",
    "euk_marker_hit",
    "euk_marker_taxid",
    "euk_marker_category",
    "euk_marker_identity",
    "euk_marker_cover",
    "concordance",
)


def write_marker_cross_check(rows: list[dict], path: Path) -> None:
    with open(path, "w") as fo:
        fo.write("\t".join(MARKER_CROSS_CHECK_COLS) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")).replace("\t", " ") for c in MARKER_CROSS_CHECK_COLS) + "\n")
