"""De novo assembly of the pooled unclassified reads, with a peak-memory estimate before the run."""
from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
from pathlib import Path

from .io_utils import read_fasta, write_fasta
from .runner import StepError, require

log = logging.getLogger("unclassified_meta")

# Rough, deliberately conservative peak resident memory: BASE_GB + PER_MILLION_GB * (million read pairs or single
# reads in the pool). Measured with /usr/bin/time -v on cactus RNA-seq reads without a genome alignment
# (16 threads, 2026-11-17): rnaSPAdes 5.3 / 5.6 / 6.2 / 10.8 / 10.8 GB and MEGAHIT 0.29 / 0.32 / 0.36 / 0.48 /
# 0.56 GB for 0.25 / 0.5 / 1 / 2 / 4 million pairs. Peak memory follows the number of distinct k-mers, so
# diverse metagenomes need more than these virus-dominated reads; the per-million terms leave room for that.
# metaSPAdes was not measured; its values follow the SPAdes manual's guidance that it needs more than rnaSPAdes.
# rnaviralSPAdes ran sequentially alongside rnaSPAdes matches its peak order (~59.2 GB vs 58.6 GB on Eli OSD RNA).
MEMORY_MODEL = {
    "rnaspades": {"base_gb": 5.0, "per_million_gb": 3.0},
    "rnaviralspades": {"base_gb": 5.0, "per_million_gb": 3.0},
    "rnaspades+rnaviralspades": {"base_gb": 5.0, "per_million_gb": 3.0},
    "metaspades": {"base_gb": 8.0, "per_million_gb": 5.0},
    "megahit": {"base_gb": 0.5, "per_million_gb": 0.5},
}

SPADES_MODES = {
    "rnaspades": ("--rna", "transcripts.fasta", True),
    "rnaviralspades": ("--rnaviral", "contigs.fasta", True),
    "metaspades": ("--meta", "contigs.fasta", False),
}


def choose_assembler(cfg: dict) -> str:
    a = cfg["assembler"]
    if a == "auto":
        return "rnaspades" if cfg["mode"] == "rna" else "megahit"
    if a not in MEMORY_MODEL:
        raise ValueError(
            f"assembler must be auto, rnaspades, rnaviralspades, rnaspades+rnaviralspades, metaspades or megahit, not {a!r}"
        )
    return a


def estimate_memory_gb(assembler: str, n_reads: int) -> float:
    m = MEMORY_MODEL[assembler]
    return round(m["base_gb"] + m["per_million_gb"] * n_reads / 1e6, 1)


def available_memory_gb() -> float | None:
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1024 / 1024
    except OSError:
        pass
    return None


def memory_warning(assembler: str, n_reads: int, memory_gb: float) -> str | None:
    """Return a warning text when the estimate exceeds the configured or available memory."""
    est = estimate_memory_gb(assembler, n_reads)
    avail = available_memory_gb()
    limit = min(memory_gb, avail) if avail else memory_gb
    if est <= limit:
        return None
    per_m = MEMORY_MODEL[assembler]["per_million_gb"]
    fit = max(int((limit - MEMORY_MODEL[assembler]["base_gb"]) / per_m * 1e6), 0)
    return (f"WARNING: {assembler} on {n_reads:,} pooled reads is estimated to need about {est} GB, "
            f"more than the {limit:.0f} GB available/configured (--memory). Lower the input with "
            f"--subsample (about {fit:,} reads in total fit; divide by the number of samples), "
            f"or raise --memory on a larger machine.")


def timed(cmd: list[str]) -> list[str]:
    """Prefix /usr/bin/time -v when present so the log records peak memory."""
    return (["/usr/bin/time", "-v"] + cmd) if os.path.exists("/usr/bin/time") else cmd


def run_timed(cmd: list[str], logfile: Path) -> dict:
    """Run `cmd`, keep its stdout/stderr in `logfile`, and return {'max_rss_gb', 'wall'} when measurable."""
    log.info("RUN %s", " ".join(cmd))
    with open(logfile, "w") as fo:
        proc = subprocess.run(timed(cmd), stdout=fo, stderr=subprocess.STDOUT, text=True)
    text = logfile.read_text(errors="replace")
    if proc.returncode != 0:
        tail = "\n".join(text.strip().splitlines()[-25:])
        raise StepError(f"assembly failed (exit {proc.returncode}); see {logfile}\n{tail}")
    out = {}
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
    if m:
        out["max_rss_gb"] = round(int(m.group(1)) / 1024 / 1024, 3)
    m = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", text)
    if m:
        out["wall"] = m.group(1)
    return out


def _parse_wall_seconds(text: str | None) -> float | None:
    if not text:
        return None
    parts = text.strip().split(":")
    try:
        vals = [float(p) for p in parts]
    except ValueError:
        return None
    if len(vals) == 2:
        return vals[0] * 60 + vals[1]
    if len(vals) == 3:
        return vals[0] * 3600 + vals[1] * 60 + vals[2]
    return None


def _combine_resources(runs: list[dict]) -> dict:
    """Merge peak memory (max) and wall time (sum) across sequential sub-assemblies."""
    out: dict = {}
    rss = [r["max_rss_gb"] for r in runs if "max_rss_gb" in r]
    if rss:
        out["max_rss_gb"] = max(rss)
    walls = [r.get("wall") for r in runs if r.get("wall")]
    if walls:
        secs = [_parse_wall_seconds(w) for w in walls]
        if all(s is not None for s in secs):
            total = int(round(sum(s for s in secs if s is not None)))
            h, rem = divmod(total, 3600)
            m, s = divmod(rem, 60)
            out["wall"] = f"{h}:{m:02d}:{s:02d}"
        else:
            out["wall"] = "+".join(walls)
    return out


def _run_spades(mode_name: str, pool: dict, target: Path, logfile: Path, threads: int,
                memory_gb: float) -> tuple[Path, dict]:
    flag, out_name, allow_single = SPADES_MODES[mode_name]
    require("spades.py")
    if target.exists():
        shutil.rmtree(target)
    cmd = ["spades.py", flag, "-t", str(threads), "-m", str(max(int(memory_gb), 1)), "-o", str(target)]
    if pool.get("r1"):
        cmd += ["-1", str(pool["r1"]), "-2", str(pool["r2"])]
    if pool.get("s"):
        if not allow_single:
            raise StepError("metaSPAdes accepts one paired-end library only; use megahit for single-end reads")
        cmd += ["-s", str(pool["s"])]
    res = run_timed(cmd, logfile)
    fasta = target / out_name
    if not fasta.exists():
        raise StepError(f"{mode_name} finished but {fasta} is missing; see {logfile}")
    return fasta, res


def _merge_fastas_no_cdhit(sources: list[tuple[str, Path]], dst: Path) -> Path:
    """Concatenate assemblies without CD-HIT, prefixing headers with `<assembler>:` to keep IDs unique."""
    def _records():
        for tag, src in sources:
            for name, seq in read_fasta(src):
                yield f"{tag}:{name}", seq

    part = dst.with_name(dst.name + ".part")
    write_fasta(_records(), part)
    os.replace(part, dst)
    return dst


def assemble(assembler: str, pool: dict, outdir: Path, threads: int, memory_gb: float) -> tuple[Path, dict]:
    """pool = {'r1': path|None, 'r2': path|None, 's': path|None}. Returns (contig FASTA, resource dict)."""
    outdir.mkdir(parents=True, exist_ok=True)
    if assembler == "rnaspades+rnaviralspades":
        rna_fa, rna_res = _run_spades("rnaspades", pool, outdir / "spades_rna",
                                      outdir / "rnaspades.log", threads, memory_gb)
        viral_fa, viral_res = _run_spades("rnaviralspades", pool, outdir / "spades_rnaviral",
                                          outdir / "rnaviralspades.log", threads, memory_gb)
        merged = _merge_fastas_no_cdhit([("rnaspades", rna_fa), ("rnaviralspades", viral_fa)],
                                        outdir / "merged_rna.fasta")
        return merged, _combine_resources([rna_res, viral_res])
    if assembler in SPADES_MODES:
        return _run_spades(assembler, pool, outdir / "spades", outdir / f"{assembler}.log",
                           threads, memory_gb)
    require("megahit")
    logfile = outdir / f"{assembler}.log"
    target = outdir / "megahit"
    if target.exists():
        shutil.rmtree(target)
    cmd = ["megahit", "-t", str(threads), "-m", str(int(memory_gb * 1e9)), "-o", str(target)]
    if pool.get("r1"):
        cmd += ["-1", str(pool["r1"]), "-2", str(pool["r2"])]
    if pool.get("s"):
        cmd += ["-r", str(pool["s"])]
    res = run_timed(cmd, logfile)
    fasta = target / "final.contigs.fa"
    if not fasta.exists():
        raise StepError(f"{assembler} finished but {fasta} is missing; see {logfile}")
    return fasta, res


def filter_and_rename(src: Path, dst: Path, map_tsv: Path, min_len: int) -> int:
    """Keep contigs >= min_len, rename to contig_000001 ... and write the old-to-new name map."""
    kept = []
    for name, seq in read_fasta(src):
        if len(seq) >= min_len:
            kept.append((name, seq))
    kept.sort(key=lambda x: -len(x[1]))
    with open(map_tsv, "w") as fo:
        fo.write("contig\tassembler_name\tlength\n")
        recs = []
        for i, (name, seq) in enumerate(kept, 1):
            new = f"contig_{i:06d}"
            fo.write(f"{new}\t{name}\t{len(seq)}\n")
            recs.append((new, seq))
    return write_fasta(recs, dst)
