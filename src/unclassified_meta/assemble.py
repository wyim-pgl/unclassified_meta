"""De novo assembly of the pooled unclassified reads, with a peak-memory estimate before the run."""
from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
from pathlib import Path

from .io_utils import read_fasta, staged, write_fasta
from .runner import StepError, require

log = logging.getLogger("unclassified_meta")

# Rough, deliberately conservative peak resident memory: BASE_GB + PER_MILLION_GB * (million read pairs or single
# reads in the pool). Measured with /usr/bin/time -v on cactus RNA-seq reads without a genome alignment
# (16 threads, 2026-11-17): rnaSPAdes 5.3 / 5.6 / 6.2 / 10.8 / 10.8 GB and MEGAHIT 0.29 / 0.32 / 0.36 / 0.48 /
# 0.56 GB for 0.25 / 0.5 / 1 / 2 / 4 million pairs. Peak memory follows the number of distinct k-mers, so
# diverse metagenomes need more than these virus-dominated reads; the per-million terms leave room for that.
# metaSPAdes was not measured; its values follow the SPAdes manual's guidance that it needs more than rnaSPAdes.
# rnaviralSPAdes ran sequentially alongside rnaSPAdes matches its peak order (~59.2 GB vs 58.6 GB on plant metatranscriptomic RNA).
MEMORY_MODEL = {
    "rnaspades": {"base_gb": 5.0, "per_million_gb": 3.0},
    "rnaviralspades": {"base_gb": 5.0, "per_million_gb": 3.0},
    "rnaspades+rnaviralspades": {"base_gb": 5.0, "per_million_gb": 3.0},
    "metaspades": {"base_gb": 8.0, "per_million_gb": 5.0},
    "penguin": {"base_gb": 1.0, "per_million_gb": 0.6},
    "megahit": {"base_gb": 0.5, "per_million_gb": 0.5},
}

SPADES_MODES = {
    "rnaspades": ("--rna", "transcripts.fasta", True),
    "rnaviralspades": ("--rnaviral", "contigs.fasta", True),
    "metaspades": ("--meta", "contigs.fasta", False),
}

MEGAHIT_PRESETS = ("meta-large", "meta-sensitive")


def normalize_megahit_k_list(value: str | list | tuple | None) -> str | None:
    """Validate and canonicalise a MEGAHIT --k-list (odd integers in 15..255, strictly increasing, step <= 28)."""
    if value is None:
        return None
    if isinstance(value, (list, tuple)):
        parts = [str(x).strip() for x in value if str(x).strip()]
    else:
        s = str(value).strip()
        if not s:
            return None
        parts = [p.strip() for p in s.split(",")]
    if not parts or any(not p for p in parts):
        raise ValueError("megahit_k_list must be a non-empty comma-separated list of odd integers")
    ks: list[int] = []
    for p in parts:
        try:
            k = int(p)
        except ValueError:
            raise ValueError(f"megahit_k_list contains a non-integer k-mer size: {p!r}") from None
        if str(k) != p.lstrip("+"):
            raise ValueError(f"megahit_k_list contains a non-integer k-mer size: {p!r}")
        if k < 15 or k > 255 or k % 2 == 0:
            raise ValueError(f"megahit_k_list values must be odd integers in 15..255, got {k}")
        if ks:
            if k <= ks[-1]:
                raise ValueError(f"megahit_k_list must be strictly increasing, got {ks[-1]} then {k}")
            if k - ks[-1] > 28:
                raise ValueError(f"megahit_k_list increment between {ks[-1]} and {k} is {k - ks[-1]} (> 28 max)")
        ks.append(k)
    return ",".join(str(k) for k in ks)


def validate_megahit_options(
    *,
    k_list: str | list | tuple | None = None,
    min_count: int | None = None,
    preset: str | None = None,
) -> dict:
    """Validate optional MEGAHIT tuning parameters and return only explicitly set entries."""
    out: dict = {}
    if preset is not None and str(preset).strip() != "":
        pr = str(preset).strip()
        if pr not in MEGAHIT_PRESETS:
            raise ValueError(f"megahit_preset must be one of {MEGAHIT_PRESETS}, got {preset!r}")
        out["preset"] = pr
    norm_k = normalize_megahit_k_list(k_list)
    if norm_k is not None:
        if "preset" in out:
            raise ValueError("megahit_preset and megahit_k_list are mutually exclusive")
        out["k_list"] = norm_k
    if min_count is not None:
        if isinstance(min_count, int) and not isinstance(min_count, bool):
            mc = min_count
        elif isinstance(min_count, str):
            s = min_count.strip()
            if not re.fullmatch(r"\+?[0-9]+", s):
                raise ValueError(f"megahit_min_count must be an integer >= 1, got {min_count!r}")
            mc = int(s)
        else:
            raise ValueError(f"megahit_min_count must be an integer >= 1, got {min_count!r}")
        if mc < 1:
            raise ValueError(f"megahit_min_count must be an integer >= 1, got {min_count!r}")
        if "preset" in out:
            raise ValueError(
                "megahit_preset and megahit_min_count are mutually exclusive (MEGAHIT presets override --min-count)"
            )
        out["min_count"] = mc
    return out


def megahit_options(cfg: dict) -> dict:
    """Extract validated MEGAHIT options from a pipeline config dict."""
    return validate_megahit_options(
        k_list=cfg.get("megahit_k_list"),
        min_count=cfg.get("megahit_min_count"),
        preset=cfg.get("megahit_preset"),
    )


DEFAULT_LARGE_POOL_READS = 50_000_000


def choose_assembler(cfg: dict, n_reads: int | None = None) -> str:
    a = cfg["assembler"]
    if a == "auto":
        if cfg["mode"] == "rna":
            return "rnaspades"
        raw_limit = cfg.get("large_pool_reads", DEFAULT_LARGE_POOL_READS)
        limit = DEFAULT_LARGE_POOL_READS if raw_limit is None else int(raw_limit)
        if n_reads is not None and limit > 0 and n_reads > limit:
            return "megahit"
        return "penguin"
    if a not in MEMORY_MODEL:
        raise ValueError(
            "assembler must be auto, penguin, rnaspades, rnaviralspades, rnaspades+rnaviralspades, "
            f"metaspades or megahit, not {a!r}"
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

    with staged(dst) as part:
        write_fasta(_records(), part)
    return dst


def _run_penguin(pool: dict, target: Path, logfile: Path, threads: int, memory_gb: float,
                 min_contig_len: int) -> tuple[Path, dict]:
    require("penguin")
    if target.exists():
        shutil.rmtree(target)
    target.mkdir(parents=True, exist_ok=True)
    fasta = target / "contigs.fasta"
    tmpdir = target / "tmp"
    prep: Path | None = None
    combined: Path | None = None
    sub_logs: list[Path] = []
    runs: list[dict] = []
    split_gb = max(int(memory_gb * 0.8), 1)
    try:
        if pool.get("r1") and pool.get("s"):
            # Preserve paired-end mate merging (`penguin mergereads`, identical to PenguiN's PAIRED END MODE)
            # before combining with single-end reads for one joint `guided_nuclassemble` pass.
            prep = target / "mixed_prep"
            prep.mkdir(parents=True, exist_ok=True)
            combined = target / "mixed_pool.fasta"
            prep_steps = [
                ("mergereads", ["penguin", "mergereads", str(pool["r1"]), str(pool["r2"]),
                                str(prep / "pe"), "--threads", str(threads)]),
                ("createdb", ["penguin", "createdb", str(pool["s"]), str(prep / "se"),
                              "--write-lookup", "0", "--shuffle", "0"]),
                ("concatdbs", ["penguin", "concatdbs", str(prep / "pe"), str(prep / "se"),
                               str(prep / "all"), "--threads", "1"]),
                ("concatdbs_h", ["penguin", "concatdbs", str(prep / "pe_h"), str(prep / "se_h"),
                                 str(prep / "all_h"), "--threads", "1"]),
                ("convert2fasta", ["penguin", "convert2fasta", str(prep / "all"), str(combined)]),
            ]
            for tag, step_cmd in prep_steps:
                sub_log = target / f".penguin_{tag}.log"
                sub_logs.append(sub_log)
                runs.append(run_timed(step_cmd, sub_log))
            shutil.rmtree(prep, ignore_errors=True)
            inputs = [str(combined)]
        elif pool.get("r1"):
            inputs = [str(pool["r1"]), str(pool["r2"])]
        elif pool.get("s"):
            inputs = [str(pool["s"])]
        else:
            raise StepError("no pooled reads given to penguin")
        cmd = [
            "penguin", "guided_nuclassemble", *inputs, str(fasta), str(tmpdir),
            "--min-contig-len", str(max(int(min_contig_len), 1)),
            "--threads", str(threads),
            "--split-memory-limit", f"{split_gb}G",
            "--remove-tmp-files", "1",
        ]
        asm_log = target / ".penguin_assemble.log" if sub_logs else logfile
        if sub_logs:
            sub_logs.append(asm_log)
        runs.append(run_timed(cmd, asm_log))
        if sub_logs:
            with open(logfile, "w") as fo:
                for sl in sub_logs:
                    if sl.is_file():
                        fo.write(sl.read_text(errors="replace"))
        res = _combine_resources(runs) if len(runs) > 1 else runs[0]
    finally:
        for sl in sub_logs:
            sl.unlink(missing_ok=True)
        if combined is not None:
            combined.unlink(missing_ok=True)
        if prep is not None:
            shutil.rmtree(prep, ignore_errors=True)
        shutil.rmtree(tmpdir, ignore_errors=True)
    if not fasta.exists():
        raise StepError(f"penguin finished but {fasta} is missing; see {logfile}")
    return fasta, res


def assemble(assembler: str, pool: dict, outdir: Path, threads: int, memory_gb: float,
             megahit_opts: dict | None = None, min_contig_len: int = 200) -> tuple[Path, dict]:
    """pool = {'r1': path|None, 'r2': path|None, 's': path|None}. Returns (contig FASTA, resource dict)."""
    opts = validate_megahit_options(**(megahit_opts or {}))
    if opts and assembler != "megahit":
        raise ValueError(f"MEGAHIT options ({', '.join(sorted(opts))}) require the megahit assembler, not {assembler!r}")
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
    if assembler == "penguin":
        return _run_penguin(pool, outdir / "penguin", outdir / "penguin.log", threads, memory_gb, min_contig_len)
    require("megahit")
    logfile = outdir / f"{assembler}.log"
    target = outdir / "megahit"
    if target.exists():
        shutil.rmtree(target)
    cmd = ["megahit", "-t", str(threads), "-m", str(int(memory_gb * 1e9)), "-o", str(target)]
    if "preset" in opts:
        cmd += ["--presets", opts["preset"]]
    if "k_list" in opts:
        cmd += ["--k-list", opts["k_list"]]
    if "min_count" in opts:
        cmd += ["--min-count", str(opts["min_count"])]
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
