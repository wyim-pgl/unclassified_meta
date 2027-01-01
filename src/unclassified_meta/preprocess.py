"""Stage 1: Read QC, rRNA depletion (RNA), and host genome depletion (DNA: Bowtie2 --local; RNA: STAR).

Produces sealed clean FASTQ files, a ready-to-use `samplesheet.clean.tsv`, and per-sample read-accounting
statistics (`preprocess_summary.tsv`). External tools (`fastp`, `bowtie2`, `samtools`, `bbduk.sh`, `sortmerna`,
`STAR`) are checked lazily only when the corresponding step runs.
"""
from __future__ import annotations

import gzip
import json
import logging
import os
import shlex
import shutil
from pathlib import Path

import pandas as pd

from . import manifest
from .config import Sample, validate_samples, write_samplesheet
from .io_utils import count_fastq, refuse_overlap, staged
from .runner import StepError, Steps, file_id, params_key, require, sh

log = logging.getLogger("unclassified_meta")


def _q(x) -> str:
    return shlex.quote(str(x))


def _is_gzip(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def _gzip_file(src: Path, dst: Path) -> None:
    """Compress `src` (or copy if already gzipped) atomically to `dst`."""
    with staged(dst) as tmp:
        if _is_gzip(src):
            shutil.copyfile(src, tmp)
        else:
            with open(src, "rb") as fi, gzip.open(tmp, "wb", compresslevel=1) as fo:
                shutil.copyfileobj(fi, fo, length=1024 * 1024)


def _clean_read_paths(outdir: Path, s: Sample) -> tuple[Path, Path | None]:
    d = outdir / "clean_reads"
    if s.paired:
        return d / f"{s.name}_clean_R1.fastq.gz", d / f"{s.name}_clean_R2.fastq.gz"
    return d / f"{s.name}_clean.fastq.gz", None


def _is_bowtie2_index(prefix: Path) -> bool:
    return any(prefix.parent.glob(f"{prefix.name}.1.bt2*")) if prefix.parent.exists() else False


def _is_star_index(path: Path) -> bool:
    return path.is_dir() and (path / "SA").exists() and (path / "Genome").exists()


def _resolve_bowtie2_index(
    host_ref: Path, work: Path, steps: Steps, threads: int, *, subdir: str = "host_bt2_index", prefix_name: str = "host"
) -> tuple[Path, list]:
    """Return (index_prefix, identity_token). Builds a Bowtie2 index under work/ if `host_ref` is a FASTA."""
    if _is_bowtie2_index(host_ref):
        shards = sorted(host_ref.parent.glob(f"{host_ref.name}.*.bt2*"))
        return host_ref, [f"{prefix_name}_bt2_index", str(host_ref), [file_id(s) for s in shards]]
    if not host_ref.is_file():
        raise FileNotFoundError(f"{prefix_name} Bowtie2 index or FASTA not found: {host_ref}")
    idx_dir = work / subdir
    idx_dir.mkdir(parents=True, exist_ok=True)
    prefix = idx_dir / prefix_name
    step_name = f"bowtie2_build_{prefix_name}"
    key = params_key(step_name, file_id(host_ref))
    if not steps.done(step_name, key):
        require("bowtie2-build")
        steps.invalidate(step_name)
        for old in idx_dir.glob(f"{prefix_name}.*"):
            old.unlink(missing_ok=True)
        log.info("building Bowtie2 %s index from %s", prefix_name, host_ref)
        sh(["bowtie2-build", "--threads", str(threads), str(host_ref), str(prefix)])
        shards = sorted(idx_dir.glob(f"{prefix_name}.*.bt2*"))
        if not shards:
            raise StepError(f"bowtie2-build produced no index files in {idx_dir}")
        steps.mark(step_name, key, shards)
    return prefix, [f"{prefix_name}_bt2_fasta", file_id(host_ref)]


def _resolve_star_index(host_ref: Path, work: Path, steps: Steps, threads: int) -> tuple[Path, list]:
    """Return (star_genome_dir, identity_token). Builds a STAR index under work/ if `host_ref` is a FASTA."""
    if _is_star_index(host_ref):
        return host_ref, ["star_index", str(host_ref), file_id(host_ref / "Genome"), file_id(host_ref / "SA")]
    if not host_ref.is_file():
        raise FileNotFoundError(f"host STAR genomeDir or FASTA not found: {host_ref}")
    idx_dir = work / "host_star_index"
    key = params_key("star_build", file_id(host_ref))
    if not steps.done("star_build", key):
        require("STAR")
        steps.invalidate("star_build")
        if idx_dir.exists():
            shutil.rmtree(idx_dir)
        idx_dir.mkdir(parents=True, exist_ok=True)
        log.info("building STAR host index from %s", host_ref)
        sh(["STAR", "--runThreadN", str(threads), "--runMode", "genomeGenerate",
            "--genomeDir", str(idx_dir), "--genomeFastaFiles", str(host_ref)])
        if not _is_star_index(idx_dir):
            raise StepError(f"STAR genomeGenerate did not create SA/Genome in {idx_dir}")
        steps.mark("star_build", key, [idx_dir / "Genome", idx_dir / "SA"])
    return idx_dir, ["star_fasta", file_id(host_ref)]


def _run_fastp(
    s: Sample,
    r1: Path,
    r2: Path | None,
    swork: Path,
    threads: int,
    extra_args: str = "",
    *,
    low_complexity_filter: bool = True,
    complexity_threshold: int = 30,
    trim_poly_g: bool = True,
) -> tuple[Path, Path | None, int]:
    require("fastp")
    o1 = swork / f"{s.name}_fastp_R1.fastq.gz"
    o2 = (swork / f"{s.name}_fastp_R2.fastq.gz") if r2 else None
    jpath = swork / f"{s.name}.fastp.json"
    cmd = ["fastp", "-i", str(r1), "-o", str(o1),
           "-j", str(jpath),
           "-h", str(swork / f"{s.name}.fastp.html"),
           "-w", str(threads)]
    if r2 and o2:
        cmd += ["-I", str(r2), "-O", str(o2)]
    if trim_poly_g:
        cmd.append("-g")
    if low_complexity_filter:
        cmd += ["-y", "-Y", str(int(complexity_threshold))]
    if extra_args:
        cmd += shlex.split(extra_args)
    sh(cmd)
    low_comp_n = 0
    if jpath.exists():
        try:
            jrec = json.loads(jpath.read_text())
            low_comp_n = int((jrec.get("filtering_result") or {}).get("low_complexity_reads", 0) or 0)
        except (OSError, ValueError, TypeError):
            low_comp_n = 0
    return o1, o2, low_comp_n


def _run_bbduk(s: Sample, r1: Path, r2: Path | None, rrna: Path, swork: Path, threads: int,
               extra_args: str = "") -> tuple[Path, Path | None]:
    require("bbduk.sh")
    o1 = swork / f"{s.name}_bbduk_R1.fastq.gz"
    o2 = (swork / f"{s.name}_bbduk_R2.fastq.gz") if r2 else None
    cmd = ["bbduk.sh", f"in1={r1}" if r2 else f"in={r1}", f"out1={o1}" if r2 else f"out={o1}",
           f"ref={rrna}", "k=31", f"threads={threads}"]
    if r2 and o2:
        cmd += [f"in2={r2}", f"out2={o2}"]
    if extra_args:
        cmd += shlex.split(extra_args)
    sh(cmd)
    return o1, o2


def _find_sortmerna_other(prefix: Path, paired: bool) -> tuple[Path, Path | None]:
    exts = (".fq.gz", ".fastq.gz", ".fq", ".fastq")
    if paired:
        for suf1, suf2 in (("_fwd", "_rev"), ("_1", "_2")):
            for ext in exts:
                p1 = Path(f"{prefix}{suf1}{ext}")
                p2 = Path(f"{prefix}{suf2}{ext}")
                if p1.exists() and p2.exists():
                    return p1, p2
        raise StepError(f"sortmerna did not write paired --other files matching {prefix}_fwd/_rev")
    for ext in exts:
        p1 = Path(f"{prefix}{ext}")
        if p1.exists():
            return p1, None
    raise StepError(f"sortmerna did not write --other file matching {prefix}.*")


def _run_sortmerna(s: Sample, r1: Path, r2: Path | None, rrna: Path, swork: Path,
                   threads: int) -> tuple[Path, Path | None]:
    require("sortmerna")
    smr_dir = swork / "sortmerna_work"
    if smr_dir.exists():
        shutil.rmtree(smr_dir)
    smr_dir.mkdir(parents=True, exist_ok=True)
    other_prefix = swork / f"{s.name}_smr_other"
    aligned_prefix = swork / f"{s.name}_smr_aligned"
    cmd = ["sortmerna", "--ref", str(rrna), "--reads", str(r1),
           "--workdir", str(smr_dir), "--fastx",
           "--aligned", str(aligned_prefix), "--other", str(other_prefix),
           "--threads", str(threads)]
    if r2:
        cmd += ["--reads", str(r2), "--paired_in", "--out2"]
    sh(cmd)
    return _find_sortmerna_other(other_prefix, bool(r2))


def _part_fastq_path(out: Path) -> Path:
    """Return a sibling staging path that keeps `.gz` so samtools fastq writes compressed output."""
    if out.name.endswith(".gz"):
        return out.with_name(f".{out.name[:-3]}.part.gz")
    return out.with_name(f".{out.name}.part")


def _run_bowtie2_deplete(s: Sample, r1: Path, r2: Path | None, idx_prefix: Path, out1: Path, out2: Path | None,
                         threads: int, mode: str = "--local") -> None:
    require("bowtie2", "samtools")
    out1.parent.mkdir(parents=True, exist_ok=True)
    t1 = _part_fastq_path(out1)
    t2 = _part_fastq_path(out2) if out2 else None
    try:
        if r2 and out2 and t2:
            cmd = (
                f"bowtie2 {mode} -p {threads} -x {_q(idx_prefix)} -1 {_q(r1)} -2 {_q(r2)} "
                f"| samtools view -b -f 12 -F 256 - "
                f"| samtools sort -n -@ {threads} - "
                f"| samtools fastq -1 {_q(t1)} -2 {_q(t2)} -0 /dev/null -s /dev/null -n -"
            )
            sh(cmd)
            os.replace(t1, out1)
            os.replace(t2, out2)
        else:
            cmd = (
                f"bowtie2 {mode} -p {threads} -x {_q(idx_prefix)} -U {_q(r1)} "
                f"| samtools view -b -f 4 -F 256 - "
                f"| samtools fastq -0 {_q(t1)} -"
            )
            sh(cmd)
            os.replace(t1, out1)
    except BaseException:
        t1.unlink(missing_ok=True)
        if t2:
            t2.unlink(missing_ok=True)
        raise


def _run_star_deplete(s: Sample, r1: Path, r2: Path | None, star_dir: Path, out1: Path, out2: Path | None,
                      swork: Path, threads: int, extra_args: str = "") -> None:
    require("STAR")
    prefix = swork / f"{s.name}_star_"
    cmd = ["STAR", "--genomeDir", str(star_dir), "--runThreadN", str(threads),
           "--outFileNamePrefix", str(prefix),
           "--outReadsUnmapped", "Fastx", "--outSAMtype", "None",
           "--readFilesIn", str(r1)]
    if r2:
        cmd.append(str(r2))
    if _is_gzip(r1):
        cmd += ["--readFilesCommand", "zcat"]
    if extra_args:
        cmd += shlex.split(extra_args)
    sh(cmd)
    m1 = Path(f"{prefix}Unmapped.out.mate1")
    if not m1.exists():
        raise StepError(f"STAR did not produce {m1}")
    _gzip_file(m1, out1)
    if r2 and out2:
        m2 = Path(f"{prefix}Unmapped.out.mate2")
        if not m2.exists():
            raise StepError(f"STAR did not produce {m2}")
        _gzip_file(m2, out2)


def preprocess_samples(
    samples: list[Sample],
    outdir: str | Path,
    mode: str,
    host_index: str | Path | None = None,
    rrna: str | Path | None = None,
    domain: str = "plant",
    threads: int = 8,
    skip_fastp: bool = False,
    skip_bbduk: bool = False,
    skip_sortmerna: bool = False,
    bowtie2_mode: str = "--local",
    fastp_args: str = "",
    bbduk_args: str = "",
    star_args: str = "",
    keep_work: bool = False,
    organelle_index: str | Path | None = None,
    low_complexity_filter: bool = True,
    complexity_threshold: int = 30,
    trim_poly_g: bool = True,
    organelle_species: str | list[str] | None = None,
    refs_dir: str | Path | None = None,
) -> Path:
    """Run Stage 1 QC + rRNA depletion (RNA) + host & species-organelle depletion, returning `samplesheet.clean.tsv`.

    For `domain="environment"`, `host_index` may be omitted to run QC (and optional rRNA filtering) without
    host genome depletion.
    """
    from .config import DOMAINS
    if mode not in ("dna", "rna"):
        raise ValueError(f"preprocess mode must be 'dna' or 'rna', got {mode!r}")
    if domain not in DOMAINS:
        raise ValueError(f"preprocess domain must be one of {DOMAINS}, got {domain!r}")
    if not (1 <= int(complexity_threshold) <= 100):
        raise ValueError(f"complexity_threshold must lie in 1..100, got {complexity_threshold!r}")
    if not host_index and domain != "environment":
        raise ValueError("--host-index (host FASTA or Bowtie2/STAR index) is required for preprocess "
                         "(use --domain environment for host-free samples)")
    validate_samples(samples)
    outdir = Path(outdir).resolve()
    host_path = Path(host_index) if host_index else None
    org_path = Path(organelle_index) if organelle_index else None
    from . import refs as refs_mod
    sp_keys = refs_mod.parse_organelle_species(organelle_species)
    sp_paths: list[Path] = []
    if sp_keys:
        if not refs_dir:
            raise ValueError("--organelle-species requires --refs (download-refs folder containing organelle/models/)")
        manifest.verify(Path(refs_dir) / "organelle", what="organelle references")
        sp_paths = refs_mod.model_organelle_paths(refs_dir, sp_keys)
    rrna_path = Path(rrna) if rrna else None
    if rrna_path is not None and not rrna_path.is_file():
        raise FileNotFoundError(f"rRNA FASTA not found: {rrna_path}")

    ref_inputs = [p for p in (host_path, org_path, rrna_path, *sp_paths) if p is not None and p.exists()]
    if ref_inputs:
        manifest.verify_consumed(ref_inputs, "preprocess reference inputs")
    inputs = [f for s in samples for f in (s.r1, s.r2) if f] + ref_inputs
    outputs = [o for s in samples for o in _clean_read_paths(outdir, s) if o is not None]
    outputs += [outdir / "samplesheet.clean.tsv", outdir / "preprocess_summary.tsv"]
    refuse_overlap(outputs, inputs, "preprocess")
    manifest.verify_consumed([f for s in samples for f in (s.r1, s.r2) if f], "input reads")

    prev = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "preprocess")
    work = outdir / "work"
    work.mkdir(parents=True, exist_ok=True)
    steps = Steps(work)

    if host_path is None:
        idx, host_id = None, ["no_host"]
    elif mode == "dna":
        idx, host_id = _resolve_bowtie2_index(host_path, work, steps, threads)
    else:
        idx, host_id = _resolve_star_index(host_path, work, steps, threads)

    if org_path is None and not sp_paths:
        org_idx, org_id = None, None
    elif org_path is not None and not sp_paths:
        org_idx, org_id = _resolve_bowtie2_index(
            org_path, work, steps, threads, subdir="organelle_bt2_index", prefix_name="organelle"
        )
    elif org_path is None and len(sp_paths) == 1:
        org_path = sp_paths[0]
        org_idx, org_id = _resolve_bowtie2_index(
            org_path, work, steps, threads, subdir="organelle_bt2_index", prefix_name="organelle"
        )
    else:
        sources: list[Path] = []
        if org_path is not None:
            if _is_bowtie2_index(org_path) and not org_path.is_file():
                raise ValueError("cannot combine a prebuilt Bowtie2 --organelle-index prefix with --organelle-species; "
                                 "pass an organelle FASTA or use --organelle-species alone")
            sources.append(org_path)
        for p in sp_paths:
            if p not in sources:
                sources.append(p)
        comb_fa = work / "organelle_species_combined.fna"
        src_tok = [file_id(p) for p in sources]
        comb_key = params_key("organelle_combine", src_tok)
        if not steps.done("organelle_combine", comb_key):
            steps.invalidate("organelle_combine")
            with staged(comb_fa) as tmp, open(tmp, "w", encoding="utf-8") as fo:
                for p in sources:
                    txt = p.read_text(encoding="utf-8", errors="replace")
                    fo.write(txt)
                    if txt and not txt.endswith("\n"):
                        fo.write("\n")
            steps.mark("organelle_combine", comb_key, [comb_fa])
        org_idx, _ = _resolve_bowtie2_index(
            comb_fa, work, steps, threads, subdir="organelle_bt2_index", prefix_name="organelle"
        )
        org_id = ["organelle_multi", src_tok]

    rrna_id = file_id(rrna_path) if rrna_path else None
    summary_rows = []
    clean_samples = []
    keep_files = ["samplesheet.clean.tsv", "preprocess_summary.tsv"]

    for s in samples:
        out1, out2 = _clean_read_paths(outdir, s)
        keep_files.append(f"clean_reads/{out1.name}")
        if out2:
            keep_files.append(f"clean_reads/{out2.name}")
        js = work / "samples" / f"{s.name}.json"
        js.parent.mkdir(parents=True, exist_ok=True)
        key = params_key(
            "preprocess", mode, s.name, file_id(s.r1), file_id(s.r2), host_id, org_id, rrna_id,
            skip_fastp, skip_bbduk, skip_sortmerna, bowtie2_mode, fastp_args, bbduk_args, star_args,
            bool(low_complexity_filter), int(complexity_threshold), bool(trim_poly_g),
        )
        if not steps.done(f"preprocess_{s.name}", key):
            log.info("preprocess (%s): %s", mode, s.name)
            steps.invalidate(f"preprocess_{s.name}")
            js.unlink(missing_ok=True)
            swork = work / "tmp" / s.name
            if swork.exists():
                shutil.rmtree(swork)
            swork.mkdir(parents=True, exist_ok=True)

            raw_n = count_fastq(s.r1)
            cur1, cur2 = s.r1, s.r2
            low_comp_n = 0
            if not skip_fastp:
                cur1, cur2, low_comp_n = _run_fastp(
                    s, cur1, cur2, swork, threads, fastp_args,
                    low_complexity_filter=bool(low_complexity_filter),
                    complexity_threshold=int(complexity_threshold),
                    trim_poly_g=bool(trim_poly_g),
                )
                after_fastp = count_fastq(cur1)
            else:
                after_fastp = raw_n

            after_rrna = after_fastp
            if mode == "rna" and rrna_path is not None:
                if not skip_bbduk:
                    cur1, cur2 = _run_bbduk(s, cur1, cur2, rrna_path, swork, threads, bbduk_args)
                if not skip_sortmerna:
                    cur1, cur2 = _run_sortmerna(s, cur1, cur2, rrna_path, swork, threads)
                after_rrna = count_fastq(cur1)

            host_out1 = (swork / f"{s.name}_after_host_R1.fastq.gz") if org_idx is not None else out1
            host_out2 = ((swork / f"{s.name}_after_host_R2.fastq.gz") if org_idx is not None else out2) if out2 else None

            if idx is None:
                _gzip_file(cur1, host_out1)
                if cur2 and host_out2:
                    _gzip_file(cur2, host_out2)
            elif mode == "dna":
                _run_bowtie2_deplete(s, cur1, cur2, idx, host_out1, host_out2, threads, bowtie2_mode)
            else:
                _run_star_deplete(s, cur1, cur2, idx, host_out1, host_out2, swork, threads, star_args)

            if org_idx is not None:
                after_host = count_fastq(host_out1)
                _run_bowtie2_deplete(s, host_out1, host_out2, org_idx, out1, out2, threads, bowtie2_mode)
                clean_n = count_fastq(out1)
            else:
                clean_n = count_fastq(out1)
                after_host = clean_n

            row = {
                "sample": s.name,
                "mode": mode,
                "paired": s.paired,
                "raw_reads": raw_n,
                "low_complexity_reads": low_comp_n,
                "after_fastp": after_fastp,
                "after_rrna": after_rrna,
                "after_host": after_host,
                "clean_reads": clean_n,
                "clean_pct": round(100.0 * clean_n / raw_n, 4) if raw_n else 0.0,
            }
            js.write_text(json.dumps(row))
            outs = [out1, *([out2] if out2 else []), js]
            steps.mark(f"preprocess_{s.name}", key, outs)
            if not keep_work and swork.exists():
                shutil.rmtree(swork)

        summary_rows.append(json.loads(js.read_text()))
        clean_samples.append(Sample(name=s.name, r1=out1, r2=out2, classifier_output=None, classifier="none"))

    sheet = outdir / "samplesheet.clean.tsv"
    write_samplesheet(clean_samples, sheet)
    summary_tsv = outdir / "preprocess_summary.tsv"
    with staged(summary_tsv) as tmp:
        pd.DataFrame(summary_rows).to_csv(tmp, sep="\t", index=False)

    manifest.remove_stale(outdir, prev, keep_files)
    manifest.seal(outdir, keep_files, {
        "step": "preprocess",
        "mode": mode,
        "domain": domain,
        "samples": [s.name for s in samples],
        "host_index": str(host_path) if host_path else None,
        "organelle_index": str(org_path) if org_path else None,
        "organelle_species": sp_keys,
        "rrna": str(rrna_path) if rrna_path else None,
        "low_complexity_filter": bool(low_complexity_filter),
        "complexity_threshold": int(complexity_threshold),
        "trim_poly_g": bool(trim_poly_g),
    })
    return sheet
