"""Stage 2: Core per-read taxonomic classification with Centrifuger.

Runs `centrifuger` on each sample's clean FASTQ reads (paired `-1`/`-2` or single-end `-u`), verifies
read accounting with `extract.parse_classifier`, and writes sealed per-read reports (`reports/*.cfr.tsv`),
a ready-to-use `samplesheet.classified.tsv` (for `run`), a `reports.tsv` (for `taxa-table --per-read`),
and `classify_summary.tsv`.
"""
from __future__ import annotations

import json
import logging
from pathlib import Path

import pandas as pd

from . import manifest
from .config import Sample, read_samplesheet, validate_samples, write_samplesheet
from .extract import parse_classifier
from .io_utils import refuse_overlap, staged
from .runner import StepError, Steps, file_id, params_key, require, sh

log = logging.getLogger("unclassified_meta")


def _centrifuger_shards(prefix: Path) -> list[Path]:
    return sorted(prefix.parent.glob(f"{prefix.name}.*.cfr")) if prefix.parent.exists() else []


def classify_reads(
    samples: list[Sample],
    outdir: str | Path,
    centrifuger_db: str | Path,
    threads: int = 8,
    max_assignments: int = 5,
    hitk_factor: int = 40,
    min_score: int = 0,
    min_hitlen: int = 25,
) -> tuple[Path, Path]:
    """Run Centrifuger per-read classification on every sample.

    Returns `(samplesheet.classified.tsv, reports.tsv)`.
    """
    validate_samples(samples)
    if max_assignments < 1:
        raise ValueError("--max-assignments (-k) must be at least 1")
    if hitk_factor < 0:
        raise ValueError("--hitk-factor must be 0 or larger")
    if min_score < 0 or min_hitlen < 0:
        raise ValueError("--min-score and --min-hitlen must be 0 or larger")

    db_prefix = Path(centrifuger_db)
    shards = _centrifuger_shards(db_prefix)
    if not shards:
        raise FileNotFoundError(f"Centrifuger index shards not found for prefix: {db_prefix} (expected {db_prefix}.*.cfr)")

    outdir = Path(outdir).resolve()
    reports_dir = outdir / "reports"
    inputs = [f for s in samples for f in (s.r1, s.r2) if f] + shards
    outputs = [reports_dir / f"{s.name}.cfr.tsv" for s in samples]
    outputs += [outdir / "samplesheet.classified.tsv", outdir / "reports.tsv", outdir / "classify_summary.tsv"]
    refuse_overlap(outputs, inputs, "classify-reads")
    manifest.verify_consumed([f for s in samples for f in (s.r1, s.r2) if f], "clean reads")

    prev = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "classify-reads")
    work = outdir / "work"
    work.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)
    steps = Steps(work)
    db_id = [str(db_prefix), [file_id(s) for s in shards]]

    summary_rows = []
    out_samples = []
    report_rows = []
    keep_files = ["samplesheet.classified.tsv", "reports.tsv", "classify_summary.tsv"]

    for s in samples:
        rep = reports_dir / f"{s.name}.cfr.tsv"
        keep_files.append(f"reports/{rep.name}")
        js = work / "samples" / f"{s.name}.json"
        js.parent.mkdir(parents=True, exist_ok=True)
        key = params_key("classify_reads", s.name, file_id(s.r1), file_id(s.r2), db_id,
                         max_assignments, hitk_factor, min_score, min_hitlen)
        if not steps.done(f"classify_{s.name}", key):
            require("centrifuger")
            log.info("classify-reads (centrifuger): %s", s.name)
            steps.invalidate(f"classify_{s.name}")
            js.unlink(missing_ok=True)
            cmd = ["centrifuger", "-x", str(db_prefix), "-k", str(max_assignments),
                   "--hitk-factor", str(hitk_factor), "-t", str(threads)]
            if s.paired and s.r2:
                cmd += ["-1", str(s.r1), "-2", str(s.r2)]
            else:
                cmd += ["-u", str(s.r1)]
            with staged(rep) as tmp_rep:
                sh(cmd, stdout=tmp_rep)
                if not tmp_rep.exists() or tmp_rep.stat().st_size == 0:
                    raise StepError(f"centrifuger wrote an empty report for {s.name}: {tmp_rep}")

            _, total, classified, low, _ = parse_classifier(rep, "centrifuger", min_score, min_hitlen, ids=False)
            uncl = total - classified
            row = {
                "sample": s.name,
                "paired": s.paired,
                "total_reads": total,
                "classified_reads": classified,
                "low_score_reads": low,
                "no_hit_reads": uncl - low,
                "unclassified_reads": uncl,
                "classified_pct": round(100.0 * classified / total, 4) if total else 0.0,
                "unclassified_pct": round(100.0 * uncl / total, 4) if total else 0.0,
            }
            js.write_text(json.dumps(row))
            steps.mark(f"classify_{s.name}", key, [rep, js])

        summary_rows.append(json.loads(js.read_text()))
        out_samples.append(Sample(name=s.name, r1=s.r1, r2=s.r2,
                                  classifier_output=rep, classifier="centrifuger"))
        report_rows.append({"sample": s.name, "report": str(rep)})

    sheet = outdir / "samplesheet.classified.tsv"
    write_samplesheet(out_samples, sheet)
    rep_tsv = outdir / "reports.tsv"
    with staged(rep_tsv) as tmp:
        pd.DataFrame(report_rows).to_csv(tmp, sep="\t", index=False)
    sum_tsv = outdir / "classify_summary.tsv"
    with staged(sum_tsv) as tmp:
        pd.DataFrame(summary_rows).to_csv(tmp, sep="\t", index=False)

    manifest.remove_stale(outdir, prev, keep_files)
    manifest.seal(outdir, keep_files, {
        "step": "classify-reads",
        "centrifuger_db": str(db_prefix),
        "max_assignments": max_assignments,
        "hitk_factor": hitk_factor,
        "min_score": min_score,
        "min_hitlen": min_hitlen,
        "samples": [s.name for s in samples],
    })
    return sheet, rep_tsv


def recompute_classify_summary(
    outdir: str | Path,
    *,
    min_score: int,
    min_hitlen: int,
    threshold_calibration: dict | None = None,
) -> Path:
    """Refresh `classify_summary.tsv`, sample work records, and `MANIFEST.json` at calibrated thresholds."""
    if min_score < 0 or min_hitlen < 0:
        raise ValueError("--min-score and --min-hitlen must be 0 or larger")
    outdir = Path(outdir).resolve()
    rec = manifest.verify(
        outdir,
        required=("samplesheet.classified.tsv", "reports.tsv", "classify_summary.tsv"),
        what="classify-reads outputs",
    )
    samples = read_samplesheet(outdir / "samplesheet.classified.tsv")
    reports_dir = outdir / "reports"
    work = outdir / "work"
    steps = Steps(work) if work.is_dir() else None
    db_prefix = Path(rec["centrifuger_db"]) if rec.get("centrifuger_db") else None
    shards = _centrifuger_shards(db_prefix) if db_prefix else []
    db_id = [str(db_prefix), [file_id(s) for s in shards]] if (db_prefix and shards) else None

    prev = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "classify-reads")

    summary_rows = []
    keep_files = ["samplesheet.classified.tsv", "reports.tsv", "classify_summary.tsv"]
    for s in samples:
        rep = reports_dir / f"{s.name}.cfr.tsv"
        keep_files.append(f"reports/{rep.name}")
        _, total, classified, low, _ = parse_classifier(rep, "centrifuger", min_score, min_hitlen, ids=False)
        uncl = total - classified
        row = {
            "sample": s.name,
            "paired": s.paired,
            "total_reads": total,
            "classified_reads": classified,
            "low_score_reads": low,
            "no_hit_reads": uncl - low,
            "unclassified_reads": uncl,
            "classified_pct": round(100.0 * classified / total, 4) if total else 0.0,
            "unclassified_pct": round(100.0 * uncl / total, 4) if total else 0.0,
        }
        summary_rows.append(row)
        if work.is_dir():
            js = work / "samples" / f"{s.name}.json"
            js.parent.mkdir(parents=True, exist_ok=True)
            js.write_text(json.dumps(row))
            if (
                steps is not None
                and db_id is not None
                and "max_assignments" in rec
                and "hitk_factor" in rec
            ):
                key = params_key(
                    "classify_reads", s.name, file_id(s.r1), file_id(s.r2), db_id,
                    rec["max_assignments"], rec["hitk_factor"], min_score, min_hitlen,
                )
                steps.mark(f"classify_{s.name}", key, [rep, js])

    sum_tsv = outdir / "classify_summary.tsv"
    with staged(sum_tsv) as tmp:
        pd.DataFrame(summary_rows).to_csv(tmp, sep="\t", index=False)

    manifest.remove_stale(outdir, prev, keep_files)
    new_rec = {k: v for k, v in rec.items() if k not in ("sealed", "artifacts")}
    new_rec["min_score"] = min_score
    new_rec["min_hitlen"] = min_hitlen
    if threshold_calibration is not None:
        new_rec["threshold_calibration"] = threshold_calibration
    manifest.seal(outdir, keep_files, new_rec)
    return sum_tsv
