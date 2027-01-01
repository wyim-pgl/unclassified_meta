"""Regression tests for parallel per-sample extraction in pipeline.extract_all, pipeline.run, and CLI extract -t."""
from __future__ import annotations

import gzip
import json
import threading
import time
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import cli, manifest, pipeline
from unclassified_meta.config import Sample, write_samplesheet

CFR_HEADER = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


def _cfr(rid: str, taxid: int, score: int, hitlen: int, qlen: int = 150) -> str:
    seq = "unclassified" if taxid == 0 else f"seq_{taxid}"
    return f"{rid}\t{seq}\t{taxid}\t{score}\t0\t{hitlen}\t{qlen}\t1\n"


def _write_fastq(path: Path, ids: list[str], mate_suffix: str = "") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "".join(
        f"@{rid}{mate_suffix}\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n"
        for rid in ids
    )
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


def _build_diverse_samples(base: Path) -> list[Sample]:
    raw = base / "raw"
    samples: list[Sample] = []

    # 1. Paired Centrifuger with multi-hit blocks, low-score hits, high-score hits, no-hit reads
    ids1 = [f"s1_r{i}" for i in range(12)]
    r1_1 = _write_fastq(raw / "S1_R1.fastq.gz", ids1, "/1")
    r2_1 = _write_fastq(raw / "S1_R2.fastq.gz", ids1, "/2")
    cfr1 = raw / "S1.cfr.tsv"
    c1_lines = [CFR_HEADER]
    for i, rid in enumerate(ids1):
        if i < 4:
            c1_lines.append(_cfr(rid, 562, 120, 40))
            c1_lines.append(_cfr(rid, 1280, 90, 30))
        elif i < 8:
            c1_lines.append(_cfr(rid, 562, 36, 22))   # below min_score=50 / min_hitlen=25 -> low_score
        else:
            c1_lines.append(_cfr(rid, 0, 0, 0))       # no_hit
    cfr1.write_text("".join(c1_lines))
    samples.append(Sample("S1", r1_1, r2_1, cfr1, "centrifuger"))

    # 2. Single-end Centrifuger
    ids2 = [f"s2_r{i}" for i in range(10)]
    r1_2 = _write_fastq(raw / "S2.fastq.gz", ids2)
    cfr2 = raw / "S2.cfr.tsv"
    cfr2.write_text(
        CFR_HEADER
        + "".join(_cfr(rid, 562, 100, 35) for rid in ids2[:3])
        + "".join(_cfr(rid, 562, 40, 24) for rid in ids2[3:6])
        + "".join(_cfr(rid, 0, 0, 0) for rid in ids2[6:])
    )
    samples.append(Sample("S2", r1_2, None, cfr2, "centrifuger"))

    # 3. Paired Centrifuge
    ids3 = [f"s3_r{i}" for i in range(8)]
    r1_3 = _write_fastq(raw / "S3_R1.fastq.gz", ids3, "/1")
    r2_3 = _write_fastq(raw / "S3_R2.fastq.gz", ids3, "/2")
    cfr3 = raw / "S3.cf.tsv"
    cfr3.write_text(
        CFR_HEADER
        + "".join(_cfr(rid, 562, 80, 30) for rid in ids3[:5])
        + "".join(_cfr(rid, 0, 0, 0) for rid in ids3[5:])
    )
    samples.append(Sample("S3", r1_3, r2_3, cfr3, "centrifuge"))

    # 4. Single-end classifier="none" (.fastq.gz)
    r1_4 = _write_fastq(raw / "S4.fastq.gz", [f"s4_r{i}" for i in range(6)])
    samples.append(Sample("S4", r1_4, None, None, "none"))

    # 5. Single-end classifier="none" (plain .fastq)
    r1_5 = _write_fastq(raw / "S5.fastq", [f"s5_r{i}" for i in range(5)])
    samples.append(Sample("S5", r1_5, None, None, "none"))

    # 6. Paired classifier="none"
    ids6 = [f"s6_r{i}" for i in range(7)]
    r1_6 = _write_fastq(raw / "S6_R1.fastq.gz", ids6, "/1")
    r2_6 = _write_fastq(raw / "S6_R2.fastq.gz", ids6, "/2")
    samples.append(Sample("S6", r1_6, r2_6, None, "none"))

    return samples


def test_parallel_extract_all_matches_serial_and_supports_partial_resume(tmp_path):
    samples = _build_diverse_samples(tmp_path)

    out1 = tmp_path / "out_t1"
    out4 = tmp_path / "out_t4"
    df1 = pipeline.extract_all(samples, out1, min_score=50, min_hitlen=25, threads=1)
    df4 = pipeline.extract_all(samples, out4, min_score=50, min_hitlen=25, threads=4)

    pd.testing.assert_frame_equal(df1, df4)
    assert list(df4["sample"]) == [s.name for s in samples]
    assert (out1 / "tables" / "input_summary.tsv").read_bytes() == (out4 / "tables" / "input_summary.tsv").read_bytes()

    rec1 = manifest.verify(out1 / "unclassified_reads")
    rec4 = manifest.verify(out4 / "unclassified_reads")
    assert rec1["step"] == rec4["step"] == "extract"
    assert rec1["samples"] == rec4["samples"] == [s.name for s in samples]
    assert list(rec1["artifacts"].keys()) == list(rec4["artifacts"].keys())

    for s in samples:
        for p1, p4 in zip(pipeline.out_reads(out1, s), pipeline.out_reads(out4, s)):
            if p1 is None:
                assert p4 is None
            else:
                assert gzip.decompress(p1.read_bytes()) == gzip.decompress(p4.read_bytes())

    # Rerun on already-cached outputs with threads=4 should skip all samples cleanly
    called: list[str] = []
    orig = pipeline.extract_sample

    def _spy(s, outdir, min_score=0, min_hitlen=0):
        called.append(s.name)
        return orig(s, outdir, min_score, min_hitlen)

    pipeline.extract_sample = _spy
    try:
        df_cached = pipeline.extract_all(samples, out4, min_score=50, min_hitlen=25, threads=4)
        assert called == []
        pd.testing.assert_frame_equal(df1, df_cached)

        # Modify 2 samples -> only those 2 are re-extracted in parallel; output order stays S1..S6
        _write_fastq(samples[3].r1, [f"s4_new_{i}" for i in range(9)])
        _write_fastq(samples[4].r1, [f"s5_new_{i}" for i in range(4)])
        df_resumed = pipeline.extract_all(samples, out4, min_score=50, min_hitlen=25, threads=4)
        assert sorted(called) == ["S4", "S5"]
        assert list(df_resumed["sample"]) == [s.name for s in samples]
        assert int(df_resumed.loc[df_resumed["sample"] == "S4", "unclassified_reads"].iloc[0]) == 9
        assert int(df_resumed.loc[df_resumed["sample"] == "S5", "unclassified_reads"].iloc[0]) == 4
        manifest.verify(out4 / "unclassified_reads")
    finally:
        pipeline.extract_sample = orig


def test_extract_all_caps_workers_at_8_and_leaves_unsealed_on_failure(tmp_path, monkeypatch):
    raw = tmp_path / "raw"
    samples = [
        Sample(f"S{i:02d}", _write_fastq(raw / f"S{i:02d}.fastq.gz", ["r1", "r2"]))
        for i in range(12)
    ]

    orig = pipeline.extract_sample
    lock = threading.Lock()
    active = 0
    peak = 0

    def _tracked(s, outdir, min_score=0, min_hitlen=0):
        nonlocal active, peak
        with lock:
            active += 1
            peak = max(peak, active)
        try:
            time.sleep(0.03)
            return orig(s, outdir, min_score, min_hitlen)
        finally:
            with lock:
                active -= 1

    monkeypatch.setattr(pipeline, "extract_sample", _tracked)
    out = tmp_path / "out_cap"
    df = pipeline.extract_all(samples, out, threads=32)
    assert len(df) == 12
    assert 2 <= peak <= 8, f"expected parallel execution capped at 8 workers, saw peak={peak}"
    manifest.verify(out / "unclassified_reads")

    # Failure in one worker leaves unclassified_reads unsealed
    monkeypatch.undo()
    bad_r1 = _write_fastq(raw / "bad_R1.fastq.gz", ["a", "b"], "/1")
    bad_r2 = _write_fastq(raw / "bad_R2.fastq.gz", ["b", "a"], "/2")  # out-of-sync mates
    bad_samples = [*samples[:3], Sample("S_bad", bad_r1, bad_r2)]
    out_bad = tmp_path / "out_bad"
    with pytest.raises(ValueError, match="mate"):
        pipeline.extract_all(bad_samples, out_bad, threads=4)
    with pytest.raises(manifest.ManifestError):
        manifest.verify(out_bad / "unclassified_reads")

    with pytest.raises(ValueError, match="threads"):
        pipeline.extract_all(samples[:2], tmp_path / "out_t0", threads=0)


def test_cli_extract_threads_option_and_run_pipeline_forwards_threads(tmp_path, monkeypatch):
    samples = _build_diverse_samples(tmp_path)
    sheet = tmp_path / "samples.tsv"
    write_samplesheet(samples, sheet)

    out_cli_1 = tmp_path / "cli_t1"
    out_cli_3 = tmp_path / "cli_t3"
    assert cli.main([
        "extract", "--samples", str(sheet), "--min-score", "50", "--min-hitlen", "25", "-t", "1", "-o", str(out_cli_1)
    ]) == 0
    assert cli.main([
        "extract", "--samples", str(sheet), "--min-score", "50", "--min-hitlen", "25", "-t", "3", "-o", str(out_cli_3)
    ]) == 0

    assert (out_cli_1 / "tables" / "input_summary.tsv").read_bytes() == (
        out_cli_3 / "tables" / "input_summary.tsv"
    ).read_bytes()
    manifest.verify(out_cli_3 / "unclassified_reads")

    # Verify pipeline.run forwards cfg['threads'] into extract_all
    recorded_threads: list[int] = []

    class _StopAfterExtract(RuntimeError):
        pass

    def _fake_extract_all(samps, outdir, min_score=0, min_hitlen=0, threads=1):
        recorded_threads.append(threads)
        raise _StopAfterExtract("stopped after checking threads")

    monkeypatch.setattr(pipeline, "extract_all", _fake_extract_all)
    monkeypatch.setattr(pipeline, "check_references", lambda cfg: None)
    monkeypatch.setattr(pipeline, "require", lambda *tools: None)
    monkeypatch.setattr(pipeline, "verify_reference_folders", lambda refs: None)

    cfg = {
        "outdir": str(tmp_path / "run_check"),
        "threads": 6,
        "min_score": 0,
        "min_hitlen": 25,
        "subsample": None,
        "seed": 11,
        "memory_gb": 8,
        "min_contig_len": 300,
        "readback_preset": "--sensitive",
        "references": {},
        "thresholds": {},
        "priority": [],
    }
    with pytest.raises(_StopAfterExtract):
        pipeline.run(cfg, samples[:2])
    assert recorded_threads == [6]
