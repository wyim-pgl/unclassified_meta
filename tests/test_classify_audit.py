"""Regression tests for classify-audit bounded two-tier separated-block detection, ProcessPoolExecutor resilience,
and --quant-jobs concurrency capping."""
from __future__ import annotations

import gzip
import os
import signal
import subprocess
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import classify_audit, cli, manifest, native

CFR_HEADER = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


def _cfr(rid: str, taxid: int, score: int, hitlen: int, qlen: int = 150) -> str:
    seq = "unclassified" if taxid == 0 else f"seq_{taxid}"
    return f"{rid}\t{seq}\t{taxid}\t{score}\t0\t{hitlen}\t{qlen}\t1\n"


def _kill_self_worker(x: int) -> int:
    if x == 1:
        os.kill(os.getpid(), signal.SIGKILL)
    return x * 10


def test_tiny_bloom_bitset_handles_collisions_without_false_positives_and_catches_separated_blocks(tmp_path):
    """Force near-100% Bloom bitset saturation (bloom_bytes=1 -> 8 bits total, k=4) so Pass 2 exact
    verification is exercised heavily: unique contiguous blocks (including multi-hit consecutive lines and
    /1,/2 suffixes) must never trigger false positives, while any true separated duplicate must raise ValueError."""
    lines = [CFR_HEADER]
    # 60 unique reads; several have consecutive multi-hit lines (-k > 1) and mate suffixes
    for i in range(60):
        if i % 7 == 0:
            lines.append(_cfr(f"read_{i}/1", 12908, 90, 31))
            lines.append(_cfr(f"read_{i}/2", 562, 85, 28))
            lines.append(_cfr(f"@read_{i} extra", 1280, 64, 24))
        elif i % 5 == 0:
            lines.append(_cfr(f"read_{i}", 12908, 100, 34))
        elif i % 3 == 0:
            lines.append(_cfr(f"read_{i}", 562, 36, 21))
        elif i % 2 == 0:
            lines.append(_cfr(f"read_{i}", 562, 120, 42))
        else:
            lines.append(_cfr(f"read_{i}", 0, 0, 0))

    cfr_ok = tmp_path / "ok.cfr.tsv"
    cfr_ok.write_text("".join(lines))

    job_base = {
        "cohort": "c1",
        "sample": "S_ok",
        "report": cfr_ok,
        "min_hitlen": 25,
        "min_score": 0,
        "fallback_taxids": {"12908"},
        "quant_cfg": None,
    }
    res_default = classify_audit._audit_one_sample(job_base)
    res_tiny = classify_audit._audit_one_sample({**job_base, "bloom_bytes": 1})
    assert res_tiny == res_default
    assert res_tiny["row"]["total_reads"] == 60

    # Inject a true separated duplicate read after many intervening reads -> must raise exact ValueError
    cfr_dup = tmp_path / "dup.cfr.tsv"
    cfr_dup.write_text("".join(lines) + _cfr("read_7", 562, 100, 35))
    for bbytes in (1, 16, classify_audit._DEFAULT_BLOOM_BYTES):
        with pytest.raises(ValueError, match=r"read 'read_7' occurs in separated blocks"):
            classify_audit._audit_one_sample({**job_base, "report": cfr_dup, "bloom_bytes": bbytes})

    # Multiple separated duplicates [rA, rB, rX, rB, rA]: raises on the first reopened block ('rB')
    cfr_two = tmp_path / "two_dups.cfr.tsv"
    cfr_two.write_text(
        CFR_HEADER
        + _cfr("rA", 562, 100, 35)
        + _cfr("rB", 562, 100, 35)
        + _cfr("rX", 0, 0, 0)
        + _cfr("rB", 0, 0, 0)
        + _cfr("rA", 0, 0, 0)
    )
    with pytest.raises(ValueError, match=r"read 'rB' occurs in separated blocks"):
        classify_audit._audit_one_sample({**job_base, "report": cfr_two, "bloom_bytes": 1})


def test_process_pool_deterministic_order_and_no_deadlock_on_sigkill(tmp_path):
    """Multi-worker run_classify_audit preserves deterministic input order and raises immediately when a
    worker raises ValueError or is killed by SIGKILL (no multiprocessing.Pool deadlock)."""
    assert not hasattr(classify_audit, "Pool"), "classify_audit must not use multiprocessing.Pool"

    # Direct SIGKILL resilience check on the process pool helper
    with pytest.raises(BrokenProcessPool):
        classify_audit._run_pool(_kill_self_worker, [0, 1, 2, 3], max_workers=2)

    # Multi-sample, multi-cohort deterministic output equivalence (threads=1 vs threads=3)
    rows_sheet = ["cohort\tsample\treport\n"]
    for idx, (coh, sname) in enumerate([
        ("dna", "S3"), ("dna", "S1"), ("rna", "S4"), ("rna", "S2"), ("dna", "S5"), ("rna", "S6")
    ]):
        p = tmp_path / f"{coh}_{sname}.cfr.tsv"
        n_named = idx + 1
        n_low = (idx % 3) + 1
        n_uncls = 2
        p.write_text(
            CFR_HEADER
            + "".join(_cfr(f"n{j}", 562, 100, 35) for j in range(n_named))
            + "".join(_cfr(f"l{j}", 562, 36, 20) for j in range(n_low))
            + "".join(_cfr(f"u{j}", 0, 0, 0) for j in range(n_uncls))
        )
        rows_sheet.append(f"{coh}\t{sname}\t{p}\n")
    sheet = tmp_path / "reports.tsv"
    sheet.write_text("".join(rows_sheet))

    out1 = tmp_path / "audit_t1"
    out3 = tmp_path / "audit_t3"
    classify_audit.run_classify_audit(sheet, out1, min_hitlen=25, min_score=0, threads=1)
    classify_audit.run_classify_audit(sheet, out3, min_hitlen=25, min_score=0, threads=3)

    manifest.verify(out1)
    manifest.verify(out3)
    for fname in ("classification_audit_by_sample.tsv", "classification_audit_summary.tsv", "AUDIT_REPORT.md"):
        assert (out1 / fname).read_bytes() == (out3 / fname).read_bytes()

    by_sample = pd.read_csv(out3 / "classification_audit_by_sample.tsv", sep="\t")
    assert list(zip(by_sample["cohort"], by_sample["sample"])) == [
        ("dna", "S3"), ("dna", "S1"), ("rna", "S4"), ("rna", "S2"), ("dna", "S5"), ("rna", "S6")
    ]

    # Multi-worker error propagation when one sample has separated blocks
    bad_p = tmp_path / "bad.cfr.tsv"
    bad_p.write_text(CFR_HEADER + _cfr("dup1", 562, 100, 35) + _cfr("mid", 0, 0, 0) + _cfr("dup1", 0, 0, 0))
    bad_sheet = tmp_path / "bad_reports.tsv"
    bad_sheet.write_text("".join(rows_sheet) + f"dna\tS_bad\t{bad_p}\n")
    with pytest.raises(ValueError, match=r"read 'dup1' occurs in separated blocks"):
        classify_audit.run_classify_audit(bad_sheet, tmp_path / "audit_bad", threads=2)


def test_quant_jobs_caps_concurrent_centrifuger_quant_processes_via_api_and_cli(tmp_path):
    """With -t 6 --quant-jobs 2 across 6 samples, at most 2 centrifuger-quant processes run simultaneously,
    and all filtered kreports are sealed in deterministic order."""
    rows_sheet = ["cohort\tsample\treport\n"]
    for i in range(6):
        p = tmp_path / f"S{i}.cfr.tsv"
        p.write_text(CFR_HEADER + _cfr("r0", 562, 100, 35) + _cfr("r1", 0, 0, 0))
        rows_sheet.append(f"pilot\tS{i}\t{p}\n")
    sheet = tmp_path / "reports.tsv"
    sheet.write_text("".join(rows_sheet))

    active_dir = tmp_path / "active_slots"
    active_dir.mkdir()
    peak_log = tmp_path / "peaks.txt"
    fake_quant = tmp_path / "fake_quant"
    fake_quant.write_text(
        "#!/usr/bin/env python3\n"
        "import os, pathlib, time\n"
        f"active = pathlib.Path({str(active_dir)!r})\n"
        f"peak_log = pathlib.Path({str(peak_log)!r})\n"
        "slot = active / str(os.getpid())\n"
        "slot.write_text('1')\n"
        "try:\n"
        "    for _ in range(15):\n"
        "        n = len(list(active.iterdir()))\n"
        "        with open(peak_log, 'a') as fh:\n"
        "            fh.write(f'{n}\\n')\n"
        "        time.sleep(0.01)\n"
        "finally:\n"
        "    slot.unlink(missing_ok=True)\n"
        "print('50.00\\t1\\t1\\tR\\t1\\troot')\n"
    )
    fake_quant.chmod(0o755)
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
    names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")

    outdir = tmp_path / "audit_q2"
    rc = cli.main([
        "classify-audit",
        "--reports", str(sheet),
        "--min-hitlen", "25",
        "--min-score", "0",
        "--centrifuger-quant-bin", str(fake_quant),
        "--nodes", str(nodes),
        "--names", str(names),
        "-t", "6",
        "--quant-jobs", "2",
        "-o", str(outdir),
    ])
    assert rc == 0

    observed = [int(x) for x in peak_log.read_text().splitlines() if x.strip()]
    assert observed, "expected fake centrifuger-quant invocations"
    assert max(observed) <= 2, f"expected at most 2 concurrent centrifuger-quant jobs, saw {max(observed)}"

    rec = manifest.verify(
        outdir,
        required=[
            "classification_audit_by_sample.tsv",
            "classification_audit_summary.tsv",
            "AUDIT_REPORT.md",
            *(f"kreports/pilot/S{i}.minlen25_minscore0.kreport" for i in range(6)),
        ],
    )
    assert rec["samples"] == 6

    with pytest.raises(ValueError, match="quant-jobs"):
        classify_audit.run_classify_audit(sheet, tmp_path / "bad_q0", threads=2, quant_jobs=0)


def _require_um_fragments() -> Path:
    if not native.enabled():
        pytest.skip(f"native helpers are switched off ({native.ENV_SWITCH}=0)")
    exe = native.find("um-fragments")
    if exe is None:
        pytest.skip("um-fragments is not built")
    return exe


def _audit_outcome(call):
    try:
        return ("ok", call())
    except Exception as exc:  # noqa: BLE001 - compare exact exception type and message
        return ("err", type(exc), str(exc))


def test_native_centrifuge_audit_parity_outputs_and_end_to_end_files(tmp_path, monkeypatch):
    """Verify 100% identical outputs between UNCLASSIFIED_META_NATIVE=1 (confirming um-fragments centrifuge-audit
    is actually executed) and UNCLASSIFIED_META_NATIVE=0 across multi-hit fallback/named accounting, hitLength
    buckets, score filtering, mate normalisation, empty/header-only inputs, CRLF, and multi-member .gz files."""
    exe = _require_um_fragments()
    real_run = subprocess.run
    invocations: list[list[str]] = []

    def spy_run(cmd, *args, **kwargs):
        if cmd and Path(cmd[0]) == exe and len(cmd) > 1 and cmd[1] == "centrifuge-audit":
            invocations.append(list(cmd))
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(classify_audit.subprocess, "run", spy_run)

    body = (
        CFR_HEADER
        # r1: unclassified seqID (non-numeric score/hl ignored) -> no_hit
        + "r1\tunclassified\t562\tnot_parsed\t0\tnot_parsed\t150\t1\n"
        # r2: taxID 0 and blank taxID -> no_hit
        + "r2\tNC_1\t0\tnot_parsed\t0\tnot_parsed\t150\t2\n"
        + "r2\tNC_2\t   \tnot_parsed\t0\tnot_parsed\t150\t2\n"
        # r3: score 40 < 50 with hl 80 -> below_threshold, no hl bucket at passing score
        + "r3\tNC_1\t562\t40\t0\t80\t150\t1\n"
        # r4: score 50 >= 50, hl 24.9 -> below_threshold (min_hitlen=25), hl_lt25
        + "r4\tNC_1\t562\t50\t0\t24.9\t150\t1\n"
        # r5: multi-hit where fallback 12908 passes (hl=25) and named 562 fails hitlen (hl=22) -> fallback_only, hl_25_29
        + "r5\tNC_1\t 12908 \t60\t0\t25\t150\t2\n"
        + "r5\tNC_2\t562\t75\t0\t22\t150\t2\n"
        # r6: multi-hit where both fallback 12908 (hl=26) and named 562 (hl=29.9) pass -> named_classified, hl_25_29
        + "r6\tNC_1\t12908\t60\t0\t26\t150\t2\n"
        + "r6\tNC_2\t562\t60\t0\t29.9\t150\t2\n"
        # r7: paired/FASTQ-decorated read IDs in one contiguous block -> named_classified, hl_ge30
        + "@r7/1 extra\tNC_1\t12908\t10\t0\t95\t150\t2\n"
        + "r7/2\tNC_2\t9606\t5.5e1\t0\t3_0.0\t150\t2\n"
        # blank line + repeated header mid-file
        + "\n"
        + CFR_HEADER
        # r8: score passes, hl=0 -> below_threshold, hl_lt25
        + "r8\tNC_1\t2\t60\t0\t0\t150\t1\n"
        # r9: score passes, hl=-1 -> below_threshold, max_hl_at_score stays -1
        + "r9\tNC_1\t562\t60\t0\t-1\t150\t1\n"
    )

    plain = tmp_path / "sample.cfr.tsv"
    plain.write_text(body)

    crlf = tmp_path / "sample_crlf.cfr.tsv"
    crlf.write_bytes(body.replace("\n", "\r\n").encode("utf-8"))

    gz_multi = tmp_path / "sample.cfr.tsv.gz"
    split_at = body.index("r6\t")
    gz_multi.write_bytes(
        gzip.compress(body[:split_at].encode("utf-8"))
        + gzip.compress(body[split_at:].encode("utf-8"))
    )

    empty_gz = tmp_path / "empty.cfr.tsv.gz"
    empty_gz.write_bytes(gzip.compress(b""))

    header_only = tmp_path / "header.cfr.tsv"
    header_only.write_text(CFR_HEADER)

    for report_path in (plain, crlf, gz_multi, empty_gz, header_only):
        for min_score, min_hitlen in ((0, 0), (50, 25), (60, 30), (1000, 100)):
            for fb_set in (set(), {"12908"}, {"12908", "2"}):
                job = {
                    "cohort": "pilot",
                    "sample": "S1",
                    "report": report_path,
                    "min_hitlen": min_hitlen,
                    "min_score": min_score,
                    "fallback_taxids": fb_set,
                    "quant_cfg": None,
                }
                invocations.clear()
                monkeypatch.setenv(native.ENV_SWITCH, "0")
                py_res = classify_audit._audit_one_sample(job)
                assert invocations == []

                monkeypatch.setenv(native.ENV_SWITCH, "1")
                nat_res = classify_audit._audit_one_sample(job)
                assert len(invocations) == 1
                assert nat_res == py_res

    # Explicit bloom_bytes or >64-bit integer threshold must bypass the native helper and run Python directly
    invocations.clear()
    monkeypatch.setenv(native.ENV_SWITCH, "1")
    res_bloom = classify_audit._audit_one_sample({
        "cohort": "pilot",
        "sample": "S1",
        "report": plain,
        "min_hitlen": 25,
        "min_score": 50,
        "fallback_taxids": {"12908"},
        "quant_cfg": None,
        "bloom_bytes": 16,
    })
    assert invocations == []
    assert res_bloom["row"]["total_reads"] == 9
    assert res_bloom["row"]["classified_reads"] == 3
    assert res_bloom["row"]["named_classified_reads"] == 2
    assert res_bloom["row"]["fallback_only_reads"] == 1

    res_huge = classify_audit._audit_one_sample({
        "cohort": "pilot",
        "sample": "S1",
        "report": plain,
        "min_hitlen": 25,
        "min_score": 2 ** 70,
        "fallback_taxids": {"12908"},
        "quant_cfg": None,
    })
    assert invocations == []
    assert res_huge["row"]["classified_reads"] == 0

    # End-to-end run_classify_audit byte-for-byte parity across plain and .gz samples
    sheet = tmp_path / "reports.tsv"
    sheet.write_text(
        "cohort\tsample\treport\n"
        f"dna\tS_plain\t{plain}\n"
        f"dna\tS_gz\t{gz_multi}\n"
        f"rna\tS_empty\t{empty_gz}\n"
    )
    out_py = tmp_path / "out_py"
    out_nat = tmp_path / "out_nat"

    invocations.clear()
    monkeypatch.setenv(native.ENV_SWITCH, "0")
    classify_audit.run_classify_audit(
        sheet, out_py, min_hitlen=25, min_score=50, fallback_taxids=["12908"], threads=1
    )
    assert invocations == []

    monkeypatch.setenv(native.ENV_SWITCH, "1")
    classify_audit.run_classify_audit(
        sheet, out_nat, min_hitlen=25, min_score=50, fallback_taxids=["12908"], threads=1
    )
    assert len(invocations) == 3

    manifest.verify(out_py)
    manifest.verify(out_nat)
    for fname in ("classification_audit_by_sample.tsv", "classification_audit_summary.tsv", "AUDIT_REPORT.md"):
        assert (out_nat / fname).read_bytes() == (out_py / fname).read_bytes()


def test_native_centrifuge_audit_parity_errors(tmp_path, monkeypatch):
    """Verify identical exception types and error messages between native centrifuge-audit and Python fallback
    for centrifuge-audit-columns, centrifuge-blocks, float, read-id, non-UTF-8 bytes, and missing files."""
    exe = _require_um_fragments()
    real_run = subprocess.run
    invocations: list[list[str]] = []

    def spy_run(cmd, *args, **kwargs):
        if cmd and Path(cmd[0]) == exe and len(cmd) > 1 and cmd[1] == "centrifuge-audit":
            invocations.append(list(cmd))
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(classify_audit.subprocess, "run", spy_run)

    cases: list[tuple[str, bytes, type[BaseException], str]] = [
        # centrifuge-audit-columns (short lines and >80 multi-byte UTF-8 chars)
        ("cols_short.cfr", b"r1\tNC_1\t562\t100\t0\n", ValueError, "expected >= 6 columns"),
        ("cols_utf8.cfr", ("r1\t" + "é" * 120 + "\n").encode("utf-8"), ValueError, "é" * 77),
        # centrifuge-blocks (mate-normalised separated blocks and multiple reopened blocks in file order)
        (
            "blocks_mate.cfr",
            (CFR_HEADER + _cfr("r1/1", 562, 100, 35) + _cfr("r2", 0, 0, 0) + _cfr("@r1/2 extra", 562, 90, 30)).encode(),
            ValueError,
            "read 'r1' occurs in separated blocks",
        ),
        (
            "blocks_order.cfr",
            (
                CFR_HEADER
                + _cfr("rA", 562, 100, 35)
                + _cfr("rB", 562, 100, 35)
                + _cfr("rX", 0, 0, 0)
                + _cfr("rB", 0, 0, 0)
                + _cfr("rA", 0, 0, 0)
            ).encode(),
            ValueError,
            "read 'rB' occurs in separated blocks",
        ),
        # float errors (score, eager hitLength even when score < min_score, NaN, Inf, empty)
        ("float_score.cfr", b"r1\tNC_1\t562\tnope\t0\t30\n", ValueError, "could not convert string to float: 'nope'"),
        ("float_eager_hl.cfr", b"r1\tNC_1\t562\t0\t0\tbad_hl\n", ValueError, "could not convert string to float: 'bad_hl'"),
        ("float_nan.cfr", b"r1\tNC_1\t562\tnan\t0\t30\n", ValueError, "cannot convert float NaN to integer"),
        ("float_inf.cfr", b"r1\tNC_1\t562\t100\t0\t-inf\n", OverflowError, "cannot convert float infinity to integer"),
        ("float_empty.cfr", b"r1\tNC_1\t562\t100\t0\t\n", ValueError, "could not convert string to float: ''"),
        # read-id errors (@ and @@ followed by whitespace)
        ("readid_at.cfr", b"@\tNC_1\t562\t100\t0\t30\n", ValueError, "no read ID"),
        ("readid_atat.cfr", b"@@ \tNC_1\t562\t100\t0\t30\n", ValueError, "no read ID"),
        # invalid UTF-8
        ("bad_utf8.cfr", b"r1\tNC_1\t562\t100\t0\t30\nr\xff2\tNC_1\t562\t100\t0\t30\n", UnicodeDecodeError, "utf-8"),
    ]

    for fname, raw, expected_cls, expected_substr in cases:
        p = tmp_path / fname
        p.write_bytes(raw)
        job = {
            "cohort": "c1",
            "sample": "S_err",
            "report": p,
            "min_hitlen": 25,
            "min_score": 50,
            "fallback_taxids": {"12908"},
            "quant_cfg": None,
        }
        monkeypatch.setenv(native.ENV_SWITCH, "0")
        py_out = _audit_outcome(lambda: classify_audit._audit_one_sample(job))

        invocations.clear()
        monkeypatch.setenv(native.ENV_SWITCH, "1")
        nat_out = _audit_outcome(lambda: classify_audit._audit_one_sample(job))

        assert len(invocations) == 1, fname
        assert py_out[0] == nat_out[0] == "err", (fname, py_out, nat_out)
        assert py_out[1] is nat_out[1] is expected_cls, (fname, py_out, nat_out)
        assert expected_substr in py_out[2], (fname, py_out)
        if expected_cls is not UnicodeDecodeError:
            assert nat_out == py_out, fname

    # Missing file fails identically before invoking the subprocess
    missing_job = {
        "cohort": "c1",
        "sample": "S_missing",
        "report": tmp_path / "does_not_exist.cfr.tsv",
        "min_hitlen": 25,
        "min_score": 0,
        "fallback_taxids": set(),
        "quant_cfg": None,
    }
    monkeypatch.setenv(native.ENV_SWITCH, "0")
    py_missing = _audit_outcome(lambda: classify_audit._audit_one_sample(missing_job))
    invocations.clear()
    monkeypatch.setenv(native.ENV_SWITCH, "1")
    nat_missing = _audit_outcome(lambda: classify_audit._audit_one_sample(missing_job))
    assert invocations == []
    assert nat_missing == py_missing and py_missing[1] is FileNotFoundError
