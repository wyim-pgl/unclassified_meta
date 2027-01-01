"""Tests for 10-shard chance-hit control calibration enhancements and thresholded classify-audit."""
from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import cli, control, manifest
from unclassified_meta.config import Sample

CFR_HEADER = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


def _cfr(rid: str, taxid: int, score: int, hitlen: int, qlen: int = 150) -> str:
    seq = "unclassified" if taxid == 0 else f"seq_{taxid}"
    return f"{rid}\t{seq}\t{taxid}\t{score}\t0\t{hitlen}\t{qlen}\t1\n"


def _write_fq_gz(path: Path, ids: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for rid in ids:
            fh.write(f"@{rid}\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n")
    return path


def test_control_reads_and_control_summary_seal_manifests_and_accept_separate_real_reports(tmp_path):
    r1 = _write_fq_gz(tmp_path / "reads" / "S1_R1.fastq.gz", ["r1/1", "r2/1"])
    r2 = _write_fq_gz(tmp_path / "reads" / "S1_R2.fastq.gz", ["r1/2", "r2/2"])

    ctrl_dir = tmp_path / "ctrl_out"
    control.make_controls([Sample("S1", r1, r2)], ctrl_dir, n_reads=None)
    rec = manifest.verify(ctrl_dir / "control_reads")
    assert "S1_ctrl_R1.fastq.gz" in rec["artifacts"]
    assert "../control_samples.tsv" in rec["artifacts"]

    # Separate control .cfr.tsv (100 reads: 20 at hl=20, 4 at hl=26, 1 at hl=32, 75 nohit)
    ctrl_cfr = tmp_path / "ctrl_merged.cfr.tsv"
    c_lines = [CFR_HEADER]
    for i in range(100):
        if i < 20:
            c_lines.append(_cfr(f"CTRL_c{i}", 562, 36, 20))
        elif i < 24:
            c_lines.append(_cfr(f"CTRL_c{i}", 562, 49, 26))
        elif i == 24:
            c_lines.append(_cfr(f"CTRL_c{i}", 1280, 100, 32))
        else:
            c_lines.append(_cfr(f"CTRL_c{i}", 0, 0, 0))
    ctrl_cfr.write_text("".join(c_lines))

    # Two separate real .cfr.tsv files that share read IDs r0..r9 across samples (allowed across separate files!)
    real1 = tmp_path / "real_S1.cfr.tsv"
    real2 = tmp_path / "real_S2.cfr.tsv"
    for rp in (real1, real2):
        r_lines = [CFR_HEADER]
        for i in range(10):
            if i < 5:
                r_lines.append(_cfr(f"r{i}", 562, 120, 45))   # >= 30
            elif i < 7:
                r_lines.append(_cfr(f"r{i}", 562, 49, 26))    # 25..29
            elif i < 9:
                r_lines.append(_cfr(f"r{i}", 562, 25, 20))    # < 25
            else:
                r_lines.append(_cfr(f"r{i}", 0, 0, 0))        # no hit
        rp.write_text("".join(r_lines))
    real_sheet = tmp_path / "real_reports.tsv"
    real_sheet.write_text(f"sample\treport\nS1\t{real1}\nS2\t{real2}\n")

    # Default --target-fdr-pct 1.0 rejects hl=27 because 1.0% / 50.0% = 2.0% empirical FDR upper bound > 1.0%
    sum_dir_strict = tmp_path / "ctrl_summary_fdr1"
    assert cli.main([
        "control-summary", str(ctrl_cfr),
        "--real-reports", str(real_sheet),
        "--min-hitlen-grid", "0,25,27,30",
        "--min-score-grid", "0",
        "--target-pct", "1.0",
        "-o", str(sum_dir_strict),
    ]) == 0
    df_strict = pd.read_csv(sum_dir_strict / "control_summary.tsv", sep="\t").set_index(["min_hitlen", "min_score"])
    assert df_strict.loc[(27, 0), "empirical_fdr_upper_pct"] == 2.0
    assert not bool(df_strict.loc[(27, 0), "meets_target"])

    sum_dir = tmp_path / "ctrl_summary"
    rc = cli.main([
        "control-summary", str(ctrl_cfr),
        "--real-reports", str(real_sheet),
        "--min-hitlen-grid", "0,25,27,30",
        "--min-score-grid", "0",
        "--target-pct", "1.0",
        "--target-fdr-pct", "2.0",
        "-o", str(sum_dir),
    ])
    assert rc == 0
    srec = manifest.verify(sum_dir, required=["control_summary.tsv", "control_summary.png", "control_summary.pdf"])
    assert srec["step"] == "control-summary"
    assert srec["target_fdr_pct"] == 2.0

    df = pd.read_csv(sum_dir / "control_summary.tsv", sep="\t").set_index(["min_hitlen", "min_score"])
    # At hl=0: 25% control chance hits, 90% real unfiltered hits
    assert df.loc[(0, 0), "control_classified_pct"] == 25.0
    assert df.loc[(0, 0), "real_classified_pct"] == 90.0
    # At hl=25: 5% control chance hits (> 1% target -> meets_target False), 70% real hits
    assert df.loc[(25, 0), "control_classified_pct"] == 5.0
    assert not bool(df.loc[(25, 0), "meets_target"])
    assert df.loc[(25, 0), "real_classified_pct"] == 70.0
    # At hl=27: only the 32-bp hit remains -> 1.0% control chance hit, 50% real hits (FDR upper 2.0% <= 2.0%)
    assert df.loc[(27, 0), "control_classified_pct"] == 1.0
    assert df.loc[(27, 0), "empirical_fdr_upper_pct"] == 2.0
    assert bool(df.loc[(27, 0), "meets_target"])
    assert bool(df.loc[(27, 0), "recommended"])
    assert df.loc[(27, 0), "real_classified_pct"] == 50.0


def test_classify_audit_threshold_accounting_control_linkage_and_filtered_kreport(tmp_path):
    # Prepare sealed control_summary directory recommending min_hitlen=27, min_score=0 (5% chance at 25, 1% at 27)
    ctrl_cfr = tmp_path / "ctrl.cfr.tsv"
    c_lines = [CFR_HEADER]
    for i in range(100):
        if i < 4:
            c_lines.append(_cfr(f"CTRL_{i}", 562, 49, 26))
        elif i == 4:
            c_lines.append(_cfr(f"CTRL_{i}", 562, 100, 32))
        else:
            c_lines.append(_cfr(f"CTRL_{i}", 0, 0, 0))
    ctrl_cfr.write_text("".join(c_lines))
    ctrl_sum_dir = tmp_path / "ctrl_sum"
    assert cli.main([
        "control-summary", str(ctrl_cfr),
        "--min-hitlen-grid", "0,25,27,30",
        "--min-score-grid", "0",
        "--target-pct", "1.0",
        "-o", str(ctrl_sum_dir),
    ]) == 0

    # Sample A (10 reads):
    # - r0..r3 (4 reads): taxid 562, hl=35 (strong named >=30)
    # - r4..r5 (2 reads): taxid 562, hl=26 (25..29 named)
    # - r6     (1 read):  fallback taxid 12908 ONLY, hl=31 (fallback_only)
    # - r7     (1 read):  multi-hit 12908 (hl=32) + named 562 (hl=28) -> named_classified (NOT fallback_only!)
    # - r8     (1 read):  taxid 562, hl=21 (<25 -> below_threshold -> rescued to unclassified!)
    # - r9     (1 read):  taxid 0, hl=0 (no_hit -> unclassified)
    s_a = tmp_path / "S_A.cfr.tsv"
    s_a.write_text(
        CFR_HEADER
        + "".join(_cfr(f"r{i}", 562, 100, 35) for i in range(4))
        + "".join(_cfr(f"r{i}", 562, 64, 26) for i in range(4, 6))
        + _cfr("r6", 12908, 81, 31)
        + _cfr("r7", 12908, 100, 32) + _cfr("r7", 562, 64, 28)
        + _cfr("r8", 562, 25, 21)
        + _cfr("r9", 0, 0, 0)
    )
    reports = tmp_path / "reports.tsv"
    reports.write_text(f"cohort\tsample\treport\npilot\tS_A\t{s_a}\n")

    # Fake centrifuger-quant binary asserting --min-length 25 and --min-score 0 are passed!
    fake_quant = tmp_path / "fake_centrifuger_quant"
    quant_log = tmp_path / "quant_calls.log"
    fake_quant.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        f"open({str(quant_log)!r}, 'a').write(' '.join(sys.argv[1:]) + '\\n')\n"
        "assert '--min-length' in sys.argv and sys.argv[sys.argv.index('--min-length') + 1] == '25'\n"
        "assert '--min-score' in sys.argv and sys.argv[sys.argv.index('--min-score') + 1] == '0'\n"
        "print('70.00\\t7\\t7\\tR\\t1\\troot')\n"
    )
    fake_quant.chmod(0o755)
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    sizes = tmp_path / "sizes.tsv"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
    names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    sizes.write_text("1\t1000\n")

    audit_dir = tmp_path / "audit_h25"
    rc = cli.main([
        "classify-audit",
        "--reports", str(reports),
        "--min-hitlen", "25",
        "--min-score", "0",
        "--fallback-taxid", "12908",
        "--control-summary", str(ctrl_sum_dir),
        "--centrifuger-quant-bin", str(fake_quant),
        "--nodes", str(nodes),
        "--names", str(names),
        "--size-table", str(sizes),
        "-o", str(audit_dir),
    ])
    assert rc == 0

    manifest.verify(
        audit_dir,
        required=[
            "classification_audit_by_sample.tsv",
            "classification_audit_summary.tsv",
            "AUDIT_REPORT.md",
            "kreports/pilot/S_A.minlen25_minscore0.kreport",
        ],
    )
    row = pd.read_csv(audit_dir / "classification_audit_by_sample.tsv", sep="\t").iloc[0]
    assert row["total_reads"] == 10
    assert row["unfiltered_any_hit_reads"] == 9
    assert row["unfiltered_any_hit_pct"] == pytest.approx(90.0)
    assert row["classified_reads"] == 8
    assert row["classified_pct"] == pytest.approx(80.0)
    assert row["named_classified_reads"] == 7
    assert row["named_classified_pct"] == pytest.approx(70.0)
    assert row["fallback_only_reads"] == 1
    assert row["fallback_only_pct"] == pytest.approx(10.0)
    assert row["below_threshold_reads"] == 1
    assert row["no_hit_reads"] == 1
    assert row["unclassified_reads"] == 2
    assert row["classified_reads"] + row["unclassified_reads"] == row["total_reads"]
    # Hit-length bands: r8 -> lt25 (1), r4,r5 -> 25..29 (2), r0..r3,r6,r7(max hl=32) -> ge30 (6)
    assert row["hitlen_lt25_reads"] == 1
    assert row["hitlen_25_29_reads"] == 2
    assert row["hitlen_ge30_reads"] == 6
    # Control linkage at (min_hitlen=25, min_score=0): 5% chance hit, recommended_min_hitlen == 27
    assert row["control_chance_hit_pct"] == pytest.approx(5.0)
    assert not bool(row["control_meets_target"])
    assert int(row["recommended_min_hitlen"]) == 27
    assert row["beyond_chance_classified_pct"] == pytest.approx(100.0 * (80.0 - 5.0) / (100.0 - 5.0), abs=1e-3)

    report_md = (audit_dir / "AUDIT_REPORT.md").read_text()
    assert "unfiltered" in report_md.lower() and "min-hitlen" in report_md.lower()
    assert "--em-reads" in quant_log.read_text()

    # Both verify_file and verify_consumed enforce seals on 2-level kreports/<cohort>/<sample>.kreport
    kr_path = audit_dir / "kreports" / "pilot" / "S_A.minlen25_minscore0.kreport"
    manifest.verify_file(kr_path)
    manifest.verify_consumed([kr_path], "filtered kreport")
    orig_kr = kr_path.read_text()
    kr_path.write_text(orig_kr + "0.00\t0\t0\tU\t0\ttampered\n")
    with pytest.raises(manifest.ManifestError):
        manifest.verify_consumed([kr_path], "filtered kreport")
    kr_path.write_text(orig_kr)

    # And control-reads seals control_samples.tsv against both verify_file and verify_consumed!
    fq1 = tmp_path / "raw_R1.fastq"
    fq1.write_text("@read1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")
    raw_sheet = tmp_path / "raw_sheet.tsv"
    raw_sheet.write_text(f"sample\tr1\nS1\t{fq1}\n")
    ctrl_out = tmp_path / "ctrl_sealed"
    assert cli.main(["control-reads", "--samples", str(raw_sheet), "--n-reads", "all", "-o", str(ctrl_out)]) == 0
    ctrl_sheet = ctrl_out / "control_samples.tsv"
    manifest.verify_file(ctrl_sheet)
    manifest.verify_consumed([ctrl_sheet], "control sample sheet")
    orig_cs = ctrl_sheet.read_text()
    ctrl_sheet.write_text(orig_cs + "tampered\t/tmp/x\t.\t1\n")
    with pytest.raises(manifest.ManifestError):
        manifest.verify_file(ctrl_sheet)
    with pytest.raises(manifest.ManifestError):
        manifest.verify_consumed([ctrl_sheet], "control sample sheet")

