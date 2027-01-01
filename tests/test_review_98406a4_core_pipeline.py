"""TDD regression suite for the 9 core provenance, auto-calibration, classify-audit,
full-pipeline, and Stage 5 detection items from code review 98406a4."""
from __future__ import annotations

import gzip
import os
from pathlib import Path

import pandas as pd
import pytest
import yaml

from unclassified_meta import (
    classify_audit,
    classify_reads,
    cli,
    control,
    detection,
    full_pipeline,
    manifest,
)
from unclassified_meta.config import Sample

CFR_HEADER = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


def _cfr(rid: str, taxid: int, score: int, hitlen: int, qlen: int = 150) -> str:
    seq = "unclassified" if taxid == 0 else f"seq_{taxid}"
    return f"{rid}\t{seq}\t{taxid}\t{score}\t0\t{hitlen}\t{qlen}\t1\n"


def _write_fq_gz(path: Path, reads: list[tuple[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for rid, seq in reads:
            fh.write(f"@{rid}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def _make_exe(path: Path, body: str) -> Path:
    path.write_text(body)
    path.chmod(0o755)
    return path


def _write_mini_taxonomy(d: Path) -> tuple[Path, Path]:
    d.mkdir(parents=True, exist_ok=True)
    nodes = [
        ("1", "1", "no rank"),
        ("2", "1", "superkingdom"),
        ("561", "2", "genus"),
        ("562", "561", "species"),
    ]
    names = [
        ("1", "root"),
        ("2", "Bacteria"),
        ("561", "Escherichia"),
        ("562", "Escherichia coli"),
    ]
    nodes_p = d / "nodes.dmp"
    names_p = d / "names.dmp"
    nodes_p.write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, p, r in nodes))
    names_p.write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names))
    return nodes_p, names_p


# ---------------------------------------------------------------------------
# Item 1: manifest.sha256 stat cache detects same-size + preserved-mtime overwrite
# ---------------------------------------------------------------------------

def test_item1_sha256_detects_same_size_preserved_mtime_overwrite(tmp_path):
    import shutil
    ws_probe = Path(__file__).resolve().parent / f".tmp_item1_probe_{os.getpid()}"
    try:
        for idx, root in enumerate((tmp_path, ws_probe)):
            d = root / f"sealed_big_{idx}"
            d.mkdir(parents=True, exist_ok=True)
            big = d / "payload.bin"
            size = 1_048_576 + 512
            big.write_bytes(b"A" * size)
            manifest.seal(d, ["payload.bin"], {"step": "test"})
            rec = manifest.verify(d)
            old_digest = rec["artifacts"]["payload.bin"]
            assert manifest.sha256(big) == old_digest

            # Overwrite in place (same inode, exact same size) and restore original mtime_ns
            st_before = big.stat()
            with open(big, "r+b") as fh:
                fh.seek(0)
                fh.write(b"B" * size)
                fh.flush()
            os.utime(big, ns=(st_before.st_atime_ns, st_before.st_mtime_ns))

            new_digest = manifest.sha256(big)
            assert new_digest != old_digest
            with pytest.raises(manifest.ManifestError, match="payload.bin"):
                manifest.verify(d)
            with pytest.raises(manifest.ManifestError, match="payload.bin"):
                manifest.verify_consumed([big], "big payload")
    finally:
        shutil.rmtree(ws_probe, ignore_errors=True)


# ---------------------------------------------------------------------------
# Item 2: control & classify-audit verify the actual specified TSV path
# ---------------------------------------------------------------------------

def test_item2_control_and_classify_audit_reject_unlisted_tsv_in_generated_dir(tmp_path):
    ctrl_f = tmp_path / "ctrl.cfr.tsv"
    ctrl_f.write_text(
        CFR_HEADER
        + "".join(_cfr(f"CTRL_{i}", 0, 0, 0) for i in range(99))
        + _cfr("CTRL_99", 562, 36, 20)
    )
    cs_dir = tmp_path / "cs_sealed"
    control.summarise([ctrl_f], cs_dir, scores=(0,), hitlens=(0, 25), target_pct=1.0)
    manifest.verify(cs_dir)

    # Create an unlisted rogue TSV inside the sealed control-summary directory
    rogue = cs_dir / "old.tsv"
    pd.DataFrame([
        {"min_hitlen": 0, "min_score": 0, "control_reads": 100,
         "control_classified": 0, "control_classified_pct": 0.0,
         "meets_target": True, "recommended": True},
    ]).to_csv(rogue, sep="\t", index=False)

    # Both control.resolve_auto_thresholds and classify_audit MUST reject cs_dir / "old.tsv"
    with pytest.raises(manifest.ManifestError):
        control.resolve_auto_thresholds(rogue)

    real_rep = tmp_path / "S1.cfr.tsv"
    real_rep.write_text(CFR_HEADER + _cfr("r1", 562, 100, 35))
    sheet = tmp_path / "reports.tsv"
    sheet.write_text(f"sample\treport\nS1\t{real_rep}\n")

    with pytest.raises(manifest.ManifestError):
        classify_audit._resolve_control_summaries([str(rogue)])
    with pytest.raises(manifest.ManifestError):
        classify_audit.run_classify_audit(
            sheet, tmp_path / "audit_rogue", min_hitlen="auto", control_summaries=[str(rogue)]
        )

    # Meanwhile the sealed control_summary.tsv itself continues to pass
    cal = control.resolve_auto_thresholds(cs_dir / "control_summary.tsv")
    assert (cal["min_hitlen"], cal["min_score"]) == (0, 0) or (cal["min_hitlen"], cal["min_score"]) == (25, 0)


# ---------------------------------------------------------------------------
# Item 3: Stage 2 classify_summary.tsv & MANIFEST.json refreshed to final auto threshold
# ---------------------------------------------------------------------------

def test_item3_stage2_classify_summary_refreshed_after_auto_calibration(tmp_path, monkeypatch):
    # 100 reads per sample:
    # - Real reads: 10 reads have hitLength=26 (pass at temp 25, fail at final 28!),
    #               50 reads have hitLength=35 (pass at both 25 and 28),
    #               40 reads unclassified -> 60/100 at hl=25 vs 50/100 at hl=28!
    # - CTRL reads: 2 reads at hl=24, 1 read at hl=27 (1% ctrl / 60% real = 1.6667% FDR > 1% -> rejected!),
    #               0 reads at hl>=28 -> auto picks (min_hitlen=28, min_score=0)!
    fq1 = _write_fq_gz(tmp_path / "raw" / "S1.fastq.gz", [(f"r{i}", "ACGT" * 20) for i in range(100)])
    samples_sheet = tmp_path / "samples.tsv"
    samples_sheet.write_text(f"sample\tr1\nS1\t{fq1}\n")

    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    _make_exe(bin_dir / "centrifuger", """#!/usr/bin/env python3
import gzip, sys
args = sys.argv[1:]
fq = args[args.index("-u") + 1] if "-u" in args else args[args.index("-1") + 1]
op = gzip.open if fq.endswith(".gz") else open
sys.stdout.write("readID\\tseqID\\ttaxID\\tscore\\t2ndBestScore\\thitLength\\tqueryLength\\tnumMatches\\n")
idx = 0
with op(fq, "rt") as fh:
    while True:
        h = fh.readline()
        if not h:
            break
        fh.readline(); fh.readline(); fh.readline()
        rid = h[1:].strip().split()[0]
        if rid.startswith("CTRL_"):
            if idx < 2:
                sys.stdout.write(f"{rid}\\ts1\\t562\\t36\\t0\\t24\\t80\\t1\\n")
            elif idx == 2:
                sys.stdout.write(f"{rid}\\ts1\\t562\\t100\\t0\\t27\\t80\\t1\\n")
            else:
                sys.stdout.write(f"{rid}\\tunclassified\\t0\\t0\\t0\\t0\\t80\\t0\\n")
        else:
            if idx < 10:
                sys.stdout.write(f"{rid}\\ts1\\t562\\t64\\t0\\t26\\t80\\t1\\n")
            elif idx < 60:
                sys.stdout.write(f"{rid}\\ts1\\t562\\t100\\t0\\t35\\t80\\t1\\n")
            else:
                sys.stdout.write(f"{rid}\\tunclassified\\t0\\t0\\t0\\t0\\t80\\t0\\n")
        idx += 1
""")
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    db_dir = tmp_path / "cfr_db"
    db_dir.mkdir()
    db_prefix = db_dir / "core"
    (db_dir / "core.1.cfr").write_bytes(b"cfr")
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")

    fp_out = tmp_path / "fp_out"
    cfg = full_pipeline.load_full_config(None, {
        "domain": "environment",
        "mode": "dna",
        "from_stage": "classify",
        "to_stage": "classify",
        "outdir": str(fp_out),
        "threads": 1,
        "classify": {
            "centrifuger_db": str(db_prefix),
            "nodes": str(nodes),
            "names": str(names),
            "min_hitlen": "auto",
            "control_reads": "all",
        },
    })
    full_pipeline.run_full_pipeline(cfg, samples_path=samples_sheet)

    cls_rec = manifest.verify(fp_out / "02_classify")
    assert cls_rec["min_hitlen"] == 28
    assert cls_rec["min_score"] == 0

    cls_sum = pd.read_csv(fp_out / "02_classify" / "classify_summary.tsv", sep="\t").iloc[0]
    assert int(cls_sum["total_reads"]) == 100
    assert int(cls_sum["classified_reads"]) == 50
    assert int(cls_sum["low_score_reads"]) == 10
    assert int(cls_sum["unclassified_reads"]) == 50
    assert float(cls_sum["classified_pct"]) == 50.0


# ---------------------------------------------------------------------------
# Item 4: Resuming --from-stage assemble/panel/stats on an existing outdir
# ---------------------------------------------------------------------------

def test_item4_resume_from_stage3_without_samples_and_with_internal_stage_sheet(tmp_path, monkeypatch):
    fq1 = _write_fq_gz(tmp_path / "raw" / "S1.fastq.gz", [(f"r{i}", "ACGT" * 20) for i in range(20)])
    samples_sheet = tmp_path / "samples.tsv"
    samples_sheet.write_text(f"sample\tr1\nS1\t{fq1}\n")

    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    _make_exe(bin_dir / "centrifuger", """#!/usr/bin/env python3
import gzip, sys
args = sys.argv[1:]
fq = args[args.index("-u") + 1] if "-u" in args else args[args.index("-1") + 1]
op = gzip.open if fq.endswith(".gz") else open
sys.stdout.write("readID\\tseqID\\ttaxID\\tscore\\t2ndBestScore\\thitLength\\tqueryLength\\tnumMatches\\n")
with op(fq, "rt") as fh:
    while True:
        h = fh.readline()
        if not h:
            break
        fh.readline(); fh.readline(); fh.readline()
        rid = h[1:].strip().split()[0]
        if rid.startswith("CTRL_"):
            sys.stdout.write(f"{rid}\\tunclassified\\t0\\t0\\t0\\t0\\t80\\t0\\n")
        else:
            sys.stdout.write(f"{rid}\\ts1\\t562\\t100\\t0\\t35\\t80\\t1\\n")
""")
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    db_dir = tmp_path / "cfr_db"
    db_dir.mkdir()
    db_prefix = db_dir / "core"
    (db_dir / "core.1.cfr").write_bytes(b"cfr")
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")

    fp_out = tmp_path / "fp_resume"
    yml = tmp_path / "fp.yaml"
    yml.write_text(yaml.safe_dump({
        "domain": "environment",
        "mode": "dna",
        "outdir": str(fp_out),
        "threads": 1,
        "classify": {
            "centrifuger_db": str(db_prefix),
            "nodes": str(nodes),
            "names": str(names),
            "min_hitlen": "auto",
            "control_reads": "all",
        },
        "panel": {"ranks": ["S"]},
    }))
    assert cli.main([
        "full-pipeline", "-c", str(yml), "--samples", str(samples_sheet),
        "--from-stage", "classify", "--to-stage", "classify",
    ]) == 0

    forwarded: list[list[str]] = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: forwarded.append(list(argv)))

    # 1) Resume --from-stage assemble WITHOUT --samples or --input-dir via CLI!
    assert cli.main([
        "full-pipeline", "-c", str(yml),
        "--from-stage", "assemble", "--to-stage", "panel",
    ]) == 0
    run_cmd = next(c for c in forwarded if c[0] == "run")
    assert Path(run_cmd[run_cmd.index("--samples") + 1]).resolve() == (
        fp_out / "02_classify" / "samplesheet.classified.tsv"
    ).resolve()
    tt_cmd = next(c for c in forwarded if c[0] == "taxa-table")
    assert Path(tt_cmd[tt_cmd.index("--reports") + 1]).resolve() == (
        fp_out / "02_classify" / "reports.tsv"
    ).resolve()

    # 2) Resume --from-stage assemble PASSING --samples out/02_classify/samplesheet.classified.tsv via CLI!
    forwarded.clear()
    assert cli.main([
        "full-pipeline", "-c", str(yml),
        "--from-stage", "assemble", "--to-stage", "assemble",
        "--samples", str(fp_out / "02_classify" / "samplesheet.classified.tsv"),
    ]) == 0
    assert any(c[0] == "run" for c in forwarded)

    # 3) Fresh outdir with no 02_classify still refuses omitting --samples/--input-dir at Stage 3
    empty_out = tmp_path / "fp_empty"
    assert cli.main([
        "full-pipeline", "-c", str(yml),
        "--from-stage", "assemble", "--to-stage", "assemble",
        "-o", str(empty_out),
    ]) != 0


# ---------------------------------------------------------------------------
# Item 5: Reject floats / booleans / negative values for integer YAML thresholds
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("bad_override", [
    {"classify": {"min_hitlen": -0.5}},
    {"classify": {"min_hitlen": 2.9}},
    {"classify": {"min_hitlen": 2.0}},
    {"classify": {"min_hitlen": "2.9"}},
    {"classify": {"min_hitlen": "-0.5"}},
    {"classify": {"min_hitlen": True}},
    {"classify": {"min_score": 2.9}},
    {"classify": {"min_score": -0.5}},
    {"classify": {"min_score": False}},
    {"classify": {"min_hitlen": "auto", "min_score": 2.9}},
    {"classify": {"max_assignments": 1.5}},
    {"classify": {"hitk_factor": -0.2}},
    {"assemble": {"centrifuger_min_hitlen": 59.9}},
    {"assemble": {"centrifuger_min_score": -0.1}},
])
def test_item5_load_full_config_rejects_float_and_bool_integer_thresholds(tmp_path, bad_override):
    yml = tmp_path / "bad.yaml"
    yml.write_text(yaml.safe_dump(bad_override))
    with pytest.raises(ValueError):
        full_pipeline.load_full_config(yml)


# ---------------------------------------------------------------------------
# Item 6: Sample-depth weighting between control and real reads
# ---------------------------------------------------------------------------

def test_item6_control_summarise_matches_sample_real_depth_weights(tmp_path):
    # Sample A: 0/10 control positive, 0/10 real positive (0% difference)
    # Sample B: 10/10 control positive, 1000/1000 real positive (0% difference)
    ctrl_a = tmp_path / "S_A_ctrl.cfr.tsv"
    ctrl_a.write_text(CFR_HEADER + "".join(_cfr(f"CTRL_a{i}", 0, 0, 0) for i in range(10)))
    real_a = tmp_path / "S_A.cfr.tsv"
    real_a.write_text(CFR_HEADER + "".join(_cfr(f"ra{i}", 0, 0, 0) for i in range(10)))

    ctrl_b = tmp_path / "S_B_ctrl.cfr.tsv"
    ctrl_b.write_text(CFR_HEADER + "".join(_cfr(f"CTRL_b{i}", 562, 100, 35) for i in range(10)))
    real_b = tmp_path / "S_B.cfr.tsv"
    real_b.write_text(CFR_HEADER + "".join(_cfr(f"rb{i}", 562, 100, 35) for i in range(1000)))

    # 1) Separate control and real files (even passed in swapped order!)
    out_sep = tmp_path / "sum_sep"
    df_sep = control.summarise(
        [ctrl_b, ctrl_a], out_sep, scores=(0,), hitlens=(25,),
        real_per_read=[real_a, real_b],
    )
    row = df_sep.iloc[0]
    expected_pct = round(100.0 * 1000 / 1010, 4)
    assert row["real_classified_pct"] == expected_pct
    assert row["control_classified_pct"] == expected_pct
    assert row["real_beyond_chance_pct"] == 0.0
    assert row["empirical_fdr_upper_pct"] == 100.0
    assert not bool(row["meets_target"])

    # 2) Mixed CTRL_ + real reads per sample file
    mix_a = tmp_path / "mix_A.cfr.tsv"
    mix_a.write_text(
        CFR_HEADER
        + "".join(_cfr(f"CTRL_a{i}", 0, 0, 0) for i in range(10))
        + "".join(_cfr(f"ra{i}", 0, 0, 0) for i in range(10))
    )
    mix_b = tmp_path / "mix_B.cfr.tsv"
    mix_b.write_text(
        CFR_HEADER
        + "".join(_cfr(f"CTRL_b{i}", 562, 100, 35) for i in range(10))
        + "".join(_cfr(f"rb{i}", 562, 100, 35) for i in range(1000))
    )
    out_mix = tmp_path / "sum_mix"
    df_mix = control.summarise([mix_a, mix_b], out_mix, scores=(0,), hitlens=(25,))
    assert df_mix.iloc[0]["real_beyond_chance_pct"] == 0.0
    assert df_mix.iloc[0]["control_classified_pct"] == expected_pct


# ---------------------------------------------------------------------------
# Item 7: Exact Fraction boundary agreement between summarise and resolve_auto_thresholds
# ---------------------------------------------------------------------------

def test_item7_exact_rational_boundary_agreement_producer_and_consumer(tmp_path):
    # 1/3 control positive (33.333333...%), 3/3 real positive (100%)
    ctrl_f = tmp_path / "ctrl_third.cfr.tsv"
    ctrl_f.write_text(
        CFR_HEADER
        + _cfr("CTRL_0", 562, 100, 30)
        + _cfr("CTRL_1", 0, 0, 0)
        + _cfr("CTRL_2", 0, 0, 0)
    )
    real_f = tmp_path / "real_all.cfr.tsv"
    real_f.write_text(
        CFR_HEADER
        + _cfr("r0", 562, 100, 30)
        + _cfr("r1", 562, 100, 30)
        + _cfr("r2", 562, 100, 30)
    )

    # At target_pct = 33.33332 (and target_fdr_pct = 100): 100/3 > 33.33332 -> BOTH reject!
    out_lo = tmp_path / "sum_lo"
    df_lo = control.summarise(
        [ctrl_f], out_lo, scores=(0,), hitlens=(25,),
        target_pct=33.33332, target_fdr_pct=100.0, real_per_read=[real_f],
    )
    assert not bool(df_lo.iloc[0]["meets_target"])
    assert not bool(df_lo.iloc[0]["recommended"])
    with pytest.raises(ValueError, match="no threshold cell meets"):
        control.resolve_auto_thresholds(out_lo, target_pct=33.33332, target_fdr_pct=100.0)

    # At target_pct = 33.33334 (and target_fdr_pct = 33.33334): 100/3 <= 33.33334 -> BOTH accept!
    out_hi = tmp_path / "sum_hi"
    df_hi = control.summarise(
        [ctrl_f], out_hi, scores=(0,), hitlens=(25,),
        target_pct=33.33334, target_fdr_pct=33.33334, real_per_read=[real_f],
    )
    assert bool(df_hi.iloc[0]["meets_target"])
    assert bool(df_hi.iloc[0]["recommended"])
    cal = control.resolve_auto_thresholds(out_hi, target_pct=33.33334, target_fdr_pct=33.33334)
    assert (cal["min_hitlen"], cal["min_score"]) == (25, 0)


# ---------------------------------------------------------------------------
# Item 8: Stage 5 detection interpretation never claims NA sources are zero
# ---------------------------------------------------------------------------

def test_item8_detection_interpretation_does_not_claim_unassessed_sources_are_zero(tmp_path):
    samples = ["S1", "S2", "S3", "S4"]
    groups = ["control", "control", "case", "case"]

    # Scenario A: merged EM table without unique_counts (unique = NA) + unmerged LCA (panel feature lca = NA),
    # and panel|cand0 has em_expected == 0 everywhere!
    em_no_u = {
        "rec": {
            "step": "taxa-table --merge-panel",
            "taxa_assignment": "em",
            "panel_ambiguous": "em",
            "taxa_rank": "S",
            "taxa_namespace": "sim",
            "unique_counts": "not written: no fragment classes",
        },
        "counts": pd.DataFrame(
            [[0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0]],
            index=["panel|cand0", "sim|562|S"],
            columns=samples,
        ),
        "unique": None,
        "draws": [],
        "labels": {"panel|cand0": "Cand0", "sim|562|S": "E. coli"},
        "sources": {"panel|cand0": "panel", "sim|562|S": "background"},
    }
    lca = {
        "rec": {"step": "taxa-table", "assignment": "lca", "rank": "S", "namespace": "sim"},
        "counts": pd.DataFrame([[0.0, 0.0, 5.0, 5.0]], index=["sim|562|S"], columns=samples),
        "labels": {"sim|562|S": "E. coli"},
    }
    _, _, summary, _ = detection.detection_tables(em_no_u, lca, samples, groups)
    summ = summary.set_index("feature_id")

    # panel|cand0 has lca=NA, unique=NA, em=0 -> must NOT say "zero in every source"!
    note_cand0 = summ.loc["panel|cand0", "interpretation"]
    assert "zero in every source" not in note_cand0
    assert "EM expected" in note_cand0
    assert "not assessed" in note_cand0 and "LCA" in note_cand0 and "unique" in note_cand0

    # sim|562|S in case has lca=10, unique=NA, em=0 -> must NOT say "no unique"!
    note_562 = summ.loc["sim|562|S", "interpretation"]
    assert "no unique" not in note_562
    assert "zero in every source" not in note_562
    assert "not assessed" in note_562 and "unique" in note_562

    # Scenario B: only LCA assessed (u=None, e=None) -> never claims "no unique" or "zero in every source"
    only_lca_pos = detection.interpretation({"A": detection._classify(None, None, 4.0)})
    assert "no unique" not in only_lca_pos
    assert "LCA reads present" in only_lca_pos
    assert "not assessed in unique reads or EM expected counts" in only_lca_pos

    only_lca_zero = detection.interpretation({"A": detection._classify(None, None, 0.0)})
    assert "zero in every source" not in only_lca_zero
    assert "zero in LCA" in only_lca_zero
    assert "not assessed in unique reads or EM expected counts" in only_lca_zero


# ---------------------------------------------------------------------------
# Item 9: Four hygiene & validation fixes
# ---------------------------------------------------------------------------

def test_item9_make_controls_removes_stale_dropped_sample_fastqs(tmp_path):
    r1_s1 = _write_fq_gz(tmp_path / "in" / "S1_R1.fastq.gz", [("r1", "ACGT" * 10)])
    r2_s1 = _write_fq_gz(tmp_path / "in" / "S1_R2.fastq.gz", [("r1", "TGCA" * 10)])
    r1_s2 = _write_fq_gz(tmp_path / "in" / "S2_R1.fastq.gz", [("r1", "GGGG" * 10)])
    r2_s2 = _write_fq_gz(tmp_path / "in" / "S2_R2.fastq.gz", [("r1", "CCCC" * 10)])

    out = tmp_path / "ctrl_dir"
    control.make_controls([Sample("S1", r1_s1, r2_s1), Sample("S2", r1_s2, r2_s2)], out, n_reads=None)
    assert (out / "control_reads" / "S2_ctrl_R1.fastq.gz").is_file()
    assert (out / "control_reads" / "S2_ctrl_R2.fastq.gz").is_file()

    # Rerun on the same outdir with only [S1] -> stale S2_ctrl_*.fastq.gz MUST be removed!
    control.make_controls([Sample("S1", r1_s1, r2_s1)], out, n_reads=None)
    assert (out / "control_reads" / "S1_ctrl_R1.fastq.gz").is_file()
    assert not (out / "control_reads" / "S2_ctrl_R1.fastq.gz").exists()
    assert not (out / "control_reads" / "S2_ctrl_R2.fastq.gz").exists()
    manifest.verify(out / "control_reads")


@pytest.mark.parametrize("bad_cohort,bad_sample", [
    ("pilot", "../escape"),
    ("pilot", "a/b"),
    ("pilot", ".."),
    ("pilot", "."),
    ("../escape", "S1"),
    ("a/b", "S1"),
    ("..", "S1"),
    ("ALL", "S1"),
    ("all", "S1"),
])
def test_item9_classify_audit_rejects_unsafe_sample_cohort_and_reserved_all(tmp_path, bad_cohort, bad_sample):
    rep = tmp_path / "ok.cfr.tsv"
    rep.write_text(CFR_HEADER + _cfr("r1", 562, 100, 35))
    sheet = tmp_path / "bad_sheet.tsv"
    sheet.write_text(f"cohort\tsample\treport\n{bad_cohort}\t{bad_sample}\t{rep}\n")
    with pytest.raises(ValueError):
        classify_audit.parse_report_entries(sheet)


def test_item9_expand_tsv_paths_preserves_hash_filenames_and_raises_on_corrupt_tsv(tmp_path):
    hash_fq = _write_fq_gz(tmp_path / "S1#lane1_R1.fastq.gz", [("r1", "ACGT" * 10)])
    sheet = tmp_path / "hash_samples.tsv"
    sheet.write_text(f"# leading comment line\nsample\tr1\nS1\t{hash_fq}\n")
    expanded = full_pipeline._expand_tsv_paths(sheet, ("r1",))
    assert expanded == [hash_fq]

    corrupt = tmp_path / "corrupt.tsv"
    corrupt.write_bytes(b"\xff\xfe\x00\x00invalid_utf8\n")
    with pytest.raises(ValueError):
        full_pipeline._expand_tsv_paths(corrupt, ("r1",))


def test_item9_gitignore_ignores_lock_file():
    gi = (Path(__file__).resolve().parents[1] / ".gitignore").read_text().splitlines()
    assert any(line.strip() == ".unclassified_meta.lock" for line in gi)
