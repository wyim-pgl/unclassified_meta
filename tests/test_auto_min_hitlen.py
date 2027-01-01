"""TDD suite for empirical read-level FDR control calibration and `--min-hitlen auto`
across control-summary, extract, run, taxa-table, panel-taxonomy, classify-audit, and full-pipeline."""
from __future__ import annotations

import argparse
import gzip
import os
import stat
from pathlib import Path

import pandas as pd
import pytest
import yaml

from unclassified_meta import classify_audit, cli, control, full_pipeline, manifest, panel_taxonomy
from unclassified_meta.fragments import DECOY_PREFIX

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
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _write_mini_taxonomy(d: Path) -> tuple[Path, Path]:
    d.mkdir(parents=True, exist_ok=True)
    nodes = [
        ("1", "1", "no rank"),
        ("2", "1", "superkingdom"),
        ("561", "2", "genus"),
        ("562", "561", "species"),
        ("1280", "561", "species"),
    ]
    names = [
        ("1", "root"),
        ("2", "Bacteria"),
        ("561", "Escherichia"),
        ("562", "Escherichia coli"),
        ("1280", "Staphylococcus aureus"),
    ]
    nodes_p = d / "nodes.dmp"
    names_p = d / "names.dmp"
    nodes_p.write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, p, r in nodes))
    names_p.write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names))
    return nodes_p, names_p


def _seal_synthetic_control_summary(
    outdir: Path,
    cells: list[tuple[int, int, float, float | None]],
    *,
    include_fdr_cols: bool = True,
    target_pct: float = 1.0,
    target_fdr_pct: float = 1.0,
) -> Path:
    """Build and seal a control-summary directory from (min_hitlen, min_score, ctrl_pct, real_pct_or_None)."""
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for hl, sc, c, r in cells:
        row: dict = {
            "min_hitlen": hl,
            "min_score": sc,
            "control_reads": 1_000_000,
            "control_classified": int(round(c * 10_000)),
            "control_classified_pct": round(c, 4),
        }
        if r is not None:
            beyond = round(100.0 * (r - c) / (100.0 - c), 4) if c < 100.0 else 0.0
            fdr_up = round(100.0 * c / r, 4) if r > 0 else (0.0 if c == 0 else 100.0)
            pi0 = min(1.0, max(0.0, (100.0 - r) / (100.0 - c))) if c < 100.0 else 1.0
            fdr_est = round(pi0 * (100.0 * c / r), 4) if r > 0 else (0.0 if c == 0 else 100.0)
            row.update({
                "real_reads": 1_000_000,
                "real_classified": int(round(r * 10_000)),
                "real_classified_pct": round(r, 4),
                "real_beyond_chance_pct": beyond,
            })
            if include_fdr_cols:
                row["empirical_fdr_upper_pct"] = fdr_up
                row["empirical_fdr_pct"] = fdr_est
                row["meets_target"] = (c <= target_pct) and (r > 0) and (fdr_up <= target_fdr_pct)
            else:
                # Legacy table prior to empirical FDR columns: meets_target only checked c <= target_pct
                row["meets_target"] = c <= target_pct
        else:
            row["meets_target"] = c <= target_pct
        rows.append(row)

    df = pd.DataFrame(rows)
    df["recommended"] = False
    ok = df[df["meets_target"]]
    if len(ok):
        if "real_classified_pct" in df.columns and include_fdr_cols:
            best = ok.sort_values(
                ["real_beyond_chance_pct", "control_classified_pct", "min_score", "min_hitlen"],
                ascending=[False, True, True, True],
            ).index[0]
        else:
            best = ok.sort_values(["min_score", "min_hitlen"]).index[0]
        df.loc[best, "recommended"] = True

    tsv = outdir / "control_summary.tsv"
    df.to_csv(tsv, sep="\t", index=False)
    meta = {
        "step": "control-summary",
        "classifier": "centrifuger",
        "target_pct": target_pct,
        "control_reads": 1_000_000,
        "real_reads": 1_000_000 if cells[0][3] is not None else 0,
    }
    if include_fdr_cols:
        meta["target_fdr_pct"] = target_fdr_pct
    manifest.seal(outdir, ["control_summary.tsv"], meta)
    return outdir


def _build_three_cohort_control_summaries(tmp_path: Path, *, include_fdr_cols: bool = True) -> dict[str, Path]:
    """Construct pilot, osd_dna, and osd_rna control_summary tables reproducing exact real-world calibration:
      - pilot   -> (29, 0), rejecting hl=28 because fdr_upper = 1.0829% > 1.0%
      - osd_dna -> (28, 0), rejecting hl=27 because fdr_upper = 1.2711% > 1.0%
      - osd_rna -> (25, 0), accepting hl=25 with fdr_upper = 0.4239% <= 1.0%, real_beyond_chance_pct = 55.7352%
    """
    pilot_cells = [
        (0, 0, 22.5000, 38.0000),
        (25, 0, 0.9200, 18.2000),   # c <= 1.0%, but fdr_upper = 5.0549% > 1.0%
        (27, 0, 0.3100, 15.9000),   # c <= 1.0%, but fdr_upper = 1.9497% > 1.0%
        (28, 0, 0.1625, 15.0060),   # c = 0.1625% <= 1.0%, but fdr_upper = 1.0829% > 1.0% -> REJECTED!
        (29, 0, 0.0850, 14.1200),   # fdr_upper = 0.6020% <= 1.0%, real_beyond_chance = 14.0469% -> WINNER!
        (30, 0, 0.0410, 13.3000),   # fdr_upper = 0.3083% <= 1.0%, real_beyond_chance = 13.2645%
        (29, 49, 0.0300, 12.1000),  # stricter score loses real signal -> real_beyond_chance = 12.0736%
    ]
    osd_dna_cells = [
        (0, 0, 24.1000, 46.5000),
        (25, 0, 0.8800, 27.4000),   # fdr_upper = 3.2117% > 1.0%
        (26, 0, 0.5400, 26.2000),   # fdr_upper = 2.0611% > 1.0%
        (27, 0, 0.3200, 25.1750),   # c = 0.3200% <= 1.0%, but fdr_upper = 1.2711% > 1.0% -> REJECTED!
        (28, 0, 0.1450, 23.8500),   # fdr_upper = 0.6080% <= 1.0%, real_beyond_chance = 23.7394% -> WINNER!
        (29, 0, 0.0720, 22.6000),   # fdr_upper = 0.3186% <= 1.0%, real_beyond_chance = 22.5442%
        (28, 49, 0.0500, 20.1000),  # real_beyond_chance = 20.0600%
    ]
    osd_rna_cells = [
        (0, 0, 19.8000, 68.4000),
        (24, 0, 0.8500, 56.1000),   # fdr_upper = 1.5152% > 1.0% -> REJECTED!
        (25, 0, 0.2367, 55.8400),   # fdr_upper = 0.4239% <= 1.0%, real_beyond_chance = 55.7352% -> WINNER!
        (26, 0, 0.1100, 54.9000),   # fdr_upper = 0.2004% <= 1.0%, real_beyond_chance = 54.8402%
        (28, 0, 0.0320, 52.7000),   # fdr_upper = 0.0607% <= 1.0%, real_beyond_chance = 52.6849%
        (25, 49, 0.0800, 51.2000),  # real_beyond_chance = 51.1591%
    ]
    tag = "modern" if include_fdr_cols else "legacy"
    return {
        "pilot": _seal_synthetic_control_summary(
            tmp_path / f"{tag}_pilot", pilot_cells, include_fdr_cols=include_fdr_cols
        ),
        "osd_dna": _seal_synthetic_control_summary(
            tmp_path / f"{tag}_osd_dna", osd_dna_cells, include_fdr_cols=include_fdr_cols
        ),
        "osd_rna": _seal_synthetic_control_summary(
            tmp_path / f"{tag}_osd_rna", osd_rna_cells, include_fdr_cols=include_fdr_cols
        ),
    }


# ---------------------------------------------------------------------------
# 1. Exact cohort reproduction & legacy TSV compatibility
# ---------------------------------------------------------------------------

def test_real_world_cohort_auto_calibration_and_legacy_tsv_compat(tmp_path):
    assert control.HITLEN_AUTO_GRID == (0, 18, 20, 22, 24, 25, 26, 27, 28, 29, 30, 32, 35, 40)
    assert control.HITLEN_GRID == (0,)

    for include_fdr_cols in (True, False):
        cohorts = _build_three_cohort_control_summaries(tmp_path, include_fdr_cols=include_fdr_cols)

        if not include_fdr_cols:
            for d in cohorts.values():
                cols = set(pd.read_csv(d / "control_summary.tsv", sep="\t").columns)
                assert "empirical_fdr_upper_pct" not in cols
                assert "empirical_fdr_pct" not in cols

        # Confirm rejected boundary cells have exact real-world FDR upper bounds
        pilot_df = pd.read_csv(cohorts["pilot"] / "control_summary.tsv", sep="\t").set_index(["min_hitlen", "min_score"])
        assert round(100.0 * pilot_df.loc[(28, 0), "control_classified_pct"] / pilot_df.loc[(28, 0), "real_classified_pct"], 4) == 1.0829

        dna_df = pd.read_csv(cohorts["osd_dna"] / "control_summary.tsv", sep="\t").set_index(["min_hitlen", "min_score"])
        assert round(100.0 * dna_df.loc[(27, 0), "control_classified_pct"] / dna_df.loc[(27, 0), "real_classified_pct"], 4) == 1.2711

        # Resolve both via directory path and direct control_summary.tsv path
        res_pilot = control.resolve_auto_thresholds(cohorts["pilot"])
        assert (res_pilot["min_hitlen"], res_pilot["min_score"]) == (29, 0)
        assert res_pilot["empirical_fdr_upper_pct"] == pytest.approx(0.6020, abs=1e-4)
        assert res_pilot["control_summary_sha256"] == manifest.sha256(cohorts["pilot"] / "control_summary.tsv")

        res_dna = control.resolve_auto_thresholds(cohorts["osd_dna"] / "control_summary.tsv")
        assert (res_dna["min_hitlen"], res_dna["min_score"]) == (28, 0)
        assert res_dna["empirical_fdr_upper_pct"] == pytest.approx(0.6080, abs=1e-4)

        res_rna = control.resolve_auto_thresholds(cohorts["osd_rna"])
        assert (res_rna["min_hitlen"], res_rna["min_score"]) == (25, 0)
        assert res_rna["empirical_fdr_upper_pct"] == pytest.approx(0.4239, abs=1e-4)
        assert res_rna["real_beyond_chance_pct"] == pytest.approx(55.7352, abs=1e-4)

        # Explicit fixed_min_score filters grid or raises clearly when absent
        res_rna_sc49 = control.resolve_auto_thresholds(cohorts["osd_rna"], fixed_min_score=49)
        assert (res_rna_sc49["min_hitlen"], res_rna_sc49["min_score"]) == (25, 49)
        with pytest.raises(ValueError, match="min_score=999"):
            control.resolve_auto_thresholds(cohorts["osd_rna"], fixed_min_score=999)

        # Unachievable FDR constraint reports minimum observed control_classified_pct and empirical_fdr_upper_pct
        with pytest.raises(ValueError, match=r"control_classified_pct=.*empirical_fdr_upper_pct="):
            control.resolve_auto_thresholds(cohorts["pilot"], target_fdr_pct=0.05)

    # Control-only summary (no real reads): picks lowest min_score, then lowest min_hitlen with c <= target_pct
    ctrl_only = _seal_synthetic_control_summary(
        tmp_path / "ctrl_only",
        [(0, 0, 8.0, None), (25, 0, 1.5, None), (28, 0, 0.8, None), (30, 0, 0.2, None), (25, 49, 0.5, None)],
    )
    res_co = control.resolve_auto_thresholds(ctrl_only)
    assert (res_co["min_hitlen"], res_co["min_score"]) == (28, 0)
    assert res_co["real_classified_pct"] is None
    assert res_co["empirical_fdr_upper_pct"] is None

    # Tampered control_summary.tsv inside a sealed directory is refused before reading
    tsv_p = ctrl_only / "control_summary.tsv"
    orig = tsv_p.read_text()
    tsv_p.write_text(orig + "40\t0\t1000000\t0\t0.0\tTrue\tFalse\n")
    with pytest.raises(manifest.ManifestError):
        control.resolve_auto_thresholds(ctrl_only)
    tsv_p.write_text(orig)


def test_control_summarise_empirical_fdr_math_and_tie_breaking(tmp_path):
    # 1000 control reads:
    # - 50 reads at hl=20, score=25
    # - 8 reads at hl=26, score=36
    # - 1 read at hl=29, score=49
    # -> at (25, 0): ctrl=9 (0.9%), at (28, 0): ctrl=1 (0.1%), at (30, 0): ctrl=0 (0.0%)
    # 1000 real reads:
    # - 150 reads at hl=26, score=36
    # - 350 reads at hl=35, score=100
    # -> at (25, 0): real=500 (50.0%), c=0.9% -> fdr_upper = 1.8% (> 1.0% -> rejected!)
    # -> at (28, 0): real=350 (35.0%), c=0.1% -> fdr_upper = 0.2857% <= 1.0%, beyond = 100*(35-0.1)/99.9 = 34.9349%
    # -> at (30, 0): real=350 (35.0%), c=0.0% -> fdr_upper = 0.0% <= 1.0%, beyond = 35.0% -> WINNER over (28, 0)!
    # -> at (32, 0): real=350 (35.0%), c=0.0% -> ties (30, 0) on beyond & ctrl -> tie-break picks lower min_hitlen=30!
    ctrl_f = tmp_path / "ctrl.cfr.tsv"
    c_lines = [CFR_HEADER]
    for i in range(1000):
        if i < 50:
            c_lines.append(_cfr(f"CTRL_{i}", 562, 25, 20))
        elif i < 58:
            c_lines.append(_cfr(f"CTRL_{i}", 562, 36, 26))
        elif i == 58:
            c_lines.append(_cfr(f"CTRL_{i}", 562, 49, 29))
        else:
            c_lines.append(_cfr(f"CTRL_{i}", 0, 0, 0))
    ctrl_f.write_text("".join(c_lines))

    real_f = tmp_path / "real.cfr.tsv"
    r_lines = [CFR_HEADER]
    for i in range(1000):
        if i < 150:
            r_lines.append(_cfr(f"R_{i}", 562, 36, 26))
        elif i < 500:
            r_lines.append(_cfr(f"R_{i}", 562, 100, 35))
        else:
            r_lines.append(_cfr(f"R_{i}", 0, 0, 0))
    real_f.write_text("".join(r_lines))

    out = tmp_path / "sum_auto_grid"
    assert cli.main([
        "control-summary", str(ctrl_f),
        "--real-per-read", str(real_f),
        "--min-hitlen-grid", "auto",
        "--min-score-grid", "0,16",
        "--target-pct", "1.0",
        "--target-fdr-pct", "1.0",
        "-o", str(out),
    ]) == 0
    rec = manifest.verify(out)
    assert rec["target_fdr_pct"] == 1.0

    df = pd.read_csv(out / "control_summary.tsv", sep="\t")
    assert set(df["min_hitlen"].unique()) == set(control.HITLEN_AUTO_GRID)
    idx = df.set_index(["min_hitlen", "min_score"])

    # Verify pi0 and empirical_fdr_pct formula at (25, 0): c=0.9, r=50.0
    assert idx.loc[(25, 0), "empirical_fdr_upper_pct"] == pytest.approx(1.8, abs=1e-4)
    expected_pi0 = (100.0 - 50.0) / (100.0 - 0.9)
    assert idx.loc[(25, 0), "empirical_fdr_pct"] == pytest.approx(round(expected_pi0 * 1.8, 4), abs=1e-4)
    assert not bool(idx.loc[(25, 0), "meets_target"])

    # Winner is (30, 0), beating (28, 0) on real_beyond_chance_pct and beating (32, 0)/(30, 16) via tie-breakers
    winners = df[df["recommended"]]
    assert len(winners) == 1
    assert (int(winners.iloc[0]["min_hitlen"]), int(winners.iloc[0]["min_score"])) == (30, 0)
    resolved = control.resolve_auto_thresholds(out)
    assert (resolved["min_hitlen"], resolved["min_score"]) == (30, 0)


# ---------------------------------------------------------------------------
# 2. End-to-end CLI tests: extract, taxa-table, panel-taxonomy, classify-audit
# ---------------------------------------------------------------------------

def test_cli_auto_min_hitlen_across_extract_taxa_table_and_panel_taxonomy(tmp_path):
    assert control.parse_min_hitlen_arg("auto") == "auto"
    assert control.parse_min_hitlen_arg("AUTO") == "auto"
    assert control.parse_min_hitlen_arg("28") == 28
    with pytest.raises(argparse.ArgumentTypeError):
        control.parse_min_hitlen_arg("not_an_int")

    cohorts = _build_three_cohort_control_summaries(tmp_path)
    dna_cs = cohorts["osd_dna"]   # resolves to (min_hitlen=28, min_score=0)

    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    # Sample S1 has 4 reads:
    # - r1: hl=32, score=81 (classified at hl>=28)
    # - r2: hl=28, score=64 (classified at hl>=28)
    # - r3: hl=27, score=64 (classified at hl=25, rescued as low_score/below_threshold at hl=28!)
    # - r4: unclassified
    reads = [(f"r{i}", "ACGT" * 20) for i in range(1, 5)]
    fq = _write_fq_gz(tmp_path / "reads" / "S1.fastq.gz", reads)
    cfr = tmp_path / "reads" / "S1.cfr.tsv"
    cfr.write_text(
        CFR_HEADER
        + _cfr("r1", 562, 81, 32)
        + _cfr("r2", 1280, 64, 28)
        + _cfr("r3", 562, 64, 27)
        + _cfr("r4", 0, 0, 0)
    )
    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text(
        f"sample\tr1\tclassifier_output\tclassifier\nS1\t{fq}\t{cfr}\tcentrifuger\n"
    )
    reports_tsv = tmp_path / "reports.tsv"
    reports_tsv.write_text(f"sample\treport\nS1\t{cfr}\n")

    # --min-hitlen auto without --control-summary fails cleanly (exit 1) before creating outdir
    miss_out = tmp_path / "ext_missing_cs"
    assert cli.main(["extract", "--samples", str(samples_tsv), "--min-hitlen", "auto", "-o", str(miss_out)]) == 1
    assert not miss_out.exists()

    # 1) extract --min-hitlen auto --control-summary osd_dna -> resolves (28, 0): 2 classified, 1 low_score, 1 no_hit
    ext_dir = tmp_path / "ext_auto"
    assert cli.main([
        "extract", "--samples", str(samples_tsv),
        "--min-hitlen", "auto", "--control-summary", str(dna_cs),
        "-o", str(ext_dir),
    ]) == 0
    manifest.verify(ext_dir / "unclassified_reads")
    in_sum = pd.read_csv(ext_dir / "tables" / "input_summary.tsv", sep="\t").iloc[0]
    assert int(in_sum["classified_reads"]) == 2
    assert int(in_sum["low_score_reads"]) == 1
    assert int(in_sum["unclassified_reads"]) == 2
    assert "auto-calibrated threshold" in (ext_dir / "logs" / "pipeline.log").read_text()

    # 2) taxa-table --per-read --min-hitlen auto --control-summary osd_dna -> exact same (28, 0): 2 kept, 1 below_threshold
    tt_dir = tmp_path / "taxa_auto"
    assert cli.main([
        "taxa-table", "--reports", str(reports_tsv), "--per-read",
        "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "core",
        "--rank", "S", "--min-hitlen", "auto", "--control-summary", str(dna_cs),
        "-o", str(tt_dir),
    ]) == 0
    tt_rec = manifest.verify(tt_dir)
    assert (tt_rec["min_hitlen"], tt_rec["min_score"]) == (28, 0)
    ledger = pd.read_csv(tt_dir / "ledger.tsv", sep="\t").iloc[0]
    assert (int(ledger["min_hitlen"]), int(ledger["min_score"])) == (28, 0)
    assert int(ledger["kept_at_rank"]) == 2
    assert int(ledger["below_threshold"]) == 1
    assert int(ledger["unclassified"]) == 1
    assert "auto-calibrated threshold" in (tt_dir / "taxa-table.log").read_text()

    # Also test joint (min_hitlen, min_score) selection when optimal min_score > 0 in control_summary.tsv!
    sc_cs = _seal_synthetic_control_summary(
        tmp_path / "cs_nonzero_score",
        [
            (25, 0, 1.5000, 50.0000),    # c > 1%
            (28, 0, 0.3000, 20.0000),    # fdr_upper = 1.5% > 1%
            (25, 49, 0.1000, 45.0000),   # fdr_upper = 0.2222% <= 1%, beyond = 44.9449% -> WINNER (25, 49)!
            (30, 0, 0.1000, 30.0000),    # fdr_upper = 0.3333% <= 1%, beyond = 29.9299%
        ],
    )
    tt_sc_dir = tmp_path / "taxa_auto_score49"
    assert cli.main([
        "taxa-table", "--reports", str(reports_tsv), "--per-read",
        "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "core",
        "--rank", "S", "--min-hitlen", "auto", "--control-summary", str(sc_cs),
        "-o", str(tt_sc_dir),
    ]) == 0
    tt_sc_rec = manifest.verify(tt_sc_dir)
    assert (tt_sc_rec["min_hitlen"], tt_sc_rec["min_score"]) == (25, 49)

    # Explicit --min-score 0 with --min-hitlen auto pins min_score=0 -> picks (30, 0)
    tt_pin_dir = tmp_path / "taxa_auto_pinned0"
    assert cli.main([
        "taxa-table", "--reports", str(reports_tsv), "--per-read",
        "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "core",
        "--rank", "S", "--min-hitlen", "auto", "--min-score", "0", "--control-summary", str(sc_cs),
        "-o", str(tt_pin_dir),
    ]) == 0
    assert (manifest.verify(tt_pin_dir)["min_hitlen"], manifest.verify(tt_pin_dir)["min_score"]) == (30, 0)

    # 3) panel-taxonomy --classified --min-hitlen auto --control-summary osd_dna -> resolves (28, 0)
    d_panel = tmp_path / "panel"
    d_panel.mkdir()
    (d_panel / "panel.fa").write_text(">seqA\n" + "ACGT" * 50 + "\n>seqB\n" + "TGCA" * 50 + "\n")
    (d_panel / "seq2feature.tsv").write_text(f"sequence\tfeature_id\nseqA\tfA\nseqB\tfB\ndec\t{DECOY_PREFIX}h\n")
    (d_panel / "features.tsv").write_text("feature_id\tlabel\tparent_feature\nfA\tFA\tvirus\nfB\tFB\tvirus\n")
    (d_panel / "decoys.tsv").write_text("decoy_id\trole\n")
    manifest.seal(d_panel, ["panel.fa", "seq2feature.tsv", "features.tsv", "decoys.tsv"],
                  {"step": "panel-build", "panel_id": "pid_auto"}, name="provenance.json")
    fa_out = tmp_path / "panel_targets.fa"
    panel_taxonomy.write_fasta(d_panel, fa_out)
    ptx_cfr = tmp_path / "panel_targets.cfr.tsv"
    # seqA hitlen=40 >= 28 -> assigned; seqB hitlen=27 < 28 -> unclassified!
    ptx_cfr.write_text(
        CFR_HEADER
        + _cfr("pid_auto:seqA", 562, 100, 40, qlen=200)
        + _cfr("pid_auto:seqB", 562, 100, 27, qlen=200)
    )
    ptx_dir = tmp_path / "ptx_auto"
    assert cli.main([
        "panel-taxonomy", "--panel", str(d_panel), "--classified", str(ptx_cfr),
        "--nodes", str(nodes), "--names", str(names),
        "--min-hitlen", "auto", "--control-summary", str(dna_cs),
        "-o", str(ptx_dir),
    ]) == 0
    ptx_rec = manifest.verify(ptx_dir, required=["panel_taxonomy.tsv"])
    assert (ptx_rec["min_hitlen"], ptx_rec["min_score"]) == (28, 0)
    ptx_df = pd.read_csv(ptx_dir / "panel_taxonomy.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert ptx_df.loc["fA", "taxid"] == "562"
    assert ptx_df.loc["fB", "taxid"] == ""


def test_cli_run_resolves_auto_min_hitlen_from_cli_and_yaml(tmp_path, monkeypatch):
    from unclassified_meta import pipeline

    cohorts = _build_three_cohort_control_summaries(tmp_path)
    pilot_cs = cohorts["pilot"]   # resolves to (29, 0)

    fq = _write_fq_gz(tmp_path / "reads" / "S1.fastq.gz", [("r1", "ACGT" * 20)])
    cfr = tmp_path / "reads" / "S1.cfr.tsv"
    cfr.write_text(CFR_HEADER + _cfr("r1", 562, 100, 35))
    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text(
        f"sample\tr1\tclassifier_output\tclassifier\nS1\t{fq}\t{cfr}\tcentrifuger\n"
    )

    seen_cfgs: list[dict] = []

    def fake_pipeline_run(cfg: dict, samples: list) -> Path:
        seen_cfgs.append(cfg)
        od = Path(cfg["outdir"])
        od.mkdir(parents=True, exist_ok=True)
        rep = od / "report.html"
        rep.write_text("<html/>")
        return rep

    monkeypatch.setattr(pipeline, "run", fake_pipeline_run)

    out_cli = tmp_path / "run_cli_auto"
    assert cli.main([
        "run", "--samples", str(samples_tsv), "--domain", "environment",
        "--min-hitlen", "auto", "--control-summary", str(pilot_cs),
        "-o", str(out_cli),
    ]) == 0
    assert len(seen_cfgs) == 1
    assert (seen_cfgs[0]["min_hitlen"], seen_cfgs[0]["min_score"]) == (29, 0)
    assert seen_cfgs[0]["threshold_calibration"]["min_hitlen"] == 29

    # Also test via YAML config (`min_hitlen: auto` + `control_summary: ...`)
    cfg_yml = tmp_path / "run_auto.yaml"
    cfg_yml.write_text(yaml.safe_dump({
        "domain": "environment",
        "min_hitlen": "auto",
        "control_summary": str(cohorts["osd_rna"]),
    }))
    out_yml = tmp_path / "run_yml_auto"
    assert cli.main([
        "run", "-c", str(cfg_yml), "--samples", str(samples_tsv), "-o", str(out_yml),
    ]) == 0
    assert len(seen_cfgs) == 2
    assert (seen_cfgs[1]["min_hitlen"], seen_cfgs[1]["min_score"]) == (25, 0)


def test_classify_audit_multi_cohort_auto_thresholds_and_filtered_kreports(tmp_path):
    cohorts = _build_three_cohort_control_summaries(tmp_path)

    # Identical 4-read distribution in each cohort sample (hl = 30, 28, 26, 0) so per-cohort threshold differences
    # directly change classified_reads:
    # - pilot   (min_hitlen=29): only hl=30 passes -> 1 classified
    # - osd_dna (min_hitlen=28): hl=30,28 pass     -> 2 classified
    # - osd_rna (min_hitlen=25): hl=30,28,26 pass  -> 3 classified
    sample_rows = ["cohort\tsample\treport\n"]
    for coh, sname in (("pilot", "P1"), ("osd_dna", "D1"), ("osd_rna", "R1")):
        p = tmp_path / f"{sname}.cfr.tsv"
        p.write_text(
            CFR_HEADER
            + _cfr("r1", 562, 100, 30)
            + _cfr("r2", 562, 81, 28)
            + _cfr("r3", 562, 64, 26)
            + _cfr("r4", 0, 0, 0)
        )
        sample_rows.append(f"{coh}\t{sname}\t{p}\n")
    sheet = tmp_path / "all_reports.tsv"
    sheet.write_text("".join(sample_rows))

    quant_calls = tmp_path / "quant.log"
    fake_quant = _make_exe(
        tmp_path / "fake_quant",
        "#!/usr/bin/env python3\n"
        "import sys\n"
        f"open({str(quant_calls)!r}, 'a').write(' '.join(sys.argv[1:]) + '\\n')\n"
        "print('50.00\\t1\\t1\\tR\\t1\\troot')\n",
    )
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")

    audit_dir = tmp_path / "audit_multi_auto"
    rc = cli.main([
        "classify-audit",
        "--reports", str(sheet),
        "--min-hitlen", "auto",
        "--control-summary", f"pilot={cohorts['pilot']}",
        "--control-summary", f"osd_dna={cohorts['osd_dna']}",
        "--control-summary", f"osd_rna={cohorts['osd_rna']}",
        "--centrifuger-quant-bin", str(fake_quant),
        "--nodes", str(nodes),
        "--names", str(names),
        "-o", str(audit_dir),
    ])
    assert rc == 0

    rec = manifest.verify(
        audit_dir,
        required=[
            "classification_audit_by_sample.tsv",
            "classification_audit_summary.tsv",
            "AUDIT_REPORT.md",
            "kreports/pilot/P1.minlen29_minscore0.kreport",
            "kreports/osd_dna/D1.minlen28_minscore0.kreport",
            "kreports/osd_rna/R1.minlen25_minscore0.kreport",
        ],
    )
    assert rec["threshold_mode"] == "auto"
    assert rec["min_hitlen"] == "auto"
    assert rec["min_score"] == 0
    assert rec["threshold_calibration"]["pilot"]["min_hitlen"] == 29
    assert rec["threshold_calibration"]["osd_dna"]["min_hitlen"] == 28
    assert rec["threshold_calibration"]["osd_rna"]["min_hitlen"] == 25

    by_sample = pd.read_csv(audit_dir / "classification_audit_by_sample.tsv", sep="\t").set_index("sample")
    assert (int(by_sample.loc["P1", "min_hitlen"]), int(by_sample.loc["P1", "classified_reads"])) == (29, 1)
    assert (int(by_sample.loc["D1", "min_hitlen"]), int(by_sample.loc["D1", "classified_reads"])) == (28, 2)
    assert (int(by_sample.loc["R1", "min_hitlen"]), int(by_sample.loc["R1", "classified_reads"])) == (25, 3)

    summary = pd.read_csv(
        audit_dir / "classification_audit_summary.tsv", sep="\t", dtype=str, keep_default_na=False
    ).set_index("cohort")
    assert summary.loc["pilot", "min_hitlen"] == "29"
    assert summary.loc["osd_dna", "min_hitlen"] == "28"
    assert summary.loc["osd_rna", "min_hitlen"] == "25"
    assert summary.loc["ALL", "min_hitlen"] == "auto"
    assert int(summary.loc["ALL", "classified_reads"]) == 6

    qtxt = quant_calls.read_text()
    assert "--min-length 29 --min-score 0" in qtxt
    assert "--min-length 28 --min-score 0" in qtxt
    assert "--min-length 25 --min-score 0" in qtxt

    # Missing a cohort's control summary with --min-hitlen auto raises ValueError
    with pytest.raises(ValueError, match="no matching --control-summary"):
        classify_audit.run_classify_audit(
            sheet, tmp_path / "audit_missing_cohort",
            min_hitlen="auto",
            control_summaries=[f"pilot={cohorts['pilot']}"],
        )


# ---------------------------------------------------------------------------
# 3. full-pipeline config validation & Stage 2 automatic threshold calibration
# ---------------------------------------------------------------------------

def test_full_pipeline_config_validation_and_stage2_auto_calibration(tmp_path, monkeypatch):
    # Config validation checks
    cfg_auto = full_pipeline.load_full_config(None, {
        "domain": "environment",
        "mode": "dna",
        "classify": {"min_hitlen": "AUTO"},
    })
    assert cfg_auto["classify"]["min_hitlen"] == "auto"
    assert cfg_auto["classify"]["min_score"] is None

    cfg_auto_pinned = full_pipeline.load_full_config(None, {
        "domain": "environment",
        "mode": "dna",
        "classify": {"min_hitlen": "auto", "min_score": 16},
    })
    assert cfg_auto_pinned["classify"]["min_hitlen"] == "auto"
    assert cfg_auto_pinned["classify"]["min_score"] == 16

    with pytest.raises(ValueError, match="classify.min_hitlen"):
        full_pipeline.load_full_config(None, {"classify": {"min_hitlen": "invalid"}})
    with pytest.raises(ValueError, match="classify.min_hitlen"):
        full_pipeline.load_full_config(None, {"classify": {"min_hitlen": -5}})

    fq1 = _write_fq_gz(tmp_path / "raw" / "S1.fastq.gz", [(f"r{i}", "ACGT" * 20) for i in range(100)])
    fq2 = _write_fq_gz(tmp_path / "raw" / "S2.fastq.gz", [(f"r{i}", "TGCA" * 20) for i in range(100)])
    samples_sheet = tmp_path / "samples.tsv"
    samples_sheet.write_text(f"sample\tr1\nS1\t{fq1}\nS2\t{fq2}\n")

    # Starting at Stage 3 with min_hitlen: auto without Stage 2 or control_summary fails upfront
    cfg_no_cs = full_pipeline.load_full_config(None, {
        "domain": "environment",
        "mode": "dna",
        "from_stage": "assemble",
        "to_stage": "assemble",
        "outdir": str(tmp_path / "fp_fail"),
        "classify": {"min_hitlen": "auto"},
    })
    with pytest.raises(ValueError, match="control_summary"):
        full_pipeline._validate_full_config(cfg_no_cs, samples_path=samples_sheet)

    # End-to-end Stage 2 automatic calibration (control-reads -> classify-reads -> control-summary -> resolve)
    # Mock centrifuger inspects input FASTQ read IDs:
    # - CTRL_ reads: 5% hit at hl=24, 0.5% (0 reads out of 100, or 1/200=0.5% across 2 samples!) hit at hl=27, 0% at hl>=28
    # - Real reads:  80% hit at hl=35, 10% hit at hl=24 -> at hl=28: ctrl=0.0%, real=80.0%, fdr=0.0%, beyond=80.0%
    #   Wait: let's make hl=28 beat hl=27 via empirical FDR > 1% at hl=27 and real_beyond_chance higher at hl=28 than hl>=29!
    #   Across S1+S2 (200 real reads, 200 CTRL_ reads):
    #   - CTRL_ reads: per sample, i==0..1 (2 reads -> 2.0%) have hl=24; i==2 (1 read -> 1.0%) has hl=27; rest unclassified!
    #     -> total CTRL: hl<=24 has 3.0%, hl=25..27 has 1.0%, hl>=28 has 0.0%!
    #   - Real reads: per sample, i==0..49 (50 reads -> 50.0%) have hl=28 (so at hl=27: c=1.0%, r=50.0% -> fdr_upper=2.0% > 1.0% REJECTED!;
    #     at hl=28: c=0.0%, r=50.0% -> fdr_upper=0.0% <= 1.0%, beyond=50.0%; at hl>=29: r=30.0%, beyond=30.0% -> (28, 0) WINS UNIQUELY!)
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
                sys.stdout.write(f"{rid}\\ts1\\t562\\t49\\t0\\t27\\t80\\t1\\n")
            else:
                sys.stdout.write(f"{rid}\\tunclassified\\t0\\t0\\t0\\t0\\t80\\t0\\n")
        else:
            if idx < 20:
                sys.stdout.write(f"{rid}\\ts1\\t562\\t64\\t0\\t28\\t80\\t1\\n")
            elif idx < 50:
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

    fp_out = tmp_path / "fp_stage2_auto"
    yml = tmp_path / "fp_auto.yaml"
    yml.write_text(yaml.safe_dump({
        "domain": "environment",
        "mode": "dna",
        "from_stage": "classify",
        "to_stage": "classify",
        "outdir": str(fp_out),
        "threads": 2,
        "classify": {
            "centrifuger_db": str(db_prefix),
            "nodes": str(nodes),
            "names": str(names),
            "min_hitlen": "auto",
            "control_reads": "all",
        },
    }))
    assert cli.main(["full-pipeline", "-c", str(yml), "--samples", str(samples_sheet)]) == 0

    fp_rec = manifest.verify(fp_out, required=["config.full.used.yaml", "full_pipeline_summary.tsv"])
    manifest.verify(fp_out / "02_classify")
    manifest.verify(fp_out / "02_control_reads" / "control_reads")
    manifest.verify(fp_out / "02_control_classify")
    manifest.verify(fp_out / "02_control_summary")

    cal = fp_rec["threshold_calibration"]
    assert (cal["min_hitlen"], cal["min_score"]) == (28, 0)
    used_cfg = yaml.safe_load((fp_out / "config.full.used.yaml").read_text())
    assert (used_cfg["classify"]["min_hitlen"], used_cfg["classify"]["min_score"]) == (28, 0)

    sum_df = pd.read_csv(fp_out / "full_pipeline_summary.tsv", sep="\t")
    assert list(sum_df[sum_df["stage"] == "2_classify"]["step"]) == [
        "classify-reads", "control-reads", "control-classify", "control-summary"
    ]

    # Resuming Stage 3..4 on the same outdir (or passing precomputed classify.control_summary) forwards concrete (28, 0)
    forwarded_calls: list[list[str]] = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: forwarded_calls.append(list(argv)))

    # Write dummy Stage 4 quant counts.tsv path check not needed because _run_cli is spied
    cfg_resume = full_pipeline.load_full_config(None, {
        "domain": "environment",
        "mode": "dna",
        "from_stage": "assemble",
        "to_stage": "panel",
        "outdir": str(fp_out),
        "classify": {
            "centrifuger_db": str(db_prefix),
            "nodes": str(nodes),
            "names": str(names),
            "min_hitlen": "auto",
        },
        "panel": {"ranks": ["S"]},
    })
    full_pipeline.run_full_pipeline(
        cfg_resume,
        samples_path=fp_out / "02_classify" / "samplesheet.classified.tsv",
        reports_path=fp_out / "02_classify" / "reports.tsv",
    )
    for cmd_name in ("run", "panel-taxonomy", "taxa-table"):
        matching = [c for c in forwarded_calls if c[0] == cmd_name]
        assert matching, f"expected {cmd_name} invocation"
        for argv in matching:
            assert argv[argv.index("--min-hitlen") + 1] == "28"
            assert argv[argv.index("--min-score") + 1] == "0"
