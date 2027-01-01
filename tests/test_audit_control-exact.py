"""control.py exact thresholds (#137) and the seeded --max-real-reads-per-file subsample (#129)."""
from __future__ import annotations

import json
from fractions import Fraction

import pandas as pd
import pytest

from unclassified_meta import control, manifest


def _cfr(path, reads):
    """reads: [(read ID, classified?), ...] as Centrifuger per-read lines (score 100, hit length 30)."""
    lines = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"]
    for rid, hit in reads:
        lines.append(f"{rid}\tNC_1\t562\t100\t0\t30\t150\t1\n" if hit else f"{rid}\tunclassified\t0\t0\t0\t0\t150\t1\n")
    path.write_text("".join(lines))
    return path


def _sealed(folder, df):
    folder.mkdir()
    df.to_csv(folder / "control_summary.tsv", sep="\t", index=False)
    manifest.seal(folder, ["control_summary.tsv"])
    return folder


def _current_format_table():
    # control 0.5 % (exact 1/2), real 10 % from counts -> exact FDR 5 %, beyond = 100*(9.5)/99.5
    return pd.DataFrame([
        {"min_hitlen": 20, "min_score": 0, "control_reads": 200, "control_classified": 1,
         "control_classified_pct": 0.5, "control_pct_exact": "1/2", "real_reads": 100, "real_classified": 10,
         "real_classified_pct": 10.0, "real_beyond_chance_pct": 9.5477, "empirical_fdr_upper_pct": 5.0},
        {"min_hitlen": 30, "min_score": 0, "control_reads": 200, "control_classified": 0,
         "control_classified_pct": 0.05, "control_pct_exact": "1/20", "real_reads": 100, "real_classified": 8,
         "real_classified_pct": 8.0, "real_beyond_chance_pct": 7.954, "empirical_fdr_upper_pct": 0.625},
    ])


def test_current_format_consistent_table_resolves_from_exact_values(tmp_path):
    res = control.resolve_auto_thresholds(_sealed(tmp_path / "cs", _current_format_table()), target_fdr_pct=1.0)
    assert (res["min_hitlen"], res["empirical_fdr_upper_pct"]) == (30, 0.625)


def test_current_format_stored_value_differing_from_exact_raises_with_a_table(tmp_path):
    df = _current_format_table()
    df.loc[0, "empirical_fdr_upper_pct"] = 0.5        # exact 5 %: would let hl=20 pass target_fdr_pct=1
    with pytest.raises(ValueError, match="exact recomputation") as e:
        control.resolve_auto_thresholds(_sealed(tmp_path / "cs", df), target_fdr_pct=1.0)
    msg = str(e.value)
    assert "min_hitlen\tmin_score\tcolumn\tstored\texact" in msg
    assert "20\t0\tempirical_fdr_upper_pct\t0.5000\t5.0000" in msg
    assert "30\t0" not in msg


def _paired_inputs(tmp_path):
    # A: control 0 % chance hits, 1000 real reads (first half classified); B: control 100 %, 10 real reads.
    a_c = _cfr(tmp_path / "A_ctrl.cfr.tsv", [(f"CTRL_a{i}", False) for i in range(100)])
    b_c = _cfr(tmp_path / "B_ctrl.cfr.tsv", [(f"CTRL_b{i}", True) for i in range(100)])
    a_r = _cfr(tmp_path / "A.cfr.tsv", [(f"a{i}", i < 500) for i in range(1000)])
    b_r = _cfr(tmp_path / "B.cfr.tsv", [(f"b{i}", True) for i in range(10)])
    return [a_c, b_c], [a_r, b_r]


def test_subsample_keeps_true_read_counts_as_depth_weights(tmp_path):
    ctrl, real = _paired_inputs(tmp_path)
    df = control.summarise(ctrl, tmp_path / "o", real_per_read=real, max_real_reads_per_file=20,
                           scores=(0,), hitlens=(0,))
    r = df.iloc[0]
    # weights 1000 and 10 (true counts), not 20 and 10 (subsample sizes)
    assert Fraction(r["control_pct_exact"]) == Fraction(100 * 10, 1010)
    rec = json.loads((tmp_path / "o" / manifest.NAME).read_text())
    assert (rec["seed"], rec["max_real_reads_per_file"], rec["real_reads_total"]) == (11, 20, 1010)


def test_subsample_is_seeded_random_not_the_head_of_the_file(tmp_path):
    ctrl, real = _paired_inputs(tmp_path)
    kw = dict(real_per_read=real, max_real_reads_per_file=100, scores=(0,), hitlens=(0,))
    d1 = control.summarise(ctrl, tmp_path / "o1", **kw).iloc[0]
    d2 = control.summarise(ctrl, tmp_path / "o2", **kw).iloc[0]
    d3 = control.summarise(ctrl, tmp_path / "o3", seed=12345, **kw).iloc[0]
    assert d1["real_pct_exact"] == d2["real_pct_exact"]           # same seed, same result
    # A's head is all classified (rate 100 %); a uniform subsample of A is near 50 %
    a_rate = (Fraction(d1["real_pct_exact"]) * 1010 - 100 * 10) / 1000
    assert 30 < a_rate < 70
    assert d3["real_pct_exact"] != d1["real_pct_exact"]


def test_default_counts_every_real_read(tmp_path):
    ctrl, real = _paired_inputs(tmp_path)
    r = control.summarise(ctrl, tmp_path / "o", real_per_read=real, scores=(0,), hitlens=(0,)).iloc[0]
    assert (r["real_reads"], r["real_classified"]) == (1010, 510)
    assert "real_pct_exact" not in r.index


def test_subsample_bloom_suspects_that_are_distinct_pass(tmp_path, monkeypatch):
    monkeypatch.setattr(control, "_BLOOM_BYTES", 1)
    ctrl = _cfr(tmp_path / "S_ctrl.cfr.tsv", [(f"CTRL_{i}", True) for i in range(50)])
    real = _cfr(tmp_path / "S.cfr.tsv", [(f"r{i}", True) for i in range(80)])
    df = control.summarise([ctrl], tmp_path / "o", real_per_read=[real], max_real_reads_per_file=50)
    assert int(df["real_reads"].iloc[0]) == 50
