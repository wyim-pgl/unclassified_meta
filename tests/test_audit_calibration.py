"""Audit fixes: control-summary pairing (#122), control-summary speed/memory (#129), native audit error order (#139)."""
from __future__ import annotations

import random
from bisect import bisect_right

import pandas as pd
import pytest

from unclassified_meta import classify_audit, control, native


def _cfr(path, reads):
    """reads: [(read ID, [(score, hitlen), ...]), ...]; no hits = one unclassified line."""
    lines = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"]
    for rid, hits in reads:
        if not hits:
            lines.append(f"{rid}\tunclassified\t0\t0\t0\t0\t150\t1\n")
        for sc, hl in hits:
            lines.append(f"{rid}\tNC_1\t562\t{sc}\t0\t{hl}\t150\t{len(hits)}\n")
    path.write_text("".join(lines))
    return path


def test_control_summary_does_not_depend_on_real_file_order_when_stems_differ(tmp_path):
    # A_ctrl hits 10% of its control reads, B_ctrl none; the real files have names that do not match the control stems.
    a_ctrl = _cfr(tmp_path / "A_ctrl.cfr.tsv", [(f"CTRL_a{i}", [(100, 30)] if i % 10 == 0 else []) for i in range(100)])
    b_ctrl = _cfr(tmp_path / "B_ctrl.cfr.tsv", [(f"CTRL_b{i}", []) for i in range(100)])
    x_real = _cfr(tmp_path / "X.cfr.tsv", [(f"x{i}", [(100, 30)]) for i in range(10)])
    y_real = _cfr(tmp_path / "Y.cfr.tsv", [(f"y{i}", [(100, 30)] if i % 2 else []) for i in range(1000)])

    one = control.summarise([a_ctrl, b_ctrl], tmp_path / "o1", real_per_read=[x_real, y_real])
    two = control.summarise([a_ctrl, b_ctrl], tmp_path / "o2", real_per_read=[y_real, x_real])

    pd.testing.assert_frame_equal(one, two)
    assert one.loc[one["min_score"] == 0, "control_classified_pct"].iloc[0] == 5.0      # pooled: 10 of 200


def test_control_summary_still_pairs_files_by_stem(tmp_path):
    a_ctrl = _cfr(tmp_path / "A_ctrl.cfr.tsv", [(f"CTRL_a{i}", [(100, 30)] if i % 10 == 0 else []) for i in range(100)])
    b_ctrl = _cfr(tmp_path / "B_ctrl.cfr.tsv", [(f"CTRL_b{i}", []) for i in range(100)])
    a_real = _cfr(tmp_path / "A.cfr.tsv", [(f"a{i}", [(100, 30)]) for i in range(10)])
    b_real = _cfr(tmp_path / "B.cfr.tsv", [(f"b{i}", []) for i in range(990)])
    df = control.summarise([a_ctrl, b_ctrl], tmp_path / "o", real_per_read=[b_real, a_real])
    # weighted by real reads: 10/1000 * 10% + 990/1000 * 0% = 0.1%
    assert df.loc[df["min_score"] == 0, "control_classified_pct"].iloc[0] == 0.1


def _reference_cells(scores, hitlens, reads):
    """The previous _Grid.add, cell by cell."""
    scores, hitlens = sorted(set(scores)), sorted(set(hitlens))
    cell = [[0] * (len(scores) + 1) for _ in hitlens]
    for hits in reads:
        for i, h in enumerate(hitlens):
            best = max((s for s, hl in hits if hl >= h), default=None)
            if best is not None:
                cell[i][bisect_right(scores, best)] += 1
    return cell


def test_grid_add_one_pass_matches_per_cutoff_maximum():
    rng = random.Random(7)
    reads = [[(rng.choice([0, 10, 16, 49, 100, 250, 400]), rng.randint(0, 45)) for _ in range(rng.randint(0, 5))]
             for _ in range(3000)]
    g = control._Grid(control.SCORE_GRID, control.HITLEN_AUTO_GRID)
    for hits in reads:
        g.add(hits)
    assert g.n == len(reads)
    assert g.cell == _reference_cells(control.SCORE_GRID, control.HITLEN_AUTO_GRID, reads)


def test_duplicate_check_uses_a_fixed_bloom_filter_and_an_exact_second_pass(tmp_path, monkeypatch):
    monkeypatch.setattr(control, "_BLOOM_BYTES", 1)        # 8 bits: almost every read is a Bloom suspect
    ctrl = _cfr(tmp_path / "S_ctrl.cfr.tsv", [(f"CTRL_{i}", [(100, 30)]) for i in range(50)])
    real = _cfr(tmp_path / "S.cfr.tsv", [(f"r{i}", [(100, 30)]) for i in range(50)] + [("r3", [(100, 30)])])

    # the subsample reads the whole file (true read count, #129), so the repeat after the cap is found too
    with pytest.raises(ValueError, match="read r3 occurs in separated blocks"):
        control.summarise([ctrl], tmp_path / "o1", real_per_read=[real], max_real_reads_per_file=50)
    with pytest.raises(ValueError, match="read r3 occurs in separated blocks"):
        control.summarise([ctrl], tmp_path / "o2", real_per_read=[real])
    bad_ctrl = _cfr(tmp_path / "T_ctrl.cfr.tsv", [(f"CTRL_{i}", []) for i in range(20)] + [("CTRL_4", [])])
    with pytest.raises(ValueError, match="read CTRL_4 occurs in separated blocks"):
        control.summarise([bad_ctrl], tmp_path / "o3")


def test_native_and_python_audit_report_the_first_pass_error_before_a_duplicate(tmp_path, monkeypatch):
    if not native.enabled() or native.find("um-fragments") is None:
        pytest.skip("um-fragments is not built (cargo build --release --manifest-path native/Cargo.toml)")
    report = tmp_path / "dup_then_bad.cfr.tsv"
    report.write_text("r1\tNC_1\t562\t100\t0\t30\n"
                      "r2\tNC_1\t562\t100\t0\t30\n"
                      "r1\tNC_1\t562\t100\t0\t30\n"
                      "r3\tNC_1\t562\tbad_float\t0\t30\n")
    job = {"cohort": "c", "sample": "s", "report": report, "min_hitlen": 25, "min_score": 0,
           "fallback_taxids": set(), "quant_cfg": None}
    errors = {}
    for switch in ("0", "1"):
        monkeypatch.setenv(native.ENV_SWITCH, switch)
        with pytest.raises(ValueError) as exc:
            classify_audit._audit_one_sample(job)
        errors[switch] = str(exc.value)
    assert errors["0"] == errors["1"] == "could not convert string to float: 'bad_float'"
