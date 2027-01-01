"""Tests that catch mutations the earlier suite let through (#137). Reference values come from R 4.x."""
import os
import subprocess

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import bleed, control, da, em, manifest

P = [0.001, 0.01, 0.02, 0.04, 0.2]


def test_verify_refuses_manifest_that_does_not_list_a_required_file(tmp_path):
    (tmp_path / "a.tsv").write_text("x\n")
    (tmp_path / "b.tsv").write_text("y\n")
    manifest.seal(tmp_path, ["a.tsv"])
    manifest.verify(tmp_path, required=["a.tsv"])
    with pytest.raises(manifest.ManifestError, match="does not cover b.tsv"):
        manifest.verify(tmp_path, required=["a.tsv", "b.tsv"])


@pytest.mark.parametrize("method, expected", [
    ("BY", [0.01141667, 0.05708333, 0.07611111, 0.1141667, 0.4566667]),   # R p.adjust(p, "BY")
    ("holm", [0.005, 0.04, 0.06, 0.08, 0.2]),
    ("bonferroni", [0.005, 0.05, 0.1, 0.2, 1.0]),
])
def test_p_adjust_matches_r_reference_values(method, expected):
    assert da.p_adjust(P, method) == pytest.approx(expected, rel=1e-6)


def test_p_adjust_matches_live_r(rscript):
    methods = ["holm", "BH", "BY", "bonferroni", "none"]
    expr = (f"p <- c({','.join(map(str, P))}); "
            f"for (m in c({','.join(repr(m) for m in methods)})) cat(sprintf('%.17g', p.adjust(p, m)), '\\n')")
    out = subprocess.run([rscript, "-e", expr], capture_output=True, text=True, check=True).stdout.splitlines()
    for m, line in zip(methods, out):
        assert da.p_adjust(P, m) == pytest.approx([float(v) for v in line.split()], rel=1e-12), m


def _sealed_summary(folder, rows):
    folder.mkdir()
    pd.DataFrame(rows, columns=["min_hitlen", "min_score", "control_classified_pct", "real_classified_pct",
                                "empirical_fdr_upper_pct"]).to_csv(folder / "control_summary.tsv", sep="\t",
                                                                   index=False)
    manifest.seal(folder, ["control_summary.tsv"])
    return folder


def test_resolve_auto_thresholds_stored_fdr_column_wins_over_counts(tmp_path):
    # Rule since #137: the stored rounded empirical_fdr_upper_pct never wins; decisions and the reported value use
    # the exact recomputation 100*control/real. This old-format table (no control_pct_exact) is not rejected.
    # Cell hl=20 has exact FDR 5 % (stored 0.5 %), so it fails target_fdr_pct=1 and hl=30 (exact 0.625 %) wins.
    summ = _sealed_summary(tmp_path / "cs", [(20, 0, 0.5, 10.0, 0.5), (30, 0, 0.05, 8.0, 0.6255)])
    res = control.resolve_auto_thresholds(summ, target_pct=1.0, target_fdr_pct=1.0)
    assert (res["min_hitlen"], res["empirical_fdr_upper_pct"]) == (30, 0.625)
    res = control.resolve_auto_thresholds(summ, target_pct=0.1, target_fdr_pct=1.0)
    assert (res["min_hitlen"], res["empirical_fdr_upper_pct"]) == (30, 0.625)


def test_poisson_tail_and_quantile_match_r():
    assert bleed.poisson_sf(5, 10) == pytest.approx(0.970747311923039, rel=1e-12)       # 1 - ppois(4, 10)
    assert bleed.poisson_quantile(0.999, np.array([20000.0])).tolist() == [20438]       # qpois(0.999, 20000)
    # _gammp continued-fraction branch (x >= a + 1) against pgamma(x, a)
    assert bleed._gammp(3, 10) == pytest.approx(0.997230604284488, rel=1e-12)
    assert bleed._gammp(12.5, 30) == pytest.approx(0.999895445138685, rel=1e-12)


@pytest.mark.parametrize("z, expected", [(5, 5.73307975613218e-07), (8, 1.24425779597296e-15)])
def test_two_sided_p_large_df_matches_r_pt(z, expected):
    # 2 * pt(-z, 2e7); the plain normal tail differs by 1e-5 (z=5) to 5e-5 (z=8) relative
    assert em.two_sided_p(z, 2e7) == pytest.approx(expected, rel=1e-8)


@pytest.mark.skipif(os.name == "nt", reason="symlinks")
def test_remove_stale_does_not_delete_through_symlinked_nested_folder(tmp_path):
    out = tmp_path / "out"
    (out / "real_reports").mkdir(parents=True)
    victim = out / "real_reports" / "s1.txt"
    victim.write_text("keep me\n")
    (out / "reports").symlink_to(out / "real_reports", target_is_directory=True)
    manifest.remove_stale(out, {"reports/s1.txt": manifest.sha256(victim)}, keep=[])
    assert victim.exists()
