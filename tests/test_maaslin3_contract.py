"""Exercise the MaAsLin 3 median contrast with the installed upstream package."""
import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import da, robustness as rb


def _has_package(exe, package):
    return bool(exe) and subprocess.run(
        [exe, "--vanilla", "-e", f'quit(status = !requireNamespace("{package}", quietly=TRUE))'],
        capture_output=True).returncode == 0


@pytest.fixture(scope="module")
def rscript():
    exe = os.environ.get("UNCLASSIFIED_META_RSCRIPT") or shutil.which("Rscript")
    if _has_package(exe, "maaslin3"):
        return exe
    message = "MaAsLin 3 is required. Follow the optional R environment instructions in README.md."
    if os.environ.get("UNCLASSIFIED_META_REQUIRE_MAASLIN3") == "1":
        pytest.fail(message)
    pytest.skip(message)


@pytest.fixture
def tables(tmp_path):
    samples = [f"s{i}" for i in range(12)]
    rng = np.random.default_rng(402)
    # Most features rise threefold in raw counts. The target rises more slowly,
    # but its share still rises because the most abundant feature falls.
    fold = np.array([0.05, 1.5, 3, 3.1, 3.2, 3.3, 3.4, 3.5])
    means = np.array([1000, 100, 90, 70, 80, 65, 110, 95])
    counts = pd.DataFrame(np.column_stack([rng.poisson(means * (fold if i >= 6 else 1))
                                           for i in range(12)]), columns=samples,
                          index=["falling", "target", *(f"rising{i}" for i in range(6))])
    counts.index.name = "feature_id"
    counts.to_csv(tmp_path / "counts.tsv", sep="\t")
    pd.DataFrame({"sample": samples, "group": ["ctrl"] * 6 + ["trt"] * 6}).to_csv(
        tmp_path / "metadata.tsv", sep="\t", index=False)
    return counts


def run_fit(rscript, tmp_path, *options):
    out = tmp_path / "fit"
    proc = subprocess.run([rscript, str(rb.SCRIPTS["maaslin3"]), "--counts", str(tmp_path / "counts.tsv"),
                    "--metadata", str(tmp_path / "metadata.tsv"), "--group", "group", "--reference-level", "ctrl",
                    "--outdir", str(out), *options], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return pd.read_csv(out / "results.tsv", sep="\t").set_index("feature_id")


def test_real_maaslin3_threshold_is_applied_before_normalizing(rscript, tmp_path, tables):
    tables.loc["below"] = 0.75
    tables.to_csv(tmp_path / "counts.tsv", sep="\t")
    out = run_fit(rscript, tmp_path, "--zero-threshold", "1")
    assert set(out.index) == set(tables.index) - {"below"}
    assert out["effect"].notna().any()


def test_real_maaslin3_direction_is_the_tested_median_contrast(rscript, tmp_path, tables):
    out = run_fit(rscript, tmp_path)
    log_prop = np.log2(tables.div(tables.sum(axis=0), axis=1))
    diffs = log_prop.iloc[:, 6:].mean(axis=1) - log_prop.iloc[:, :6].mean(axis=1)
    assert diffs["target"] > 0
    expected = diffs["target"] - np.median(diffs)
    assert expected < 0
    assert out.loc["target", "effect"] == pytest.approx(expected)


@pytest.mark.parametrize("adjust", ["none", "fdr"])
def test_real_maaslin3_adjusts_abundance_tests_with_requested_method(rscript, tmp_path, tables, adjust):
    out = run_fit(rscript, tmp_path, "--p-adjust", adjust)
    p = out["p"].dropna()
    assert len(p) >= 2
    np.testing.assert_allclose(out.loc[p.index, "q"], da.p_adjust(p.to_numpy(), adjust))


def test_real_maaslin3_uncertainty_requires_contrast_variance(rscript, tmp_path, tables):
    out = run_fit(rscript, tmp_path)
    assert out["p"].notna().any()
    assert out[["se", "ci_low", "ci_high", "stat"]].isna().all().all()
    assert "contrast variance" in out["effect_definition"].iloc[0]


def test_real_maaslin3_missing_median_has_no_direction(rscript, tmp_path, tables):
    # Matched groups with exactly the same abundance distributions. Every raw p
    # exceeds the package's 0.95 cutoff for estimating the median coefficient.
    tables.iloc[:, 6:] = tables.iloc[:, :6].to_numpy()
    tables.to_csv(tmp_path / "counts.tsv", sep="\t")
    out = run_fit(rscript, tmp_path)
    raw = pd.read_csv(tmp_path / "fit" / "maaslin3_all_results.tsv", sep="\t")
    ab = raw[raw["model"] == "abundance"]
    assert ab["coef"].notna().any() and ab["null_hypothesis"].isna().all()
    assert out[["effect", "p", "q", "stat", "se", "ci_low", "ci_high"]].isna().all().all()


@pytest.mark.parametrize("method", ["ancombc2", "aldex2", "linda", "maaslin3"])
def test_four_real_methods_accept_r_p_adjust_methods(method, request, tmp_path):
    # Only the MaAsLin 3 case needs the optional package; the core three run in the environment-r.yml environment.
    if method == "maaslin3":
        rscript = request.getfixturevalue("rscript")
    else:
        rscript = os.environ.get("UNCLASSIFIED_META_RSCRIPT") or shutil.which("Rscript")
        if not _has_package(rscript, rb.R_PACKAGES[method]):
            pytest.skip(f"R package {rb.R_PACKAGES[method]} not available")
    # Run all settings in one R session per package to avoid repeated load costs.
    methods = subprocess.check_output([rscript, "--vanilla", "-e",
                                       'cat(p.adjust.methods, sep="\\n")'], text=True).splitlines()
    rng = np.random.default_rng(20)
    samples = [f"s{i}" for i in range(16)]
    counts = pd.DataFrame(rng.poisson(50, (30, 16)), columns=samples, index=[f"f{i}" for i in range(30)])
    counts.iloc[:4, 8:] *= 3
    counts.index.name = "feature_id"
    counts.to_csv(tmp_path / "counts.tsv", sep="\t")
    pd.DataFrame({"feature_id": counts.index}).to_csv(tmp_path / "features.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": samples, "group": ["a"] * 8 + ["b"] * 8}).to_csv(
        tmp_path / "meta.tsv", sep="\t", index=False)
    jobs = [dict(job_id=m, outdir=str(tmp_path / m), counts=str(tmp_path / "counts.tsv"),
                 metadata=str(tmp_path / "meta.tsv"), features=str(tmp_path / "features.tsv"),
                 group="group", reference_level="a", p_adjust=m, mc_samples=8) for m in methods]
    proc, outcomes = da.run_r_batch(rscript, rb.SCRIPTS[method], tmp_path / "batch.tsv", jobs)
    assert proc.returncode == 0, proc.stderr
    assert set(outcomes) == set(methods)
    assert all(status == "ok" for status, _ in outcomes.values()), outcomes
