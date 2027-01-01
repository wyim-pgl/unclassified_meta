"""Regression tests for audit issues #126, #127, #135 (metagenomics_eval part) and #139 (bench/deploy part)."""
from __future__ import annotations

import io
import json
import logging
import math
import os
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from benchmarks.metagenomics_eval import adapters, plot_benchmark, score_benchmark
from unclassified_meta import config, manifest, refs
from unclassified_meta.classify import Classifier

ROOT = Path(__file__).resolve().parents[1]
SBATCH = ROOT / "benchmarks" / "metagenomics_eval" / "easymetagenome_compare.sbatch"


# ---------------------------------------------------------------- #126


def test_example_config_priority_includes_centrifuger():
    cfg = config.load_config(ROOT / "config" / "example_config.yaml")
    assert "centrifuger" in cfg["priority"]
    assert "MEGAHIT" not in (ROOT / "config" / "example_config.yaml").read_text().splitlines()[1]


def test_classify_warns_when_centrifuger_db_set_but_not_in_priority(tmp_path, caplog):
    cfg = config.load_config(None, {"priority": ["rrna"]})
    cfg["priority"] = []                      # run no layer; only the warning is under test
    cfg["references"]["centrifuger_db"] = ["/x/db"]
    contigs = tmp_path / "c.fa"
    contigs.write_text(">c1\nACGT\n")
    with caplog.at_level(logging.WARNING, logger="unclassified_meta"):
        Classifier(cfg, tmp_path / "w", 1).run(contigs)
    assert "centrifuger" in caplog.text and "not in priority" in caplog.text


# ---------------------------------------------------------------- #135 (metagenomics_eval)


def _truth(path: Path, rows: list[dict]) -> Path:
    base = {"rank": "S", "db_status": "in_db", "sister_taxid": "", "taxon_name": "x"}
    pd.DataFrame([{**base, **r} for r in rows]).to_csv(path, sep="\t", index=False)
    return path


def test_load_truth_context_rejects_duplicate_sample_taxon(tmp_path):
    tp = _truth(tmp_path / "truth.tsv", [
        {"sample": "S1", "taxon_id": "562", "true_read_pairs": 10},
        {"sample": "S1", "taxon_id": "562", "true_read_pairs": 20},
    ])
    with pytest.raises(ValueError, match="duplicate"):
        adapters.load_truth_context(tp)


def test_count_ratios_are_nan_when_true_counts_sum_to_zero(tmp_path):
    ctx = adapters.load_truth_context(_truth(tmp_path / "truth.tsv", [
        {"sample": "S1", "taxon_id": "562", "true_read_pairs": 0},
    ]))
    meta = pd.DataFrame([{"feature_key": "562", "raw_feature_ids": "562", "taxon_id": "562", "label": "x",
                          "rank": "S", "source": "t", "identity_class": "taxon", "match_rule": "exact_taxid"}])
    prof = adapters.MethodProfile(
        method="over", rank="S", samples=["S1"],
        counts=pd.DataFrame({"S1": [50.0]}, index=["562"]),
        proportions=pd.DataFrame({"S1": [1.0]}, index=["562"]),
        feature_meta=meta,
    )
    _, per_sample, _ = score_benchmark.score_profile(prof, ctx)
    row = per_sample.iloc[0]
    assert math.isnan(row["count_rel_l1"])            # was 0.0 = "perfect" despite 50 false reads
    assert math.isnan(row["assigned_microbial_ratio"])


def test_metaphlan_empty_taxid_tail_falls_back_to_label(tmp_path):
    table = tmp_path / "merged.tsv"
    table.write_text(
        "#mpa_vJun23\n"
        "clade_name\tclade_taxid\tS1\n"
        "k__Bacteria|o__Eubacteriales|s__GGB1_SGB1\t2|1239|186801|186802|||\t40.0\n"
        "k__Bacteria|o__Eubacteriales|s__GGB2_SGB2\t2|1239|186801|186802|||\t60.0\n"
    )
    prof = adapters.parse_metaphlan4(table, rank="S")
    raw = prof.proportions
    assert len(raw) == 2                               # two unknown SGB species stay separate
    assert "186802" not in set(prof.feature_meta.get("taxon_id", pd.Series(dtype=str)).astype(str))


def test_score_benchmark_cli_drops_ignored_taxonomy_options(tmp_path):
    with pytest.raises(SystemExit):
        score_benchmark.main(["--truth", "t.tsv", "-o", str(tmp_path), "--taxonomy-nodes", "n.dmp"])


# ---------------------------------------------------------------- #139


def test_plot_resources_labels_missing_wall_time_na(tmp_path, monkeypatch):
    seen = {}

    def fake_save(fig, stem):
        seen["texts"] = [t.get_text() for t in fig.axes[0].texts]
        plot_benchmark.plt.close(fig)
        return []

    monkeypatch.setattr(plot_benchmark, "_save_fig", fake_save)
    df = pd.DataFrame({"method": ["a", "b"], "wall_s": [float("nan"), 3.0], "peak_rss_mb": [10.0, 20.0]})
    plot_benchmark.plot_resources(df, tmp_path)
    assert seen["texts"] == ["NA"]


def test_refs_download_records_size_and_sha256(tmp_path, monkeypatch):
    payload = b">v1\nACGT\n"

    class Resp(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    monkeypatch.setattr(refs.urllib.request, "urlopen", lambda req, timeout=0: Resp(payload))
    dest = refs.download("https://example.invalid/x.fa", tmp_path / "x.fa", is_gzip=False)
    rec = json.loads((tmp_path / "x.fa.release.json").read_text())
    assert rec["bytes"] == len(payload)
    assert rec["sha256"] == manifest.sha256(dest)


def _run_sbatch(tmp_path: Path, code_dir: Path, **extra: str) -> subprocess.CompletedProcess[str]:
    env = {k: v for k, v in os.environ.items() if not k.endswith("_DB")}
    env.update({"CODE_DIR": str(code_dir), "SAMPLESHEET": str(tmp_path / "s.tsv"),
                "OUTDIR": str(tmp_path / "out"), "UM_BIN": str(tmp_path / "empty_bin"),
                "EASY_BIN": str(tmp_path / "empty_bin"), "PATH": "/usr/bin:/bin", **extra})
    return subprocess.run(["bash", str(SBATCH)], env=env, capture_output=True, text=True)


def test_easymetagenome_sbatch_refuses_unsealed_code_copy(tmp_path):
    code = tmp_path / "code"
    code.mkdir()
    res = _run_sbatch(tmp_path, code)                  # no COMMIT
    assert res.returncode != 0 and "sealed code copy" in res.stderr
    (code / "COMMIT").write_text("abc\n")
    (code / ".sync_code_copy.lock").mkdir()
    res = _run_sbatch(tmp_path, code)
    assert res.returncode != 0 and "sealed code copy" in res.stderr


def test_easymetagenome_sbatch_fails_when_db_set_but_tool_missing(tmp_path):
    code = tmp_path / "code"
    code.mkdir()
    (code / "COMMIT").write_text("abc\n")
    res = _run_sbatch(tmp_path, code, METAPHLAN_DB=str(tmp_path))
    assert res.returncode != 0 and "METAPHLAN_DB is set but 'metaphlan'" in res.stderr
    assert not (tmp_path / "out").exists()             # fails before any work


def test_easymetagenome_sbatch_slurm_logs_do_not_need_logs_dir():
    lines = [ln for ln in SBATCH.read_text().splitlines() if ln.startswith(("#SBATCH --output", "#SBATCH --error"))]
    assert lines and all("logs/" not in ln for ln in lines)


def test_sim_sbatch_has_no_short_time_limit_or_home_env_fallback():
    text = (ROOT / "benchmarks" / "sim_structural_zero" / "submit_full_sim.sbatch").read_text()
    assert "#SBATCH --time" not in text
    assert 'ENV_ROOT="${ENV_ROOT:-/home/' not in text


def test_domain_repro_records_commit_file_or_describe():
    text = (ROOT / "benchmarks" / "domain_repro" / "run_domain_repro.sh").read_text()
    assert '"${REPO_ROOT}/COMMIT"' in text and "describe --always --dirty" in text
    assert "rev-parse HEAD" not in text


def test_pyproject_declares_numpy():
    text = (ROOT / "pyproject.toml").read_text()
    deps = next(ln for ln in text.splitlines() if ln.startswith("dependencies"))
    assert '"numpy' in deps
