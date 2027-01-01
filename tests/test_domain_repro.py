"""Tests for 4-domain config presets, public dataset registry, and repro_audit.py."""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from unclassified_meta import bleed, detection, full_pipeline, manifest, robustness

REPO_ROOT = Path(__file__).resolve().parents[1]
DOMAINS_DIR = REPO_ROOT / "configs" / "domains"
BENCH_DIR = REPO_ROOT / "benchmarks" / "domain_repro"
REPRO_AUDIT_PY = BENCH_DIR / "repro_audit.py"
PAIRED_MARKER_PY = BENCH_DIR / "paired_marker_eval.py"
RUN_REPRO_SH = BENCH_DIR / "run_domain_repro.sh"
PUBLIC_DATASETS_TSV = BENCH_DIR / "public_datasets.tsv"


def _load_script_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _seal_files(folder: Path, producer: str, files_content: dict[str, str], record: dict, name: str = manifest.NAME) -> Path:
    manifest.begin(folder, producer, name=name)
    for rel, content in files_content.items():
        p = folder / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
    manifest.seal(folder, list(files_content.keys()), record, name=name)
    return folder


# ---------------------------------------------------------------------------
# 1. Domain YAML configs & public dataset registry + runner dry-run
# ---------------------------------------------------------------------------

def test_four_domain_yaml_configs_load_and_match_invariants():
    expected = {
        "plant": {"mode": "rna", "drop_lineage": "Viridiplantae,Metazoa", "host_required": True},
        "human": {"mode": "dna", "drop_lineage": "Metazoa", "host_required": True},
        "animal": {"mode": "dna", "drop_lineage": "Metazoa", "host_required": True},
        "environment": {"mode": "dna", "drop_lineage": "", "host_required": False},
    }
    default_keys = set(full_pipeline.DEFAULT_FULL_CONFIG.keys())
    for dom, exp in expected.items():
        cfg_path = DOMAINS_DIR / f"{dom}.yaml"
        assert cfg_path.is_file(), f"missing domain config: {cfg_path}"
        raw = yaml.safe_load(cfg_path.read_text())
        assert set(raw.keys()) == default_keys
        for sec in ("preprocess", "classify", "assemble", "panel", "stats"):
            assert set(raw[sec].keys()) == set(full_pipeline.DEFAULT_FULL_CONFIG[sec].keys())
        assert set(raw["assemble"]["references"].keys()) == set(
            full_pipeline.DEFAULT_FULL_CONFIG["assemble"]["references"].keys()
        )

        cfg = full_pipeline.load_full_config(cfg_path)
        assert cfg["domain"] == dom
        assert cfg["mode"] == exp["mode"]
        assert cfg["panel"]["drop_lineage"] == exp["drop_lineage"]
        assert cfg["stats"]["p_adjust"] == "BH"
        assert cfg["stats"]["struc_zero"] is True
        assert cfg["stats"]["neg_lb"] is False

        if dom == "environment":
            assert cfg["preprocess"]["host_index"] is None
            assert cfg["assemble"]["references"]["host"] == []
            # Must pass Stage 1 upfront validation without a host_index
            env_cfg = full_pipeline.load_full_config(cfg_path, {"to_stage": "preprocess"})
            # Only samples_path check should stand between it and running
            with pytest.raises(ValueError, match="requires --samples"):
                full_pipeline.run_full_pipeline(env_cfg)
        else:
            # Non-environment domains require host_index when Stage 1 runs with samples
            req_cfg = full_pipeline.load_full_config(cfg_path, {"to_stage": "preprocess"})
            with pytest.raises(ValueError, match="host_index"):
                full_pipeline.run_full_pipeline(req_cfg, samples_path="dummy_samples.tsv")


def test_public_datasets_registry_and_runner_dry_run(tmp_path):
    assert PUBLIC_DATASETS_TSV.is_file()
    df = pd.read_csv(PUBLIC_DATASETS_TSV, sep="\t", dtype=str, keep_default_na=False)
    assert set(df["domain"]) == {"human", "animal", "plant", "environment"}
    assert (df["dataset_id"].str.contains("zymo", case=False)).any()
    assert ((df["domain"] == "plant") & (df["mode"] == "rna")).any()
    for tpl in df["config_template"]:
        assert (REPO_ROOT / tpl).is_file(), f"missing template referenced in public_datasets.tsv: {tpl}"

    # Host-free environment dry-run succeeds without --host-index
    res = subprocess.run(
        [
            "bash",
            str(RUN_REPRO_SH),
            "--domain", "environment",
            "--mode", "dna",
            "--samples", str(tmp_path / "samples.tsv"),
            "--metadata", str(tmp_path / "meta.tsv"),
            "--group", "distribution",
            "--core-db", str(tmp_path / "cfr_db"),
            "--nodes", str(tmp_path / "nodes.dmp"),
            "--names", str(tmp_path / "names.dmp"),
            "--outdir", str(tmp_path / "env_out"),
            "--dry-run",
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr
    assert "EasyMetagenome" in res.stdout
    assert "repro_audit.py" in res.stdout

    # Human domain dry-run without --host-index must fail cleanly
    bad = subprocess.run(
        [
            "bash",
            str(RUN_REPRO_SH),
            "--domain", "human",
            "--samples", str(tmp_path / "samples.tsv"),
            "--metadata", str(tmp_path / "meta.tsv"),
            "--group", "diagnosis",
            "--core-db", str(tmp_path / "cfr_db"),
            "--nodes", str(tmp_path / "nodes.dmp"),
            "--names", str(tmp_path / "names.dmp"),
            "--outdir", str(tmp_path / "human_out"),
            "--dry-run",
        ],
        capture_output=True,
        text=True,
    )
    assert bad.returncode != 0
    assert "--host-index is required" in bad.stderr


# ---------------------------------------------------------------------------
# 2. repro_audit.py tests
# ---------------------------------------------------------------------------

def _build_clean_mock_full_pipeline(root: Path) -> Path:
    """Create a realistic sealed 5-stage full-pipeline output tree."""
    cfg = full_pipeline.load_full_config(
        DOMAINS_DIR / "plant.yaml",
        {
            "outdir": str(root),
            "preprocess": {"host_index": "/ref/host"},
            "classify": {"centrifuger_db": "/ref/cfr", "nodes": "/ref/nodes.dmp", "names": "/ref/names.dmp"},
            "panel": {"ranks": ["S"], "imputations": 2},
            "stats": {"metadata": "/tmp/meta.tsv", "group": "condition", "unit": "plant"},
        },
    )

    d_pre = _seal_files(
        root / "01_preprocess",
        "preprocess",
        {"samplesheet.clean.tsv": "sample\tr1\nS1\t/tmp/s1.fq.gz\n", "preprocess_summary.tsv": "sample\tclean_reads\nS1\t100\n"},
        {"step": "preprocess", "mode": "rna", "domain": "plant"},
    )
    d_cls = _seal_files(
        root / "02_classify",
        "classify-reads",
        {"samplesheet.classified.tsv": "sample\tr1\tclassifier_output\tclassifier\nS1\t/tmp/s1.fq.gz\t/tmp/s1.cfr\tcentrifuger\n",
         "reports.tsv": "sample\treport\nS1\t/tmp/s1.cfr\n"},
        {"step": "classify-reads"},
    )
    d_run = _seal_files(
        root / "03_run",
        "run",
        {
            "config.used.yaml": "mode: rna\ndomain: plant\n",
            "references.used.json": '{"refs_version": {"refseq_viral": "230"}}\n',
            "tables/input_summary.tsv": "sample\ttotal_reads\tunclassified_reads\nS1\t100\t20\n",
        },
        {"step": "run", "version": "0.1.0"},
    )
    _seal_files(
        d_run / "unclassified_reads",
        "extract",
        {"S1.fastq.gz": "fake_gz"},
        {"step": "extract", "samples": ["S1"]},
    )
    d_panel = _seal_files(
        root / "04_panel",
        "panel-build",
        {
            "panel.fa": ">c1\nACGT\n",
            "features.tsv": "feature_id\tlabel\nfeat1\tVirusA\n",
            "seq2feature.tsv": "sequence\tfeature_id\nc1\tfeat1\n",
            "decoys.tsv": "decoy_id\trole\n",
            "index/panel.1.bt2": "bt2",
        },
        {"unclassified_meta_version": "0.1.0", "panel_id": "abc123", "tools": {"bowtie2": "2.5.4"}},
        name="provenance.json",
    )
    d_quant = _seal_files(
        root / "04_quant_em",
        "panel-quant",
        {"counts.tsv": "feature_id\tS1\nfeat1\t10\n", "features.tsv": "feature_id\tlabel\nfeat1\tVirusA\n"},
        {"step": "panel-quant", "unclassified_meta_version": "0.1.0", "ambiguous": "em", "reads_scope": "unclassified"},
        name="provenance.json",
    )
    d_ptx = _seal_files(
        root / "04_ptx",
        "panel-taxonomy",
        {"panel_taxonomy.tsv": "feature_id\ttaxid\nfeat1\t12346\n"},
        {"step": "panel-taxonomy"},
    )
    d_taxa_em = _seal_files(
        root / "04_taxa_S_em",
        "taxa-table",
        {"counts.tsv": "feature_id\tS1\ntax1\t80\n", "features.tsv": "feature_id\tlabel\ntax1\tVirusA\n",
         "ledger.tsv": "sample\tinput_fragments\nS1\t100\n"},
        {"step": "taxa-table", "assignment": "em", "rank": "S", "namespace": "ncbi_core_nt", "imputations": 0},
    )
    d_merged = _seal_files(
        d_taxa_em / "merged",
        "taxa-table --merge-panel",
        {
            "counts.tsv": "feature_id\tS1\ntax1\t90\n",
            "features.tsv": "feature_id\tlabel\ntax1\tVirusA\n",
            "reconciliation.tsv": (
                "sample\treads_scope\tclassified_kept_at_rank\tclassified_dropped_lineages\t"
                "classified_unresolved_above_rank\tclassified_rounding_residual\tpanel_features\tpanel_rest\t"
                "panel_input_fragments\tclassifier_unclassified_side\ttotal_input_reads\treconstructed_total\t"
                "difference\tstatus\n"
                "S1\tunclassified\t80\t0\t0\t0\t10\t10\t20\t20\t100\t100\t0\tok\n"
            ),
        },
        {"step": "taxa-table --merge-panel", "reads_scope": "unclassified"},
    )
    d_da = _seal_files(
        root / "05_da_S_em_sz",
        "da",
        {
            "ancombc2_results.tsv": "feature_id\tterm\teffect\tq\ntax1\tconditionmacho\t-2.1\t0.01\n",
            "session_info.txt": "R version 4.4.1 (2024-06-14)\nother attached packages:\n[1] ANCOMBC_2.14.0\n",
        },
        {"step": "da", "imputations": 2},
    )
    d_rob = _seal_files(
        root / "05_rob_S",
        "da-robustness",
        {
            "robustness_summary.tsv": "feature_id\tlabel\tterm\tconclusion\ntax1\tVirusA\tconditionmacho\texploratory\n",
            "cross_method_concordance.tsv": (
                "# wording: 'Robust across three complementary differential abundance frameworks', "
                "not validation by independent methods\n"
                "feature_id\tlabel\tterm\tconcordance\n"
                "tax1\tVirusA\tconditionmacho\tall_significant_same_direction\n"
            ),
            "robustness_report.md": (
                "# Differential-abundance robustness\n\n"
                "## Wording\n\n"
                'Agreement is reported as "Robust across three complementary differential abundance frameworks".\n\n'
                "## Software versions\n\n"
                "- R (ancombc2): R 4.4.1, ANCOMBC 2.14.0\n"
            ),
            "fits/ancombc2__primary/session_info.txt": (
                "R version 4.4.1 (2024-06-14)\nother attached packages:\n[1] ANCOMBC_2.14.0 ALDEx2_1.42.0 MicrobiomeStat_1.4\n"
            ),
        },
        {
            "step": "da-robustness",
            "parameters": {"p_adjust": "BH"},
            "versions": {"python": "3.11.9", "R (ancombc2)": "R 4.4.1, ANCOMBC 2.14.0"},
        },
    )

    summary_df = pd.DataFrame([
        {"stage": "1_preprocess", "step": "preprocess", "outdir": str(d_pre), "status": "completed"},
        {"stage": "2_classify", "step": "classify-reads", "outdir": str(d_cls), "status": "completed"},
        {"stage": "3_assemble", "step": "run", "outdir": str(d_run), "status": "completed"},
        {"stage": "4_panel", "step": "panel-build", "outdir": str(d_panel), "status": "completed"},
        {"stage": "4_panel", "step": "panel-quant", "outdir": str(d_quant), "status": "completed"},
        {"stage": "4_panel", "step": "panel-taxonomy", "outdir": str(d_ptx), "status": "completed"},
        {"stage": "4_panel", "step": "taxa-table-S-em", "outdir": str(d_taxa_em), "status": "completed"},
        {"stage": "5_stats", "step": "da-S", "outdir": str(d_da), "status": "completed"},
        {"stage": "5_stats", "step": "da-robustness-S", "outdir": str(d_rob), "status": "completed"},
    ])
    _seal_files(
        root,
        "full-pipeline",
        {
            "config.full.used.yaml": yaml.safe_dump(cfg, sort_keys=False),
            "full_pipeline_summary.tsv": summary_df.to_csv(sep="\t", index=False),
        },
        {"step": "full-pipeline", "mode": "rna", "domain": "plant", "ranks": ["S"]},
    )
    return root


def test_repro_audit_passes_clean_and_catches_tampering_and_bad_wording(tmp_path):
    clean_dir = _build_clean_mock_full_pipeline(tmp_path / "clean_full")

    # 1. Clean sealed tree passes with exit 0
    res_ok = subprocess.run(
        [sys.executable, str(REPRO_AUDIT_PY), str(clean_dir)],
        capture_output=True,
        text=True,
    )
    assert res_ok.returncode == 0, res_ok.stdout + res_ok.stderr
    audit_tsv = clean_dir / "reproducibility_audit.tsv"
    report_md = clean_dir / "reproducibility_report.md"
    assert audit_tsv.is_file() and report_md.is_file()
    adf = pd.read_csv(audit_tsv, sep="\t")
    assert not (adf["status"] == "FAIL").any()
    assert "PASS" in report_md.read_text()

    # Re-running audit into same directory remains idempotent
    res_ok2 = subprocess.run([sys.executable, str(REPRO_AUDIT_PY), str(clean_dir)], capture_output=True, text=True)
    assert res_ok2.returncode == 0

    # 2. Tamper a sealed artifact (provenance.json counts.tsv) -> FAIL
    tamper_dir = _build_clean_mock_full_pipeline(tmp_path / "tamper_manifest")
    (tamper_dir / "04_quant_em" / "counts.tsv").write_text("feature_id\tS1\nfeat1\t999\n")
    res_tamper = subprocess.run(
        [sys.executable, str(REPRO_AUDIT_PY), str(tamper_dir), "-o", str(tmp_path / "out_tamper")],
        capture_output=True,
        text=True,
    )
    assert res_tamper.returncode != 0
    tdf = pd.read_csv(tmp_path / "out_tamper" / "reproducibility_audit.tsv", sep="\t")
    assert ((tdf["category"] == "manifest") & (tdf["status"] == "FAIL")).any()

    # 3. Forbidden "validated by" wording (even inside a freshly re-sealed report) -> FAIL
    bad_word_dir = _build_clean_mock_full_pipeline(tmp_path / "bad_wording")
    bad_rob = bad_word_dir / "05_rob_S"
    _seal_files(
        bad_rob,
        "da-robustness",
        {
            "robustness_summary.tsv": "feature_id\tlabel\tterm\tconclusion\ntax1\tVirusA\tconditionmacho\texploratory\n",
            "cross_method_concordance.tsv": "feature_id\tlabel\tterm\tconcordance\ntax1\tVirusA\tconditionmacho\tall_significant_same_direction\n",
            "robustness_report.md": (
                "# Differential-abundance robustness\n\n"
                "These findings were validated by three independent statistical methods.\n"
            ),
            "fits/ancombc2__primary/session_info.txt": "R version 4.4.1\nANCOMBC_2.14.0\n",
        },
        {"step": "da-robustness", "parameters": {"p_adjust": "BH"}, "versions": {"R": "4.4.1"}},
    )
    res_word = subprocess.run(
        [sys.executable, str(REPRO_AUDIT_PY), str(bad_word_dir), "-o", str(tmp_path / "out_word")],
        capture_output=True,
        text=True,
    )
    assert res_word.returncode != 0
    wdf = pd.read_csv(tmp_path / "out_word" / "reproducibility_audit.tsv", sep="\t")
    assert ((wdf["check_id"] == "wording:forbidden_phrase") & (wdf["status"] == "FAIL")).any()
    assert ((wdf["check_id"] == "wording:preferred_phrase") & (wdf["status"] == "FAIL")).any()

    # 4. Read reconciliation MISMATCH -> FAIL
    bad_rec_dir = _build_clean_mock_full_pipeline(tmp_path / "bad_recon")
    _seal_files(
        bad_rec_dir / "04_taxa_S_em" / "merged",
        "taxa-table --merge-panel",
        {
            "counts.tsv": "feature_id\tS1\ntax1\t90\n",
            "features.tsv": "feature_id\tlabel\ntax1\tVirusA\n",
            "reconciliation.tsv": (
                "sample\treads_scope\treconstructed_total\ttotal_input_reads\tdifference\tstatus\n"
                "S1\tunclassified\t95\t100\t-5\tMISMATCH\n"
            ),
        },
        {"step": "taxa-table --merge-panel", "reads_scope": "unclassified"},
    )
    res_rec = subprocess.run(
        [sys.executable, str(REPRO_AUDIT_PY), str(bad_rec_dir), "-o", str(tmp_path / "out_rec")],
        capture_output=True,
        text=True,
    )
    assert res_rec.returncode != 0
    rdf = pd.read_csv(tmp_path / "out_rec" / "reproducibility_audit.tsv", sep="\t")
    assert ((rdf["category"] == "reconciliation") & (rdf["status"] == "FAIL")).any()

    # 5. Individual stage directories (da-robustness, taxa-table, run) pass cleanly
    for sub_rel in ("05_rob_S", "04_taxa_S_em", "03_run"):
        sub_out = tmp_path / f"ind_{sub_rel}"
        r_sub = subprocess.run(
            [sys.executable, str(REPRO_AUDIT_PY), str(clean_dir / sub_rel), "-o", str(sub_out)],
            capture_output=True,
            text=True,
        )
        assert r_sub.returncode == 0, f"{sub_rel} failed: {r_sub.stdout} {r_sub.stderr}"

    # 6. Incomplete generation marker without MANIFEST.json fails
    incomp_dir = tmp_path / "incomplete_gen"
    incomp_dir.mkdir()
    (incomp_dir / manifest.MARKER).write_text("run\n")
    r_inc = subprocess.run(
        [sys.executable, str(REPRO_AUDIT_PY), str(incomp_dir)],
        capture_output=True,
        text=True,
    )
    assert r_inc.returncode != 0
    idf = pd.read_csv(incomp_dir / "reproducibility_audit.tsv", sep="\t")
    assert (idf["status"] == "FAIL").any()


def test_stage_seals_cannot_substitute_for_full_pipeline_manifest(tmp_path):
    root = _build_clean_mock_full_pipeline(tmp_path / "full")
    (root / manifest.NAME).unlink()
    (root / manifest.MARKER).unlink()
    audit = _load_script_module("repro_audit_root_seal", REPRO_AUDIT_PY)
    ok, ledger, _ = audit.audit_directory(root, tmp_path / "audit")
    assert not ok
    assert "full_pipeline_summary.tsv" in ledger.read_text()


@pytest.mark.parametrize("reconstructed,expected,difference", [
    ("99", "100", "0"), ("100", "100", "NA"),
    ("9007199254740993", "9007199254740992", "0"),
])
def test_reconciliation_checks_values_independently_of_status(tmp_path, reconstructed, expected, difference):
    root = _seal_files(tmp_path / "merged", "taxa-table --merge-panel", {
        "reconciliation.tsv": (
            "sample\treads_scope\treconstructed_total\ttotal_input_reads\tdifference\tstatus\n"
            f"S1\tunclassified\t{reconstructed}\t{expected}\t{difference}\tok\n"
        ),
    }, {"step": "taxa-table --merge-panel"})
    audit = _load_script_module("repro_audit_reconciliation", REPRO_AUDIT_PY)
    ok, _, _ = audit.audit_directory(root, tmp_path / "audit")
    assert not ok


def test_runner_preserves_literal_paths_in_resolved_yaml(tmp_path, monkeypatch):
    # Capture the config before any expensive biological pipeline step.
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    captured_cfg = tmp_path / "captured_config.yaml"
    captured_path = tmp_path / "captured_config_path.txt"
    fake_cli = bin_dir / "unclassified-meta"
    fake_cli.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        'while [[ $# -gt 0 ]]; do\n'
        '  if [[ "$1" == "-c" ]]; then\n'
        f'    printf "%s" "$2" > "{captured_path}"\n'
        f'    cp -- "$2" "{captured_cfg}"\n'
        "    break\n"
        "  fi\n"
        "  shift\n"
        "done\n"
        "exit 73\n"
    )
    fake_cli.chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ["PATH"])
    root = tmp_path / 'run "quoted"'
    refs = tmp_path / "lab's refs"
    result = subprocess.run([
        "bash", str(RUN_REPRO_SH), "--domain", "environment", "--samples", "samples.tsv",
        "--metadata", "meta.tsv", "--core-db", "db", "--nodes", "nodes", "--names", "names",
        "--group", "condition", "--refs-dir", str(refs), "--outdir", str(root),
    ], capture_output=True, text=True)
    assert result.returncode == 73, result.stderr
    passed_cfg = Path(captured_path.read_text())
    assert root.resolve() != passed_cfg.resolve()
    assert root.resolve() not in passed_cfg.resolve().parents
    assert not passed_cfg.exists()
    assert not (root / "domain_repro_config.yaml").exists()
    cfg = yaml.safe_load(captured_cfg.read_text())
    assert cfg["assemble"]["references"]["refs_dir"] == str(refs)


def test_runner_override_yaml_passes_real_cli_preflight_guard_and_cleans_up(tmp_path, monkeypatch):
    inputs_dir = tmp_path / "inputs"
    inputs_dir.mkdir()
    r1_fq = inputs_dir / "S1.fq"
    r1_fq.write_text("@r1\nACGT\n+\nIIII\n")
    samples_tsv = inputs_dir / "samples.tsv"
    samples_tsv.write_text(f"sample\tr1\nS1\t{r1_fq}\n")
    meta_tsv = inputs_dir / "meta.tsv"
    meta_tsv.write_text("sample\tcondition\tplant\nS1\thealthy\tP1\n")
    host_fa = inputs_dir / "host_genome.fa"
    host_fa.write_text(">chr1\nACGTACGT\n")
    refs_dir = inputs_dir / "sealed_refs"
    refs_dir.mkdir()
    nodes_dmp = inputs_dir / "nodes.dmp"
    nodes_dmp.write_text("1\t|\t1\t|\tno rank\t|\n")
    names_dmp = inputs_dir / "names.dmp"
    names_dmp.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")

    tmp_dir = tmp_path / "runner_tmp"
    tmp_dir.mkdir()
    out_dir = tmp_path / "repro_out"

    # 1. --dry-run uses an external temp path without creating any file
    dry_env = {**os.environ, "TMPDIR": str(tmp_dir)}
    dry = subprocess.run([
        "bash", str(RUN_REPRO_SH),
        "--domain", "environment",
        "--samples", str(samples_tsv),
        "--metadata", str(meta_tsv),
        "--core-db", str(inputs_dir / "cfr_db"),
        "--nodes", str(nodes_dmp),
        "--names", str(names_dmp),
        "--group", "condition",
        "--refs-dir", str(refs_dir),
        "--host-fasta", f"host_plant={host_fa}",
        "--rand-formula", "(1|plant)",
        "--outdir", str(out_dir),
        "--dry-run",
    ], capture_output=True, text=True, env=dry_env)
    assert dry.returncode == 0, dry.stderr
    assert str(tmp_dir / "domain_repro_config.dryrun.yaml") in dry.stdout
    assert list(tmp_dir.glob("domain_repro_config*")) == []
    assert not out_dir.exists()

    # 2. Non-dry-run invokes real unclassified_meta.cli.main() through _guard / preflight
    bin_dir = tmp_path / "real_cli_bin"
    bin_dir.mkdir()
    real_cli = bin_dir / "unclassified-meta"
    real_cli.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "from pathlib import Path\n"
        "import yaml\n"
        "from unclassified_meta import cli, full_pipeline\n"
        "def _stop_after_preflight(cfg, **kwargs):\n"
        "    out = Path(cfg['outdir'])\n"
        "    out.mkdir(parents=True, exist_ok=True)\n"
        "    (out / 'config.full.used.yaml').write_text(yaml.safe_dump(cfg, sort_keys=False))\n"
        "    raise SystemExit(73)\n"
        "full_pipeline.run_full_pipeline = _stop_after_preflight\n"
        "raise SystemExit(cli.main())\n"
    )
    real_cli.chmod(0o755)
    run_env = {
        **os.environ,
        "TMPDIR": str(tmp_dir),
        "PATH": str(bin_dir) + os.pathsep + os.environ["PATH"],
    }
    live = subprocess.run([
        "bash", str(RUN_REPRO_SH),
        "--domain", "environment",
        "--samples", str(samples_tsv),
        "--metadata", str(meta_tsv),
        "--core-db", str(inputs_dir / "cfr_db"),
        "--nodes", str(nodes_dmp),
        "--names", str(names_dmp),
        "--group", "condition",
        "--refs-dir", str(refs_dir),
        "--host-fasta", f"host_plant={host_fa}",
        "--rand-formula", "(1|plant)",
        "--outdir", str(out_dir),
    ], capture_output=True, text=True, env=run_env)
    assert live.returncode == 73, live.stdout + live.stderr
    assert "lies inside the output folder" not in (live.stdout + live.stderr)
    assert list(tmp_dir.glob("domain_repro_config*")) == []
    assert not (out_dir / "domain_repro_config.yaml").exists()
    used_cfg = yaml.safe_load((out_dir / "config.full.used.yaml").read_text())
    assert used_cfg["assemble"]["references"]["refs_dir"] == str(refs_dir)
    assert used_cfg["assemble"]["references"]["host"] == [{"name": "host_plant", "fasta": str(host_fa)}]
    assert used_cfg["stats"]["rand_formula"] == "(1|plant)"


def test_request_for_manual_comparator_does_not_run_or_claim_success(tmp_path, monkeypatch):
    fake_cli = tmp_path / "unclassified-meta"
    fake_cli.write_text("#!/bin/sh\ntouch \"$CALLED\"\nexit 0\n")
    fake_cli.chmod(0o755)
    called = tmp_path / "invoked"
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    monkeypatch.setenv("CALLED", str(called))
    result = subprocess.run([
        "bash", str(RUN_REPRO_SH), "--domain", "environment", "--samples", "S.tsv", "--metadata", "M.tsv",
        "--core-db", "db", "--nodes", "nodes", "--names", "names", "--group", "g", "--outdir", str(tmp_path / "run"),
        "--run-easymetagenome", "--easymetagenome-dir", str(tmp_path),
    ], capture_output=True, text=True)
    assert result.returncode != 0
    assert not called.exists()
    assert "EasyMetagenome" in result.stderr


def test_audit_streams_large_text_and_checks_wording_per_output(tmp_path, monkeypatch):
    root = _build_clean_mock_full_pipeline(tmp_path / "full")
    _seal_files(root / "05_rob_G", "da-robustness", {"robustness_report.md": "# Missing wording\n"},
                {"step": "da-robustness"})
    big = root / "02_classify" / "large.cfr.tsv"
    big.write_text("readID\ttaxID\n" * 1000)
    read_text = Path.read_text

    def guard_read_text(self, *args, **kwargs):
        assert self != big, "read-level tables must not be loaded wholesale for wording"
        return read_text(self, *args, **kwargs)

    monkeypatch.setattr(Path, "read_text", guard_read_text)
    audit = _load_script_module("repro_audit_wording", REPRO_AUDIT_PY)
    ok, ledger, _ = audit.audit_directory(root, tmp_path / "audit")
    assert not ok
    checks = pd.read_csv(ledger, sep="\t")
    missing = checks[checks["check_id"] == "wording:preferred_phrase"]
    assert "05_rob_G" in missing[missing["status"] == "FAIL"]["target"].to_list()


def test_individual_audit_writes_a_separate_verifiable_seal(tmp_path):
    stage = _seal_files(tmp_path / "stage", "preprocess", {"counts.tsv": "sample\tx\n"}, {"step": "preprocess"})
    source_hash = manifest.sha256(stage / manifest.NAME)
    audit = _load_script_module("repro_audit_own_seal", REPRO_AUDIT_PY)
    ok, tsv, md = audit.audit_directory(stage)
    assert ok
    assert manifest.sha256(stage / manifest.NAME) == source_hash
    manifest.verify(stage, "reproducibility_audit.manifest.json", required=[tsv.name, md.name])


def test_paired_marker_eval_shotgun_first_scope_and_repeats(tmp_path):
    pm = _load_script_module("paired_marker_eval", PAIRED_MARKER_PY)
    base_dir = tmp_path / "sg_base"
    rec_dir = tmp_path / "sg_rec" / "merged"
    base_dir.mkdir(parents=True)
    rec_dir.mkdir(parents=True)

    # Shotgun tables: SAMN1 (human v1), SAMN2 (human v2 repeat), SAMN3 (soil), SAMN4 (QC fail excluded)
    feats = [
        ("t|5476|S", "5476", "Candida albicans", "taxon", "background", "Eukaryota;Fungi;Candida albicans"),
        ("t|4932|S", "4932", "Saccharomyces cerevisiae", "taxon", "background", "Eukaryota;Fungi;Saccharomyces cerevisiae"),
        ("t|76775|S", "76775", "Malassezia restricta", "taxon", "background", "Eukaryota;Fungi;Malassezia restricta"),
        ("t|817|S", "817", "Bacteroides fragilis", "taxon", "background", "Bacteria;Bacteroides fragilis"),
        ("t|1423|S", "1423", "Bacillus subtilis", "taxon", "background", "Bacteria;Bacillus subtilis"),
        ("t|986|S", "986", "Flavobacterium johnsoniae", "taxon", "background", "Bacteria;Flavobacterium johnsoniae"),
        ("t|746128|S", "746128", "Aspergillus fumigatus", "taxon", "background", "Eukaryota;Fungi;Aspergillus fumigatus"),
        ("panel|like1", "REF_L1", "Fungi-like", "like", "panel", "Eukaryota;Fungi"),
    ]
    base_counts = {
        "feature_id": [f[0] for f in feats[:7]],
        "SG_H1": [50, 0, 0, 100, 0, 0, 0],
        "SG_H2": [20, 0, 0, 80, 0, 0, 0],
        "SG_S1": [0, 0, 0, 0, 0, 0, 0],
        "SG_FAIL": [10, 0, 0, 0, 0, 0, 0],
    }
    rec_counts = {
        "feature_id": [f[0] for f in feats],
        "SG_H1": [50, 15, 12, 100, 0, 0, 0, 25],
        "SG_H2": [20, 10, 0, 80, 0, 0, 0, 0],
        "SG_S1": [0, 0, 0, 0, 40, 18, 9, 0],
        "SG_FAIL": [10, 0, 0, 0, 0, 0, 0, 0],
    }
    uniq_counts = {
        "feature_id": [f[0] for f in feats],
        "SG_H1": [45, 12, 10, 95, 0, 0, 0, 0],
        "SG_H2": [18, 9, 0, 75, 0, 0, 0, 0],
        "SG_S1": [0, 0, 0, 0, 35, 14, 7, 0],
        "SG_FAIL": [9, 0, 0, 0, 0, 0, 0, 0],
    }
    pd.DataFrame(base_counts).to_csv(base_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([{
        "feature_id": f[0], "accession": f[1], "label": f[2], "identity_class": f[3],
        "source": f[4], "rank": "S", "lineage": f[5],
    } for f in feats[:7]]).to_csv(base_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(base_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})

    pd.DataFrame(rec_counts).to_csv(rec_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(uniq_counts).to_csv(rec_dir / "unique_counts.tsv", sep="\t", index=False)
    pd.DataFrame([{
        "feature_id": f[0], "accession": f[1], "label": f[2], "identity_class": f[3],
        "source": f[4], "rank": "S", "lineage": f[5],
    } for f in feats]).to_csv(rec_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(rec_dir, ["counts.tsv", "unique_counts.tsv", "features.tsv"], {"step": "taxa-table"})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([
        {"domain": "human", "bioproject": "PRJNA903921", "biosample": "SAMN1", "shotgun_run": "SG_H1",
         "marker_assay": "ITS2", "marker_run": "MK_H1"},
        {"domain": "human", "bioproject": "PRJNA903921", "biosample": "SAMN2", "shotgun_run": "SG_H2",
         "marker_assay": "ITS2", "marker_run": "MK_H2"},
        {"domain": "human", "bioproject": "PRJNA903921", "biosample": "SAMN4", "shotgun_run": "SG_FAIL",
         "marker_assay": "ITS2", "marker_run": "MK_FAIL"},
        {"domain": "environment", "bioproject": "PRJEB10725", "biosample": "SAMN3", "shotgun_run": "SG_S1",
         "marker_assay": "16S", "marker_run": "MK_S1"},
    ]).to_csv(pairs_p, sep="\t", index=False)

    meta_p = tmp_path / "meta.tsv"
    pd.DataFrame([
        {"biosample": "SAMN1", "participant_id": "P1", "plot_id": "", "qc_pass_both": "true"},
        {"biosample": "SAMN2", "participant_id": "P1", "plot_id": "", "qc_pass_both": "true"},
        {"biosample": "SAMN4", "participant_id": "P2", "plot_id": "", "qc_pass_both": "false"},
        {"biosample": "SAMN3", "participant_id": "", "plot_id": "PLOT1", "qc_pass_both": "true"},
    ]).to_csv(meta_p, sep="\t", index=False)

    marker_p = tmp_path / "marker_table.tsv"
    pd.DataFrame({
        "Taxon": [
            "k__Fungi;p__Ascomycota;g__Candida;s__Candida_albicans",
            "k__Fungi;p__Ascomycota;g__Saccharomyces;s__cerevisiae",
            "k__Fungi;p__Basidiomycota;g__Malassezia;s__",
            "k__Bacteria;p__Firmicutes;g__Bacillus;s__subtilis",
            "k__Bacteria;p__Bacteroidota;g__Flavobacterium;s__Other",
        ],
        "MK_H1": [120, 45, 30, 0, 0],
        "MK_H2": [90, 0, 0, 0, 0],
        "MK_S1": [0, 0, 0, 200, 50],
    }).to_csv(marker_p, sep="\t", index=False)

    out = tmp_path / "pm_out"
    assert pm.main([
        "--pairs", str(pairs_p), "--sample-metadata", str(meta_p), "--only-qc-pass",
        "--shotgun-baseline", str(base_dir), "--shotgun-recovered", str(rec_dir),
        "--marker-table", str(marker_p), "--rank", "S", "-o", str(out),
    ]) == 0

    manifest.verify(out, required=[
        "paired_marker_candidates.tsv", "paired_marker_by_sample.tsv",
        "paired_marker_summary.tsv", "paired_marker_sequence_only.tsv", "paired_marker_report.md",
    ])
    cands = pd.read_csv(out / "paired_marker_candidates.tsv", sep="\t").set_index(["biosample", "taxon_label"])
    assert "SAMN4" not in cands.index.get_level_values(0)
    assert cands.loc[("SAMN1", "Candida albicans"), "candidate_class"] == "baseline_detected"
    assert cands.loc[("SAMN1", "Candida albicans"), "marker_status"] == "supported"
    assert cands.loc[("SAMN1", "Saccharomyces cerevisiae"), "candidate_class"] == "assembly_recovered"
    assert cands.loc[("SAMN1", "Saccharomyces cerevisiae"), "marker_status"] == "supported"
    assert cands.loc[("SAMN1", "Malassezia restricta"), "marker_status"] == "unresolvable_at_rank"
    assert cands.loc[("SAMN1", "Bacteroides fragilis"), "marker_status"] == "out_of_assay_scope"
    assert cands.loc[("SAMN2", "Saccharomyces cerevisiae"), "marker_status"] == "unsupported"
    assert bool(cands.loc[("SAMN2", "Candida albicans"), "is_repeat_visit"])
    assert cands.loc[("SAMN3", "Bacillus subtilis"), "marker_status"] == "supported"
    assert cands.loc[("SAMN3", "Flavobacterium johnsoniae"), "marker_status"] == "unresolvable_at_rank"
    assert cands.loc[("SAMN3", "Aspergillus fumigatus"), "marker_status"] == "out_of_assay_scope"

    seq = pd.read_csv(out / "paired_marker_sequence_only.tsv", sep="\t")
    assert list(seq["feature_key"]) == ["panel|like1"]

    summ = pd.read_csv(out / "paired_marker_summary.tsv", sep="\t").set_index(["bioproject", "candidate_class"])
    assert summ.loc[("PRJNA903921", "assembly_recovered"), "n_unique_units"] == 1
    assert summ.loc[("PRJNA903921", "assembly_recovered"), "n_repeat_visit_samples"] == 1
    assert summ.loc[("PRJNA903921", "assembly_recovered"), "n_supported"] == 1
    assert summ.loc[("PRJNA903921", "assembly_recovered"), "n_unsupported"] == 1
    assert summ.loc[("PRJNA903921", "assembly_recovered"), "support_rate_among_resolvable"] == pytest.approx(0.5)
    assert summ.loc[("PRJEB10725", "assembly_recovered"), "n_supported"] == 1
    assert summ.loc[("PRJEB10725", "assembly_recovered"), "n_out_of_assay_scope"] == 1


def test_paired_marker_eval_filters_subset_from_full_repo_pairing_table(tmp_path):
    pm = _load_script_module("paired_marker_eval_real_tsv", PAIRED_MARKER_PY)
    real_pairs = BENCH_DIR / "paired_marker_shotgun_runs.tsv"
    if not real_pairs.is_file():
        pytest.skip("paired_marker_shotgun_runs.tsv not present")
    base_dir = tmp_path / "b"
    rec_dir = tmp_path / "r"
    base_dir.mkdir()
    rec_dir.mkdir()
    # Subset matching real soil runs ERR1017187 & ERR1041384 from PRJEB10725
    pd.DataFrame({"feature_id": ["t|1423|S"], "ERR1017187": [0.0], "ERR1041384": [0.0]}).to_csv(base_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([{"feature_id": "t|1423|S", "accession": "1423", "label": "Bacillus subtilis", "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Bacteria;Bacillus subtilis"}]).to_csv(base_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(base_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})
    pd.DataFrame({"feature_id": ["t|1423|S"], "ERR1017187": [15.0], "ERR1041384": [0.0]}).to_csv(rec_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([{"feature_id": "t|1423|S", "accession": "1423", "label": "Bacillus subtilis", "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Bacteria;Bacillus subtilis"}]).to_csv(rec_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(rec_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})
    mk = tmp_path / "mk.tsv"
    pd.DataFrame({"Taxon": ["k__Bacteria;g__Bacillus;s__subtilis"], "ERR1039459": [42], "ERR1039471": [0]}).to_csv(mk, sep="\t", index=False)
    res = pm.evaluate_paired_markers(
        pairs_tsv=real_pairs, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_unit="count", marker_table=mk, outdir=tmp_path / "out",
    )
    assert len(res["candidates"]) == 1
    assert res["candidates"].loc[0, "marker_status"] == "supported"
    assert res["candidates"].loc[0, "marker_run"] == "ERR1039459"


def test_paired_marker_rejects_baseline_missing_runs_keeps_measured_zeros(tmp_path):
    pm = _load_script_module("paired_marker_eval_13", PAIRED_MARKER_PY)

    def _mk_taxa_dir(d: Path, counts_dict: dict[str, list[float]]):
        d.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(counts_dict).to_csv(d / "counts.tsv", sep="\t", index=False)
        pd.DataFrame([{
            "feature_id": "t|1423|S", "accession": "1423", "label": "Bacillus subtilis",
            "identity_class": "taxon", "source": "background", "rank": "S",
            "lineage": "Bacteria;Bacillus subtilis",
        }]).to_csv(d / "features.tsv", sep="\t", index=False)
        manifest.seal(d, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([
        {"domain": "environment", "bioproject": "P1", "biosample": "B1",
         "shotgun_run": "SG1", "marker_assay": "16S", "marker_run": "MK1"},
        {"domain": "environment", "bioproject": "P1", "biosample": "B2",
         "shotgun_run": "SG2", "marker_assay": "16S", "marker_run": "MK2"},
    ]).to_csv(pairs_p, sep="\t", index=False)
    mk_p = tmp_path / "mk.tsv"
    pd.DataFrame({"Taxon": ["k__Bacteria;g__Bacillus;s__subtilis"], "MK1": [10], "MK2": [20]}).to_csv(mk_p, sep="\t", index=False)

    # 1. SG2 present in recovered but missing from baseline -> must raise ValueError (not fabricate 0)
    b_miss = tmp_path / "b_miss"
    r_both = tmp_path / "r_both"
    _mk_taxa_dir(b_miss, {"feature_id": ["t|1423|S"], "SG1": [5.0]})
    _mk_taxa_dir(r_both, {"feature_id": ["t|1423|S"], "SG1": [5.0], "SG2": [15.0]})
    with pytest.raises(ValueError, match="SG2"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=b_miss, shotgun_recovered=r_both,
            marker_table=mk_p, outdir=tmp_path / "out_miss",
        )

    # 2. Disjoint baseline (SG1) vs recovered (SG2) -> must raise ValueError
    r_disjoint = tmp_path / "r_disjoint"
    _mk_taxa_dir(r_disjoint, {"feature_id": ["t|1423|S"], "SG2": [15.0]})
    with pytest.raises(ValueError, match="SG2"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=b_miss, shotgun_recovered=r_disjoint,
            marker_table=mk_p, outdir=tmp_path / "out_disjoint",
        )

    # 3. Genuine measured 0.0 in baseline-present SG2 -> assembly_recovered cleanly
    b_zero = tmp_path / "b_zero"
    _mk_taxa_dir(b_zero, {"feature_id": ["t|1423|S"], "SG1": [5.0], "SG2": [0.0]})
    res = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=b_zero, shotgun_recovered=r_both,
        marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_ok",
    )
    cands = res["candidates"].set_index("shotgun_run")
    assert cands.loc["SG1", "candidate_class"] == "baseline_detected"
    assert cands.loc["SG2", "candidate_class"] == "assembly_recovered"
    assert cands.loc["SG2", "baseline_count"] == pytest.approx(0.0)


def test_paired_marker_biom_otu_header_and_relative_abundance(tmp_path):
    pm = _load_script_module("paired_marker_eval_17", PAIRED_MARKER_PY)

    biom_p = tmp_path / "zymo_its_L7.txt"
    biom_p.write_text(
        "# Constructed from biom file\n"
        "#OTU ID\tF1\tF11\n"
        "k__Fungi;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetaceae;g__Saccharomyces;s__cerevisiae\t0.0\t0.042\n"
        "k__Fungi;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetaceae;g__Candida;s__albicans\t1.0\t0.958\n"
    )
    exact, unres, totals = pm.load_marker_table(biom_p, rank="S")
    assert exact["F11"]["saccharomyces cerevisiae"] == pytest.approx(0.042)
    assert exact["F11"]["candida albicans"] == pytest.approx(0.958)
    assert totals["F11"] == pytest.approx(1.0)

    base_dir = tmp_path / "base"
    rec_dir = tmp_path / "rec"
    base_dir.mkdir()
    rec_dir.mkdir()
    feats = [
        {"feature_id": "t|4932|S", "accession": "4932", "label": "Saccharomyces cerevisiae",
         "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Eukaryota;Fungi;Saccharomyces cerevisiae"},
        {"feature_id": "t|5476|S", "accession": "5476", "label": "Candida albicans",
         "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Eukaryota;Fungi;Candida albicans"},
    ]
    pd.DataFrame({"feature_id": ["t|4932|S", "t|5476|S"], "SG_F11": [0.0, 20.0]}).to_csv(base_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(feats).to_csv(base_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(base_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})
    pd.DataFrame({"feature_id": ["t|4932|S", "t|5476|S"], "SG_F11": [12.0, 20.0]}).to_csv(rec_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(feats).to_csv(rec_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(rec_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([{
        "domain": "mock", "bioproject": "ZYMO", "biosample": "B_F11",
        "shotgun_run": "SG_F11", "marker_assay": "ITS2", "marker_run": "F11",
    }]).to_csv(pairs_p, sep="\t", index=False)

    # Default call detects proportion unit -> 0.042 is supported (> 0), not dropped by >= 1.0
    res_prop = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_table=biom_p, outdir=tmp_path / "out_prop",
    )
    assert res_prop["marker_unit"] == "proportion"
    c_prop = res_prop["candidates"].set_index("taxon_label")
    assert c_prop.loc["Saccharomyces cerevisiae", "marker_status"] == "supported"
    assert c_prop.loc["Candida albicans", "marker_status"] == "supported"

    # CLI invocation with BIOM proportion table succeeds with default --min-marker-count
    cli_out = tmp_path / "out_cli_prop"
    assert pm.main([
        "--pairs", str(pairs_p), "--shotgun-baseline", str(base_dir), "--shotgun-recovered", str(rec_dir),
        "--marker-table", str(biom_p), "--marker-unit", "auto", "-o", str(cli_out),
    ]) == 0
    cli_cands = pd.read_csv(cli_out / "paired_marker_candidates.tsv", sep="\t").set_index("taxon_label")
    assert cli_cands.loc["Saccharomyces cerevisiae", "marker_status"] == "supported"
    assert cli_cands.loc["Saccharomyces cerevisiae", "marker_unit"] == "proportion"

    # Explicit threshold override filters proportions cleanly
    res_thresh = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_table=biom_p, min_marker_count=0.05, outdir=tmp_path / "out_thresh",
    )
    c_thresh = res_thresh["candidates"].set_index("taxon_label")
    assert c_thresh.loc["Saccharomyces cerevisiae", "marker_status"] == "unsupported"
    assert c_thresh.loc["Candida albicans", "marker_status"] == "supported"

    for unit, low, other in [("percent", 0.5, 80), ("proportion", 0.02, 0.59)]:
        partial = tmp_path / f"partial_{unit}.tsv"
        partial.write_text(f"#OTU ID\tF11\nk__Fungi;g__Saccharomyces;s__cerevisiae\t{low}\n"
                           f"k__Fungi;g__Candida;s__albicans\t{other}\n")
        if unit == "proportion":
            with partial.open("a") as f:
                f.write("k__Fungi;g__Other\t0.59\n")
        with pytest.raises(ValueError, match="--marker-unit"):
            pm.evaluate_paired_markers(pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
                                       marker_table=partial, outdir=tmp_path / "out_ambiguous")
        explicit = pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
            marker_unit=unit, marker_table=partial, outdir=tmp_path / f"out_{unit}",
        )
        assert explicit["candidates"].set_index("taxon_label").loc["Saccharomyces cerevisiae", "marker_status"] == "supported"

    # Explicit count unit override applies >= 1.0
    res_cnt_override = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_table=biom_p, marker_unit="count", outdir=tmp_path / "out_cnt_ovr",
    )
    assert res_cnt_override["candidates"].set_index("taxon_label").loc["Saccharomyces cerevisiae", "marker_status"] == "unsupported"

    # BIOM table with separate taxonomy column and percent units (sum ~100)
    biom_pct = tmp_path / "biom_pct.tsv"
    biom_pct.write_text(
        "# Constructed from biom file\n"
        "#OTU ID\tF11\ttaxonomy\n"
        "OTU1\t0.42\tk__Fungi;g__Saccharomyces;s__cerevisiae\n"
        "OTU2\t99.58\tk__Fungi;g__Candida;s__albicans\n"
    )
    res_pct = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_table=biom_pct, outdir=tmp_path / "out_pct",
    )
    assert res_pct["marker_unit"] == "percent"
    assert res_pct["candidates"].set_index("taxon_label").loc["Saccharomyces cerevisiae", "marker_status"] == "supported"

    # Integer count table still respects integer thresholds
    cnt_tsv = tmp_path / "counts_mk.tsv"
    cnt_tsv.write_text(
        "#OTU ID\tF11\n"
        "k__Fungi;g__Saccharomyces;s__cerevisiae\t2\n"
        "k__Fungi;g__Candida;s__albicans\t50\n"
    )
    res_int = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_unit="count", marker_table=cnt_tsv, min_marker_count=5.0, outdir=tmp_path / "out_int",
    )
    assert res_int["marker_unit"] == "count"
    c_int = res_int["candidates"].set_index("taxon_label")
    assert c_int.loc["Saccharomyces cerevisiae", "marker_status"] == "unsupported"
    assert c_int.loc["Candida albicans", "marker_status"] == "supported"

    # Non-matching sample columns in marker table raise ValueError instead of silent empty dicts
    bad_mk = tmp_path / "bad_mk.tsv"
    bad_mk.write_text("# Constructed from biom file\n#OTU ID\tOTHER_RUN\nk__Fungi;g__Saccharomyces;s__cerevisiae\t0.5\n")
    with pytest.raises(ValueError, match="no marker_run"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
            marker_unit="count", marker_table=bad_mk, outdir=tmp_path / "out_bad",
        )


def test_paired_marker_genus_only_greengenes_not_fabricated_species(tmp_path):
    pm = _load_script_module("paired_marker_eval_27", PAIRED_MARKER_PY)

    mk_p = tmp_path / "gg_genus.tsv"
    mk_p.write_text(
        "# Constructed from biom file\n"
        "#OTU ID\tMK1\n"
        "k__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia-Shigella\t120\n"
        "k__Bacteria;p__Pseudomonadota;g__Pseudomonas;s__\t40\n"
        "k__Bacteria;p__Pseudomonadota;g__Klebsiella;s__Klebsiella\t30\n"
        "k__Bacteria;p__Bacillota;g__Streptococcus;s__uncultured_bacterium\t25\n"
        "k__Bacteria;p__Pseudomonadota;f__Enterobacteriaceae\t15\n"
    )
    exact, unres, totals = pm.load_marker_table(mk_p, rank="S")
    assert "escherichia escherichia" not in exact["MK1"]
    assert "klebsiella klebsiella" not in exact["MK1"]
    assert "enterobacteriaceae" not in exact["MK1"]
    assert "enterobacteriaceae" not in unres["MK1"]
    assert unres["MK1"]["escherichia"] == pytest.approx(120.0)
    assert unres["MK1"]["shigella"] == pytest.approx(120.0)
    assert totals["MK1"] == 230
    assert unres["MK1"]["pseudomonas"] == pytest.approx(40.0)
    assert unres["MK1"]["klebsiella"] == pytest.approx(30.0)
    assert unres["MK1"]["streptococcus"] == pytest.approx(25.0)

    exact_g, unres_g, _ = pm.load_marker_table(mk_p, rank="G")
    assert "escherichia" not in exact_g["MK1"]
    assert unres_g["MK1"]["escherichia"] == pytest.approx(120.0)
    assert exact_g["MK1"]["pseudomonas"] == pytest.approx(40.0)
    assert "enterobacteriaceae" not in exact_g["MK1"]

    base_dir = tmp_path / "base"
    rec_dir = tmp_path / "rec"
    base_dir.mkdir()
    rec_dir.mkdir()
    feats = [
        {"feature_id": "t|562|S", "accession": "562", "label": "Escherichia coli",
         "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Bacteria;Escherichia coli"},
        {"feature_id": "t|287|S", "accession": "287", "label": "Pseudomonas aeruginosa",
         "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Bacteria;Pseudomonas aeruginosa"},
    ]
    pd.DataFrame({"feature_id": ["t|562|S", "t|287|S"], "SG1": [0.0, 0.0]}).to_csv(base_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(feats).to_csv(base_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(base_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})
    pd.DataFrame({"feature_id": ["t|562|S", "t|287|S"], "SG1": [25.0, 12.0]}).to_csv(rec_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(feats).to_csv(rec_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(rec_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([{
        "domain": "environment", "bioproject": "P27", "biosample": "B1",
        "shotgun_run": "SG1", "marker_assay": "16S", "marker_run": "MK1",
    }]).to_csv(pairs_p, sep="\t", index=False)

    res = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_table=mk_p, rank="S", outdir=tmp_path / "out_27",
    )
    cands = res["candidates"].set_index("taxon_label")
    assert cands.loc["Escherichia coli", "marker_status"] == "unresolvable_at_rank"
    assert cands.loc["Pseudomonas aeruginosa", "marker_status"] == "unresolvable_at_rank"
    assert res["by_sample"].loc[0, "n_in_scope_resolvable"] == 0
    assert res["by_sample"].loc[0, "n_unsupported"] == 0


def test_paired_marker_unknown_kingdom_excluded_from_scope_denominator(tmp_path):
    pm = _load_script_module("paired_marker_eval_18", PAIRED_MARKER_PY)
    assert not pm._in_assay_scope("16S", "Unknown")
    assert not pm._in_assay_scope("ITS2", "Unknown")

    # 1. centrifuger-quant format 0 lacks lineage -> Unknown kingdom -> unresolvable_at_rank
    cfr_base = tmp_path / "cfr_base"
    cfr_rec = tmp_path / "cfr_rec"
    cfr_base.mkdir()
    cfr_rec.mkdir()
    (cfr_base / "SG1.quant.tsv").write_text(
        "name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
        "Bacillus subtilis\t1423\tspecies\t4200000\t0\t0\t0.0\n"
        "Saccharomyces cerevisiae\t4932\tspecies\t12000000\t0\t0\t0.0\n"
    )
    (cfr_rec / "SG1.quant.tsv").write_text(
        "name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
        "Bacillus subtilis\t1423\tspecies\t4200000\t50\t45\t0.5\n"
        "Saccharomyces cerevisiae\t4932\tspecies\t12000000\t30\t28\t0.5\n"
    )
    mk_p = tmp_path / "mk.tsv"
    pd.DataFrame({
        "Taxon": ["k__Bacteria;g__Bacillus;s__subtilis", "k__Fungi;g__Saccharomyces;s__cerevisiae"],
        "MK16S": [100, 0],
        "MKITS": [0, 80],
    }).to_csv(mk_p, sep="\t", index=False)

    pairs_16s = tmp_path / "pairs_16s.tsv"
    pd.DataFrame([
        {"domain": "environment", "bioproject": "P18", "biosample": "B1",
         "shotgun_run": "SG1", "marker_assay": "16S", "marker_run": "MK16S"},
        {"domain": "human", "bioproject": "P18_ITS", "biosample": "B1",
         "shotgun_run": "SG1", "marker_assay": "ITS2", "marker_run": "MKITS"},
    ]).to_csv(pairs_16s, sep="\t", index=False)

    res_cfr = pm.evaluate_paired_markers(
        pairs_tsv=pairs_16s,
        shotgun_baseline=cfr_base, baseline_format="centrifuger_quant",
        shotgun_recovered=cfr_rec, recovered_format="centrifuger_quant",
        marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_cfr",
    )
    cands_cfr = res_cfr["candidates"]
    assert set(cands_cfr["kingdom"]) == {"Unknown"}
    assert set(cands_cfr["marker_status"]) == {"unresolvable_at_rank"}
    assert (res_cfr["by_sample"]["n_in_scope_resolvable"] == 0).all()
    assert (res_cfr["by_sample"]["n_unsupported"] == 0).all()

    # 2. Minimal kraken2 without domain/kingdom ancestor rows -> Unknown -> unresolvable_at_rank
    k2_min_b = tmp_path / "k2_min_b"
    k2_min_r = tmp_path / "k2_min_r"
    k2_min_b.mkdir()
    k2_min_r.mkdir()
    (k2_min_b / "SG1.kreport").write_text("100.0\t100\t100\tU\t0\tunclassified\n")
    (k2_min_r / "SG1.kreport").write_text(
        "20.0\t20\t20\tU\t0\tunclassified\n"
        "50.0\t50\t50\tS\t1423\tBacillus subtilis\n"
        "30.0\t30\t30\tS\t4932\tSaccharomyces cerevisiae\n"
    )
    res_k2_min = pm.evaluate_paired_markers(
        pairs_tsv=pairs_16s,
        shotgun_baseline=k2_min_b, baseline_format="kraken2",
        shotgun_recovered=k2_min_r, recovered_format="kraken2",
        marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_k2_min",
    )
    assert set(res_k2_min["candidates"]["marker_status"]) == {"unresolvable_at_rank"}
    assert (res_k2_min["by_sample"]["n_in_scope_resolvable"] == 0).all()

    # 3. Full kraken2 WITH D/K tree recovers kingdoms -> out_of_assay_scope vs supported
    k2_full_b = tmp_path / "k2_full_b"
    k2_full_r = tmp_path / "k2_full_r"
    k2_full_b.mkdir()
    k2_full_r.mkdir()
    (k2_full_b / "SG1.kreport").write_text("100.0\t100\t100\tU\t0\tunclassified\n")
    (k2_full_r / "SG1.kreport").write_text(
        "20.0\t20\t20\tU\t0\tunclassified\n"
        "80.0\t80\t0\tR\t1\troot\n"
        "50.0\t50\t0\tD\t2\t  Bacteria\n"
        "50.0\t50\t50\tS\t1423\t    Bacillus subtilis\n"
        "30.0\t30\t0\tD\t2759\t  Eukaryota\n"
        "30.0\t30\t0\tK\t4751\t    Fungi\n"
        "30.0\t30\t30\tS\t4932\t      Saccharomyces cerevisiae\n"
    )
    res_k2_full = pm.evaluate_paired_markers(
        pairs_tsv=pairs_16s,
        shotgun_baseline=k2_full_b, baseline_format="kraken2",
        shotgun_recovered=k2_full_r, recovered_format="kraken2",
        marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_k2_full",
    )
    cf = res_k2_full["candidates"].set_index(["marker_assay", "taxon_label"])
    assert cf.loc[("16S", "Bacillus subtilis"), "marker_status"] == "supported"
    assert cf.loc[("16S", "Saccharomyces cerevisiae"), "marker_status"] == "out_of_assay_scope"
    assert cf.loc[("ITS2", "Saccharomyces cerevisiae"), "marker_status"] == "supported"
    assert cf.loc[("ITS2", "Bacillus subtilis"), "marker_status"] == "out_of_assay_scope"


def test_paired_marker_only_qc_pass_validation_and_reporting(tmp_path):
    pm = _load_script_module("paired_marker_eval_19", PAIRED_MARKER_PY)

    base_dir = tmp_path / "base"
    rec_dir = tmp_path / "rec"
    base_dir.mkdir()
    rec_dir.mkdir()
    feats = [{
        "feature_id": "t|1423|S", "accession": "1423", "label": "Bacillus subtilis",
        "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Bacteria;Bacillus subtilis",
    }]
    pd.DataFrame({"feature_id": ["t|1423|S"], "SG1": [0.0], "SG2": [0.0], "SG3": [0.0]}).to_csv(base_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(feats).to_csv(base_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(base_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})
    pd.DataFrame({"feature_id": ["t|1423|S"], "SG1": [10.0], "SG2": [10.0], "SG3": [10.0]}).to_csv(rec_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(feats).to_csv(rec_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(rec_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([
        {"domain": "environment", "bioproject": "P19", "biosample": "B1", "shotgun_run": "SG1", "marker_assay": "16S", "marker_run": "MK1"},
        {"domain": "environment", "bioproject": "P19", "biosample": "B2", "shotgun_run": "SG2", "marker_assay": "16S", "marker_run": "MK2"},
        {"domain": "environment", "bioproject": "P19", "biosample": "B3", "shotgun_run": "SG3", "marker_assay": "16S", "marker_run": "MK3"},
    ]).to_csv(pairs_p, sep="\t", index=False)

    mk_p = tmp_path / "mk.tsv"
    pd.DataFrame({"Taxon": ["k__Bacteria;g__Bacillus;s__subtilis"], "MK1": [20], "MK2": [20], "MK3": [20]}).to_csv(mk_p, sep="\t", index=False)

    # 1. Missing qc_pass_both column with --only-qc-pass -> raises ValueError
    with pytest.raises(ValueError, match="qc_pass_both"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
            marker_table=mk_p, only_qc_pass=True, outdir=tmp_path / "out_no_col",
        )

    # 2. Invalid value in qc_pass_both -> raises ValueError
    meta_bad = tmp_path / "meta_bad.tsv"
    pd.DataFrame([
        {"biosample": "B1", "qc_pass_both": "true"},
        {"biosample": "B2", "qc_pass_both": "maybe"},
        {"biosample": "B3", "qc_pass_both": "false"},
    ]).to_csv(meta_bad, sep="\t", index=False)
    with pytest.raises(ValueError, match="invalid qc_pass_both"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, sample_metadata=meta_bad, shotgun_baseline=base_dir,
            shotgun_recovered=rec_dir, marker_table=mk_p, only_qc_pass=True, outdir=tmp_path / "out_bad_val",
        )

    # 3. Zero passing rows (all false/empty) -> raises ValueError
    meta_none = tmp_path / "meta_none.tsv"
    pd.DataFrame([
        {"biosample": "B1", "qc_pass_both": "false"},
        {"biosample": "B2", "qc_pass_both": ""},
    ]).to_csv(meta_none, sep="\t", index=False)
    with pytest.raises(ValueError, match="0 pairs passed"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, sample_metadata=meta_none, shotgun_baseline=base_dir,
            shotgun_recovered=rec_dir, marker_table=mk_p, only_qc_pass=True, outdir=tmp_path / "out_zero",
        )

    # 4. Mix of true, false, and unassessed/empty -> keeps passed only and reports excluded vs unassessed in report
    meta_mix = tmp_path / "meta_mix.tsv"
    pd.DataFrame([
        {"biosample": "B1", "qc_pass_both": "true"},
        {"biosample": "B2", "qc_pass_both": "false"},
    ]).to_csv(meta_mix, sep="\t", index=False)  # B3 missing -> unassessed
    res_mix = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, sample_metadata=meta_mix, shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir, marker_unit="count", marker_table=mk_p, only_qc_pass=True, outdir=tmp_path / "out_mix",
    )
    assert list(res_mix["candidates"]["biosample"]) == ["B1"]
    assert res_mix["qc_counts"] == {"initial": 3, "passed": 1, "failed": 1, "unassessed": 1}
    report_text = Path(res_mix["report_md"]).read_text()
    assert "1 passed, 1 excluded (failed), 1 excluded (unassessed/empty) out of 3 pair(s)" in report_text


def test_paired_marker_eval_manifest_lifecycle_and_generated_input_verification(tmp_path, monkeypatch):
    pm = _load_script_module("paired_marker_eval_manifest", PAIRED_MARKER_PY)

    feats = [{
        "feature_id": "t|1423|S", "accession": "1423", "label": "Bacillus subtilis",
        "identity_class": "taxon", "source": "background", "rank": "S", "lineage": "Bacteria;Bacillus subtilis",
    }]
    base_dir = _seal_files(
        tmp_path / "base",
        "taxa-table",
        {
            "counts.tsv": pd.DataFrame({"feature_id": ["t|1423|S"], "SG1": [0.0]}).to_csv(sep="\t", index=False),
            "features.tsv": pd.DataFrame(feats).to_csv(sep="\t", index=False),
        },
        {"step": "taxa-table"},
    )
    rec_dir = _seal_files(
        tmp_path / "rec",
        "taxa-table",
        {
            "counts.tsv": pd.DataFrame({"feature_id": ["t|1423|S"], "SG1": [18.0]}).to_csv(sep="\t", index=False),
            "features.tsv": pd.DataFrame(feats).to_csv(sep="\t", index=False),
        },
        {"step": "taxa-table"},
    )
    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([{
        "domain": "environment", "bioproject": "PM_SEAL", "biosample": "B1",
        "shotgun_run": "SG1", "marker_assay": "16S", "marker_run": "MK1",
    }]).to_csv(pairs_p, sep="\t", index=False)
    mk_p = tmp_path / "mk.tsv"
    pd.DataFrame({"Taxon": ["k__Bacteria;g__Bacillus;s__subtilis"], "MK1": [35]}).to_csv(mk_p, sep="\t", index=False)

    out_dir = tmp_path / "pm_sealed_out"
    pm.evaluate_paired_markers(
        pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
        marker_unit="count", marker_table=mk_p, outdir=out_dir,
    )
    assert (out_dir / manifest.MARKER).is_file()
    summ_p = out_dir / "paired_marker_summary.tsv"
    manifest.verify_consumed([summ_p, out_dir / "paired_marker_candidates.tsv"])

    # Interrupted in-place rerun leaves .unclassified_meta_generation without MANIFEST.json -> verify_consumed rejects
    real_seal = pm.manifest.seal

    def boom_seal(*args, **kwargs):
        raise RuntimeError("simulated interruption before seal")

    monkeypatch.setattr(pm.manifest, "seal", boom_seal)
    with pytest.raises(RuntimeError, match="simulated interruption"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
            marker_unit="count", marker_table=mk_p, outdir=out_dir,
        )
    monkeypatch.setattr(pm.manifest, "seal", real_seal)
    assert (out_dir / manifest.MARKER).is_file()
    assert not (out_dir / manifest.NAME).exists()
    with pytest.raises(manifest.ManifestError):
        manifest.verify_consumed([summ_p])

    # Unsealed unique_counts.tsv dropped into sealed recovered folder must be rejected
    unsealed_uniq = rec_dir / "unique_counts.tsv"
    pd.DataFrame({"feature_id": ["t|1423|S"], "SG1": [12.0]}).to_csv(unsealed_uniq, sep="\t", index=False)
    with pytest.raises(manifest.ManifestError):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=rec_dir,
            marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_unsealed_uniq",
        )
    unsealed_uniq.unlink()

    # Incomplete generated full-pipeline root (marker without MANIFEST.json) wrapping sealed merged table is rejected
    fp_root = tmp_path / "fp_incomplete"
    manifest.begin(fp_root, "full-pipeline")
    _seal_files(
        fp_root / "04_taxa_S_em" / "merged",
        "taxa-table --merge-panel",
        {
            "counts.tsv": pd.DataFrame({"feature_id": ["t|1423|S"], "SG1": [18.0]}).to_csv(sep="\t", index=False),
            "features.tsv": pd.DataFrame(feats).to_csv(sep="\t", index=False),
        },
        {"step": "taxa-table --merge-panel"},
    )
    with pytest.raises(manifest.ManifestError):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p, shotgun_baseline=base_dir, shotgun_recovered=fp_root,
            marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_fp_incomplete",
        )

    # Generated centrifuger_quant and kraken2 baseline/recovered folders must verify when manifest.is_generated holds
    cfr_q = (
        "name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
        "Bacillus subtilis\t1423\tspecies\t4200000\t20\t18\t1.0\n"
    )
    cfr_base = _seal_files(tmp_path / "cfr_gen_base", "classify-reads", {"SG1.quant.tsv": cfr_q}, {"step": "classify-reads"})
    (cfr_base / "SG1.quant.tsv").write_text(cfr_q.replace("\t20\t", "\t999\t"))
    with pytest.raises(manifest.ManifestError):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            shotgun_baseline=cfr_base, baseline_format="centrifuger_quant",
            shotgun_recovered=rec_dir, recovered_format="unclassified_meta",
            marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_cfr_tampered",
        )

    k2_rep = (
        "0.0\t0\t0\tU\t0\tunclassified\n"
        "100.0\t50\t0\tR\t1\troot\n"
        "100.0\t50\t0\tD\t2\t  Bacteria\n"
        "100.0\t50\t50\tS\t1423\t    Bacillus subtilis\n"
    )
    k2_rec = _seal_files(tmp_path / "k2_gen_rec", "classify-reads", {"SG1.kreport": k2_rep}, {"step": "classify-reads"})
    (k2_rec / manifest.NAME).unlink()
    with pytest.raises(manifest.ManifestError):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            shotgun_baseline=base_dir, baseline_format="unclassified_meta",
            shotgun_recovered=k2_rec, recovered_format="kraken2",
            marker_unit="count", marker_table=mk_p, outdir=tmp_path / "out_k2_unsealed",
        )
