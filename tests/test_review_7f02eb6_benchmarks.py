"""Regression tests for 2026-12-08 review findings (commit 7f02eb6) across benchmarks."""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.metagenomics_eval import adapters, plot_benchmark, run_benchmark, score_benchmark
from unclassified_meta import manifest

SBATCH_PATH = REPO_ROOT / "benchmarks" / "metagenomics_eval" / "easymetagenome_compare.sbatch"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    assert spec is not None and spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _seal_folder(
    folder: Path,
    producer: str,
    files_content: dict[str, str],
    record: dict,
    name: str = manifest.NAME,
) -> Path:
    manifest.begin(folder, producer, name=name)
    for rel, content in files_content.items():
        p = folder / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
    manifest.seal(folder, list(files_content.keys()), record, name=name)
    return folder


# ---------------------------------------------------------------------------
# 1. Standards #2 (P1): step_resources.tsv sealed in MANIFEST.json for figures
# ---------------------------------------------------------------------------


def test_standards2_step_resources_sealed_in_benchmark_manifest(tmp_path, monkeypatch):
    truth_p = tmp_path / "truth.tsv"
    pd.DataFrame([
        {
            "sample": "S1",
            "taxon_id": "562",
            "taxon_name": "Escherichia coli",
            "rank": "S",
            "db_status": "in_db",
            "sister_taxid": "",
            "true_read_pairs": 10,
            "true_prop_total": 1.0,
            "true_prop_microbial": 1.0,
        },
    ]).to_csv(truth_p, sep="\t", index=False)
    ctx = adapters.load_truth_context(truth_p)

    counts = pd.DataFrame({"S1": [10.0]}, index=["562"])
    props = pd.DataFrame({"S1": [1.0]}, index=["562"])
    meta = pd.DataFrame([{
        "feature_key": "562",
        "raw_feature_ids": "562",
        "taxon_id": "562",
        "label": "Escherichia coli",
        "rank": "S",
        "source": "kraken2",
        "identity_class": "taxon",
        "match_rule": "exact_taxid",
    }])
    prof = adapters.MethodProfile(
        method="kraken2_baseline",
        rank="S",
        samples=["S1"],
        counts=counts,
        proportions=props,
        feature_meta=meta,
        sample_totals={"S1": 10.0},
    )

    # Part A: Pre-existing step_resources.tsv in outdir before score_benchmark seals
    pre_out = tmp_path / "pre_existing_resources"
    pre_out.mkdir(parents=True)
    pd.DataFrame([
        {"method": "kraken2_baseline", "step": "kraken2_S1", "wall_s": 0.4, "cpu_s": 0.3, "peak_rss_mb": 16.0},
    ]).to_csv(pre_out / "step_resources.tsv", sep="\t", index=False)

    score_benchmark.score_multiple([prof], ctx, outdir=pre_out)
    rec_pre = manifest.verify(
        pre_out,
        required=(
            "benchmark_summary.tsv",
            "benchmark_per_sample.tsv",
            "benchmark_per_taxon.tsv",
            "benchmark_report.md",
            "step_resources.tsv",
        ),
    )
    assert "step_resources.tsv" in rec_pre["artifacts"]
    manifest.verify_file(pre_out / "step_resources.tsv")
    manifest.verify_consumed([
        pre_out / "benchmark_summary.tsv",
        pre_out / "benchmark_per_taxon.tsv",
        pre_out / "step_resources.tsv",
    ])

    # Part B: run_benchmark._run_local_benchmark_in_dir seals step_resources.tsv LAST
    mock_dir = tmp_path / "mock_run"
    mock_dir.mkdir()
    truth_df = pd.DataFrame([
        {
            "sample": "A1",
            "group": "A",
            "taxon_id": "91001",
            "taxon_name": "Mockbacter alpha",
            "rank": "S",
            "category": "bacteria",
            "db_status": "in_db",
            "sister_taxid": "",
            "ref_accession": "",
            "true_read_pairs": 10,
            "true_prop_total": 1.0,
            "true_prop_microbial": 1.0,
        },
    ])
    truth_df.to_csv(mock_dir / "truth.tsv", sep="\t", index=False)
    pd.DataFrame([{"decoy_id": "host_decoy", "A1": 0}]).to_csv(mock_dir / "truth_decoys.tsv", sep="\t", index=False)
    r1 = mock_dir / "A1_R1.fq"
    r2 = mock_dir / "A1_R2.fq"
    seq = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    r1.write_text(f"@A1_tax91001_0/1\n{seq}\n+\n{'I' * len(seq)}\n")
    r2.write_text(f"@A1_tax91001_0/2\n{seq}\n+\n{'I' * len(seq)}\n")
    pd.DataFrame([{"sample": "A1", "r1": str(r1), "r2": str(r2)}]).to_csv(
        mock_dir / "samplesheet.raw.tsv", sep="\t", index=False
    )
    k2_db = mock_dir / "kraken2_db"
    k2_db.mkdir()
    for name in ("hash.k2d", "opts.k2d", "taxo.k2d"):
        (k2_db / name).write_text("stub\n")

    def _fake_measure_command(cmd, *, env=None, cwd=None, check=True):
        if cmd[0] == "kraken2":
            k_out = Path(cmd[cmd.index("--output") + 1])
            k_rep = Path(cmd[cmd.index("--report") + 1])
            k_out.write_text("C\tA1_tax91001_0\t91001\n")
            k_rep.write_text("0.00\t0\t0\tU\t0\tunclassified\n100.00\t10\t0\tR\t1\troot\n100.00\t10\t10\tS\t91001\t  Mockbacter alpha\n")
        elif "taxa-table" in cmd:
            od = Path(cmd[cmd.index("-o") + 1])
            _seal_folder(
                od,
                "taxa-table",
                {
                    "counts.tsv": "feature_id\tA1\nmock_k2|91001|S\t10\n",
                    "features.tsv": "feature_id\tlabel\taccession\tidentity_class\trank\nmock_k2|91001|S\tMockbacter alpha\t91001\ttaxon\tS\n",
                    "ledger.tsv": "sample\tinput_fragments\tunclassified\nA1\t10\t0\n",
                },
                {"step": "taxa-table", "rank": "S", "namespace": "mock_k2"},
            )
            _seal_folder(
                od / "merged",
                "taxa-table --merge-panel",
                {
                    "counts.tsv": "feature_id\tA1\nmock_k2|91001|S\t10\n",
                    "features.tsv": "feature_id\tlabel\taccession\tidentity_class\trank\tsource\nmock_k2|91001|S\tMockbacter alpha\t91001\ttaxon\tS\tbackground\n",
                    "reconciliation.tsv": "sample\treads_scope\treconstructed_total\ttotal_input_reads\tdifference\tstatus\nA1\tunclassified\t10\t10\t0\tok\n",
                },
                {
                    "step": "taxa-table --merge-panel",
                    "taxa_dir": str(od.resolve()),
                    "taxa_manifest_sha256": manifest.sha256(od / manifest.NAME),
                },
            )
        return {"returncode": 0, "wall_s": 0.1, "cpu_s": 0.1, "peak_rss_mb": 12.0, "stdout": "", "stderr": ""}

    monkeypatch.setattr(shutil_mod := __import__("shutil"), "which", lambda name: "/usr/bin/kraken2" if name == "kraken2" else None)
    monkeypatch.setattr(score_benchmark, "measure_command", _fake_measure_command)
    # Bypass read-level origin count check in fake 1-read stub
    monkeypatch.setattr(
        adapters,
        "parse_kraken2_reports",
        lambda reps, **kw: adapters.MethodProfile(
            method=kw.get("method_name", "kraken2_baseline"),
            rank="S",
            samples=["A1"],
            counts=pd.DataFrame({"A1": [10.0]}, index=["91001"]),
            proportions=pd.DataFrame({"A1": [1.0]}, index=["91001"]),
            feature_meta=pd.DataFrame([{
                "feature_key": "91001", "raw_feature_ids": "91001", "taxon_id": "91001",
                "label": "Mockbacter alpha", "rank": "S", "source": "kraken2",
                "identity_class": "taxon", "match_rule": "exact_taxid",
            }]),
            sample_totals={"A1": 10.0},
        ),
    )

    bench_out = tmp_path / "bench_run"
    res = run_benchmark.run_local_benchmark(
        bench_out, mock_dir=mock_dir, tracks=("kraken2",), make_plots=False
    )
    results_dir = Path(res["results_dir"])
    manifest.verify(
        results_dir,
        required=(
            "benchmark_summary.tsv",
            "benchmark_per_sample.tsv",
            "benchmark_per_taxon.tsv",
            "benchmark_report.md",
            "step_resources.tsv",
        ),
    )
    manifest.verify_file(results_dir / "step_resources.tsv")
    manifest.verify_consumed([results_dir / "step_resources.tsv"])


# ---------------------------------------------------------------------------
# 2. Standards #3 (P1): standalone taxa-table ignores unrelated ../ledger.tsv
# ---------------------------------------------------------------------------


def test_standards3_standalone_taxa_table_ignores_unrelated_parent_ledger(tmp_path):
    workspace = tmp_path / "workspace"
    standalone = workspace / "standalone_taxa"
    _seal_folder(
        standalone,
        "taxa-table",
        {
            "counts.tsv": "feature_id\tS1\ntax|562|S\t10\n",
            "features.tsv": "feature_id\tlabel\taccession\tidentity_class\trank\ntax|562|S\tEscherichia coli\t562\ttaxon\tS\n",
        },
        {"step": "taxa-table", "rank": "S", "namespace": "tax"},
    )
    standalone_mf_sha = manifest.sha256(standalone / manifest.NAME)

    prof_before = adapters.parse_unclassified_meta(standalone, rank="S")
    assert prof_before.sample_totals is None
    assert prof_before.proportions.loc["562", "S1"] == pytest.approx(1.0)

    # Drop an unrelated ledger.tsv in parent directory (workspace/ledger.tsv) with total 1000
    (workspace / "ledger.tsv").write_text("sample\tinput_fragments\tunclassified\nS1\t1000\t990\n")

    prof_after = adapters.parse_unclassified_meta(standalone, rank="S")
    assert manifest.sha256(standalone / manifest.NAME) == standalone_mf_sha
    assert prof_after.sample_totals is None
    assert prof_after.proportions.loc["562", "S1"] == pytest.approx(1.0)

    # Conversely, a genuine merged output linked via taxa_dir / taxa_manifest_sha256 DOES verify & read parent ledger
    parent_taxa = tmp_path / "linked_parent"
    _seal_folder(
        parent_taxa,
        "taxa-table",
        {
            "counts.tsv": "feature_id\tS1\ntax|562|S\t10\n",
            "features.tsv": "feature_id\tlabel\taccession\tidentity_class\trank\ntax|562|S\tEscherichia coli\t562\ttaxon\tS\n",
            "ledger.tsv": "sample\tinput_fragments\tunclassified\nS1\t1000\t990\n",
        },
        {"step": "taxa-table", "rank": "S", "namespace": "tax"},
    )
    parent_sha = manifest.sha256(parent_taxa / manifest.NAME)
    merged_dir = parent_taxa / "merged"
    _seal_folder(
        merged_dir,
        "taxa-table --merge-panel",
        {
            "counts.tsv": "feature_id\tS1\ntax|562|S\t10\n",
            "features.tsv": "feature_id\tlabel\taccession\tidentity_class\trank\tsource\ntax|562|S\tEscherichia coli\t562\ttaxon\tS\tbackground\n",
        },
        {
            "step": "taxa-table --merge-panel",
            "reads_scope": "unclassified",
            "taxa_dir": str(parent_taxa.resolve()),
            "taxa_manifest_sha256": parent_sha,
        },
    )
    prof_merged = adapters.parse_unclassified_meta(merged_dir, rank="S")
    assert prof_merged.sample_totals == {"S1": 1000.0}
    assert prof_merged.proportions.loc["562", "S1"] == pytest.approx(0.01)

    # Tampering with the linked parent ledger.tsv must fail manifest verification
    (parent_taxa / "ledger.tsv").write_text("sample\tinput_fragments\tunclassified\nS1\t5000\t4990\n")
    with pytest.raises(manifest.ManifestError):
        adapters.parse_unclassified_meta(merged_dir, rank="S")


# ---------------------------------------------------------------------------
# 3. Spec #2 (P1): easymetagenome_compare.sbatch shared preprocess outside full_run
# ---------------------------------------------------------------------------


def test_spec2_easymetagenome_compare_sbatch_passes_full_pipeline_preflight(tmp_path):
    syntax = subprocess.run(["bash", "-n", str(SBATCH_PATH)], capture_output=True, text=True)
    assert syntax.returncode == 0, syntax.stderr

    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    for mate in (1, 2):
        (raw_dir / f"S1_raw_{mate}.fastq").write_text(
            f"@S1_r0/{mate}\n" + "ACGT" * 20 + "\n+\n" + "IIII" * 20 + "\n"
        )
    samplesheet = tmp_path / "samples.tsv"
    samplesheet.write_text(
        f"sample\tr1\tr2\nS1\t{raw_dir / 'S1_raw_1.fastq'}\t{raw_dir / 'S1_raw_2.fastq'}\n"
    )

    cfr_dir = tmp_path / "cfr_idx"
    cfr_dir.mkdir()
    cfr_prefix = cfr_dir / "core"
    (cfr_dir / "core.1.cfr").write_text("stub\n")
    tax_dir = tmp_path / "tax"
    tax_dir.mkdir()
    (tax_dir / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (tax_dir / "names.dmp").write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    refs_dir = tmp_path / "refs"
    refs_dir.mkdir()

    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    fastp_stub = mock_bin / "fastp"
    fastp_stub.write_text(
        f"#!{sys.executable}\n"
        "import gzip, sys\n"
        "args = sys.argv[1:]\n"
        "def get(flag): return args[args.index(flag) + 1] if flag in args else None\n"
        "for inf, outf in [(get('-i'), get('-o')), (get('-I'), get('-O'))]:\n"
        "    if inf and outf:\n"
        "        data = gzip.open(inf, 'rb').read() if inf.endswith('.gz') else open(inf, 'rb').read()\n"
        "        with (gzip.open(outf, 'wb') if outf.endswith('.gz') else open(outf, 'wb')) as fh:\n"
        "            fh.write(data)\n"
        "for jf in ('-j', '-h'):\n"
        "    p = get(jf)\n"
        "    if p: open(p, 'w').write('{}')\n"
    )
    fastp_stub.chmod(0o755)

    # Intercept python -m unclassified_meta.cli full-pipeline ONLY after real cli.main() preflight & _guard pass!
    sitecustomize_dir = tmp_path / "sitecustomize_hook"
    sitecustomize_dir.mkdir()
    preflight_marker = tmp_path / "full_pipeline_preflight_passed.txt"
    (sitecustomize_dir / "sitecustomize.py").write_text(
        "from pathlib import Path\n"
        "from unclassified_meta import full_pipeline\n"
        "def _record_after_preflight(cfg, **kwargs):\n"
        f"    Path({str(preflight_marker)!r}).write_text(str(cfg['outdir']) + '\\t' + str(kwargs.get('samples_path', '')))\n"
        "    out = Path(cfg['outdir'])\n"
        "    out.mkdir(parents=True, exist_ok=True)\n"
        "    summ = out / 'full_pipeline_summary.tsv'\n"
        "    summ.write_text('stage\\tstep\\toutdir\\tstatus\\n2_classify\\tclassify-reads\\t' + str(out) + '\\tcompleted\\n')\n"
        "    return summ\n"
        "full_pipeline.run_full_pipeline = _record_after_preflight\n"
    )

    outdir = tmp_path / "sbatch_full_out"
    py_bin = str(Path(sys.executable).parent)
    env = os.environ.copy()
    # The sbatch requires a sealed code copy (non-empty COMMIT, no deployment lock).
    code_dir = tmp_path / "code_copy"
    code_dir.mkdir()
    for sub in ("src", "benchmarks"):
        (code_dir / sub).symlink_to(REPO_ROOT / sub)
    (code_dir / "COMMIT").write_text("test\n")
    env.update({
        "CODE_DIR": str(code_dir),
        "SAMPLESHEET": str(samplesheet),
        "OUTDIR": str(outdir),
        "MODE": "dna",
        "DOMAIN": "environment",
        "THREADS": "1",
        "CENTRIFUGER_DB": str(cfr_prefix),
        "CENTRIFUGER_TAX": str(tax_dir),
        "REFS_DIR": str(refs_dir),
        "RANK": "S",
        "UM_BIN": f"{mock_bin}:{py_bin}",
        "EASY_BIN": str(mock_bin),
    })
    for k in ("KRAKEN2_DB", "METAPHLAN_DB", "KNEADDATA_DB", "TRUTH_TSV"):
        env.pop(k, None)

    # Prepend sitecustomize_dir via PYTHONSTARTUP/PYTHONPATH wrapper python in mock_bin so sbatch's export PYTHONPATH still loads hook
    py_wrap = mock_bin / "python"
    py_wrap.write_text(
        "#!/usr/bin/env bash\n"
        f'export PYTHONPATH="{sitecustomize_dir}:${{PYTHONPATH:-}}"\n'
        f'exec "{sys.executable}" "$@"\n'
    )
    py_wrap.chmod(0o755)

    run = subprocess.run(["bash", str(SBATCH_PATH)], env=env, capture_output=True, text=True)
    assert run.returncode == 0, f"STDOUT:\n{run.stdout}\nSTDERR:\n{run.stderr}"
    assert "lies inside the output folder" not in (run.stdout + run.stderr)
    assert preflight_marker.is_file(), "full-pipeline did not pass real cli.main() preflight"

    full_out_str, clean_sheet_str = preflight_marker.read_text().split("\t")
    full_out_p = Path(full_out_str).resolve()
    clean_sheet_p = Path(clean_sheet_str).resolve()
    easy_out_p = (outdir / "easy_metagenome").resolve()

    assert clean_sheet_p.is_file()
    assert full_out_p not in clean_sheet_p.parents
    assert easy_out_p not in clean_sheet_p.parents


# ---------------------------------------------------------------------------
# 4. Spec #6 (P2): invariant total-input denominator & pred_prop in [0, 1]
# ---------------------------------------------------------------------------


def test_spec6_invariant_total_input_denominator_and_negative_control_bounds(tmp_path):
    # Sample S1: 10 target microbial reads + 90 negative-control / host decoy reads (total = 100)
    truth_p = tmp_path / "truth.tsv"
    pd.DataFrame([
        {
            "sample": "S1",
            "taxon_id": "562",
            "taxon_name": "Escherichia coli",
            "rank": "S",
            "db_status": "in_db",
            "sister_taxid": "",
            "true_read_pairs": 10,
            "true_prop_total": 0.10,
            "true_prop_microbial": 1.0,
        },
    ]).to_csv(truth_p, sep="\t", index=False)
    dec_p = tmp_path / "truth_decoys.tsv"
    pd.DataFrame([{"decoy_id": "host_decoy", "S1": 90}]).to_csv(dec_p, sep="\t", index=False)
    ctx = adapters.load_truth_context(truth_p)

    # 1. Accurate classification: 10 target reads + 90 decoy reads
    acc_counts = pd.DataFrame({"S1": [10.0, 90.0]}, index=["562", "decoy:taxid_33092"])
    acc_props = pd.DataFrame({"S1": [0.10, 0.90]}, index=["562", "decoy:taxid_33092"])
    acc_meta = pd.DataFrame([
        {
            "feature_key": "562", "raw_feature_ids": "562", "taxon_id": "562",
            "label": "Escherichia coli", "rank": "S", "source": "cfr",
            "identity_class": "taxon", "match_rule": "exact_taxid",
        },
        {
            "feature_key": "decoy:taxid_33092", "raw_feature_ids": "33092", "taxon_id": "33092",
            "label": "Testplant host", "rank": "S", "source": "cfr",
            "identity_class": "taxon", "match_rule": "decoy_taxid",
        },
    ])
    prof_acc = adapters.MethodProfile(
        method="accurate_10_90", rank="S", samples=["S1"],
        counts=acc_counts, proportions=acc_props, feature_meta=acc_meta,
        sample_totals={"S1": 100.0},
    )

    # 2. Varying target predictions (10, 50, 95) in the same 100-read sample
    varying_profiles = [prof_acc]
    for pred_n in (10, 50, 95):
        c_df = pd.DataFrame({"S1": [float(pred_n)]}, index=["562"])
        p_df = pd.DataFrame({"S1": [1.0]}, index=["562"])
        m_df = acc_meta.iloc[[0]].copy()
        varying_profiles.append(
            adapters.MethodProfile(
                method=f"pred_{pred_n}", rank="S", samples=["S1"],
                counts=c_df, proportions=p_df, feature_meta=m_df,
            )
        )

    scores_dir = tmp_path / "scores_spec6"
    summ, per_sample, per_taxon = score_benchmark.score_multiple(
        varying_profiles, ctx, truth_decoys_tsv=dec_p, outdir=scores_dir
    )

    # Every pred_prop and true_prop across all rows (including decoys/negative controls) must lie in [0, 1]
    assert (per_taxon["pred_prop"] >= 0.0).all()
    assert (per_taxon["pred_prop"] <= 1.0).all()
    assert (per_taxon["true_prop"] >= 0.0).all()
    assert (per_taxon["true_prop"] <= 1.0).all()

    pt_acc = per_taxon[per_taxon["method"] == "accurate_10_90"].set_index("feature_key")
    assert pt_acc.loc["decoy:taxid_33092", "pred_prop"] == pytest.approx(0.90)
    assert pt_acc.loc["562", "true_prop"] == pytest.approx(0.10)
    assert pt_acc.loc["562", "pred_prop"] == pytest.approx(0.10)
    assert pt_acc.loc["562", "abs_prop_error"] == pytest.approx(0.0)
    # Within-target composition is separated cleanly into *_composition_prop
    assert "pred_composition_prop" in pt_acc.columns
    assert "true_composition_prop" in pt_acc.columns
    assert pt_acc.loc["562", "true_composition_prop"] == pytest.approx(1.0)
    assert pt_acc.loc["562", "pred_composition_prop"] == pytest.approx(1.0)
    assert pt_acc.loc["decoy:taxid_33092", "pred_composition_prop"] == pytest.approx(0.0)

    # Target predictions 10, 50, 95 use the same 100-read denominator -> 0.10, 0.50, 0.95 (NOT 1.0, 1.0, 1.0!)
    for pred_n, expected_prop in [(10, 0.10), (50, 0.50), (95, 0.95)]:
        row = per_taxon[(per_taxon["method"] == f"pred_{pred_n}") & (per_taxon["feature_key"] == "562")].iloc[0]
        assert row["pred_prop"] == pytest.approx(expected_prop)
        assert row["pred_composition_prop"] == pytest.approx(1.0)

    # Verify plot_abundance_scatter keeps axes bounded to <= 1.05 and consistent across subplots
    captured_figs = []
    orig_save = plot_benchmark._save_fig
    try:
        plot_benchmark._save_fig = lambda fig, stem: (captured_figs.append(fig) or [])
        plot_benchmark.plot_abundance_scatter(per_taxon, scores_dir / "figures")
        fig = captured_figs[0]
        xlims = [ax.get_xlim() for ax in fig.axes if ax.axison]
        ylims = [ax.get_ylim() for ax in fig.axes if ax.axison]
        assert all(hi <= 1.05 + 1e-6 for _, hi in xlims)
        assert all(hi <= 1.05 + 1e-6 for _, hi in ylims)
        assert len(set(xlims)) == 1
    finally:
        for f in captured_figs:
            plot_benchmark.plt.close(f)
        plot_benchmark._save_fig = orig_save
