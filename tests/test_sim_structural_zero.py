"""Tests for the P0-B structural-zero, low-depth, and global-null statistical simulation suite."""
from __future__ import annotations

import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
SIM_DIR = REPO_ROOT / "benchmarks" / "sim_structural_zero"
if str(SIM_DIR) not in sys.path:
    sys.path.insert(0, str(SIM_DIR))

from unclassified_meta import da, em, extract, taxa  # noqa: E402
import evaluate_sim  # noqa: E402
import plot_sim  # noqa: E402
import run_sim  # noqa: E402
import sim_generator  # noqa: E402


def test_generator_sz_leakage_invariants_and_em_crossing_leakage(tmp_path):
    cfg = sim_generator.SimConfig(regime="sz_leakage", depth=10_000, n_per_group=4, seed=101)
    sim_generator.generate_dataset(tmp_path / "ds", cfg)
    ds = tmp_path / "ds"

    truth = pd.read_csv(ds / "truth.tsv", sep="\t").set_index("feature_id")
    origin = pd.read_csv(ds / "origin.tsv", sep="\t", index_col="feature_id")
    singleton = pd.read_csv(ds / "singleton.tsv", sep="\t", index_col="feature_id")
    meta = pd.read_csv(ds / "meta.tsv", sep="\t")

    assert len(truth) == 50
    assert list(truth["component_ambig"].unique())[:5] == [0.10, 0.25, 0.40, 0.55, 0.70] or set(truth[truth["within_genus_idx"] < 8]["component_ambig"]) == {0.10, 0.25, 0.40, 0.55, 0.70}
    assert int(truth["is_changed"].sum()) == 12
    assert int((truth["true_lfc"] > 0).sum()) == 6
    assert int((truth["true_lfc"] < 0).sum()) == 6
    assert int(truth["is_true_zero"].sum()) == 10

    assert (origin.sum(axis=0) == 10_000).all()
    assert (singleton <= origin).all().all()

    ctrl_samples = list(meta.loc[meta["group"] == "control", "sample"])
    trt_samples = list(meta.loc[meta["group"] == "treated", "sample"])
    sz_ids = list(truth.index[truth["is_true_zero"]])

    # Truly absent in treated: 0 origin reads and 0 singleton reads in treated; >0 in control
    assert (origin.loc[sz_ids, trt_samples] == 0).all().all()
    assert (singleton.loc[sz_ids, trt_samples] == 0).all().all()
    assert (origin.loc[sz_ids, ctrl_samples].sum(axis=1) > 0).all()

    # Check crossing true-zero species (within_genus_idx == 0) in treated are non-dominated in EM and leak > 0
    crossing_sz = [f for f in sz_ids if truth.loc[f, "within_genus_idx"] == 0]
    assert len(crossing_sz) == 5
    reports = taxa.read_report_sheet(ds / "reports.tsv")
    taxa.build_table_from_per_read(
        reports, ds / "em", ds / "taxonomy/nodes.dmp", ds / "taxonomy/names.dmp",
        "S", (), "sim", 0, 0, assign="em", imputations=3, seed=101,
    )
    taxa.build_table_from_per_read(
        reports, ds / "lca", ds / "taxonomy/nodes.dmp", ds / "taxonomy/names.dmp",
        "S", (), "sim", 0, 0, assign="lca",
    )
    em_counts = pd.read_csv(ds / "em/counts.tsv", sep="\t", index_col="feature_id")
    uniq_counts = pd.read_csv(ds / "em/unique_counts.tsv", sep="\t", index_col="feature_id")
    lca_counts = pd.read_csv(ds / "lca/counts.tsv", sep="\t", index_col="feature_id")

    # Unique counts and LCA counts match singleton truth strictly
    pd.testing.assert_frame_equal(uniq_counts.reindex(singleton.index).fillna(0).astype(int), singleton, check_dtype=False)
    pd.testing.assert_frame_equal(lca_counts.reindex(singleton.index).fillna(0).astype(int), singleton, check_dtype=False)

    # Crossing SZ taxa receive > 0 fractional EM leakage in treated despite 0 unique reads
    assert (uniq_counts.loc[crossing_sz, trt_samples] == 0).all().all()
    assert float(em_counts.loc[crossing_sz, trt_samples].sum().sum()) > 0.0


def test_generator_low_depth_and_global_null_invariants(tmp_path):
    cfg_ld = sim_generator.SimConfig(regime="low_depth", depth=5_000, ambig_prob=0.60, n_per_group=4, seed=202)
    sim_generator.generate_dataset(tmp_path / "ld", cfg_ld)
    t_ld = pd.read_csv(tmp_path / "ld/truth.tsv", sep="\t")
    o_ld = pd.read_csv(tmp_path / "ld/origin.tsv", sep="\t", index_col="feature_id")
    assert (o_ld.sum(axis=0) == 5_000).all()
    assert not t_ld["is_true_zero"].any()
    assert int(t_ld["is_changed"].sum()) == 12
    assert int(t_ld["is_unchanged_sister"].sum()) == 30

    cfg_gn = sim_generator.SimConfig(regime="global_null", depth=10_000, n_per_group=4, seed=303)
    sim_generator.generate_dataset(tmp_path / "gn", cfg_gn)
    t_gn = pd.read_csv(tmp_path / "gn/truth.tsv", sep="\t")
    o_gn = pd.read_csv(tmp_path / "gn/origin.tsv", sep="\t", index_col="feature_id")
    assert (o_gn.sum(axis=0) == 10_000).all()
    assert not t_gn["is_changed"].any()
    assert (t_gn["true_lfc"] == 0.0).all()
    sz_both = list(t_gn.loc[t_gn["role"] == "true_zero_both", "feature_id"])
    assert len(sz_both) == 2
    assert (o_gn.loc[sz_both] == 0).all().all()


def test_even_split_and_bracken_style_allocators():
    classes = {
        ("101",): 100,
        ("100", "101"): 51,
        ("102", "103"): 3,
    }
    es = run_sim.allocate_even_split(classes)
    # 100 + 25.5 -> 126; 25.5 -> 26; 1.5 -> 2 each
    assert es == {"101": 126, "100": 26, "102": 2, "103": 2}

    br = run_sim.allocate_bracken_style(classes, prior_smooth=0.5)
    # Total classified reads strictly preserved: 100 + 51 + 3 = 154
    assert sum(br.values()) == 154
    # Species 101 gets almost all of ("100", "101"), leaving ~0 for 100
    assert br["101"] >= 150
    assert br.get("100", 0) <= 1
    assert br["102"] + br["103"] == 3


def test_prior_override_changes_imputation_leakage(tmp_path):
    # Single laminar pair where A ("100") has 0 unique reads and B ("101") has 100 unique + 100 shared
    tax_dir = tmp_path / "tax"
    sim_generator.write_taxonomy(tax_dir)
    cfr = tmp_path / "s00.cfr.tsv"
    lines = [sim_generator.HEADER]
    rid = 0
    for _ in range(100):
        lines.append(f"r{rid}\tref101\t101\t900\t0\t100\t100\t1\n")
        rid += 1
    for _ in range(100):
        lines.append(f"r{rid}\tref100\t100\t900\t0\t100\t100\t2\n")
        lines.append(f"r{rid}\tref101\t101\t900\t0\t100\t100\t2\n")
        rid += 1
    cfr.write_text("".join(lines))
    (tmp_path / "reports.tsv").write_text("sample\treport\ns00\ts00.cfr.tsv\n")

    cmds: list[dict] = []
    run_sim._run_cli(
        tmp_path, "p05",
        ["taxa-table", "--reports", "reports.tsv", "--per-read",
         "--nodes", str(tax_dir / "nodes.dmp"), "--names", str(tax_dir / "names.dmp"),
         "--taxonomy-name", "sim", "--rank", "S", "--assign", "em",
         "--imputations", "10", "--seed", "7", "-o", "em_05"],
        cmds, prior_override=0.5,
    )
    run_sim._run_cli(
        tmp_path, "p001",
        ["taxa-table", "--reports", "reports.tsv", "--per-read",
         "--nodes", str(tax_dir / "nodes.dmp"), "--names", str(tax_dir / "names.dmp"),
         "--taxonomy-name", "sim", "--rank", "S", "--assign", "em",
         "--imputations", "10", "--seed", "7", "-o", "em_001"],
        cmds, prior_override=0.01,
    )
    leak_05 = [
        int(pd.read_csv(tmp_path / f"em_05/imputations/counts_{m:03d}.tsv", sep="\t", index_col="feature_id").loc["sim|100|S", "s00"])
        if "sim|100|S" in pd.read_csv(tmp_path / f"em_05/imputations/counts_{m:03d}.tsv", sep="\t", index_col="feature_id").index else 0
        for m in range(1, 11)
    ]
    leak_001 = [
        int(pd.read_csv(tmp_path / f"em_001/imputations/counts_{m:03d}.tsv", sep="\t", index_col="feature_id").loc["sim|100|S", "s00"])
        if "sim|100|S" in pd.read_csv(tmp_path / f"em_001/imputations/counts_{m:03d}.tsv", sep="\t", index_col="feature_id").index else 0
        for m in range(1, 11)
    ]
    assert sum(leak_05) > sum(leak_001)
    assert sum(leak_001) <= 1


def test_evaluate_math_wilson_and_t_critical():
    lo, hi = evaluate_sim.wilson_ci(0, 10)
    assert lo == 0.0 and 0.25 < hi < 0.35
    lo2, hi2 = evaluate_sim.wilson_ci(5, 10)
    assert abs((lo2 + hi2) / 2.0 - 0.5) < 1e-9

    assert evaluate_sim.t_critical(math.inf) == pytest.approx(1.9599639845, abs=1e-7)
    assert evaluate_sim.t_critical(1.0) == pytest.approx(12.706204736, abs=1e-5)
    assert evaluate_sim.t_critical(10.0) == pytest.approx(2.228138852, abs=1e-6)
    assert math.isnan(evaluate_sim.t_critical(float("nan")))


def test_evaluate_and_plot_mocked_dataset(tmp_path):
    # Build synthetic dataset + mocked DA outputs to verify all evaluation columns and figures
    sim_root = tmp_path / "sim"
    ds = sim_root / "runs" / "sz_leakage__d20000__agrad__r001"
    cfg = sim_generator.SimConfig(regime="sz_leakage", depth=20_000, n_per_group=4, seed=42)
    sim_generator.generate_dataset(ds, cfg, taxonomy_dir=sim_root / "taxonomy")
    truth = pd.read_csv(ds / "truth.tsv", sep="\t")
    ids = list(truth["feature_id"])
    sz_ids = set(truth.loc[truth["is_true_zero"], "feature_id"])
    chg_ids = set(truth.loc[truth["is_changed"], "feature_id"])
    usis_chg_ids = set(truth.loc[truth["is_unchanged_sister"] & truth["shares_with_changed"], "feature_id"])

    def write_anc(outdir: Path, leaked_sz: bool, leak_sister: bool, hit_changed: bool) -> None:
        outdir.mkdir(parents=True, exist_ok=True)
        rows = []
        sz_rows = []
        for _, r in truth.iterrows():
            fid = r["feature_id"]
            is_sz = fid in sz_ids
            if is_sz and not leaked_sz:
                sz_rows.append((fid, fid, "TRUE", "treated", "TRUE", 0, 0.0))
                continue
            sz_rows.append((fid, fid, "FALSE", "", "FALSE", 2 if is_sz else 4, 1.0 if is_sz else 100.0))
            if is_sz and leaked_sz:
                lfc, se, p, q, diff = -4.0, 0.5, 1e-4, 0.002, "TRUE"
            elif fid in chg_ids:
                lfc = float(r["true_lfc"])
                se = 0.25
                p, q, diff = (1e-5, 0.0005, "TRUE") if hit_changed else (0.3, 0.5, "FALSE")
            elif fid in usis_chg_ids and leak_sister:
                lfc = 0.7 * math.copysign(1.0, float(r["changed_sister_lfc"]))
                se, p, q, diff = 0.25, 0.004, 0.02, "TRUE"
            else:
                lfc, se, p, q, diff = 0.02, 0.25, 0.8, 0.9, "FALSE"
            rows.append({
                "feature_id": fid, "label": fid,
                "lfc_grouptreated": lfc, "se_grouptreated": se, "W_grouptreated": lfc / se,
                "p_grouptreated": p, "q_grouptreated": q, "diff_grouptreated": diff,
                "passed_ss_grouptreated": diff, "diff_robust_grouptreated": diff,
            })
        pd.DataFrame(rows).to_csv(outdir / "ancombc2_results.tsv", sep="\t", index=False)
        pd.DataFrame(
            sz_rows,
            columns=[
                "feature_id", "label", "flagged_by_ancombc2", "absent_in_groups",
                "absent_in_a_group", "present_samples (group = treated)", "reads (group = treated)",
            ],
        ).to_csv(outdir / "structural_zeros.tsv", sep="\t", index=False)

    write_anc(ds / "da_lca", leaked_sz=False, leak_sister=False, hit_changed=True)
    write_anc(ds / "da_even_split", leaked_sz=True, leak_sister=True, hit_changed=True)
    write_anc(ds / "da_em", leaked_sz=True, leak_sister=False, hit_changed=True)

    # Mock MI results (catches SZ via incomplete fit, tests changed taxa)
    mi_rows = []
    mi_sz_rows = []
    for _, r in truth.iterrows():
        fid = r["feature_id"]
        if fid in sz_ids:
            mi_sz_rows.append((fid, fid, 5, 3, 0.6, "treated", "FALSE", "TRUE", 3))
            mi_rows.append({
                "feature_id": fid, "label": fid, "lfc_grouptreated": np.nan, "se_grouptreated": np.nan,
                "df_grouptreated": np.nan, "fmi_grouptreated": np.nan, "p_grouptreated": 1.0, "q_grouptreated": 1.0,
                "n_fits_grouptreated": 2, "status_grouptreated": "incomplete",
                "diff_grouptreated": "FALSE", "diff_robust_grouptreated": "FALSE",
            })
        else:
            lfc = float(r["true_lfc"]) if fid in chg_ids else 0.0
            se = 0.28
            p, q, diff = (1e-4, 0.002, "TRUE") if fid in chg_ids else (0.7, 0.85, "FALSE")
            mi_sz_rows.append((fid, fid, 5, 0, 0.0, "", "FALSE", "FALSE", 0))
            mi_rows.append({
                "feature_id": fid, "label": fid, "lfc_grouptreated": lfc, "se_grouptreated": se,
                "df_grouptreated": 8.5, "fmi_grouptreated": 0.02, "p_grouptreated": p, "q_grouptreated": q,
                "n_fits_grouptreated": 5, "status_grouptreated": "pooled",
                "diff_grouptreated": diff, "diff_robust_grouptreated": diff,
            })
    pd.DataFrame(mi_rows).to_csv(ds / "da_em/mi_results.tsv", sep="\t", index=False)
    pd.DataFrame(
        mi_sz_rows,
        columns=[
            "feature_id", "label", "n_fits", "n_fits_absent", "frac_fits_absent",
            "absent_in_groups", "absent_in_every_fit", "inconsistent", "n_fits_flagged_by_ancombc2",
        ],
    ).to_csv(ds / "da_em/mi_structural_zeros.tsv", sep="\t", index=False)

    # Mock da_robustness showing unguarded concordance false call on SZ vs unique_zero_in_group demotion
    rob = ds / "da_robustness"
    (rob / "fits/ancombc2__primary").mkdir(parents=True)
    shutil.copyfile(ds / "da_em/ancombc2_results.tsv", rob / "fits/ancombc2__primary/results.tsv")
    # Reformat primary standard columns
    p_df = pd.read_csv(ds / "da_em/ancombc2_results.tsv", sep="\t")
    pd.DataFrame({
        "feature_id": p_df["feature_id"], "term": "grouptreated",
        "effect": p_df["lfc_grouptreated"], "se": p_df["se_grouptreated"],
        "ci_low": p_df["lfc_grouptreated"] - 1.96 * p_df["se_grouptreated"],
        "ci_high": p_df["lfc_grouptreated"] + 1.96 * p_df["se_grouptreated"],
        "stat": p_df["W_grouptreated"], "p": p_df["p_grouptreated"], "q": p_df["q_grouptreated"],
        "effect_definition": "ANCOM-BC2",
    }).to_csv(rob / "fits/ancombc2__primary/results.tsv", sep="\t", index=False)

    rob_rows, conc_rows = [], []
    for _, r in truth.iterrows():
        fid = r["feature_id"]
        is_sz = fid in sz_ids
        is_chg = fid in chg_ids
        n_sig = 3 if (is_sz or is_chg) else 0
        agree = "all_significant_same_direction" if n_sig == 3 else "none"
        conc = "exploratory" if is_sz else ("high_confidence" if is_chg else "not_significant")
        rob_rows.append({
            "feature_id": fid, "label": fid, "term": "grouptreated",
            "unique_zero_in_group": "TRUE" if is_sz else "FALSE",
            "unique_zero_groups": "treated" if is_sz else "",
            "em_only_groups": "treated" if is_sz else "",
            "n_methods_significant": n_sig,
            "cross_method_agreement": agree,
            "conclusion": conc,
        })
        conc_rows.append({
            "feature_id": fid, "label": fid, "term": "grouptreated",
            "n_methods_tested": 3, "n_methods_significant": n_sig,
            "concordance": agree,
            "effect_ancombc2": -4.0 if is_sz else (float(r["true_lfc"]) if is_chg else 0.0),
            "q_ancombc2": 0.002 if (is_sz or is_chg) else 0.9,
        })
    pd.DataFrame(rob_rows).to_csv(rob / "robustness_summary.tsv", sep="\t", index=False)
    pd.DataFrame(conc_rows).to_csv(rob / "cross_method_concordance.tsv", sep="\t", index=False)

    # Add sensitivity sweep entry
    sens_dir = ds / "sensitivity/m10_p0.1/da_em"
    sens_dir.mkdir(parents=True)
    shutil.copyfile(ds / "da_em/mi_results.tsv", sens_dir / "mi_results.tsv")
    shutil.copyfile(ds / "da_em/mi_structural_zeros.tsv", sens_dir / "mi_structural_zeros.tsv")

    (ds / "run.json").write_text(json.dumps({
        "dataset": ds.name, "rep": 1, "regime": "sz_leakage", "depth": 20_000,
        "ambig_prob": None, "imputations": 5, "prior": 0.5, "status": "ok",
        "sensitivity": [{"tag": "m10_p0.1", "imputations": 10, "prior": 0.1}],
    }))

    out = evaluate_sim.evaluate_directory(sim_root)
    summ = out["summary_by_regime"].set_index("method")
    assert summ.loc["lca", "sz_false_call_rate"] == pytest.approx(0.0)
    assert summ.loc["even_split", "sz_false_call_rate"] == pytest.approx(1.0)
    assert summ.loc["even_split", "unchanged_sister_of_changed_fpr"] == pytest.approx(1.0)
    assert summ.loc["even_split", "sister_direction_error"] == pytest.approx(0.7, abs=0.05)
    assert summ.loc["em_expected", "sz_false_call_rate"] == pytest.approx(1.0)
    assert summ.loc["em_mi", "sz_false_call_rate"] == pytest.approx(0.0)
    assert summ.loc["robustness_concordant_unguarded", "sz_false_call_rate"] == pytest.approx(1.0)
    assert summ.loc["robustness_guarded", "sz_false_call_rate"] == pytest.approx(0.0)
    assert summ.loc["robustness_guarded", "sz_unique_zero_demoted_rate"] == pytest.approx(1.0)
    assert summ.loc["robustness_guarded", "power"] == pytest.approx(1.0)
    assert "sensitivity_summary" in out
    assert summ.loc["em_expected", "alt_fdr"] == 0.0
    assert summ.loc["em_mi", "sz_flagged_rate"] == 1.0
    assert math.isnan(summ.loc["lca", "power_mcse"])
    subset = out["per_species"].query("method == 'em_expected'").copy()
    first_zero = subset.index[subset.is_true_zero][0]
    subset.loc[first_zero, "absent_control"] = True  # now absent in BOTH groups
    subset.loc[subset.is_true_zero, "table_nonzero_in_absent"] = pd.NA
    subset.loc[first_zero, "table_nonzero_in_absent"] = True
    ds_metrics = evaluate_sim.dataset_level_metrics(subset).iloc[0]
    assert ds_metrics["alt_fdr"] == pytest.approx(1 / ds_metrics["total_called"])
    assert ds_metrics["any_null_call"] == 1
    assert ds_metrics["n_sz_table_assessed"] == 1
    assert ds_metrics["sz_nonzero_table_rate"] == 1
    assert pd.isna(ds_metrics["sz_unique_zero_demoted_rate"])

    figs = plot_sim.generate_plots(sim_root / "eval")
    assert len(figs) == 8
    # A rerun with only LCA may retain other methods' folders from an older generation.
    run_meta = json.loads((ds / "run.json").read_text())
    (ds / "run.json").write_text(json.dumps({**run_meta, "methods": ["lca"], "sensitivity": []}))
    current, sensitivity = evaluate_sim.extract_dataset(ds)
    assert set(current["method"]) == {"lca"}
    assert sensitivity.empty
    evaluate_sim.evaluate_directory(sim_root)
    assert pd.read_csv(sim_root / "eval/sensitivity_summary.tsv", sep="\t").empty
    for f in figs:
        assert f.exists() and f.stat().st_size > 1000


def test_real_end_to_end_smoke_all_methods(tmp_path, rscript_three_methods):
    sim_root = tmp_path / "e2e"
    rc = run_sim.main([
        "-o", str(sim_root),
        "--regimes", "sz_leakage",
        "--sz-depths", "5000",
        "--rep-start", "1",
        "--rep-end", "1",
        "--n-per-group", "4",
        "--imputations", "2",
        "--bootstraps", "2",
        "--boot-fits", "2",
        "--real-fits", "2",
        "--mc-samples", "32",
        "--prv-cuts", "",
        "--workers", "1",
        "--threads", "6",
    ])
    assert rc == 0
    out = evaluate_sim.evaluate_directory(sim_root)
    summ = out["summary_by_regime"]
    expected_methods = {
        "lca", "even_split", "bracken_style", "em_expected", "em_mi",
        "robustness_guarded", "robustness_concordant_unguarded",
    }
    assert expected_methods <= set(summ["method"])
    figs = plot_sim.generate_plots(sim_root / "eval")
    assert len(figs) >= 4


def test_structural_zero_metrics_use_actual_absent_groups_and_missingness(tmp_path):
    truth = pd.DataFrame({"feature_id": ["a", "b", "c", "d", "e"],
                          "is_true_zero": [True] * 5,
                          "absent_control": [False, False, True, False, False],
                          "absent_treated": [True] * 5})
    path = tmp_path / "mi_results.tsv"
    pd.DataFrame({"feature_id": truth["feature_id"], "lfc_grouptreated": [1.0] * 5}).to_csv(path, sep="\t", index=False)
    sz = tmp_path / "mi_structural_zeros.tsv"
    pd.DataFrame({
        "feature_id": ["a","b","c","d"],
        "n_fits": [4,4,4,4], "n_fits_absent": [4,4,4,0], "frac_fits_absent": [1.,1.,1.,0.],
        "absent_in_groups": ["control", "treated", "control,treated (3); treated (1)", ""],
        "n_fits_flagged_by_ancombc2": [4,0,2,0],
    }).to_csv(sz, sep="\t", index=False)
    obs = evaluate_sim._extract_ancombc2_method(truth, path, sz, "em_mi").set_index("feature_id")
    assert obs.loc["a", "table_nonzero_in_absent"] == True
    assert obs.loc["b", "table_nonzero_in_absent"] == False
    assert obs.loc["c", "table_nonzero_in_absent"] == True
    assert obs.loc["d", "table_nonzero_in_absent"] == True
    assert pd.isna(obs.loc["e", "table_nonzero_in_absent"])
    assert obs.loc["a", "flagged_struc_zero"] == True
    assert obs.loc["b", "flagged_struc_zero"] == False
    assert obs.loc["c", "sz_frac_fits_absent"] == pytest.approx(0.75)
    assert pd.isna(obs.loc["e", "flagged_struc_zero"])
    missing = evaluate_sim._extract_ancombc2_method(truth, path, None, "lca")
    assert missing["table_nonzero_in_absent"].isna().all()
    sd = tmp_path / "structural_zeros.tsv"
    pd.DataFrame({"feature_id": ["c","d"], "present_samples (group = treated)": [0,1]}).to_csv(sd, sep="\t", index=False)
    primary = evaluate_sim._extract_ancombc2_method(truth, path, sd, "em_expected").set_index("feature_id")
    assert pd.isna(primary.loc["c", "table_nonzero_in_absent"])
    assert primary.loc["d", "table_nonzero_in_absent"] == True


def test_evaluate_sim_estimable_rate_mcse_and_manifest_sealing(tmp_path):
    from unclassified_meta import manifest

    sim_root = tmp_path / "sim_mcse"
    # Two independent low_depth replicates + two global_null replicates to verify exact estimable rate & MCSEs
    for rep, estimable_frac, hit_rate in [(1, 1.0, 1.0), (2, 0.5, 0.5)]:
        ds = sim_root / "runs" / f"low_depth__d5000__a0.50__r00{rep}"
        cfg = sim_generator.SimConfig(regime="low_depth", depth=5000, ambig_prob=0.50, n_per_group=4, seed=100 + rep)
        sim_generator.generate_dataset(ds, cfg, taxonomy_dir=sim_root / "taxonomy")
        truth = pd.read_csv(ds / "truth.tsv", sep="\t")
        chg_ids = sorted(truth.loc[truth["is_changed"], "feature_id"])
        n_est = int(round(len(chg_ids) * estimable_frac))
        est_set = set(chg_ids[:n_est])
        hit_set = set(chg_ids[:int(round(len(chg_ids) * hit_rate))])

        da_em = ds / "da_em"
        manifest.begin(da_em, "da")
        anc_rows, sz_rows, mi_rows, mi_sz_rows = [], [], [], []
        for _, r in truth.iterrows():
            fid = r["feature_id"]
            if fid in chg_ids and fid not in est_set:
                # Incomplete / non-estimable changed feature (e.g. dropout in low depth: NaN LFC/SE/df)
                sz_rows.append((fid, fid, "TRUE", "treated", "TRUE", 0, 0.0))
                mi_sz_rows.append((fid, fid, 5, 4, 0.8, "treated", "FALSE", "TRUE", 4))
                mi_rows.append({
                    "feature_id": fid, "label": fid, "lfc_grouptreated": np.nan, "se_grouptreated": np.nan,
                    "df_grouptreated": np.nan, "fmi_grouptreated": np.nan, "p_grouptreated": 1.0, "q_grouptreated": 1.0,
                    "n_fits_grouptreated": 1, "status_grouptreated": "incomplete",
                    "diff_grouptreated": "FALSE", "diff_robust_grouptreated": "FALSE",
                })
                continue
            lfc = float(r["true_lfc"]) if fid in chg_ids else 0.0
            se = 0.20
            is_hit = fid in hit_set
            p, q, diff = (1e-4, 0.002, "TRUE") if is_hit else (0.6, 0.8, "FALSE")
            sz_rows.append((fid, fid, "FALSE", "", "FALSE", 4, 50.0))
            anc_rows.append({
                "feature_id": fid, "label": fid,
                "lfc_grouptreated": lfc, "se_grouptreated": se, "W_grouptreated": lfc / se if se else 0.0,
                "p_grouptreated": p, "q_grouptreated": q, "diff_grouptreated": diff,
                "passed_ss_grouptreated": diff, "diff_robust_grouptreated": diff,
            })
            mi_sz_rows.append((fid, fid, 5, 0, 0.0, "", "FALSE", "FALSE", 0))
            mi_rows.append({
                "feature_id": fid, "label": fid, "lfc_grouptreated": lfc, "se_grouptreated": se,
                "df_grouptreated": 10.0, "fmi_grouptreated": 0.05, "p_grouptreated": p, "q_grouptreated": q,
                "n_fits_grouptreated": 5, "status_grouptreated": "pooled",
                "diff_grouptreated": diff, "diff_robust_grouptreated": diff,
            })
        pd.DataFrame(anc_rows).to_csv(da_em / "ancombc2_results.tsv", sep="\t", index=False)
        pd.DataFrame(sz_rows, columns=[
            "feature_id", "label", "flagged_by_ancombc2", "absent_in_groups",
            "absent_in_a_group", "present_samples (group = treated)", "reads (group = treated)",
        ]).to_csv(da_em / "structural_zeros.tsv", sep="\t", index=False)
        pd.DataFrame(mi_rows).to_csv(da_em / "mi_results.tsv", sep="\t", index=False)
        pd.DataFrame(mi_sz_rows, columns=[
            "feature_id", "label", "n_fits", "n_fits_absent", "frac_fits_absent",
            "absent_in_groups", "absent_in_every_fit", "inconsistent", "n_fits_flagged_by_ancombc2",
        ]).to_csv(da_em / "mi_structural_zeros.tsv", sep="\t", index=False)
        manifest.seal(
            da_em,
            ["ancombc2_results.tsv", "structural_zeros.tsv", "mi_results.tsv", "mi_structural_zeros.tsv"],
            {"step": "da"},
        )
        (ds / "run.json").write_text(json.dumps({
            "dataset": ds.name, "rep": rep, "regime": "low_depth", "depth": 5000,
            "ambig_prob": 0.50, "imputations": 5, "prior": 0.5, "status": "ok",
            "methods": ["em_mi"], "sensitivity": [],
        }))

    for rep, n_fp in [(1, 0), (2, 5)]:
        ds_gn = sim_root / "runs" / f"global_null__d10000__agrad__r00{rep}"
        cfg_gn = sim_generator.SimConfig(regime="global_null", depth=10_000, n_per_group=4, seed=200 + rep)
        sim_generator.generate_dataset(ds_gn, cfg_gn, taxonomy_dir=sim_root / "taxonomy")
        truth_gn = pd.read_csv(ds_gn / "truth.tsv", sep="\t")
        da_lca = ds_gn / "da_lca"
        manifest.begin(da_lca, "da")
        fp_set = set(truth_gn["feature_id"].iloc[:n_fp])
        anc_gn = []
        for _, r in truth_gn.iterrows():
            fid = r["feature_id"]
            is_fp = fid in fp_set
            anc_gn.append({
                "feature_id": fid, "label": fid,
                "lfc_grouptreated": 0.8 if is_fp else 0.0, "se_grouptreated": 0.2,
                "W_grouptreated": 4.0 if is_fp else 0.0,
                "p_grouptreated": 0.001 if is_fp else 0.7,
                "q_grouptreated": 0.01 if is_fp else 0.9,
                "diff_grouptreated": "TRUE" if is_fp else "FALSE",
                "passed_ss_grouptreated": "TRUE" if is_fp else "FALSE",
                "diff_robust_grouptreated": "TRUE" if is_fp else "FALSE",
            })
        pd.DataFrame(anc_gn).to_csv(da_lca / "ancombc2_results.tsv", sep="\t", index=False)
        manifest.seal(da_lca, ["ancombc2_results.tsv"], {"step": "da"})
        (ds_gn / "run.json").write_text(json.dumps({
            "dataset": ds_gn.name, "rep": rep, "regime": "global_null", "depth": 10_000,
            "ambig_prob": None, "imputations": 5, "prior": 0.5, "status": "ok",
            "methods": ["lca"], "sensitivity": [],
        }))

    eval_dir = sim_root / "eval"
    out = evaluate_sim.evaluate_directory(sim_root, eval_dir)

    # Producer seal verification on eval_dir
    assert (eval_dir / manifest.MARKER).read_text().strip() == "evaluate-sim"
    rec_ev = manifest.verify(
        eval_dir,
        required=("per_species_results.tsv", "per_dataset_metrics.tsv", "summary_by_regime.tsv",
                  "summary_by_ambiguity.tsv", "sensitivity_summary.tsv"),
    )
    assert rec_ev["step"] == "evaluate-sim"
    manifest.verify_consumed([eval_dir / "summary_by_regime.tsv", eval_dir / "sensitivity_summary.tsv"])

    summ = out["summary_by_regime"]
    low_mi = summ[(summ["regime"] == "low_depth") & (summ["method"] == "em_mi")].iloc[0]
    # Replicate 1 has changed_estimable_rate=1.0, rep 2 has 0.5 -> mean=0.75, SEM=0.25
    assert low_mi["changed_estimable_rate"] == pytest.approx(0.75)
    assert low_mi["changed_estimable_rate_mcse"] == pytest.approx(0.25)
    assert low_mi["power"] == pytest.approx(0.75)
    assert low_mi["power_mcse"] == pytest.approx(0.25)
    for col in ("changed_cov_centered_mcse", "unchanged_sister_bh_fpr_mcse", "alt_fdr", "alt_fdr_mcse"):
        assert col in summ.columns

    sens = out["sensitivity_summary"]
    assert {"changed_estimable_rate", "changed_estimable_rate_mcse", "power_mcse",
            "changed_cov_centered_mcse", "unchanged_sister_bh_fpr_mcse", "alt_fdr_mcse"} <= set(sens.columns)

    gn_lca = summ[(summ["regime"] == "global_null") & (summ["method"] == "lca")].iloc[0]
    # 50 total null species: rep 1 has 0/50=0.0, rep 2 has 5/50=0.10 -> mean=0.05, SEM=0.05
    assert gn_lca["global_null_fpr"] == pytest.approx(0.05)
    assert gn_lca["global_null_fpr_mcse"] == pytest.approx(0.05)

    # Consumer verification: tampering with a sealed da_* folder must raise ManifestError
    tampered_da = sim_root / "runs" / "global_null__d10000__agrad__r001" / "da_lca" / "ancombc2_results.tsv"
    tampered_da.write_text(tampered_da.read_text() + "\n")
    with pytest.raises(manifest.ManifestError):
        evaluate_sim.evaluate_directory(sim_root, tmp_path / "eval_tampered")

