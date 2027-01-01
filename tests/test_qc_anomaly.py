"""Public CLI, anti-circularity, and domain/batch invariants for sample QC anomaly detection."""
from __future__ import annotations

import csv
import json
import math

import numpy as np
import pytest

from benchmarks.qc_anomaly import main


FIELDS = (
    "sample_id",
    "unit_id",
    "batch_id",
    "domain",
    "assay",
    "split",
    "rule_flag",
    "independent_qc_status",
    "total_reads",
    "host_fraction",
    "rrna_fraction",
    "unclassified_fraction",
    "unique_support_fraction",
    "duplication_rate",
)


def sigmoid(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-x))


def write_table(path, rows, fieldnames=FIELDS):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_table(path):
    with path.open(newline="") as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def make_env_dna_cohort() -> list[dict[str, str]]:
    """Environmental DNA cohort where log depth and logit unique support co-vary positively."""
    rng = np.random.default_rng(20261208)
    rows: list[dict[str, str]] = []

    for b_idx, batch_id in enumerate(("train_b1", "train_b2")):
        batch_depth_shift = 0.25 * b_idx
        for i in range(18):
            latent = rng.normal(0.0, 1.0)
            log_reads = 14.0 + batch_depth_shift + 0.45 * latent + rng.normal(0.0, 0.07)
            logit_unique = 0.80 + 0.55 * latent + rng.normal(0.0, 0.08)
            logit_host = -2.80 + rng.normal(0.0, 0.20)
            logit_rrna = -3.10 + rng.normal(0.0, 0.20)
            logit_unclass = -1.10 + rng.normal(0.0, 0.20)
            dup = float(np.clip(0.10 + rng.normal(0.0, 0.015), 0.01, 0.90))
            sid = f"tr_{b_idx}_{i}"
            rows.append(
                dict(
                    sample_id=sid,
                    unit_id=f"u_{sid}",
                    batch_id=batch_id,
                    domain="environment",
                    assay="dna",
                    split="train",
                    rule_flag="0",
                    independent_qc_status="normal",
                    total_reads=str(int(round(math.expm1(log_reads)))),
                    host_fraction=f"{sigmoid(logit_host):.6f}",
                    rrna_fraction=f"{sigmoid(logit_rrna):.6f}",
                    unclassified_fraction=f"{sigmoid(logit_unclass):.6f}",
                    unique_support_fraction=f"{sigmoid(logit_unique):.6f}",
                    duplication_rate=f"{dup:.6f}",
                )
            )

    for i in range(10):
        latent = -0.8 + 0.18 * i
        log_reads = 14.1 + 0.45 * latent
        logit_unique = 0.82 + 0.55 * latent
        sid = f"te_norm_{i}"
        rows.append(
            dict(
                sample_id=sid,
                unit_id=f"u_{sid}",
                batch_id="test_b1",
                domain="environment",
                assay="dna",
                split="test",
                rule_flag="0",
                independent_qc_status="normal",
                total_reads=str(int(round(math.expm1(log_reads)))),
                host_fraction=f"{sigmoid(-2.80):.6f}",
                rrna_fraction=f"{sigmoid(-3.10):.6f}",
                unclassified_fraction=f"{sigmoid(-1.10):.6f}",
                unique_support_fraction=f"{sigmoid(logit_unique):.6f}",
                duplication_rate="0.100000",
            )
        )

    # Normal sample with slightly elevated duplication that triggers the brittle univariate rule (false alarm).
    rows.append(
        dict(
            sample_id="te_rule_false_alarm",
            unit_id="u_te_rule_false_alarm",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="1",
            independent_qc_status="normal",
            total_reads=str(int(round(math.expm1(14.1)))),
            host_fraction=f"{sigmoid(-2.80):.6f}",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(0.82):.6f}",
            duplication_rate="0.125000",
        )
    )

    # Combinatorial anomaly: individually moderate (+1.6 SD depth, -1.6 SD unique support),
    # well inside univariate bounds (rule_flag=0), but strongly off-diagonal jointly.
    rows.append(
        dict(
            sample_id="te_combinatorial_anom",
            unit_id="u_te_combinatorial_anom",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="0",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(14.75)))),
            host_fraction=f"{sigmoid(-2.80):.6f}",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(-0.10):.6f}",
            duplication_rate="0.100000",
        )
    )
    return rows


def test_combinatorial_anomaly_caught_at_matched_rule_budget_with_attribution(tmp_path):
    rows = make_env_dna_cohort()
    table = tmp_path / "qc.tsv"
    write_table(table, rows)

    main(["fit", "--table", str(table), "--out", str(tmp_path / "model")])
    main(["score", "--table", str(table), "--model", str(tmp_path / "model"), "--out", str(tmp_path / "scored")])
    main(
        [
            "evaluate",
            "--table",
            str(table),
            "--model",
            str(tmp_path / "model"),
            "--review-budgets",
            "3,5",
            "--out",
            str(tmp_path / "eval"),
        ]
    )

    scored = read_table(tmp_path / "scored" / "qc_scores.tsv")
    extra_cols = {"anomaly_score", "anomaly_rank_in_stratum", "top_contributing_metrics"}
    assert [{k: v for k, v in r.items() if k not in extra_cols} for r in scored] == rows
    assert all(float(r["anomaly_score"]) >= 0.0 for r in scored)

    comb = next(r for r in scored if r["sample_id"] == "te_combinatorial_anom")
    assert comb["anomaly_rank_in_stratum"] == "1"
    contrib = comb["top_contributing_metrics"]
    assert "logit_unique_support_fraction(-" in contrib
    assert "log_total_reads(+" in contrib

    comparison = read_table(tmp_path / "eval" / "review_budget_comparison.tsv")
    at_k1 = [r for r in comparison if r["split"] == "test" and r["review_budget_k"] == "1"]
    by_method = {r["method"]: r for r in at_k1}
    assert set(by_method) == {"existing_rule", "multivariate_anomaly_rank"}

    assert by_method["existing_rule"]["confirmed_anomalies_found"] == "0"
    assert by_method["existing_rule"]["false_alarms_on_normal"] == "1"
    assert by_method["existing_rule"]["missed_confirmed_anomalies"] == "1"

    assert by_method["multivariate_anomaly_rank"]["confirmed_anomalies_found"] == "1"
    assert by_method["multivariate_anomaly_rank"]["additional_found_vs_rule"] == "1"
    assert by_method["multivariate_anomaly_rank"]["false_alarms_on_normal"] == "0"
    assert by_method["multivariate_anomaly_rank"]["missed_confirmed_anomalies"] == "0"

    fit_prov = json.loads((tmp_path / "model" / "provenance.json").read_text())
    eval_prov = json.loads((tmp_path / "eval" / "provenance.json").read_text())
    assert fit_prov["model_sha256"] == eval_prov["model_sha256"]
    assert "covariance_sha256" in fit_prov


def test_domain_aware_baseline_distinguishes_plant_rna_from_env_dna_host_fraction(tmp_path):
    rng = np.random.default_rng(37002)
    rows = make_env_dna_cohort()

    # Add plant RNA training reference where 90-95% host fraction (~0.93) is completely normal.
    for b_idx, batch_id in enumerate(("plant_tr_b1", "plant_tr_b2")):
        for i in range(12):
            sid = f"plant_tr_{b_idx}_{i}"
            rows.append(
                dict(
                    sample_id=sid,
                    unit_id=f"u_{sid}",
                    batch_id=batch_id,
                    domain="plant",
                    assay="rna",
                    split="train",
                    rule_flag="1",  # naive global host>0.5 rule falsely flags normal plant RNA
                    independent_qc_status="normal",
                    total_reads=str(int(round(math.expm1(14.5 + rng.normal(0.0, 0.25))))),
                    host_fraction=f"{sigmoid(2.59 + rng.normal(0.0, 0.22)):.6f}",  # sigmoid(2.59) ~= 0.930
                    rrna_fraction=f"{sigmoid(-2.40 + rng.normal(0.0, 0.20)):.6f}",
                    unclassified_fraction=f"{sigmoid(-2.80 + rng.normal(0.0, 0.20)):.6f}",
                    unique_support_fraction=f"{sigmoid(0.60 + rng.normal(0.0, 0.20)):.6f}",
                    duplication_rate=f"{float(np.clip(0.14 + rng.normal(0.0, 0.02), 0.01, 0.90)):.6f}",
                )
            )

    # Plant RNA test samples: 0.93 host fraction is normal; one true rRNA depletion failure exists.
    for i in range(6):
        sid = f"plant_te_norm_{i}"
        rows.append(
            dict(
                sample_id=sid,
                unit_id=f"u_{sid}",
                batch_id="plant_te_b1",
                domain="plant",
                assay="rna",
                split="test",
                rule_flag="1",
                independent_qc_status="normal",
                total_reads=str(int(round(math.expm1(14.5)))),
                host_fraction="0.930000",
                rrna_fraction=f"{sigmoid(-2.40 + 0.05 * (i - 2.5)):.6f}",
                unclassified_fraction=f"{sigmoid(-2.80):.6f}",
                unique_support_fraction=f"{sigmoid(0.60):.6f}",
                duplication_rate="0.140000",
            )
        )
    rows.append(
        dict(
            sample_id="plant_te_rrna_spike",
            unit_id="u_plant_te_rrna_spike",
            batch_id="plant_te_b1",
            domain="plant",
            assay="rna",
            split="test",
            rule_flag="1",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(14.5)))),
            host_fraction="0.930000",
            rrna_fraction="0.650000",
            unclassified_fraction=f"{sigmoid(-2.80):.6f}",
            unique_support_fraction=f"{sigmoid(0.60):.6f}",
            duplication_rate="0.140000",
        )
    )

    # Environment DNA sample with 0.93 host fraction after host-depletion (severe failure).
    rows.append(
        dict(
            sample_id="env_te_host_093",
            unit_id="u_env_te_host_093",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="1",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(14.1)))),
            host_fraction="0.930000",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(0.82):.6f}",
            duplication_rate="0.100000",
        )
    )

    table = tmp_path / "multi_domain.tsv"
    write_table(table, rows)
    main(["fit", "--table", str(table), "--out", str(tmp_path / "model")])
    main(["score", "--table", str(table), "--model", str(tmp_path / "model"), "--out", str(tmp_path / "scored")])

    scored = {r["sample_id"]: r for r in read_table(tmp_path / "scored" / "qc_scores.tsv")}
    plant_norm = scored["plant_te_norm_0"]
    env_high_host = scored["env_te_host_093"]

    assert float(plant_norm["anomaly_score"]) < 1.5
    assert int(plant_norm["anomaly_rank_in_stratum"]) > 1
    assert "logit_host_fraction" not in scored["plant_te_rrna_spike"]["top_contributing_metrics"].split(";")[0]

    assert float(env_high_host["anomaly_score"]) > 15.0
    assert env_high_host["anomaly_rank_in_stratum"] == "1"
    assert env_high_host["top_contributing_metrics"].split(";")[0].startswith("logit_host_fraction(+")


def test_multi_batch_random_intercept_preserves_unseen_batch_reference(tmp_path):
    rng = np.random.default_rng(37003)
    rows: list[dict[str, str]] = []

    # Asymmetric training batches: batch A has 24 samples at log_reads~13.5, batch B has 6 samples at log_reads~15.5.
    for batch_id, n_samples, depth_center in (("b_shallow", 24, 13.5), ("b_deep", 6, 15.5)):
        for i in range(n_samples):
            sid = f"{batch_id}_{i}"
            rows.append(
                dict(
                    sample_id=sid,
                    unit_id=f"u_{sid}",
                    batch_id=batch_id,
                    domain="plant",
                    assay="dna",
                    split="train",
                    rule_flag="0",
                    independent_qc_status="normal",
                    total_reads=str(int(round(math.expm1(depth_center + rng.normal(0.0, 0.10))))),
                    host_fraction=f"{sigmoid(1.20 + rng.normal(0.0, 0.12)):.6f}",
                    rrna_fraction=f"{sigmoid(-3.00 + rng.normal(0.0, 0.12)):.6f}",
                    unclassified_fraction=f"{sigmoid(-1.50 + rng.normal(0.0, 0.12)):.6f}",
                    unique_support_fraction=f"{sigmoid(0.70 + rng.normal(0.0, 0.12)):.6f}",
                    duplication_rate=f"{float(np.clip(0.11 + rng.normal(0.0, 0.015), 0.01, 0.90)):.6f}",
                )
            )

    # Unseen held-out batch sequenced deeply (log_reads~15.5): normal samples must not suffer a huge depth penalty.
    for i in range(6):
        sid = f"unseen_deep_norm_{i}"
        rows.append(
            dict(
                sample_id=sid,
                unit_id=f"u_{sid}",
                batch_id="b_unseen_deep",
                domain="plant",
                assay="dna",
                split="test",
                rule_flag="0",
                independent_qc_status="normal",
                total_reads=str(int(round(math.expm1(15.5)))),
                host_fraction=f"{sigmoid(1.20):.6f}",
                rrna_fraction=f"{sigmoid(-3.00):.6f}",
                unclassified_fraction=f"{sigmoid(-1.50):.6f}",
                unique_support_fraction=f"{sigmoid(0.70):.6f}",
                duplication_rate="0.110000",
            )
        )
    rows.append(
        dict(
            sample_id="unseen_deep_anom",
            unit_id="u_unseen_deep_anom",
            batch_id="b_unseen_deep",
            domain="plant",
            assay="dna",
            split="test",
            rule_flag="0",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(15.5)))),
            host_fraction=f"{sigmoid(1.20):.6f}",
            rrna_fraction=f"{sigmoid(-3.00):.6f}",
            unclassified_fraction=f"{sigmoid(-1.50):.6f}",
            unique_support_fraction=f"{sigmoid(-0.20):.6f}",
            duplication_rate="0.110000",
        )
    )

    table = tmp_path / "batch_shift.tsv"
    write_table(table, rows)
    main(["fit", "--table", str(table), "--out", str(tmp_path / "adj_model")])
    main(["score", "--table", str(table), "--model", str(tmp_path / "adj_model"), "--out", str(tmp_path / "adj_scored")])
    main(["fit", "--no-batch-adjustment", "--table", str(table), "--out", str(tmp_path / "noadj_model")])
    main(["score", "--table", str(table), "--model", str(tmp_path / "noadj_model"), "--out", str(tmp_path / "noadj_scored")])

    adj = {r["sample_id"]: r for r in read_table(tmp_path / "adj_scored" / "qc_scores.tsv")}
    noadj = {r["sample_id"]: r for r in read_table(tmp_path / "noadj_scored" / "qc_scores.tsv")}

    # Without batch adjustment, normal deep-batch samples look like >10z anomalies;
    # with random-intercept adjustment, b_deep sits at the 6D normal expectation (~sqrt(6) ~= 2.45)
    # and an unseen deep-sequenced normal sample has score < 1.0.
    assert float(noadj["b_deep_0"]["anomaly_score"]) > 10.0
    b_deep_scores = [float(adj[f"b_deep_{i}"]["anomaly_score"]) for i in range(6)]
    assert np.median(b_deep_scores) < 3.0
    assert float(noadj["unseen_deep_norm_0"]["anomaly_score"]) > 10.0
    assert float(adj["unseen_deep_norm_0"]["anomaly_score"]) < 1.5
    assert float(adj["unseen_deep_anom"]["anomaly_score"]) > 5.0
    assert adj["unseen_deep_anom"]["anomaly_rank_in_stratum"] == "1"
    assert adj["unseen_deep_anom"]["top_contributing_metrics"].split(";")[0].startswith("logit_unique_support_fraction(-")


def test_pending_review_and_unlabeled_samples_excluded_from_precision_recall_denominators(tmp_path):
    rows = make_env_dna_cohort()
    # Add two extreme-looking pending/unlabeled samples (one rule_flag=1, one rule_flag=0) that must never
    # inflate confirmed_anomalies_found or false_alarms_on_normal.
    rows.append(
        dict(
            sample_id="te_pending_extreme",
            unit_id="u_te_pending_extreme",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="1",
            independent_qc_status="pending_review",
            total_reads=str(int(round(math.expm1(14.1)))),
            host_fraction="0.960000",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(0.82):.6f}",
            duplication_rate="0.100000",
        )
    )
    rows.append(
        dict(
            sample_id="te_unlabeled_na",
            unit_id="u_te_unlabeled_na",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="0",
            independent_qc_status="NA",
            total_reads=str(int(round(math.expm1(14.1)))),
            host_fraction="0.910000",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(0.82):.6f}",
            duplication_rate="0.100000",
        )
    )

    table = tmp_path / "pending.tsv"
    write_table(table, rows)
    main(["fit", "--table", str(table), "--out", str(tmp_path / "model")])
    main(
        [
            "evaluate",
            "--table",
            str(table),
            "--model",
            str(tmp_path / "model"),
            "--review-budgets",
            "3",
            "--out",
            str(tmp_path / "eval"),
        ]
    )

    summary = read_table(tmp_path / "eval" / "stratum_summary.tsv")
    assert len(summary) == 1
    s = summary[0]
    assert s["n_total"] == "14"
    assert s["n_confirmed_anomaly"] == "1"
    assert s["n_normal"] == "11"
    assert s["n_pending_review"] == "2"
    assert s["roc_auc"] == "1.000000"
    assert s["average_precision"] == "1.000000"

    comp = read_table(tmp_path / "eval" / "review_budget_comparison.tsv")
    mv_top3 = next(r for r in comp if r["method"] == "multivariate_anomaly_rank" and r["review_budget_k"] == "3")
    # Top 3 contains the 2 extreme pending/NA samples + the 1 confirmed combinatorial anomaly: 0 false alarms on normal!
    assert mv_top3["confirmed_anomalies_found"] == "1"
    assert mv_top3["false_alarms_on_normal"] == "0"
    assert mv_top3["pending_review_in_top_k"] == "2"

    rule_at_2 = next(r for r in comp if r["method"] == "existing_rule" and r["review_budget_k"] == "2")
    # Rule flagged te_rule_false_alarm (normal) + te_pending_extreme (pending_review): 0 confirmed, 1 normal FA, 1 pending.
    assert rule_at_2["confirmed_anomalies_found"] == "0"
    assert rule_at_2["false_alarms_on_normal"] == "1"
    assert rule_at_2["pending_review_in_top_k"] == "1"


@pytest.mark.parametrize(
    "field,leaked_value",
    [
        ("unit_id", "u_tr_0_0"),
        ("batch_id", "train_b1"),
        ("sample_id", "tr_0_0"),
    ],
)
def test_unit_id_and_batch_id_overlap_rejected_across_combined_and_separate_tables(tmp_path, field, leaked_value):
    rows = make_env_dna_cohort()

    # 1. Combined table overlap rejected during fit.
    combined_bad = [dict(r) for r in rows]
    first_test = next(r for r in combined_bad if r["split"] == "test")
    first_test[field] = leaked_value
    bad_path = tmp_path / f"combined_bad_{field}.tsv"
    write_table(bad_path, combined_bad)
    with pytest.raises(ValueError, match="overlap|duplicate"):
        main(["fit", "--table", str(bad_path), "--out", str(tmp_path / f"bad_fit_{field}")])

    # 2. Separate train-only fit followed by held-out test evaluation checks saved training_ids.
    train_only = [dict(r) for r in rows if r["split"] == "train"]
    train_path = tmp_path / f"train_{field}.tsv"
    write_table(train_path, train_only)
    model_dir = tmp_path / f"clean_fit_{field}"
    main(["fit", "--table", str(train_path), "--out", str(model_dir)])

    heldout_bad = [dict(r) for r in rows if r["split"] == "test"]
    heldout_bad[0][field] = leaked_value
    heldout_path = tmp_path / f"heldout_bad_{field}.tsv"
    write_table(heldout_path, heldout_bad)
    with pytest.raises(ValueError, match="overlap"):
        main(["evaluate", "--table", str(heldout_path), "--model", str(model_dir), "--out", str(tmp_path / f"bad_eval_{field}")])


def test_anti_circularity_fit_is_blind_to_rule_flag_and_held_out_splits_and_excludes_train_anomalies(tmp_path):
    rows_a = make_env_dna_cohort()
    # Add a known confirmed_anomaly in training with extreme corrupted values; clean fit must exclude it.
    corrupted_train = dict(
        sample_id="tr_known_corrupt",
        unit_id="u_tr_known_corrupt",
        batch_id="train_b1",
        domain="environment",
        assay="dna",
        split="train",
        rule_flag="0",
        independent_qc_status="confirmed_anomaly",
        total_reads="50",
        host_fraction="0.999000",
        rrna_fraction="0.999000",
        unclassified_fraction="0.999000",
        unique_support_fraction="0.001000",
        duplication_rate="0.990000",
    )
    clean_train = [dict(r) for r in rows_a if r["split"] == "train"]
    with_corrupt = clean_train + [corrupted_train]

    t_clean = tmp_path / "train_clean.tsv"
    t_with_corrupt = tmp_path / "train_with_corrupt.tsv"
    write_table(t_clean, clean_train)
    write_table(t_with_corrupt, with_corrupt)
    main(["fit", "--table", str(t_clean), "--out", str(tmp_path / "m_clean")])
    main(["fit", "--table", str(t_with_corrupt), "--out", str(tmp_path / "m_corrupt")])

    m_clean = json.loads((tmp_path / "m_clean" / "model.json").read_text())
    m_corrupt = json.loads((tmp_path / "m_corrupt" / "model.json").read_text())
    assert m_clean["strata"] == m_corrupt["strata"]
    assert "tr_known_corrupt" in m_corrupt["training_ids"]["sample_id"]

    # Flipping every rule_flag in training and mutating all held-out test rows must produce identical model.json bytes.
    rows_b = [dict(r) for r in rows_a]
    for r in rows_b:
        r["rule_flag"] = "1" if r["rule_flag"] == "0" else "0"
        if r["split"] == "test":
            r["independent_qc_status"] = "confirmed_anomaly"
            r["host_fraction"] = "0.990000"
    t_a = tmp_path / "a.tsv"
    t_b = tmp_path / "b.tsv"
    write_table(t_a, rows_a)
    write_table(t_b, rows_b)
    main(["fit", "--table", str(t_a), "--out", str(tmp_path / "fit_a")])
    main(["fit", "--table", str(t_b), "--out", str(tmp_path / "fit_b")])
    assert (tmp_path / "fit_a" / "model.json").read_bytes() == (tmp_path / "fit_b" / "model.json").read_bytes()


def test_adoption_gate_refuses_low_anomaly_counts_and_caps_at_human_review_ranking(tmp_path):
    base_rows = make_env_dna_cohort()

    # Case 1: Only 4 confirmed anomalies (< 5) — even with 100% precision/recall and +4 over rule,
    # recommendation MUST remain 'do_not_adopt_auto_exclusion'.
    small_rows = [dict(r) for r in base_rows]
    for i in range(3):
        small_rows.append(
            dict(
                sample_id=f"te_extra_anom_{i}",
                unit_id=f"u_te_extra_anom_{i}",
                batch_id="test_b1",
                domain="environment",
                assay="dna",
                split="test",
                rule_flag="0",
                independent_qc_status="confirmed_anomaly",
                total_reads=str(int(round(math.expm1(14.8 + 0.05 * i)))),
                host_fraction=f"{sigmoid(-2.80):.6f}",
                rrna_fraction=f"{sigmoid(-3.10):.6f}",
                unclassified_fraction=f"{sigmoid(-1.10):.6f}",
                unique_support_fraction=f"{sigmoid(-0.20 - 0.05 * i):.6f}",
                duplication_rate="0.100000",
            )
        )
    small_path = tmp_path / "small_anom.tsv"
    write_table(small_path, small_rows)
    main(["fit", "--table", str(small_path), "--out", str(tmp_path / "model_small")])
    main(["evaluate", "--table", str(small_path), "--model", str(tmp_path / "model_small"), "--out", str(tmp_path / "eval_small")])

    small_summary = read_table(tmp_path / "eval_small" / "stratum_summary.tsv")[0]
    assert small_summary["n_confirmed_anomaly"] == "4"
    assert float(small_summary["additional_found_at_matched_fp"]) == 4.0
    assert small_summary["recommendation"] == "do_not_adopt_auto_exclusion"
    assert json.loads((tmp_path / "eval_small" / "provenance.json").read_text())["overall_recommendation"] == "do_not_adopt_auto_exclusion"

    # Case 2: 5 confirmed anomalies (>= 5) with additional detections > 0 at matched false alarms ->
    # recommends 'ranking_for_human_review_only' (never automatic exclusion).
    enough_rows = [dict(r) for r in small_rows]
    enough_rows.append(
        dict(
            sample_id="te_extra_anom_4",
            unit_id="u_te_extra_anom_4",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="0",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(15.0)))),
            host_fraction=f"{sigmoid(-2.80):.6f}",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(-0.40):.6f}",
            duplication_rate="0.100000",
        )
    )
    enough_path = tmp_path / "enough_anom.tsv"
    write_table(enough_path, enough_rows)
    main(["evaluate", "--table", str(enough_path), "--model", str(tmp_path / "model_small"), "--out", str(tmp_path / "eval_enough")])

    enough_summary = read_table(tmp_path / "eval_enough" / "stratum_summary.tsv")[0]
    assert enough_summary["n_confirmed_anomaly"] == "5"
    assert float(enough_summary["additional_found_at_matched_fp"]) == 5.0
    assert enough_summary["recommendation"] == "ranking_for_human_review_only"
    assert json.loads((tmp_path / "eval_enough" / "provenance.json").read_text())["overall_recommendation"] == "ranking_for_human_review_only"


def test_provenance_tamper_and_upstream_manifest_verification(tmp_path):
    from unclassified_meta import manifest

    rows = make_env_dna_cohort()
    # Publish input table inside a sealed upstream generation directory and verify tamper detection.
    upstream_dir = tmp_path / "upstream"
    manifest.begin(upstream_dir, "qc-table-prep", "provenance.json")
    table = upstream_dir / "qc.tsv"
    write_table(table, rows)
    manifest.seal(upstream_dir, ["qc.tsv"], {"producer": "qc-table-prep"}, name="provenance.json")

    model_dir = tmp_path / "model"
    main(["fit", "--table", str(table), "--out", str(model_dir)])

    # Tamper with model.json after sealing -> score & evaluate must reject.
    tampered_model = tmp_path / "tampered_model"
    main(["fit", "--table", str(table), "--out", str(tampered_model)])
    (tampered_model / "model.json").write_text("{}\n")
    with pytest.raises(ValueError, match="changed"):
        main(["score", "--table", str(table), "--model", str(tampered_model), "--out", str(tmp_path / "bad_score")])
    with pytest.raises(ValueError, match="changed"):
        main(["evaluate", "--table", str(table), "--model", str(tampered_model), "--out", str(tmp_path / "bad_eval")])

    # Delete provenance.json in a marked generation folder -> must reject incomplete generation.
    unsealed_model = tmp_path / "unsealed_model"
    main(["fit", "--table", str(table), "--out", str(unsealed_model)])
    (unsealed_model / "provenance.json").unlink()
    with pytest.raises(ValueError, match="no manifest"):
        main(["score", "--table", str(table), "--model", str(unsealed_model), "--out", str(tmp_path / "bad_unsealed")])

    # Tamper with upstream sealed qc.tsv -> fit must reject via manifest.verify_consumed.
    table.write_text(table.read_text() + "\n")
    with pytest.raises(ValueError, match="changed"):
        main(["fit", "--table", str(table), "--out", str(tmp_path / "bad_upstream_fit")])


def test_pretransformed_metrics_reference_external_splits_and_zero_anomaly_strata(tmp_path):
    import subprocess
    import sys

    pre_fields = (
        "sample_id",
        "unit_id",
        "batch_id",
        "domain",
        "assay",
        "split",
        "rule_flag",
        "independent_qc_status",
        "log_total_reads",
        "logit_host_fraction",
        "logit_unique_support_fraction",
        "duplication_rate",
    )
    rows = []
    for i in range(8):
        z = -0.7 + 0.2 * i
        rows.append(
            dict(
                sample_id=f"ref_{i}",
                unit_id=f"u_ref_{i}",
                batch_id="ref_b1",
                domain="host_tissue",
                assay="rna",
                split="reference",
                rule_flag="0",
                independent_qc_status="normal",
                log_total_reads=f"{14.0 + 0.4 * z:.4f}",
                logit_host_fraction=f"{2.8 + 0.1 * (i % 3 - 1):.4f}",
                logit_unique_support_fraction=f"{0.5 + 0.4 * z:.4f}",
                duplication_rate="0.1200",
            )
        )
    # External cohort with 0 confirmed anomalies (only normal + pending_review): AUC/AP must stay blank without error.
    for i in range(4):
        rows.append(
            dict(
                sample_id=f"ext_{i}",
                unit_id=f"u_ext_{i}",
                batch_id="ext_b1",
                domain="host_tissue",
                assay="rna",
                split="external",
                rule_flag="1" if i == 0 else "0",
                independent_qc_status="pending_review" if i == 3 else "normal",
                log_total_reads="14.0000",
                logit_host_fraction="2.8000",
                logit_unique_support_fraction="0.5000",
                duplication_rate="0.1200",
            )
        )

    table = tmp_path / "pretransformed.tsv"
    write_table(table, rows, fieldnames=pre_fields)

    res = subprocess.run(
        [sys.executable, "-m", "benchmarks.qc_anomaly", "fit", "--table", str(table), "--out", str(tmp_path / "m")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr

    # Refuses publishing score into a directory owned by qc-anomaly-fit.
    bad_out = subprocess.run(
        [
            sys.executable,
            "-m",
            "benchmarks.qc_anomaly",
            "score",
            "--table",
            str(table),
            "--model",
            str(tmp_path / "m"),
            "--out",
            str(tmp_path / "m"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad_out.returncode != 0
    assert "qc-anomaly-score" in bad_out.stderr

    main(["evaluate", "--table", str(table), "--model", str(tmp_path / "m"), "--out", str(tmp_path / "ev")])
    summary = read_table(tmp_path / "ev" / "stratum_summary.tsv")
    assert len(summary) == 1
    assert summary[0]["n_confirmed_anomaly"] == "0"
    assert summary[0]["n_normal"] == "3"
    assert summary[0]["n_pending_review"] == "1"
    assert summary[0]["roc_auc"] == ""
    assert summary[0]["average_precision"] == ""
    assert summary[0]["recommendation"] == "do_not_adopt_auto_exclusion"

    # Reject ambiguous duplicate raw + pre-transformed representation of the same metric.
    dup_fields = (*pre_fields, "host_fraction")
    dup_rows = [dict(r, host_fraction="0.94") for r in rows]
    dup_table = tmp_path / "dup_cols.tsv"
    write_table(dup_table, dup_rows, fieldnames=dup_fields)
    with pytest.raises(ValueError, match="cannot supply both"):
        main(["fit", "--table", str(dup_table), "--out", str(tmp_path / "bad_dup")])

    # Preflight refuses writing --out over a directory containing the input --table
    with pytest.raises(ValueError, match="inside|same|output"):
        main(["fit", "--table", str(table), "--out", str(tmp_path)])


def test_all_na_qc_metrics_row_is_unscorable_not_imputed_to_zero_score_or_fake_auc(tmp_path):
    """[Codex Spec #4] A normal row with all QC metrics NA must not be imputed to reference center (score 0 -> fake AUC=1.0)."""
    base = make_env_dna_cohort()
    train_rows = [dict(r) for r in base if r["split"] == "train"]

    # Held-out test cohort: 1 normal control with ALL QC metrics = NA + 5 independent confirmed_anomaly units
    all_na_normal = dict(
        sample_id="te_norm_all_na",
        unit_id="u_te_norm_all_na",
        batch_id="test_b_na",
        domain="environment",
        assay="dna",
        split="test",
        rule_flag="0",
        independent_qc_status="normal",
        total_reads="NA",
        host_fraction="NA",
        rrna_fraction="NA",
        unclassified_fraction="NA",
        unique_support_fraction="NA",
        duplication_rate="NA",
    )
    anomalies = [
        dict(
            sample_id=f"te_anom_{i}",
            unit_id=f"u_te_anom_{i}",
            batch_id="test_b_na",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="0",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(14.8 + 0.05 * i)))),
            host_fraction=f"{sigmoid(-2.80):.6f}",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(-0.25 - 0.05 * i):.6f}",
            duplication_rate="0.100000",
        )
        for i in range(5)
    ]

    table = tmp_path / "all_na_norm.tsv"
    write_table(table, train_rows + [all_na_normal, *anomalies])
    main(["fit", "--table", str(table), "--out", str(tmp_path / "model")])
    main(["score", "--table", str(table), "--model", str(tmp_path / "model"), "--out", str(tmp_path / "scored")])
    main(["evaluate", "--table", str(table), "--model", str(tmp_path / "model"), "--out", str(tmp_path / "eval")])

    scored = {r["sample_id"]: r for r in read_table(tmp_path / "scored" / "qc_scores.tsv")}
    na_row = scored["te_norm_all_na"]
    assert na_row["anomaly_score"] == "NA"
    assert na_row["anomaly_rank_in_stratum"] == "NA"
    assert na_row["top_contributing_metrics"] == ""

    summary = read_table(tmp_path / "eval" / "stratum_summary.tsv")[0]
    assert summary["n_unscorable_samples"] == "1"
    assert summary["n_normal"] == "0"
    assert summary["n_normal_units"] == "0"
    assert summary["n_confirmed_anomaly_units"] == "5"
    assert summary["roc_auc"] == ""
    assert summary["average_precision"] == ""
    assert summary["recommendation"] == "do_not_adopt_auto_exclusion"
    assert json.loads((tmp_path / "eval" / "provenance.json").read_text())["overall_recommendation"] == "do_not_adopt_auto_exclusion"


def test_review_budget_comparison_only_subtracts_rule_detections_at_matched_budget(tmp_path):
    """[Codex Spec #15] Budget K=1 model detections (1) must never subtract unbudgeted K_rule=3 rule detections to report -2."""
    base = make_env_dna_cohort()
    train_rows = [dict(r) for r in base if r["split"] == "train"]
    test_normals = [dict(r) for r in base if r["split"] == "test" and r["independent_qc_status"] == "normal" and r["rule_flag"] == "0"]

    # 3 confirmed anomalies all caught by rule_flag=1 (so K_rule = 3, rule_tp = 3)
    rule_caught_anomalies = [
        dict(
            sample_id=f"te_rule_anom_{i}",
            unit_id=f"u_te_rule_anom_{i}",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="1",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(14.1)))),
            host_fraction=f"{0.80 + 0.05 * i:.6f}",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(0.82):.6f}",
            duplication_rate="0.100000",
        )
        for i in range(3)
    ]

    table = tmp_path / "budget_mismatch.tsv"
    write_table(table, train_rows + test_normals + rule_caught_anomalies)
    main(["fit", "--table", str(table), "--out", str(tmp_path / "model")])
    main(
        [
            "evaluate",
            "--table",
            str(table),
            "--model",
            str(tmp_path / "model"),
            "--review-budgets",
            "1,5",
            "--out",
            str(tmp_path / "eval"),
        ]
    )

    comp = read_table(tmp_path / "eval" / "review_budget_comparison.tsv")
    # At K=1 (< K_rule=3), model finds 1/1 confirmed anomaly; unmatched difference must be NA (never -2!)
    mv_k1 = next(r for r in comp if r["method"] == "multivariate_anomaly_rank" and r["review_budget_k"] == "1")
    assert mv_k1["confirmed_anomalies_found"] == "1"
    assert mv_k1["matched_rule_budget"] == "false"
    assert mv_k1["rule_total_alerts"] == "3"
    assert mv_k1["rule_total_confirmed_found"] == "3"
    assert mv_k1["additional_found_vs_rule"] == "NA"
    assert not any(r["method"] == "existing_rule" and r["review_budget_k"] == "1" for r in comp)

    # At matched budget K = K_rule = 3, direct head-to-head comparison is defined
    at_k3 = {r["method"]: r for r in comp if r["review_budget_k"] == "3"}
    assert set(at_k3) == {"existing_rule", "multivariate_anomaly_rank"}
    assert at_k3["multivariate_anomaly_rank"]["matched_rule_budget"] == "true"
    assert at_k3["multivariate_anomaly_rank"]["confirmed_anomalies_found"] == "3"
    assert at_k3["multivariate_anomaly_rank"]["additional_found_vs_rule"] == "0"

    # At K=5 (> K_rule=3), unmatched difference is also NA and existing_rule is not duplicated under fake K=5 budget
    mv_k5 = next(r for r in comp if r["method"] == "multivariate_anomaly_rank" and r["review_budget_k"] == "5")
    assert mv_k5["matched_rule_budget"] == "false"
    assert mv_k5["additional_found_vs_rule"] == "NA"
    assert not any(r["method"] == "existing_rule" and r["review_budget_k"] == "5" for r in comp)


def test_adoption_gate_counts_independent_unit_ids_not_technical_replicates(tmp_path):
    """[Codex Spec #16] 5 repeated sample_id measurements of 1 biological unit_id must NOT satisfy the >= 5 anomaly gate."""
    base_rows = [dict(r) for r in make_env_dna_cohort() if r["sample_id"] != "te_combinatorial_anom"]
    # Add 5 technical replicate sample_ids all sharing ONE biological unit_id ("u_single_specimen_rep")
    replicates = [
        dict(
            sample_id=f"te_rep_anom_{i}",
            unit_id="u_single_specimen_rep",
            batch_id="test_b1",
            domain="environment",
            assay="dna",
            split="test",
            rule_flag="0",
            independent_qc_status="confirmed_anomaly",
            total_reads=str(int(round(math.expm1(14.8 + 0.02 * i)))),
            host_fraction=f"{sigmoid(-2.80):.6f}",
            rrna_fraction=f"{sigmoid(-3.10):.6f}",
            unclassified_fraction=f"{sigmoid(-1.10):.6f}",
            unique_support_fraction=f"{sigmoid(-0.20 - 0.02 * i):.6f}",
            duplication_rate="0.100000",
        )
        for i in range(5)
    ]

    rep_path = tmp_path / "replicates.tsv"
    write_table(rep_path, base_rows + replicates)
    main(["fit", "--table", str(rep_path), "--out", str(tmp_path / "model")])
    main(["evaluate", "--table", str(rep_path), "--model", str(tmp_path / "model"), "--out", str(tmp_path / "eval")])

    summary = read_table(tmp_path / "eval" / "stratum_summary.tsv")[0]
    assert summary["n_confirmed_anomaly"] == "5"
    assert summary["n_confirmed_anomaly_samples"] == "5"
    assert summary["n_confirmed_anomaly_units"] == "1"
    assert summary["n_normal_units"] == "11"
    assert float(summary["additional_found_at_matched_fp"]) == 5.0
    assert summary["recommendation"] == "do_not_adopt_auto_exclusion"
    assert json.loads((tmp_path / "eval" / "provenance.json").read_text())["overall_recommendation"] == "do_not_adopt_auto_exclusion"

    # Reversing input row order produces bit-identical model.json and evaluation artifacts
    rev_path = tmp_path / "replicates_rev.tsv"
    write_table(rev_path, list(reversed(base_rows + replicates)))
    main(["fit", "--table", str(rev_path), "--out", str(tmp_path / "model_rev")])
    main(["evaluate", "--table", str(rev_path), "--model", str(tmp_path / "model_rev"), "--out", str(tmp_path / "eval_rev")])
    assert (tmp_path / "model" / "model.json").read_bytes() == (tmp_path / "model_rev" / "model.json").read_bytes()
    assert (tmp_path / "eval" / "review_budget_comparison.tsv").read_bytes() == (
        tmp_path / "eval_rev" / "review_budget_comparison.tsv"
    ).read_bytes()
    assert (tmp_path / "eval" / "stratum_summary.tsv").read_bytes() == (
        tmp_path / "eval_rev" / "stratum_summary.tsv"
    ).read_bytes()





