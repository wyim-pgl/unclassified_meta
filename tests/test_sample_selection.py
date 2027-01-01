"""Public CLI, split-isolation, provenance, and fixed-budget evaluation for sample selection."""
from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys

import pytest

from unclassified_meta import manifest
from benchmarks.sample_selection import main


FIELDS = (
    "dataset",
    "domain",
    "split",
    "unit_id",
    "sample_id",
    "shallow_read_depth",
    "unclassified_fraction",
    "duplication_rate",
    "unique_support_fraction",
    "shallow_assembled_fraction",
    "kmer_diversity",
    "additional_cpu_hours",
    "true_additional_taxa",
    "supported_novel_candidates",
    "candidate_ids",
)


def write_table(path, rows, fields=FIELDS):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_table(path):
    with path.open(newline="") as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def make_cohort():
    """Paired shallow/deep samples containing high-duplication trap samples and diverse productive samples."""
    rows = []
    for split, ds in (("train", "sim_train"), ("dev", "sim_dev"), ("test", "sim_test")):
        for domain_idx, domain in enumerate(("plant", "soil")):
            # 4 high-unclassified, high-duplication (0.92) trap samples per split/domain:
            # huge unclassified read count (2,000,000 * 0.80 = 1,600,000), high CPU cost (2.5h), tiny true yield (1 taxon)
            for i in range(4):
                uid = f"{split}_{domain}_trap_{i}"
                c_id = f"{domain}_trap_cand_{i}"
                rows.append(
                    dict(
                        dataset=ds,
                        domain=domain,
                        split=split,
                        unit_id=uid,
                        sample_id=f"{uid}_s0",
                        shallow_read_depth=str(2_000_000 + 50_000 * i),
                        unclassified_fraction="0.80",
                        duplication_rate="0.92",
                        unique_support_fraction="0.06",
                        shallow_assembled_fraction="0.04",
                        kmer_diversity="0.11",
                        additional_cpu_hours="2.5",
                        true_additional_taxa="1",
                        supported_novel_candidates="1",
                        candidate_ids=c_id,
                    )
                )
            # 4 moderate-unclassified, low-duplication diverse samples per split/domain:
            # smaller unclassified read count (1,000,000 * 0.35 = 350,000), modest CPU cost (2.5h), high true yield (12 + i taxa)
            for i in range(4):
                uid = f"{split}_{domain}_div_{i}"
                yield_taxa = 12 + i + domain_idx
                cands = "|".join(f"{domain}_div_{i}_t{k}" for k in range(yield_taxa))
                rows.append(
                    dict(
                        dataset=ds,
                        domain=domain,
                        split=split,
                        unit_id=uid,
                        sample_id=f"{uid}_s0",
                        shallow_read_depth=str(1_000_000 + 40_000 * i),
                        unclassified_fraction="0.35",
                        duplication_rate="0.12",
                        unique_support_fraction="0.82",
                        shallow_assembled_fraction="0.58",
                        kmer_diversity="0.86",
                        additional_cpu_hours="2.5",
                        true_additional_taxa=str(yield_taxa),
                        supported_novel_candidates=str(yield_taxa + 1),
                        candidate_ids=cands,
                    )
                )
    return rows


def test_fit_and_score_use_only_shallow_features_and_verify_provenance_seals(tmp_path):
    rows = make_cohort()
    table_path = tmp_path / "cohort.tsv"
    write_table(table_path, rows)

    model_dir = tmp_path / "model"
    main(["fit", "--table", str(table_path), "--out", str(model_dir)])

    prov = json.loads((model_dir / "provenance.json").read_text())
    model = json.loads((model_dir / "model.json").read_text())
    assert prov["producer"] == "sample-selection-fit"
    assert prov["model_sha256"] == hashlib.sha256((model_dir / "model.json").read_bytes()).hexdigest()
    assert "weights_sha256" in prov
    # Deep outcome columns must never enter model features
    assert set(model["features"]).isdisjoint(
        {"additional_cpu_hours", "true_additional_taxa", "supported_novel_candidates", "candidate_ids"}
    )

    # Fit must be completely blind to test-split outcomes
    altered = [dict(r) for r in rows]
    for r in altered:
        if r["split"] == "test":
            r["true_additional_taxa"] = "999"
            r["additional_cpu_hours"] = "0.1"
    alt_table = tmp_path / "cohort_alt_test.tsv"
    write_table(alt_table, altered)
    alt_model_dir = tmp_path / "model_alt"
    main(["fit", "--table", str(alt_table), "--out", str(alt_model_dir)])
    assert json.loads((alt_model_dir / "model.json").read_text())["weights"] == model["weights"]

    # Score preserves columns, predicts nonnegative rates from shallow features only, and seals output
    scored_dir = tmp_path / "scored"
    main(["score", "--table", str(table_path), "--model", str(model_dir), "--out", str(scored_dir)])
    scored = read_table(scored_dir / "scores.tsv")
    assert [{k: v for k, v in r.items() if k != "predicted_recovery_per_cpu_hour"} for r in scored] == rows
    preds = [float(r["predicted_recovery_per_cpu_hour"]) for r in scored]
    assert all(p >= 0.0 for p in preds)

    # Scoring a shallow-only table (deep columns stripped) produces bit-identical predictions
    shallow_fields = FIELDS[:11]
    shallow_only_path = tmp_path / "shallow_only.tsv"
    write_table(shallow_only_path, [{k: r[k] for k in shallow_fields} for r in rows], fields=shallow_fields)
    scored_shallow_dir = tmp_path / "scored_shallow"
    main(["score", "--table", str(shallow_only_path), "--model", str(model_dir), "--out", str(scored_shallow_dir)])
    preds_shallow = [float(r["predicted_recovery_per_cpu_hour"]) for r in read_table(scored_shallow_dir / "scores.tsv")]
    assert preds_shallow == preds

    # Tampering with upstream sealed input table is caught
    sealed_input_dir = tmp_path / "sealed_in"
    manifest.begin(sealed_input_dir, "upstream-step", "provenance.json")
    sealed_tsv = sealed_input_dir / "paired.tsv"
    write_table(sealed_tsv, rows)
    manifest.seal(sealed_input_dir, ["paired.tsv"], {"producer": "upstream-step"}, name="provenance.json")
    sealed_tsv.write_text(sealed_tsv.read_text().replace("0.92", "0.50"))
    with pytest.raises(ValueError, match="changed"):
        main(["score", "--table", str(sealed_tsv), "--model", str(model_dir), "--out", str(tmp_path / "bad_in")])

    # Tampering with model weights hash in provenance.json (even if artifact sha256 matches) is caught
    tampered_weight_hash_dir = tmp_path / "model_bad_whash"
    main(["fit", "--table", str(table_path), "--out", str(tampered_weight_hash_dir)])
    bad_prov = json.loads((tampered_weight_hash_dir / "provenance.json").read_text())
    bad_prov["weights_sha256"] = "0" * 64
    (tampered_weight_hash_dir / "provenance.json").write_text(json.dumps(bad_prov, indent=2) + "\n")
    with pytest.raises(ValueError, match="weight|provenance"):
        main(["score", "--table", str(table_path), "--model", str(tampered_weight_hash_dir), "--out", str(tmp_path / "bad_wh")])

    # Tampering with model.json bytes directly is caught by manifest verification
    (model_dir / "model.json").write_text(json.dumps({**model, "weights": [0.0] * len(model["weights"])}))
    with pytest.raises(ValueError, match="changed"):
        main(["score", "--table", str(table_path), "--model", str(model_dir), "--out", str(tmp_path / "bad_m")])


def test_unit_id_split_isolation_and_schema_guards(tmp_path):
    rows = make_cohort()
    # Repeated subsamples of the same biological unit_id inside a single split are valid
    sub = dict(rows[0], sample_id=f"{rows[0]['unit_id']}_subsample_2", shallow_read_depth="900000")
    valid_with_subsample = [*rows, sub]
    valid_path = tmp_path / "with_subsample.tsv"
    write_table(valid_path, valid_with_subsample)
    model_dir = tmp_path / "model_ok"
    main(["fit", "--table", str(valid_path), "--out", str(model_dir)])

    # Subsample of a train biological unit_id placed in test within the same table -> ValueError
    leaked_same_file = [*rows, dict(rows[0], split="test", sample_id="leaked_test_sub")]
    leak_path = tmp_path / "leak_same.tsv"
    write_table(leak_path, leaked_same_file)
    with pytest.raises(ValueError, match="unit_id .* spans multiple splits"):
        main(["fit", "--table", str(leak_path), "--out", str(tmp_path / "bad_fit_1")])

    # Subsample of a train unit_id placed in dev across two separate --table files -> ValueError
    train_dev_a = [r for r in rows if r["split"] == "train"]
    train_dev_b = [r for r in rows if r["split"] == "dev"] + [
        dict(rows[0], split="dev", sample_id="leaked_dev_sub")
    ]
    path_a, path_b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    write_table(path_a, train_dev_a)
    write_table(path_b, train_dev_b)
    with pytest.raises(ValueError, match="unit_id .* spans multiple splits"):
        main(["fit", "--table", str(path_a), "--table", str(path_b), "--out", str(tmp_path / "bad_fit_2")])

    # Held-out table passed to score/evaluate that reuses a saved train/dev unit_id -> ValueError
    heldout_only = [dict(r) for r in rows if r["split"] == "test"]
    heldout_only[0]["unit_id"] = rows[0]["unit_id"]  # saved train unit_id
    heldout_leak_path = tmp_path / "heldout_leak.tsv"
    write_table(heldout_leak_path, heldout_only)
    with pytest.raises(ValueError, match="unit_id .* overlaps saved train/dev"):
        main(["score", "--table", str(heldout_leak_path), "--model", str(model_dir), "--out", str(tmp_path / "bad_s")])
    with pytest.raises(ValueError, match="unit_id .* overlaps saved train/dev"):
        main(
            [
                "evaluate",
                "--table",
                str(heldout_leak_path),
                "--model",
                str(model_dir),
                "--out",
                str(tmp_path / "bad_e"),
            ]
        )

    # Malformed candidate_ids (empty pipe token) and invalid CPU hours are rejected
    bad_cand = [dict(r) for r in rows]
    bad_cand[0]["candidate_ids"] = "cand_a||cand_b"
    bad_cand_path = tmp_path / "bad_cand.tsv"
    write_table(bad_cand_path, bad_cand)
    with pytest.raises(ValueError, match="candidate_ids"):
        main(["fit", "--table", str(bad_cand_path), "--out", str(tmp_path / "bad_cand_out")])

    bad_cpu = [dict(r) for r in rows]
    bad_cpu[0]["additional_cpu_hours"] = "0"
    bad_cpu_path = tmp_path / "bad_cpu.tsv"
    write_table(bad_cpu_path, bad_cpu)
    with pytest.raises(ValueError, match="additional_cpu_hours"):
        main(["fit", "--table", str(bad_cpu_path), "--out", str(tmp_path / "bad_cpu_out")])


def test_evaluate_beats_unclassified_heuristic_on_high_duplication_traps(tmp_path):
    rows = make_cohort()
    table_path = tmp_path / "cohort.tsv"
    write_table(table_path, rows)

    model_dir = tmp_path / "model"
    main(["fit", "--table", str(table_path), "--out", str(model_dir)])

    eval_dir = tmp_path / "eval"
    main(
        [
            "evaluate",
            "--table",
            str(table_path),
            "--model",
            str(model_dir),
            "--budgets",
            "5.0,10.0,20.0",
            "--seeds",
            "200",
            "--out",
            str(eval_dir),
        ]
    )

    prov = json.loads((eval_dir / "provenance.json").read_text())
    assert prov["producer"] == "sample-selection-evaluate"
    assert prov["recommendation"] == "adopt_for_prioritization"

    budget_rows = read_table(eval_dir / "budget_comparison.tsv")
    # Only held-out splits (test) may appear in budget_comparison.tsv
    assert {r["split"] for r in budget_rows} == {"test"}

    # At B = 10.0 CPU hours in plant (50% budget = 4 samples x 2.5h):
    # - unclassified_reads_desc picks all 4 high-duplication traps -> 4 true taxa, misses 54 candidates
    # - predicted_rate_desc picks all 4 diverse low-duplication samples -> 54 true taxa, misses 4 trap candidates
    plant_10 = {
        r["policy"]: r
        for r in budget_rows
        if r["split"] == "test" and r["domain"] == "plant" and float(r["budget_cpu_hours"]) == 10.0
    }
    assert set(plant_10) == {"random", "unclassified_reads_desc", "predicted_rate_desc", "oracle_upper_bound"}
    assert plant_10["oracle_upper_bound"]["policy_role"] == "oracle_reference_only"
    assert plant_10["predicted_rate_desc"]["policy_role"] == "operational"

    heur = plant_10["unclassified_reads_desc"]
    pred = plant_10["predicted_rate_desc"]
    rand = plant_10["random"]
    orac = plant_10["oracle_upper_bound"]

    assert float(heur["actual_cpu_hours_used"]) == pytest.approx(10.0)
    assert float(heur["samples_selected"]) == pytest.approx(4.0)
    assert float(heur["true_additional_taxa_recovered"]) == pytest.approx(4.0)
    assert float(heur["distinct_candidates_recovered"]) == pytest.approx(4.0)
    assert float(heur["missed_candidates_vs_full"]) == pytest.approx(54.0)

    assert float(pred["actual_cpu_hours_used"]) == pytest.approx(10.0)
    assert float(pred["samples_selected"]) == pytest.approx(4.0)
    assert float(pred["true_additional_taxa_recovered"]) == pytest.approx(54.0)
    assert float(pred["distinct_candidates_recovered"]) == pytest.approx(54.0)
    assert float(pred["missed_candidates_vs_full"]) == pytest.approx(4.0)

    assert float(orac["true_additional_taxa_recovered"]) == pytest.approx(54.0)
    # Random mean across 200 seeds is near 29 (between 20 and 38) with strictly positive SD
    assert 20.0 < float(rand["true_additional_taxa_recovered"]) < 38.0
    assert float(rand["true_additional_taxa_recovered_sd"]) > 0.0
    assert float(pred["true_additional_taxa_recovered"]) > float(heur["true_additional_taxa_recovered"])
    assert float(pred["true_additional_taxa_recovered"]) > float(rand["true_additional_taxa_recovered"])

    # At full budget B = 20.0h, all policies select all 8 samples and miss 0 candidates
    plant_20 = {
        r["policy"]: r
        for r in budget_rows
        if r["split"] == "test" and r["domain"] == "plant" and float(r["budget_cpu_hours"]) == 20.0
    }
    for pol_row in plant_20.values():
        assert float(pol_row["samples_selected"]) == pytest.approx(8.0)
        assert float(pol_row["true_additional_taxa_recovered"]) == pytest.approx(58.0)
        assert float(pol_row["missed_candidates_vs_full"]) == pytest.approx(0.0)

    domain_rows = read_table(eval_dir / "domain_summary.tsv")
    assert {r["domain"] for r in domain_rows} == {"plant", "soil"}
    assert all(r["outperforms_heuristic"] == "true" and r["outperforms_random"] == "true" for r in domain_rows)
    assert all(r["recommendation"] == "adopt_for_prioritization" for r in domain_rows)

    decisions = read_table(eval_dir / "decision_summary.tsv")
    overall = next(r for r in decisions if r["scope"] == "overall")
    assert overall["recommendation"] == "adopt_for_prioritization"


def test_evaluate_recommends_keep_heuristic_when_model_gives_no_gain(tmp_path):
    """When recovery strictly follows unclassified read count with uniform duplication, heuristic ties oracle."""
    rows = []
    for split in ("train", "dev", "test"):
        for i in range(6):
            uid = f"{split}_null_{i}"
            taxa = 2 * (i + 1)
            rows.append(
                dict(
                    dataset=f"null_{split}",
                    domain="marine",
                    split=split,
                    unit_id=uid,
                    sample_id=f"{uid}_s0",
                    shallow_read_depth=str(500_000 * (i + 1)),
                    unclassified_fraction="0.40",
                    duplication_rate="0.15",
                    unique_support_fraction="0.75",
                    shallow_assembled_fraction="0.50",
                    kmer_diversity="0.70",
                    additional_cpu_hours="2.0",
                    true_additional_taxa=str(taxa),
                    supported_novel_candidates=str(taxa),
                    candidate_ids="|".join(f"m_{i}_{k}" for k in range(taxa)),
                )
            )
    path = tmp_path / "null_cohort.tsv"
    write_table(path, rows)
    model_dir = tmp_path / "null_model"
    eval_dir = tmp_path / "null_eval"
    main(["fit", "--table", str(path), "--out", str(model_dir)])
    main(["evaluate", "--table", str(path), "--model", str(model_dir), "--out", str(eval_dir)])

    decisions = read_table(eval_dir / "decision_summary.tsv")
    overall = next(r for r in decisions if r["scope"] == "overall")
    assert overall["recommendation"] == "insufficient_gain_keep_heuristic"


def test_unlabeled_field_cohort_reports_candidates_and_missed_taxa_without_fabricating_truth(tmp_path):
    rows = make_cohort()
    fit_path = tmp_path / "fit_cohort.tsv"
    write_table(fit_path, [r for r in rows if r["split"] in {"train", "dev"}])

    model_dir = tmp_path / "model"
    main(["fit", "--table", str(fit_path), "--out", str(model_dir)])

    # Unlabeled external field cohort (true_additional_taxa = NA) with uneven CPU hours and overlapping candidate_ids
    field_rows = [
        dict(
            dataset="field_osd",
            domain="cactus",
            split="external",
            unit_id="field_plant_T1",
            sample_id="field_T1",
            shallow_read_depth="3000000",
            unclassified_fraction="0.85",
            duplication_rate="0.94",
            unique_support_fraction="0.05",
            shallow_assembled_fraction="0.03",
            kmer_diversity="0.09",
            additional_cpu_hours="4.0",
            true_additional_taxa="NA",
            supported_novel_candidates="1",
            candidate_ids="field_trap_1",
        ),
        dict(
            dataset="field_osd",
            domain="cactus",
            split="external",
            unit_id="field_plant_T2",
            sample_id="field_T2",
            shallow_read_depth="2800000",
            unclassified_fraction="0.82",
            duplication_rate="0.91",
            unique_support_fraction="0.07",
            shallow_assembled_fraction="0.04",
            kmer_diversity="0.10",
            additional_cpu_hours="4.0",
            true_additional_taxa="NA",
            supported_novel_candidates="0",
            candidate_ids="",
        ),
        dict(
            dataset="field_osd",
            domain="cactus",
            split="external",
            unit_id="field_plant_D1",
            sample_id="field_D1",
            shallow_read_depth="1200000",
            unclassified_fraction="0.40",
            duplication_rate="0.10",
            unique_support_fraction="0.84",
            shallow_assembled_fraction="0.60",
            kmer_diversity="0.88",
            additional_cpu_hours="2.0",
            true_additional_taxa="NA",
            supported_novel_candidates="6",
            candidate_ids="c_shared_1|c_shared_2|c_d1_1|c_d1_2|c_d1_3|c_d1_4",
        ),
        dict(
            dataset="field_osd",
            domain="cactus",
            split="external",
            unit_id="field_plant_D2",
            sample_id="field_D2",
            shallow_read_depth="1100000",
            unclassified_fraction="0.38",
            duplication_rate="0.14",
            unique_support_fraction="0.80",
            shallow_assembled_fraction="0.56",
            kmer_diversity="0.85",
            additional_cpu_hours="2.0",
            true_additional_taxa="NA",
            supported_novel_candidates="5",
            candidate_ids="c_shared_1|c_shared_2|c_d2_1|c_d2_2|c_d2_3",
        ),
    ]
    field_path = tmp_path / "field.tsv"
    write_table(field_path, field_rows)

    # Duplicate budget values must be rejected to prevent double-weighting in domain summaries
    with pytest.raises(ValueError, match="duplicate"):
        main(
            [
                "evaluate",
                "--table",
                str(field_path),
                "--model",
                str(model_dir),
                "--budgets",
                "4.0,4.0",
                "--out",
                str(tmp_path / "bad_dup_budget"),
            ]
        )

    # Run via subprocess `python -m benchmarks.sample_selection` to test CLI entrypoint end-to-end
    eval_dir = tmp_path / "field_eval"
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "benchmarks.sample_selection",
            "evaluate",
            "--table",
            str(field_path),
            "--model",
            str(model_dir),
            "--budgets",
            "12.0,4.0",
            "--seeds",
            "100",
            "--out",
            str(eval_dir),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr

    budget_rows = read_table(eval_dir / "budget_comparison.tsv")
    # Budgets are sorted in ascending CPU-hour order
    assert [float(r["budget_cpu_hours"]) for r in budget_rows if r["policy"] == "predicted_rate_desc"] == [4.0, 12.0]
    # Truth labels are never fabricated for unlabeled cohorts
    assert all(r["true_additional_taxa_recovered"] == "NA" for r in budget_rows)
    assert all(r["true_additional_taxa_recovered_sd"] == "NA" for r in budget_rows)

    b4 = {r["policy"]: r for r in budget_rows if float(r["budget_cpu_hours"]) == 4.0}
    # At B = 4.0h: heuristic spends all 4.0h on 1 repetitive trap (T1) -> 1 candidate, misses 9 of 10 distinct candidates
    assert float(b4["unclassified_reads_desc"]["samples_selected"]) == pytest.approx(1.0)
    assert float(b4["unclassified_reads_desc"]["supported_novel_candidates_recovered"]) == pytest.approx(1.0)
    assert float(b4["unclassified_reads_desc"]["distinct_candidates_recovered"]) == pytest.approx(1.0)
    assert float(b4["unclassified_reads_desc"]["missed_candidates_vs_full"]) == pytest.approx(9.0)

    # At B = 4.0h: predicted_rate_desc runs both D1 (2.0h) and D2 (2.0h) -> 11 total hits, 9 distinct, 1 missed (field_trap_1)
    assert float(b4["predicted_rate_desc"]["samples_selected"]) == pytest.approx(2.0)
    assert float(b4["predicted_rate_desc"]["supported_novel_candidates_recovered"]) == pytest.approx(11.0)
    assert float(b4["predicted_rate_desc"]["distinct_candidates_recovered"]) == pytest.approx(9.0)
    assert float(b4["predicted_rate_desc"]["missed_candidates_vs_full"]) == pytest.approx(1.0)

    dom = read_table(eval_dir / "domain_summary.tsv")
    assert len(dom) == 1
    assert dom[0]["outcome_metric"] == "supported_novel_candidates"
    assert dom[0]["outperforms_heuristic"] == "true"
    assert dom[0]["outperforms_random"] == "true"

    # Writing evaluate outputs into a directory owned by sample-selection-fit is refused
    with pytest.raises(ValueError, match="previously generated by|lies inside the output folder"):
        main(["evaluate", "--table", str(field_path), "--model", str(model_dir), "--out", str(model_dir)])


def test_minimal_required_columns_and_fit_evaluate_guards(tmp_path):
    minimal_fields = (
        "dataset",
        "domain",
        "split",
        "unit_id",
        "sample_id",
        "shallow_read_depth",
        "unclassified_fraction",
        "duplication_rate",
        "unique_support_fraction",
        "additional_cpu_hours",
        "true_additional_taxa",
        "supported_novel_candidates",
    )
    rows = [{k: r[k] for k in minimal_fields} for r in make_cohort()]
    min_path = tmp_path / "minimal.tsv"
    write_table(min_path, rows, fields=minimal_fields)

    # Missing ground truth in train or dev is rejected during fit
    unlabeled_dev = [dict(r) for r in rows]
    next(r for r in unlabeled_dev if r["split"] == "dev")["true_additional_taxa"] = "NA"
    bad_dev_path = tmp_path / "bad_dev.tsv"
    write_table(bad_dev_path, unlabeled_dev, fields=minimal_fields)
    with pytest.raises(ValueError, match="dev rows require labeled integer true_additional_taxa"):
        main(["fit", "--table", str(bad_dev_path), "--out", str(tmp_path / "bad_dev_model")])

    model_dir = tmp_path / "min_model"
    main(["fit", "--table", str(min_path), "--out", str(model_dir)])
    model = json.loads((model_dir / "model.json").read_text())
    assert model["features"] == [
        "shallow_read_depth",
        "unclassified_fraction",
        "duplication_rate",
        "unique_support_fraction",
    ]

    # Evaluate without test/external rows is rejected
    fit_only_path = tmp_path / "fit_only.tsv"
    write_table(fit_only_path, [r for r in rows if r["split"] in {"train", "dev"}], fields=minimal_fields)
    with pytest.raises(ValueError, match="test or external"):
        main(["evaluate", "--table", str(fit_only_path), "--model", str(model_dir), "--out", str(tmp_path / "no_ho")])

    # Evaluate without optional candidate_ids marks distinct/missed candidate columns as NA and allows idempotent rerun
    eval_dir = tmp_path / "min_eval"
    main(["evaluate", "--table", str(min_path), "--model", str(model_dir), "--out", str(eval_dir)])
    main(["evaluate", "--table", str(min_path), "--model", str(model_dir), "--seeds", "50", "--out", str(eval_dir)])
    b_rows = read_table(eval_dir / "budget_comparison.tsv")
    assert all(r["distinct_candidates_recovered"] == "NA" and r["missed_candidates_vs_full"] == "NA" for r in b_rows)
    assert manifest.verify(eval_dir, "provenance.json")["seeds"] == 50

    # Preflight refuses writing --out over or containing an input directory/file
    with pytest.raises(ValueError, match="inside|same|output"):
        main(["fit", "--table", str(min_path), "--out", str(tmp_path)])
    with pytest.raises(ValueError, match="inside|same|output"):
        main(["score", "--table", str(min_path), "--model", str(model_dir), "--out", str(model_dir)])


def test_row_permutation_invariance_across_fit_score_and_random_baseline(tmp_path):
    """[Codex Spec #9] Reversing or permuting input rows must produce bit-identical outputs and recommendations."""
    train_dev = [
        dict(
            dataset="perm_fit",
            domain="soil",
            split="train",
            unit_id="tr_u1",
            sample_id="tr_s1",
            shallow_read_depth="2000000",
            unclassified_fraction="0.80",
            duplication_rate="0.90",
            unique_support_fraction="0.10",
            shallow_assembled_fraction="0.05",
            kmer_diversity="0.12",
            additional_cpu_hours="1.0",
            true_additional_taxa="1",
            supported_novel_candidates="1",
            candidate_ids="tr_c1",
        ),
        dict(
            dataset="perm_fit",
            domain="soil",
            split="train",
            unit_id="tr_u2",
            sample_id="tr_s2",
            shallow_read_depth="1000000",
            unclassified_fraction="0.35",
            duplication_rate="0.10",
            unique_support_fraction="0.85",
            shallow_assembled_fraction="0.60",
            kmer_diversity="0.88",
            additional_cpu_hours="1.0",
            true_additional_taxa="3",
            supported_novel_candidates="3",
            candidate_ids="tr_c2|tr_c3|tr_c4",
        ),
        dict(
            dataset="perm_fit",
            domain="soil",
            split="dev",
            unit_id="dv_u1",
            sample_id="dv_s1",
            shallow_read_depth="1200000",
            unclassified_fraction="0.40",
            duplication_rate="0.15",
            unique_support_fraction="0.80",
            shallow_assembled_fraction="0.55",
            kmer_diversity="0.82",
            additional_cpu_hours="1.0",
            true_additional_taxa="2",
            supported_novel_candidates="2",
            candidate_ids="dv_c1|dv_c2",
        ),
    ]
    # 3 held-out samples with yields {0, 1, 2} at cost 1.0 and budget 1.0:
    # predicted_rate_desc picks yield=1 (Wait: or yield=1 while random mean is ~1.0);
    # with finite seeds (e.g. seeds=25), reversing row order previously flipped random mean 0.96 <-> 1.04 and recommendation!
    heldout = [
        dict(
            dataset="perm_test",
            domain="soil",
            split="test",
            unit_id="te_u_low",
            sample_id="te_s_a",
            shallow_read_depth="2500000",
            unclassified_fraction="0.85",
            duplication_rate="0.95",
            unique_support_fraction="0.05",
            shallow_assembled_fraction="0.04",
            kmer_diversity="0.10",
            additional_cpu_hours="1.0",
            true_additional_taxa="0",
            supported_novel_candidates="0",
            candidate_ids="",
        ),
        dict(
            dataset="perm_test",
            domain="soil",
            split="test",
            unit_id="te_u_mid",
            sample_id="te_s_b",
            shallow_read_depth="900000",
            unclassified_fraction="0.30",
            duplication_rate="0.08",
            unique_support_fraction="0.88",
            shallow_assembled_fraction="0.62",
            kmer_diversity="0.90",
            additional_cpu_hours="1.0",
            true_additional_taxa="1",
            supported_novel_candidates="1",
            candidate_ids="te_c1",
        ),
        dict(
            dataset="perm_test",
            domain="soil",
            split="test",
            unit_id="te_u_high",
            sample_id="te_s_c",
            shallow_read_depth="1500000",
            unclassified_fraction="0.50",
            duplication_rate="0.50",
            unique_support_fraction="0.45",
            shallow_assembled_fraction="0.30",
            kmer_diversity="0.45",
            additional_cpu_hours="1.0",
            true_additional_taxa="2",
            supported_novel_candidates="2",
            candidate_ids="te_c2|te_c3",
        ),
    ]

    fwd_rows = train_dev + heldout
    rev_rows = list(reversed(fwd_rows))

    fwd_path = tmp_path / "fwd.tsv"
    rev_path = tmp_path / "rev.tsv"
    write_table(fwd_path, fwd_rows)
    write_table(rev_path, rev_rows)

    main(["fit", "--table", str(fwd_path), "--out", str(tmp_path / "m_fwd")])
    main(["fit", "--table", str(rev_path), "--out", str(tmp_path / "m_rev")])
    assert (tmp_path / "m_fwd" / "model.json").read_bytes() == (tmp_path / "m_rev" / "model.json").read_bytes()

    main(["score", "--table", str(fwd_path), "--model", str(tmp_path / "m_fwd"), "--out", str(tmp_path / "s_fwd")])
    main(["score", "--table", str(rev_path), "--model", str(tmp_path / "m_rev"), "--out", str(tmp_path / "s_rev")])
    scores_fwd = {r["sample_id"]: r["predicted_recovery_per_cpu_hour"] for r in read_table(tmp_path / "s_fwd" / "scores.tsv")}
    scores_rev = {r["sample_id"]: r["predicted_recovery_per_cpu_hour"] for r in read_table(tmp_path / "s_rev" / "scores.tsv")}
    assert scores_fwd == scores_rev

    for eval_tag, path, m_dir in (("e_fwd", fwd_path, tmp_path / "m_fwd"), ("e_rev", rev_path, tmp_path / "m_rev")):
        main(
            [
                "evaluate",
                "--table",
                str(path),
                "--model",
                str(m_dir),
                "--budgets",
                "1.0",
                "--seeds",
                "25",
                "--seed",
                "7",
                "--out",
                str(tmp_path / eval_tag),
            ]
        )

    for artifact in ("budget_comparison.tsv", "domain_summary.tsv", "decision_summary.tsv"):
        assert (tmp_path / "e_fwd" / artifact).read_bytes() == (tmp_path / "e_rev" / artifact).read_bytes()


def test_operational_policies_do_not_peek_at_ex_post_cpu_hours_to_skip_over_budget_items(tmp_path):
    """[Codex Spec #12] At B=1.0 CPUh, if #1 ranked sample actually takes 2.0 CPUh, prospective selection cannot skip it for free to cherry-pick #2."""
    rows = make_cohort()
    fit_rows = [r for r in rows if r["split"] in {"train", "dev"}]
    fit_path = tmp_path / "fit.tsv"
    write_table(fit_path, fit_rows)
    model_dir = tmp_path / "model"
    main(["fit", "--table", str(fit_path), "--out", str(model_dir)])

    # Held-out cohort at budget B = 1.0 CPUh:
    # - Sample A (s_expensive_top): highest predicted rate AND highest unclassified reads, but actually takes 2.0 CPUh (> 1.0h budget).
    # - Sample B (s_cheap_second): ranked #2 by both operational policies, takes 1.0 CPUh (fits 1.0h budget), yields 5 taxa.
    # A prospective operator without ex-post cost knowledge MUST attempt Sample A first, exhausting the 1.0h budget
    # with 0 completed samples; only ex-post oracle_upper_bound knows Sample A costs 2.0h and selects Sample B (yield 5).
    heldout = [
        dict(
            dataset="prospective_test",
            domain="plant",
            split="test",
            unit_id="u_exp_top",
            sample_id="s_expensive_top",
            shallow_read_depth="3000000",
            unclassified_fraction="0.80",
            duplication_rate="0.05",
            unique_support_fraction="0.92",
            shallow_assembled_fraction="0.70",
            kmer_diversity="0.95",
            additional_cpu_hours="2.0",
            true_additional_taxa="10",
            supported_novel_candidates="10",
            candidate_ids="c1|c2|c3|c4|c5|c6|c7|c8|c9|c10",
        ),
        dict(
            dataset="prospective_test",
            domain="plant",
            split="test",
            unit_id="u_cheap_sec",
            sample_id="s_cheap_second",
            shallow_read_depth="1000000",
            unclassified_fraction="0.35",
            duplication_rate="0.25",
            unique_support_fraction="0.65",
            shallow_assembled_fraction="0.45",
            kmer_diversity="0.65",
            additional_cpu_hours="1.0",
            true_additional_taxa="5",
            supported_novel_candidates="5",
            candidate_ids="d1|d2|d3|d4|d5",
        ),
    ]
    ho_path = tmp_path / "heldout.tsv"
    write_table(ho_path, heldout)
    eval_dir = tmp_path / "eval"
    main(
        [
            "evaluate",
            "--table",
            str(ho_path),
            "--model",
            str(model_dir),
            "--budgets",
            "1.0,3.0",
            "--seeds",
            "100",
            "--out",
            str(eval_dir),
        ]
    )

    b_rows = read_table(eval_dir / "budget_comparison.tsv")
    b1 = {r["policy"]: r for r in b_rows if float(r["budget_cpu_hours"]) == 1.0}
    for op_policy in ("predicted_rate_desc", "unclassified_reads_desc"):
        assert b1[op_policy]["cost_knowledge"] == "prospective"
        assert float(b1[op_policy]["samples_selected"]) == pytest.approx(0.0)
        assert float(b1[op_policy]["true_additional_taxa_recovered"]) == pytest.approx(0.0)
    assert b1["random"]["cost_knowledge"] == "prospective"
    assert b1["oracle_upper_bound"]["cost_knowledge"] == "ex_post_oracle"
    assert float(b1["oracle_upper_bound"]["samples_selected"]) == pytest.approx(1.0)
    assert float(b1["oracle_upper_bound"]["true_additional_taxa_recovered"]) == pytest.approx(5.0)


def test_oracle_upper_bound_solves_exact_discrete_knapsack_and_never_loses_to_any_policy(tmp_path):
    """[Codex Spec #13] On (cost=2, yield=3) and (cost=3, yield=4) at budget 4, exact 0/1 knapsack yields 4, not greedy ratio 3."""
    rows = make_cohort()
    fit_rows = [r for r in rows if r["split"] in {"train", "dev"}]
    fit_path = tmp_path / "fit.tsv"
    write_table(fit_path, fit_rows)
    model_dir = tmp_path / "model"
    main(["fit", "--table", str(fit_path), "--out", str(model_dir)])

    # Item 1: cost=2.0, yield=3 (ratio 1.50), lower shallow predicted rate
    # Item 2: cost=3.0, yield=4 (ratio 1.333), higher shallow predicted rate -> predicted_rate_desc picks Item 2 (yield 4)
    # At budget=4.0, greedy ratio picks Item 1 (yield 3 < 4!), violating oracle_upper_bound >= policy_yield.
    knapsack_rows = [
        dict(
            dataset="knap_test",
            domain="plant",
            split="test",
            unit_id="u_ratio_trap",
            sample_id="s_cost2_yield3",
            shallow_read_depth="1000000",
            unclassified_fraction="0.35",
            duplication_rate="0.75",
            unique_support_fraction="0.20",
            shallow_assembled_fraction="0.15",
            kmer_diversity="0.25",
            additional_cpu_hours="2.0",
            true_additional_taxa="3",
            supported_novel_candidates="3",
            candidate_ids="k1|k2|k3",
        ),
        dict(
            dataset="knap_test",
            domain="plant",
            split="test",
            unit_id="u_better_discrete",
            sample_id="s_cost3_yield4",
            shallow_read_depth="2000000",
            unclassified_fraction="0.60",
            duplication_rate="0.10",
            unique_support_fraction="0.85",
            shallow_assembled_fraction="0.60",
            kmer_diversity="0.88",
            additional_cpu_hours="3.0",
            true_additional_taxa="4",
            supported_novel_candidates="4",
            candidate_ids="k4|k5|k6|k7",
        ),
    ]
    knap_path = tmp_path / "knap.tsv"
    write_table(knap_path, knapsack_rows)
    eval_dir = tmp_path / "knap_eval"
    main(
        [
            "evaluate",
            "--table",
            str(knap_path),
            "--model",
            str(model_dir),
            "--budgets",
            "4.0,5.0",
            "--seeds",
            "100",
            "--out",
            str(eval_dir),
        ]
    )

    b_rows = read_table(eval_dir / "budget_comparison.tsv")
    b4 = {r["policy"]: r for r in b_rows if float(r["budget_cpu_hours"]) == 4.0}
    assert float(b4["predicted_rate_desc"]["true_additional_taxa_recovered"]) == pytest.approx(4.0)
    assert float(b4["oracle_upper_bound"]["true_additional_taxa_recovered"]) == pytest.approx(4.0)
    for pol, r in b4.items():
        assert float(b4["oracle_upper_bound"]["true_additional_taxa_recovered"]) >= float(r["true_additional_taxa_recovered"])

    # Direct exactness checks against exhaustive 2^N brute force and large-value (>50,000) branch-and-bound regime
    from benchmarks.sample_selection.evaluation import _select_prospective_prefix, _solve_exact_knapsack
    import numpy as np

    # Mid-queue overrun check: [1.0, 2.0, 1.0] at budget 2.5 completes item 0, exhausts budget on item 1, never cherry-picks item 2
    used_mid, sel_mid = _select_prospective_prefix([0, 1, 2], [1.0, 2.0, 1.0], 2.5)
    assert used_mid == pytest.approx(2.5)
    assert sel_mid == [0]

    # Large-value (>50,000) (2, 300_000) vs (3, 400_000) at budget 4.0 AND 35 identical equal-cost items
    _, sel_large = _solve_exact_knapsack([2.0, 3.0], [300_000, 400_000], 4.0)
    assert sel_large == [1]
    _, sel_eq = _solve_exact_knapsack([1.0] * 35, [10_000] * 35, 17.0)
    assert len(sel_eq) == 17

    rng = np.random.default_rng(9137)
    for _ in range(15):
        n_items = 10
        costs = rng.uniform(0.35, 2.75, size=n_items).tolist()
        vals = rng.integers(0, 25, size=n_items).tolist()
        budget = float(rng.uniform(1.0, sum(costs) * 0.75))
        _, exact_sel = _solve_exact_knapsack(costs, vals, budget)
        exact_val = sum(vals[i] for i in exact_sel)
        tol = 1e-12 * max(1.0, budget)
        brute_best = max(
            sum(vals[i] for i in range(n_items) if (mask >> i) & 1)
            for mask in range(1 << n_items)
            if sum(costs[i] for i in range(n_items) if (mask >> i) & 1) <= budget + tol
        )
        assert exact_val == brute_best


def test_unlabeled_field_dataset_in_same_split_and_domain_does_not_erase_labeled_ground_truth(tmp_path):
    """[Codex Spec #14] Combining a labeled dataset and an unlabeled field dataset in (test, plant) preserves ground-truth evaluation."""
    rows = make_cohort()
    fit_rows = [r for r in rows if r["split"] in {"train", "dev"}]
    labeled_plant_test = [r for r in rows if r["split"] == "test" and r["domain"] == "plant"]

    fit_path = tmp_path / "fit.tsv"
    write_table(fit_path, fit_rows)
    model_dir = tmp_path / "model"
    main(["fit", "--table", str(fit_path), "--out", str(model_dir)])

    # Add an unlabeled field dataset in the EXACT SAME (split="test", domain="plant")
    unlabeled_plant_test = [
        dict(
            dataset="field_plant_osd",
            domain="plant",
            split="test",
            unit_id="fp_u_t1",
            sample_id="fp_T1",
            shallow_read_depth="3000000",
            unclassified_fraction="0.85",
            duplication_rate="0.94",
            unique_support_fraction="0.05",
            shallow_assembled_fraction="0.03",
            kmer_diversity="0.09",
            additional_cpu_hours="4.0",
            true_additional_taxa="NA",
            supported_novel_candidates="1",
            candidate_ids="fp_c_t1",
        ),
        dict(
            dataset="field_plant_osd",
            domain="plant",
            split="test",
            unit_id="fp_u_d1",
            sample_id="fp_D1",
            shallow_read_depth="1200000",
            unclassified_fraction="0.40",
            duplication_rate="0.10",
            unique_support_fraction="0.84",
            shallow_assembled_fraction="0.60",
            kmer_diversity="0.88",
            additional_cpu_hours="2.0",
            true_additional_taxa="NA",
            supported_novel_candidates="6",
            candidate_ids="fp_c1|fp_c2|fp_c3|fp_c4|fp_c5|fp_c6",
        ),
        dict(
            dataset="field_plant_osd",
            domain="plant",
            split="test",
            unit_id="fp_u_d2",
            sample_id="fp_D2",
            shallow_read_depth="1100000",
            unclassified_fraction="0.38",
            duplication_rate="0.14",
            unique_support_fraction="0.80",
            shallow_assembled_fraction="0.56",
            kmer_diversity="0.85",
            additional_cpu_hours="2.0",
            true_additional_taxa="NA",
            supported_novel_candidates="5",
            candidate_ids="fp_c1|fp_c7|fp_c8|fp_c9|fp_c10",
        ),
    ]

    combined_path = tmp_path / "combined_plant.tsv"
    write_table(combined_path, labeled_plant_test + unlabeled_plant_test)
    eval_dir = tmp_path / "combined_eval"
    main(
        [
            "evaluate",
            "--table",
            str(combined_path),
            "--model",
            str(model_dir),
            "--budget-fractions",
            "0.5,1.0",
            "--seeds",
            "100",
            "--out",
            str(eval_dir),
        ]
    )

    domain_rows = read_table(eval_dir / "domain_summary.tsv")
    by_metric = {r["outcome_metric"]: r for r in domain_rows}
    assert set(by_metric) == {"true_additional_taxa", "supported_novel_candidates"}
    assert by_metric["true_additional_taxa"]["n_samples"] == "8"
    assert by_metric["supported_novel_candidates"]["n_samples"] == "3"

    b_rows = read_table(eval_dir / "budget_comparison.tsv")
    gt_b_rows = [r for r in b_rows if r["outcome_metric"] == "true_additional_taxa"]
    proxy_b_rows = [r for r in b_rows if r["outcome_metric"] == "supported_novel_candidates"]
    assert gt_b_rows and all(r["true_additional_taxa_recovered"] != "NA" for r in gt_b_rows)
    assert proxy_b_rows and all(r["true_additional_taxa_recovered"] == "NA" for r in proxy_b_rows)

    decisions = read_table(eval_dir / "decision_summary.tsv")
    overall = next(r for r in decisions if r["scope"] == "overall")
    assert int(overall["n_labeled_domains"]) == 1
    assert int(overall["n_unlabeled_domains"]) == 1
    assert overall["recommendation"] == "adopt_for_prioritization"

    # Partial NA within a single held-out dataset is rejected explicitly
    partial_na = [dict(r) for r in labeled_plant_test]
    partial_na[0]["true_additional_taxa"] = "NA"
    partial_path = tmp_path / "partial_na.tsv"
    write_table(partial_path, partial_na)
    with pytest.raises(ValueError, match="mixes labeled and NA true_additional_taxa"):
        main(["evaluate", "--table", str(partial_path), "--model", str(model_dir), "--out", str(tmp_path / "bad_partial")])






