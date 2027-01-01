"""Public CLI and independent estimands for the opt-in confidence benchmark."""
import csv
import hashlib
import json

import numpy as np
import pytest

from benchmarks.recovery_confidence import main
from benchmarks.recovery_confidence.evaluation import RankedCalls


FIELDS = "dataset split unit_id sample_id source_genomes rank candidate_id kind reference_status truth rule_call unique_reads breadth count".split()


def write_table(path, rows):
    with path.open("w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def read_table(path):
    with path.open() as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def candidates():
    rows = []
    for split, ds in (("train", "simulation"), ("dev", "simulation"), ("test", "simulation"), ("external", "Zymo-even")):
        for u in range(2):
            unit = f"{split}-{u}"
            for i, y in enumerate([1, 0, 1, 0]):
                rows.append(dict(dataset=ds, split=split, unit_id=unit, sample_id=unit,
                                 source_genomes=f"g-{unit}", rank="species", candidate_id=str(i), kind="taxon",
                                 reference_status="held_out" if i % 2 == 0 else "in_reference",
                                 truth=str(y), rule_call=str(int(i < 2)), unique_reads=str(8 - i),
                                 breadth=str(.8 if y else .1), count=f"{i}.00"))
    return rows


def cli(tmp_path, cmd, rows, out, model=None):
    path = tmp_path / "cohort.tsv"
    write_table(path, rows)
    args = [cmd, "--table", str(path), "--out", str(tmp_path / out)]
    if model:
        args += ["--model", str(tmp_path / model)]
    if cmd == "evaluate":
        args += ["--bootstrap", "40"]
    main(args)


def test_commands_preserve_calls_counts_and_publish_independent_outputs(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "model")
    cli(tmp_path, "score", rows, "scored", "model")
    scored = read_table(tmp_path / "scored" / "scores.tsv")
    assert [{k: v for k, v in row.items() if k != "recovery_probability"} for row in scored] == rows
    assert all(0 < float(row["recovery_probability"]) < 1 for row in scored)
    cli(tmp_path, "evaluate", rows, "eval", "model")
    comparison = read_table(tmp_path / "eval" / "comparisons.tsv")
    group = [r for r in comparison if r["split"] == "test" and r["reference_status"] == "all"]
    assert {r["method"] for r in group} == {"logistic", "rule", "unique_reads"}
    assert all(float(r["matched_fp_per_sample"]) == 1 for r in group)
    logit = next(r for r in group if r["method"] == "logistic")
    assert float(logit["matched_tp"]) == 4
    assert float(logit["delta_tp_vs_rule"]) == 2
    assert float(logit["delta_per_sample_ci_low"]) == 1
    assert logit["n_units"] == "2"
    curve = read_table(tmp_path / "eval" / "calibration.tsv")
    assert sum(int(r["n"]) for r in curve if r["split"] == "test" and r["reference_status"] == "all") == 8
    assert json.loads((tmp_path / "model" / "provenance.json").read_text())["model_sha256"] == json.loads((tmp_path / "eval" / "provenance.json").read_text())["model_sha256"]
    (tmp_path / "model" / "model.json").write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        cli(tmp_path, "score", rows, "bad", "model")


@pytest.mark.parametrize("field,value", [("sample_id", "train-0"), ("source_genomes", "other|g-train-0"), ("unit_id", "train-0"), ("dataset", "Zymo-log"), ("dataset", "prjeb29504-log")])
def test_split_guards(tmp_path, field, value):
    rows = candidates()
    row = next(r for r in rows if r["split"] == "dev")
    if field == "dataset":
        for r in rows:
            if r["split"] == "dev":
                r[field] = value
    else:
        row[field] = value
    with pytest.raises(ValueError):
        cli(tmp_path, "fit", rows, "model")


def test_heldout_only_evaluation_checks_saved_training_groups(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", [r for r in rows if r["split"] in {"train", "dev"}], "fit")
    new = [r.copy() for r in rows if r["split"] == "test"]
    new[0]["source_genomes"] = "g-train-0"
    with pytest.raises(ValueError, match="overlap"):
        cli(tmp_path, "evaluate", new, "bad", "fit")


def test_partial_truth_and_sequence_only_never_become_false_positives(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "model")
    field = [dict(r, dataset="field-marker", truth="") for r in rows if r["split"] == "external"]
    field[0]["truth"] = "1"
    field.append(dict(field[0], candidate_id="contig", kind="sequence_only", truth="1"))
    field.append(dict(field[-1], candidate_id="", sample_id="empty", unit_id="empty", source_genomes="", kind="empty", truth=""))
    cli(tmp_path, "evaluate", field, "eval", "model")
    group = [r for r in read_table(tmp_path / "eval" / "comparisons.tsv") if r["reference_status"] == "all"]
    assert all(r["status"] == "unassessed" and r["matched_tp"] == "" for r in group)
    assert all(r["n_samples"] == "3" and r["sequence_only"] == "1" for r in group)
    assert not read_table(tmp_path / "eval" / "calibration.tsv")


def test_locked_model_cannot_see_test_labels(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "a")
    for row in rows:
        if row["split"] not in {"train", "dev"}:
            row["truth"] = str(1 - int(row["truth"]))
            row["breadth"] = "0.999"
    cli(tmp_path, "fit", rows, "b")
    assert (tmp_path / "a" / "model.json").read_bytes() == (tmp_path / "b" / "model.json").read_bytes()


def test_equal_fp_randomization_handles_ties_and_zero_budget():
    # Two false calls and two true calls have the same score. At one FP, expect half the block.
    scores = np.array([9., 7., 7., 7., 7., 2.])
    truth = np.array([1, 0, 1, 0, 1, 1])
    ranked = RankedCalls(scores, truth)
    assert ranked.matched_tp(np.ones(6), 1.) == 2
    assert ranked.matched_tp(np.ones(6), 0.) == 1


def test_recovery_gain_distinguishes_new_and_displaced_correct_calls(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "model")
    changed = [r.copy() for r in rows if r["split"] == "test"]
    for r in changed:
        r["rule_call"] = str(int(r["candidate_id"] in {"0", "3"}))
        r["unique_reads"] = {"0": "1", "1": "2", "2": "4", "3": "3"}[r["candidate_id"]]
    cli(tmp_path, "evaluate", changed, "eval", "model")
    rec = next(r for r in read_table(tmp_path / "eval" / "comparisons.tsv")
               if r["method"] == "unique_reads" and r["reference_status"] == "all")
    assert float(rec["matched_new_correct_vs_rule"]) == 2
    assert float(rec["matched_lost_correct_vs_rule"]) == 2
    assert float(rec["delta_tp_vs_rule"]) == 0


def test_plot_refuses_unassessed_external_cohort(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "model")
    field = [dict(r, truth="") for r in rows if r["split"] == "external"]
    cli(tmp_path, "evaluate", field, "eval", "model")
    with pytest.raises(ValueError, match="no independently assessed"):
        main(["plot", "--evaluation", str(tmp_path / "eval"), "--out", str(tmp_path / "fig"),
              "--nature-style", str(tmp_path / "nature_style.py")])
    assert not (tmp_path / "fig").exists()


def test_field_marker_evidence_summarizes_supported_calls_without_claiming_accuracy(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "fit")
    field = [dict(r, truth="1" if r["candidate_id"] == "0" else "") for r in rows if r["split"] == "external"]
    cli(tmp_path, "evaluate", field, "eval", "fit")
    rec = next(r for r in read_table(tmp_path / "eval" / "comparisons.tsv")
               if r["reference_status"] == "all" and r["method"] == "rule")
    assert rec["locked_calls"] == "4" and rec["locked_known_present"] == "2" and rec["locked_unknown"] == "2"
    assert rec["locked_fp"] == "" and rec["brier"] == ""


def test_single_cluster_does_not_receive_a_precision_interval(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "model")
    cohort = [dict(r, unit_id="shared") for r in rows if r["split"] == "test"]
    cli(tmp_path, "evaluate", cohort, "eval", "model")
    rec = next(r for r in read_table(tmp_path / "eval" / "comparisons.tsv")
               if r["reference_status"] == "all" and r["method"] == "logistic")
    assert rec["n_samples"] == "2" and rec["n_units"] == "1" and rec["delta_per_sample_ci_low"] == ""


def test_model_and_score_publish_hash_of_actual_learned_weights(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "fit")
    cli(tmp_path, "score", rows, "scores", "fit")
    model = json.loads((tmp_path / "fit" / "model.json").read_text())
    payload = json.dumps([model["weights"], model["calibration_weights"]], separators=(",", ":")).encode()
    expected = hashlib.sha256(payload).hexdigest()
    for path in ("fit", "scores"):
        assert json.loads((tmp_path / path / "provenance.json").read_text())["weights_sha256"] == expected


def test_two_units_in_same_split_cannot_share_source_genomes(tmp_path):
    rows = candidates()
    for r in rows:
        if r["unit_id"] == "test-1":
            r["source_genomes"] = "g-test-1|g-test-0"
    with pytest.raises(ValueError, match="overlaps"):
        cli(tmp_path, "fit", rows, "bad")


def test_unknown_external_origins_cannot_establish_source_disjoint_figure_evidence(tmp_path):
    rows = candidates()
    for r in rows:
        if r["split"] == "external":
            r["source_genomes"] = ""
    cli(tmp_path, "fit", rows, "model")
    cli(tmp_path, "evaluate", rows, "eval", "model")
    meta = json.loads((tmp_path / "eval" / "provenance.json").read_text())
    grouped = read_table(tmp_path / "eval" / "comparisons.tsv")
    assert meta["figure2_decision"] == "pending_independent_evidence"
    assert all(r["origins_complete"] == "False" for r in grouped if r["split"] == "external")


@pytest.mark.parametrize("field,value", [("source_genomes", "known|NA"), ("rank", " "),
                                         ("unit_id", " train-0"), ("candidate_id", "0 ")])
def test_rejects_incomplete_origins_and_whitespace_aliases(tmp_path, field, value):
    rows = candidates()
    rows[0][field] = value
    with pytest.raises(ValueError):
        cli(tmp_path, "fit", rows, "model")


def test_frozen_operating_point_reports_actual_gain_and_fp_relation(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "fit")
    test = [r.copy() for r in rows if r["split"] == "test"]
    for row in test:
        row["unique_reads"] = "0"
    cli(tmp_path, "evaluate", test, "eval", "fit")
    unique = next(r for r in read_table(tmp_path / "eval" / "comparisons.tsv")
                  if r["reference_status"] == "all" and r["method"] == "unique_reads")
    assert unique["locked_fp_relation_vs_rule"] == "lower"
    assert unique["locked_delta_tp_vs_rule"] == "-2"
    assert float(unique["matched_fp_per_sample"]) == 1.0


def test_repeatable_tables_are_verified_scored_in_order_and_recorded(tmp_path):
    from unclassified_meta import manifest

    rows = candidates()
    tables = {}
    for split in ("train", "dev", "test", "external"):
        folder = tmp_path / split
        folder.mkdir()
        path = folder / "candidates.tsv"
        write_table(path, [r for r in rows if r["split"] == split])
        manifest.seal(folder, [path.name])
        tables[split] = path
    model = tmp_path / "model"
    main(["fit", "--table", str(tables["train"]), "--table", str(tables["dev"]), "--out", str(model)])
    fit_rec = manifest.verify(model, "provenance.json")
    assert fit_rec["input_tables"] == [{"path": str(tables[s]), "sha256": manifest.sha256(tables[s])}
                                       for s in ("train", "dev")]
    common = ["--table", str(tables["test"]), "--table", str(tables["external"]), "--model", str(model)]
    main(["score", *common, "--out", str(tmp_path / "scores")])
    assert [r["split"] for r in read_table(tmp_path / "scores/scores.tsv")] == ["test"] * 8 + ["external"] * 8
    main(["evaluate", *common, "--bootstrap", "20", "--out", str(tmp_path / "eval")])
    assert {r["split"] for r in read_table(tmp_path / "eval/comparisons.tsv")} == {"test", "external"}
    tables["test"].write_text(tables["test"].read_text().replace("test-0", "edited"))
    with pytest.raises(ValueError, match="changed"):
        main(["score", *common, "--out", str(tmp_path / "bad")])


@pytest.mark.parametrize("problem", ["schema", "rank", "origin"])
def test_joint_table_validation_before_fitting(tmp_path, problem):
    rows = candidates()
    train, dev = tmp_path / "train.tsv", tmp_path / "dev.tsv"
    write_table(train, [r for r in rows if r["split"] == "train"])
    separate = [r.copy() for r in rows if r["split"] == "dev"]
    if problem == "rank":
        for r in separate:
            r["rank"] = "genus"
    elif problem == "origin":
        separate[0]["source_genomes"] = "g-train-0"
    write_table(dev, separate)
    if problem == "schema":
        dev.write_text(dev.read_text().replace("breadth\t", "renamed\t"))
    with pytest.raises(ValueError, match={"schema":"schema", "rank":"rank", "origin":"overlap"}[problem]):
        main(["fit", "--table", str(train), "--table", str(dev), "--out", str(tmp_path / "model")])


def test_boundary_scores_are_identical_in_batch_and_one_at_a_time():
    from benchmarks.recovery_confidence.model import FEATURES, probability

    rng = np.random.default_rng(8131)
    rows = []
    for _ in range(80):
        values = rng.uniform(.01, .99, len(FEATURES))
        row = {k: str(v) for k, v in zip(FEATURES, values)}
        row["unique_reads"] = str(rng.integers(1, 50))
        rows.append(row)
    model = dict(features=FEATURES, weights=rng.normal(size=1 + len(FEATURES)),
                 medians=[0.] * 7, means=[.5] * 7, scales=[.8] * 7, calibration_weights=[0., .7])
    batch = probability(rows, model)
    individual = np.array([probability([r], model)[0] for r in rows])
    np.testing.assert_array_equal(batch, individual)


def test_empty_sample_origins_control_independence_for_all_strata(tmp_path):
    rows = candidates()
    cli(tmp_path, "fit", rows, "fit")
    blank = dict(rows[0], candidate_id="", kind="empty", sample_id="empty", unit_id="empty",
                 source_genomes="", reference_status="unknown", truth="")
    with pytest.raises(ValueError, match="source_genomes"):
        cli(tmp_path, "evaluate", rows + [dict(blank, dataset="simulation", split="test")], "bad", "fit")
    cli(tmp_path, "evaluate", rows + [dict(blank, dataset="Zymo-even", split="external")], "eval", "fit")
    external = [r for r in read_table(tmp_path / "eval/comparisons.tsv") if r["split"] == "external"]
    assert all(r["n_samples"] == "3" and r["origins_complete"] == "False" for r in external)
    assert all(r["delta_per_sample_ci_low"] == "" and r["n_units"] == "" for r in external)


def test_figure_gate_needs_heldout_results_and_designated_external_truth(tmp_path):
    rows = candidates()
    for r in rows:
        r["unique_reads"] = "7"
        if r["split"] == "test":
            r["reference_status"] = "held_out"
    cli(tmp_path, "fit", rows, "fit")
    cli(tmp_path, "evaluate", rows, "undeclared", "fit")
    def decision(out):
        return json.loads((tmp_path / out / "provenance.json").read_text())["figure2_decision"]
    assert decision("undeclared") == "pending_independent_evidence"

    table = tmp_path / "cohort.tsv"
    def run(batch, external=("Zymo-even",)):
        write_table(table, batch)
        options = [arg for dataset in external for arg in ("--external-truth-dataset", dataset)]
        main(["evaluate", "--table", str(table), "--model", str(tmp_path / "fit"), "--bootstrap", "40",
              "--out", str(tmp_path / "eval"), *options])
        return decision("eval")
    assert run(rows) == "eligible_for_figure_review"
    initial = read_table(tmp_path / "eval/comparisons.tsv")
    marker = [dict(r, dataset="A-marker", unit_id="marker", sample_id="M", source_genomes="", truth="")
              for r in rows if r["sample_id"] == "external-0"]
    assert run(rows + marker) == "eligible_for_figure_review"
    assert [r for r in read_table(tmp_path / "eval/comparisons.tsv") if r["dataset"] != "A-marker"] == initial
    assert run([dict(r, reference_status="in_reference") for r in rows]) == "pending_independent_evidence"
    assert run(rows, ("Zymo-even", "not-yet-collected")) == "pending_independent_evidence"
    failed = [dict(r, breadth="0.05" if r["truth"] == "1" else "0.95") if r["split"] == "test" else r
              for r in rows]
    assert run(failed) == "retain_existing_figure"

    # An optional count-only reconstruction cannot stand for the recorded comparator.
    from benchmarks.recovery_confidence.evaluation import evaluate
    model = json.loads((tmp_path / "fit/model.json").read_text())
    fallback = [dict(r, rule_source="taxa_table_no_bootstrap") if r["split"] == "test" else r for r in rows]
    assert evaluate(fallback, model, 40, 10, ["Zymo-even"])[2] == "pending_independent_evidence"
    model["dev_rule_sources"] = ["taxa_table_no_bootstrap"]
    assert evaluate(rows, model, 40, 10, ["Zymo-even"])[2] == "pending_independent_evidence"


def test_v1_scores_and_rankings_do_not_apply_obsolete_logistic_cutoff(tmp_path):
    from benchmarks.recovery_confidence import json_bytes, publish
    from unclassified_meta import manifest
    rows = candidates()
    cli(tmp_path, "fit", rows, "fit")
    record = manifest.verify(tmp_path / "fit", "provenance.json")
    model = json.loads((tmp_path / "fit/model.json").read_text())
    model.pop("dev_rule_sources")
    model["version"] = record["version"] = 1
    blob = json_bytes(model)
    record["model_sha256"] = hashlib.sha256(blob).hexdigest()
    publish(tmp_path / "legacy", "fit", {"model.json": blob}, record)
    cli(tmp_path, "score", rows, "scores", "legacy")
    meta = manifest.verify(tmp_path / "scores", "provenance.json")
    assert meta["version"] == 1 and meta["scoring_version"] == 2
    cli(tmp_path, "evaluate", rows, "eval", "legacy")
    results = read_table(tmp_path / "eval/comparisons.tsv")
    assert all(r["locked_status"] == "refit_required" and r["locked_calls"] == "" and
               r["locked_tp"] == "" and r["locked_fp_relation_vs_rule"] == ""
               for r in results if r["method"] == "logistic")
    assert all(r["matched_tp"] != "" for r in results if r["reference_status"] == "all")
    assert all(r["locked_calls"] != "" for r in results if r["method"] != "logistic")
