"""Sealed native taxa-table inputs for the optional recovery confidence benchmark."""
import csv
import json
import shutil

import pytest

from unclassified_meta import manifest


def table(path, fields, rows):
    with path.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def native_pair(tmp_path):
    baseline = tmp_path / "taxa"
    merged = baseline / "merged"
    merged.mkdir(parents=True)
    # Same human-readable label on all features; only the rank-projected identifiers agree.
    a, b, c = ("demo|1|S", "demo|2|S", "demo|3|S")
    seq = "panel|piece|same"
    for directory, counts, unique, features in (
        (baseline, [(a, 5, 4), (b, 0, 5)], [(b, 0, 3), (a, 3, 2)],
         [(a, "demo", "1", "taxon", "S"), (b, "demo", "2", "taxon", "S")]),
        (merged, [(a, 15, 4), (b, 18, 5), (c, 12, 0), (seq, 3, 0)],
         [(seq, 2, 0), (c, 4, 0), (b, 12, 3), (a, 10, 2)],
         [(seq, "panel", "piece", "same", "", "panel"),
          (a, "demo", "1", "taxon", "S", "background"),
          (b, "demo", "2", "taxon", "S", "background"),
          (c, "demo", "3", "taxon", "S", "background")]),
    ):
        table(directory / "counts.tsv", "feature_id S1 S2", counts)
        table(directory / "unique_counts.tsv", "feature_id S2 S1", [(f, y, x) for f, x, y in unique])
        fields = "feature_id namespace accession identity_class rank" + (" source" if directory == merged else "")
        table(directory / "features.tsv", fields + " label", [(*f, "same label") for f in features])
    artifacts = ["counts.tsv", "unique_counts.tsv", "features.tsv"]
    manifest.seal(baseline, artifacts, {"step": "taxa-table", "rank": "S", "namespace": "demo"})
    manifest.seal(merged, artifacts, {
        "step": "taxa-table --merge-panel", "taxa_manifest_sha256": manifest.sha256(baseline / manifest.NAME),
        "taxa_rank": "S", "taxa_namespace": "demo", "reads_scope": "unclassified", "unique_counts": "written",
    })
    design = tmp_path / "design.tsv"
    table(design, "sample_id dataset split unit_id source_genomes",
          [("S2", "Zymo-even", "external", "u2", ""), ("S1", "held", "test", "u1", "g1")])
    return baseline, merged, design


def run(tmp_path, baseline, merged, design, *extra):
    from benchmarks.recovery_confidence.prepare_native import main
    return main(["--baseline", str(baseline), "--merged", str(merged), "--design", str(design),
                 "--out", str(tmp_path / "out"), *map(str, extra)])


def test_native_pair_preserves_rank_uncertainty_and_empty_sample(tmp_path):
    baseline, merged, design = native_pair(tmp_path)
    truth = tmp_path / "truth.tsv"
    table(truth, "sample_id candidate_id truth reference_status",
          [("S1", "demo|2|S", 1, "held_out"), ("S1", "demo|1|S", 1, "in_reference"),
           ("S1", "panel|piece|same", "", "")])
    run(tmp_path, baseline, merged, design, "--truth", truth)
    out = tmp_path / "out"
    rec = manifest.verify_file(out / "candidates.tsv")
    assert rec["baseline_manifest_sha256"] == manifest.sha256(baseline / manifest.NAME)
    assert rec["merged_manifest_sha256"] == manifest.sha256(merged / manifest.NAME)
    assert rec["truth_sha256"] == manifest.sha256(truth)
    with (out / "candidates.tsv").open() as stream:
        rows = {(r["sample_id"], r["candidate_id"]): r for r in csv.DictReader(stream, delimiter="\t")}
    assert set(rows) == {("S1", "demo|2|S"), ("S1", "demo|3|S"), ("S1", "panel|piece|same"), ("S2", "")}
    b = rows["S1", "demo|2|S"]
    assert (b["kind"], b["rule_call"], b["unique_reads"], b["count"], b["truth"]) == ("taxon", "1", "12", "18", "1")
    assert float(b["unique_fraction"]) == pytest.approx(2/3)
    assert b["reference_status"] == "held_out" and b["bootstrap_cv"] == ""
    assert rows["S1", "demo|3|S"]["rule_call"] == "0" and rows["S1", "demo|3|S"]["truth"] == ""
    assert rows["S1", "panel|piece|same"]["kind"] == "sequence_only"
    assert rows["S2", ""]["kind"] == "empty"


@pytest.mark.parametrize("problem", ["different-generation", "changed-counts", "rank", "namespace", "scope", "design", "overlap"])
def test_native_input_mismatches_never_publish(tmp_path, problem):
    baseline, merged, design = native_pair(tmp_path)
    if problem == "different-generation":
        rec = json.loads((baseline / manifest.NAME).read_text())
        rec["extra"] = 1
        (baseline / manifest.NAME).write_text(json.dumps(rec))
    elif problem == "changed-counts":
        (merged / "counts.tsv").write_text("feature_id\tS1\n")
    elif problem == "design":
        design.write_text(design.read_text().replace("external", "train"))
    elif problem == "overlap":
        design.rename(tmp_path / "out")
        design = tmp_path / "out"
    else:
        record = json.loads((merged / manifest.NAME).read_text())
        record[{"rank": "taxa_rank", "namespace": "taxa_namespace", "scope": "reads_scope"}[problem]] = "all"
        (merged / manifest.NAME).write_text(json.dumps(record))
    with pytest.raises(ValueError):
        run(tmp_path, baseline, merged, design)
    assert not (tmp_path / "out" / "candidates.tsv").is_file()


def candidate_rows(tmp_path):
    with (tmp_path / "out/candidates.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_count_only_rule_uses_all_samples_within_each_cohort(tmp_path):
    baseline, merged, design = native_pair(tmp_path)
    # Six unique fragments per sample. S2's five baseline fragments exceed min-count,
    # so S2 does not add a candidate for this feature but still contributes to native support.
    for name, old, new in [("counts.tsv", "demo|2|S\t18\t5", "demo|2|S\t8\t8"),
                           ("unique_counts.tsv", "demo|2|S\t3\t12", "demo|2|S\t6\t6")]:
        path = merged / name
        path.write_text(path.read_text().replace(old, new))
    rec = json.loads((merged / manifest.NAME).read_text())
    manifest.seal(merged, rec.pop("artifacts"), rec)
    for second_dataset, second_role, expected in [("simulated", "test", "1"), ("other", "test", "0"),
                                                  ("simulated", "external", "0")]:
        table(design, "sample_id dataset split unit_id source_genomes",
              [("S1", "simulated", "test", "u1", "g1"), ("S2", second_dataset, second_role, "u2", "g2")])
        run(tmp_path, baseline, merged, design)
        rows = [r for r in candidate_rows(tmp_path) if r["candidate_id"] == "demo|2|S"]
        assert [(r["sample_id"], r["rule_call"]) for r in rows] == [("S1", expected)]
        assert rows[0]["rule_source"] == "taxa_table_no_bootstrap"


def test_no_native_features_keeps_every_prespecified_sample(tmp_path):
    baseline, merged, design = native_pair(tmp_path)
    for folder in (baseline, merged):
        rec = json.loads((folder / manifest.NAME).read_text())
        for name in rec["artifacts"]:
            path = folder / name
            path.write_text(path.read_text().splitlines(keepends=True)[0])
        if folder == merged:
            rec["taxa_manifest_sha256"] = manifest.sha256(baseline / manifest.NAME)
        manifest.seal(folder, rec.pop("artifacts"), rec)
    run(tmp_path, baseline, merged, design)
    assert [(r["sample_id"], r["kind"]) for r in candidate_rows(tmp_path)] == [("S1", "empty"), ("S2", "empty")]


@pytest.fixture
def native_bootstrap(tmp_path):
    import pandas as pd
    from test_taxa_uncertainty import _make_unmerged_per_read_pair, _sealed_panel_quant
    from unclassified_meta import taxa, taxa_uncertainty

    nodes, names, inputs, min_score, min_hitlen = _make_unmerged_per_read_pair(tmp_path)
    with nodes.open("a") as out:
        out.write("205\t|\t2\t|\tspecies\t|\n")
    with names.open("a") as out:
        out.write("205\t|\tTest species 5\t|\t\t|\tscientific name\t|\n")
    baseline = tmp_path / "taxa"
    taxa.build_table_from_per_read(inputs, baseline, nodes, names, rank="S", min_score=min_score,
                                   min_hitlen=min_hitlen, namespace="demo", assign="em", drop=())
    ledger = pd.read_csv(baseline / "ledger.tsv", sep="\t")
    summary = tmp_path / "summary.tsv"
    table(summary, "sample total_reads unclassified_reads", [(row["sample"], row["input_fragments"], 15)
                                                               for _, row in ledger.iterrows()])
    one, two = "p|piece1|same", "p|piece2|same"
    qdir = _sealed_panel_quant(tmp_path, ["S1", "S2"], [one, two],
                               {"S1": {(one,): 6, (two,): 2, (one, two): 2, (): 5}, "S2": {(one,): 6, (): 9}},
                               ambiguous="em", reads_scope="unclassified", input_summary=summary)
    mapping = tmp_path / "mapping.tsv"
    table(mapping, "feature_id taxid", [(one, 205), (two, "")])
    merged = tmp_path / "joint"
    taxa.merge_with_panel(baseline, qdir / "counts.tsv", qdir / "features.tsv", merged,
                          panel_taxonomy=mapping, nodes=nodes, names=names)
    bootstrap = tmp_path / "uncertainty"
    taxa_uncertainty.run(merged, bootstrap, bootstraps=30, realizations=2, seed=2)
    design = tmp_path / "design.tsv"
    table(design, "sample_id dataset split unit_id source_genomes",
          [("S1", "simulated", "test", "u1", "g1"), ("S2", "simulated", "test", "u2", "g2")])
    return baseline, merged, design, bootstrap, qdir


@pytest.mark.parametrize("legacy", [False, True])
def test_adapter_uses_recorded_native_rule_for_each_sample(tmp_path, native_bootstrap, legacy):
    baseline, merged, design, bootstrap, _ = native_bootstrap
    seal = bootstrap / manifest.NAME
    rec = json.loads(seal.read_text())
    if legacy:
        rec.pop("merged_manifest_sha256", None)
        seal.write_text(json.dumps(rec))
    else:
        assert rec.get("merged_manifest_sha256") == manifest.sha256(merged / manifest.NAME)
    run(tmp_path, baseline, merged, design, "--uncertainty", bootstrap)
    rows = candidate_rows(tmp_path)
    assert {(r["sample_id"], r["candidate_id"], r["kind"]) for r in rows} == {
        ("S1", "demo|205|S", "taxon"), ("S1", "p|piece2|same", "sequence_only"), ("S2", "demo|205|S", "taxon")
    }
    for assigned in [row for row in rows if row["kind"] == "taxon"]:
        assert assigned["truth"] == "" and float(assigned["bootstrap_cv"]) >= 0
        assert (assigned["rule_call"], assigned["assignment_confidence"]) == ("1", "moderate")
        assert assigned["rule_source"] == "taxa_uncertainty_assignment_support"


def test_nondefault_source_cut_is_preserved(tmp_path, native_bootstrap):
    from unclassified_meta import taxa_uncertainty

    baseline, merged, design, bootstrap, _ = native_bootstrap
    # Shared reads contribute to demo|205|S. A unique fraction cut of 1 excludes it,
    # whereas the producer's default cut in the other test retains it.
    taxa_uncertainty.run(merged, bootstrap, bootstraps=30, realizations=2, seed=2, unique_fraction_cut=1)
    run(tmp_path, baseline, merged, design, "--uncertainty", bootstrap)
    assert [(r["sample_id"], r["rule_call"]) for r in candidate_rows(tmp_path) if r["kind"] == "taxon"] == [
        ("S1", "0"), ("S2", "0")]


@pytest.mark.parametrize("field", ["merged_manifest_sha256", "counts.tsv", "taxa_equivalence_classes.tsv",
                                   "panel_equivalence_classes.tsv", "missing_class_hashes"])
def test_identical_abundances_do_not_prove_bootstrap_origin(tmp_path, native_bootstrap, field):
    baseline, merged, design, bootstrap, _ = native_bootstrap
    seal = bootstrap / manifest.NAME
    record = json.loads(seal.read_text())
    if field == "merged_manifest_sha256":
        record[field] = "0" * 64
    else:
        record.pop("merged_manifest_sha256", None)
        if field == "missing_class_hashes":
            del record["inputs_sha256"]["taxa_equivalence_classes.tsv"]
            del record["inputs_sha256"]["panel_equivalence_classes.tsv"]
        else:
            record["inputs_sha256"][field] = "0" * 64
    seal.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="bootstrap"):
        run(tmp_path, baseline, merged, design, "--uncertainty", bootstrap)
    assert not (tmp_path / "out/candidates.tsv").exists()


def test_legacy_bootstrap_with_foreign_panel_policy_is_rejected(tmp_path, native_bootstrap):
    baseline, merged, design, bootstrap, qdir = native_bootstrap
    foreign = tmp_path / "other-panel"
    shutil.copytree(qdir, foreign)
    # Old producers accepted a --panel-quant override and chose its ambiguity policy,
    # even if its class-table bytes matched those of the EM panel named by the merge.
    alt_seal = foreign / "provenance.json"
    alt = json.loads(alt_seal.read_text())
    alt["ambiguous"] = "ledger"
    alt_seal.write_text(json.dumps(alt))
    seal = bootstrap / manifest.NAME
    rec = json.loads(seal.read_text())
    rec.pop("merged_manifest_sha256", None)
    rec["panel_quant"] = str(foreign)
    seal.write_text(json.dumps(rec))
    with pytest.raises(ValueError, match="bootstrap"):
        run(tmp_path, baseline, merged, design, "--uncertainty", bootstrap)


@pytest.mark.parametrize("second_dataset,second_split", [("simulated", "external"), ("other", "test")])
def test_recorded_rule_cannot_span_evaluation_cohorts(tmp_path, native_bootstrap, second_dataset, second_split):
    baseline, merged, design, bootstrap, _ = native_bootstrap
    table(design, "sample_id dataset split unit_id source_genomes",
          [("S1", "simulated", "test", "u1", "g1"), ("S2", second_dataset, second_split, "u2", "g2")])
    with pytest.raises(ValueError, match="cohort"):
        run(tmp_path, baseline, merged, design, "--uncertainty", bootstrap)
    assert not (tmp_path / "out/candidates.tsv").exists()


@pytest.mark.parametrize("source,seal_name", [("taxa_dir", manifest.NAME), ("panel_quant", "provenance.json")])
def test_bootstrap_source_overrides_must_match_the_merge(tmp_path, native_bootstrap, source, seal_name):
    from unclassified_meta import taxa_uncertainty
    baseline, merged, _, _, qdir = native_bootstrap
    moved = tmp_path / "alternate"
    shutil.copytree(baseline if source == "taxa_dir" else qdir, moved)
    # Same tables, a distinct source generation supplied through an explicit override path.
    seal = moved / seal_name
    seal.write_text(seal.read_text() + "\n")
    with pytest.raises(ValueError, match="changed since"):
        taxa_uncertainty.run(merged, tmp_path / "foreign_unc", bootstraps=2, realizations=1, **{source: moved})
    assert not (tmp_path / "foreign_unc" / manifest.NAME).exists()


def test_prepare_handles_roundoff_in_producer_expected_counts(tmp_path):
    baseline, merged, design = native_pair(tmp_path)
    path = merged / "counts.tsv"
    path.write_text(path.read_text().replace("demo|2|S\t18\t5", "demo|2|S\t11.999999\t5"))
    record = json.loads((merged / manifest.NAME).read_text())
    manifest.seal(merged, record.pop("artifacts"), record)
    run(tmp_path, baseline, merged, design)
    with (tmp_path / "out/candidates.tsv").open() as inp:
        row = next(r for r in csv.DictReader(inp, delimiter="\t") if r["candidate_id"] == "demo|2|S")
    assert row["count"] == "11.999999" and row["unique_reads"] == "12"
    assert row["unique_fraction"] == ""


@pytest.mark.parametrize("first,second", [("train", "dev"), ("train", "test"), ("dev", "external")])
def test_pooled_native_discovery_cannot_span_model_development_splits(tmp_path, first, second):
    baseline, merged, design = native_pair(tmp_path)
    table(design, "sample_id dataset split unit_id source_genomes",
          [("S1", "demo", first, "u1", "g1"), ("S2", "demo", second, "u2", "g2")])
    with pytest.raises(ValueError, match="pooled"):
        run(tmp_path, baseline, merged, design)
    assert not (tmp_path / "out/candidates.tsv").exists()


def test_dev_only_native_preparation_remains_available(tmp_path):
    baseline, merged, design = native_pair(tmp_path)
    table(design, "sample_id dataset split unit_id source_genomes",
          [("S1", "demo", "dev", "u1", "g1"), ("S2", "demo", "dev", "u2", "g2")])
    run(tmp_path, baseline, merged, design)
    assert manifest.verify_file(tmp_path / "out/candidates.tsv")["producer"] == "recovery-confidence-prepare-native"
