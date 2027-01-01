"""taxa-table --merge-panel with expected counts, imputations and --panel-taxonomy."""
import logging
import time

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import manifest, panel, taxa

from test_em_taxa import em_file
from test_ported_units import taxonomy_files


def quant(tmp_path, counts, in_frag, imputations=(), classes=None, ambiguous=None, ids=None):
    """A sealed panel-quant folder counted on the unclassified reads of sample s. classes: {candidates: fragments}
    of sample s, written as panel-quant's equivalence_classes.tsv / unique_counts.tsv. ids: the panel features
    (default V1, V2, V3)."""
    q = tmp_path / "quant"
    q.mkdir()
    ids = ids or ["ns|V1|like", "ns|V2|same", "ns|V3|like"]
    pd.DataFrame({"feature_id": ids, "s": counts}).to_csv(q / "counts.tsv", sep="\t", index=False,
                                                         float_format="%.6f" if ambiguous == "em" else None)
    pd.DataFrame({"feature_id": ids, "label": [f.split("|")[1] for f in ids],
                  "identity_class": [f.split("|")[2] for f in ids]}).to_csv(q / "features.tsv", sep="\t",
                                                                           index=False)
    pd.DataFrame({"sample": ["s"], "input_fragments": [in_frag]}).to_csv(q / "ledger.tsv", sep="\t", index=False)
    extra = []
    if imputations:
        (q / "imputations").mkdir()
    for m, c in enumerate(imputations):
        name = f"imputations/counts_{m + 1:03d}.tsv"
        pd.DataFrame({"feature_id": ids, "s": c}).to_csv(q / name, sep="\t", index=False)
        led = f"imputations/ledger_{m + 1:03d}.tsv"
        pd.DataFrame({"sample": ["s"], "imputation": [m + 1], "input_fragments": [in_frag],
                      "assigned_to_features": [sum(c)]}).to_csv(q / led, sep="\t", index=False)
        extra += [name, led]
    if classes is not None:
        pd.DataFrame([("s", c, n) for c, n in classes.items()], columns=["sample", "candidates", "fragments"]).to_csv(
            q / "equivalence_classes.tsv", sep="\t", index=False)
        pd.DataFrame({"feature_id": ids, "s": [classes.get(f, 0) for f in ids]}).to_csv(
            q / "unique_counts.tsv", sep="\t", index=False)
        extra += list(panel.CLASS_ARTIFACTS)
    rec = {"reads_scope": "unclassified", "imputations": len(imputations), **({"ambiguous": ambiguous} if ambiguous
                                                                             else {})}
    panel.write_quant_provenance(q, rec, extra)
    return q / "counts.tsv"


def test_expected_counts_reconcile_and_imputations_are_merged(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em", imputations=3, seed=5)
    pc = quant(tmp_path, [1, 0, 0], 1, imputations=[[1, 0, 0], [0, 0, 1], [1, 0, 0]])
    taxa.merge_with_panel(out, pc, None, out / "merged")
    rec = pd.read_csv(out / "merged/reconciliation.tsv", sep="\t").iloc[0]
    assert rec.status == "ok" and abs(rec.difference) < 1e-6 and rec.total_input_reads == 27
    seal = manifest.verify(out / "merged")
    assert seal["imputations"] == 3
    merged = pd.read_csv(out / "merged/counts.tsv", sep="\t").set_index("feature_id")
    for m in range(1, 4):
        mc = pd.read_csv(out / f"merged/imputations/counts_{m:03d}.tsv", sep="\t").set_index("feature_id")
        assert list(mc.index) == list(merged.index) and mc["s"].dtype.kind == "i"
        tl = pd.read_csv(out / f"imputations/ledger_{m:03d}.tsv", sep="\t").iloc[0]
        assert mc["s"].sum() == tl.kept_at_rank + 1               # taxa kept + the one panel fragment


def test_unequal_imputation_numbers_are_refused(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em", imputations=2)
    pc = quant(tmp_path, [1, 0, 0], 1, imputations=[[1, 0, 0], [1, 0, 0], [1, 0, 0]])
    with pytest.raises(ValueError, match="2 imputations and the panel table 3"):
        taxa.merge_with_panel(out, pc, None, out / "merged")


def test_panel_features_join_the_row_of_their_taxon(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em", imputations=2)
    pc = quant(tmp_path, [1, 0, 0], 1, imputations=[[1, 0, 0], [0, 1, 0]])
    tx = tmp_path / "panel_taxonomy.tsv"
    pd.DataFrame({"feature_id": ["ns|V1|like", "ns|V2|same", "ns|V3|like"],
                  "taxid": ["83333", "561", "28901"]}).to_csv(tx, sep="\t", index=False)
    taxa.merge_with_panel(out, pc, None, out / "merged", tx, nodes, names, ("Viruses",))
    c = pd.read_csv(out / "merged/counts.tsv", sep="\t").set_index("feature_id")["s"]
    assert "ns|V1|like" not in c and c["t|562|S"] == pytest.approx(19, abs=1e-4)   # 18 classified + 1 panel (strain -> species)
    assert "ns|V2|same" in c                                         # genus: above the species rank, stays
    assert "ns|V3|like" not in c and c["t|28901|S"] == 0             # new taxon row (Salmonella had ~0 classified)
    plan = pd.read_csv(out / "merged/collapsed.tsv", sep="\t").set_index("feature_id")
    assert plan.loc["ns|V1|like", "status"] == "collapsed" and plan.loc["ns|V2|same", "status"] == "above_rank"
    f = pd.read_csv(out / "merged/features.tsv", sep="\t", keep_default_na=False).set_index("feature_id")
    assert f.loc["t|562|S", "collapsed_panel_features"] == "ns|V1|like"
    assert f.loc["t|28901|S", "label"] == "Salmonella enterica" and list(f.index) == list(c.index)
    for m, want in ((1, 1), (2, 0)):
        mc = pd.read_csv(out / f"merged/imputations/counts_{m:03d}.tsv", sep="\t").set_index("feature_id")["s"]
        assert list(mc.index) == list(c.index)
        assert mc["ns|V2|same"] == (0 if m == 1 else 1)
    rec = pd.read_csv(out / "merged/reconciliation.tsv", sep="\t").iloc[0]
    assert rec.status == "ok"
    assert manifest.verify(out / "merged")["panel_taxonomy_sha256"]


def test_merged_unique_counts_join_panel_reads_whose_candidates_all_fall_in_one_row(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em")
    # the one unclassified fragment aligns equally to V1 and V3; both are E. coli, so it is unique to that row
    pc = quant(tmp_path, [0.5, 0, 0.5], 1, classes={"ns|V1|like;ns|V3|like": 1}, ambiguous="em")
    tx = tmp_path / "panel_taxonomy.tsv"
    pd.DataFrame({"feature_id": ["ns|V1|like", "ns|V2|same", "ns|V3|like"],
                  "taxid": ["83333", "561", "562"]}).to_csv(tx, sep="\t", index=False)
    taxa.merge_with_panel(out, pc, None, out / "merged", tx, nodes, names, ("Viruses",))
    assert "unique_counts.tsv" in manifest.verify(out / "merged")["artifacts"]
    u = pd.read_csv(out / "merged/unique_counts.tsv", sep="\t").set_index("feature_id")["s"]
    c = pd.read_csv(out / "merged/counts.tsv", sep="\t").set_index("feature_id")["s"]
    assert list(u.index) == list(c.index)
    assert u["t|562|S"] == 9 + 1                      # 9 classified reads only E. coli + the panel fragment
    assert u["ns|V2|same"] == 0 and (u <= c + 1e-6).all()


def test_merged_folder_has_no_unique_counts_without_panel_classes(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em")
    pc = quant(tmp_path, [1, 0, 0], 1)
    taxa.merge_with_panel(out, pc, None, out / "merged")
    assert "unique_counts.tsv" not in manifest.verify(out / "merged")["artifacts"]


def _salmonella_taxonomy(tmp_path, ids):
    """A panel taxonomy that puts every panel feature in Salmonella enterica (no classified read of the taxa
    table, so the merged row holds panel fragments only)."""
    tx = tmp_path / "panel_taxonomy.tsv"
    pd.DataFrame({"feature_id": ids, "taxid": "28901"}).to_csv(tx, sep="\t", index=False)
    return tx


def test_split_fragments_whose_written_shares_round_low_still_write_unique_counts(tmp_path):
    # Arrange: 101 fragments shared by three Salmonella features, written as six-decimal shares (33.666667 * 2 +
    # 33.666666 = 101); and 450 more Salmonella features, three per fragment, each share written low
    # (0.333333 * 3 = 0.999999), so the merged Salmonella row holds 1.5e-4 fewer expected reads than its unique
    # reads: a rounding deficit of 453 written values, not an inconsistency
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em")
    big = [f"ns|E{i}|like" for i in range(3)]
    small = [f"ns|F{i}|like" for i in range(450)]
    ids = big + small
    counts = [33.666667, 33.666667, 33.666666] + [0.333333] * len(small)
    classes = {";".join(big): 101, **{";".join(small[i:i + 3]): 1 for i in range(0, len(small), 3)}}
    pc = quant(tmp_path, counts, 1, classes=classes, ambiguous="em", ids=ids)
    # Act
    taxa.merge_with_panel(out, pc, None, out / "merged", _salmonella_taxonomy(tmp_path, ids), nodes, names,
                          ("Viruses",))
    # Assert
    seal = manifest.verify(out / "merged")
    assert "unique_counts.tsv" in seal["artifacts"] and seal["unique_counts"] == "written"
    u = pd.read_csv(out / "merged/unique_counts.tsv", sep="\t").set_index("feature_id")["s"]
    c = pd.read_csv(out / "merged/counts.tsv", sep="\t").set_index("feature_id")["s"]
    assert u["t|28901|S"] == 101 + len(small) // 3
    assert c["t|28901|S"] == pytest.approx(101 + len(small) // 3 - 1.5e-4, abs=1e-9)


def test_inconsistent_unique_table_warns_and_merges_without_unique_counts(tmp_path, caplog):
    # Arrange: the fragment classes hold 5 fragments unique to V1, but the panel counts give V1 only 1
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em")
    pc = quant(tmp_path, [1.0, 0.0, 0.0], 1, classes={"ns|V1|like": 5}, ambiguous="em")
    (out / "merged").mkdir()
    (out / "merged/unique_counts.tsv").write_text("stale\n")
    # Act
    with caplog.at_level(logging.WARNING, logger="unclassified_meta"):
        taxa.merge_with_panel(out, pc, None, out / "merged")
    # Assert
    seal = manifest.verify(out / "merged")
    assert "unique_counts.tsv" not in seal["artifacts"]
    assert seal["unique_counts"].startswith("not written: ") and "exceed its expected count" in seal["unique_counts"]
    assert any("unique_counts.tsv" in r.getMessage() and "exceed its expected count" in r.getMessage() for r in caplog.records)
    c = pd.read_csv(out / "merged/counts.tsv", sep="\t").set_index("feature_id")["s"]
    assert c["ns|V1|like"] == 1


def test_merge_without_panel_classes_records_why_unique_counts_is_absent(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    out = tmp_path / "taxa"
    taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out, nodes, names, "S", ("Viruses",), "t", 0, 0,
                                   assign="em")
    pc = quant(tmp_path, [1, 0, 0], 1)
    taxa.merge_with_panel(out, pc, None, out / "merged")
    assert manifest.verify(out / "merged")["unique_counts"].startswith("not written: ")


def test_merged_unique_counts_of_a_large_class_table_take_seconds(tmp_path):
    # Arrange: 2,000 panel features, 4 samples and 200,000 fragment classes; every second class has candidates
    # in one feature only (unique to it), the others span two features (shared, not unique)
    rng = np.random.default_rng(1)
    feats = [f"ns|P{i}|like" for i in range(2000)]
    samples = ["a", "b", "c", "d"]
    n = 200_000
    first = rng.integers(0, len(feats), n)
    second = (first + 1 + rng.integers(0, len(feats) - 1, n)) % len(feats)
    shared = np.arange(n) % 2 == 1
    cands = [feats[i] + (";" + feats[j] if sh else "") for i, j, sh in zip(first, second, shared)]
    frag = rng.integers(1, 5, n)
    smp = np.array(samples)[rng.integers(0, len(samples), n)]
    classes = pd.DataFrame({"sample": smp, "candidates": cands, "fragments": frag})
    want = (classes[~shared].assign(row=[feats[i] for i in first[~shared]])
            .groupby(["row", "sample"])["fragments"].sum().unstack(fill_value=0)
            .reindex(index=feats, columns=samples, fill_value=0))
    pc = pd.DataFrame(want.to_numpy() + 1.5, index=feats, columns=samples)
    tc = pd.DataFrame(0, index=["t|1|S"], columns=samples)
    order = feats + ["t|1|S"]
    counts = pd.concat([pc, tc]).loc[order]
    uniq_in = {"taxa": tc, "classes": classes, "panel": None}
    # Act
    t0 = time.perf_counter()
    out = taxa.merged_unique_counts(uniq_in, pc, tc, None, samples, order, "em", counts)
    elapsed = time.perf_counter() - t0
    # Assert
    assert elapsed < 5
    assert (out.loc[feats].to_numpy() == want.to_numpy()).all() and (out.loc["t|1|S"] == 0).all()
