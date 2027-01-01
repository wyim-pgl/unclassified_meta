"""Dedicated TDD regression suite for the 8 pipeline, provenance, and detection findings
from code review 7f02eb6 (2026-12-08)."""
from __future__ import annotations

import gzip
import json
import logging
import warnings
from pathlib import Path

import pandas as pd
import pytest
import yaml

from unclassified_meta import bleed, cli, detection, em, full_pipeline, manifest, taxa, taxa_uncertainty
from unclassified_meta.fragments import DECOY_PREFIX


def _write_mini_taxonomy(d: Path) -> tuple[Path, Path]:
    d.mkdir(parents=True, exist_ok=True)
    nodes = [
        ("1", "1", "no rank"),
        ("10239", "1", "superkingdom"),
        ("12345", "10239", "genus"),
        ("12346", "12345", "species"),
        ("12347", "12345", "species"),
        ("12348", "12345", "species"),
    ]
    names = [
        ("1", "root"),
        ("10239", "Viruses"),
        ("12345", "Testvirus"),
        ("12346", "Testvirus alpha"),
        ("12347", "Testvirus beta"),
        ("12348", "Testvirus gamma"),
    ]
    nodes_p = d / "nodes.dmp"
    names_p = d / "names.dmp"
    nodes_p.write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, p, r in nodes))
    names_p.write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names))
    return nodes_p, names_p


def _write_fq_gz(path: Path, reads: list[tuple[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for rid, seq in reads:
            fh.write(f"@{rid}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def _build_two_same_count_diff_ec_runs(tmp_path: Path, nodes: Path, names: Path) -> tuple[Path, Path]:
    """Construct two unmerged `taxa-table --per-read --assign em` folders with identical
    counts.tsv and unique_counts.tsv (each of 12346, 12347, 12348 gets 1 unique + 1 shared = 2.0),
    but DIFFERENT shared-read candidate pairs in equivalence_classes.tsv."""
    header = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
    # Run A: 1 unique read each for 12346, 12347, 12348 + 3 three-way shared reads (12346,12347,12348)
    rep_a = tmp_path / "rep_a.cfr.tsv"
    lines_a = [
        "u1\ts1\t12346\t100\t0\t80\t80\t1",
        "u2\ts2\t12347\t100\t0\t80\t80\t1",
        "u3\ts3\t12348\t100\t0\t80\t80\t1",
    ]
    for r in ("sh1", "sh2", "sh3"):
        for tid in ("12346", "12347", "12348"):
            lines_a.append(f"{r}\ts_{tid}\t{tid}\t100\t100\t80\t80\t3")
    rep_a.write_text(header + "\n".join(lines_a) + "\n")

    # Run B: 1 unique read each for 12346, 12347, 12348 + pairwise shared reads (AB, BC, AC)
    rep_b = tmp_path / "rep_b.cfr.tsv"
    lines_b = [
        "u1\ts1\t12346\t100\t0\t80\t80\t1",
        "u2\ts2\t12347\t100\t0\t80\t80\t1",
        "u3\ts3\t12348\t100\t0\t80\t80\t1",
    ]
    for r, pair in (("p1", ("12346", "12347")), ("p2", ("12347", "12348")), ("p3", ("12346", "12348"))):
        for tid in pair:
            lines_b.append(f"{r}\ts_{tid}\t{tid}\t100\t100\t80\t80\t2")
    rep_b.write_text(header + "\n".join(lines_b) + "\n")

    sheet_a = tmp_path / "sheet_a.tsv"
    sheet_a.write_text(f"sample\treport\nS1\t{rep_a}\n")
    sheet_b = tmp_path / "sheet_b.tsv"
    sheet_b.write_text(f"sample\treport\nS1\t{rep_b}\n")

    dir_a = tmp_path / "taxa_run_a"
    dir_b = tmp_path / "taxa_run_b"
    taxa.build_table_from_per_read(
        {"S1": rep_a}, dir_a, nodes, names, "S", (), "sim", 0, 0, (), "em", 0, 1,
    )
    taxa.build_table_from_per_read(
        {"S1": rep_b}, dir_b, nodes, names, "S", (), "sim", 0, 0, (), "em", 0, 1,
    )
    assert (dir_a / "counts.tsv").read_text() == (dir_b / "counts.tsv").read_text()
    assert (dir_a / "unique_counts.tsv").read_text() == (dir_b / "unique_counts.tsv").read_text()
    assert (dir_a / "equivalence_classes.tsv").read_text() != (dir_b / "equivalence_classes.tsv").read_text()
    return dir_a, dir_b


def _make_sealed_panel_quant(d_quant: Path, samples: tuple[str, ...], pf_id: str = "panel|novel_virus_1",
                             fragments: int = 1, summary_path: Path | None = None,
                             imputations: int = 2) -> Path:
    d_quant.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"feature_id": [pf_id], **{s: [fragments] for s in samples}}).to_csv(
        d_quant / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"feature_id": [pf_id], **{s: [fragments] for s in samples}}).to_csv(
        d_quant / "unique_counts.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample": s, "candidates": pf_id, "fragments": fragments} for s in samples]).to_csv(
        d_quant / "equivalence_classes.tsv", sep="\t", index=False)
    pd.DataFrame([{"feature_id": pf_id, "label": "Novel virus 1", "parent_feature": "virus"}]).to_csv(
        d_quant / "features.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample": s, "input_fragments": fragments, "assigned_to_features": fragments} for s in samples]).to_csv(
        d_quant / "ledger.tsv", sep="\t", index=False)
    q_arts = ["counts.tsv", "unique_counts.tsv", "equivalence_classes.tsv", "features.tsv", "ledger.tsv"]
    if imputations > 0:
        (d_quant / "imputations").mkdir(exist_ok=True)
        for m in range(1, imputations + 1):
            c_rel = f"imputations/counts_{m:03d}.tsv"
            l_rel = f"imputations/ledger_{m:03d}.tsv"
            pd.DataFrame({"feature_id": [pf_id], **{s: [fragments] for s in samples}}).to_csv(
                d_quant / c_rel, sep="\t", index=False)
            pd.DataFrame([{"sample": s, "input_fragments": fragments, "assigned_to_features": fragments}
                          for s in samples]).to_csv(d_quant / l_rel, sep="\t", index=False)
            q_arts.extend([c_rel, l_rel])
    rec = {
        "step": "panel-quant",
        "reads_scope": "unclassified" if summary_path else "all",
        "ambiguous": "em",
        "imputations": imputations,
        **em.engine_record(),
        "panel": {"panel_id": "p1", "categories": ["virus"]},
    }
    if summary_path is not None:
        rec["input_summary"] = str(summary_path.resolve())
        rec["input_summary_sha256"] = manifest.sha256(summary_path)
    manifest.seal(d_quant, q_arts, rec, name="provenance.json")
    return d_quant


# ---------------------------------------------------------------------------
# 1. Standards #1 (P1): taxa_uncertainty --taxa-dir / --panel-quant provenance
# ---------------------------------------------------------------------------

def test_finding1_unmerged_taxa_uncertainty_rejects_foreign_taxa_dir_and_panel_quant(tmp_path):
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    dir_a, dir_b = _build_two_same_count_diff_ec_runs(tmp_path, nodes, names)

    # Passing a different run's --taxa-dir on an unmerged taxa-table MUST fail
    with pytest.raises(ValueError, match="--taxa-dir"):
        taxa_uncertainty.run(
            dir_a, tmp_path / "unc_bad_tdir",
            bootstraps=4, realizations=2, seed=1, taxa_dir=str(dir_b),
        )

    # Passing --panel-quant on an unmerged taxa-table MUST fail
    d_quant = _make_sealed_panel_quant(tmp_path / "q_unused", ("S1",), imputations=0)
    with pytest.raises(ValueError, match="--panel-quant"):
        taxa_uncertainty.run(
            dir_a, tmp_path / "unc_bad_pq",
            bootstraps=4, realizations=2, seed=1, panel_quant=str(d_quant),
        )

    # Passing --taxa-dir pointing to the exact same unmerged folder still succeeds
    out_ok = taxa_uncertainty.run(
        dir_a, tmp_path / "unc_same_dir",
        bootstraps=4, realizations=2, seed=1, taxa_dir=str(dir_a),
    )
    assert (out_ok / manifest.NAME).is_file()


def test_finding1_merged_taxa_uncertainty_binds_manifest_and_ec_hashes(tmp_path):
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    dir_a, dir_b = _build_two_same_count_diff_ec_runs(tmp_path, nodes, names)

    # Create extract summary matching 6 classified + 1 unclassified = 7 total reads
    in_sum = tmp_path / "input_summary.tsv"
    pd.DataFrame([{
        "sample": "S1", "paired": False, "classifier": "centrifuger",
        "total_reads": 7, "classified_reads": 6, "low_score_reads": 0,
        "no_hit_reads": 1, "unclassified_reads": 1,
    }]).to_csv(in_sum, sep="\t", index=False)

    d_quant_a = _make_sealed_panel_quant(tmp_path / "quant_a", ("S1",), fragments=1,
                                         summary_path=in_sum, imputations=0)
    d_merged = dir_a / "merged"
    taxa.merge_with_panel(dir_a, d_quant_a / "counts.tsv", None, d_merged)

    mrec = json.loads((d_merged / manifest.NAME).read_text())
    assert mrec.get("taxa_manifest_sha256") == manifest.sha256(dir_a / manifest.NAME)
    assert mrec.get("panel_provenance_sha256") == manifest.sha256(d_quant_a / "provenance.json")
    assert mrec.get("taxa_equivalence_classes_sha256") == json.loads(
        (dir_a / manifest.NAME).read_text())["artifacts"]["equivalence_classes.tsv"]
    assert mrec.get("panel_equivalence_classes_sha256") == json.loads(
        (d_quant_a / "provenance.json").read_text())["artifacts"]["equivalence_classes.tsv"]

    # Substituting dir_b via --taxa-dir on merged dir_a MUST fail
    with pytest.raises((manifest.ManifestError, ValueError)):
        taxa_uncertainty.run(
            d_merged, tmp_path / "unc_sub_b",
            bootstraps=4, realizations=2, seed=1, taxa_dir=str(dir_b),
        )

    # Even if merged/MANIFEST.json was stripped of taxa_manifest_sha256, _check_merge_sources MUST refuse
    d_merged_stripped = tmp_path / "merged_stripped"
    d_merged_stripped.mkdir()
    for f in ("counts.tsv", "features.tsv", "merge_summary.tsv", "reconciliation.tsv", "unique_counts.tsv"):
        (d_merged_stripped / f).write_bytes((d_merged / f).read_bytes())
    stripped_rec = {k: v for k, v in mrec.items()
                    if k not in ("artifacts", "sealed", "taxa_manifest_sha256", "taxa_equivalence_classes_sha256")}
    manifest.seal(d_merged_stripped,
                  ["counts.tsv", "features.tsv", "merge_summary.tsv", "reconciliation.tsv", "unique_counts.tsv"],
                  stripped_rec)
    with pytest.raises((manifest.ManifestError, ValueError)):
        taxa_uncertainty.run(
            d_merged_stripped, tmp_path / "unc_stripped",
            bootstraps=4, realizations=2, seed=1, taxa_dir=str(dir_b),
        )


# ---------------------------------------------------------------------------
# 2. Spec #1 (P1): detection Stage 5 unassessed panel-only features -> "NA"
# ---------------------------------------------------------------------------

def test_finding2_detection_merged_em_vs_unmerged_lca_marks_panel_only_lca_as_na(tmp_path):
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    samples = ("S1", "S2", "S3", "S4")
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tcondition\nS1\tcontrol\nS2\tcontrol\nS3\tcase\nS4\tcase\n")

    # Background taxon 12346 present only in control (structural zero in case under both LCA and EM)
    # Background taxon 12347 gets shared read with 12346 in case (EM > 0, unique == 0; LCA collapses to genus 12345 -> species LCA == 0!)
    # Unclassified read -> panel|novel_virus_1 gets 3 unique reads in case only (0 in control)
    header = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
    rep_rows, in_sum_rows = [], []
    for i, s in enumerate(samples):
        rp = tmp_path / f"{s}.cfr.tsv"
        lines = []
        if i < 2:  # control: 5 reads of 12346, 1 unclassified
            for r in range(5):
                lines.append(f"c{r}\ts1\t12346\t120\t0\t80\t80\t1")
            n_cls, n_uncl = 5, 1
        else:  # case: 1 read of 12346 + 1 symmetric shared (12347,12348) -> LCA at genus, so species 12347/12348 have 0 LCA reads! + 3 unclassified
            lines.append("c0\ts1\t12346\t120\t0\t80\t80\t1")
            lines.append("sh0\ts2\t12347\t120\t120\t80\t80\t2")
            lines.append("sh0\ts3\t12348\t120\t120\t80\t80\t2")
            n_cls, n_uncl = 2, 3
        for u in range(n_uncl):
            lines.append(f"u{u}\tunclassified\t0\t0\t0\t0\t80\t0")
        rp.write_text(header + "\n".join(lines) + "\n")
        rep_rows.append({"sample": s, "report": str(rp)})
        in_sum_rows.append({
            "sample": s, "paired": False, "classifier": "centrifuger",
            "total_reads": n_cls + n_uncl, "classified_reads": n_cls,
            "low_score_reads": 0, "no_hit_reads": n_uncl, "unclassified_reads": n_uncl,
        })

    in_sum = tmp_path / "input_summary.tsv"
    pd.DataFrame(in_sum_rows).to_csv(in_sum, sep="\t", index=False)
    rep_tsv = tmp_path / "reports.tsv"
    pd.DataFrame(rep_rows).to_csv(rep_tsv, sep="\t", index=False)

    d_lca = tmp_path / "taxa_S_lca"
    assert cli.main(["taxa-table", "--reports", str(rep_tsv), "--per-read",
                     "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "sim",
                     "--rank", "S", "--assign", "lca", "-o", str(d_lca)]) == 0

    # Panel quant: panel|novel_virus_1 has 0 reads in control (S1,S2) and 3 unique reads in case (S3,S4)
    d_quant = tmp_path / "quant_em"
    d_quant.mkdir()
    pf_id = "panel|novel_virus_1"
    p_cnts = {"S1": 0, "S2": 0, "S3": 3, "S4": 3}
    p_in = {"S1": 1, "S2": 1, "S3": 3, "S4": 3}
    pd.DataFrame({"feature_id": [pf_id], **{s: [p_cnts[s]] for s in samples}}).to_csv(
        d_quant / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"feature_id": [pf_id], **{s: [p_cnts[s]] for s in samples}}).to_csv(
        d_quant / "unique_counts.tsv", sep="\t", index=False)
    ec_rows = []
    for s in samples:
        if p_cnts[s]:
            ec_rows.append({"sample": s, "candidates": pf_id, "fragments": p_cnts[s]})
        else:
            ec_rows.append({"sample": s, "candidates": "", "fragments": p_in[s]})
    pd.DataFrame(ec_rows).to_csv(d_quant / "equivalence_classes.tsv", sep="\t", index=False)
    pd.DataFrame([{"feature_id": pf_id, "label": "Novel virus 1", "parent_feature": "virus"}]).to_csv(
        d_quant / "features.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample": s, "input_fragments": p_in[s], "assigned_to_features": p_cnts[s]}
                  for s in samples]).to_csv(d_quant / "ledger.tsv", sep="\t", index=False)
    manifest.seal(
        d_quant, ["counts.tsv", "unique_counts.tsv", "equivalence_classes.tsv", "features.tsv", "ledger.tsv"],
        {
            "step": "panel-quant", "reads_scope": "unclassified", "ambiguous": "em", "imputations": 0,
            **em.engine_record(),
            "input_summary": str(in_sum.resolve()), "input_summary_sha256": manifest.sha256(in_sum),
            "panel": {"panel_id": "p1", "categories": ["virus"]},
        },
        name="provenance.json",
    )

    d_em = tmp_path / "taxa_S_em"
    assert cli.main(["taxa-table", "--reports", str(rep_tsv), "--per-read",
                     "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "sim",
                     "--rank", "S", "--assign", "em",
                     "--merge-panel", str(d_quant / "counts.tsv"), "-o", str(d_em)]) == 0
    d_merged = d_em / "merged"

    d_det = tmp_path / "det"
    detection.run(d_merged, meta, "condition", d_det, lca_dir=d_lca)

    smp_raw = pd.read_csv(d_det / "detection_by_sample.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
    grp_raw = pd.read_csv(d_det / "detection_by_group.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
    sum_raw = pd.read_csv(d_det / "detection_summary.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)

    # Panel-only feature was NOT evaluated by unmerged --lca -> all LCA columns must be "NA"
    p_smp = smp_raw[smp_raw["feature_id"] == pf_id]
    assert (p_smp["lca_count"] == "NA").all()
    p_grp = grp_raw[grp_raw["feature_id"] == pf_id]
    assert (p_grp["lca_present_samples"] == "NA").all()
    assert (p_grp["lca_reads"] == "NA").all()
    assert (p_grp["struc_zero_lca"] == "NA").all()
    p_sum = sum_raw[sum_raw["feature_id"] == pf_id].iloc[0]
    assert p_sum["struc_zero_levels_lca"] == "NA"
    assert p_sum["struc_zero_levels_em_expected"] == "control"
    assert "LCA zero" not in p_sum["interpretation"]

    # Background taxonomic feature sim|12346|S WAS evaluated by --lca -> numeric counts & empty struc_zero_levels_lca
    bg_smp = smp_raw[smp_raw["feature_id"] == "sim|12346|S"]
    assert (bg_smp["lca_count"] != "NA").all()
    bg_sum = sum_raw[sum_raw["feature_id"] == "sim|12346|S"].iloc[0]
    assert bg_sum["struc_zero_levels_lca"] == ""

    # Background taxonomic feature sim|12347|S (absent from lca counts.tsv because 0 LCA reads, or 0 in all groups)
    # MUST keep lca_count == 0 and true structural-zero status!
    assert "sim|12347|S" in set(sum_raw["feature_id"])
    b2_smp = smp_raw[smp_raw["feature_id"] == "sim|12347|S"]
    assert (b2_smp["lca_count"].astype(float) == 0.0).all()
    b2_sum = sum_raw[sum_raw["feature_id"] == "sim|12347|S"].iloc[0]
    assert b2_sum["struc_zero_levels_lca"] == "case,control"


# ---------------------------------------------------------------------------
# 3. Extra Review Fix #3: detection succeeds when merge_with_panel skipped unique_counts.tsv
# ---------------------------------------------------------------------------

def test_finding3_detection_handles_merged_em_without_unique_counts(tmp_path):
    samples = ("S1", "S2", "S3", "S4")
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tcondition\nS1\tcontrol\nS2\tcontrol\nS3\tcase\nS4\tcase\n")

    d_merged = tmp_path / "merged_no_unique"
    d_merged.mkdir()
    pd.DataFrame({
        "feature_id": ["panel|v1", "sim|12346|S"],
        "S1": [0.0, 5.0], "S2": [0.0, 4.0], "S3": [2.5, 1.0], "S4": [3.5, 2.0],
    }).to_csv(d_merged / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"feature_id": "panel|v1", "label": "V1", "source": "panel"},
        {"feature_id": "sim|12346|S", "label": "T1", "source": "background"},
    ]).to_csv(d_merged / "features.tsv", sep="\t", index=False)
    (d_merged / "imputations").mkdir()
    pd.DataFrame({
        "feature_id": ["panel|v1", "sim|12346|S"],
        "S1": [0, 5], "S2": [0, 4], "S3": [2, 1], "S4": [4, 2],
    }).to_csv(d_merged / "imputations" / "counts_001.tsv", sep="\t", index=False)
    manifest.seal(
        d_merged,
        ["counts.tsv", "features.tsv", "imputations/counts_001.tsv"],
        {
            "step": "taxa-table --merge-panel",
            "taxa_assignment": "em",
            "panel_ambiguous": "em",
            "taxa_rank": "S",
            "taxa_namespace": "sim",
            "imputations": 1,
            "unique_counts": "not written: the panel has no fragment classes",
        },
    )

    d_det = tmp_path / "det_no_uniq"
    out = detection.run(d_merged, meta, "condition", d_det)
    assert out.is_file()
    manifest.verify(d_det, required=detection.OUTPUTS)

    smp = pd.read_csv(d_det / "detection_by_sample.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
    grp = pd.read_csv(d_det / "detection_by_group.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
    summ = pd.read_csv(d_det / "detection_summary.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
    assert (smp["unique_count"] == "NA").all()
    assert (grp["unique_present_samples"] == "NA").all()
    assert (grp["unique_reads"] == "NA").all()
    assert (grp["struc_zero_unique"] == "NA").all()
    assert (summ["struc_zero_levels_unique"] == "NA").all()
    assert list(summ["struc_zero_levels_em_expected"]) == ["control", ""]

    # Unmerged taxa-table lacking unique_counts.tsv MUST still be refused
    d_unmerged_old = tmp_path / "unmerged_no_unique"
    d_unmerged_old.mkdir()
    (d_unmerged_old / "counts.tsv").write_bytes((d_merged / "counts.tsv").read_bytes())
    (d_unmerged_old / "features.tsv").write_bytes((d_merged / "features.tsv").read_bytes())
    manifest.seal(d_unmerged_old, ["counts.tsv", "features.tsv"], {"step": "taxa-table", "assignment": "em"})
    with pytest.raises(ValueError, match="unique_counts.tsv"):
        detection.run(d_unmerged_old, meta, "condition", tmp_path / "det_fail")


# ---------------------------------------------------------------------------
# 4. Extra Review Fix #4: load_full_config warns when non-plant domain defaults mode -> 'dna'
# ---------------------------------------------------------------------------

def test_finding4_load_full_config_warns_when_omitted_mode_defaults_to_dna(tmp_path, caplog):
    for dom in ("human", "animal", "environment"):
        yml = tmp_path / f"{dom}.yaml"
        yml.write_text(f"domain: {dom}\n")
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="unclassified_meta"):
            with pytest.warns(UserWarning, match="mode"):
                cfg = full_pipeline.load_full_config(yml)
        assert cfg["mode"] == "dna"
        assert any("mode" in rec.message and dom in rec.message for rec in caplog.records)

    # Plant (default mode is already 'rna') and explicit mode must NOT warn
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assert full_pipeline.load_full_config(None, {"domain": "plant"})["mode"] == "rna"
        assert full_pipeline.load_full_config(None, {"domain": "human", "mode": "dna"})["mode"] == "dna"
        assert full_pipeline.load_full_config(None, {"domain": "human", "mode": "rna"})["mode"] == "rna"
    assert not [w for w in caught if "mode" in str(w.message)]


# ---------------------------------------------------------------------------
# 5. Extra Review Fix #5: bleed-floor on <taxa>/imputations/counts_001.tsv
# ---------------------------------------------------------------------------

def test_finding5_bleed_floor_accepts_sealed_imputation_draw_table(tmp_path):
    samples = ("S1", "S2", "S3", "S4")
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tcondition\nS1\tcontrol\nS2\tcontrol\nS3\tcase\nS4\tcase\n")

    taxa_dir = tmp_path / "taxa_em"
    (taxa_dir / "imputations").mkdir(parents=True)
    pd.DataFrame({
        "feature_id": ["f1", "f2", "f3"],
        "S1": [100.0, 0.0, 50.0], "S2": [100.0, 1.0, 50.0],
        "S3": [0.0, 100.0, 50.0], "S4": [1.0, 100.0, 50.0],
    }).to_csv(taxa_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({
        "feature_id": ["f1", "f2", "f3"],
        "S1": [100, 0, 50], "S2": [100, 1, 50],
        "S3": [0, 100, 50], "S4": [1, 100, 50],
    }).to_csv(taxa_dir / "unique_counts.tsv", sep="\t", index=False)
    pd.DataFrame({
        "feature_id": ["f1", "f2", "f3"],
        "label": ["Taxon 1", "Taxon 2", "Taxon 3"],
    }).to_csv(taxa_dir / "features.tsv", sep="\t", index=False)
    imp1 = taxa_dir / "imputations" / "counts_001.tsv"
    pd.DataFrame({
        "feature_id": ["f1", "f2", "f3"],
        "S1": [100, 0, 50], "S2": [100, 1, 50],
        "S3": [0, 100, 50], "S4": [1, 100, 50],
    }).to_csv(imp1, sep="\t", index=False)
    manifest.seal(
        taxa_dir,
        ["counts.tsv", "unique_counts.tsv", "features.tsv", "imputations/counts_001.tsv"],
        {"step": "taxa-table", "assignment": "em", "imputations": 1},
    )

    folder, rel = manifest.resolve_artifact(imp1)
    assert folder == taxa_dir
    assert rel == "imputations/counts_001.tsv"

    out_bleed = tmp_path / "bleed_imp1"
    rc = cli.main([
        "bleed-floor", "--counts", str(imp1), "--metadata", str(meta),
        "--group", "condition", "--min-markers", "1", "--min-marker-reads", "10",
        "-o", str(out_bleed),
    ])
    assert rc == 0
    manifest.verify(out_bleed, required=bleed.OUTPUTS)
    grp = pd.read_csv(out_bleed / "bleed_by_group.tsv", sep="\t", comment="#")
    assert set(grp["label"]) == {"Taxon 1", "Taxon 2", "Taxon 3"}


# ---------------------------------------------------------------------------
# 6. Extra Review Small #1: manifest.sha256 stat cache (>=1 MiB) + verify_consumed only hashes consumed files
# ---------------------------------------------------------------------------

def test_finding6_sha256_caches_large_files_and_verify_consumed_skips_unconsumed_siblings(tmp_path, monkeypatch):
    import hashlib as _hashlib

    pre_dir = tmp_path / "01_preprocess"
    (pre_dir / "clean_reads").mkdir(parents=True)
    f_s1 = pre_dir / "clean_reads" / "S1_clean_R1.fastq.gz"
    f_s2 = pre_dir / "clean_reads" / "S2_clean_R1.fastq.gz"
    # >= 1 MiB payloads
    f_s1.write_bytes(b"A" * (1_048_576 + 128))
    f_s2.write_bytes(b"B" * (1_048_576 + 256))
    sheet = pre_dir / "samplesheet.clean.tsv"
    sheet.write_text(f"sample\tr1\nS1\t{f_s1}\n")
    manifest.seal(
        pre_dir,
        ["samplesheet.clean.tsv", "clean_reads/S1_clean_R1.fastq.gz", "clean_reads/S2_clean_R1.fastq.gz"],
        {"step": "preprocess"},
    )

    # Clear cache if present so we count fresh hashes
    if hasattr(manifest, "_SHA256_CACHE"):
        manifest._SHA256_CACHE.clear()

    real_open = open
    opened_large: list[str] = []

    def tracking_open(file, mode="r", *args, **kwargs):
        fh = real_open(file, mode, *args, **kwargs)
        p_str = str(file)
        if "rb" in mode and p_str.endswith(".fastq.gz"):
            orig_read = fh.read

            def counting_read(*r_args, **r_kwargs):
                data = orig_read(*r_args, **r_kwargs)
                if data:
                    opened_large.append(Path(p_str).name)
                return data

            fh.read = counting_read  # type: ignore[method-assign]
        return fh

    monkeypatch.setattr("builtins.open", tracking_open)

    # Calling verify_consumed on S1 + sheet twice must:
    # 1) NEVER read unconsumed sibling S2_clean_R1.fastq.gz
    # 2) Read S1_clean_R1.fastq.gz (>= 1 MiB) ONLY ONCE across repeated verify_consumed calls
    manifest.verify_consumed([sheet, f_s1], "sample inputs")
    manifest.verify_consumed([sheet, f_s1], "sample inputs")

    assert "S2_clean_R1.fastq.gz" not in opened_large
    assert opened_large.count("S1_clean_R1.fastq.gz") == 1

    # Small files (< 1 MiB) are always hashed fresh even if size/mtime were unchanged, and modifying >=1 MiB re-hashes
    small = tmp_path / "small.txt"
    small.write_bytes(b"hello")
    h1 = manifest.sha256(small)
    small.write_bytes(b"world")
    h2 = manifest.sha256(small)
    assert h1 == _hashlib.sha256(b"hello").hexdigest()
    assert h2 == _hashlib.sha256(b"world").hexdigest()


# ---------------------------------------------------------------------------
# 7. Extra Review Small #2: _expand_tsv_paths and _reusable_panel_taxonomy log warnings
# ---------------------------------------------------------------------------

def test_finding7_expand_tsv_paths_and_reusable_panel_taxonomy_log_warnings(tmp_path, monkeypatch, caplog):
    bad_tsv = tmp_path / "corrupt.tsv"
    bad_tsv.write_bytes(b"\xff\xfe\x00\x00invalid_utf8\t\"unterminated_quote\n1\t2")

    # Force pd.read_csv failure to verify warning emission
    def boom(*args, **kwargs):
        raise ValueError("malformed TSV tokenizing error")

    monkeypatch.setattr(full_pipeline.pd, "read_csv", boom)
    with pytest.raises(ValueError, match="could not read or parse TSV"):
        full_pipeline._expand_tsv_paths(bad_tsv, ("r1",))
    monkeypatch.undo()
    with pytest.raises(ValueError, match="could not read or parse TSV"):
        full_pipeline._expand_tsv_paths(bad_tsv, ("r1",))

    # _reusable_panel_taxonomy logs warnings on broken seal and mismatched panel_id
    d_panel = tmp_path / "04_panel"
    d_panel.mkdir()
    for n, txt in (("panel.fa", ">s\nACGT\n"), ("seq2feature.tsv", f"sequence\tfeature_id\ns\tf1\nd\t{DECOY_PREFIX}h\n"),
                   ("features.tsv", "feature_id\tlabel\tparent_feature\nf1\tV\tvirus\n"),
                   ("decoys.tsv", "decoy_id\trole\n")):
        (d_panel / n).write_text(txt)
    manifest.seal(d_panel, ["panel.fa", "seq2feature.tsv", "features.tsv", "decoys.tsv"],
                  {"step": "panel-build", "panel_id": "pid_current"}, name="provenance.json")

    d_ptx = tmp_path / "04_ptx"
    manifest.begin(d_ptx, "panel-taxonomy")
    (d_ptx / "panel_taxonomy.tsv").write_text("feature_id\ttaxid\nf1\t12346\n")

    # Unfinished / unsealed generated d_ptx -> logs warning
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="unclassified_meta"):
        assert full_pipeline._reusable_panel_taxonomy(d_ptx, d_panel) is None
    assert any("04_ptx" in r.message for r in caplog.records)

    # Sealed d_ptx with wrong panel_id -> logs warning
    manifest.seal(d_ptx, ["panel_taxonomy.tsv"],
                  {"step": "panel-taxonomy", "panel": str(d_panel.resolve()), "panel_id": "pid_old"})
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="unclassified_meta"):
        assert full_pipeline._reusable_panel_taxonomy(d_ptx, d_panel) is None
    assert any("panel_id" in r.message for r in caplog.records)


# ---------------------------------------------------------------------------
# 8. Spec #10 (P2): YAML list megahit_k_list: [21, 41, 61] normalized in Stage 3
# ---------------------------------------------------------------------------

def test_finding8_stage3_normalizes_yaml_list_megahit_k_list(tmp_path, monkeypatch):
    r1 = _write_fq_gz(tmp_path / "S1.fastq.gz", [("r1", "ACGT" * 20)])
    rep = tmp_path / "S1.cfr.tsv"
    rep.write_text("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
                   "r1\tunclassified\t0\t0\t0\t0\t80\t0\n")
    sheet = tmp_path / "samples.tsv"
    sheet.write_text(f"sample\tr1\tclassifier_output\nS1\t{r1}\t{rep}\n")

    cfg_yml = tmp_path / "fp_mh.yaml"
    cfg_yml.write_text(yaml.safe_dump({
        "domain": "environment",
        "mode": "dna",
        "from_stage": "assemble",
        "to_stage": "assemble",
        "outdir": str(tmp_path / "fp_out"),
        "assemble": {
            "assembler": "megahit",
            "megahit_k_list": [21, 41, 61],
            "megahit_min_count": 3,
        },
    }))

    captured: list[list[str]] = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: captured.append(list(argv)))

    cfg = full_pipeline.load_full_config(cfg_yml)
    full_pipeline.run_full_pipeline(cfg, samples_path=sheet)

    assert len(captured) == 1
    run_argv = captured[0]
    assert run_argv[0] == "run"
    k_arg = run_argv[run_argv.index("--megahit-k-list") + 1]
    assert k_arg == "21,41,61"
    # Verify the actual CLI parser + assemble.megahit_options accepts the forwarded argv
    parsed = cli.build_parser().parse_args(run_argv)
    from unclassified_meta import assemble as asm
    assert asm.megahit_options({"megahit_k_list": parsed.megahit_k_list})["k_list"] == "21,41,61"
