"""Regression tests for closed-issue audit items #16 (adapters.py) and #48 (Figure 6 README)."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.metagenomics_eval import adapters, score_benchmark


def _make_held_out_truth(tmp_path: Path, dna: str) -> adapters.TruthContext:
    truth_path = tmp_path / "truth.tsv"
    pd.DataFrame([
        {
            "sample": "S1",
            "taxon_id": "91003",
            "taxon_name": "Mockbacter gamma",
            "rank": "S",
            "db_status": "held_out",
            "sister_taxid": "91002",
            "true_read_pairs": 10,
            "true_prop_total": 1.0,
            "true_prop_microbial": 1.0,
        },
    ]).to_csv(truth_path, sep="\t", index=False)
    ref_map_path = tmp_path / "ref_taxid_map.tsv"
    pd.DataFrame([
        {
            "ref_accession": "NC_91003.1",
            "organism": "Mockbacter gamma",
            "taxon_id": "91003",
            "taxon_name": "Mockbacter gamma",
            "db_status": "held_out",
        },
    ]).to_csv(ref_map_path, sep="\t", index=False)
    ctx = adapters.load_truth_context(truth_path, ref_taxid_map=ref_map_path)
    ctx.truth_microbial_seqs["91003"] = dna
    return ctx


@pytest.mark.parametrize("identity_class", ["like", "protein_like", "unmatched", "centrifuger", "kraken2"])
@pytest.mark.parametrize("hint_style", ["accession_prefix", "taxid_column"])
def test_issue16_sequence_only_feature_with_taxid_hint_does_not_inflate_held_out_recall(
    tmp_path: Path,
    identity_class: str,
    hint_style: str,
) -> None:
    dna = "ACGTGTCAGATTCATGCAGCACATGTCAGGACTGACCTGATCGATCGTAGCTAGCTAGCTA"
    ctx = _make_held_out_truth(tmp_path, dna)

    table_dir = tmp_path / f"table_{identity_class}_{hint_style}"
    table_dir.mkdir()
    fid = f"panel|{identity_class}_feat"
    pd.DataFrame({"feature_id": [fid], "S1": [10.0]}).to_csv(table_dir / "counts.tsv", sep="\t", index=False)

    feat_row = {
        "feature_id": fid,
        "label": "Mockbacter gamma",
        "accession": "taxid:91003" if hint_style == "accession_prefix" else "NC_91003.1",
        "identity_class": identity_class,
        "source": "panel",
    }
    if hint_style == "taxid_column":
        feat_row["taxid"] = "91003"
    pd.DataFrame([feat_row]).to_csv(table_dir / "features.tsv", sep="\t", index=False)

    panel_dir = tmp_path / f"panel_{identity_class}_{hint_style}"
    panel_dir.mkdir()
    (panel_dir / "panel.fa").write_text(f">contig|c1\n{dna}\n")
    pd.DataFrame([
        {"sequence": "contig|c1", "feature_or_decoy": fid, "kind": "target", "source": "contig"},
    ]).to_csv(panel_dir / "seq2feature.tsv", sep="\t", index=False)

    profile = adapters.parse_unclassified_meta(
        table_dir,
        panel_dir=panel_dir,
        truth_ctx=ctx,
        verify_manifests=False,
    )
    assert list(profile.feature_meta["feature_key"]) == [f"unresolved:{fid}"]
    assert list(profile.feature_meta["match_rule"]) == ["unresolved_at_rank"]
    assert list(profile.feature_meta["sequence_truth_key"]) == ["91003"]

    summary, per_sample, per_taxon = score_benchmark.score_profile(profile, ctx)
    assert summary.loc[0, "held_out_recall"] == pytest.approx(0.0)
    assert summary.loc[0, "sequence_only_truth_taxa"] == pytest.approx(1.0)
    assert per_sample.loc[0, "tp"] == 0
    assert per_sample.loc[0, "fn"] == 1

    by_key = per_taxon.set_index("feature_key")
    assert by_key.loc["91003", "taxon_detected"] == 0
    assert by_key.loc["91003", "sequence_only_detected"] == 1
    assert by_key.loc["91003", "pred_count"] == pytest.approx(0.0)
    assert by_key.loc[f"unresolved:{fid}", "db_status"] == "unresolved"
    assert by_key.loc[f"unresolved:{fid}", "match_rule"] == "unresolved_at_rank"


@pytest.mark.parametrize("identity_class", ["like", "protein_like", "unmatched"])
def test_issue16_sequence_only_without_panel_seqs_stays_unresolved_with_zero_recall(
    tmp_path: Path,
    identity_class: str,
) -> None:
    dna = "ACGTGTCAGATTCATGCAGCACATGTCAGGACTGACCTGATCGATCGTAGCTAGCTAGCTA"
    ctx = _make_held_out_truth(tmp_path, dna)

    table_dir = tmp_path / f"no_panel_{identity_class}"
    table_dir.mkdir()
    fid = f"panel|{identity_class}_hint"
    pd.DataFrame({"feature_id": [fid], "S1": [10.0]}).to_csv(table_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([
        {
            "feature_id": fid,
            "label": "Mockbacter gamma",
            "accession": "taxid:91003",
            "identity_class": identity_class,
        },
    ]).to_csv(table_dir / "features.tsv", sep="\t", index=False)

    profile = adapters.parse_unclassified_meta(
        table_dir,
        truth_ctx=ctx,
        verify_manifests=False,
    )
    assert list(profile.feature_meta["match_rule"]) == ["unresolved_at_rank"]
    summary, _, per_taxon = score_benchmark.score_profile(profile, ctx)
    assert summary.loc[0, "held_out_recall"] == pytest.approx(0.0)
    by_key = per_taxon.set_index("feature_key")
    assert by_key.loc["91003", "taxon_detected"] == 0
    assert by_key.loc["91003", "sequence_only_detected"] == 0


@pytest.mark.parametrize("identity_class", ["taxon", "same", ""])
@pytest.mark.parametrize("hint_style", ["accession", "taxid_column"])
def test_issue16_rank_resolved_classes_still_match_exact_taxid(
    tmp_path: Path,
    identity_class: str,
    hint_style: str,
) -> None:
    dna = "ACGTGTCAGATTCATGCAGCACATGTCAGGACTGACCTGATCGATCGTAGCTAGCTAGCTA"
    ctx = _make_held_out_truth(tmp_path, dna)

    tag = f"{identity_class or 'baseline_empty'}_{hint_style}"
    table_dir = tmp_path / f"resolved_{tag}"
    table_dir.mkdir()
    fid = f"feat|{tag}"
    pd.DataFrame({"feature_id": [fid], "S1": [10.0]}).to_csv(table_dir / "counts.tsv", sep="\t", index=False)

    feat_row: dict[str, str] = {
        "feature_id": fid,
        "label": "Unrelated label",
        "accession": (
            ("91003" if identity_class == "taxon" else "taxid:91003")
            if hint_style == "accession"
            else ""
        ),
    }
    if hint_style == "taxid_column":
        feat_row["taxid"] = "91003"
    if identity_class:
        feat_row["identity_class"] = identity_class
    pd.DataFrame([feat_row]).to_csv(table_dir / "features.tsv", sep="\t", index=False)

    profile = adapters.parse_unclassified_meta(
        table_dir,
        truth_ctx=ctx,
        verify_manifests=False,
    )
    assert list(profile.feature_meta["feature_key"]) == ["91003"]
    assert list(profile.feature_meta["match_rule"]) == ["exact_taxid"]

    summary, _, per_taxon = score_benchmark.score_profile(profile, ctx)
    assert summary.loc[0, "held_out_recall"] == pytest.approx(1.0)
    by_key = per_taxon.set_index("feature_key")
    assert by_key.loc["91003", "taxon_detected"] == 1
    assert by_key.loc["91003", "sequence_only_detected"] == 0


def test_issue16_unresolved_hint_does_not_merge_into_resolved_taxid_without_truth_ctx(tmp_path: Path) -> None:
    table_dir = tmp_path / "mixed_no_truth"
    table_dir.mkdir()
    pd.DataFrame({
        "feature_id": ["bg|562|S", "panel|562_like"],
        "S1": [40.0, 10.0],
    }).to_csv(table_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([
        {
            "feature_id": "bg|562|S",
            "label": "Escherichia coli",
            "accession": "562",
            "identity_class": "taxon",
            "source": "background",
        },
        {
            "feature_id": "panel|562_like",
            "label": "Escherichia coli-like",
            "accession": "taxid:562",
            "identity_class": "like",
            "source": "panel",
        },
    ]).to_csv(table_dir / "features.tsv", sep="\t", index=False)

    profile = adapters.parse_unclassified_meta(table_dir, truth_ctx=None, verify_manifests=False)
    assert profile.counts is not None
    assert profile.counts.loc["562", "S1"] == pytest.approx(40.0)
    assert profile.counts.loc["unresolved:panel|562_like", "S1"] == pytest.approx(10.0)
    meta_by_key = profile.feature_meta.set_index("feature_key")
    assert meta_by_key.loc["562", "match_rule"] == "raw_taxid"
    assert meta_by_key.loc["unresolved:panel|562_like", "match_rule"] == "unresolved_at_rank"
