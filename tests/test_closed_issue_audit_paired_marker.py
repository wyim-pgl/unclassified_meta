from __future__ import annotations

import importlib.util
import math
from pathlib import Path
import sys

import pandas as pd
import pytest

from unclassified_meta import manifest

REPO_ROOT = Path(__file__).resolve().parents[1]
PAIRED_MARKER_PY = REPO_ROOT / "benchmarks" / "domain_repro" / "paired_marker_eval.py"


def _load_pm(name: str = "paired_marker_eval_audit"):
    spec = importlib.util.spec_from_file_location(name, PAIRED_MARKER_PY)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _write_um_taxa_dir(
    folder: Path,
    features: list[dict[str, str]],
    counts_by_sample: dict[str, list[float]],
) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    counts_df = pd.DataFrame({"feature_id": [f["feature_id"] for f in features], **counts_by_sample})
    counts_df.to_csv(folder / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(features).to_csv(folder / "features.tsv", sep="\t", index=False)
    manifest.seal(folder, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})
    return folder


# ---------------------------------------------------------------------------
# Issue #13: Single-sample pairing table must not map UNRELATED.kreport to SG1
# ---------------------------------------------------------------------------


def test_issue13_single_sample_rejects_unrelated_single_report_files(tmp_path: Path):
    pm = _load_pm("pm_audit_13_reject")

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([{
        "domain": "environment",
        "bioproject": "P13",
        "biosample": "B1",
        "shotgun_run": "SG1",
        "marker_assay": "16S",
        "marker_run": "MK1",
    }]).to_csv(pairs_p, sep="\t", index=False)

    mk_p = tmp_path / "marker.tsv"
    pd.DataFrame({
        "Taxon": ["k__Bacteria;p__Bacillota;g__Bacillus;s__subtilis"],
        "MK1": [50],
    }).to_csv(mk_p, sep="\t", index=False)

    feats = [{
        "feature_id": "t|1423|S",
        "accession": "1423",
        "label": "Bacillus subtilis",
        "identity_class": "taxon",
        "source": "background",
        "rank": "S",
        "lineage": "Bacteria;Bacillota;Bacillus;Bacillus subtilis",
    }]
    rec_dir = _write_um_taxa_dir(tmp_path / "rec", feats, {"SG1": [25.0]})
    base_dir = _write_um_taxa_dir(tmp_path / "base", feats, {"SG1": [0.0]})

    unrelated_kreport = tmp_path / "UNRELATED.kreport"
    unrelated_kreport.write_text("100.0\t100\t100\tU\t0\tunclassified\n")

    with pytest.raises(ValueError, match="UNRELATED"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            shotgun_baseline=unrelated_kreport,
            baseline_format="kraken2",
            shotgun_recovered=rec_dir,
            recovered_format="unclassified_meta",
            marker_table=mk_p,
            marker_unit="count",
            outdir=tmp_path / "out_k2_base",
        )

    with pytest.raises(ValueError, match="UNRELATED"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            shotgun_baseline=base_dir,
            baseline_format="unclassified_meta",
            shotgun_recovered=unrelated_kreport,
            recovered_format="kraken2",
            marker_table=mk_p,
            marker_unit="count",
            outdir=tmp_path / "out_k2_rec",
        )

    unrelated_cfr = tmp_path / "UNRELATED.quant.tsv"
    unrelated_cfr.write_text(
        "name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
        "Bacillus subtilis\t1423\tspecies\t4200000\t0\t0\t0.0\n"
    )
    with pytest.raises(ValueError, match="UNRELATED"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            shotgun_baseline=unrelated_cfr,
            baseline_format="centrifuger_quant",
            shotgun_recovered=rec_dir,
            recovered_format="unclassified_meta",
            marker_table=mk_p,
            marker_unit="count",
            outdir=tmp_path / "out_cfr_base",
        )


def test_issue13_single_sample_accepts_matching_stem_explicit_mapping_and_manifest_tsv(tmp_path: Path):
    pm = _load_pm("pm_audit_13_accept")

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([{
        "domain": "environment",
        "bioproject": "P13",
        "biosample": "B1",
        "shotgun_run": "SG1",
        "marker_assay": "16S",
        "marker_run": "MK1",
    }]).to_csv(pairs_p, sep="\t", index=False)

    mk_p = tmp_path / "marker.tsv"
    pd.DataFrame({
        "Taxon": ["k__Bacteria;p__Bacillota;g__Bacillus;s__subtilis"],
        "MK1": [50],
    }).to_csv(mk_p, sep="\t", index=False)

    feats = [{
        "feature_id": "t|1423|S",
        "accession": "1423",
        "label": "Bacillus subtilis",
        "identity_class": "taxon",
        "source": "background",
        "rank": "S",
        "lineage": "Bacteria;Bacillota;Bacillus;Bacillus subtilis",
    }]
    rec_dir = _write_um_taxa_dir(tmp_path / "rec", feats, {"SG1": [25.0]})

    kreport_body = "100.0\t100\t100\tU\t0\tunclassified\n"
    for fname in ("SG1.kreport", "SG1.kraken2", "SG1.report.tsv", "SG1.cfr.kreport"):
        fp = tmp_path / fname
        fp.write_text(kreport_body)
        res = pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            shotgun_baseline=fp,
            baseline_format="kraken2",
            shotgun_recovered=rec_dir,
            marker_table=mk_p,
            marker_unit="count",
            outdir=tmp_path / f"out_{fname}",
        )
        assert list(res["candidates"]["shotgun_run"]) == ["SG1"]
        assert list(res["candidates"]["candidate_class"]) == ["assembly_recovered"]

    cfr_fp = tmp_path / "SG1.cfr.tsv"
    cfr_fp.write_text(
        "name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
        "Bacillus subtilis\t1423\tspecies\t4200000\t0\t0\t0.0\n"
    )
    res_cfr = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        shotgun_baseline=cfr_fp,
        baseline_format="centrifuger_quant",
        shotgun_recovered=rec_dir,
        marker_table=mk_p,
        marker_unit="count",
        outdir=tmp_path / "out_cfr_stem",
    )
    assert list(res_cfr["candidates"]["candidate_class"]) == ["assembly_recovered"]

    # Explicit SAMPLE=PATH mapping works via CLI and Python API when filename is generic
    custom_base = tmp_path / "baseline_custom_name.kreport"
    custom_base.write_text(kreport_body)
    cli_out = tmp_path / "out_explicit_map"
    assert pm.main([
        "--pairs", str(pairs_p),
        "--shotgun-baseline", f"SG1={custom_base}",
        "--baseline-format", "kraken2",
        "--shotgun-recovered", str(rec_dir),
        "--marker-table", str(mk_p),
        "--marker-unit", "count",
        "-o", str(cli_out),
    ]) == 0
    cli_cands = pd.read_csv(cli_out / "paired_marker_candidates.tsv", sep="\t")
    assert list(cli_cands["shotgun_run"]) == ["SG1"]

    # Explicit mapping to a wrong sample ID must fail
    with pytest.raises(ValueError, match="OTHER"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            shotgun_baseline=f"OTHER={custom_base}",
            baseline_format="kraken2",
            shotgun_recovered=rec_dir,
            marker_table=mk_p,
            marker_unit="count",
            outdir=tmp_path / "out_wrong_explicit",
        )

    # 2-column TSV manifest mapping sample -> report path also works and checks sample IDs
    map_tsv = tmp_path / "baseline_map.tsv"
    pd.DataFrame([{"shotgun_run": "SG1", "path": str(custom_base)}]).to_csv(map_tsv, sep="\t", index=False)
    res_map = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        shotgun_baseline=map_tsv,
        baseline_format="kraken2",
        shotgun_recovered=rec_dir,
        marker_table=mk_p,
        marker_unit="count",
        outdir=tmp_path / "out_map_tsv",
    )
    assert list(res_map["candidates"]["shotgun_run"]) == ["SG1"]


# ---------------------------------------------------------------------------
# Issue #17: Marker #OTU ID NA must not count as 0 (unsupported), reject inf/<0
# ---------------------------------------------------------------------------


def test_issue17_marker_rejects_nonfinite_and_negative_values(tmp_path: Path):
    pm = _load_pm("pm_audit_17_invalid")

    for bad_token in ("inf", "+inf", "-inf", "Infinity", "-Infinity", "-1", "-0.01"):
        biom_p = tmp_path / f"biom_{bad_token}.tsv"
        biom_p.write_text(
            "# Constructed from biom file\n"
            "#OTU ID\tF11\n"
            f"k__Fungi;g__Saccharomyces;s__cerevisiae\t{bad_token}\n"
            "k__Fungi;g__Candida;s__albicans\t150\n"
        )
        with pytest.raises(ValueError):
            pm.load_marker_table(biom_p, rank="S", marker_unit="count")

        long_p = tmp_path / f"long_{bad_token}.tsv"
        long_p.write_text(
            "marker_run\ttaxon\tcount\n"
            f"F11\tSaccharomyces cerevisiae\t{bad_token}\n"
            "F11\tCandida albicans\t150\n"
        )
        with pytest.raises(ValueError):
            pm.load_marker_table(long_p, rank="S")


def test_issue17_marker_na_excluded_from_evaluable_denominator_in_wide_and_long(tmp_path: Path):
    pm = _load_pm("pm_audit_17_na")

    feats = [
        {
            "feature_id": "t|4932|S",
            "accession": "4932",
            "label": "Saccharomyces cerevisiae",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "Eukaryota;Fungi;Ascomycota;Saccharomyces cerevisiae",
        },
        {
            "feature_id": "t|5476|S",
            "accession": "5476",
            "label": "Candida albicans",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "Eukaryota;Fungi;Ascomycota;Candida albicans",
        },
    ]
    base_dir = _write_um_taxa_dir(tmp_path / "base", feats, {"SG_F11": [0.0, 0.0]})
    rec_dir = _write_um_taxa_dir(tmp_path / "rec", feats, {"SG_F11": [15.0, 20.0]})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([{
        "domain": "human",
        "bioproject": "P17",
        "biosample": "B_F11",
        "shotgun_run": "SG_F11",
        "marker_assay": "ITS2",
        "marker_run": "F11",
    }]).to_csv(pairs_p, sep="\t", index=False)

    # 1. Partial NA in wide #OTU ID table: S. cerevisiae is NA, C. albicans is 200
    biom_partial_na = tmp_path / "biom_partial_na.tsv"
    biom_partial_na.write_text(
        "# Constructed from biom file\n"
        "#OTU ID\tF11\n"
        "k__Fungi;g__Saccharomyces;s__cerevisiae\tNA\n"
        "k__Fungi;g__Candida;s__albicans\t200\n"
    )
    res_wide = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir,
        marker_table=biom_partial_na,
        outdir=tmp_path / "out_wide_na",
    )
    c_wide = res_wide["candidates"].set_index("taxon_label")
    assert c_wide.loc["Candida albicans", "marker_status"] == "supported"
    assert c_wide.loc["Saccharomyces cerevisiae", "marker_status"] == "missing_marker_data"
    assert math.isnan(float(c_wide.loc["Saccharomyces cerevisiae", "marker_count"]))

    bs_wide = res_wide["by_sample"].set_index("candidate_class")
    assert bs_wide.loc["assembly_recovered", "n_candidates"] == 2
    assert bs_wide.loc["assembly_recovered", "n_supported"] == 1
    assert bs_wide.loc["assembly_recovered", "n_unsupported"] == 0
    assert bs_wide.loc["assembly_recovered", "n_missing_marker"] == 1
    assert bs_wide.loc["assembly_recovered", "n_in_scope_resolvable"] == 1
    assert bs_wide.loc["assembly_recovered", "support_rate_among_resolvable"] == pytest.approx(1.0)

    # 2. Entire sample column is NA in #OTU ID table -> all candidates missing_marker_data, denominator 0
    biom_all_na = tmp_path / "biom_all_na.tsv"
    biom_all_na.write_text(
        "# Constructed from biom file\n"
        "#OTU ID\tF11\n"
        "k__Fungi;g__Saccharomyces;s__cerevisiae\tNA\n"
        "k__Fungi;g__Candida;s__albicans\tNaN\n"
    )
    res_all_na = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir,
        marker_table=biom_all_na,
        outdir=tmp_path / "out_all_na",
    )
    bs_all_na = res_all_na["by_sample"].set_index("candidate_class")
    assert set(res_all_na["candidates"]["marker_status"]) == {"missing_marker_data"}
    assert bs_all_na.loc["assembly_recovered", "n_in_scope_resolvable"] == 0
    assert bs_all_na.loc["assembly_recovered", "n_unsupported"] == 0
    assert bs_all_na.loc["assembly_recovered", "n_missing_marker"] == 2

    # 3. Long format with NA vs observed 0
    long_na = tmp_path / "long_na.tsv"
    long_na.write_text(
        "marker_run\ttaxon\tcount\n"
        "F11\tk__Fungi;g__Saccharomyces;s__cerevisiae\tNA\n"
        "F11\tk__Fungi;g__Candida;s__albicans\t0\n"
    )
    res_long = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir,
        marker_table=long_na,
        outdir=tmp_path / "out_long_na",
    )
    c_long = res_long["candidates"].set_index("taxon_label")
    assert c_long.loc["Saccharomyces cerevisiae", "marker_status"] == "missing_marker_data"
    assert c_long.loc["Candida albicans", "marker_status"] == "unsupported"
    bs_long = res_long["by_sample"].set_index("candidate_class")
    assert bs_long.loc["assembly_recovered", "n_in_scope_resolvable"] == 1
    assert bs_long.loc["assembly_recovered", "n_unsupported"] == 1
    assert bs_long.loc["assembly_recovered", "n_missing_marker"] == 1

    # 4. Proportion #OTU ID table with a complete column (sum=1.0) and an NA cell in F11
    biom_prop_na = tmp_path / "biom_prop_na.tsv"
    biom_prop_na.write_text(
        "# Constructed from biom file\n"
        "#OTU ID\tF1\tF11\n"
        "k__Fungi;g__Saccharomyces;s__cerevisiae\t0.0\tNA\n"
        "k__Fungi;g__Candida;s__albicans\t1.0\t0.958\n"
    )
    res_prop_na = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir,
        marker_table=biom_prop_na,
        outdir=tmp_path / "out_prop_na",
    )
    assert res_prop_na["marker_unit"] == "proportion"
    c_prop_na = res_prop_na["candidates"].set_index("taxon_label")
    assert c_prop_na.loc["Candida albicans", "marker_status"] == "supported"
    assert c_prop_na.loc["Saccharomyces cerevisiae", "marker_status"] == "missing_marker_data"
    assert res_prop_na["by_sample"].set_index("candidate_class").loc["assembly_recovered", "n_in_scope_resolvable"] == 1


# ---------------------------------------------------------------------------
# Issue #18: Eukaryota-only lineage under ITS2 is indeterminate, not out-of-scope
# ---------------------------------------------------------------------------


def test_issue18_ancestor_only_lineages_indeterminate_not_out_of_assay_scope(tmp_path: Path):
    pm = _load_pm("pm_audit_18")

    feats = [
        {
            "feature_id": "t|1|S",
            "accession": "1",
            "label": "Eukaryote mystery alpha",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "Eukaryota",
        },
        {
            "feature_id": "t|2|S",
            "accession": "2",
            "label": "Opisthokont mystery beta",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "root;cellular organisms;Eukaryota;Opisthokonta",
        },
        {
            "feature_id": "t|3|S",
            "accession": "3",
            "label": "Cellular mystery gamma",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "root;cellular organisms",
        },
        {
            "feature_id": "t|4|S",
            "accession": "4",
            "label": "Homo sapiens",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "cellular organisms;Eukaryota;Opisthokonta;Metazoa;Chordata;Homo sapiens",
        },
        {
            "feature_id": "t|5|S",
            "accession": "5",
            "label": "Phytophthora infestans",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "cellular organisms;Eukaryota;Sar;Stramenopiles;Oomycota;Phytophthora infestans",
        },
        {
            "feature_id": "t|4932|S",
            "accession": "4932",
            "label": "Saccharomyces cerevisiae",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "cellular organisms;Eukaryota;Opisthokonta;Fungi;Ascomycota;Saccharomyces cerevisiae",
        },
        {
            "feature_id": "t|1423|S",
            "accession": "1423",
            "label": "Bacillus subtilis",
            "identity_class": "taxon",
            "source": "background",
            "rank": "S",
            "lineage": "cellular organisms;Bacteria;Bacillota;Bacillus subtilis",
        },
    ]
    base_dir = _write_um_taxa_dir(tmp_path / "base", feats, {"SG1": [0.0] * len(feats)})
    rec_dir = _write_um_taxa_dir(tmp_path / "rec", feats, {"SG1": [20.0] * len(feats)})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([
        {
            "domain": "human",
            "bioproject": "P18_ITS",
            "biosample": "B_ITS",
            "shotgun_run": "SG1",
            "marker_assay": "ITS2",
            "marker_run": "MK_ITS",
        },
        {
            "domain": "environment",
            "bioproject": "P18_16S",
            "biosample": "B_16S",
            "shotgun_run": "SG1",
            "marker_assay": "16S",
            "marker_run": "MK_16S",
        },
    ]).to_csv(pairs_p, sep="\t", index=False)

    mk_p = tmp_path / "mk.tsv"
    pd.DataFrame({
        "Taxon": [
            "k__Fungi;g__Saccharomyces;s__cerevisiae",
            "k__Bacteria;g__Bacillus;s__subtilis",
        ],
        "MK_ITS": [80, 0],
        "MK_16S": [0, 120],
    }).to_csv(mk_p, sep="\t", index=False)

    res = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir,
        marker_table=mk_p,
        marker_unit="count",
        outdir=tmp_path / "out_18",
    )
    cands = res["candidates"].set_index(["marker_assay", "taxon_label"])

    # Under ITS2: Eukaryota-only, Opisthokonta-only, and cellular-only are indeterminate -> unresolvable_at_rank
    assert cands.loc[("ITS2", "Eukaryote mystery alpha"), "kingdom"] == "Eukaryota_unresolved"
    assert cands.loc[("ITS2", "Eukaryote mystery alpha"), "marker_status"] == "unresolvable_at_rank"
    assert cands.loc[("ITS2", "Opisthokont mystery beta"), "kingdom"] == "Eukaryota_unresolved"
    assert cands.loc[("ITS2", "Opisthokont mystery beta"), "marker_status"] == "unresolvable_at_rank"
    assert cands.loc[("ITS2", "Cellular mystery gamma"), "kingdom"] == "cellular_unresolved"
    assert cands.loc[("ITS2", "Cellular mystery gamma"), "marker_status"] == "unresolvable_at_rank"

    # Under ITS2: specific non-fungal eukaryotic clades and Bacteria remain out_of_assay_scope
    assert cands.loc[("ITS2", "Homo sapiens"), "kingdom"] == "Eukaryota_nonfungal"
    assert cands.loc[("ITS2", "Homo sapiens"), "marker_status"] == "out_of_assay_scope"
    assert cands.loc[("ITS2", "Phytophthora infestans"), "kingdom"] == "Eukaryota_nonfungal"
    assert cands.loc[("ITS2", "Phytophthora infestans"), "marker_status"] == "out_of_assay_scope"
    assert cands.loc[("ITS2", "Bacillus subtilis"), "marker_status"] == "out_of_assay_scope"
    assert cands.loc[("ITS2", "Saccharomyces cerevisiae"), "marker_status"] == "supported"

    # Under 16S: cellular_unresolved is indeterminate -> unresolvable_at_rank, while Eukaryota_unresolved is non-prokaryotic -> out_of_assay_scope
    assert cands.loc[("16S", "Cellular mystery gamma"), "marker_status"] == "unresolvable_at_rank"
    assert cands.loc[("16S", "Eukaryote mystery alpha"), "marker_status"] == "out_of_assay_scope"
    assert cands.loc[("16S", "Bacillus subtilis"), "marker_status"] == "supported"

    bs = res["by_sample"].set_index(["marker_assay", "candidate_class"])
    assert bs.loc[("ITS2", "assembly_recovered"), "n_in_scope_resolvable"] == 1
    assert bs.loc[("ITS2", "assembly_recovered"), "n_unresolvable_at_rank"] == 3
    assert bs.loc[("ITS2", "assembly_recovered"), "n_out_of_assay_scope"] == 3


# ---------------------------------------------------------------------------
# Issue #19: Optional metadata must not clobber omitted pairs' QC or duplicate rows
# ---------------------------------------------------------------------------


def test_issue19_optional_metadata_preserves_existing_qc_and_rejects_duplicate_keys(tmp_path: Path):
    pm = _load_pm("pm_audit_19")

    feats = [{
        "feature_id": "t|1423|S",
        "accession": "1423",
        "label": "Bacillus subtilis",
        "identity_class": "taxon",
        "source": "background",
        "rank": "S",
        "lineage": "Bacteria;Bacillota;Bacillus subtilis",
    }]
    base_dir = _write_um_taxa_dir(tmp_path / "base", feats, {"SG1": [0.0], "SG2": [0.0]})
    rec_dir = _write_um_taxa_dir(tmp_path / "rec", feats, {"SG1": [10.0], "SG2": [12.0]})

    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame([
        {
            "domain": "environment",
            "bioproject": "P19",
            "biosample": "B1",
            "shotgun_run": "SG1",
            "marker_assay": "16S",
            "marker_run": "MK1",
            "qc_pass_both": "true",
        },
        {
            "domain": "environment",
            "bioproject": "P19",
            "biosample": "B2",
            "shotgun_run": "SG2",
            "marker_assay": "16S",
            "marker_run": "MK2",
            "qc_pass_both": "true",
        },
    ]).to_csv(pairs_p, sep="\t", index=False)

    mk_p = tmp_path / "mk.tsv"
    pd.DataFrame({
        "Taxon": ["k__Bacteria;g__Bacillus;s__subtilis"],
        "MK1": [30],
        "MK2": [40],
    }).to_csv(mk_p, sep="\t", index=False)

    # 1. Partial metadata containing only B1 must NOT overwrite B2's qc_pass_both="true" into "nan" (unassessed)
    meta_partial = tmp_path / "meta_partial.tsv"
    pd.DataFrame([
        {"biosample": "B1", "participant_id": "SUBJ1", "qc_pass_both": "true"},
    ]).to_csv(meta_partial, sep="\t", index=False)

    res_partial = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        sample_metadata=meta_partial,
        only_qc_pass=True,
        shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir,
        marker_table=mk_p,
        marker_unit="count",
        outdir=tmp_path / "out_partial",
    )
    assert res_partial["qc_counts"] == {"initial": 2, "passed": 2, "failed": 0, "unassessed": 0}
    assert sorted(res_partial["candidates"]["biosample"]) == ["B1", "B2"]
    b2_row = res_partial["candidates"].set_index("biosample").loc["B2"]
    assert str(b2_row["participant_or_plot"]) != "nan"

    # Also when metadata explicitly has NA/empty for B2's qc_pass_both, preserve B2's existing "true"
    meta_na = tmp_path / "meta_na.tsv"
    pd.DataFrame([
        {"biosample": "B1", "qc_pass_both": "true"},
        {"biosample": "B2", "qc_pass_both": "NA"},
    ]).to_csv(meta_na, sep="\t", index=False)
    res_na = pm.evaluate_paired_markers(
        pairs_tsv=pairs_p,
        sample_metadata=meta_na,
        only_qc_pass=True,
        shotgun_baseline=base_dir,
        shotgun_recovered=rec_dir,
        marker_table=mk_p,
        marker_unit="count",
        outdir=tmp_path / "out_meta_na",
    )
    assert res_na["qc_counts"] == {"initial": 2, "passed": 2, "failed": 0, "unassessed": 0}

    # 2. Duplicate join keys in optional metadata must raise ValueError (both with and without --only-qc-pass)
    meta_dup = tmp_path / "meta_dup.tsv"
    pd.DataFrame([
        {"biosample": "B1", "participant_id": "SUBJ1", "qc_pass_both": "true"},
        {"biosample": "B1", "participant_id": "SUBJ1_DUP", "qc_pass_both": "true"},
        {"biosample": "B2", "participant_id": "SUBJ2", "qc_pass_both": "true"},
    ]).to_csv(meta_dup, sep="\t", index=False)

    with pytest.raises(ValueError, match="duplicate"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            sample_metadata=meta_dup,
            only_qc_pass=True,
            shotgun_baseline=base_dir,
            shotgun_recovered=rec_dir,
            marker_table=mk_p,
            marker_unit="count",
            outdir=tmp_path / "out_dup_qc",
        )

    with pytest.raises(ValueError, match="duplicate"):
        pm.evaluate_paired_markers(
            pairs_tsv=pairs_p,
            sample_metadata=meta_dup,
            only_qc_pass=False,
            shotgun_baseline=base_dir,
            shotgun_recovered=rec_dir,
            marker_table=mk_p,
            marker_unit="count",
            outdir=tmp_path / "out_dup_noqc",
        )
