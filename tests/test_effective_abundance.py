"""TDD suite for effective observable length reparameterization (`effective_abundance`)."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import effective_abundance, manifest


def _seal_table(
    folder: Path,
    counts: pd.DataFrame,
    features: pd.DataFrame,
    *,
    step: str = "taxa-table --merge-panel",
    seal_name: str = manifest.NAME,
    collapsed: pd.DataFrame | None = None,
    imputations: list[pd.DataFrame] | None = None,
) -> Path:
    """Create a sealed count table folder matching `taxa-table`, `merged`, or `panel-quant`."""
    manifest.begin(folder, step, name=seal_name)
    counts_out = counts.copy()
    counts_out.index.name = "feature_id"
    counts_out.to_csv(folder / "counts.tsv", sep="\t")
    features.to_csv(folder / "features.tsv", sep="\t", index=False)
    artifacts = ["counts.tsv", "features.tsv"]
    if collapsed is not None:
        collapsed.to_csv(folder / "collapsed.tsv", sep="\t", index=False)
        artifacts.append("collapsed.tsv")
    draws = imputations or []
    if draws:
        (folder / "imputations").mkdir(parents=True, exist_ok=True)
        for m, draw in enumerate(draws, 1):
            rel = f"imputations/counts_{m:03d}.tsv"
            d_out = draw.copy()
            d_out.index.name = "feature_id"
            d_out.to_csv(folder / rel, sep="\t")
            artifacts.append(rel)
    manifest.seal(
        folder,
        artifacts,
        {"step": step, "imputations": len(draws)},
        name=seal_name,
    )
    return folder


def test_add_arguments_cli_contract() -> None:
    ap = argparse.ArgumentParser()
    effective_abundance.add_arguments(ap)
    args = ap.parse_args(["--table", "tbl_dir", "-o", "out_dir"])
    assert args.table == "tbl_dir"
    assert args.outdir == "out_dir"
    assert args.size_table is None
    assert args.seqid2taxid is None
    assert args.nodes is None
    assert args.taxid_agg == "mean"
    assert args.panel is None
    assert args.fragment_length == 250.0
    assert args.allow_fallback_median is False


def test_one_to_one_cellular_abundance_recovery_and_effective_length_formula(tmp_path: Path) -> None:
    """4 Mbp genome with 4,000 reads vs 400 kbp assembled novel feature with 400 reads -> 1:1 cellular abundance."""
    table_dir = tmp_path / "merged_table"
    counts = pd.DataFrame(
        {"S1": [4000, 400]},
        index=["ncbi|562|S", "denovo|cluster_0001|unmatched"],
    )
    features = pd.DataFrame([
        {
            "feature_id": "ncbi|562|S",
            "label": "Genome A",
            "namespace": "ncbi",
            "accession": "562",
            "identity_class": "taxon",
            "total_length": "",
        },
        {
            "feature_id": "denovo|cluster_0001|unmatched",
            "label": "Novel Feature B",
            "namespace": "denovo",
            "accession": "cluster_0001",
            "identity_class": "unmatched",
            "total_length": 400_000,
        },
    ])
    _seal_table(table_dir, counts, features)

    size_tsv = tmp_path / "sizes.tsv"
    size_tsv.write_text("562\t4000000\n")

    # 1) fragment_length = 0.0 -> exact 0.5 / 0.5
    out_zero = tmp_path / "out_frag0"
    ret = effective_abundance.run_effective_abundance(
        table_dir,
        out_zero,
        size_table=size_tsv,
        fragment_length=0.0,
    )
    assert ret == out_zero / "effective_abundance.tsv"
    manifest.verify(out_zero, required=("effective_lengths.tsv", "rpk_matrix.tsv", "effective_abundance.tsv"))

    elen0 = pd.read_csv(out_zero / "effective_lengths.tsv", sep="\t")
    assert list(elen0.columns) == [
        "feature_id",
        "label",
        "identity_class",
        "length_source",
        "reference_length_bp",
        "panel_assembled_bp",
        "raw_length_bp",
        "fragment_length_bp",
        "effective_length_bp",
    ]
    assert list(elen0["length_source"]) == ["reference_size_table", "panel_feature"]
    assert list(elen0["raw_length_bp"]) == [4_000_000.0, 400_000.0]
    assert list(elen0["effective_length_bp"]) == [4_000_000.0, 400_000.0]

    rpk0 = pd.read_csv(out_zero / "rpk_matrix.tsv", sep="\t").set_index("feature_id")
    assert rpk0.loc["ncbi|562|S", "S1"] == pytest.approx(1.0, abs=1e-12)
    assert rpk0.loc["denovo|cluster_0001|unmatched", "S1"] == pytest.approx(1.0, abs=1e-12)

    ab0 = pd.read_csv(out_zero / "effective_abundance.tsv", sep="\t").set_index("feature_id")
    assert ab0.loc["ncbi|562|S", "S1"] == 0.5
    assert ab0.loc["denovo|cluster_0001|unmatched", "S1"] == 0.5
    assert ab0["S1"].sum() == 1.0

    # 2) default fragment_length = 250.0 -> exact max(L - 250 + 1, 1) formula (~0.5 / 0.5)
    out_250 = tmp_path / "out_frag250"
    effective_abundance.run_effective_abundance(
        table_dir,
        out_250,
        size_table=size_tsv,
    )
    elen250 = pd.read_csv(out_250 / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert elen250.loc["ncbi|562|S", "fragment_length_bp"] == 250.0
    assert elen250.loc["ncbi|562|S", "effective_length_bp"] == 3_999_751.0
    assert elen250.loc["denovo|cluster_0001|unmatched", "effective_length_bp"] == 399_751.0

    rate_a = 4000.0 / 3_999_751.0
    rate_b = 400.0 / 399_751.0
    expected_a = rate_a / (rate_a + rate_b)
    expected_b = rate_b / (rate_a + rate_b)

    ab250 = pd.read_csv(out_250 / "effective_abundance.tsv", sep="\t").set_index("feature_id")
    assert ab250.loc["ncbi|562|S", "S1"] == pytest.approx(expected_a, rel=1e-12)
    assert ab250.loc["denovo|cluster_0001|unmatched", "S1"] == pytest.approx(expected_b, rel=1e-12)
    assert ab250.loc["ncbi|562|S", "S1"] == pytest.approx(0.5, abs=2e-4)
    assert ab250.loc["denovo|cluster_0001|unmatched", "S1"] == pytest.approx(0.5, abs=2e-4)
    assert ab250["S1"].sum() == pytest.approx(1.0, abs=1e-12)


def test_short_feature_clamped_to_one_bp_and_negative_fragment_length_refused(tmp_path: Path) -> None:
    """Features shorter than fragment_length clamp effective_length_bp to 1.0; negative fragment_length fails."""
    qdir = tmp_path / "panel_quant"
    counts = pd.DataFrame({"S1": [10, 10]}, index=["v|short|unmatched", "v|long|unmatched"])
    features = pd.DataFrame([
        {
            "feature_id": "v|short|unmatched",
            "label": "Short viroid-like contig",
            "namespace": "v",
            "accession": "short",
            "identity_class": "unmatched",
            "total_length": 180,
        },
        {
            "feature_id": "v|long|unmatched",
            "label": "Long contig",
            "namespace": "v",
            "accession": "long",
            "identity_class": "unmatched",
            "total_length": 1249,
        },
    ])
    _seal_table(qdir, counts, features, step="panel-quant", seal_name="provenance.json")

    with pytest.raises(ValueError, match="fragment-length"):
        effective_abundance.run_effective_abundance(qdir, tmp_path / "bad_frag", fragment_length=-1.0)

    outdir = tmp_path / "out_short"
    effective_abundance.run_effective_abundance(qdir, outdir, fragment_length=250.0)
    elen = pd.read_csv(outdir / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert elen.loc["v|short|unmatched", "effective_length_bp"] == 1.0
    assert elen.loc["v|long|unmatched", "effective_length_bp"] == 1000.0


def _write_nodes_dmp(path: Path, edges: list[tuple[str, str, str]]) -> Path:
    """Write minimal NCBI `nodes.dmp` lines (`tax_id | parent_tax_id | rank |`)."""
    lines = [f"{tid}\t|\t{parent}\t|\t{rank}\t|\n" for tid, parent, rank in edges]
    path.write_text("".join(lines))
    return path


def test_genus_rollup_via_nodes_and_seqid2taxid_and_taxid_agg(tmp_path: Path) -> None:
    """Genus-rank taxa roll up leaf species sizes via --nodes, summing multi-contig sequences per species via --seqid2taxid."""
    nodes = _write_nodes_dmp(
        tmp_path / "nodes.dmp",
        [
            ("1", "1", "no rank"),
            ("2", "1", "superkingdom"),
            ("100", "2", "genus"),       # Genus G1: has 3 leaf species (101, 102, 103)
            ("101", "100", "species"),   # Species 101: 2 chromosomes (1.5M + 0.5M = 2.0M)
            ("102", "100", "species"),   # Species 102: 1 chromosome (3.0M)
            ("103", "100", "species"),   # Species 103: 1 chromosome + plasmid (6.8M + 0.2M = 7.0M)
            ("200", "2", "genus"),       # Genus G2: directly present in size table (5.0M) AND has species 201 (1.0M)
            ("201", "200", "species"),
        ],
    )
    seq2tax = tmp_path / "seqid2taxid.tsv"
    seq2tax.write_text(
        "# sequence to taxid map\n"
        "seqid\ttaxid\n"
        "GCF_000101.1|chr101_a\t101\n"
        "GCF_000101.1|chr101_b\t101\n"
        "chr102\t102\n"
        "GCF_000103.1|chr103_main\t103\n"
        "GCF_000103.1|plasmid103\t103\n"
        "direct_g2\t200\n"
        "sp201_chr\t201\n"
    )
    size_tsv = tmp_path / "seq_sizes.tsv"
    size_tsv.write_text(
        "# comment line ignored\n"
        "seqid\tlength\n"
        "GCF_000101.1|chr101_a\t1500000\n"
        "GCF_000101.1|chr101_b\t500000\n"
        "chr102\t3000000\n"
        "GCF_000103.1|chr103_main\t6800000\n"
        "GCF_000103.1|plasmid103\t200000\n"
        "direct_g2\t5000000\n"
        "sp201_chr\t1000000\n"
    )

    tdir = tmp_path / "taxa_G_em"
    counts = pd.DataFrame({"S1": [400, 500]}, index=["cfr|100|G", "cfr|200|G"])
    features = pd.DataFrame([
        {
            "feature_id": "cfr|100|G",
            "label": "Genus_100",
            "namespace": "cfr",
            "accession": "100",
            "identity_class": "taxon",
            "rank": "G",
        },
        {
            "feature_id": "cfr|200|G",
            "label": "Genus_200",
            "namespace": "cfr",
            "accession": "200",
            "identity_class": "taxon",
            "rank": "G",
        },
    ])
    _seal_table(tdir, counts, features, step="taxa-table")

    # Default taxid_agg="mean": Genus 100 -> mean([2.0M, 3.0M, 7.0M]) = 4.0M; Genus 200 -> direct match 5.0M
    out_mean = tmp_path / "out_g_mean"
    effective_abundance.run_effective_abundance(
        tdir,
        out_mean,
        size_table=size_tsv,
        seqid2taxid=seq2tax,
        nodes=nodes,
        taxid_agg="mean",
        fragment_length=0.0,
    )
    el_mean = pd.read_csv(out_mean / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_mean.loc["cfr|100|G", "raw_length_bp"] == pytest.approx(4_000_000.0)
    assert el_mean.loc["cfr|200|G", "raw_length_bp"] == pytest.approx(5_000_000.0)
    assert list(el_mean["length_source"]) == ["reference_size_table", "reference_size_table"]
    ab_mean = pd.read_csv(out_mean / "effective_abundance.tsv", sep="\t").set_index("feature_id")
    # 400 / 4e6 = 1e-4; 500 / 5e6 = 1e-4 -> exact 0.5 / 0.5!
    assert ab_mean.loc["cfr|100|G", "S1"] == pytest.approx(0.5, abs=1e-12)
    assert ab_mean.loc["cfr|200|G", "S1"] == pytest.approx(0.5, abs=1e-12)

    # taxid_agg="median": Genus 100 -> median([2.0M, 3.0M, 7.0M]) = 3.0M
    out_med = tmp_path / "out_g_median"
    effective_abundance.run_effective_abundance(
        tdir,
        out_med,
        size_table=size_tsv,
        seqid2taxid=seq2tax,
        nodes=nodes,
        taxid_agg="median",
        fragment_length=0.0,
    )
    el_med = pd.read_csv(out_med / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_med.loc["cfr|100|G", "raw_length_bp"] == pytest.approx(3_000_000.0)


def test_duplicate_taxid_aggregation_and_fallback_median(tmp_path: Path) -> None:
    """Duplicate taxID entries in --size-table respect --taxid-agg; unresolved taxa error unless --allow-fallback-median."""
    tdir = tmp_path / "taxa_S"
    counts = pd.DataFrame(
        {"S1": [200, 600, 400]},
        index=["cfr|10|S", "cfr|20|S", "cfr|99|S"],
    )
    features = pd.DataFrame([
        {"feature_id": "cfr|10|S", "label": "Sp10", "namespace": "cfr", "accession": "10", "identity_class": "taxon"},
        {"feature_id": "cfr|20|S", "label": "Sp20", "namespace": "cfr", "accession": "20", "identity_class": "taxon"},
        {"feature_id": "cfr|99|S", "label": "Sp99_missing", "namespace": "cfr", "accession": "99", "identity_class": "taxon"},
    ])
    _seal_table(tdir, counts, features, step="taxa-table")

    # Taxon 10 has three assembly genome sizes: 1M, 2M, 6M -> mean=3M, median=2M, max=6M, sum=9M
    # Taxon 20 has single exact genome size: 6M
    # Taxon 99 is absent from size_table
    size_tsv = tmp_path / "dup_taxid_sizes.tsv"
    size_tsv.write_text(
        "taxid\tlength\n"
        "10\t1000000\n"
        "10\t2000000\n"
        "10\t6000000\n"
        "20\t6000000\n"
    )

    # Without --allow-fallback-median -> raises ValueError naming cfr|99|S and suggesting flags
    with pytest.raises(ValueError) as excinfo:
        effective_abundance.run_effective_abundance(tdir, tmp_path / "out_fail", size_table=size_tsv)
    msg = str(excinfo.value)
    assert "cfr|99|S" in msg
    assert "--nodes" in msg
    assert "--panel" in msg
    assert "--allow-fallback-median" in msg
    assert not (tmp_path / "out_fail").exists()

    # With --allow-fallback-median and taxid_agg="median":
    # Sp10 -> 2M, Sp20 -> 6M -> resolved median = 4M for Sp99!
    out_fb = tmp_path / "out_fb"
    effective_abundance.run_effective_abundance(
        tdir,
        out_fb,
        size_table=size_tsv,
        taxid_agg="median",
        fragment_length=0.0,
        allow_fallback_median=True,
    )
    el = pd.read_csv(out_fb / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el.loc["cfr|10|S", "raw_length_bp"] == 2_000_000.0
    assert el.loc["cfr|20|S", "raw_length_bp"] == 6_000_000.0
    assert el.loc["cfr|99|S", "raw_length_bp"] == 4_000_000.0
    assert el.loc["cfr|99|S", "length_source"] == "fallback_median"
    assert el.loc["cfr|99|S", "reference_length_bp"] == 0.0
    assert el.loc["cfr|99|S", "panel_assembled_bp"] == 0.0

    # All three have 200/2M == 600/6M == 400/4M == 1e-4 -> 1/3 each!
    ab = pd.read_csv(out_fb / "effective_abundance.tsv", sep="\t").set_index("feature_id")
    for fid in ("cfr|10|S", "cfr|20|S", "cfr|99|S"):
        assert ab.loc[fid, "S1"] == pytest.approx(1.0 / 3.0, rel=1e-12)
    assert ab["S1"].sum() == pytest.approx(1.0, abs=1e-12)


def _seal_panel(folder: Path, panel_features: pd.DataFrame) -> Path:
    """Create a sealed `--panel` folder with `provenance.json`."""
    manifest.begin(folder, "panel-build", name="provenance.json")
    panel_features.to_csv(folder / "features.tsv", sep="\t", index=False)
    (folder / "panel.fa").write_text(">dummy\nACGT\n")
    manifest.seal(folder, ["features.tsv", "panel.fa"], {"panel_id": "test_panel"}, name="provenance.json")
    return folder


def test_merged_panel_collapse_without_double_counting_same_and_ref(tmp_path: Path) -> None:
    """Merged taxa-table + --panel resolves collapsed_ref_and_panel and collapsed_panel_only without double-counting."""
    panel_dir = _seal_panel(
        tmp_path / "panel",
        pd.DataFrame([
            # Taxon 500 (ref_bp = 10,000): ONLY a `same` panel feature collapsed (total_length=16,000 with ref+contig!)
            # Must NOT double-count 10,000 + 6,000 = 16,000 -> raw_length_bp == 10,000, length_source == reference_size_table
            {
                "feature_id": "v|NC_500|same",
                "label": "Virus 500",
                "namespace": "v",
                "accession": "NC_500",
                "identity_class": "same",
                "total_length": 16_000,
                "reference_included": True,
            },
            # Taxon 600 (ref_bp = 10,000): `same` (8,000 bp) + `like` (4,000 bp) + `reference` (10,000 bp) collapsed!
            # Only `like` (4,000 bp) counts toward panel_bp -> max(10,000, 4,000) = 10,000, collapsed_ref_and_panel
            {
                "feature_id": "v|NC_600|same",
                "label": "Virus 600",
                "namespace": "v",
                "accession": "NC_600",
                "identity_class": "same",
                "total_length": 8_000,
                "reference_included": False,
            },
            {
                "feature_id": "v|NC_600|like",
                "label": "Virus 600-like",
                "namespace": "v",
                "accession": "NC_600",
                "identity_class": "like",
                "total_length": 4_000,
                "reference_included": False,
            },
            {
                "feature_id": "v|NC_600|reference",
                "label": "Virus 600 (reference)",
                "namespace": "v",
                "accession": "NC_600",
                "identity_class": "reference",
                "total_length": 10_000,
                "reference_included": True,
            },
            # Taxon 700 (ref_bp = 8,000): two divergent `like`/`protein_like` bins totaling 15,000 bp collapsed
            # -> max(8,000, 15,000) = 15,000, collapsed_ref_and_panel
            {
                "feature_id": "v|NC_700|like",
                "label": "Virus 700-like",
                "namespace": "v",
                "accession": "NC_700",
                "identity_class": "like",
                "total_length": 9_000,
                "reference_included": False,
            },
            {
                "feature_id": "vp|org_700|protein_like",
                "label": "Virus 700-like (protein only)",
                "namespace": "vp",
                "accession": "org_700",
                "identity_class": "protein_like",
                "total_length": 6_000,
                "reference_included": False,
            },
            # Taxon 800 (NOT in size_table!): taxon row created solely from collapsed novel `like` feature (12,000 bp)
            # -> raw_length_bp = 12,000, collapsed_panel_only
            {
                "feature_id": "v|NC_800|like",
                "label": "Novel Virus 800-like",
                "namespace": "v",
                "accession": "NC_800",
                "identity_class": "like",
                "total_length": 12_000,
                "reference_included": False,
            },
            # Uncollapsed panel feature kept directly in merged/features.tsv
            {
                "feature_id": "denovo|cluster_0009|unmatched",
                "label": "Unmatched 9",
                "namespace": "denovo",
                "accession": "cluster_0009",
                "identity_class": "unmatched",
                "total_length": 5_000,
                "reference_included": False,
            },
        ]),
    )

    merged_dir = tmp_path / "merged"
    counts = pd.DataFrame(
        {"S1": [100, 100, 150, 120, 50]},
        index=["denovo|cluster_0009|unmatched", "cfr|500|S", "cfr|600|S", "cfr|700|S", "cfr|800|S"],
    )
    features = pd.DataFrame([
        {
            "feature_id": "denovo|cluster_0009|unmatched",
            "label": "Unmatched 9",
            "namespace": "denovo",
            "accession": "cluster_0009",
            "identity_class": "unmatched",
            "total_length": 5_000,
            "collapsed_panel_features": "",
        },
        {
            "feature_id": "cfr|500|S",
            "label": "Virus 500 sp",
            "namespace": "cfr",
            "accession": "500",
            "identity_class": "taxon",
            "total_length": "",
            "collapsed_panel_features": "v|NC_500|same",
        },
        {
            "feature_id": "cfr|600|S",
            "label": "Virus 600 sp",
            "namespace": "cfr",
            "accession": "600",
            "identity_class": "taxon",
            "total_length": "",
            "collapsed_panel_features": "v|NC_600|like;v|NC_600|reference;v|NC_600|same",
        },
        {
            "feature_id": "cfr|700|S",
            "label": "Virus 700 sp",
            "namespace": "cfr",
            "accession": "700",
            "identity_class": "taxon",
            "total_length": "",
            "collapsed_panel_features": "v|NC_700|like;vp|org_700|protein_like",
        },
        {
            "feature_id": "cfr|800|S",
            "label": "Novel Virus 800 sp",
            "namespace": "cfr",
            "accession": "800",
            "identity_class": "taxon",
            "total_length": "",
            "collapsed_panel_features": "v|NC_800|like",
        },
    ])
    collapsed = pd.DataFrame([
        {"feature_id": "denovo|cluster_0009|unmatched", "taxid": "", "rank_taxid": "", "into": "", "status": "no_taxid"},
        {"feature_id": "v|NC_500|same", "taxid": "500", "rank_taxid": "500", "into": "cfr|500|S", "status": "collapsed"},
        {"feature_id": "v|NC_600|same", "taxid": "600", "rank_taxid": "600", "into": "cfr|600|S", "status": "collapsed"},
        {"feature_id": "v|NC_600|like", "taxid": "600", "rank_taxid": "600", "into": "cfr|600|S", "status": "collapsed"},
        {"feature_id": "v|NC_600|reference", "taxid": "600", "rank_taxid": "600", "into": "cfr|600|S", "status": "collapsed"},
        {"feature_id": "v|NC_700|like", "taxid": "700", "rank_taxid": "700", "into": "cfr|700|S", "status": "collapsed"},
        {"feature_id": "vp|org_700|protein_like", "taxid": "700", "rank_taxid": "700", "into": "cfr|700|S", "status": "collapsed"},
        {"feature_id": "v|NC_800|like", "taxid": "800", "rank_taxid": "800", "into": "cfr|800|S", "status": "collapsed"},
    ])
    _seal_table(merged_dir, counts, features, collapsed=collapsed)

    size_tsv = tmp_path / "sizes.tsv"
    size_tsv.write_text(
        "500\t10000\n"
        "600\t10000\n"
        "700\t8000\n"
    )

    outdir = tmp_path / "out_merged"
    effective_abundance.run_effective_abundance(
        merged_dir,
        outdir,
        size_table=size_tsv,
        panel=panel_dir,
        fragment_length=0.0,
    )
    el = pd.read_csv(outdir / "effective_lengths.tsv", sep="\t").set_index("feature_id")

    # Uncollapsed panel feature
    assert el.loc["denovo|cluster_0009|unmatched", "length_source"] == "panel_feature"
    assert el.loc["denovo|cluster_0009|unmatched", "raw_length_bp"] == 5_000.0

    # Taxon 500: collapsed `same` ignored when ref_bp present -> no double-counting!
    assert el.loc["cfr|500|S", "length_source"] == "reference_size_table"
    assert el.loc["cfr|500|S", "reference_length_bp"] == 10_000.0
    assert el.loc["cfr|500|S", "panel_assembled_bp"] == 0.0
    assert el.loc["cfr|500|S", "raw_length_bp"] == 10_000.0

    # Taxon 600: collapsed `same` + `reference` ignored, `like` (4,000) < ref_bp (10,000) -> max = 10,000
    assert el.loc["cfr|600|S", "length_source"] == "collapsed_ref_and_panel"
    assert el.loc["cfr|600|S", "reference_length_bp"] == 10_000.0
    assert el.loc["cfr|600|S", "panel_assembled_bp"] == 4_000.0
    assert el.loc["cfr|600|S", "raw_length_bp"] == 10_000.0

    # Taxon 700: `like` + `protein_like` = 15,000 > ref_bp (8,000) -> max = 15,000
    assert el.loc["cfr|700|S", "length_source"] == "collapsed_ref_and_panel"
    assert el.loc["cfr|700|S", "reference_length_bp"] == 8_000.0
    assert el.loc["cfr|700|S", "panel_assembled_bp"] == 15_000.0
    assert el.loc["cfr|700|S", "raw_length_bp"] == 15_000.0

    # Taxon 800: absent from size_table, resolved from collapsed novel panel feature -> 12,000
    assert el.loc["cfr|800|S", "length_source"] == "collapsed_panel_only"
    assert el.loc["cfr|800|S", "reference_length_bp"] == 0.0
    assert el.loc["cfr|800|S", "panel_assembled_bp"] == 12_000.0
    assert el.loc["cfr|800|S", "raw_length_bp"] == 12_000.0

    # Tampering with panel/features.tsv must fail provenance verification
    (panel_dir / "features.tsv").write_text((panel_dir / "features.tsv").read_text() + "\n")
    with pytest.raises(manifest.ManifestError):
        effective_abundance.run_effective_abundance(
            merged_dir,
            tmp_path / "out_tampered_panel",
            size_table=size_tsv,
            panel=panel_dir,
        )


def _tree_sha256(folder: Path) -> dict[str, str]:
    return {
        str(p.relative_to(folder)): manifest.sha256(p)
        for p in sorted(folder.rglob("*"))
        if p.is_file()
    }


def test_imputation_uncertainty_zero_sample_safety_non_modification_and_stale_removal(tmp_path: Path) -> None:
    """Propagates M sealed imputations, handles all-zero samples without NaN, preserves input SHA-256s, and removes stale uncertainty file on rerun without imputations."""
    # Feature A: 2,000,000 bp; Feature B: 1,000,000 bp (fragment_length=0 -> eff lengths 2M and 1M)
    # Sample S_pos has non-zero counts + 4 imputation draws; Sample S_zero has all zeros in point and all draws!
    fids = ["cfr|1|S", "denovo|c1|unmatched"]
    features = pd.DataFrame([
        {"feature_id": "cfr|1|S", "label": "Bact1", "namespace": "cfr", "accession": "1", "identity_class": "taxon", "total_length": ""},
        {"feature_id": "denovo|c1|unmatched", "label": "Novel1", "namespace": "denovo", "accession": "c1", "identity_class": "unmatched", "total_length": 1_000_000},
    ])
    # Point counts: S_pos = [200, 100] -> rates [1e-4, 1e-4] -> point pi = [0.5, 0.5]; S_zero = [0, 0] -> [0.0, 0.0]
    counts = pd.DataFrame({"S_pos": [200.0, 100.0], "S_zero": [0.0, 0.0]}, index=fids)

    # 4 integer imputation draws:
    # Draw 1: S_pos=[200, 0]   -> rates [1e-4, 0]    -> pi_A = 1.0,  pi_B = 0.0
    # Draw 2: S_pos=[200, 100] -> rates [1e-4, 1e-4] -> pi_A = 0.5,  pi_B = 0.5
    # Draw 3: S_pos=[200, 300] -> rates [1e-4, 3e-4] -> pi_A = 0.25, pi_B = 0.75
    # Draw 4: S_pos=[0,   100] -> rates [0,    1e-4] -> pi_A = 0.0,  pi_B = 1.0
    draws = [
        pd.DataFrame({"S_pos": [200, 0], "S_zero": [0, 0]}, index=fids),
        pd.DataFrame({"S_pos": [200, 100], "S_zero": [0, 0]}, index=fids),
        pd.DataFrame({"S_pos": [200, 300], "S_zero": [0, 0]}, index=fids),
        pd.DataFrame({"S_pos": [0, 100], "S_zero": [0, 0]}, index=fids),
    ]
    imp_table = _seal_table(tmp_path / "table_with_imp", counts, features, imputations=draws)
    size_tsv = tmp_path / "sizes.tsv"
    size_tsv.write_text("1\t2000000\n")

    before_hashes = _tree_sha256(imp_table)
    before_size_sha = manifest.sha256(size_tsv)

    outdir = tmp_path / "eff_out"
    effective_abundance.run_effective_abundance(
        imp_table,
        outdir,
        size_table=size_tsv,
        fragment_length=0.0,
    )

    # Strict non-modification of input table folder and size table
    assert _tree_sha256(imp_table) == before_hashes
    assert manifest.sha256(size_tsv) == before_size_sha

    # Verify sealed MANIFEST.json covers all 4 output tables
    rec = manifest.verify(
        outdir,
        required=(
            "effective_lengths.tsv",
            "rpk_matrix.tsv",
            "effective_abundance.tsv",
            "effective_abundance_uncertainty.tsv",
        ),
    )
    assert rec["imputations"] == 4

    # Check zero-sample safety in rpk_matrix.tsv and effective_abundance.tsv
    rpk = pd.read_csv(outdir / "rpk_matrix.tsv", sep="\t").set_index("feature_id")
    ab = pd.read_csv(outdir / "effective_abundance.tsv", sep="\t").set_index("feature_id")
    assert not rpk.isna().to_numpy().any()
    assert not ab.isna().to_numpy().any()
    assert ab["S_pos"].sum() == pytest.approx(1.0, abs=1e-12)
    assert (rpk["S_zero"] == 0.0).all()
    assert (ab["S_zero"] == 0.0).all()

    # Check effective_abundance_uncertainty.tsv columns & exact statistics against known literals
    unc = pd.read_csv(outdir / "effective_abundance_uncertainty.tsv", sep="\t")
    assert list(unc.columns) == [
        "feature_id",
        "sample",
        "point_effective_abundance",
        "imp_mean",
        "imp_sd",
        "imp_q025",
        "imp_q975",
        "n_imputations",
    ]
    assert not unc.isna().to_numpy().any()
    assert (unc["n_imputations"] == 4).all()

    pi_a_draws = np.array([1.0, 0.5, 0.25, 0.0])
    row_a_pos = unc[(unc["feature_id"] == "cfr|1|S") & (unc["sample"] == "S_pos")].iloc[0]
    assert row_a_pos["point_effective_abundance"] == pytest.approx(0.5, abs=1e-12)
    assert row_a_pos["imp_mean"] == pytest.approx(0.4375, abs=1e-12)
    assert row_a_pos["imp_sd"] == pytest.approx(float(np.std(pi_a_draws, ddof=1)), rel=1e-12)
    assert row_a_pos["imp_q025"] == pytest.approx(float(np.quantile(pi_a_draws, 0.025)), rel=1e-12)
    assert row_a_pos["imp_q975"] == pytest.approx(float(np.quantile(pi_a_draws, 0.975)), rel=1e-12)

    zero_rows = unc[unc["sample"] == "S_zero"]
    assert len(zero_rows) == 2
    for col in ("point_effective_abundance", "imp_mean", "imp_sd", "imp_q025", "imp_q975"):
        assert (zero_rows[col] == 0.0).all()

    # Place an unrelated user file in outdir; rerun on a table WITHOUT imputations ->
    # effective_abundance_uncertainty.tsv must be removed as stale, user file untouched, new MANIFEST valid!
    user_note = outdir / "README_user.txt"
    user_note.write_text("keep me\n")
    no_imp_table = _seal_table(tmp_path / "table_no_imp", counts, features)
    effective_abundance.run_effective_abundance(
        no_imp_table,
        outdir,
        size_table=size_tsv,
        fragment_length=0.0,
    )
    assert not (outdir / "effective_abundance_uncertainty.tsv").exists()
    assert user_note.read_text() == "keep me\n"
    rec2 = manifest.verify(
        outdir,
        required=("effective_lengths.tsv", "rpk_matrix.tsv", "effective_abundance.tsv"),
    )
    assert "effective_abundance_uncertainty.tsv" not in rec2["artifacts"]
    assert rec2["imputations"] == 0


def test_overlap_and_unsealed_input_refusals(tmp_path: Path) -> None:
    """Refuses overlapping outdir/input paths, tampered/unsealed --table, tampered imputations, and unsealed generated --size-table."""
    fids = ["denovo|c1|unmatched"]
    counts = pd.DataFrame({"S1": [50]}, index=fids)
    features = pd.DataFrame([
        {"feature_id": "denovo|c1|unmatched", "label": "Novel1", "namespace": "denovo", "accession": "c1", "identity_class": "unmatched", "total_length": 2000},
    ])
    qdir = _seal_table(
        tmp_path / "quant",
        counts,
        features,
        step="panel-quant",
        seal_name="provenance.json",
        imputations=[pd.DataFrame({"S1": [50]}, index=fids)],
    )
    before = _tree_sha256(qdir)

    # 1) outdir == table_dir refused without touching table_dir
    with pytest.raises(ValueError, match="output folder"):
        effective_abundance.run_effective_abundance(qdir, qdir)
    assert _tree_sha256(qdir) == before

    # 2) outdir nested inside table_dir refused
    with pytest.raises(ValueError):
        effective_abundance.run_effective_abundance(qdir, qdir / "sub_out")
    assert _tree_sha256(qdir) == before

    # 3) hardlink overlap between planned output file and an input file refused
    size_tsv = tmp_path / "sizes.tsv"
    size_tsv.write_text("1\t5000\n")
    bad_out = tmp_path / "bad_out"
    bad_out.mkdir()
    import os
    os.link(size_tsv, bad_out / "effective_lengths.tsv")
    with pytest.raises(ValueError):
        effective_abundance.run_effective_abundance(qdir, bad_out, size_table=size_tsv)

    # 4) --size-table inside an unsealed generated folder refused by manifest.verify_consumed
    unfinished_gen = tmp_path / "unfinished_producer"
    manifest.begin(unfinished_gen, "some-step")
    gen_sizes = unfinished_gen / "sizes.tsv"
    gen_sizes.write_text("1\t5000\n")
    with pytest.raises(manifest.ManifestError):
        effective_abundance.run_effective_abundance(qdir, tmp_path / "out_unsealed_size", size_table=gen_sizes)

    # 5) tampered imputation draw inside --table refused by manifest verification
    (qdir / "imputations" / "counts_001.tsv").write_text("feature_id\tS1\ndenovo|c1|unmatched\t999\n")
    with pytest.raises(manifest.ManifestError):
        effective_abundance.run_effective_abundance(qdir, tmp_path / "out_tampered_imp")

    # 6) unsealed --table folder refused
    unsealed = tmp_path / "unsealed_table"
    unsealed.mkdir()
    counts.to_csv(unsealed / "counts.tsv", sep="\t")
    features.to_csv(unsealed / "features.tsv", sep="\t", index=False)
    with pytest.raises(manifest.ManifestError):
        effective_abundance.run_effective_abundance(unsealed, tmp_path / "out_unsealed_tbl")


def test_cli_main_dispatch_and_corrupt_first_row_size_table_rejected(tmp_path: Path) -> None:
    """`main(args)` executes end-to-end from parsed CLI args, and a corrupt non-header line 1 in --size-table is rejected."""
    tdir = _seal_table(
        tmp_path / "taxa_tbl",
        pd.DataFrame({"S1": [100]}, index=["cfr|42|S"]),
        pd.DataFrame([{"feature_id": "cfr|42|S", "label": "Sp42", "namespace": "cfr", "accession": "42", "identity_class": "taxon"}]),
        step="taxa-table",
    )

    bad_sizes = tmp_path / "bad_sizes.tsv"
    bad_sizes.write_text("NC_001\tcorrupt_value\n42\t100000\n")
    with pytest.raises(ValueError, match="invalid length"):
        effective_abundance.run_effective_abundance(tdir, tmp_path / "out_bad", size_table=bad_sizes)

    good_sizes = tmp_path / "good_sizes.tsv"
    good_sizes.write_text("accession\tlength\n42\t100249\n")
    outdir = tmp_path / "out_cli"
    ap = argparse.ArgumentParser()
    effective_abundance.add_arguments(ap)
    ns = ap.parse_args(["--table", str(tdir), "--size-table", str(good_sizes), "-o", str(outdir)])
    assert effective_abundance.main(ns) == 0
    el = pd.read_csv(outdir / "effective_lengths.tsv", sep="\t")
    assert el.loc[0, "effective_length_bp"] == 100_000.0

    # Top-level CLI `unclassified-meta effective-abundance` + preflight overlap refusal
    from unclassified_meta import cli
    assert cli.main([
        "effective-abundance", "--table", str(tdir), "--size-table", str(good_sizes),
        "--fragment-length", "250", "-o", str(tmp_path / "out_top_cli"),
    ]) == 0
    manifest.verify(
        tmp_path / "out_top_cli",
        required=("effective_lengths.tsv", "rpk_matrix.tsv", "effective_abundance.tsv"),
    )
    # Overlap with --table folder refused by top-level CLI _guard
    assert cli.main([
        "effective-abundance", "--table", str(tdir), "--size-table", str(good_sizes), "-o", str(tdir),
    ]) != 0


def test_same_feature_reference_included_deduplicates_length_and_resolves_collapsed_without_size_table(
    tmp_path: Path,
) -> None:
    """`panel-build` writes `total_length = contig_bp + ref_seq_bp` (`reference_included=True`) for `same` features.
    `effective-abundance` must deduplicate `max(ref_seq_bp, contig_bp)` instead of double-counting ~2x, and must also
    resolve collapsed `same` features when the taxon is absent from `--size-table`."""
    pdir = tmp_path / "panel_same"
    manifest.begin(pdir, "panel-build", name="provenance.json")
    p_feats = pd.DataFrame([
        {
            "feature_id": "v|NC_901|same",
            "label": "Virus 901",
            "namespace": "v",
            "accession": "NC_901",
            "identity_class": "same",
            "total_length": 16_000,  # 6,000 bp contig + 10,000 bp included reference
            "reference_included": True,
        },
        {
            "feature_id": "v|NC_902|same",
            "label": "Virus 902",
            "namespace": "v",
            "accession": "NC_902",
            "identity_class": "same",
            "total_length": 15_000,  # 5,000 bp contig + 10,000 bp included reference
            "reference_included": True,
        },
    ])
    p_feats.to_csv(pdir / "features.tsv", sep="\t", index=False)
    (pdir / "panel.fa").write_text(
        ">contig|c901\n" + ("A" * 6_000) + "\n"
        ">ref|NC_901\n" + ("C" * 10_000) + "\n"
        ">contig|c902\n" + ("G" * 5_000) + "\n"
        ">ref|NC_902\n" + ("T" * 10_000) + "\n"
    )
    pd.DataFrame([
        ("contig|c901", "v|NC_901|same", "target", "contig"),
        ("ref|NC_901", "v|NC_901|same", "target", "reference"),
        ("contig|c902", "v|NC_902|same", "target", "contig"),
        ("ref|NC_902", "v|NC_902|same", "target", "reference"),
    ], columns=["sequence", "feature_or_decoy", "kind", "source"]).to_csv(
        pdir / "seq2feature.tsv", sep="\t", index=False
    )
    manifest.seal(pdir, ["features.tsv", "panel.fa", "seq2feature.tsv"], {"panel_id": "p_same"}, name="provenance.json")

    # 1. Uncollapsed panel-quant table + --panel -> deduplicates 16,000 -> 10,000 and 15,000 -> 10,000!
    qdir = _seal_table(
        tmp_path / "quant_same",
        pd.DataFrame({"S1": [100, 100]}, index=["v|NC_901|same", "v|NC_902|same"]),
        p_feats,
        step="panel-quant",
        seal_name="provenance.json",
    )
    out_q = tmp_path / "eff_q_panel"
    effective_abundance.run_effective_abundance(qdir, out_q, panel=pdir, fragment_length=0.0)
    el_q = pd.read_csv(out_q / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_q.loc["v|NC_901|same", "raw_length_bp"] == 10_000.0
    assert el_q.loc["v|NC_902|same", "raw_length_bp"] == 10_000.0

    # 2. Uncollapsed panel-quant table WITHOUT --panel, using --size-table -> also deduplicates 16,000 -> 10,000!
    sz_tsv = tmp_path / "ref_acc_sizes.tsv"
    sz_tsv.write_text("NC_901\t10000\nNC_902\t10000\n")
    out_q_sz = tmp_path / "eff_q_sz"
    effective_abundance.run_effective_abundance(qdir, out_q_sz, size_table=sz_tsv, fragment_length=0.0)
    el_q_sz = pd.read_csv(out_q_sz / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_q_sz.loc["v|NC_901|same", "raw_length_bp"] == 10_000.0

    # 3. Collapsed `same` feature into a taxon row NOT in --size-table -> resolves to 10,000 (collapsed_panel_only)!
    mdir = _seal_table(
        tmp_path / "merged_same_no_size",
        pd.DataFrame({"S1": [100]}, index=["cfr|901|S"]),
        pd.DataFrame([{
            "feature_id": "cfr|901|S", "label": "Virus 901 sp", "namespace": "cfr",
            "accession": "901", "identity_class": "taxon", "collapsed_panel_features": "v|NC_901|same",
        }]),
    )
    out_m = tmp_path / "eff_m_same"
    effective_abundance.run_effective_abundance(mdir, out_m, panel=pdir, fragment_length=0.0)
    el_m = pd.read_csv(out_m / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_m.loc["cfr|901|S", "length_source"] == "collapsed_panel_only"
    assert el_m.loc["cfr|901|S", "raw_length_bp"] == 10_000.0

