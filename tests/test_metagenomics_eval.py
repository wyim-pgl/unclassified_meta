"""Tests for benchmarks/metagenomics_eval: mock generation, DB splits, adapters, scoring, plotting, and runner."""
from __future__ import annotations

import gzip
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmarks.metagenomics_eval import adapters, generate_mock, plot_benchmark, run_benchmark, score_benchmark, zymo_decomposition
from unclassified_meta import manifest


def test_generate_mock_db_split_and_leak_detection(tmp_path):
    info = generate_mock.generate_mock_dataset(
        tmp_path / "mock",
        n_groups=2,
        replicates=1,
        depth=0.2,
        seed=123,
        build_k2_db=False,
        run_k2=False,
        emit_cfr=True,
    )
    m_dir = tmp_path / "mock"
    assert set(info["samples"]) == {"A1", "B1"}
    for req in (
        "truth.tsv", "truth_counts.tsv", "truth_decoys.tsv", "metadata.tsv",
        "samplesheet.raw.tsv", "samplesheet.cfr.tsv", "reports.cfr.tsv",
        "taxonomy/nodes.dmp", "taxonomy/names.dmp", "taxonomy/ktaxonomy.tsv",
        "db_split/core_db.fa", "db_split/held_out.fa", "db_split/ref_taxid_map.tsv",
        "host.fa", "truth_genomes/mock_manifest.json",
    ):
        assert (m_dir / req).exists(), req

    manifest.verify(m_dir / "refs" / "viral")
    manifest.verify(m_dir / "refs" / "rrna")
    manifest.verify(m_dir / "refs" / "protein")

    split = generate_mock.verify_db_split(m_dir / "db_split" / "core_db.fa", m_dir / "db_split" / "held_out.fa")
    assert set(split["core_taxids"]) == set(generate_mock.IN_DB_CORE_TAXIDS)
    assert set(split["held_out_taxids"]) == {"91003", "93002"}

    # Confirm KmerMatcher emits multi-hit (-k > 1) lines on Simulibacter shared operon reads
    cfr_text = (m_dir / "cfr_out" / "A1.cfr.tsv").read_text()
    lines = [l.split("\t") for l in cfr_text.splitlines()[1:] if l.strip()]
    multi = {}
    for cols in lines:
        multi.setdefault(cols[0], []).append(cols[2])
    assert any(len(v) >= 2 and {"92001", "92002"} <= set(v) for v in multi.values())

    # Verify held-out leak into core_db raises AssertionError
    leaked_core = tmp_path / "leaked_core.fa"
    leaked_core.write_text((m_dir / "db_split" / "core_db.fa").read_text() + (m_dir / "db_split" / "held_out.fa").read_text())
    with pytest.raises(AssertionError, match="overlap|withheld"):
        generate_mock.verify_db_split(leaked_core, m_dir / "db_split" / "held_out.fa")


@pytest.mark.skipif(
    shutil.which("kraken2") is None or shutil.which("kraken2-build") is None,
    reason="kraken2/kraken2-build not on PATH",
)
def test_generate_mock_offline_kraken2_db_and_classify(tmp_path):
    info = generate_mock.generate_mock_dataset(
        tmp_path / "k2mock",
        n_groups=1,
        replicates=1,
        depth=0.2,
        seed=7,
        build_k2_db=True,
        run_k2=True,
        emit_cfr=False,
        threads=1,
    )
    k2_db = tmp_path / "k2mock" / "kraken2_db"
    assert (k2_db / "hash.k2d").exists()
    assert (k2_db / "seqid2taxid.map").exists()
    assert info["db_split_verification"]["kraken2_taxids"] == sorted(generate_mock.IN_DB_CORE_TAXIDS)

    ctx = adapters.load_truth_context(tmp_path / "k2mock" / "truth.tsv")
    prof = adapters.parse_kraken2_reports(
        {"A1": tmp_path / "k2mock" / "kraken2_out" / "A1.kreport"},
        per_read_outputs={"A1": tmp_path / "k2mock" / "kraken2_out" / "A1.kraken2"},
        truth_ctx=ctx,
    )
    assert "91001" in prof.counts.index and "71002" not in prof.counts.index
    assert prof.read_assignments is not None and len(prof.read_assignments["A1"]) > 0


def test_easymetagenome_adapters_bracken_metaphlan4_kneaddata_megahit(tmp_path):
    # 1. Bracken single-sample and combined
    b1 = tmp_path / "S1.bracken"
    b1.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Escherichia coli\t562\tS\t100\t20\t120\t0.60000\n"
        "Bacillus subtilis\t1423\tS\t70\t10\t80\t0.40000\n"
    )
    b2 = tmp_path / "S2.bracken"
    b2.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Escherichia coli\t562\tS\t50\t10\t60\t0.30000\n"
    )
    bp = adapters.parse_bracken({"S1": b1, "S2": b2}, rank="S")
    assert bp.counts.loc["562", "S1"] == 120.0
    assert bp.counts.loc["1423", "S2"] == 0.0
    assert bp.proportions["S1"].sum() == pytest.approx(1.0)

    b_comb = tmp_path / "combined_bracken.tsv"
    b_comb.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tS1_num\tS1_frac\tS2_num\tS2_frac\n"
        "Escherichia coli\t562\tS\t120\t0.6\t60\t0.3\n"
        "Bacillus subtilis\t1423\tS\t80\t0.4\t140\t0.7\n"
    )
    bpc = adapters.parse_bracken(b_comb, rank="S")
    assert bpc.counts.loc["1423", "S2"] == 140.0

    # 2. MetaPhlAn 4 single-sample (verify t__ SGB rows are NOT double counted at rank S, and 2-col UNCLASSIFIED works)
    m1 = tmp_path / "S1_mpa.txt"
    m1.write_text(
        "#mpa_vJun23_CHOCOPhlAnSGB_202403\n"
        "#clade_name\tNCBI_tax_id\trelative_abundance\tadditional_species\n"
        "UNCLASSIFIED\t20.0\n"
        "k__Bacteria\t2\t80.0\t\n"
        "k__Bacteria|p__Pseudomonadota|g__Escherichia|s__Escherichia_coli\t2|1224|561|562\t50.0\t\n"
        "k__Bacteria|p__Pseudomonadota|g__Escherichia|s__Escherichia_coli|t__SGB10068\t2|1224|561|562|\t50.0\t\n"
        "k__Bacteria|p__Bacillota|g__Bacillus|s__Bacillus_subtilis\t2|1239|1386|1423\t30.0\t\n"
    )
    mp_single = adapters.parse_metaphlan4({"S1": m1}, rank="S", total_reads={"S1": 1000})
    assert list(mp_single.proportions.index) == ["1423", "562"]
    assert mp_single.proportions.loc["562", "S1"] == pytest.approx(0.50)
    assert mp_single.proportions["S1"].sum() == pytest.approx(0.80)
    assert mp_single.sample_totals == {"S1": 1000.0}
    assert mp_single.counts.loc["562", "S1"] == pytest.approx(500.0)
    assert mp_single.qc_stats.loc[0, "unclassified_pct"] == pytest.approx(20.0)

    # Merged MetaPhlAn 4 table
    m_merged = tmp_path / "merged_mpa.tsv"
    m_merged.write_text(
        "#mpa_vJun23_CHOCOPhlAnSGB_202403\n"
        "clade_name\tclade_taxid\tS1\tS2\n"
        "UNCLASSIFIED\t-1\t10.0\t25.0\n"
        "k__Bacteria|g__Escherichia|s__Escherichia_coli\t2|561|562\t60.0\t30.0\n"
        "k__Bacteria|g__Escherichia|s__Escherichia_coli|t__SGB10068\t2|561|562|\t60.0\t30.0\n"
        "k__Bacteria|g__Bacillus|s__Bacillus_subtilis\t2|1386|1423\t30.0\t45.0\n"
    )
    mp_m = adapters.parse_metaphlan4(m_merged, rank="S")
    assert mp_m.counts is None
    assert mp_m.proportions.loc["562", "S1"] == pytest.approx(0.60)
    assert mp_m.proportions.loc["1423", "S2"] == pytest.approx(0.45)

    # 3. KneadData read count table & log
    kd_tsv = tmp_path / "kneaddata_read_count_table.tsv"
    kd_tsv.write_text(
        "Sample\traw pair1\traw pair2\ttrimmed pair1\ttrimmed pair2\tdecontaminated hg38 pair1\tdecontaminated hg38 pair2\n"
        "S1\t1000\t1000\t950\t950\t760\t760\n"
    )
    kd_df = adapters.parse_kneaddata_qc(kd_tsv)
    assert kd_df.loc[0, "host_removed_reads"] == 190
    assert kd_df.loc[0, "host_removed_pct"] == pytest.approx(20.0)

    kd_log = tmp_path / "S1.kneaddata.log"
    kd_log.write_text(
        "01/01/2026 INFO: READ COUNT: raw pair1 : 1000.0\n"
        "01/01/2026 INFO: READ COUNT: trimmed pair1 : 950.0\n"
        "01/01/2026 INFO: READ COUNT: final pair1 : 760.0\n"
    )
    kd_log_df = adapters.parse_kneaddata_qc({"S1": kd_log})
    assert kd_log_df.loc[0, "clean_reads"] == 760

    # 4. MEGAHIT assembly stats
    mh_fa = tmp_path / "final.contigs.fa"
    mh_fa.write_text(
        ">k141_1 flag=1 multi=10 len=600\n" + "ACGT" * 150 + "\n"
        ">k141_2 flag=1 multi=5 len=400\n" + "GGGG" * 100 + "\n"
        ">k141_3 flag=0 multi=2 len=200\n" + "AAAA" * 50 + "\n"
    )
    mh_df = adapters.parse_megahit_stats(mh_fa, min_len=300)
    assert mh_df.loc[0, "n_contigs_raw"] == 3
    assert mh_df.loc[0, "n_contigs_ge_min"] == 2
    assert mh_df.loc[0, "total_bp"] == 1000
    assert mh_df.loc[0, "n50"] == 600


def test_centrifuger_lca_even_split_and_quant_adapters(tmp_path):
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "2\t|\t1\t|\tsuperkingdom\t|\n"
        "561\t|\t2\t|\tgenus\t|\n"
        "562\t|\t561\t|\tspecies\t|\n"
        "564\t|\t561\t|\tspecies\t|\n"
    )
    names.write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n"
        "561\t|\tEscherichia\t|\t\t|\tscientific name\t|\n"
        "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n"
        "564\t|\tEscherichia fergusonii\t|\t\t|\tscientific name\t|\n"
    )
    cfr = tmp_path / "S1.cfr.tsv"
    cfr.write_text(
        "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
        "r1\tseq1\t562\t500\t0\t80\t150\t1\n"
        "r2\tseq1\t562\t500\t500\t80\t150\t2\n"
        "r2\tseq2\t564\t500\t0\t80\t150\t2\n"
        "r3\tseq1\t562\t10\t0\t18\t150\t1\n"
    )
    lca = adapters.parse_centrifuger_per_read({"S1": cfr}, nodes, names, rank="S", mode="lca", min_hitlen=25)
    even = adapters.parse_centrifuger_per_read({"S1": cfr}, nodes, names, rank="S", mode="even_split", min_hitlen=25)
    assert lca.counts.loc["562", "S1"] == 1.0
    assert "564" not in lca.counts.index
    assert even.counts.loc["562", "S1"] == pytest.approx(1.5)
    assert even.counts.loc["564", "S1"] == pytest.approx(0.5)

    # centrifuger-quant formats 0 & 3
    q0 = tmp_path / "S1.quant0.tsv"
    q0.write_text(
        "name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
        "Escherichia coli\t562\tspecies\t4600000\t15.5\t10\t0.75\n"
        "Escherichia\t561\tgenus\t4600000\t20.0\t5\t0.25\n"
    )
    p0 = adapters.parse_centrifuger_quant({"S1": q0}, rank="S", output_format=0)
    assert p0.counts.loc["562", "S1"] == pytest.approx(15.5)
    assert "561" not in p0.counts.index

    q3 = tmp_path / "S1.quant3.kreport"
    q3.write_text(
        "100.0\t10\t0\tR\t1\troot\n"
        "100.0\t10\t0\tG\t561\t  Escherichia\n"
        "100.0\t10\t10\tS\t562\t    Escherichia coli\n"
    )
    p3 = adapters.parse_centrifuger_quant({"S1": q3}, rank="S", output_format=3)
    assert p3.counts.loc["562", "S1"] == pytest.approx(10.0)


def test_score_benchmark_exact_metrics_and_resource_tracking(tmp_path):
    truth_df = pd.DataFrame([
        {"sample": "S1", "group": "A", "taxon_id": "101", "taxon_name": "InDB A", "rank": "S", "category": "bacteria",
         "db_status": "in_db", "sister_taxid": "", "ref_accession": "", "true_read_pairs": 100,
         "true_prop_total": 0.4, "true_prop_microbial": 0.5},
        {"sample": "S1", "group": "A", "taxon_id": "102", "taxon_name": "HeldOut B", "rank": "S", "category": "bacteria",
         "db_status": "held_out", "sister_taxid": "101", "ref_accession": "", "true_read_pairs": 60,
         "true_prop_total": 0.24, "true_prop_microbial": 0.3},
        {"sample": "S1", "group": "A", "taxon_id": "201", "taxon_name": "DivVirus C", "rank": "S", "category": "virus",
         "db_status": "viral_nt_divergent", "sister_taxid": "", "ref_accession": "NC_201", "true_read_pairs": 40,
         "true_prop_total": 0.16, "true_prop_microbial": 0.2},
    ])
    truth_p = tmp_path / "truth.tsv"
    truth_df.to_csv(truth_p, sep="\t", index=False)
    dec_p = tmp_path / "truth_decoys.tsv"
    pd.DataFrame([{"decoy_id": "host_decoy", "S1": 50}]).to_csv(dec_p, sep="\t", index=False)

    ctx = adapters.load_truth_context(truth_p)

    # Simulated baseline: finds 101 (with +20 held-out spillover + 5 decoy FP reads), misses 102 and 201
    base_counts = pd.DataFrame({"S1": [125.0]}, index=["101"])
    base_props = pd.DataFrame({"S1": [1.0]}, index=["101"])
    base_meta = pd.DataFrame([{
        "feature_key": "101", "raw_feature_ids": "101", "taxon_id": "101",
        "label": "InDB A", "rank": "S", "source": "kraken2", "identity_class": "taxon", "match_rule": "exact_taxid",
    }])
    read_assigns = {
        "S1": {
            **{f"S1_tax101_{i}": {"101"} for i in range(100)},
            **{f"S1_tax102_{i}": {"101"} if i < 20 else set() for i in range(60)},
            **{f"S1_tax201_{i}": set() for i in range(40)},
            **{f"S1_host_{i}": {"101"} if i < 5 else set() for i in range(50)},
        }
    }
    base_prof = adapters.MethodProfile(
        method="baseline", rank="S", samples=["S1"], counts=base_counts, proportions=base_props,
        feature_meta=base_meta, read_assignments=read_assigns,
    )

    # Simulated recovery: finds 101=100, 102=60, 201=40 (perfect counts, 0 decoy FP)
    rec_counts = pd.DataFrame({"S1": [100.0, 60.0, 40.0]}, index=["101", "102", "201"])
    rec_props = pd.DataFrame({"S1": [0.5, 0.3, 0.2]}, index=["101", "102", "201"])
    rec_meta = pd.DataFrame([
        {"feature_key": k, "raw_feature_ids": k, "taxon_id": k, "label": k, "rank": "S",
         "source": "panel", "identity_class": "taxon", "match_rule": "exact_taxid"}
        for k in ("101", "102", "201")
    ])
    rec_prof = adapters.MethodProfile(
        method="recovered", rank="S", samples=["S1"], counts=rec_counts, proportions=rec_props, feature_meta=rec_meta,
    )

    summary, per_sample, per_taxon = score_benchmark.score_multiple(
        [base_prof, rec_prof], ctx, truth_decoys_tsv=dec_p, outdir=tmp_path / "scores",
    )
    sb = summary.set_index("method").loc["baseline"]
    sr = summary.set_index("method").loc["recovered"]

    assert sb["precision"] == pytest.approx(1.0)
    assert sb["recall"] == pytest.approx(1.0 / 3.0)
    assert sb["held_out_recall"] == pytest.approx(0.0)
    assert sb["viral_divergent_recall"] == pytest.approx(0.0)
    assert sb["prop_l1"] == pytest.approx(0.5)  # total-input: |125/250 - 0.4| + |0 - 0.24| + |0 - 0.16|
    assert sb["composition_l1"] == pytest.approx(1.0)  # within-microbial: |1.0 - 0.5| + |0 - 0.3| + |0 - 0.2|
    assert sb["prop_bray_curtis"] == pytest.approx(125.0 / 325.0, abs=1e-6)
    assert sb["held_out_sister_spillover"] == pytest.approx(25.0 / 60.0)
    assert sb["held_out_false_assign_readlevel"] == pytest.approx(20.0 / 60.0)
    assert sb["decoy_fpr_readlevel"] == pytest.approx(5.0 / 50.0)

    assert sr["f1"] == pytest.approx(1.0)
    assert sr["held_out_recall"] == pytest.approx(1.0)
    assert sr["viral_divergent_recall"] == pytest.approx(1.0)
    assert sr["prop_l1"] == pytest.approx(0.0)
    assert sr["count_l1"] == pytest.approx(0.0)
    assert sr["prop_spearman"] == pytest.approx(1.0)
    assert sr["held_out_sister_spillover"] == pytest.approx(0.0)

    # Constant vector Spearman -> NaN
    assert math.isnan(score_benchmark.spearman_rho(np.array([1.0, 1.0]), np.array([2.0, 3.0])))

    # Plot generation
    figs = plot_benchmark.generate_all_plots(tmp_path / "scores")
    assert any(Path(f).exists() and Path(f).stat().st_size > 0 for f in figs)

    # Resource tracker test
    res = score_benchmark.measure_command([sys.executable, "-c", "sum(range(10000))"])
    assert res["returncode"] == 0 and res["wall_s"] >= 0.0 and res["peak_rss_mb"] > 0.0


TOOLS = ("kraken2", "kraken2-build", "penguin", "megahit", "minimap2", "blastn", "diamond", "bowtie2", "samtools", "seqtk", "seqkit")


@pytest.mark.e2e
@pytest.mark.skipif(
    any(shutil.which(t) is None for t in TOOLS),
    reason="external tools not on PATH (activate unclassified_meta env)",
)
def test_local_benchmark_runner_e2e_smoke(tmp_path):
    res = run_benchmark.run_local_benchmark(
        tmp_path / "bench_e2e",
        n_groups=2,
        replicates=1,
        depth=0.45,
        seed=42,
        threads=1,
        mode="dna",
        tracks=("kraken2", "cfr"),
        imputations=3,
    )
    summary = res["summary"].set_index("method")
    assert {
        "kraken2_baseline",
        "unclassified_meta_kraken2",
        "mock_kmer_lca",
        "mock_kmer_even_split",
        "mock_kmer_em_only",
        "unclassified_meta_mock_kmer_em",
    } <= set(summary.index)

    # Unnamed sequence recovery must not be reported as a held-out species call.
    for method in ("unclassified_meta_kraken2", "unclassified_meta_mock_kmer_em"):
        assert summary.loc[method, "sequence_only_truth_taxa"] > 0
        assert summary.loc[method, "held_out_recall"] == 0

    # EM improves quantification relative to even-split / LCA on shared Simulibacter reads
    assert summary.loc["mock_kmer_em_only", "prop_bray_curtis"] <= summary.loc["mock_kmer_even_split", "prop_bray_curtis"] + 0.05

    # Low-coverage conserved motifs on held-out contigs must NOT collapse into in-DB sister species
    assert (
        summary.loc["unclassified_meta_mock_kmer_em", "held_out_sister_spillover"]
        <= summary.loc["mock_kmer_em_only", "held_out_sister_spillover"] + 1e-6
    )
    assert (
        summary.loc["unclassified_meta_mock_kmer_em", "prop_l1"]
        <= summary.loc["mock_kmer_em_only", "prop_l1"] + 1e-6
    )

    # Outputs exist
    rd = Path(res["results_dir"])
    for fname in ("benchmark_summary.tsv", "benchmark_per_sample.tsv", "benchmark_per_taxon.tsv",
                  "benchmark_report.md", "step_resources.tsv"):
        assert (rd / fname).exists() and (rd / fname).stat().st_size > 0
    assert (rd / "figures" / "benchmark_detection_and_error.png").exists()
    assert (rd / "figures" / "benchmark_abundance_scatter.pdf").exists()


def test_truth_sequence_match_is_not_a_species_call(tmp_path):
    table = tmp_path / "table"
    table.mkdir()
    (table / "counts.tsv").write_text("feature_id\tA\nunnamed\t8\nwrong\t2\n")
    (table / "features.tsv").write_text(
        "feature_id\tlabel\taccession\tidentity_class\n"
        "unnamed\tunmatched cluster\tcluster1\tunmatched\nwrong\tNamed B\tB\ttaxon\n"
    )
    panel_dir = tmp_path / "panel"
    panel_dir.mkdir()
    dna = "ACGTGTCAGATTCATGCAGCACATGTCAGGAC"
    (panel_dir / "panel.fa").write_text(f">query\n{dna}\n")
    (panel_dir / "seq2feature.tsv").write_text("sequence\tkind\tfeature_or_decoy\nquery\ttarget\tunnamed\n")
    truth = tmp_path / "truth.tsv"
    truth.write_text(
        "sample\ttaxon_id\ttaxon_name\trank\tdb_status\tsister_taxid\ttrue_read_pairs\ttrue_prop_microbial\n"
        "A\tA\tSpecies A\tS\theld_out\tB\t10\t1\n"
    )
    ctx = adapters.load_truth_context(truth)
    ctx.truth_microbial_seqs["A"] = dna
    profile = adapters.parse_unclassified_meta(table, panel_dir=panel_dir, truth_ctx=ctx, verify_manifests=False)
    _, scores, by_taxon = score_benchmark.score_profile(profile, ctx)
    assert scores.loc[0, ["tp", "fp", "fn"]].tolist() == [0, 1, 1]
    assert scores.loc[0, "sequence_only_truth_taxa"] == 1
    assert scores.loc[0, "held_out_recall"] == 0
    assert by_taxon.set_index("feature_key").loc["A", "pred_count"] == 0


def test_score_refuses_different_cohort_or_rank(tmp_path):
    truth = tmp_path / "truth.tsv"
    truth.write_text(
        "sample\ttaxon_id\ttaxon_name\trank\tdb_status\tsister_taxid\ttrue_read_pairs\ttrue_prop_microbial\n"
        "A\t1\tOne\tS\tin_db\t\t1\t1\nB\t1\tOne\tS\tin_db\t\t1\t1\n"
    )
    ctx = adapters.load_truth_context(truth)
    counts = pd.DataFrame({"A": [1]}, index=["1"])
    prof = adapters.MethodProfile("partial", "S", ["A"], counts, counts, pd.DataFrame())
    with pytest.raises(ValueError, match="samples"):
        score_benchmark.score_profile(prof, ctx)
    prof.rank = "G"
    prof.samples = ["A", "B"]
    with pytest.raises(ValueError, match="rank"):
        score_benchmark.score_profile(prof, ctx)


@pytest.mark.parametrize("method", ["kraken2", "lca", "even_split"])
def test_read_scores_reconcile_all_fragment_origins(tmp_path, method):
    truth = tmp_path / "truth.tsv"
    truth.write_text(
        "sample\ttaxon_id\ttaxon_name\trank\tdb_status\tsister_taxid\ttrue_read_pairs\ttrue_prop_microbial\n"
        "A\t81\tOne\tS\tin_db\t\t1\t0.5\nA\t83\tTwo\tS\theld_out\t81\t1\t0.5\n"
    )
    ctx = adapters.load_truth_context(truth)
    calls = tmp_path / "calls.tsv"
    if method == "kraken2":
        report = tmp_path / "A.kreport"
        report.write_text("50\t1\t1\tU\t0\tunclassified\n50\t1\t0\tR\t1\troot\n50\t1\t1\tS\t81\t  One\n")

        def profile(unclassified_origin):
            calls.write_text(f"C\tA_tax83_1\t81\nU\tA_{unclassified_origin}_2\t0\n")
            return adapters.parse_kraken2_reports({"A": report}, per_read_outputs={"A": calls})
    else:
        nodes = tmp_path / "nodes.dmp"
        names = tmp_path / "names.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n81\t|\t1\t|\tspecies\t|\n")
        names.write_text("81\t|\tOne\t|\t\t|\tscientific name\t|\n")

        def profile(unclassified_origin):
            calls.write_text(f"A_tax83_1\tref\t81\nA_{unclassified_origin}_2\tunclassified\t0\n")
            return adapters.parse_centrifuger_per_read({"A": calls}, nodes, names, mode=method)

    _, sample, taxa = score_benchmark.score_profile(profile("tax81"), ctx)
    assert sample.loc[0, "held_out_false_assign_readlevel"] == 1
    assert taxa.set_index("feature_key").loc["81", ["misassigned_reads", "evaluated_reads"]].tolist() == [0, 1]
    with pytest.raises(ValueError, match="origin.*A"):
        score_benchmark.score_profile(profile("tax83"), ctx)


def test_decoy_read_scores_reconcile_each_source(tmp_path):
    truth = tmp_path / "truth.tsv"
    truth.write_text(
        "sample\ttaxon_id\ttaxon_name\trank\tdb_status\tsister_taxid\ttrue_read_pairs\ttrue_prop_microbial\n"
        "A\t81\tOne\tS\tin_db\t\t1\t1\n"
    )
    ctx = adapters.load_truth_context(truth)
    decoys = tmp_path / "decoys.tsv"
    decoys.write_text("decoy_id\tA\nhost_decoy\t1\nplant_protein_decoy\t1\n")
    counts = pd.DataFrame({"A": [3]}, index=["81"])
    calls = {"A_tax81_1": {"81"}, "A_host_1": {"81"}, "A_plant_gene_1": {"81"}}
    profile = adapters.MethodProfile("test", "S", ["A"], counts, counts/counts.sum(), pd.DataFrame(),
                                     read_assignments={"A": calls})
    _, scores, _ = score_benchmark.score_profile(profile, ctx, truth_decoys_tsv=decoys)
    assert scores.loc[0, "decoy_fpr_readlevel"] == 1
    calls["A_host_2"] = calls.pop("A_plant_gene_1")
    with pytest.raises(ValueError, match="origin.*A"):
        score_benchmark.score_profile(profile, ctx, truth_decoys_tsv=decoys)

    profile.read_assignments = None
    _, scores, by_taxon = score_benchmark.score_profile(profile, ctx)
    assert scores.loc[0, "recall"] == 1
    assert by_taxon[["misassigned_reads", "evaluated_reads"]].isna().all().all()
    profile.read_assignments = {"A": {}}
    with pytest.raises(ValueError, match="origin.*A"):
        score_benchmark.score_profile(profile, ctx)


def test_missing_metric_does_not_plot_as_zero(tmp_path, monkeypatch):
    df = pd.DataFrame({"method": ["with_calls", "without_calls"], "decoy_fpr_readlevel": [0.0, np.nan]})
    figs = []
    monkeypatch.setattr(plot_benchmark, "_save_fig", lambda fig, path: figs.append(fig))
    plot_benchmark.plot_detection_and_error(df, tmp_path)
    try:
        ax = figs[0].axes[2]
        rates = next(c for c in ax.containers if c.get_label() == "Decoy read FPR")
        assert rates[0].get_height() == 0
        assert math.isnan(rates[1].get_height())
    finally:
        plot_benchmark.plt.close(figs[0])


def test_kraken_score_uses_requested_rank_for_read_errors(tmp_path):
    kr = tmp_path / "A.kreport"
    kr.write_text(
        "100\t4\t0\tR\t1\troot\n100\t4\t1\tG\t80\t  Genus\n"
        "75\t3\t0\tS\t81\t    Sister\n75\t3\t3\tS1\t82\t      Sister strain\n"
    )
    calls = tmp_path / "A.kraken2"
    calls.write_text("C\tA_host_1\t80\nC\tA_tax83_1\t82\nC\tA_host_2\t82\nC\tA_tax81_1\t82\n")
    prof = adapters.parse_kraken2_reports({"A": kr}, per_read_outputs={"A": calls})
    assert prof.read_assignments["A"] == {
        "A_host_1": set(), "A_tax83_1": {"81"}, "A_host_2": {"81"}, "A_tax81_1": {"81"},
    }

    truth = tmp_path / "truth.tsv"
    truth.write_text(
        "sample\ttaxon_id\ttaxon_name\trank\tdb_status\tsister_taxid\ttrue_read_pairs\ttrue_prop_microbial\n"
        "A\t81\tSister\tS\tin_db\t\t1\t0.5\nA\t83\tUnknown\tS\theld_out\t81\t1\t0.5\n"
    )
    decoys = tmp_path / "decoys.tsv"
    decoys.write_text("decoy_id\tA\nhost\t2\n")
    ctx = adapters.load_truth_context(truth)
    _, scores, _ = score_benchmark.score_profile(prof, ctx, truth_decoys_tsv=decoys)
    assert scores.loc[0, "held_out_false_assign_readlevel"] == 1
    assert scores.loc[0, "decoy_fpr_readlevel"] == 0.5
    prof.read_assignments["A"]["A_tax83_1"] = {"99"}
    _, scores, _ = score_benchmark.score_profile(prof, ctx, truth_decoys_tsv=decoys)
    assert scores.loc[0, "held_out_false_assign_readlevel"] == 1


def test_combined_bracken_preserves_sample_identifiers(tmp_path):
    path = tmp_path / "combined.tsv"
    path.write_text("name\ttaxonomy_id\ttaxonomy_lvl\tA-1_num\tA-1_frac\nOne\t123\tS\t5\t1\n")
    assert adapters.parse_bracken(path).counts.loc["123", "A-1"] == 5


@pytest.mark.parametrize(
    ("tracks", "executable", "error", "match"),
    [(("kraken2",), False, FileNotFoundError, "kraken2"),
     (("kraken2",), True, FileNotFoundError, "kraken2_db"),
     (("unknown",), False, ValueError, "track")],
)
def test_runner_cannot_succeed_with_missing_track(tmp_path, monkeypatch, tracks, executable, error, match):
    mock = tmp_path / "mock"
    mock.mkdir()
    (mock / "truth.tsv").write_text(
        "sample\ttaxon_id\ttaxon_name\tsister_taxid\nA\t1\tExample\t\n"
    )
    (mock / "samplesheet.raw.tsv").write_text("sample\tr1\tr2\nA\tr1\tr2\n")
    monkeypatch.setattr(shutil, "which", lambda name: sys.executable if executable else None)
    out = tmp_path / "bench"
    with pytest.raises(error, match=match):
        run_benchmark.run_local_benchmark(out, mock_dir=mock, tracks=tracks, make_plots=False)
    assert not (out / "results/benchmark_report.md").exists()


def _write_kreport(path: Path, species_rows: list[tuple[str, str, int]], total: int = 100) -> None:
    tot = sum(c for _, _, c in species_rows)
    lines = [
        f"{100 * (total - tot) / total:.2f}\t{total - tot}\t{total - tot}\tU\t0\tunclassified",
        f"{100 * tot / total:.2f}\t{tot}\t0\tR\t1\troot",
    ]
    for tid, name, cnt in species_rows:
        lines.append(f"{100 * cnt / total:.2f}\t{cnt}\t{cnt}\tS\t{tid}\t  {name}")
    path.write_text("\n".join(lines) + "\n")


def test_zymo_decomposition_separates_db_expansion_and_assembly(tmp_path):
    base_dir = tmp_path / "baseline"
    exp_dir = tmp_path / "expanded"
    asm_dir = tmp_path / "assembly" / "merged"
    for d in (base_dir, exp_dir, asm_dir):
        d.mkdir(parents=True)

    # Baseline (Kraken2 Standard-8 style): 8 bacteria (using Lactobacillus fermentum synonym) in even, 7 in log (misses Pseudomonas)
    even_base = [
        ("1423", "Bacillus subtilis", 100), ("1613", "Lactobacillus fermentum", 100),
        ("1639", "Listeria monocytogenes", 100), ("1280", "Staphylococcus aureus", 100),
        ("1351", "Enterococcus faecalis", 100), ("562", "Escherichia coli", 100),
        ("28901", "Salmonella enterica", 100), ("287", "Pseudomonas aeruginosa", 100),
    ]
    log_base = [r for r in even_base if r[0] != "287"]
    _write_kreport(base_dir / "ERR2984773.kreport", even_base, total=1000)
    _write_kreport(base_dir / "ERR2935805.kreport", log_base, total=1000)

    # Expanded DB reclassification (no assembly): adds Saccharomyces cerevisiae (4932) only
    _write_kreport(exp_dir / "ERR2984773.kreport", even_base + [("4932", "Saccharomyces cerevisiae", 40)], total=1000)
    _write_kreport(exp_dir / "ERR2935805.kreport", log_base + [("4932", "Saccharomyces cerevisiae", 40)], total=1000)

    # Assembly + merged unclassified_meta: adds Cryptococcus neoformans (via panel x deneoformans), 1 non-kit taxon, 1 unresolved like contig
    merged_rows = [
        ("sim|1423|S", "1423", "Bacillus subtilis", "taxon", "background", 100.0, 100.0, 90, 90),
        ("sim|1613|S", "1613", "Limosilactobacillus fermentum", "taxon", "background", 100.0, 100.0, 95, 95),
        ("sim|1639|S", "1639", "Listeria monocytogenes", "taxon", "background", 100.0, 100.0, 90, 90),
        ("sim|1280|S", "1280", "Staphylococcus aureus", "taxon", "background", 100.0, 100.0, 90, 90),
        ("sim|1351|S", "1351", "Enterococcus faecalis", "taxon", "background", 100.0, 100.0, 90, 90),
        ("sim|562|S", "562", "Escherichia coli", "taxon", "background", 100.0, 100.0, 85, 85),
        ("sim|28901|S", "28901", "Salmonella enterica", "taxon", "background", 100.0, 100.0, 90, 90),
        ("sim|287|S", "287", "Pseudomonas aeruginosa", "taxon", "background", 100.0, 0.0, 90, 0),
        ("sim|4932|S", "4932", "Saccharomyces cerevisiae", "taxon", "background", 45.0, 45.0, 40, 40),
        ("panel|cneo", "taxid:5207", "Cryptococcus neoformans x deneoformans", "same", "panel", 30.0, 15.0, 28, 12),
        ("sim|1747|S", "1747", "Cutibacterium acnes", "taxon", "background", 8.0, 0.0, 8, 0),
        ("panel|div1", "REF_DIV", "Virus-like", "like", "panel", 20.0, 0.0, 0, 0),
    ]
    pd.DataFrame({
        "feature_id": [r[0] for r in merged_rows],
        "ERR2984773": [r[5] for r in merged_rows],
        "ERR2935805": [r[6] for r in merged_rows],
    }).to_csv(asm_dir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({
        "feature_id": [r[0] for r in merged_rows],
        "ERR2984773": [r[7] for r in merged_rows],
        "ERR2935805": [r[8] for r in merged_rows],
    }).to_csv(asm_dir / "unique_counts.tsv", sep="\t", index=False)
    pd.DataFrame({
        "feature_id": [r[0] for r in merged_rows],
        "accession": [r[1] for r in merged_rows],
        "label": [r[2] for r in merged_rows],
        "identity_class": [r[3] for r in merged_rows],
        "source": [r[4] for r in merged_rows],
        "rank": ["S"] * len(merged_rows),
    }).to_csv(asm_dir / "features.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"sample": "ERR2984773", "reads_scope": "unclassified", "reconstructed_total": "1000", "total_input_reads": "1000", "difference": "0", "status": "ok"},
        {"sample": "ERR2935805", "reads_scope": "unclassified", "reconstructed_total": "1000", "total_input_reads": "1000", "difference": "0", "status": "ok"},
    ]).to_csv(asm_dir / "reconciliation.tsv", sep="\t", index=False)
    manifest.seal(asm_dir, ["counts.tsv", "unique_counts.tsv", "features.tsv", "reconciliation.tsv"], {"step": "taxa-table"})

    exp_comp = tmp_path / "expected.tsv"
    pd.DataFrame([
        {"species": "Escherichia coli", "mixture": "even", "expected_read_prop": 0.1},
        {"species": "Saccharomyces cerevisiae", "mixture": "even", "expected_read_prop": 0.05},
    ]).to_csv(exp_comp, sep="\t", index=False)

    out = tmp_path / "zymo_out"
    assert zymo_decomposition.main([
        "--baseline", str(base_dir), "--baseline-format", "kraken2",
        "--expanded-db", str(exp_dir), "--expanded-format", "kraken2",
        "--assembly", str(asm_dir),
        "--expected-tsv", str(exp_comp),
        "--mixtures", "ERR2984773=even,ERR2935805=log",
        "-o", str(out),
    ]) == 0

    manifest.verify(out, required=["zymo_species_decomposition.tsv", "zymo_extra_candidates.tsv", "zymo_summary.tsv", "zymo_report.md"])
    summ = pd.read_csv(out / "zymo_summary.tsv", sep="\t").set_index("sample")
    assert summ.loc["ERR2984773", "n_baseline_detected"] == 8
    assert summ.loc["ERR2984773", "n_db_expansion_recovered"] == 1
    assert summ.loc["ERR2984773", "n_assembly_recovered"] == 1
    assert summ.loc["ERR2984773", "n_still_missed"] == 0
    assert summ.loc["ERR2984773", "n_extra_non_kit_taxa"] == 1
    assert summ.loc["ERR2984773", "n_sequence_only_unresolved"] == 1
    assert summ.loc["ERR2984773", "reconciliation_status"] == "ok"

    assert summ.loc["ERR2935805", "n_baseline_detected"] == 7
    assert summ.loc["ERR2935805", "n_db_expansion_recovered"] == 1
    assert summ.loc["ERR2935805", "n_assembly_recovered"] == 1
    assert summ.loc["ERR2935805", "n_still_missed"] == 1

    sp = pd.read_csv(out / "zymo_species_decomposition.tsv", sep="\t").set_index(["sample", "kit_species"])
    assert sp.loc[("ERR2984773", "Saccharomyces cerevisiae"), "recovery_stage"] == "db_expansion_only"
    assert sp.loc[("ERR2984773", "Cryptococcus neoformans"), "recovery_stage"] == "assembly_recovered"
    assert sp.loc[("ERR2984773", "Cryptococcus neoformans"), "assembly_unique_count"] == pytest.approx(28.0)
    assert sp.loc[("ERR2935805", "Pseudomonas aeruginosa"), "recovery_stage"] == "still_missed"
    # #15: expected.tsv only provides mixture='even'; 'log' sample must remain NA rather than falling back to 'even'
    assert pd.notna(summ.loc["ERR2984773", "read_prop_l1_baseline"])
    assert pd.isna(summ.loc["ERR2935805", "read_prop_l1_baseline"])
    assert pd.isna(sp.loc[("ERR2935805", "Escherichia coli"), "expected_read_prop"])


def _write_minimal_merged_assembly(
    asm_dir: Path,
    samples: list[str],
    rows: list[tuple[str, str, str, str, str, dict[str, float], str]],
    *,
    total_reads_by_sample: dict[str, int] | None = None,
    unique_by_feature: dict[str, dict[str, float]] | None = None,
) -> None:
    asm_dir.mkdir(parents=True, exist_ok=True)
    counts_dict: dict[str, list[Any]] = {"feature_id": [r[0] for r in rows]}
    for s in samples:
        counts_dict[s] = [r[5].get(s, 0.0) for r in rows]
    pd.DataFrame(counts_dict).to_csv(asm_dir / "counts.tsv", sep="\t", index=False)

    pd.DataFrame({
        "feature_id": [r[0] for r in rows],
        "accession": [r[1] for r in rows],
        "label": [r[2] for r in rows],
        "identity_class": [r[3] for r in rows],
        "source": [r[4] for r in rows],
        "rank": ["S"] * len(rows),
        "lineage": [r[6] for r in rows],
    }).to_csv(asm_dir / "features.tsv", sep="\t", index=False)

    artifacts = ["counts.tsv", "features.tsv"]
    if unique_by_feature is not None:
        uniq_dict: dict[str, list[Any]] = {"feature_id": [r[0] for r in rows]}
        for s in samples:
            uniq_dict[s] = [unique_by_feature.get(r[0], {}).get(s, 0.0) for r in rows]
        pd.DataFrame(uniq_dict).to_csv(asm_dir / "unique_counts.tsv", sep="\t", index=False)
        artifacts.append("unique_counts.tsv")

    if total_reads_by_sample is not None:
        pd.DataFrame([
            {
                "sample": s,
                "reads_scope": "unclassified",
                "reconstructed_total": str(total_reads_by_sample[s]),
                "total_input_reads": str(total_reads_by_sample[s]),
                "difference": "0",
                "status": "ok",
            }
            for s in samples
        ]).to_csv(asm_dir / "reconciliation.tsv", sep="\t", index=False)
        artifacts.append("reconciliation.tsv")

    manifest.seal(asm_dir, artifacts, {"step": "taxa-table"})


def test_zymo_unresolved_panel_counts_remain_unassigned_at_rank_for_every_stage(tmp_path):
    table = tmp_path / "table"
    _write_minimal_merged_assembly(table, ["A", "B"], [
        ("sequence", "", "Sequence only", "unmatched", "panel", {"A": 100, "B": 49.5}, ""),
        ("other", "81", "Other species", "taxon", "background", {"B": 30.5}, ""),
    ], total_reads_by_sample={"A": 100, "B": 100})
    result = zymo_decomposition.decompose_zymo(
        baseline=table, expanded_db=table, assembly=table, external=[("other", "unclassified_meta", table)],
        outdir=tmp_path / "result",
    )
    summary = result["summary"].set_index("sample")
    for stage in ("baseline", "expanded_db", "assembly", "ext_other"):
        assert summary.loc[["A", "B"], f"{stage}_unassigned_at_rank_fragments"].tolist() == [100, 69.5]
    extra = result["extra"].query("stage == 'assembly' and candidate_category == 'sequence_only_unresolved'")
    assert extra.set_index("sample").loc[["A", "B"], "count"].tolist() == [100, 49.5]


@pytest.mark.parametrize("rank,expected_remainder", [("S", 25), ("G", 0)])
def test_zymo_uses_requested_rank_for_panel_taxids(tmp_path, rank, expected_remainder):
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n80\t|\t1\t|\tgenus\t|\n"
                     "81\t|\t80\t|\tspecies\t|\n82\t|\t81\t|\tstrain\t|\n")
    table = tmp_path / "merged"
    _write_minimal_merged_assembly(table, ["A"], [
        ("k|taxid:80|kraken2", "taxid:80", "Genus only", "kraken2", "panel", {"A": 25}, ""),
        ("k|taxid:81|kraken2", "taxid:81", "Other species", "kraken2", "panel", {"A": 15}, ""),
        ("c|taxid:81|centrifuger", "taxid:81", "Other species", "centrifuger", "panel", {"A": 15}, ""),
        ("k|taxid:82|kraken2", "taxid:82", "Other strain", "kraken2", "panel", {"A": 45}, ""),
    ], total_reads_by_sample={"A": 100})
    result = zymo_decomposition.decompose_zymo(baseline=table, assembly=table, rank=rank, nodes=nodes,
                                               min_count=30, outdir=tmp_path / "result")
    assert result["summary"].loc[0, "assembly_unassigned_at_rank_fragments"] == expected_remainder
    extra = result["extra"].query("stage == 'assembly'").set_index("taxon_id")
    assert extra.loc["80", "candidate_category"] == ("unresolved_at_rank" if rank == "S" else "non_kit_taxon")
    assert set(extra.loc[["81", "82"], "candidate_category"]) == {"non_kit_taxon"}
    assert result["summary"].loc[0, "n_extra_non_kit_taxa"] == 2  # the two 15-read calls share the same taxID


@pytest.mark.parametrize("partial_taxonomy", [False, True])
def test_zymo_panel_classifier_needs_rank_evidence(tmp_path, partial_taxonomy):
    table = tmp_path / "table"
    rows = [
        ("k|taxid:80|kraken2", "taxid:80", "taxid:80", "kraken2", "panel", {"A": 30}, ""),
        ("c|taxid:81|centrifuger", "taxid:81", "taxid:81", "centrifuger", "panel", {"A": 20}, ""),
        ("taxid|81|S", "81", "Other species", "taxon", "background", {"A": 10}, "g__Other;s__Other_species"),
        ("c|taxid:82|centrifuger", "taxid:82", "Other species", "centrifuger", "panel", {"A": 5}, ""),
        ("k|taxid:83|kraken2", "taxid:83", "taxid:83", "kraken2", "panel", {"A": 5}, "g__Other;s__Other_species"),
        ("k|taxid:562|kraken2", "taxid:562", "taxid:562", "kraken2", "panel", {"A": 30}, ""),
    ]
    _write_minimal_merged_assembly(table, ["A"], rows, total_reads_by_sample={"A": 100})
    rec = manifest.verify(table)
    # Standalone panel features in a native merge normally have no declared rank.
    features = pd.read_csv(table / "features.tsv", sep="\t", keep_default_na=False)
    features.loc[features["feature_id"].isin([rows[i][0] for i in (0, 1, 4, 5)]), "rank"] = ""
    features.to_csv(table / "features.tsv", sep="\t", index=False)
    manifest.seal(table, rec.pop("artifacts"), rec)
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
    res = zymo_decomposition.decompose_zymo(baseline=table, assembly=table, nodes=nodes if partial_taxonomy else None,
                                           outdir=tmp_path / "out")
    assert res["summary"].loc[0, "assembly_unassigned_at_rank_fragments"] == 50
    extra = res["extra"].query("stage == 'assembly'").set_index("feature_id")
    assert extra.loc[rows[0][0], "candidate_category"] == "unresolved_at_rank"
    assert extra.loc[rows[1][0], "candidate_category"] == "unresolved_at_rank"
    assert res["species"].set_index("kit_species").loc["Escherichia coli", "assembly_merged_count"] == 30


@pytest.mark.parametrize("resolved_count", [0, 10])
def test_zymo_taxid_match_keeps_sequence_only_fragments_separate(tmp_path, resolved_count):
    table = tmp_path / "merged"
    _write_minimal_merged_assembly(table, ["A"], [
        ("sequence1", "taxid:81", "Like taxon 81", "like", "panel", {"A": 55}, ""),
        ("sequence2", "taxid:81", "Related protein", "protein_like", "panel", {"A": 45}, ""),
        ("taxid|81|S", "81", "Taxon 81", "taxon", "background", {"A": resolved_count}, ""),
    ], total_reads_by_sample={"A": 100 + resolved_count})
    result = zymo_decomposition.decompose_zymo(baseline=table, assembly=table, outdir=tmp_path / "result")
    assert result["summary"].loc[0, "assembly_unassigned_at_rank_fragments"] == 100
    extra = result["extra"].query("stage == 'assembly'")
    unresolved = extra[extra["candidate_category"] == "sequence_only_unresolved"]
    assert unresolved.set_index("feature_id")["count"].to_dict() == {"sequence1": 55, "sequence2": 45}
    assert extra.loc[extra["candidate_category"] == "non_kit_taxon", "count"].sum() == resolved_count


def test_zymo_issue12_rejects_viral_and_prefix_truncation_matches(tmp_path):
    kit_norm_map = {sp.lower(): sp for sp in zymo_decomposition.CANONICAL_ZYMO_SPECIES}

    # Yeast killer virus M1 (12450), phages, plasmids, and viral lineages must NEVER match kit yeast/bacteria
    assert zymo_decomposition._match_kit_species("Saccharomyces cerevisiae killer virus M1", "12450", kit_norm_map) is None
    assert zymo_decomposition._match_kit_species("Saccharomyces cerevisiae killer virus M1", "", kit_norm_map) is None
    assert zymo_decomposition._match_kit_species(
        "Saccharomyces cerevisiae M1", "12450", kit_norm_map,
        lineage="root;Viruses;Riboviria;Ghabrivirales;Totiviridae",
    ) is None
    assert zymo_decomposition._match_kit_species("Lactobacillus fermentum phage LF1", "", kit_norm_map) is None
    assert zymo_decomposition._match_kit_species("Bacillus subtilis plasmid pBS72", "", kit_norm_map) is None
    assert zymo_decomposition._match_kit_species("Escherichia coli satellite", "", kit_norm_map) is None
    assert zymo_decomposition.normalize_species_label("Lactobacillus fermentum phage LF1") == "Lactobacillus fermentum phage LF1"

    # Legitimate kit taxa & verified synonyms match cleanly
    assert zymo_decomposition._match_kit_species("Saccharomyces cerevisiae", "4932", kit_norm_map) == "Saccharomyces cerevisiae"
    assert zymo_decomposition._match_kit_species("Lactobacillus fermentum", "", kit_norm_map) == "Limosilactobacillus fermentum"
    assert zymo_decomposition._match_kit_species("Cryptococcus neoformans x deneoformans", "taxid:5207", kit_norm_map) == "Cryptococcus neoformans"
    assert zymo_decomposition._match_kit_species("Bacillus subtilis subsp. subtilis", "", kit_norm_map) == "Bacillus subtilis"

    # End-to-end verification: Saccharomyces cerevisiae killer virus M1 (12450) goes to non_kit_taxon, NOT kit yeast
    base_dir = tmp_path / "base"
    base_dir.mkdir()
    (base_dir / "S1.kreport").write_text(
        "50.00\t100\t100\tU\t0\tunclassified\n"
        "50.00\t100\t0\tR\t1\troot\n"
        "25.00\t50\t0\tD\t2\t  Bacteria\n"
        "25.00\t50\t50\tS\t1423\t    Bacillus subtilis\n"
        "25.00\t50\t0\tD\t10239\t  Viruses\n"
        "25.00\t50\t50\tS\t12450\t    Saccharomyces cerevisiae killer virus M1\n"
    )
    asm_dir = tmp_path / "asm" / "merged"
    _write_minimal_merged_assembly(
        asm_dir,
        ["S1"],
        [
            ("t|1423|S", "1423", "Bacillus subtilis", "taxon", "background", {"S1": 50.0},
             "cellular organisms;Bacteria;Bacillus subtilis"),
            ("t|12450|S", "12450", "Saccharomyces cerevisiae killer virus M1", "taxon", "background", {"S1": 60.0},
             "Viruses;Riboviria;Saccharomyces cerevisiae killer virus M1"),
        ],
        total_reads_by_sample={"S1": 200},
    )
    res = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2",
        assembly=asm_dir, outdir=tmp_path / "out",
    )
    sp = res["species"].set_index("kit_species")
    assert sp.loc["Saccharomyces cerevisiae", "baseline_detected"] == False  # noqa: E712
    assert sp.loc["Saccharomyces cerevisiae", "assembly_detected"] == False  # noqa: E712
    assert sp.loc["Saccharomyces cerevisiae", "recovery_stage"] == "still_missed"
    assert sp.loc["Saccharomyces cerevisiae", "baseline_count"] == 0.0
    assert sp.loc["Saccharomyces cerevisiae", "assembly_merged_count"] == 0.0

    summ = res["summary"].set_index("sample")
    assert summ.loc["S1", "n_baseline_detected"] == 1
    assert summ.loc["S1", "n_still_missed"] == 9
    assert summ.loc["S1", "n_extra_non_kit_taxa"] == 1

    ext = res["extra"]
    viral_rows = ext[ext["taxon_id"] == "12450"]
    assert set(viral_rows["stage"]) == {"baseline", "assembly"}
    assert (viral_rows["candidate_category"] == "non_kit_taxon").all()


def test_zymo_strain_titles_and_taxonomic_evidence(tmp_path):
    kit = {sp.lower(): sp for sp in zymo_decomposition.CANONICAL_ZYMO_SPECIES}
    match = zymo_decomposition._match_kit_species
    titles = [
        ("Saccharomyces cerevisiae S288C chromosome IV", "Saccharomyces cerevisiae"),
        ("Cryptococcus neoformans var. grubii H99 chromosome 1", "Cryptococcus neoformans"),
        ("Escherichia coli str. K-12 substr. MG1655", "Escherichia coli"),
    ]
    for title, expected in titles:
        assert match(title, "", kit) == expected
    for tid, expected in [("559292", "Saccharomyces cerevisiae"), ("511145", "Escherichia coli")]:
        assert match("unspecified strain", tid, kit) == expected
    for lineage in ["Bacteria;transposon", "Bacteria;plasmid"]:
        assert match("Escherichia coli", "562", kit, lineage) == "Escherichia coli"
    for title in ["Escherichia coliform", "Escherichia coli associated bacterium", "Escherichia coli K-12 phage"]:
        assert match(title, "", kit) is None
    assert match("Saccharomyces cerevisiae S288C", "12450", kit) is None

    # A supplied taxonomy projects arbitrary descendants; a conflicting species ID wins over title text.
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n562\t|\t1\t|\tspecies\t|\n"
                     "99001\t|\t562\t|\tsubspecies\t|\n99002\t|\t99001\t|\tstrain\t|\n"
                     "99003\t|\t1\t|\tspecies\t|\n")
    base = tmp_path / "baseline"
    base.mkdir()
    _write_kreport(base / "S1.kreport", [])
    asm = tmp_path / "assembly"
    rows = [(f"ref{i}", acc, label, "same", "panel", {"S1": 1}, "")
            for i, (acc, label) in enumerate([("ref", t[0]) for t in titles] +
                                             [("taxid:99002", "unspecified strain"),
                                              ("taxid:99003", "Escherichia coli K-12")])]
    _write_minimal_merged_assembly(asm, ["S1"], rows, unique_by_feature={r[0]: {"S1": 1} for r in rows})
    out = tmp_path / "out"
    assert zymo_decomposition.main(["--baseline", str(base), "--baseline-format", "kraken2",
                                    "--assembly", str(asm), "--nodes", str(nodes), "-o", str(out)]) == 0
    scores = pd.read_csv(out / "zymo_species_decomposition.tsv", sep="\t").set_index("kit_species")
    for _, species in titles:
        assert scores.loc[species, "recovery_stage"] == "assembly_recovered"
    for col in ["assembly_merged_count", "assembly_unique_count"]:
        assert scores.loc["Escherichia coli", col] == 2
    assert pd.read_csv(out / "zymo_extra_candidates.tsv", sep="\t")["taxon_id"].tolist() == [99003]


def test_zymo_reference_titles_with_strain_designations_match_only_kit_species():
    kit = {sp.lower(): sp for sp in zymo_decomposition.CANONICAL_ZYMO_SPECIES}
    match = zymo_decomposition._match_kit_species
    for title, expected in [
        ("Listeria monocytogenes EGD-e chromosome, complete genome", "Listeria monocytogenes"),
        ("Limosilactobacillus fermentum IFO 3956 DNA, complete genome", "Limosilactobacillus fermentum"),
        ("Lactobacillus fermentum IFO 3956", "Limosilactobacillus fermentum"),
        ("Escherichia coli O157:H7 str. Sakai", "Escherichia coli"),
        ("Escherichia coli B str. REL606", "Escherichia coli"),
    ]:
        assert match(title, "", kit) == expected
    for title in [
        "Escherichia coli phage T4", "Escherichia coli O157:H7 phage", "Saccharomyces cerevisiae virus L-A",
        "Saccharomyces cerevisiae x Saccharomyces kudriavzevii", "Bacillus subtilis group",
        "Bacillus subtilis Group", "Saccharomyces cerevisiae Saccharomyces paradoxus hybrid",
        "Escherichia coli-like", "Saccharomyces cerevisiae S288C-like", "Escherichia coli K-12-like (protein only)",
    ]:
        assert match(title, "", kit) is None


def test_zymo_issue13_report_suffix_and_stage_sample_reconciliation(tmp_path):
    # Part A: .report and .report.gz strip cleanly in _parse_sample_mapping (both dir and list inputs)
    assert list(zymo_decomposition._parse_sample_mapping(["/tmp/S1.report", "/tmp/S2.report.gz"], "kraken2")) == ["S1", "S2"]
    assert list(zymo_decomposition._parse_sample_mapping(["/tmp/S1.kraken2.report", "/tmp/S2.txt"], "kraken2")) == ["S1", "S2"]

    base_dir = tmp_path / "base_reports"
    exp_dir = tmp_path / "exp_reports"
    base_dir.mkdir()
    exp_dir.mkdir()
    _write_kreport(base_dir / "S1.report", [("1423", "Bacillus subtilis", 50)])
    # Also verify gzipped .report.gz works via directory discovery
    with gzip.open(exp_dir / "S1.report.gz", "wt") as gz:
        gz.write(
            "10.00\t10\t10\tU\t0\tunclassified\n"
            "90.00\t90\t0\tR\t1\troot\n"
            "50.00\t50\t50\tS\t1423\t  Bacillus subtilis\n"
            "40.00\t40\t40\tS\t4932\t  Saccharomyces cerevisiae\n"
        )
    asm_dir = tmp_path / "asm" / "merged"
    _write_minimal_merged_assembly(
        asm_dir,
        ["S1"],
        [
            ("t|1423|S", "1423", "Bacillus subtilis", "taxon", "background", {"S1": 50.0}, "Bacteria;Bacillus subtilis"),
            ("t|4932|S", "4932", "Saccharomyces cerevisiae", "taxon", "background", {"S1": 40.0}, "Fungi;Saccharomyces cerevisiae"),
            ("t|5207|S", "5207", "Cryptococcus neoformans", "taxon", "background", {"S1": 10.0}, "Fungi;Cryptococcus neoformans"),
        ],
        total_reads_by_sample={"S1": 100},
    )
    res = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2",
        expanded_db=exp_dir, expanded_format="kraken2",
        assembly=asm_dir, outdir=tmp_path / "out_ok",
    )
    assert list(res["summary"]["sample"]) == ["S1"]
    sp = res["species"].set_index("kit_species")
    assert sp.loc["Bacillus subtilis", "recovery_stage"] == "baseline_detected"
    assert sp.loc["Saccharomyces cerevisiae", "recovery_stage"] == "db_expansion_only"
    assert sp.loc["Cryptococcus neoformans", "recovery_stage"] == "assembly_recovered"
    # No unique_counts.tsv was written -> NA rather than fake 0.0
    assert pd.isna(sp.loc["Cryptococcus neoformans", "assembly_unique_count"])

    # Part B: Mismatched stage samples (baseline has 'even' only, assembly has 'log' only) must raise ValueError
    base_only_even = tmp_path / "base_even"
    base_only_even.mkdir()
    _write_kreport(base_only_even / "even.report", [("1423", "Bacillus subtilis", 50)])
    asm_only_log = tmp_path / "asm_log" / "merged"
    _write_minimal_merged_assembly(
        asm_only_log,
        ["log"],
        [("t|5207|S", "5207", "Cryptococcus neoformans", "taxon", "background", {"log": 25.0}, "Fungi;Cryptococcus neoformans")],
        total_reads_by_sample={"log": 100},
    )
    with pytest.raises(ValueError, match="Sample mismatch"):
        zymo_decomposition.decompose_zymo(
            baseline=base_only_even, baseline_format="kraken2",
            assembly=asm_only_log, outdir=tmp_path / "out_mismatch",
        )
    with pytest.raises(ValueError, match="missing requested sample"):
        zymo_decomposition.decompose_zymo(
            baseline=base_only_even, baseline_format="kraken2",
            assembly=asm_only_log, samples=["even", "log"],
            outdir=tmp_path / "out_mismatch_explicit",
        )


def test_zymo_issue14_total_input_denominator_includes_unclassified(tmp_path):
    # Review scenario: 100 total input fragments, 99 unclassified, 1 yeast -> baseline_share = 0.01 (NOT 1.0)
    base_dir = tmp_path / "base"
    exp_dir = tmp_path / "exp"
    brk_dir = tmp_path / "bracken"
    asm_dir = tmp_path / "asm" / "merged"
    for d in (base_dir, exp_dir, brk_dir):
        d.mkdir(parents=True)

    (base_dir / "S1.kreport").write_text(
        "99.00\t99\t99\tU\t0\tunclassified\n"
        "1.00\t1\t0\tR\t1\troot\n"
        "1.00\t1\t1\tS\t4932\t  Saccharomyces cerevisiae\n"
    )
    (exp_dir / "S1.kreport").write_text(
        "90.00\t90\t90\tU\t0\tunclassified\n"
        "10.00\t10\t0\tR\t1\troot\n"
        "10.00\t10\t10\tS\t4932\t  Saccharomyces cerevisiae\n"
    )
    (brk_dir / "S1.S.bracken").write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Saccharomyces cerevisiae\t4932\tS\t1\t0\t1\t1.00000\n"
    )
    _write_minimal_merged_assembly(
        asm_dir,
        ["S1"],
        [
            ("t|4932|S", "4932", "Saccharomyces cerevisiae", "taxon", "background", {"S1": 10.0},
             "Eukaryota;Fungi;Saccharomyces cerevisiae"),
            ("t|1747|S", "1747", "Cutibacterium acnes", "taxon", "background", {"S1": 5.0},
             "Bacteria;Cutibacterium acnes"),
        ],
        total_reads_by_sample={"S1": 100},
    )
    exp_tsv = tmp_path / "expected.tsv"
    pd.DataFrame([
        {"species": "Saccharomyces cerevisiae", "mixture": "even", "expected_read_prop": 0.01},
    ]).to_csv(exp_tsv, sep="\t", index=False)

    res = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2",
        expanded_db=exp_dir, expanded_format="kraken2",
        assembly=asm_dir,
        external=[("brk", "bracken", brk_dir)],
        expected_tsv=exp_tsv,
        mixture_types={"S1": "even"},
        outdir=tmp_path / "out",
    )
    sp = res["species"].set_index("kit_species")
    assert sp.loc["Saccharomyces cerevisiae", "baseline_share"] == pytest.approx(0.01)
    assert sp.loc["Saccharomyces cerevisiae", "expanded_db_share"] == pytest.approx(0.10)
    assert sp.loc["Saccharomyces cerevisiae", "assembly_merged_share"] == pytest.approx(0.10)
    assert sp.loc["Saccharomyces cerevisiae", "ext_brk_share"] == pytest.approx(0.01)

    summ = res["summary"].set_index("sample")
    assert summ.loc["S1", "baseline_input_fragments"] == pytest.approx(100.0)
    assert summ.loc["S1", "expanded_db_input_fragments"] == pytest.approx(100.0)
    assert summ.loc["S1", "assembly_input_fragments"] == pytest.approx(100.0)
    assert summ.loc["S1", "ext_brk_input_fragments"] == pytest.approx(100.0)
    assert summ.loc["S1", "read_prop_l1_baseline"] == pytest.approx(0.0)
    assert summ.loc["S1", "read_prop_l1_expanded_db"] == pytest.approx(0.09)
    assert summ.loc["S1", "read_prop_l1_assembly"] == pytest.approx(0.09)
    assert summ.loc["S1", "baseline_unassigned_at_rank_fragments"] == 99
    assert summ.loc["S1", "ext_brk_unassigned_at_rank_fragments"] == 99
    assert summ.loc["S1", "assembly_unassigned_at_rank_fragments"] == 85

    extra = res["extra"]
    acnes = extra[(extra["stage"] == "assembly") & (extra["taxon_id"] == "1747")]
    assert acnes["share_of_total"].iloc[0] == pytest.approx(0.05)

    # Also verify centrifuger_quant (format 0, no unclassified column) inherits agreed input denominator (100)
    cq_dir = tmp_path / "cquant"
    cq_dir.mkdir()
    (cq_dir / "S1.quant.tsv").write_text(
        "name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
        "Saccharomyces cerevisiae\t4932\tspecies\t12000000\t1\t1\t1.0\n"
    )
    res_cq = zymo_decomposition.decompose_zymo(
        baseline=cq_dir, baseline_format="centrifuger_quant",
        assembly=asm_dir, outdir=tmp_path / "out_cq",
    )
    sp_cq = res_cq["species"].set_index("kit_species")
    assert sp_cq.loc["Saccharomyces cerevisiae", "baseline_share"] == pytest.approx(0.01)


def test_zymo_unknown_input_keeps_counts_and_leaves_all_shares_unassessed(tmp_path):
    baseline = tmp_path / "S1.quant.tsv"
    baseline.write_text("name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
                        "Saccharomyces cerevisiae\t4932\tspecies\t12000000\t1\t1\t1.0\n")
    asm = tmp_path / "assembly"
    _write_minimal_merged_assembly(asm, ["S1"], [
        ("one", "4932", "Saccharomyces cerevisiae", "taxon", "background", {"S1": 1}, ""),
        ("two", "1747", "Cutibacterium acnes", "taxon", "background", {"S1": 1}, ""),
    ])
    expected = tmp_path / "expected.tsv"
    expected.write_text("species\tmixture\texpected_read_prop\nSaccharomyces cerevisiae\teven\t0.1\n")
    res = zymo_decomposition.decompose_zymo(
        baseline=baseline, baseline_format="centrifuger_quant", assembly=asm, samples=["S1"],
        expected_tsv=expected, mixture_types={"S1": "even"},
        external=[("quant", "centrifuger_quant", baseline)], outdir=tmp_path / "out",
    )
    assert res["species"]["baseline_count"].sum() == 1
    assert res["species"][["baseline_share", "assembly_merged_share", "ext_quant_share"]].isna().all().all()
    assert res["summary"][["baseline_input_fragments", "assembly_input_fragments", "ext_quant_input_fragments",
                           "read_prop_l1_baseline", "baseline_unassigned_at_rank_fragments"]].isna().all().all()
    assert res["extra"]["share_of_total"].isna().all()


@pytest.mark.parametrize("source", ["quant_report", "quant_ledger", "unclassified_panel"])
def test_zymo_partial_ledgers_do_not_supply_full_input(tmp_path, source):
    assembly = tmp_path / "assembly"
    rows = [("one", "562", "Escherichia coli", "taxon", "background", {"S1": 1}, "")]
    _write_minimal_merged_assembly(assembly, ["S1"], rows)
    if source == "quant_report":
        baseline = tmp_path / "S1.quant.kreport"
        baseline.write_text("100.00\t1\t0\tR\t1\troot\n100.00\t1\t1\tS\t562\t  Escherichia coli\n")
        fmt = "centrifuger_quant_fmt3"
    else:
        baseline = tmp_path / "baseline"
        _write_minimal_merged_assembly(baseline, ["S1"], rows)
        (baseline / "ledger.tsv").write_text("sample\tinput_fragments\tunclassified\treport_kind\n"
                                              "S1\t1\t0\tcentrifuger-quant\n" if source == "quant_ledger" else
                                              "sample\tinput_fragments\nS1\t1\n")
        artifacts = ["counts.tsv", "features.tsv", "ledger.tsv"]
        if source == "unclassified_panel":
            manifest.seal(baseline, artifacts, {"reads_scope": "unclassified"}, name="provenance.json")
        else:
            manifest.seal(baseline, artifacts, {"step": "taxa-table"})
        fmt = "unclassified_meta"
    res = zymo_decomposition.decompose_zymo(baseline=baseline, baseline_format=fmt, assembly=assembly,
                                            samples=["S1"], outdir=tmp_path / "out")
    assert pd.isna(res["summary"].loc[0, "baseline_input_fragments"])
    assert res["species"]["baseline_share"].isna().all()


def test_zymo_conflicting_stage_totals_identify_sample_and_stages(tmp_path):
    base = tmp_path / "baseline"
    base.mkdir()
    _write_kreport(base / "S1.kreport", [("562", "Escherichia coli", 1)], total=100)
    asm = tmp_path / "assembly"
    _write_minimal_merged_assembly(asm, ["S1"], [
        ("one", "562", "Escherichia coli", "taxon", "background", {"S1": 1}, ""),
    ], total_reads_by_sample={"S1": 200})
    with pytest.raises(ValueError, match="S1.*baseline.*100.*assembly.*200"):
        zymo_decomposition.decompose_zymo(baseline=base, baseline_format="kraken2", assembly=asm,
                                          outdir=tmp_path / "out")


def test_zymo_issue15_expected_tsv_no_cross_mixture_or_unmatched_fallback(tmp_path):
    base_dir = tmp_path / "base"
    base_dir.mkdir()
    _write_kreport(base_dir / "S_log.kreport", [("562", "Escherichia coli", 80)])
    asm_dir = tmp_path / "asm" / "merged"
    _write_minimal_merged_assembly(
        asm_dir,
        ["S_log"],
        [("t|562|S", "562", "Escherichia coli", "taxon", "background", {"S_log": 80.0}, "Bacteria;Escherichia coli")],
        total_reads_by_sample={"S_log": 100},
    )
    exp_tsv = tmp_path / "expected_even_only.tsv"
    pd.DataFrame([
        {"species": "Escherichia coli", "mixture": "even", "expected_read_prop": 0.12, "expected_genome_prop": 0.12},
    ]).to_csv(exp_tsv, sep="\t", index=False)

    # S_log is mixture='log' (missing from expected.tsv): must leave expected fields and L1 as NA
    res_log = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2",
        assembly=asm_dir, expected_tsv=exp_tsv,
        mixture_types={"S_log": "log"}, outdir=tmp_path / "out_log",
    )
    assert pd.isna(res_log["summary"].loc[0, "read_prop_l1_baseline"])
    assert pd.isna(res_log["summary"].loc[0, "read_prop_l1_assembly"])
    assert res_log["species"]["expected_read_prop"].isna().all()
    assert res_log["species"]["expected_genome_prop"].isna().all()

    res_case = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2", assembly=asm_dir, expected_tsv=exp_tsv,
        mixture_types={"S_log": " Even "}, outdir=tmp_path / "out_case",
    )
    assert res_case["summary"].loc[0, "read_prop_l1_baseline"] == pytest.approx(0.68)

    # Without --mixtures, mixture='even' rows also must NOT be guessed for an untyped sample
    res_nomix = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2",
        assembly=asm_dir, expected_tsv=exp_tsv,
        outdir=tmp_path / "out_nomix",
    )
    assert pd.isna(res_nomix["summary"].loc[0, "read_prop_l1_baseline"])
    assert res_nomix["species"]["expected_read_prop"].isna().all()

    # Ambiguous duplicate mixture rows for the same species also stay NA instead of picking iloc[0]
    dup_tsv = tmp_path / "expected_dup.tsv"
    pd.DataFrame([
        {"species": "Escherichia coli", "mixture": "log", "expected_read_prop": 0.12},
        {"species": "Escherichia coli", "mixture": "log", "expected_read_prop": 0.25},
    ]).to_csv(dup_tsv, sep="\t", index=False)
    res_dup = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2",
        assembly=asm_dir, expected_tsv=dup_tsv,
        mixture_types={"S_log": "log"}, outdir=tmp_path / "out_dup",
    )
    assert pd.isna(res_dup["summary"].loc[0, "read_prop_l1_baseline"])
    assert res_dup["species"]["expected_read_prop"].isna().all()


def test_zymo_expected_table_needs_sample_or_mixture_key(tmp_path, caplog):
    base_dir = tmp_path / "base"
    base_dir.mkdir()
    _write_kreport(base_dir / "S_log.kreport", [("562", "Escherichia coli", 80)])
    asm_dir = tmp_path / "asm" / "merged"
    _write_minimal_merged_assembly(
        asm_dir, ["S_log"],
        [("t|562|S", "562", "Escherichia coli", "taxon", "background", {"S_log": 80.0}, "Bacteria;Escherichia coli")],
        total_reads_by_sample={"S_log": 100},
    )

    def run(tag, rows, mixtures):
        exp_tsv = tmp_path / f"expected_{tag}.tsv"
        pd.DataFrame(rows).to_csv(exp_tsv, sep="\t", index=False)
        return zymo_decomposition.decompose_zymo(
            baseline=base_dir, baseline_format="kraken2", assembly=asm_dir, expected_tsv=exp_tsv,
            mixture_types=mixtures, outdir=tmp_path / f"out_{tag}",
        )

    # A truth table with neither key cannot be assigned to any sample.
    for mixtures in ({"S_log": "log"}, None):
        with pytest.raises(ValueError, match="'sample' or 'mixture'"):
            run("nokey", [{"species": "Escherichia coli", "expected_read_prop": 0.12}], mixtures)
    assert not (tmp_path / "out_nokey" / "MANIFEST.json").exists()

    # Blank keys are not a match either: the row stays unapplied and the sample is reported.
    for tag, rows in [
        ("blank_sample", [{"species": "Escherichia coli", "sample": "", "expected_read_prop": 0.12}]),
        ("blank_mixture", [{"species": "Escherichia coli", "mixture": "", "expected_read_prop": 0.12}]),
    ]:
        caplog.clear()
        with caplog.at_level("WARNING", logger="unclassified_meta"):
            res = run(tag, rows, None)
        assert res["species"]["expected_read_prop"].isna().all()
        assert pd.isna(res["summary"].loc[0, "read_prop_l1_baseline"])
        assert "S_log" in caplog.text and "expected" in caplog.text
        assert "No expected composition row matched: S_log" in Path(res["report_md"]).read_text()

    # A truth mixture differing only in case still matches, and a sample key matches without --mixtures.
    caplog.clear()
    with caplog.at_level("WARNING", logger="unclassified_meta"):
        res_case = run("case", [{"species": "Escherichia coli", "mixture": "Log", "expected_read_prop": 0.12}],
                       {"S_log": "log"})
    assert res_case["summary"].loc[0, "read_prop_l1_baseline"] == pytest.approx(0.68)
    assert "No expected composition row matched" not in caplog.text
    res_sample = run("sample", [{"species": "Escherichia coli", "sample": "S_log", "expected_read_prop": 0.12}], None)
    assert res_sample["summary"].loc[0, "read_prop_l1_baseline"] == pytest.approx(0.68)


def test_zymo_issue26_membership_missing_error_and_builtin_fallback_warning(tmp_path, monkeypatch):
    # Explicit missing --membership must fail fast with FileNotFoundError
    with pytest.raises(FileNotFoundError, match="membership"):
        zymo_decomposition.load_membership(tmp_path / "does_not_exist.tsv")

    base_dir = tmp_path / "base"
    base_dir.mkdir()
    _write_kreport(base_dir / "S1.kreport", [("1423", "Bacillus subtilis", 50)])
    asm_dir = tmp_path / "asm" / "merged"
    _write_minimal_merged_assembly(
        asm_dir,
        ["S1"],
        [("t|1423|S", "1423", "Bacillus subtilis", "taxon", "background", {"S1": 50.0}, "Bacteria;Bacillus subtilis")],
        total_reads_by_sample={"S1": 100},
    )

    with pytest.raises(FileNotFoundError):
        zymo_decomposition.decompose_zymo(
            baseline=base_dir, baseline_format="kraken2",
            assembly=asm_dir, membership_tsv=tmp_path / "missing_membership.tsv",
            outdir=tmp_path / "out_fail",
        )

    # Missing default membership file triggers builtin fallback + explicit provenance warning
    monkeypatch.setattr(zymo_decomposition, "DEFAULT_MEMBERSHIP", tmp_path / "missing_default_membership.tsv")
    out_fb = tmp_path / "out_fallback"
    res = zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2",
        assembly=asm_dir, outdir=out_fb,
    )
    expected_src = zymo_decomposition.BUILTIN_FALLBACK_SOURCE
    assert res["membership_source"] == expected_src
    summ = pd.read_csv(out_fb / "zymo_summary.tsv", sep="\t")
    assert summ.loc[0, "membership_source"] == expected_src
    report_txt = (out_fb / "zymo_report.md").read_text()
    assert expected_src in report_txt
    assert "Warning:" in report_txt
    mf = manifest.verify(out_fb)
    assert mf["membership_source"] == expected_src


def test_unclassified_and_higher_rank_residual_preserved_in_pred_prop_and_prop_l1(tmp_path):
    # Spec (c).1: 100 true microbial pairs (50 species A + 50 species B).
    # When LCA leaves 98 pairs unresolved at genus and assigns 1 A + 1 B, pred_prop must be 0.01, 0.01
    # (0.98 unassigned residual) and prop_l1 = |0.01 - 0.5| + |0.01 - 0.5| = 0.98 (not 0.0!).
    truth_p = tmp_path / "truth.tsv"
    pd.DataFrame([
        {"sample": "S1", "taxon_id": "562", "taxon_name": "Escherichia coli", "rank": "S",
         "db_status": "in_db", "sister_taxid": "564", "true_read_pairs": 50, "true_prop_microbial": 0.5},
        {"sample": "S1", "taxon_id": "564", "taxon_name": "Escherichia fergusonii", "rank": "S",
         "db_status": "in_db", "sister_taxid": "562", "true_read_pairs": 50, "true_prop_microbial": 0.5},
    ]).to_csv(truth_p, sep="\t", index=False)
    ctx = adapters.load_truth_context(truth_p)

    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "2\t|\t1\t|\tsuperkingdom\t|\n"
        "561\t|\t2\t|\tgenus\t|\n"
        "562\t|\t561\t|\tspecies\t|\n"
        "564\t|\t561\t|\tspecies\t|\n"
        "1423\t|\t2\t|\tspecies\t|\n"
    )
    names.write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n"
        "561\t|\tEscherichia\t|\t\t|\tscientific name\t|\n"
        "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n"
        "564\t|\tEscherichia fergusonii\t|\t\t|\tscientific name\t|\n"
        "1423\t|\tBacillus subtilis\t|\t\t|\tscientific name\t|\n"
    )
    cfr = tmp_path / "S1.cfr.tsv"
    cfr_lines = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches",
                 "r_a\ts1\t562\t500\t0\t80\t150\t1",
                 "r_b\ts2\t564\t500\t0\t80\t150\t1"]
    for i in range(98):
        cfr_lines.append(f"r_amb_{i}\ts1\t562\t500\t500\t80\t150\t2")
        cfr_lines.append(f"r_amb_{i}\ts2\t564\t500\t0\t80\t150\t2")
    cfr.write_text("\n".join(cfr_lines) + "\n")

    lca_prof = adapters.parse_centrifuger_per_read({"S1": cfr}, nodes, names, rank="S", mode="lca", truth_ctx=ctx)
    assert lca_prof.sample_totals == {"S1": 100.0}
    assert lca_prof.proportions.loc["562", "S1"] == pytest.approx(0.01)
    assert lca_prof.proportions.loc["564", "S1"] == pytest.approx(0.01)

    _, ps_lca, pt_lca = score_benchmark.score_profile(lca_prof, ctx)
    assert ps_lca.loc[0, "count_rel_l1"] == pytest.approx(0.98)
    assert ps_lca.loc[0, "prop_l1"] == pytest.approx(0.98)
    pt_idx = pt_lca.set_index("feature_key")
    assert pt_idx.loc["562", "pred_prop"] == pytest.approx(0.01)
    assert pt_idx.loc["564", "pred_prop"] == pytest.approx(0.01)

    # Even-split assigns all 100 reads accurately (50 + 50) -> denom=100, pred_prop=0.5/0.5, prop_l1=0.0
    even_prof = adapters.parse_centrifuger_per_read({"S1": cfr}, nodes, names, rank="S", mode="even_split", truth_ctx=ctx)
    _, ps_even, _ = score_benchmark.score_profile(even_prof, ctx)
    assert ps_even.loc[0, "prop_l1"] == pytest.approx(0.0)

    # Kraken2 with 95 unclassified + 1 A + 1 B + 3 false-positive species 1423 -> prop_l1 = 0.98 + 0.03 = 1.01
    krep = tmp_path / "S1.kreport"
    _write_kreport(krep, [("562", "Escherichia coli", 1), ("564", "Escherichia fergusonii", 1),
                          ("1423", "Bacillus subtilis", 3)], total=100)
    k2_prof = adapters.parse_kraken2_reports({"S1": krep}, rank="S", truth_ctx=ctx)
    assert k2_prof.sample_totals == {"S1": 100.0}
    _, ps_k2, _ = score_benchmark.score_profile(k2_prof, ctx)
    assert ps_k2.loc[0, "prop_l1"] == pytest.approx(1.01)

    # Bracken table without unclassified rows still aligns onto the 100-fragment truth microbial denominator
    brk = tmp_path / "S1.bracken"
    brk.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Escherichia coli\t562\tS\t1\t0\t1\t0.5\n"
        "Escherichia fergusonii\t564\tS\t1\t0\t1\t0.5\n"
    )
    brk_prof = adapters.parse_bracken({"S1": brk}, rank="S", truth_ctx=ctx)
    _, ps_brk, _ = score_benchmark.score_profile(brk_prof, ctx)
    assert ps_brk.loc[0, "prop_l1"] == pytest.approx(0.98)

    # MetaPhlAn4 proportion-only profile is a microbial-composition profiler (counts=None):
    # adapter preserves raw reported 0.01, 0.01 proportions, while scorer leaves total-input prop_* as NA
    # and evaluates within-microbial composition_l1 (= 0.0 since 0.01:0.01 matches 0.5:0.5).
    mpa = tmp_path / "S1.mpa.txt"
    mpa.write_text(
        "#mpa_vJun23\n"
        "#clade_name\tNCBI_tax_id\trelative_abundance\n"
        "UNCLASSIFIED\t-1\t98.0\n"
        "k__Bacteria|g__Escherichia|s__Escherichia_coli\t2|561|562\t1.0\n"
        "k__Bacteria|g__Escherichia|s__Escherichia_fergusonii\t2|561|564\t1.0\n"
    )
    mpa_prof = adapters.parse_metaphlan4({"S1": mpa}, rank="S", truth_ctx=ctx)
    assert mpa_prof.counts is None
    assert mpa_prof.proportion_scale == "microbial_composition"
    assert mpa_prof.proportions["S1"].sum() == pytest.approx(0.02)
    _, ps_mpa, _ = score_benchmark.score_profile(mpa_prof, ctx)
    assert pd.isna(ps_mpa.loc[0, "prop_l1"])
    assert ps_mpa.loc[0, "composition_l1"] == pytest.approx(0.0)

    # An explicit total-input proportion profile (proportion_scale='total_input') preserves prop_l1=0.98
    tot_prop_prof = adapters.MethodProfile(
        method="total_input_props",
        rank="S",
        samples=["S1"],
        counts=None,
        proportions=mpa_prof.proportions.copy(),
        feature_meta=mpa_prof.feature_meta.copy(),
        proportion_scale="total_input",
    )
    _, ps_tot_prop, _ = score_benchmark.score_profile(tot_prop_prof, ctx)
    assert ps_tot_prop.loc[0, "prop_l1"] == pytest.approx(0.98)


def test_metagenomics_eval_producer_seals_and_consumer_manifest_checks(tmp_path):
    # 1. score_benchmark.score_multiple seals outdir with marker + MANIFEST.json
    truth_p = tmp_path / "truth.tsv"
    pd.DataFrame([
        {"sample": "S1", "taxon_id": "562", "taxon_name": "Escherichia coli", "rank": "S",
         "db_status": "in_db", "sister_taxid": "", "true_read_pairs": 10, "true_prop_microbial": 1.0},
    ]).to_csv(truth_p, sep="\t", index=False)
    ctx = adapters.load_truth_context(truth_p)
    krep = tmp_path / "S1.kreport"
    _write_kreport(krep, [("562", "Escherichia coli", 10)], total=10)
    prof = adapters.parse_kraken2_reports({"S1": krep}, rank="S", truth_ctx=ctx)

    scores_dir = tmp_path / "scores_sealed"
    score_benchmark.score_multiple([prof], ctx, outdir=scores_dir)
    assert (scores_dir / manifest.MARKER).is_file()
    rec_sb = manifest.verify(
        scores_dir,
        required=("benchmark_summary.tsv", "benchmark_per_sample.tsv", "benchmark_per_taxon.tsv", "benchmark_report.md"),
    )
    assert rec_sb["step"] == "score-benchmark"
    manifest.verify_consumed([scores_dir / "benchmark_summary.tsv", scores_dir / "benchmark_per_taxon.tsv"])

    # Tampering with benchmark_per_taxon.tsv must fail verify_consumed
    (scores_dir / "benchmark_per_taxon.tsv").write_text("tampered\n")
    with pytest.raises(manifest.ManifestError):
        manifest.verify_consumed([scores_dir / "benchmark_per_taxon.tsv"])

    # 2. zymo_decomposition writes generation marker via manifest.begin and verifies 04_ptx / unique_counts / reconciliation
    base_dir = tmp_path / "z_base"
    base_dir.mkdir()
    _write_kreport(base_dir / "S1.kreport", [("562", "Escherichia coli", 10)], total=10)

    full_root = tmp_path / "full_run"
    merged_dir = full_root / "04_taxa_S_em" / "merged"
    _write_minimal_merged_assembly(
        merged_dir,
        ["S1"],
        [("t|562|S", "562", "Escherichia coli", "taxon", "background", {"S1": 10.0}, "Bacteria;Escherichia coli")],
        total_reads_by_sample={"S1": 10},
        unique_by_feature={"t|562|S": {"S1": 10.0}},
    )
    z_out = tmp_path / "zymo_sealed"
    zymo_decomposition.decompose_zymo(
        baseline=base_dir, baseline_format="kraken2", assembly=full_root, outdir=z_out,
    )
    assert (z_out / manifest.MARKER).read_text().strip() == "zymo-decomposition"
    manifest.verify_consumed([z_out / "zymo_summary.tsv"])
    # Simulated interrupted rerun (marker remains, MANIFEST.json removed) must be refused by verify_consumed
    manifest.invalidate(z_out)
    with pytest.raises(manifest.ManifestError):
        manifest.verify_consumed([z_out / "zymo_summary.tsv"])

    # Unsealed extra unique_counts.tsv dropped into a sealed merged folder must be rejected
    merged_no_uniq = tmp_path / "asm_no_uniq" / "merged"
    _write_minimal_merged_assembly(
        merged_no_uniq,
        ["S1"],
        [("t|562|S", "562", "Escherichia coli", "taxon", "background", {"S1": 10.0}, "Bacteria;Escherichia coli")],
        total_reads_by_sample={"S1": 10},
    )
    (merged_no_uniq / "unique_counts.tsv").write_text("feature_id\tS1\nt|562|S\t10\n")
    with pytest.raises(manifest.ManifestError):
        zymo_decomposition.decompose_zymo(
            baseline=base_dir, baseline_format="kraken2", assembly=merged_no_uniq, outdir=tmp_path / "z_bad_uniq",
        )

    # Generated 04_ptx with corrupted/unsealed panel_taxonomy.tsv must be rejected by both decompose_zymo and adapters
    ptx_dir = full_root / "04_ptx"
    manifest.begin(ptx_dir, "panel-taxonomy")
    (ptx_dir / "panel_taxonomy.tsv").write_text("feature_id\tmean_hit_cover\nt|562|S\t0.9\n")
    with pytest.raises(manifest.ManifestError):
        zymo_decomposition.decompose_zymo(
            baseline=base_dir, baseline_format="kraken2", assembly=full_root, outdir=tmp_path / "z_bad_ptx",
        )
    with pytest.raises(manifest.ManifestError):
        adapters.parse_unclassified_meta(full_root, rank="S", verify_manifests=True)
    manifest.seal(ptx_dir, ["panel_taxonomy.tsv"], {"step": "panel-taxonomy"})

    # 3. adapters.parse_unclassified_meta verifies 04_panel, 04_ptx, 01_preprocess, 03_run when generated
    for sub_name, fname, content, mf_name in [
        ("01_preprocess", "preprocess_summary.tsv", "sample\tclean_reads\nS1\t10\n", manifest.NAME),
        ("03_run", "contigs/contigs.fa", ">c1\n" + "ACGT" * 100 + "\n", manifest.NAME),
        ("04_panel", "panel.fa", ">p1\n" + "ACGT" * 100 + "\n", "provenance.json"),
    ]:
        sdir = full_root / sub_name
        manifest.begin(sdir, sub_name)
        fpath = sdir / fname
        fpath.parent.mkdir(parents=True, exist_ok=True)
        fpath.write_text(content)
        if sub_name == "04_panel":
            (sdir / "seq2feature.tsv").write_text("sequence\tkind\tfeature_or_decoy\np1\ttarget\tt|562|S\n")
            arts = [fname, "seq2feature.tsv"]
        else:
            arts = [fname]
        # Before sealing: interrupted generation must raise ManifestError
        with pytest.raises(manifest.ManifestError):
            adapters.parse_unclassified_meta(full_root, rank="S", verify_manifests=True)
        manifest.seal(sdir, arts, {"step": sub_name}, name=mf_name)

    # Once all generated stage folders are properly sealed, parse_unclassified_meta succeeds
    um_prof = adapters.parse_unclassified_meta(full_root, rank="S", verify_manifests=True)
    assert um_prof.counts.loc["562", "S1"] == pytest.approx(10.0)


def test_easymetagenome_compare_sbatch_shared_clean_fastq_and_bracken_names(tmp_path):
    import os
    import subprocess

    sbatch_path = Path(__file__).resolve().parents[1] / "benchmarks" / "metagenomics_eval" / "easymetagenome_compare.sbatch"
    syntax = subprocess.run(["bash", "-n", str(sbatch_path)], capture_output=True, text=True)
    assert syntax.returncode == 0, syntax.stderr

    # Build two raw FASTQ pairs in non-alphabetical samplesheet order (S_B then S_A)
    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    for s, n_pairs in [("S_B", 4), ("S_A", 2)]:
        for mate in (1, 2):
            lines = []
            for i in range(n_pairs):
                lines.extend([f"@{s}_r{i}/{mate}", "ACGT" * 20, "+", "IIII" * 20])
            (raw_dir / f"{s}_raw_{mate}.fastq").write_text("\n".join(lines) + "\n")

    samplesheet = tmp_path / "samples.tsv"
    samplesheet.write_text(
        "sample\tr1\tr2\n"
        f"S_B\t{raw_dir / 'S_B_raw_1.fastq'}\t{raw_dir / 'S_B_raw_2.fastq'}\n"
        f"S_A\t{raw_dir / 'S_A_raw_1.fastq'}\t{raw_dir / 'S_A_raw_2.fastq'}\n"
    )

    truth_tsv = tmp_path / "truth.tsv"
    pd.DataFrame([
        {"sample": "S_B", "taxon_id": "562", "taxon_name": "Escherichia coli", "rank": "S",
         "db_status": "in_db", "sister_taxid": "", "true_read_pairs": 4, "true_prop_microbial": 1.0},
        {"sample": "S_A", "taxon_id": "1423", "taxon_name": "Bacillus subtilis", "rank": "S",
         "db_status": "in_db", "sister_taxid": "", "true_read_pairs": 2, "true_prop_microbial": 1.0},
    ]).to_csv(truth_tsv, sep="\t", index=False)

    # Stub external binaries in mock_bin so we execute easymetagenome_compare.sbatch end-to-end
    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    log_inputs = tmp_path / "tool_inputs.log"

    def _write_exec(name: str, body: str) -> None:
        p = mock_bin / name
        p.write_text(body)
        p.chmod(0o755)

    # fastp stub used by unclassified-meta preprocess: copies input FASTQ to output (supporting .gz)
    _write_exec(
        "fastp",
        f"#!{sys.executable}\n"
        "import gzip, shutil, sys\n"
        "args = sys.argv[1:]\n"
        "def get(flag):\n"
        "    return args[args.index(flag) + 1] if flag in args else None\n"
        "for inf, outf in [(get('-i'), get('-o')), (get('-I'), get('-O'))]:\n"
        "    if inf and outf:\n"
        "        data = gzip.open(inf, 'rb').read() if inf.endswith('.gz') else open(inf, 'rb').read()\n"
        "        if outf.endswith('.gz'):\n"
        "            with gzip.open(outf, 'wb') as fh: fh.write(data)\n"
        "        else:\n"
        "            with open(outf, 'wb') as fh: fh.write(data)\n"
        "for jf in ('-j', '-h'):\n"
        "    p = get(jf)\n"
        "    if p: open(p, 'w').write('{}')\n",
    )

    # kraken2 stub: logs input FASTQ paths and writes .kreport + .kraken2 matching truth
    _write_exec(
        "kraken2",
        f"#!{sys.executable}\n"
        "from pathlib import Path\n"
        "import sys\n"
        "args = sys.argv[1:]\n"
        "rep = Path(args[args.index('--report') + 1])\n"
        "out = Path(args[args.index('--output') + 1])\n"
        "fqs = [a for a in args[-2:]]\n"
        f"with open({str(log_inputs)!r}, 'a') as lf:\n"
        "    lf.write('kraken2\\t' + '\\t'.join(fqs) + '\\n')\n"
        "sample = rep.stem\n"
        "out.write_text('')\n"
        "if sample == 'S_B':\n"
        "    rep.write_text('0.00\\t0\\t0\\tU\\t0\\tunclassified\\n100.00\\t4\\t0\\tR\\t1\\troot\\n100.00\\t4\\t4\\tS\\t562\\t  Escherichia coli\\n')\n"
        "else:\n"
        "    rep.write_text('0.00\\t0\\t0\\tU\\t0\\tunclassified\\n100.00\\t2\\t0\\tR\\t1\\troot\\n100.00\\t2\\t2\\tS\\t1423\\t  Bacillus subtilis\\n')\n",
    )

    # bracken stub
    _write_exec(
        "bracken",
        f"#!{sys.executable}\n"
        "from pathlib import Path\n"
        "import sys\n"
        "args = sys.argv[1:]\n"
        "out = Path(args[args.index('-o') + 1])\n"
        "sample = out.name.split('.')[0]\n"
        "hdr = 'name\\ttaxonomy_id\\ttaxonomy_lvl\\tkraken_assigned_reads\\tadded_reads\\tnew_est_reads\\tfraction_total_reads\\n'\n"
        "if sample == 'S_B':\n"
        "    out.write_text(hdr + 'Escherichia coli\\t562\\tS\\t4\\t0\\t4\\t1.00000\\n')\n"
        "else:\n"
        "    out.write_text(hdr + 'Bacillus subtilis\\t1423\\tS\\t2\\t0\\t2\\t1.00000\\n')\n",
    )

    # Authentic combine_bracken_outputs.py behavior: uses basename(f) unless --names is given in matching order
    _write_exec(
        "combine_bracken_outputs.py",
        f"#!{sys.executable}\n"
        "import argparse, os\n"
        "import pandas as pd\n"
        "ap = argparse.ArgumentParser()\n"
        "ap.add_argument('--files', nargs='+', required=True)\n"
        "ap.add_argument('--names', default=None)\n"
        "ap.add_argument('-o', '--output', required=True)\n"
        "args = ap.parse_args()\n"
        "names = args.names.split(',') if args.names else [os.path.basename(f) for f in args.files]\n"
        "assert len(names) == len(args.files), (names, args.files)\n"
        "rows = {}\n"
        "for nm, fp in zip(names, args.files):\n"
        "    df = pd.read_csv(fp, sep='\\t', dtype={'taxonomy_id': str})\n"
        "    for r in df.itertuples(index=False):\n"
        "        key = (r.name, r.taxonomy_id, r.taxonomy_lvl)\n"
        "        rows.setdefault(key, {})[nm] = (int(r.new_est_reads), float(r.fraction_total_reads))\n"
        "out_rows = []\n"
        "for (tname, tid, lvl), smap in rows.items():\n"
        "    rec = {'name': tname, 'taxonomy_id': tid, 'taxonomy_lvl': lvl}\n"
        "    for nm in names:\n"
        "        n_val, f_val = smap.get(nm, (0, 0.0))\n"
        "        rec[f'{nm}_num'] = n_val\n"
        "        rec[f'{nm}_frac'] = f_val\n"
        "    out_rows.append(rec)\n"
        "pd.DataFrame(out_rows).to_csv(args.output, sep='\\t', index=False)\n",
    )

    # metaphlan & megahit stubs logging input FASTQs so we verify shared cleaned FASTQ is passed
    _write_exec(
        "metaphlan",
        f"#!{sys.executable}\n"
        "from pathlib import Path\n"
        "import sys\n"
        "args = sys.argv[1:]\n"
        f"with open({str(log_inputs)!r}, 'a') as lf:\n"
        "    lf.write('metaphlan\\t' + args[0] + '\\n')\n"
        "out = Path(args[args.index('-o') + 1])\n"
        "sample = out.name.removesuffix('_profile.txt')\n"
        "sp = 'k__Bacteria|g__Escherichia|s__Escherichia_coli\\t2|561|562\\t100.0' if sample == 'S_B' else 'k__Bacteria|g__Bacillus|s__Bacillus_subtilis\\t2|1386|1423\\t100.0'\n"
        "out.write_text('#mpa_vJun23\\n#clade_name\\tNCBI_tax_id\\trelative_abundance\\nUNCLASSIFIED\\t-1\\t0.0\\n' + sp + '\\n')\n",
    )
    _write_exec(
        "merge_metaphlan_tables.py",
        f"#!{sys.executable}\n"
        "from pathlib import Path\n"
        "import sys\n"
        "import os\n"
        "files = [Path(f) for f in sys.argv[1:]]\n"
        "# upstream merge_metaphlan_tables.py column naming\n"
        "samples = [os.path.splitext(os.path.basename(f))[0].replace('_profile', '') for f in files]\n"
        "print('#mpa_vJun23')\n"
        "print('clade_name\\tclade_taxid\\t' + '\\t'.join(samples))\n"
        "print('UNCLASSIFIED\\t-1\\t' + '\\t'.join('0.0' for _ in samples))\n"
        "print('k__Bacteria|g__Escherichia|s__Escherichia_coli\\t2|561|562\\t' + '\\t'.join('100.0' if s == 'S_B' else '0.0' for s in samples))\n"
        "print('k__Bacteria|g__Bacillus|s__Bacillus_subtilis\\t2|1386|1423\\t' + '\\t'.join('100.0' if s == 'S_A' else '0.0' for s in samples))\n",
    )
    _write_exec(
        "megahit",
        f"#!{sys.executable}\n"
        "from pathlib import Path\n"
        "import sys\n"
        "args = sys.argv[1:]\n"
        f"with open({str(log_inputs)!r}, 'a') as lf:\n"
        "    lf.write('megahit\\t' + args[args.index('-1') + 1] + '\\n')\n"
        "od = Path(args[args.index('-o') + 1])\n"
        "od.mkdir(parents=True, exist_ok=True)\n"
        "(od / 'final.contigs.fa').write_text('>k141_1\\n' + 'ACGT' * 100 + '\\n')\n",
    )

    k2_db = tmp_path / "k2_db"
    k2_db.mkdir()
    (k2_db / "database150mers.kmer_distrib").write_text("stub\n")
    mpa_db = tmp_path / "mpa_db"
    mpa_db.mkdir()
    outdir = tmp_path / "sbatch_out"

    env = os.environ.copy()
    py_bin = str(Path(sys.executable).parent)
    # The sbatch requires a sealed code copy (non-empty COMMIT, no deployment lock).
    code_dir = tmp_path / "code_copy"
    code_dir.mkdir()
    for sub in ("src", "benchmarks"):
        (code_dir / sub).symlink_to(ROOT / sub)
    (code_dir / "COMMIT").write_text("test\n")
    env.update({
        "CODE_DIR": str(code_dir),
        "SAMPLESHEET": str(samplesheet),
        "OUTDIR": str(outdir),
        "MODE": "dna",
        "DOMAIN": "environment",
        "THREADS": "1",
        "KRAKEN2_DB": str(k2_db),
        "METAPHLAN_DB": str(mpa_db),
        "TRUTH_TSV": str(truth_tsv),
        "RANK": "S",
        "UM_BIN": f"{mock_bin}:{py_bin}",
        "EASY_BIN": str(mock_bin),
    })
    env.pop("KNEADDATA_DB", None)
    env.pop("CENTRIFUGER_DB", None)

    run = subprocess.run(["bash", str(sbatch_path)], env=env, capture_output=True, text=True)
    assert run.returncode == 0, f"STDOUT:\n{run.stdout}\nSTDERR:\n{run.stderr}"

    # 1. Verify shared Stage 1 cleaned FASTQs (NOT raw FASTQs) were fed into Kraken2, MetaPhlAn4, and MEGAHIT
    logged = log_inputs.read_text().strip().splitlines()
    assert len(logged) >= 5
    for line in logged:
        assert "01_preprocess/clean_reads" in line, f"Tool received uncleaned FASTQ instead of shared clean_reads: {line}"
        assert "_raw_" not in line

    # 2. Verify combine_bracken_outputs.py received --names in exact matching sample order -> <sample>_num columns
    comb_df = pd.read_csv(outdir / "easy_metagenome" / "bracken" / "combined_S.tsv", sep="\t", dtype={"taxonomy_id": str})
    assert {"S_B_num", "S_B_frac", "S_A_num", "S_A_frac"} <= set(comb_df.columns)
    by_tid = comb_df.set_index("taxonomy_id")
    assert by_tid.loc["562", "S_B_num"] == 4
    assert by_tid.loc["562", "S_A_num"] == 0
    assert by_tid.loc["1423", "S_A_num"] == 2
    assert by_tid.loc["1423", "S_B_num"] == 0

    # 3. Verify unified scoring succeeded and sealed comparison_results
    summ = pd.read_csv(outdir / "comparison_results" / "benchmark_summary.tsv", sep="\t").set_index("method")
    for m in ("EasyMetagenome_Kraken2", "EasyMetagenome_Bracken"):
        assert summ.loc[m, "prop_l1"] == pytest.approx(0.0)
        assert summ.loc[m, "composition_l1"] == pytest.approx(0.0)
    assert pd.isna(summ.loc["EasyMetagenome_MetaPhlAn4", "prop_l1"])
    assert summ.loc["EasyMetagenome_MetaPhlAn4", "composition_l1"] == pytest.approx(0.0)
    manifest.verify_consumed([outdir / "comparison_results" / "benchmark_summary.tsv"])


def test_kmer_matcher_sums_hit_length_across_mates_and_strain_blocks_for_panel_min_cover(tmp_path):
    import random
    from unclassified_meta import panel, panel_taxonomy as ptx

    rng = random.Random(20261209)
    ref_seq = generate_mock.rand_seq(rng, 3000, 0.50)
    # Append a 40 bp palindrome so forward and reverse-complement k-mers both hit without inflating hitLength > len
    pal_half = "ACGTACGTACGTACGTACGT"
    pal_seq = pal_half + generate_mock.revcomp(pal_half)
    ref_with_pal = ref_seq[:2960] + pal_seq

    core_fa = tmp_path / "core_db.fa"
    generate_mock.write_fasta(core_fa, [("core_91002|kraken:taxid|91002 Mockbacter beta", ref_with_pal)])
    matcher = generate_mock.KmerMatcher(core_fa, k=25)

    # 1. Paired-end 2x150 exact-match mates must sum hitLength across both mates (300 == queryLength), not max(150, 150)
    r1_exact = ref_with_pal[:150]
    r2_exact = generate_mock.revcomp(ref_with_pal[180:330])
    pe_hits = matcher.query_sequence_hits([r1_exact, r2_exact])
    assert len(pe_hits) == 1
    assert pe_hits[0][1] == "91002"
    assert pe_hits[0][4] == 300

    # Palindromic query matching both strands must never exceed queryLength
    pal_hits = matcher.query_sequence_hits([pal_seq])
    assert len(pal_hits) == 1
    assert pal_hits[0][4] == len(pal_seq)

    # 2. True 95%-identity in-DB species contig vs held-out sister-species contig with a short conserved motif
    in_db_strain_contig = generate_mock.mutate(random.Random(101), ref_seq, 0.05)
    held_out_sister_contig = (
        generate_mock.mutate(random.Random(202), ref_seq[:1400], 0.18)
        + ref_seq[1400:1430]  # 30 bp conserved motif (~1% of contig)
        + generate_mock.mutate(random.Random(303), ref_seq[1430:], 0.18)
    )

    strain_hits = matcher.query_sequence_hits([in_db_strain_contig])
    sister_hits = matcher.query_sequence_hits([held_out_sister_contig])
    assert len(strain_hits) == 1 and strain_hits[0][4] / len(in_db_strain_contig) >= 0.45
    assert len(sister_hits) == 1 and sister_hits[0][4] / len(held_out_sister_contig) < 0.10

    # 3. Verify panel-taxonomy --min-cover 0.25 assigns the 95% in-DB strain contig while blocking the held-out sister
    nodes_p, names_p, _ = generate_mock.write_taxonomy_files(tmp_path / "tax")
    pdir = tmp_path / "panel"
    pdir.mkdir()
    generate_mock.write_fasta(
        pdir / "panel.fa",
        [("contig|c_indb", in_db_strain_contig), ("contig|c_held", held_out_sister_contig)],
    )
    (pdir / "seq2feature.tsv").write_text(
        "sequence\tfeature_or_decoy\tkind\n"
        "contig|c_indb\tdenovo|indb_strain|unmatched\ttarget\n"
        "contig|c_held\tdenovo|held_sister|unmatched\ttarget\n"
    )
    (pdir / "features.tsv").write_text(
        "feature_id\tlabel\tnamespace\taccession\tidentity_class\tn_sequences\ttotal_length\n"
        f"denovo|indb_strain|unmatched\tindb\tdenovo\tindb\tunmatched\t1\t{len(in_db_strain_contig)}\n"
        f"denovo|held_sister|unmatched\theld\tdenovo\theld\tunmatched\t1\t{len(held_out_sister_contig)}\n"
    )
    (pdir / "decoys.tsv").write_text("decoy_id\tn_sequences\ttotal_length\n")
    manifest.seal(
        pdir,
        ["panel.fa", "seq2feature.tsv", "features.tsv", "decoys.tsv"],
        {"step": "panel-build", "panel_id": "deadbeef" * 4},
        name="provenance.json",
    )

    targets_fa = ptx.write_fasta(pdir, tmp_path / "panel_targets.fa")
    targets_cfr = tmp_path / "panel_targets.cfr.tsv"
    generate_mock.kmer_classify_fasta_to_cfr(matcher, targets_fa, targets_cfr)

    ptx_tsv = ptx.build(pdir, targets_cfr, nodes_p, names_p, tmp_path / "ptx", min_cover=0.25)
    ptx_df = pd.read_csv(ptx_tsv, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert ptx_df.loc["denovo|indb_strain|unmatched", "status"] == "assigned"
    assert ptx_df.loc["denovo|indb_strain|unmatched", "taxid"] == "91002"
    assert float(ptx_df.loc["denovo|indb_strain|unmatched", "mean_hit_cover"]) >= 0.45
    assert ptx_df.loc["denovo|held_sister|unmatched", "status"] == "unclassified"
    assert ptx_df.loc["denovo|held_sister|unmatched", "taxid"] == ""


def test_run_benchmark_default_panel_min_cover_and_non_fifo_mock_dir_reuse(tmp_path, monkeypatch):
    import inspect

    sig = inspect.signature(run_benchmark.run_local_benchmark)
    assert sig.parameters["panel_min_cover"].default == pytest.approx(0.25)

    # Also verify non-FIFO fallback rewrites copied mock_data samplesheet paths from temp work_root to final outdir
    if any(shutil.which(t) is None for t in ("penguin", "megahit", "minimap2", "blastn", "diamond", "bowtie2", "samtools", "seqtk", "seqkit")):
        pytest.skip("assembly/panel tools not on PATH")

    monkeypatch.setattr(run_benchmark, "_supports_mkfifo", lambda _folder: False)
    first_out = tmp_path / "non_fifo_out"
    res1 = run_benchmark.run_local_benchmark(
        first_out, n_groups=2, replicates=1, depth=0.35, seed=42,
        tracks=("cfr",), imputations=2, make_plots=False,
    )
    s1 = res1["summary"].set_index("method")
    assert (
        s1.loc["unclassified_meta_mock_kmer_em", "held_out_sister_spillover"]
        <= s1.loc["mock_kmer_em_only", "held_out_sister_spillover"] + 1e-6
    )

    raw_sheet = pd.read_csv(first_out / "mock_data" / "samplesheet.raw.tsv", sep="\t", dtype=str)
    for r in raw_sheet.itertuples(index=False):
        assert Path(r.r1).is_file() and str(first_out) in str(r.r1)
        assert Path(r.r2).is_file() and str(first_out) in str(r.r2)

    # Reusing first_out/mock_data in a second run must succeed without stale /tmp/um_bench_* FileNotFoundError
    second_out = tmp_path / "reuse_out"
    res2 = run_benchmark.run_local_benchmark(
        second_out, mock_dir=first_out / "mock_data",
        tracks=("cfr",), imputations=2, make_plots=False,
    )
    assert "unclassified_meta_mock_kmer_em" in set(res2["summary"]["method"])


def test_codex_spec1_overpredicted_counts_keep_truth_denominator_invariant(tmp_path):
    """[Codex Spec #1] Over-predicted counts (120 vs 100 true input fragments) must never mutate truth_prop."""
    truth_p = tmp_path / "truth.tsv"
    pd.DataFrame([
        {
            "sample": "S1",
            "taxon_id": "562",
            "taxon_name": "Escherichia coli",
            "rank": "S",
            "db_status": "in_db",
            "sister_taxid": "",
            "true_read_pairs": 100,
            "true_prop_total": 1.0,
            "true_prop_microbial": 1.0,
        },
    ]).to_csv(truth_p, sep="\t", index=False)
    ctx = adapters.load_truth_context(truth_p)

    meta = pd.DataFrame([{
        "feature_key": "562",
        "raw_feature_ids": "562",
        "taxon_id": "562",
        "label": "Escherichia coli",
        "rank": "S",
        "source": "test",
        "identity_class": "taxon",
        "match_rule": "exact_taxid",
    }])
    method_a = adapters.MethodProfile(
        method="method_a_100",
        rank="S",
        samples=["S1"],
        counts=pd.DataFrame({"S1": [100.0]}, index=["562"]),
        proportions=pd.DataFrame({"S1": [1.0]}, index=["562"]),
        feature_meta=meta,
    )
    method_b = adapters.MethodProfile(
        method="method_b_120",
        rank="S",
        samples=["S1"],
        counts=pd.DataFrame({"S1": [120.0]}, index=["562"]),
        proportions=pd.DataFrame({"S1": [1.0]}, index=["562"]),
        feature_meta=meta,
        sample_totals={"S1": 120.0},
    )

    summ, per_sample, per_taxon = score_benchmark.score_multiple(
        [method_a, method_b], ctx, outdir=tmp_path / "scores_overpred"
    )
    pt_a = per_taxon[per_taxon["method"] == "method_a_100"].set_index("feature_key").loc["562"]
    pt_b = per_taxon[per_taxon["method"] == "method_b_120"].set_index("feature_key").loc["562"]

    # Truth denominator and true_prop must remain 100% invariant across all methods
    assert pt_a["sample_input_total"] == pytest.approx(100.0)
    assert pt_b["sample_input_total"] == pytest.approx(100.0)
    assert pt_a["true_prop"] == pytest.approx(1.0)
    assert pt_b["true_prop"] == pytest.approx(1.0)

    # Method B over-predicts 120/100 = 1.20 on total-input scale -> 0.20 L1 error, BC = 0.2 / 2.2
    assert pt_a["pred_prop"] == pytest.approx(1.0)
    assert pt_b["pred_prop"] == pytest.approx(1.2)
    assert pt_b["abs_prop_error"] == pytest.approx(0.2)

    ps_idx = per_sample.set_index("method")
    summ_idx = summ.set_index("method")
    for df in (ps_idx, summ_idx):
        assert df.loc["method_a_100", "prop_l1"] == pytest.approx(0.0)
        assert df.loc["method_b_120", "prop_l1"] == pytest.approx(0.2)
        assert df.loc["method_b_120", "prop_bray_curtis"] == pytest.approx(0.2 / 2.2, abs=1e-6)
        assert df.loc["method_a_100", "excess_predicted_reads"] == pytest.approx(0.0)
        assert df.loc["method_b_120", "excess_predicted_reads"] == pytest.approx(20.0)
        assert df.loc["method_a_100", "predicted_to_input_ratio"] == pytest.approx(1.0)
        assert df.loc["method_b_120", "predicted_to_input_ratio"] == pytest.approx(1.2)


def test_claude_crit3_composition_only_profiler_vs_total_input_with_host_decoys(tmp_path, monkeypatch):
    """[Claude Critical #3] Composition-only profilers (e.g. MetaPhlAn4) get NaN on total-input prop_* and accurate composition_*."""
    # 70 microbial fragments (42 E. coli + 28 B. subtilis) + 30 host decoy fragments = 100 total input
    truth_p = tmp_path / "truth.tsv"
    pd.DataFrame([
        {
            "sample": "S1",
            "taxon_id": "562",
            "taxon_name": "Escherichia coli",
            "rank": "S",
            "db_status": "in_db",
            "sister_taxid": "",
            "true_read_pairs": 42,
            "true_prop_total": 0.42,
            "true_prop_microbial": 0.60,
        },
        {
            "sample": "S1",
            "taxon_id": "1423",
            "taxon_name": "Bacillus subtilis",
            "rank": "S",
            "db_status": "in_db",
            "sister_taxid": "",
            "true_read_pairs": 28,
            "true_prop_total": 0.28,
            "true_prop_microbial": 0.40,
        },
    ]).to_csv(truth_p, sep="\t", index=False)
    dec_p = tmp_path / "truth_decoys.tsv"
    pd.DataFrame([{"decoy_id": "host_decoy", "S1": 30}]).to_csv(dec_p, sep="\t", index=False)
    ctx = adapters.load_truth_context(truth_p)

    # MetaPhlAn4 merged profile sums to 100% over profiled microbes (60% E. coli, 40% B. subtilis)
    mpa_merged = tmp_path / "merged_mpa.tsv"
    mpa_merged.write_text(
        "#mpa_vJun23_CHOCOPhlAnSGB_202403\n"
        "clade_name\tclade_taxid\tS1\n"
        "k__Bacteria|g__Escherichia|s__Escherichia_coli\t2|561|562\t60.0\n"
        "k__Bacteria|g__Bacillus|s__Bacillus_subtilis\t2|1386|1423\t40.0\n"
    )
    mpa_prof = adapters.parse_metaphlan4(mpa_merged, rank="S", truth_ctx=ctx, method_name="metaphlan4")
    assert mpa_prof.counts is None
    assert mpa_prof.proportion_scale == "microbial_composition"

    # Kraken2 report accounts for all 100 total input fragments (30 unclassified + 42 E. coli + 28 B. subtilis)
    krep = tmp_path / "S1.kreport"
    _write_kreport(
        krep,
        [("562", "Escherichia coli", 42), ("1423", "Bacillus subtilis", 28)],
        total=100,
    )
    k2_prof = adapters.parse_kraken2_reports({"S1": krep}, rank="S", truth_ctx=ctx, method_name="kraken2")
    assert k2_prof.proportion_scale == "total_input"

    scores_dir = tmp_path / "scores_comp_vs_tot"
    summ, per_sample, per_taxon = score_benchmark.score_multiple(
        [k2_prof, mpa_prof], ctx, truth_decoys_tsv=dec_p, outdir=scores_dir
    )
    s_mpa = summ.set_index("method").loc["metaphlan4"]
    s_k2 = summ.set_index("method").loc["kraken2"]

    # MetaPhlAn4: composition_* is exact (0 error, rho=1), while total-input prop_*, count_*, excess_* are NaN
    assert s_mpa["composition_l1"] == pytest.approx(0.0)
    assert s_mpa["composition_bray_curtis"] == pytest.approx(0.0)
    assert s_mpa["composition_rmse"] == pytest.approx(0.0)
    assert s_mpa["composition_spearman"] == pytest.approx(1.0)
    for na_col in (
        "prop_l1",
        "prop_bray_curtis",
        "prop_rmse",
        "count_l1",
        "count_rel_l1",
        "count_bray_curtis",
        "count_rmse",
        "count_spearman",
        "excess_predicted_reads",
        "predicted_to_input_ratio",
    ):
        assert pd.isna(s_mpa[na_col]), f"Expected NaN for metaphlan4.{na_col}, got {s_mpa[na_col]}"

    pt_mpa = per_taxon[per_taxon["method"] == "metaphlan4"].set_index("feature_key")
    assert pt_mpa.loc["562", "true_prop"] == pytest.approx(0.42)
    assert pd.isna(pt_mpa.loc["562", "pred_prop"])
    assert pd.isna(pt_mpa.loc["562", "abs_prop_error"])
    assert pt_mpa.loc["562", "true_composition_prop"] == pytest.approx(0.60)
    assert pt_mpa.loc["562", "pred_composition_prop"] == pytest.approx(0.60)
    assert pt_mpa.loc["562", "abs_composition_error"] == pytest.approx(0.0)

    # Kraken2: both total-input prop_* and within-microbial composition_* are exact
    assert s_k2["prop_l1"] == pytest.approx(0.0)
    assert s_k2["composition_l1"] == pytest.approx(0.0)
    assert s_k2["composition_spearman"] == pytest.approx(1.0)
    assert s_k2["excess_predicted_reads"] == pytest.approx(0.0)
    assert s_k2["predicted_to_input_ratio"] == pytest.approx(0.70)

    # Plotting must render NaN in prop_l1 / prop_bray_curtis cleanly (no crash and no fake 0 bar)
    captured = []
    orig_save = plot_benchmark._save_fig
    monkeypatch.setattr(plot_benchmark, "_save_fig", lambda fig, stem: (captured.append((stem.name, fig)) or []))
    try:
        plot_benchmark.plot_detection_and_error(summ, scores_dir / "figures")
        plot_benchmark.plot_detection_and_error(summ[summ["method"] == "metaphlan4"].reset_index(drop=True), scores_dir / "figures_mpa_only")
        plot_benchmark.plot_abundance_scatter(per_taxon, scores_dir / "figures")
        det_fig = captured[0][1]
        ax_b = det_fig.axes[1]
        prop_l1_bars = next(c for c in ax_b.containers if "prop_l1" in c.get_label() or "total-input" in c.get_label().lower())
        assert prop_l1_bars[0].get_height() == pytest.approx(0.0)
        assert math.isnan(prop_l1_bars[1].get_height())
    finally:
        for _, f in captured:
            plot_benchmark.plt.close(f)
        monkeypatch.setattr(plot_benchmark, "_save_fig", orig_save)


def test_markdown_report_fits_three_columns_without_losing_metrics():
    df = pd.DataFrame([{"method": "sample|test", "f1": 0.5, "held_out_recall": float("nan"), "wall_s": 4.0}])
    report = score_benchmark.format_markdown_report(df)
    assert all(line.count("|") == 4 for line in report.splitlines() if line.startswith("|"))
    assert "f1 | 0.5000" in report and "held_out_recall | NA" in report and "wall_s | 4.0000" in report


def test_default_mock_truth_sha256_preserved_with_divergent_strain_opt_in(tmp_path):
    """Default generate_mock_dataset() must preserve the pinned truth.tsv SHA-256."""
    info = generate_mock.generate_mock_dataset(
        tmp_path / "default_mock",
        n_groups=2,
        replicates=2,
        depth=1.0,
        seed=42,
        build_k2_db=False,
        run_k2=False,
        emit_cfr=False,
    )
    assert info["include_divergent_strains"] is False
    assert set(info["in_db_taxids"]) == set(generate_mock.IN_DB_CORE_TAXIDS)
    assert generate_mock.sha256_file(tmp_path / "default_mock" / "truth.tsv") == (
        "f3c92edcd863015e40333b2a30139e660d394a6be83db7de792531c7c2155931"
    )


@pytest.mark.skipif(
    shutil.which("spades.py") is None or shutil.which("bowtie2") is None,
    reason="spades.py / bowtie2 not on PATH",
)
def test_divergent_strain_stratum_improves_species_recall_with_windowed_panel_taxonomy(tmp_path):
    """With include_divergent_strains=True and windowed panel-taxonomy, species recall strictly exceeds baseline at FP=0."""
    res = run_benchmark.run_local_benchmark(
        tmp_path / "div_bench",
        n_groups=2,
        replicates=1,
        depth=1.5,
        seed=42,
        threads=2,
        tracks=("cfr",),
        imputations=2,
        min_score=150,
        min_hitlen=28,
        panel_min_cover=0.25,
        include_divergent_strains=True,
        panel_taxonomy_window_bp=600,
        panel_taxonomy_window_step=150,
        make_plots=False,
    )
    summ = res["summary"].set_index("method")
    assert summ.loc["mock_kmer_lca", "precision"] == pytest.approx(1.0)
    for um_method in ("unclassified_meta_mock_kmer_em", "unclassified_meta_joint_em"):
        assert summ.loc[um_method, "precision"] == pytest.approx(1.0)
        assert summ.loc[um_method, "fp"] == pytest.approx(0.0)
        assert summ.loc[um_method, "recall"] > summ.loc["mock_kmer_lca", "recall"]
    pt = res["per_taxon"]
    div_um = pt[(pt["method"] == "unclassified_meta_joint_em") & (pt["db_status"] == "divergent_strain")]
    div_lca = pt[(pt["method"] == "mock_kmer_lca") & (pt["db_status"] == "divergent_strain")]
    assert div_lca["taxon_detected"].mean() == pytest.approx(0.0)
    assert div_um["taxon_detected"].mean() > 0.5
