"""TDD verification suite for benchmarks.metapangenome (GitHub Issue #68)."""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from unclassified_meta import manifest


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_augment_marks_multispecies_homologs_unresolved_and_seals_provenance(tmp_path: Path):
    """Shared multi-species homologous gene clusters (>= shared_identity) must be labeled
    species_unresolved rather than forced onto a single species, while uniquely core-linked
    or synteny-linked discovery genes are attributed to their host species and sealed."""
    from benchmarks.metapangenome.pangenome import (
        DiscoveryContig,
        DiscoveryGene,
        ReferenceGene,
        augment_pangenome,
    )

    # Deterministic 300-bp synthetic sequences with controlled pairwise identities
    base_a = ("ACGTACGTAGCTAGCTACGATCGATCGATGCTAGCTAGCATCGATCGATC" * 6)  # 300 bp
    base_b = ("TGCATGCATCGATCGATGCTAGCTAGCTACGATCGATCGTAGCTAGCTAG" * 6)  # 300 bp, ~0% match to base_a
    base_c = ("GCTAGCTAGCATCGATCGATCGATCGATCGTAGCTAGCTAGCATCGATCG" * 6)  # 300 bp, distinct
    base_m = ("CCGGAATTCCGGAATTCCGGAATTCCGGAATTCCGGAATTCCGGAATTCC" * 6)  # 300 bp shared mobile element

    # Mutate 6 / 300 positions (98.0% identity >= 0.95) for species_X's allele of mobile element M
    mut_m_x = list(base_m)
    for idx in (10, 55, 103, 160, 215, 270):
        mut_m_x[idx] = "A" if mut_m_x[idx] != "A" else "T"
    seq_m_x = "".join(mut_m_x)

    ref_genes = [
        ReferenceGene(
            gene_id="X_core_1",
            species="species_X",
            role="core",
            source_genome="ref_X_v1",
            sequence=base_a,
        ),
        ReferenceGene(
            gene_id="Y_core_1",
            species="species_Y",
            role="core",
            source_genome="ref_Y_v1",
            sequence=base_b,
        ),
        ReferenceGene(
            gene_id="Y_mobile_ref",
            species="species_Y",
            role="accessory",
            source_genome="ref_Y_v1",
            sequence=base_m,
        ),
    ]

    # Contig 1 from discovery sample disc_S1 (genome disc_X_iso1):
    # carries X_core_1 anchor + a novel X-specific accessory gene (base_c) + shared mobile allele (98% to Y_mobile_ref)
    discovery_contigs = [
        DiscoveryContig(
            contig_id="ctg_disc_1",
            discovery_sample="disc_S1",
            source_genome="disc_X_iso1",
            genes=(
                DiscoveryGene(gene_id="ctg1_g1_anchor", sequence=base_a),
                DiscoveryGene(gene_id="ctg1_g2_novel_X", sequence=base_c),
                DiscoveryGene(gene_id="ctg1_g3_shared_mobile", sequence=seq_m_x),
            ),
        ),
    ]

    out_dir = tmp_path / "augmented_catalog"
    rec = augment_pangenome(
        reference_genes=ref_genes,
        discovery_contigs=discovery_contigs,
        out_dir=out_dir,
        shared_identity=0.95,
        cluster_identity=0.95,
    )

    # Provenance seal must verify cleanly via unclassified_meta.manifest
    verified = manifest.verify(
        out_dir,
        "provenance.json",
        required=("gene_clusters.tsv", "pangenome.fa"),
    )
    assert verified["producer"] == "metapangenome-augment"
    assert rec["discovery_samples"] == ["disc_S1"]
    assert "disc_X_iso1" in rec["discovery_source_genomes"]

    rows = _read_tsv(out_dir / "gene_clusters.tsv")
    required_cols = {
        "cluster_id",
        "source_type",
        "assigned_species",
        "attribution_evidence",
        "discovery_samples",
        "source_genomes",
    }
    assert required_cols.issubset(rows[0].keys())

    aug_rows = [r for r in rows if r["source_type"] == "unclassified_contig_augmented"]
    assert len(aug_rows) == 2

    by_ev = {r["attribution_evidence"]: r for r in aug_rows}
    # Novel X accessory gene linked on contig with X_core_1 -> attributed to species_X via core_linkage
    assert "core_linkage" in by_ev
    assert by_ev["core_linkage"]["assigned_species"] == "species_X"
    assert by_ev["core_linkage"]["discovery_samples"] == "disc_S1"
    assert by_ev["core_linkage"]["source_genomes"] == "disc_X_iso1"

    # Shared mobile element (98% identical to Y_mobile_ref on a contig linked to species_X) -> species_unresolved!
    assert "shared_homolog_unresolved" in by_ev
    assert by_ev["shared_homolog_unresolved"]["assigned_species"] == "species_unresolved"


def test_simulate_three_regimes_and_reject_train_eval_overlap(tmp_path: Path):
    """Simulator must generate all 3 required regimes + paired RNA on disjoint held-out strains,
    and check_train_eval_independence must reject any overlapping discovery sample or source genome."""
    from benchmarks.metapangenome.pangenome import load_pangenome
    from benchmarks.metapangenome.simulate import (
        REGIMES,
        build_synthetic_discovery_cohort,
        check_train_eval_independence,
        simulate_regimes,
    )

    cohort_dir = tmp_path / "cohort_inputs"
    aug_dir = tmp_path / "augmented"
    build_synthetic_discovery_cohort(cohort_dir, aug_dir, seed=20261208)

    catalog = load_pangenome(aug_dir)
    assert len(catalog.discovery_samples) >= 2
    assert any(c.assigned_species == "species_unresolved" for c in catalog.clusters)

    sim_dir = tmp_path / "simulated"
    sim_rec = simulate_regimes(
        pangenome_dir=aug_dir,
        out_dir=sim_dir,
        n_replicates=2,
        samples_per_group=4,
        reads_per_sample=3000,
        include_rna=True,
        seed=20261209,
    )
    manifest.verify(
        sim_dir,
        "provenance.json",
        required=(
            "eval_strains.fa",
            "sample_truth.tsv",
            "gene_truth.tsv",
            "dna_equivalence_baseline.tsv",
            "dna_equivalence_augmented.tsv",
            "rna_equivalence_baseline.tsv",
            "rna_equivalence_augmented.tsv",
        ),
    )
    assert set(REGIMES) == {
        "regime_1_accessory_shift_fixed_species",
        "regime_2_species_shift_fixed_strains",
        "regime_3_absent_sister_species",
    }
    assert set(sim_rec["regimes"]) == set(REGIMES)

    sample_truth = _read_tsv(sim_dir / "sample_truth.tsv")
    # Regime 3: sister species_Y must have exact true_rel_abundance == 0.0 everywhere
    r3_y = [
        r for r in sample_truth
        if r["regime"] == "regime_3_absent_sister_species" and r["species"] == "species_Y"
    ]
    assert r3_y and all(float(r["true_rel_abundance"]) == 0.0 for r in r3_y)

    # Independence check passes on simulated disjoint evaluation samples & genomes
    eval_samples = {r["sample_id"] for r in sample_truth}
    eval_genomes = {
        g for r in sample_truth for g in r["source_genomes"].split("|") if g
    }
    check_train_eval_independence(catalog, eval_samples, eval_genomes)

    # Overlapping discovery sample MUST raise ValueError
    leaked_sample = next(iter(catalog.discovery_samples))
    with pytest.raises(ValueError, match="sample"):
        check_train_eval_independence(catalog, eval_samples | {leaked_sample}, eval_genomes)

    # Overlapping discovery/reference source genome MUST raise ValueError
    leaked_genome = next(iter(catalog.discovery_source_genomes))
    with pytest.raises(ValueError, match="genome"):
        check_train_eval_independence(catalog, eval_samples, eval_genomes | {leaked_genome})


def test_evaluate_three_regimes_paired_rna_and_structural_zero_invariants(tmp_path: Path):
    """Evaluate Reference Baseline vs Augmented Metapangenome x {lca, em_expected, em_mi}
    across Regimes 1-3 + paired RNA, verifying all scientific invariants of Issue #68."""
    from benchmarks.metapangenome.evaluate import (
        check_structural_zero_no_threshold,
        evaluate_regimes,
    )
    from benchmarks.metapangenome.simulate import (
        REGIME_1,
        REGIME_2,
        REGIME_3,
        build_synthetic_discovery_cohort,
        simulate_regimes,
    )

    cohort_dir = tmp_path / "inputs"
    aug_dir = tmp_path / "augmented"
    sim_dir = tmp_path / "sim"
    eval_dir = tmp_path / "eval"

    build_synthetic_discovery_cohort(cohort_dir, aug_dir, seed=101)
    simulate_regimes(
        pangenome_dir=aug_dir,
        out_dir=sim_dir,
        n_replicates=6,
        samples_per_group=5,
        reads_per_sample=6000,
        rna_reads_per_sample=6000,
        include_rna=True,
        seed=202,
    )

    evaluate_regimes(
        pangenome_dir=aug_dir,
        sim_dir=sim_dir,
        out_dir=eval_dir,
        n_imputations=12,
        alpha=0.05,
        p_adjust_method="BH",
        seed=303,
    )

    manifest.verify(
        eval_dir,
        "provenance.json",
        required=(
            "regime_comparison.tsv",
            "fdr_power_summary.tsv",
            "rna_copy_adjustment.tsv",
            "metapangenome_decomposition.png",
            "metapangenome_decomposition.pdf",
        ),
    )

    comp_rows = _read_tsv(eval_dir / "regime_comparison.tsv")
    fdr_rows = _read_tsv(eval_dir / "fdr_power_summary.tsv")
    rna_rows = _read_tsv(eval_dir / "rna_copy_adjustment.tsv")

    comp = {(r["regime"], r["catalog"], r["method"]): r for r in comp_rows}
    fdr = {(r["regime"], r["level"], r["catalog"], r["method"]): r for r in fdr_rows}

    # --- Regime 1: constant Species X, shifting accessory strain ratio (10% -> 80%) ---
    r1_base_em = comp[(REGIME_1, "reference_baseline", "em_expected")]
    r1_aug_mi = comp[(REGIME_1, "augmented_pangenome", "em_mi")]
    # Baseline suffers systematic species relative-abundance bias & false species DA calls on X;
    # augmented metapangenome + em_mi stabilizes species abundance and detects accessory shift!
    assert float(r1_aug_mi["species_l1_error"]) < 0.4 * float(r1_base_em["species_l1_error"])
    assert float(fdr[(REGIME_1, "species", "reference_baseline", "em_expected")]["false_positive_rate"]) > 0.15
    assert float(fdr[(REGIME_1, "species", "augmented_pangenome", "em_mi")]["false_positive_rate"]) <= 0.08
    assert float(fdr[(REGIME_1, "intra_species_gene", "augmented_pangenome", "em_mi")]["power"]) > 0.85
    assert (
        float(fdr[(REGIME_1, "intra_species_gene", "augmented_pangenome", "em_mi")]["power"])
        > float(fdr[(REGIME_1, "intra_species_gene", "reference_baseline", "em_mi")]["power"]) + 0.30
    )
    assert float(r1_aug_mi["accessory_carriage_rmse"]) < 0.5 * float(r1_base_em["accessory_carriage_rmse"])

    # --- Regime 2: 2.5x Species X shift, constant strain ratio (50% -> 50%) ---
    assert float(fdr[(REGIME_2, "species", "augmented_pangenome", "em_mi")]["power"]) >= 0.85
    r2_lfc_err = float(comp[(REGIME_2, "augmented_pangenome", "em_mi")]["focal_species_lfc_mae"])
    assert r2_lfc_err < 0.25  # accurate log2(2.5) ~ 1.322 recovery
    # Intra-species per-cell gene carriage stays flat (low false positive rate!)
    assert float(fdr[(REGIME_2, "intra_species_gene", "augmented_pangenome", "em_mi")]["false_positive_rate"]) <= 0.08

    # --- Regime 3: absent sister Species Y (true_abundance == 0) sharing 97% core & 98% mobile homologs ---
    r3_base_lca = comp[(REGIME_3, "reference_baseline", "lca")]
    r3_aug_lca = comp[(REGIME_3, "augmented_pangenome", "lca")]
    r3_aug_em = comp[(REGIME_3, "augmented_pangenome", "em_expected")]
    r3_aug_mi = comp[(REGIME_3, "augmented_pangenome", "em_mi")]

    # Reference baseline leaks mobile reads onto absent sister Y, breaking its structural zero
    assert float(r3_base_lca["absent_sister_false_reads"]) > 20.0
    assert float(r3_base_lca["absent_sister_sz_preserved"]) == 0.0

    # Augmented metapangenome resolves shared mobile homologs as species_unresolved (0 leaked reads onto Y!),
    # while EM / EM+MI recovers shared (X_core, Y_core) reads lost by LCA!
    assert float(r3_aug_em["absent_sister_false_reads"]) == 0.0
    assert float(r3_aug_em["absent_sister_sz_preserved"]) == 1.0
    assert float(r3_aug_em["lca_species_lost_reads"]) == 0.0
    assert float(r3_aug_lca["lca_species_lost_reads"]) > 100.0
    assert float(r3_aug_em["species_l1_error"]) < 0.35 * float(r3_aug_lca["species_l1_error"])
    assert float(r3_aug_mi["species_l1_error"]) < 0.35 * float(r3_aug_lca["species_l1_error"])

    # Direct structural-zero rule invariant: ANCOM-BC2 exact count != 0, NEVER thresholding < 0.5 EM floats
    assert check_structural_zero_no_threshold([0.0, 0.0, 0.0]) is True
    assert check_structural_zero_no_threshold([0.0, 0.12, 0.0]) is False
    assert check_structural_zero_no_threshold([0.0, 1e-6, 0.0]) is False

    # --- Paired RNA + DNA copy-number normalization ---
    assert float(r1_aug_mi["rna_copy_adjusted_lfc_rmse"]) < 0.35 * float(r1_aug_mi["rna_unadjusted_lfc_rmse"])
    rna_by_mode = {
        (r["catalog"], r["method"], r["normalization"]): r
        for r in rna_rows
        if r["regime"] == REGIME_1
    }
    unadj = rna_by_mode[("augmented_pangenome", "em_mi", "rna_unadjusted")]
    adj = rna_by_mode[("augmented_pangenome", "em_mi", "rna_dna_copy_adjusted")]
    # Constitutive novel accessory gene with 8x DNA copy shift fools unadjusted RNA, NOT DNA-copy-adjusted RNA!
    assert float(unadj["constitutive_copy_shift_fp_rate"]) > 0.50
    assert float(adj["constitutive_copy_shift_fp_rate"]) <= 0.15
    assert float(adj["induced_power"]) >= 0.85


def test_cli_end_to_end_external_midas3_strainpgc_and_tamper_detection(tmp_path: Path):
    """CLI {augment,simulate,evaluate} must score MIDAS3 & StrainPGC external profiles on matching
    estimands, render sealed PNG/PDF decomposition figures, and refuse tampered seals or train/eval leakage."""
    import subprocess
    import sys

    from benchmarks.metapangenome import main
    from benchmarks.metapangenome.evaluate import evaluate_regimes
    from benchmarks.metapangenome.simulate import REGIME_1, build_synthetic_discovery_cohort

    raw_dir = tmp_path / "raw_inputs"
    seed_aug = tmp_path / "seed_aug"
    build_synthetic_discovery_cohort(raw_dir, seed_aug, seed=404)

    cli_aug = tmp_path / "cli_augmented"
    cli_sim = tmp_path / "cli_sim"
    cli_eval = tmp_path / "cli_eval"

    # 1. CLI augment from explicit reference + discovery FASTA/TSV inputs
    main([
        "augment",
        "--reference-fasta", str(raw_dir / "reference_genes.fa"),
        "--reference-metadata", str(raw_dir / "reference_genes.tsv"),
        "--discovery-fasta", str(raw_dir / "discovery_contigs.fa"),
        "--discovery-metadata", str(raw_dir / "discovery_contigs.tsv"),
        "--shared-identity", "0.95",
        "--out", str(cli_aug),
    ])
    manifest.verify(cli_aug, "provenance.json", required=("gene_clusters.tsv", "pangenome.fa"))

    # 2. CLI simulate via `python -m benchmarks.metapangenome simulate ...`
    proc = subprocess.run(
        [
            sys.executable, "-m", "benchmarks.metapangenome", "simulate",
            "--pangenome", str(cli_aug),
            "--replicates", "3",
            "--samples-per-group", "4",
            "--reads-per-sample", "3500",
            "--seed", "505",
            "--out", str(cli_sim),
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr

    # Build synthetic MIDAS v3 and StrainPGC external profile TSVs on matching estimands
    sample_truth = _read_tsv(cli_sim / "sample_truth.tsv")
    gene_truth = _read_tsv(cli_sim / "gene_truth.tsv")
    sample_cond = {r["sample_id"]: (r["regime"], r["condition"]) for r in sample_truth}

    midas3_tsv = tmp_path / "midas3_profiles.tsv"
    strainpgc_tsv = tmp_path / "strainpgc_profiles.tsv"

    for path, tool_name, noise_scale in (
        (midas3_tsv, "midas3", 0.03),
        (strainpgc_tsv, "strainpgc", 0.015),
    ):
        lines = ["tool\tsample_id\tlevel\tspecies\tcluster_id\trel_abundance\tcopy_number_per_cell"]
        for r in sample_truth:
            val = float(r["true_rel_abundance"])
            lines.append(f"{tool_name}\t{r['sample_id']}\tspecies\t{r['species']}\t\t{val:.6f}\t")
        gt_by_reg = {}
        for g in gene_truth:
            if g["source_type"] != "reference_core" and g["species"] not in {"species_unresolved", "species_Y"}:
                gt_by_reg.setdefault(g["regime"], []).append(g)
        for sid, (reg, cond) in sorted(sample_cond.items()):
            for idx, g in enumerate(gt_by_reg.get(reg, ())):
                base_cn = float(g["true_carriage_treated"] if cond == "treated" else g["true_carriage_control"])
                # Deterministic small perturbation so OLS variance > 0
                jitter = noise_scale * ((hash((sid, g["cluster_id"], idx)) % 11) - 5) / 5.0
                cn = max(0.0, base_cn + jitter)
                lines.append(f"{tool_name}\t{sid}\tgene\t{g['species']}\t{g['cluster_id']}\t\t{cn:.6f}")
        path.write_text("\n".join(lines) + "\n")

    # 3. CLI evaluate with --external-profiles for both MIDAS v3 and StrainPGC
    main([
        "evaluate",
        "--pangenome", str(cli_aug),
        "--sim", str(cli_sim),
        "--external-profiles", str(midas3_tsv),
        "--external-profiles", str(strainpgc_tsv),
        "--imputations", "8",
        "--seed", "606",
        "--out", str(cli_eval),
    ])

    eval_rec = manifest.verify(
        cli_eval,
        "provenance.json",
        required=(
            "regime_comparison.tsv",
            "fdr_power_summary.tsv",
            "rna_copy_adjustment.tsv",
            "case_summary.tsv",
            "metapangenome_decomposition.png",
            "metapangenome_decomposition.pdf",
        ),
    )
    assert len(eval_rec["inputs"]["external_profiles"]) == 2

    # Verify PNG & PDF headers
    assert (cli_eval / "metapangenome_decomposition.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert (cli_eval / "metapangenome_decomposition.pdf").read_bytes().startswith(b"%PDF-")

    comp_rows = _read_tsv(cli_eval / "regime_comparison.tsv")
    assert {"reference_baseline", "reference_core_only", "augmented_pangenome", "external"} <= {
        r["catalog"] for r in comp_rows
    }
    case_rows = _read_tsv(cli_eval / "case_summary.tsv")
    assert len(case_rows) >= 6
    assert {"species", "intra_species_gene", "structural_zero", "paired_rna_copy_adjustment"} <= {
        r["level"] for r in case_rows
    }

    # Preflight refuses overlapping --synthetic-inputs and --out before writing either folder
    overlap_syn = tmp_path / "overlap_syn"
    with pytest.raises(ValueError, match="disjoint"):
        main(["augment", "--synthetic-inputs", str(overlap_syn), "--out", str(overlap_syn)])
    assert not overlap_syn.exists()
    ext_methods = {r["method"] for r in comp_rows if r["catalog"] == "external"}
    assert ext_methods == {"midas3", "strainpgc"}
    r1_strainpgc = next(
        r for r in comp_rows
        if r["regime"] == REGIME_1 and r["catalog"] == "external" and r["method"] == "strainpgc"
    )
    assert float(r1_strainpgc["species_l1_error"]) < 0.01
    assert float(r1_strainpgc["accessory_carriage_rmse"]) < 0.03

    # 4. Evaluate MUST refuse overlapping evaluation/discovery genomes in sealed sim table
    leaked_sim = tmp_path / "leaked_sim"
    shutil_target = leaked_sim
    import shutil
    shutil.copytree(cli_sim, shutil_target)
    st_path = leaked_sim / "sample_truth.tsv"
    st_text = st_path.read_text().replace("eval_species_X_strain0", "disc_X_isolate_A", 1)
    st_path.write_text(st_text)
    # Re-seal leaked_sim so provenance checksum passes and independence guard itself is tested!
    import json
    prov = json.loads((leaked_sim / "provenance.json").read_text())
    prov["artifacts"]["sample_truth.tsv"] = manifest.sha256(st_path)
    (leaked_sim / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
    with pytest.raises(ValueError, match="genome"):
        evaluate_regimes(cli_aug, leaked_sim, tmp_path / "eval_should_fail", n_imputations=4)

    # 5. Tampering with a sealed file without re-sealing MUST raise ManifestError
    (cli_aug / "gene_clusters.tsv").write_text((cli_aug / "gene_clusters.tsv").read_text() + "\n")
    with pytest.raises(manifest.ManifestError):
        evaluate_regimes(cli_aug, cli_sim, tmp_path / "eval_tampered", n_imputations=4)


def test_structural_zero_non_fabrication_synteny_unresolved_and_stale_cleanup(tmp_path: Path):
    """Structural zeros must never receive fabricated LFC/SE/p or Rubin-pooled p-values,
    multi-species synteny contigs must remain species_unresolved, and rerunning evaluate
    without RNA removes stale rna_copy_adjustment.tsv via manifest.remove_stale."""
    import math

    from benchmarks.metapangenome import main
    from benchmarks.metapangenome.evaluate import _pool_or_single_test, _species_table_da_fit
    from benchmarks.metapangenome.pangenome import (
        DiscoveryContig,
        DiscoveryGene,
        ReferenceGene,
        augment_pangenome,
    )

    # 1. Structural-zero fits never fabricate LFC/SE/p in single-table or Barnard-Rubin MI pooling
    counts = {
        "c1": {"sp_present": 120.0, "sp_sz": 0.0, "sp_bg1": 200.0, "sp_bg2": 180.0, "sp_bg3": 160.0},
        "c2": {"sp_present": 130.0, "sp_sz": 0.0, "sp_bg1": 210.0, "sp_bg2": 175.0, "sp_bg3": 165.0},
        "c3": {"sp_present": 125.0, "sp_sz": 0.0, "sp_bg1": 195.0, "sp_bg2": 185.0, "sp_bg3": 158.0},
        "t1": {"sp_present": 360.0, "sp_sz": 15.0, "sp_bg1": 205.0, "sp_bg2": 180.0, "sp_bg3": 162.0},
        "t2": {"sp_present": 350.0, "sp_sz": 18.0, "sp_bg1": 198.0, "sp_bg2": 176.0, "sp_bg3": 159.0},
        "t3": {"sp_present": 370.0, "sp_sz": 12.0, "sp_bg1": 202.0, "sp_bg2": 184.0, "sp_bg3": 163.0},
    }
    sp_list = ["sp_present", "sp_sz", "sp_bg1", "sp_bg2", "sp_bg3"]
    fit_sz = _species_table_da_fit(sp_list, ["c1", "c2", "c3"], ["t1", "t2", "t3"], counts, {s: 1000.0 for s in sp_list})
    assert fit_sz["sp_sz"][3] is True
    assert math.isnan(fit_sz["sp_sz"][0]) and math.isnan(fit_sz["sp_sz"][1])

    # When 1 of 3 imputations is a structural zero and 2 have minor counts, MI must NOT fabricate pooled p
    counts_non_sz = {k: {**v, "sp_sz": (1.0 if k.startswith("c") else v["sp_sz"])} for k, v in counts.items()}
    fit_non_sz = _species_table_da_fit(sp_list, ["c1", "c2", "c3"], ["t1", "t2", "t3"], counts_non_sz, {s: 1000.0 for s in sp_list})
    pooled = _pool_or_single_test(sp_list, [fit_sz, fit_non_sz, fit_non_sz], "BH")
    assert math.isnan(pooled["sp_sz"]["lfc"]) and math.isnan(pooled["sp_sz"]["p"]) and math.isnan(pooled["sp_sz"]["q"])
    assert math.isclose(pooled["sp_sz"]["sz_fraction"], 1.0 / 3.0)
    assert math.isfinite(pooled["sp_present"]["p"]) and pooled["sp_present"]["p"] < 0.01

    # 2. Multi-species synteny and unanchored contigs stay species_unresolved
    s1 = "ACGTACGTACGTACGTACGT" * 15
    s2 = "TCGATCGATCGATCGATCGA" * 15
    s3 = "GATTACAGATTACAGATTAC" * 15
    s4 = "CGCGCGCGCGCGCGCGCGCG" * 15
    aug_synt = tmp_path / "aug_synt"
    augment_pangenome(
        reference_genes=[
            ReferenceGene("A_c1", "sp_A", "core", "gA", s1),
            ReferenceGene("B_c1", "sp_B", "core", "gB", s2),
        ],
        discovery_contigs=[
            DiscoveryContig("ctg_ambig_synt", "dS1", "dG1", (DiscoveryGene("g_amb", s3),), synteny_species=("sp_A", "sp_B")),
            DiscoveryContig("ctg_unlinked", "dS2", "dG2", (DiscoveryGene("g_unl", s4),)),
        ],
        out_dir=aug_synt,
    )
    rows = [r for r in _read_tsv(aug_synt / "gene_clusters.tsv") if r["source_type"] == "unclassified_contig_augmented"]
    assert all(r["assigned_species"] == "species_unresolved" for r in rows)
    assert {r["attribution_evidence"] for r in rows} == {"shared_homolog_unresolved", "unlinked_unresolved"}

    # 3. Stale artifact removal when evaluate is rerun on a --no-rna simulation
    aug_dir = tmp_path / "aug_stale"
    main(["augment", "--synthetic-inputs", str(tmp_path / "syn_in"), "--out", str(aug_dir)])
    sim_rna = tmp_path / "sim_with_rna"
    sim_norna = tmp_path / "sim_no_rna"
    eval_out = tmp_path / "eval_reuse"
    main(["simulate", "--pangenome", str(aug_dir), "--replicates", "2", "--samples-per-group", "3", "--reads-per-sample", "2000", "--out", str(sim_rna)])
    main(["evaluate", "--pangenome", str(aug_dir), "--sim", str(sim_rna), "--imputations", "4", "--out", str(eval_out)])
    assert (eval_out / "rna_copy_adjustment.tsv").exists()

    main(["simulate", "--pangenome", str(aug_dir), "--replicates", "2", "--samples-per-group", "3", "--reads-per-sample", "2000", "--no-rna", "--out", str(sim_norna)])
    main(["evaluate", "--pangenome", str(aug_dir), "--sim", str(sim_norna), "--imputations", "4", "--out", str(eval_out)])
    assert not (eval_out / "rna_copy_adjustment.tsv").exists()
    rec = manifest.verify(eval_out, "provenance.json")
    assert "rna_copy_adjustment.tsv" not in rec["artifacts"]


def _build_minimal_pangenome_and_sim(
    tmp_path: Path,
    *,
    n_r1_replicates: int = 10,
    spike_r1_rep: int | None = 9,
    include_rna: bool = True,
) -> tuple[Path, Path]:
    """Create a fast, sealed minimal augmented pangenome + multi-replicate simulation directory."""
    from benchmarks.metapangenome import PROVENANCE, publish_provenance, snapshot_input, tsv_bytes
    from benchmarks.metapangenome.pangenome import (
        DiscoveryContig,
        DiscoveryGene,
        ReferenceGene,
        augment_pangenome,
    )
    from benchmarks.metapangenome.simulate import (
        EQUIV_COLUMNS,
        GENE_TRUTH_COLUMNS,
        REGIME_1,
        REGIME_2,
        REGIME_3,
        REGIMES,
        SAMPLE_TRUTH_COLUMNS,
    )

    s_x_core = "ACGTACGTAGCTAGCTACGATCGATCGATGCTAGCTAGCATCGATCGATC" * 6
    s_b_core = "TGCATGCATCGATCGATGCTAGCTAGCTACGATCGATCGTAGCTAGCTAG" * 6
    s_y_core = "GCTAGCTAGCATCGATCGATCGATCGATCGTAGCTAGCTAGCATCGATCG" * 6
    s_x_acc1 = "CCGGAATTCCGGAATTCCGGAATTCCGGAATTCCGGAATTCCGGAATTCC" * 6
    s_x_acc2 = "AATTAATTAATTAATTAATTAATTAATTAATTAATTAATTAATTAATTAA" * 6
    s_x_aug = "GGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGG" * 6

    pg_dir = tmp_path / "min_pg"
    augment_pangenome(
        reference_genes=[
            ReferenceGene("X_core", "species_X", "core", "ref_X", s_x_core),
            ReferenceGene("X_acc1", "species_X", "accessory", "ref_X", s_x_acc1),
            ReferenceGene("X_acc2", "species_X", "accessory", "ref_X", s_x_acc2),
            ReferenceGene("B_core", "species_B", "core", "ref_B", s_b_core),
            ReferenceGene("Y_core", "species_Y", "core", "ref_Y", s_y_core),
        ],
        discovery_contigs=[
            DiscoveryContig(
                "ctg_disc",
                "disc_S1",
                "disc_X_g1",
                (DiscoveryGene("d_anchor", s_x_core), DiscoveryGene("d_aug", s_x_aug)),
            )
        ],
        out_dir=pg_dir,
    )
    _, pg_tsv_sha, _ = snapshot_input(pg_dir / "gene_clusters.tsv", required_seal=True)
    _, pg_fa_sha, _ = snapshot_input(pg_dir / "pangenome.fa", required_seal=True)
    aug_cid = next(
        r["cluster_id"]
        for r in _read_tsv(pg_dir / "gene_clusters.tsv")
        if r["source_type"] == "unclassified_contig_augmented"
    )

    sample_rows: list[dict] = []
    gene_rows: list[dict] = []
    dna_base_rows: list[dict] = []
    dna_aug_rows: list[dict] = []
    rna_base_rows: list[dict] = []
    rna_aug_rows: list[dict] = []

    all_clusters = [
        ("X_core", "species_X", "reference_core"),
        ("X_acc1", "species_X", "reference_accessory"),
        ("X_acc2", "species_X", "reference_accessory"),
        (aug_cid, "species_X", "unclassified_contig_augmented"),
        ("B_core", "species_B", "reference_core"),
        ("Y_core", "species_Y", "reference_core"),
    ]
    for reg in REGIMES:
        for cid, sp, stype in all_clusters:
            gene_rows.append({
                "regime": reg,
                "cluster_id": cid,
                "species": sp,
                "source_type": stype,
                "true_carriage_control": "1.0" if sp != "species_Y" else "0.0",
                "true_carriage_treated": "1.0" if sp != "species_Y" else "0.0",
                "true_carriage_da": "0",
                "true_carriage_lfc": "0.0",
                "true_rna_lfc": "0.0",
                "true_rna_de": "0",
            })

    rep_counts = {REGIME_1: n_r1_replicates, REGIME_2: 1, REGIME_3: 1}
    eval_samples: list[str] = []
    for reg in REGIMES:
        for rep in range(rep_counts[reg]):
            for cond in ("control", "treated"):
                for idx in range(4):
                    sid = f"{reg[:8]}_r{rep}_{cond[0]}{idx}"
                    eval_samples.append(sid)
                    for sp, rel in (("species_X", "0.5"), ("species_B", "0.5"), ("species_Y", "0.0")):
                        sample_rows.append({
                            "regime": reg,
                            "replicate": str(rep),
                            "sample_id": sid,
                            "condition": cond,
                            "species": sp,
                            "true_cellular_load": rel,
                            "true_rel_abundance": rel,
                            "true_species_da": "0",
                            "true_species_lfc": "0.0",
                            "source_genomes": "eval_iso_1",
                        })
                    is_spiked = (reg == REGIME_1 and spike_r1_rep is not None and rep == spike_r1_rep and cond == "treated")
                    # Small deterministic sample jitter so OLS SE > 0 without triggering false discoveries on null reps
                    base_c = 200 + (idx % 2) * 2
                    acc1_c = (900 + idx * 3) if is_spiked else (200 + ((idx + 1) % 2) * 2)
                    acc2_c = 200 + (idx % 2) * 2
                    aug_c = 200 + ((idx + 1) % 2) * 2
                    for cid, cnt in (
                        ("X_core", base_c),
                        ("X_acc1", acc1_c),
                        ("X_acc2", acc2_c),
                        ("B_core", base_c),
                    ):
                        rec_row = {
                            "regime": reg,
                            "replicate": str(rep),
                            "sample_id": sid,
                            "condition": cond,
                            "candidates": cid,
                            "reads": str(cnt),
                        }
                        dna_base_rows.append(rec_row)
                        dna_aug_rows.append(rec_row)
                        if include_rna:
                            rna_base_rows.append(rec_row)
                            # Keep RNA spiked even after DNA copy adjustment by spiking RNA further on X_acc2
                            rna_cnt = (950 + idx * 3) if (is_spiked and cid == "X_acc2") else (200 + (idx % 2) * 2)
                            rna_aug_rows.append({**rec_row, "reads": str(rna_cnt)})
                    aug_row = {
                        "regime": reg,
                        "replicate": str(rep),
                        "sample_id": sid,
                        "condition": cond,
                        "candidates": aug_cid,
                        "reads": str(aug_c),
                    }
                    dna_aug_rows.append(aug_row)
                    if include_rna:
                        rna_aug_rows.append(aug_row)

    sim_dir = tmp_path / "min_sim"
    artifacts = {
        "sample_truth.tsv": tsv_bytes(SAMPLE_TRUTH_COLUMNS, sample_rows),
        "gene_truth.tsv": tsv_bytes(GENE_TRUTH_COLUMNS, gene_rows),
        "dna_equivalence_baseline.tsv": tsv_bytes(EQUIV_COLUMNS, dna_base_rows),
        "dna_equivalence_augmented.tsv": tsv_bytes(EQUIV_COLUMNS, dna_aug_rows),
    }
    if include_rna:
        artifacts["rna_equivalence_baseline.tsv"] = tsv_bytes(EQUIV_COLUMNS, rna_base_rows)
        artifacts["rna_equivalence_augmented.tsv"] = tsv_bytes(EQUIV_COLUMNS, rna_aug_rows)

    publish_provenance(
        sim_dir,
        "simulate",
        artifacts,
        {
            "schema_version": 1,
            "pangenome_gene_clusters_sha256": pg_tsv_sha,
            "pangenome_fasta_sha256": pg_fa_sha,
            "include_rna": include_rna,
            "regimes": list(REGIMES),
            "focal_species": "species_X",
            "absent_sister_species": "species_Y",
            "eval_samples": sorted(set(eval_samples)),
            "eval_source_genomes": ["eval_iso_1"],
        },
        inputs=[pg_dir / "gene_clusters.tsv", pg_dir / "pangenome.fa"],
    )
    manifest.verify(sim_dir, PROVENANCE)
    return pg_dir, sim_dir


def test_empirical_fdr_averages_per_replicate_fdp_instead_of_pooling_discoveries(tmp_path: Path):
    """[Codex Spec #2] Across 10 independent all-null replicates where 9 make 0 discoveries (FDP=0)
    and 1 makes 1 false discovery (FDP=1), empirical FDR is E[FDP] = 0.10 (NOT pooled 1/1 = 1.00)
    for both DNA and RNA evaluation tables."""
    import math
    from benchmarks.metapangenome.evaluate import evaluate_regimes
    from benchmarks.metapangenome.simulate import REGIME_1

    pg_dir, sim_dir = _build_minimal_pangenome_and_sim(
        tmp_path,
        n_r1_replicates=10,
        spike_r1_rep=9,
        include_rna=True,
    )
    eval_dir = tmp_path / "eval_fdr"
    evaluate_regimes(
        pangenome_dir=pg_dir,
        sim_dir=sim_dir,
        out_dir=eval_dir,
        n_imputations=4,
        alpha=0.05,
        seed=777,
    )

    fdr_rows = _read_tsv(eval_dir / "fdr_power_summary.tsv")
    r1_gene = next(
        r for r in fdr_rows
        if r["regime"] == REGIME_1
        and r["level"] == "intra_species_gene"
        and r["catalog"] == "augmented_pangenome"
        and r["method"] == "em_expected"
    )
    assert int(r1_gene["discoveries"]) == 1
    assert int(r1_gene["false_discoveries"]) == 1
    # Per-replicate average FDP across 10 replicates: (9 * 0.0 + 1 * 1.0) / 10 = 0.10
    assert math.isclose(float(r1_gene["empirical_fdr"]), 0.10, abs_tol=1e-6)
    assert math.isclose(float(r1_gene["pooled_fdr"]), 1.00, abs_tol=1e-6)

    # Across all_regimes (10 R1 + 1 R2 + 1 R3 = 12 independent replicate experiments), E[FDP] = 1/12
    all_gene = next(
        r for r in fdr_rows
        if r["regime"] == "all_regimes"
        and r["level"] == "intra_species_gene"
        and r["catalog"] == "augmented_pangenome"
        and r["method"] == "em_expected"
    )
    assert int(all_gene["discoveries"]) == 1
    assert math.isclose(float(all_gene["empirical_fdr"]), 1.0 / 12.0, abs_tol=1e-6)

    rna_rows = _read_tsv(eval_dir / "rna_copy_adjustment.tsv")
    r1_rna_adj = next(
        r for r in rna_rows
        if r["regime"] == REGIME_1
        and r["catalog"] == "augmented_pangenome"
        and r["method"] == "em_expected"
        and r["normalization"] == "rna_dna_copy_adjusted"
    )
    assert math.isclose(float(r1_rna_adj["empirical_fdr"]), 0.10, abs_tol=1e-6)
    assert math.isclose(float(r1_rna_adj["pooled_fdr"]), 1.00, abs_tol=1e-6)


def test_external_species_only_comparator_reports_na_gene_metrics_and_rejects_missing_samples(tmp_path: Path):
    """[Codex Spec #6] An external comparator providing species-level abundance only (no gene table)
    must receive NA across all gene-level RMSE/FDR/power metrics (never zero-filled to RMSE=1.0, power=0.0),
    and external profiles omitting evaluation samples must raise ValueError instead of fabricating structural zeros."""
    from benchmarks.metapangenome.evaluate import check_structural_zero_no_threshold, evaluate_regimes
    from benchmarks.metapangenome.simulate import REGIME_1, REGIMES

    pg_dir, sim_dir = _build_minimal_pangenome_and_sim(
        tmp_path,
        n_r1_replicates=2,
        spike_r1_rep=None,
        include_rna=False,
    )
    # Mark X_acc1 as true positive in gene_truth for REGIME_1 so zero-filling would falsely report power=0.000000
    gt_path = sim_dir / "gene_truth.tsv"
    gt_rows = _read_tsv(gt_path)
    for r in gt_rows:
        if r["regime"] == REGIME_1 and r["cluster_id"] == "X_acc1":
            r["true_carriage_da"] = "1"
            r["true_carriage_lfc"] = "1.0"
    from benchmarks.metapangenome import tsv_bytes
    from benchmarks.metapangenome.simulate import GENE_TRUTH_COLUMNS
    import json
    gt_path.write_bytes(tsv_bytes(GENE_TRUTH_COLUMNS, gt_rows))
    prov = json.loads((sim_dir / "provenance.json").read_text())
    prov["artifacts"]["gene_truth.tsv"] = manifest.sha256(gt_path)
    (sim_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    sample_truth = _read_tsv(sim_dir / "sample_truth.tsv")

    # 1. Species-only external profile covering all evaluation samples, with NO gene-level rows
    sp_only_tsv = tmp_path / "species_only_tool.tsv"
    lines = ["tool\tsample_id\tlevel\tspecies\trel_abundance"]
    for r in sample_truth:
        lines.append(f"metaphlan_like\t{r['sample_id']}\tspecies\t{r['species']}\t{r['true_rel_abundance']}")
    sp_only_tsv.write_text("\n".join(lines) + "\n")

    eval_dir = tmp_path / "eval_sp_only"
    evaluate_regimes(
        pangenome_dir=pg_dir,
        sim_dir=sim_dir,
        out_dir=eval_dir,
        external_profile_paths=[sp_only_tsv],
        n_imputations=4,
        seed=808,
    )

    comp_rows = [
        r for r in _read_tsv(eval_dir / "regime_comparison.tsv")
        if r["catalog"] == "external" and r["method"] == "metaphlan_like"
    ]
    assert len(comp_rows) == len(REGIMES)
    for r in comp_rows:
        assert float(r["species_l1_error"]) == 0.0
        # Unprovided gene level MUST be NA, NOT 1.000000!
        assert r["accessory_carriage_rmse"] == "NA"

    ext_gene_fdr = [
        r for r in _read_tsv(eval_dir / "fdr_power_summary.tsv")
        if r["catalog"] == "external"
        and r["method"] == "metaphlan_like"
        and r["level"] == "intra_species_gene"
    ]
    assert len(ext_gene_fdr) == 4  # 3 regimes + all_regimes
    for r in ext_gene_fdr:
        assert r["empirical_fdr"] == "NA"
        assert r["pooled_fdr"] == "NA"
        assert r["power"] == "NA"
        assert r["false_positive_rate"] == "NA"
        assert r["discoveries"] == "NA"
        assert r["fd_at_matched_power"] == "NA"
        assert r["matched_power_status"] == "not_assessed"

    # 2. External submission missing evaluation samples (e.g. omitting control samples) MUST raise ValueError
    incomplete_tsv = tmp_path / "incomplete_samples.tsv"
    inc_lines = ["tool\tsample_id\tlevel\tspecies\trel_abundance"]
    for r in sample_truth:
        if r["condition"] == "treated":
            inc_lines.append(f"bad_tool\t{r['sample_id']}\tspecies\t{r['species']}\t{r['true_rel_abundance']}")
    incomplete_tsv.write_text("\n".join(inc_lines) + "\n")

    with pytest.raises(ValueError, match="missing.*sample"):
        evaluate_regimes(
            pangenome_dir=pg_dir,
            sim_dir=sim_dir,
            out_dir=tmp_path / "eval_incomplete",
            external_profile_paths=[incomplete_tsv],
            n_imputations=4,
        )

    # NaN or empty group counts must never be classified as structural zeros
    assert check_structural_zero_no_threshold([]) is False
    assert check_structural_zero_no_threshold([0.0, float("nan"), 0.0]) is False


def test_case_summary_computes_dynamic_interpretation_shift_from_measured_metrics(tmp_path: Path):
    """[Codex Spec #8] case_summary.tsv must keep static design intent in expected_mechanism and compute
    interpretation_shift and observed_conclusion dynamically from actual measured metrics and NA states."""
    import json
    from benchmarks.metapangenome import tsv_bytes
    from benchmarks.metapangenome.evaluate import classify_case_shift, evaluate_regimes
    from benchmarks.metapangenome.simulate import GENE_TRUTH_COLUMNS, REGIME_1, REGIME_3

    # Reproduction: both baseline and augmented have power = 0.000000 on an unshifted positive gene
    pg_dir, sim_dir = _build_minimal_pangenome_and_sim(
        tmp_path,
        n_r1_replicates=2,
        spike_r1_rep=None,
        include_rna=False,
    )
    gt_path = sim_dir / "gene_truth.tsv"
    gt_rows = _read_tsv(gt_path)
    for r in gt_rows:
        if r["regime"] == REGIME_1 and r["cluster_id"] == "X_acc1":
            r["true_carriage_da"] = "1"
            r["true_carriage_lfc"] = "1.5"
    gt_path.write_bytes(tsv_bytes(GENE_TRUTH_COLUMNS, gt_rows))
    prov = json.loads((sim_dir / "provenance.json").read_text())
    prov["artifacts"]["gene_truth.tsv"] = manifest.sha256(gt_path)
    (sim_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    eval_dir = tmp_path / "eval_zero_power"
    evaluate_regimes(pg_dir, sim_dir, eval_dir, n_imputations=4, seed=909)
    case_rows = _read_tsv(eval_dir / "case_summary.tsv")

    gene_case = next(
        r for r in case_rows
        if r["regime"] == REGIME_1 and r["level"] == "intra_species_gene" and r["method"] == "em_mi"
    )
    assert gene_case["baseline_metric"] == "power=0.000000"
    assert gene_case["augmented_metric"] == "power=0.000000"
    assert gene_case["expected_mechanism"] == "unclassified_contig_accessory_gain_recovered"
    assert gene_case["interpretation_shift"] == "no_change_both_zero"
    assert "0.000000" in gene_case["observed_conclusion"]

    sp_case = next(
        r for r in case_rows
        if r["regime"] == REGIME_1 and r["level"] == "species" and r["method"] == "em_mi"
    )
    assert sp_case["expected_mechanism"] == "false_species_DA_resolved_to_intra_species_accessory_shift"
    assert sp_case["interpretation_shift"] == "no_change_both_zero"

    sz_case = next(
        r for r in case_rows
        if r["regime"] == REGIME_3 and r["level"] == "structural_zero" and r["method"] == "em_mi"
    )
    assert sz_case["expected_mechanism"] == "mobile_homolog_leakage_absorbed_structural_zero_preserved"
    assert sz_case["interpretation_shift"] == "no_change_both_zero"

    # Direct dynamic classification states across recovery, regression, NA, and resolution
    shift, concl = classify_case_shift("intra_species_gene", baseline_val="0.250000", augmented_val="0.900000", alpha=0.05)
    assert shift == "improved_recovery" and "0.250000" in concl and "0.900000" in concl

    shift, _ = classify_case_shift("intra_species_gene", baseline_val="0.800000", augmented_val="0.400000", alpha=0.05)
    assert shift == "regressed"

    shift, _ = classify_case_shift("intra_species_gene", baseline_val="NA", augmented_val="0.500000", alpha=0.05)
    assert shift == "not_assessed"

    shift, _ = classify_case_shift("species", baseline_val="0.400000", augmented_val="0.020000", alpha=0.05)
    assert shift == "resolved_false_positives"

    shift, _ = classify_case_shift("species", baseline_val="0.050000", augmented_val="0.300000", alpha=0.05)
    assert shift == "regressed"

    shift, _ = classify_case_shift(
        "structural_zero",
        baseline_val=("25.000000", "0.000000"),
        augmented_val=("0.000000", "1.000000"),
        alpha=0.05,
    )
    assert shift == "structural_zero_restored"

    shift, _ = classify_case_shift(
        "structural_zero",
        baseline_val=("0.000000", "1.000000"),
        augmented_val=("12.000000", "0.000000"),
        alpha=0.05,
    )
    assert shift == "regressed"


def test_external_absent_sister_signal_preserves_units_and_only_populates_false_reads_for_counts(tmp_path: Path):
    """[Codex Spec #17] External profiles submitting relative abundance (0.1, 0.9), coverage (10, 90),
    or RPKM must record absent_sister_false_reads == 'NA' while preserving absent_sister_false_signal
    and signal_unit; only actual read/fragment count submissions populate absent_sister_false_reads."""
    import math
    from benchmarks.metapangenome.evaluate import evaluate_regimes
    from benchmarks.metapangenome.simulate import REGIME_3

    pg_dir, sim_dir = _build_minimal_pangenome_and_sim(
        tmp_path,
        n_r1_replicates=1,
        spike_r1_rep=None,
        include_rna=False,
    )
    sample_truth = _read_tsv(sim_dir / "sample_truth.tsv")
    eval_sids = sorted({r["sample_id"] for r in sample_truth})

    # 1. Relative abundance (0.1 on absent sister species_Y, 0.45 on species_X, 0.45 on species_B)
    rel_tsv = tmp_path / "ext_rel.tsv"
    rel_lines = ["tool\tsample_id\tlevel\tspecies\trel_abundance"]
    for sid in eval_sids:
        rel_lines.append(f"rel_tool\t{sid}\tspecies\tspecies_Y\t0.1")
        rel_lines.append(f"rel_tool\t{sid}\tspecies\tspecies_X\t0.45")
        rel_lines.append(f"rel_tool\t{sid}\tspecies\tspecies_B\t0.45")
    rel_tsv.write_text("\n".join(rel_lines) + "\n")

    # 2. Coverage (10 on absent sister species_Y, 45 on species_X, 45 on species_B -> total 100)
    cov_tsv = tmp_path / "ext_cov.tsv"
    cov_lines = ["tool\tsample_id\tlevel\tspecies\tspecies_coverage"]
    for sid in eval_sids:
        cov_lines.append(f"cov_tool\t{sid}\tspecies\tspecies_Y\t10")
        cov_lines.append(f"cov_tool\t{sid}\tspecies\tspecies_X\t45")
        cov_lines.append(f"cov_tool\t{sid}\tspecies\tspecies_B\t45")
    cov_tsv.write_text("\n".join(cov_lines) + "\n")

    # 3. Explicit unit/scale metadata: RPKM (non-count) vs actual read counts (count)
    rpkm_tsv = tmp_path / "ext_rpkm.tsv"
    rpkm_lines = ["tool\tsample_id\tlevel\tspecies\tscale\tvalue"]
    for sid in eval_sids:
        rpkm_lines.append(f"rpkm_tool\t{sid}\tspecies\tspecies_Y\trpkm\t25.5")
        rpkm_lines.append(f"rpkm_tool\t{sid}\tspecies\tspecies_X\trpkm\t100.0")
        rpkm_lines.append(f"rpkm_tool\t{sid}\tspecies\tspecies_B\trpkm\t100.0")
    rpkm_tsv.write_text("\n".join(rpkm_lines) + "\n")

    cnt_tsv = tmp_path / "ext_counts.tsv"
    cnt_lines = ["tool\tsample_id\tlevel\tspecies\tunit\treads"]
    for sid in eval_sids:
        cnt_lines.append(f"count_tool\t{sid}\tspecies\tspecies_Y\treads\t18")
        cnt_lines.append(f"count_tool\t{sid}\tspecies\tspecies_X\treads\t81")
        cnt_lines.append(f"count_tool\t{sid}\tspecies\tspecies_B\treads\t81")
    cnt_tsv.write_text("\n".join(cnt_lines) + "\n")

    eval_dir = tmp_path / "eval_units"
    evaluate_regimes(
        pangenome_dir=pg_dir,
        sim_dir=sim_dir,
        out_dir=eval_dir,
        external_profile_paths=[rel_tsv, cov_tsv, rpkm_tsv, cnt_tsv],
        n_imputations=4,
    )

    r3_by_method = {
        r["method"]: r
        for r in _read_tsv(eval_dir / "regime_comparison.tsv")
        if r["regime"] == REGIME_3 and r["catalog"] == "external"
    }

    assert r3_by_method["rel_tool"]["absent_sister_false_reads"] == "NA"
    assert math.isclose(float(r3_by_method["rel_tool"]["absent_sister_false_signal"]), 0.1, abs_tol=1e-6)
    assert r3_by_method["rel_tool"]["signal_unit"] == "relative_abundance"

    assert r3_by_method["cov_tool"]["absent_sister_false_reads"] == "NA"
    assert math.isclose(float(r3_by_method["cov_tool"]["absent_sister_false_signal"]), 10.0, abs_tol=1e-6)
    assert r3_by_method["cov_tool"]["signal_unit"] == "coverage"

    assert r3_by_method["rpkm_tool"]["absent_sister_false_reads"] == "NA"
    assert math.isclose(float(r3_by_method["rpkm_tool"]["absent_sister_false_signal"]), 25.5, abs_tol=1e-6)
    assert r3_by_method["rpkm_tool"]["signal_unit"] == "rpkm"

    assert math.isclose(float(r3_by_method["count_tool"]["absent_sister_false_reads"]), 18.0, abs_tol=1e-6)
    assert math.isclose(float(r3_by_method["count_tool"]["absent_sister_false_signal"]), 18.0, abs_tol=1e-6)
    assert r3_by_method["count_tool"]["signal_unit"] == "reads"


def test_case_summary_populates_rna_constitutive_fp_instead_of_na_on_key_match(tmp_path: Path):
    """[Codex Spec #18] RNA normalization keys between rna_copy_adjustment.tsv and case_summary.tsv
    must match so measured 0.000000 (and >0) constitutive RNA FP rates populate constitutive_FP accurately."""
    import json
    from benchmarks.metapangenome import tsv_bytes
    from benchmarks.metapangenome.evaluate import evaluate_regimes
    from benchmarks.metapangenome.simulate import (
        EQUIV_COLUMNS,
        GENE_TRUTH_COLUMNS,
        REGIME_1,
    )

    # 1. The fixture has no constitutive copy-shift gene, so the rate is NA (issue #135), not 0.000000
    pg_dir, sim_dir = _build_minimal_pangenome_and_sim(
        tmp_path,
        n_r1_replicates=2,
        spike_r1_rep=None,
        include_rna=True,
    )
    eval_zero = tmp_path / "eval_rna_zero"
    evaluate_regimes(pg_dir, sim_dir, eval_zero, n_imputations=4, seed=1010)
    rna_case_zero = [
        r for r in _read_tsv(eval_zero / "case_summary.tsv")
        if r["level"] == "paired_rna_copy_adjustment"
    ]
    assert len(rna_case_zero) == 2
    for row in rna_case_zero:
        assert row["baseline_metric"] == "constitutive_FP=NA"
        assert row["augmented_metric"] == "constitutive_FP=NA"
        assert row["interpretation_shift"] == "not_assessed"

    # 2. Constitutive gene with 4x DNA copy gain and proportional RNA transcript gain (true_rna_de=0, true_carriage_da=1):
    # unadjusted RNA calls a false positive (1.000000), while DNA-copy-adjusted RNA measures 0.000000!
    gt_path = sim_dir / "gene_truth.tsv"
    gt_rows = _read_tsv(gt_path)
    for r in gt_rows:
        if r["regime"] == REGIME_1 and r["cluster_id"] == "X_acc1":
            r["true_carriage_da"] = "1"
            r["true_carriage_lfc"] = "2.0"
            r["true_rna_de"] = "0"
            r["true_rna_lfc"] = "0.0"
    gt_path.write_bytes(tsv_bytes(GENE_TRUTH_COLUMNS, gt_rows))

    for eq_name in ("dna_equivalence_augmented.tsv", "rna_equivalence_augmented.tsv"):
        eq_path = sim_dir / eq_name
        eq_rows = _read_tsv(eq_path)
        for r in eq_rows:
            if r["regime"] == REGIME_1 and r["condition"] == "treated" and r["candidates"] == "X_acc1":
                r["reads"] = str(int(r["reads"]) * 4)
        eq_path.write_bytes(tsv_bytes(EQUIV_COLUMNS, eq_rows))

    prov = json.loads((sim_dir / "provenance.json").read_text())
    for fname in ("gene_truth.tsv", "dna_equivalence_augmented.tsv", "rna_equivalence_augmented.tsv"):
        prov["artifacts"][fname] = manifest.sha256(sim_dir / fname)
    (sim_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    eval_shift = tmp_path / "eval_rna_shift"
    evaluate_regimes(pg_dir, sim_dir, eval_shift, n_imputations=4, seed=1111)
    rna_case_shift = next(
        r for r in _read_tsv(eval_shift / "case_summary.tsv")
        if r["level"] == "paired_rna_copy_adjustment" and r["method"] == "em_expected"
    )
    assert rna_case_shift["baseline_metric"] == "constitutive_FP=1.000000"
    assert rna_case_shift["augmented_metric"] == "constitutive_FP=0.000000"
    assert rna_case_shift["interpretation_shift"] == "resolved_copy_confounding"


def test_plot_uses_actual_alpha_and_distinguishes_core_only_baseline_from_external_comparator(tmp_path: Path):
    """[Codex Spec #19] Decomposition figure and method metadata must draw the FDR target line at the
    actual evaluation alpha (e.g. 0.10, not hardcoded 0.05) and label built-in reference_core_only methods
    as 'Core-only baseline' rather than 'External' (reserving 'External comparator' for external tools)."""
    import math
    import matplotlib.pyplot as plt
    from benchmarks.metapangenome.evaluate import (
        build_decomposition_figure,
        evaluate_regimes,
        render_decomposition_figure,
    )

    pg_dir, sim_dir = _build_minimal_pangenome_and_sim(
        tmp_path,
        n_r1_replicates=2,
        spike_r1_rep=None,
        include_rna=False,
    )
    sample_truth = _read_tsv(sim_dir / "sample_truth.tsv")
    gene_truth = _read_tsv(sim_dir / "gene_truth.tsv")
    sample_reg = {r["sample_id"]: r["regime"] for r in sample_truth}

    ext_tsv = tmp_path / "strainpgc_ext.tsv"
    lines = ["tool\tsample_id\tlevel\tspecies\tcluster_id\trel_abundance\tcopy_number_per_cell"]
    for r in sample_truth:
        lines.append(f"strainpgc_ext\t{r['sample_id']}\tspecies\t{r['species']}\t\t{r['true_rel_abundance']}\t")
    for sid, reg in sorted(sample_reg.items()):
        for g in gene_truth:
            if g["regime"] == reg and g["source_type"] != "reference_core" and g["species"] != "species_Y":
                lines.append(f"strainpgc_ext\t{sid}\tgene\t{g['species']}\t{g['cluster_id']}\t\t1.0")
    ext_tsv.write_text("\n".join(lines) + "\n")

    sp_only_ext = tmp_path / "sp_only_ext.tsv"
    sp_lines = ["tool\tsample_id\tlevel\tspecies\trel_abundance"]
    for r in sample_truth:
        sp_lines.append(f"sp_only_ext\t{r['sample_id']}\tspecies\t{r['species']}\t{r['true_rel_abundance']}")
    sp_only_ext.write_text("\n".join(sp_lines) + "\n")

    eval_a10 = tmp_path / "eval_alpha_010"
    rec = evaluate_regimes(
        pangenome_dir=pg_dir,
        sim_dir=sim_dir,
        out_dir=eval_a10,
        external_profile_paths=[ext_tsv, sp_only_ext],
        n_imputations=4,
        alpha=0.10,
        seed=1212,
    )

    comp_rows = _read_tsv(eval_a10 / "regime_comparison.tsv")
    fdr_rows = _read_tsv(eval_a10 / "fdr_power_summary.tsv")

    # Method metadata in TSVs and provenance must separate Core-only baseline vs External comparator
    core_cats = {r["method_category"] for r in fdr_rows if r["catalog"] == "reference_core_only"}
    ext_cats = {r["method_category"] for r in fdr_rows if r["catalog"] == "external"}
    assert core_cats == {"Core-only baseline"}
    assert ext_cats == {"External comparator"}
    prov_by_cat = {m["catalog"]: m for m in rec["method_categories"]}
    assert prov_by_cat["reference_core_only"]["category"] == "Core-only baseline"
    assert prov_by_cat["reference_core_only"]["is_external"] is False
    assert prov_by_cat["external"]["category"] == "External comparator"
    assert prov_by_cat["external"]["is_external"] is True

    # Saved PNG from evaluate_regimes(..., alpha=0.10) must match alpha=0.10 figure (NOT alpha=0.05)
    png_expected_10, _ = render_decomposition_figure(comp_rows, fdr_rows, alpha=0.10)
    png_wrong_05, _ = render_decomposition_figure(comp_rows, fdr_rows, alpha=0.05)
    saved_png = (eval_a10 / "metapangenome_decomposition.png").read_bytes()
    assert saved_png == png_expected_10
    assert saved_png != png_wrong_05

    # Inspect matplotlib axes directly at public seam build_decomposition_figure
    fig = build_decomposition_figure(comp_rows, fdr_rows, alpha=0.10)
    try:
        ax_b = fig.axes[1]
        ref_lines = [ln for ln in ax_b.get_lines() if ln.get_linestyle() == "--"]
        assert len(ref_lines) == 1
        xdata = list(ref_lines[0].get_xdata())
        assert all(math.isclose(float(x), 0.10, abs_tol=1e-9) for x in xdata)
        assert ref_lines[0].get_label() == "Nominal FDR (0.10)"

        _, labels = ax_b.get_legend_handles_labels()
        assert "Nominal FDR (0.10)" in labels
        assert "Core-only baseline + LCA" in labels
        assert "Core-only baseline + EM expected" in labels
        assert "Core-only baseline + EM + MI (Barnard-Rubin)" in labels
        assert "External comparator (strainpgc_ext)" in labels
        assert "External comparator (sp_only_ext)" not in labels
        assert not any(lbl.startswith("External (") and lbl.endswith(("lca)", "em_expected)", "em_mi)")) for lbl in labels)
    finally:
        plt.close(fig)










