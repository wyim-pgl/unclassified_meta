# Metapangenome benchmark

This benchmark tests how an incomplete bacterial reference genome confuses two distinct biological shifts: a change in a species' cellular abundance across conditions, and a turnover in which strains (and accessory gene blocks) that species carries at constant cellular abundance. It compares an unaugmented reference baseline against a metapangenome augmented from independent discovery unclassified contigs, crossed with three read-assignment methods (`lca`, `em_expected`, and `em_mi` using `unclassified_meta.em` multiple imputation with Barnard-Rubin pooling).

Run all commands from the repository root with the `unclassified_meta` environment on `PATH`.

```bash
export PYTHONPATH=src:.
python -m benchmarks.metapangenome augment \
  --synthetic-inputs work/metapangenome/discovery_inputs \
  --shared-identity 0.95 \
  --out work/metapangenome/augmented

python -m benchmarks.metapangenome simulate \
  --pangenome work/metapangenome/augmented \
  --replicates 20 \
  --samples-per-group 5 \
  --reads-per-sample 6000 \
  --out work/metapangenome/simulated

python -m benchmarks.metapangenome evaluate \
  --pangenome work/metapangenome/augmented \
  --sim work/metapangenome/simulated \
  --imputations 16 \
  --p-adjust BH \
  --out work/metapangenome/evaluation
```

To build a catalog from your own frozen discovery cohort instead of `--synthetic-inputs`, pass `--reference-fasta`, `--reference-metadata`, `--discovery-fasta`, and `--discovery-metadata` to `augment`. Every step writes into a dedicated directory and seals all outputs in `provenance.json`. Downstream steps verify upstream seals before reading any file.

## Provenance and train/evaluation isolation

`augment` writes `gene_clusters.tsv` and `pangenome.fa`. Each augmented gene cluster records its origin and attribution basis so discovery data cannot silently leak into evaluation or force a multi-species mobile element onto a single species.

| Column | Description |
|---|---|
| `cluster_id` | Stable identifier in `pangenome.fa` (reference gene ID or `aug_cluster_NNNN`). |
| `source_type` | `reference_core`, `reference_accessory`, or `unclassified_contig_augmented`. |
| `assigned_species` | Concrete species ID, or `species_unresolved` when homologous sequences (`>= --shared-identity`, default `0.95`) or contig anchors span two or more species. |
| `attribution_evidence` | `reference_genome`, `core_linkage`, `contig_synteny`, `shared_homolog_unresolved`, or `unlinked_unresolved`. |
| `length_bp` | Nucleotide length used for gene and core depth normalization. |
| `shared_across_species` | `true` when cross-species homology (`>= --shared-identity`) is detected; `false` otherwise. |
| `discovery_samples` | `\|`-joined discovery sample IDs contributing to an augmented cluster (blank for reference genes). |
| `source_genomes` | `\|`-joined contributing reference or discovery isolate genome IDs. |

`simulate` and `evaluate` check both `discovery_samples` and all recorded `source_genomes` against the evaluation cohort (`sample_truth.tsv` and `provenance.json`). Any sample or genome overlap raises `ValueError`.

## Simulation regimes

`simulate` draws evaluation reads once per sample from held-out evaluation strain sequences (`eval_strains.fa`) and aligns the exact same read multiset against both the unaugmented reference baseline and the augmented metapangenome:

1. `regime_1_accessory_shift_fixed_species`: Focal species `species_X` stays at constant cellular abundance between `control` and `treated`, while strain carriage of novel accessory block `A_X` shifts (`0.10 -> 0.85`, replacing reference-strain accessory genes `0.90 -> 0.15`). When paired RNA is enabled (default), one shifting novel accessory gene is transcribed constitutively (`true_rna_lfc = 0.0` per DNA copy despite the DNA copy gain) and the remaining shifting novel accessory genes are transcriptionally upregulated (`true_rna_lfc = +2.4` per DNA copy).
2. `regime_2_species_shift_fixed_strains`: Strain composition within `species_X` stays fixed (`0.50` carriage in both groups), while `species_X` cellular load increases `2.5x` (`log2(2.5)` relative to constant background species).
3. `regime_3_absent_sister_species`: Sister species `species_Y` shares `97%` homologous core genes and a `98%` mobile homolog with `species_X`, while `species_Y` is absent (`true_rel_abundance == 0.0` in all samples).

Structural zeros follow ANCOM-BC2's exact rule (`count == 0` for every sample in a condition group). Fractional expected counts from `em.expected_counts` are never thresholded or rounded, structural-zero features receive `NaN` rather than fabricated `LFC`/`SE`/`p` values, and per-imputation structural-zero rates under `em_mi` (`absent_sister_imputation_sz_rate`) are reported descriptively without entering `em.rubin` pooling.

## Outputs and external pangenome comparators

`evaluate` seals `regime_comparison.tsv`, `fdr_power_summary.tsv`, `case_summary.tsv`, `rna_copy_adjustment.tsv` (when paired RNA tables are present), and a two-panel figure (`metapangenome_decomposition.png` at 300 dpi and vector `metapangenome_decomposition.pdf`) separating the effect of pangenome augmentation from the read-assignment method. Empirical FDR is computed as the mean per-replicate false discovery proportion across independent simulation replicates (with pooled discoveries reported separately in `pooled_fdr`).

To compare MIDAS v3, StrainPGC, or species-only profilers on the same evaluation samples and matching estimands (species relative abundance and intra-species gene copy number per cell), format each tool's output as a TSV and pass `--external-profiles` once per tool:

```bash
python -m benchmarks.metapangenome evaluate \
  --pangenome work/metapangenome/augmented \
  --sim work/metapangenome/simulated \
  --external-profiles work/external/midas3.tsv \
  --external-profiles work/external/strainpgc.tsv \
  --out work/metapangenome/evaluation_with_external
```

External profile TSVs take `sample_id`, `species` (or `species_id`), optional `tool` (defaults to the filename stem), optional `level` (`species` or `gene`), optional `unit` / `scale` (`reads`, `counts`, `relative_abundance`, `proportion`, `coverage`, `rpkm`, etc.), a species signal column (`rel_abundance`, `species_coverage`, `median_marker_coverage`, `reads`, `counts`, or `value` with `unit`/`scale`) on species rows, and `cluster_id` (or `gene_id`) with `copy_number_per_cell` (or `copy_number`) on intra-species gene rows. All evaluation samples must be present for each submitted level; unsubmitted levels (for example, species-only comparators without gene predictions) report `NA` on unassessed metrics, and `absent_sister_false_reads` is populated only when the species signal unit represents read or fragment counts (with raw values preserved in `absent_sister_false_signal` and `signal_unit`).
