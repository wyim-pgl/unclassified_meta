# Benchmark and audit suites

Each folder under `benchmarks/` tests one aspect of `unclassified-meta` and seals its outputs with `MANIFEST.json` or `provenance.json` so downstream scripts and figure builders verify checksums before reading. None of the prioritization, QC, or confidence benchmarks feed scores back into differential abundance counts, EM weights, or structural-zero rules.

## Directory overview

| Suite | Purpose | Entry point |
| :--- | :--- | :--- |
| [metagenomics_eval](metagenomics_eval/README.md) | Synthetic mock metagenomes, ZymoBIOMICS D6300/D6310 species decomposition, and head-to-head EasyMetagenome comparison | `python -m benchmarks.metagenomics_eval.run_benchmark` |
| [cami2_l1_eval](cami2_l1_eval/README.md) | CAMI II marine and plant-associated paired-sample panel weights, taxonomic alias mapping, and genus/species L1 abundance benchmark | `python -m benchmarks.cami2_l1_eval` |
| [domain_repro](domain_repro/README.md) | Four-domain reproducibility audits (`human`, `animal`, `plant`, `environment`), paired 16S/ITS2 marker evaluation, unhit contig census, panel split audit, and Barnard-Rubin MI degrees-of-freedom audit | `bash benchmarks/domain_repro/run_domain_repro.sh` |
| [sim_structural_zero](sim_structural_zero/README.md) | Controlled simulations for ANCOM-BC2 structural zeros, low-depth sparsity, and Barnard-Rubin multiple imputation calibration | `python -m benchmarks.sim_structural_zero.run_sim` |
| [metapangenome](metapangenome/README.md) | Separates species abundance shifts from intra-species accessory gene carriage shifts and DNA copy-driven RNA changes (`reference_baseline`, `reference_core_only`, `augmented_pangenome`) | `python -m benchmarks.metapangenome` |
| [recovery_confidence](recovery_confidence/README.md) | Reporting-only confidence scoring for newly recovered candidates at a matched false-positive burden | `python -m benchmarks.recovery_confidence` |
| [sample_selection](sample_selection/README.md) | Marginal recovery per CPU-hour prioritization for choosing which samples to assemble deeply under a fixed compute budget | `python -m benchmarks.sample_selection` |
| [qc_anomaly](qc_anomaly/README.md) | Domain-, assay-, and batch-stratified multivariate Mahalanobis (Ledoit-Wolf shrinkage) sample QC ranking for human review | `python -m benchmarks.qc_anomaly` |

## Running the local benchmark test suite

```bash
E=/path/to/micromamba/envs
PYTHONPATH=src PATH=$E/unclassified_meta/bin:$PATH \
  UNCLASSIFIED_META_RSCRIPT=$E/unclassified_meta_r/bin/Rscript \
  UNCLASSIFIED_META_NATIVE_DIR=native/target/release \
  python -m pytest -q -p no:warnings \
  tests/test_metagenomics_eval.py \
  tests/test_cami2_l1_eval.py \
  tests/test_domain_repro.py \
  tests/test_unhit_and_merge_audit.py \
  tests/test_metapangenome.py \
  tests/test_sample_selection.py \
  tests/test_qc_anomaly.py
```
