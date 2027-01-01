# Metagenomics & EasyMetagenome Benchmark Harness

Benchmark framework comparing baseline read classifiers and EasyMetagenome (`KneadData` -> `Kraken2+Bracken` / `MetaPhlAn 4` -> `MEGAHIT`) against `unclassified_meta` (`run` -> `panel-build` -> `panel-quant --ambiguous em` -> `panel-taxonomy` -> `taxa-table --merge-panel`).

## Modules

- `generate_mock.py`: Synthesizes ground-truth paired-end mock metagenomic cohorts with:
  - In-DB microbial species (including an abundance-imbalanced sister pair sharing an identical operon to separate `LCA`, `even-split`, and `SQUAREM EM`)
  - **Held-out species** strictly excluded from `core_db` / `kraken2_db` while retaining a DB sister (measuring held-out false assignment vs recovery)
  - **Viral spike-ins**: partially classified (`same`), nucleotide-divergent (`like`), protein-only synonymous-divergent (`protein_like`), and de novo novel (`unmatched`)
  - **Host & rRNA decoys** carrying short conserved motifs to test decoy false-positive resistance
  - Offline `kraken2-build` database construction and sequence k-mer Centrifuger per-read outputs (`.cfr.tsv`)
- `adapters.py`: Standardized parsers converting Kraken2 reports, Bracken (`.bracken` & combined tables), Centrifuger per-read (`LCA` & `even-split`), `centrifuger-quant` (formats 0 & 3), EasyMetagenome (`KneadData` QC, `MetaPhlAn 4`, `MEGAHIT`), and `unclassified_meta` (`full-pipeline` / `taxa-table --merge-panel`) into a common `MethodProfile`. A parent `ledger.tsv` is read only when `MANIFEST.json` records `step == "taxa-table --merge-panel"` and matches the recorded `taxa_dir` / `taxa_manifest_sha256`.
- `score_benchmark.py`: Computes overall and stratified detection precision / recall / F1 (`in_db`, `held_out`, `viral_divergent`), quantification error (L1, Bray-Curtis, RMSE, Spearman $\rho$), decoy false-positive rate from fragment origins, held-out false-assignment / sister spillover rates, and wall-clock / peak RSS metrics (`step_resources.tsv`, sealed inside `MANIFEST.json`). Total-input read proportions (`true_prop`, `pred_prop`, bounded in `[0, 1]` on a shared per-sample `sample_input_total` denominator across all methods and negative controls) are reported separately from within-microbial composition (`true_composition_prop`, `pred_composition_prop`, summing to `1.0` across resolved microbial taxa).
- `run_benchmark.py`: Local end-to-end runner comparing Kraken2 & Centrifuger baselines against `unclassified_meta` recovery and sealing `step_resources.tsv` together with the benchmark tables. Defaults `--panel-min-cover` to `0.25` when running `panel-taxonomy` so short conserved motifs on held-out species contigs remain sequence-only features rather than collapsing into in-DB sister species, while intraspecific strain contigs ($\ge 25\%$ classifier hit coverage) still merge into their in-DB species rows.
- `zymo_decomposition.py`: Per-mixture ZymoBIOMICS D6300/D6310 (PRJEB29504) species decomposition separating `baseline_detected`, `db_expansion_only`, `assembly_recovered`, `still_missed`, non-kit extra candidates, and unresolved sequence-only contigs.
- `easymetagenome_compare.sbatch`: Slurm script for head-to-head EasyMetagenome vs `unclassified_meta full-pipeline` runs. Shared Stage 1 preprocessing writes to `$OUTDIR/shared_preprocess/01_preprocess`, disjoint from both `$UM_DIR/full_run` and `$OUTDIR/easy_metagenome`.
- `plot_benchmark.py`: Generates Okabe-Ito colorblind-safe PNG (300 dpi) and PDF summary figures.

The local `cfr` track writes Centrifuger-format records with the synthetic k-mer matcher. Its scores and resource rows use `mock_kmer` labels. Profiling a native Centrifuger run requires the classifier's own per-read files. The Kraken2 track runs the installed Kraken2 executable.

Taxonomic precision and recall count explicit calls at the scored rank. Unnamed, “like”, and protein-only panel features remain unresolved at species rank. If their sequences match a unique mock truth source, the scorer records that source in `sequence_truth_key`. The separate `sequence_only_truth_taxa` count reports distinct truth-present taxa supported in this way and missed by the taxonomic calls. Tied sequence matches are left unresolved. Read-level error rates require per-fragment assignments; unmeasured rates appear as NA.

Read-level error rates use every input fragment, including unclassified and filtered fragments. For each sample the scorer checks the number of fragments from each mock taxon against `truth.tsv` and each decoy source against `truth_decoys.tsv` when supplied. A mismatch stops scoring. A sample with only aggregate data or opaque fragment IDs has unassessed (NA) read-level metrics.

For Zymo recovery, supply the classifier's `nodes.dmp` with `zymo_decomposition.py --nodes` to resolve strain taxIDs to kit species. All stages must describe the same cleaned input. A reported input total supplies the denominator for every stage of that sample. Conflicting totals stop scoring. When the total is unknown, counts remain available and shares and composition errors are NA. The stage-specific remainder columns count all input fragments without a taxonomic assignment at the scored rank, including sequence-only panel counts. The extra-candidate table gives the individual sequence-only counts and shares. A native panel classifier taxID needs a path to the requested rank, an explicit rank or ranked lineage, or a known kit mapping. The extra-candidate table marks unsupported taxIDs `unresolved_at_rank`.

## Quick Local Run

```bash
E=/path/to/micromamba/envs
PYTHONPATH=src:. PATH=$E/unclassified_meta/bin:$PATH \
  python -m benchmarks.metagenomics_eval.run_benchmark \
  --outdir benchmarks/metagenomics_eval/example_output \
  --depth 1.0 -t 1
```

## Run Unit & Integration Tests

```bash
E=/path/to/micromamba/envs
PYTHONPATH=src:. PATH=$E/unclassified_meta/bin:$PATH \
  python -m pytest -q tests/test_metagenomics_eval.py
```
