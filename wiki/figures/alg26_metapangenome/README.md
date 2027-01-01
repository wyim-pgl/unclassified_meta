# Did the species change, or the genes it carries?

**Caption.** Benchmark code (`benchmarks/metapangenome`), not a pipeline command. (a) The three catalogs
and three read-assignment methods the benchmark crosses, and its three simulated regimes. (b) A worked
example of regime 1: one species, three core and three accessory genes, one control and one treated sample.
Gene depth divided by the depth of the species' core genes gives copies per cell; the lower table shows
that a species estimate from all reference genes falls although the species did not change, while the
core-only estimate stays flat. (c) Copies per cell of the six genes in both samples; the dashed line is one
copy per cell.

## Steps

1. Catalogs (`CATALOG_MODES` in `evaluate.py`): `reference_baseline` sums the reads of every reference gene
   of a species; `reference_core_only` and `augmented_pangenome` sum only `reference_core` genes.
   `augmented_pangenome` also holds gene clusters recovered from unclassified contigs
   (`unclassified_contig_augmented`); clusters shared across species count for no species
   (`species_unresolved`). Methods (`ASSIGNMENT_METHODS`): `lca`, `em_expected` (`em.expected_counts`),
   `em_mi` (`em.imputations`, `--imputations 16`, pooled with `em.rubin`).
2. Regimes (`simulate.py`): 1, carriage of a new accessory block goes 0.10 -> 0.85 (reference accessory
   genes 0.90 -> 0.15) at constant species load; 2, species load x 2.5 at a fixed strain mix (0.50);
   3, a sister species with 97 % identical core genes is absent.
3. Worked example (`input/genes.tsv`). Core depth = sum of core reads / sum of core bp = 800 / 4,000 =
   0.200 in both samples.
4. Copies per cell of a gene = (reads / bp) / core depth, as in the `accessory_carriage_rmse` block of
   `evaluate_regimes`. Example: n1 in the treated sample, (170 / 1,000) / 0.200 = 0.85.
5. The value that is tested per sample is `log2((reads + 0.5) / bp) - log2((core reads + 0.5) / core bp)`
   (`_gene_carriage_table_fit`); the last column is treated minus control of that value.
6. Species depth by catalog: all reference genes, (800 + 270) / 5,500 = 0.195 and (800 + 45) / 5,500 =
   0.154, a log2 change of -0.34; core genes only, 0.200 and 0.200, no change. The benchmark then divides
   each species' depth by the sum over species to get relative abundance (`_quantify_sample_classes`).
7. Test: a two-group fit (treated - control) on the per-sample values, `--samples-per-group 5` by default,
   `--p-adjust BH`, called at `--alpha 0.05`. A gene, or the core of its species, with count == 0 in every
   sample of a group is a structural zero and gets NaN, not an estimate
   (`check_structural_zero_no_threshold`).

## Where in the code

- `benchmarks/metapangenome/evaluate.py`: `_quantify_sample_classes`, `_species_table_da_fit`,
  `_gene_carriage_table_fit`, `_ols_two_group_fit`, `_pool_or_single_test`,
  `check_structural_zero_no_threshold`, `evaluate_regimes`
- `benchmarks/metapangenome/simulate.py`: `simulate_regimes` (`_regime_spec`)
- `benchmarks/metapangenome/pangenome.py`: `augment_pangenome`, `GeneCluster`
- `benchmarks/metapangenome/__init__.py`: `main` (options and defaults)
- `benchmarks/metapangenome/README.md`

## Limits

- The toy has one sample per group, so it shows the arithmetic only; the test needs at least two samples
  per group. The toy numbers are invented, with the carriage values of regime 1.
- With one species the relative abundance is always 1, so the slide shows depth (reads per bp).
- Left out: the species-level test with its median bias correction (`_species_table_da_fit`), the paired
  RNA layer and DNA-copy adjustment, the FDR and power tables (empirical FDR is the mean false discovery
  proportion per replicate), `case_summary.tsv`, external comparators (`--external-profiles`),
  the train/evaluation isolation checks, and how reads are assigned to clusters (equivalence classes).
- The script does not import the benchmark; the numbers were not checked by running it.
