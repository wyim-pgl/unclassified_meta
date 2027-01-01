[Algorithms](Algorithms.md) / Rust helpers and benchmarks

The optional Rust helpers, how they compare with the Python code, and two benchmarks.

* [Optional Rust helpers and how Python calls them](#optional-rust-helpers-and-how-python-calls-them)
* [Python engine and Rust helpers: agreement and speed](#python-engine-and-rust-helpers-agreement-and-speed)
* [Did the species change, or the genes it carries?](#did-the-species-change-or-the-genes-it-carries)
* [Zymo mock community: which step recovers each kit species](#zymo-mock-community-which-step-recovers-each-kit-species)

## Optional Rust helpers and how Python calls them

![Optional Rust helpers and how Python calls them](figures/alg24_native_helpers/alg24_native_helpers.png)

(a) `native.find(tool)`: the switch `UNCLASSIFIED_META_NATIVE`, then three places in a fixed order; a path means the helper runs, `None` means the Python code runs. The table below it applies the rule to three tools on a toy machine. (b) The nine helper calls of the three crates in `native/` (dark red), the Python function each replaces (navy) and what passes through the pipes. (c) Every signal a helper can return and what the Python caller does with it, including the "defer" answer of `um-paf`. (d) `um-em` is not picked up on its own: it is the EM engine selected with `--engine native`, recorded in the manifest.

#### Steps

1. `native.find(tool)` returns `None` when `UNCLASSIFIED_META_NATIVE` is `0`, `false`, `no` or `off`
   (default `1`). Otherwise it returns the first executable among
   `$UNCLASSIFIED_META_NATIVE_DIR/<tool>`, `native/target/release/<tool>` next to the checkout, and `<tool>`
   on `PATH`. Known tools: `um-em`, `um-fragments`, `um-paf` (`native.TOOLS`).
2. Worked example (`input/find_example.tsv`): `um-fragments` exists only in place 2, so `find` returns
   place 2; `um-paf` exists in all three, so place 1 wins; `um-em` exists nowhere, so `find` returns `None`.
   With the switch at `0` all three are `None`. The script applies the search order to the table.
3. Panel b (`input/helpers.tsv`). `um-fragments sam-primary` and `sam-classes --map FILE` read the Bowtie 2
   output pipe as their standard input and return count rows plus the number of fragments; `sam-classes`
   gets the sequence -> feature map as a temporary binary file. `um-fragments kraken2 FILE` and
   `centrifuge [--min-score N] [--min-hitlen N] FILE` stream the IDs of the reads to extract, a separator line
   and `total, classified, low-score, sum h, sum h^2` (the last two are the `io_utils.IdChecksum` of every read ID). `um-fragments centrifuge-audit [--min-score N] [--min-hitlen N]
   [--fallback-taxid ID]... FILE` does the per-read accounting of one sample for the `classify-audit` command
   (`classify_audit._audit_one_sample`) and prints one line of 11 counts: total, unfiltered_any, no_hit,
   classified, named_classified, fallback_only, below_threshold, hl_lt25, hl_25_29, hl_ge30, unclassified.
   `um-fragments control-grid --scores N,.. --hitlens N,.. [--prefix P] [--all-control] FILE` builds the
   threshold grids of one Centrifuge(r) file for `control-summary` (`control._file_grids`): a format line
   `um-fragments control-grid 1`, then one line each for the control and the real reads with the read count
   and the (hit-length cutoff x score bin) counts. `control-summary --threads` runs one file per worker.
   `um-paf cover FILE` and `segments FILE` print integer tables that
   end with `#um-paf<TAB>ok<TAB><rows>`. `um-em fit | impute | resample` reads a job text (`um-em 1`, `params`,
   `key`, `draws`, `block`..., `end`) on standard input and prints `point` / `boot` / `real` records and `end`.
4. `um-fragments` and `um-paf` are used whenever they are found; the result must equal the Python result
   (values, order, error type and message). `um-fragments` is used only for a Bowtie 2 stream of
   `run_bowtie2` that nothing has read, when the text is decoded as strict UTF-8, and for Centrifuge
   thresholds that are plain 64-bit integers. `centrifuge-audit` is used under the same two conditions
   (strict UTF-8, plain 64-bit integer thresholds), only with the default Bloom filter size and fallback
   taxIDs that are non-empty text without surrounding blanks. `control-grid` is used for Centrifuge(r) files
   (not Kraken2), without `--max-real-reads-per-file`, for strict UTF-8 text and 64-bit grid values.
   `um-paf` returns integers only, and Python computes
   `round(100 * matches / block, 2)` and `covered / qlen`.
5. Panel c (`input/outcomes.tsv`). `um-fragments`: exit 3 with a last stderr line
   `UMERR<TAB>kind<TAB>hex text` becomes the exception of Python's own parser (`ValueError`, `KeyError`, or
   that of `int(text)`, `int(float(text))`, `normalise_read_id(text)`); any other non-zero exit is a
   `StepError` (`native.raise_helper_error`). For `centrifuge-audit` the kinds `centrifuge-audit-columns`
   and `centrifuge-blocks` become the `ValueError` of the Python audit (fewer than 6 columns; a read in
   separated blocks), and an answer without 11 fields is a `StepError`. For `control-grid` the kinds
   `control-columns` and `centrifuge-blocks` become the `ValueError` of the Python code; exit 2 (a build
   without the subcommand) and any other format line are a `StepError` that asks for a rebuild. A
   `kraken2` / `centrifuge` answer whose counts do not add up is a `StepError` too. `um-paf`: `#um-paf<TAB>defer<TAB><reason>` hands the file back
   and the Python parser reads it; exit 65 is a `ValueError` with the helper's message; another exit or a
   missing closing line is a `StepError` (`classify.run_um_paf`). `um-em`: a non-zero exit or incomplete
   output is a `RuntimeError` (`em.native_job`). No failure falls back to Python.
6. Panel d. `--engine python` is the default and starts no helper. `--engine native` fails before any work
   when `um-em` is not found. The engine is kept in `UNCLASSIFIED_META_EM_ENGINE` for worker processes.
   Manifests record `"engine": "native"` and `"engine_native": {helper, helper_sha256, generator, seed_derivation,
   sampling, tolerance}` (`em.engine_record`). `em.require_engine_of` refuses EM tables made by the other engine in
   `taxa-uncertainty` and in `taxa-table --merge-panel --merge-mode joint-em`.

#### Where in the code

- `src/unclassified_meta/native.py`: `find`, `enabled`, `version`, `utf8_strict`, `raise_helper_error`
- `src/unclassified_meta/fragments.py`: `_helper_for`, `_helper_rows`, `native_count_primary`,
  `native_count_classes`, `count_primary`, `count_classes`, `count_features`, `run_bowtie2`
- `src/unclassified_meta/extract.py`: `_native_parse`, `_fits_helper`, `parse_kraken2`, `parse_centrifuge`
- `src/unclassified_meta/classify_audit.py`: `_native_audit`, `_audit_one_sample` (uses `extract._fits_helper`)
- `src/unclassified_meta/control.py`: `_native_grids`, `_file_grids`, `NATIVE_GRID_FORMAT`
- `src/unclassified_meta/classify.py`: `run_um_paf`, `parse_paf_cover`, `parse_paf_cover_python`
- `src/unclassified_meta/strains.py`: `read_paf`, `parse_paf`, `parse_cs`
- `src/unclassified_meta/em.py`: `engine`, `set_engine`, `native_binary`, `native_job`, `engine_record`,
  `require_engine_of`, `add_engine_argument`
- `native/um-fragments/README.md`, `native/um-paf/README.md`, `native/um-em/README.md`, `native/Cargo.toml`

#### Limits

- `native/` has three crates (`um-em`, `um-fragments`, `um-paf`). The Centrifuge audit and the control grid
  are subcommands of `um-fragments` (`src/audit.rs`, `src/control.rs`), not crates of their own; the two-pass
  Bloom-filter check for reads in separated blocks is not drawn.
- The toy machine of panel a is invented; no binary was built or run for this slide.
- Left out: the exact job and output formats, exit codes 1 and 2 of `um-fragments` (I/O and usage errors,
  both `StepError`), the known cases where the helper refuses a value Python accepts (`StepError` with the
  advice to rerun with `UNCLASSIFIED_META_NATIVE=0`), `UNCLASSIFIED_META_EM_THREADS`, and timings
  (see `alg25_engine_agreement_speed`).

Files: [`figures/alg24_native_helpers/`](figures/alg24_native_helpers) (input data, script, PNG, PDF, SVG).

## Python engine and Rust helpers: agreement and speed

![Python engine and Rust helpers: agreement and speed](figures/alg25_engine_agreement_speed/alg25_engine_agreement_speed.png)

(a) Wall-clock seconds of nine calls with the Python code (navy) and with the Rust helper (dark red), on a log axis, grouped by helper. The two annotated ratios are the largest (`em.expected_counts` on one large sample, 17×) and the smallest (`strains.read_paf`, 1.1×). (b) What "agree within the convergence tolerance" means for `um-em`: on a toy set of six equivalence classes the certified gap between the log-likelihood and its maximum falls with every EM iteration; both engines may stop only below min(`gap_tol`, `dual_tol`) = 1e-4 nats. The table gives the largest count difference measured between the engines, and the text explains why random draws differ.

#### Steps

1. Panel a reads `input/timings.tsv`. Each row is one call timed with the helper off and on. All numbers are
   development measurements of 2026-12-08 on one shared workstation (Intel Xeon E5-1650 v4, 12 logical cores,
   WSL2, other jobs running), synthetic input, single runs (best of three for the two `um-paf` rows). They
   are copied from the "Timing(s)" sections of `native/um-em/README.md`, `native/um-fragments/README.md` and
   `native/um-paf/README.md` (the `source` column names the file).
2. `um-fragments` and `um-paf` are picked up automatically when built and return the same result as the Python
   code, so only time changes. `um-em` runs only with `--engine native` (default `--engine python`).
3. Panel b reads `input/toy_classes.tsv` (classes A 30, B 12, C 6, AB 24, BC 18, AC 10 reads). The script runs
   plain EM from the even split and, at every iteration, computes the tangent-plane bound
   `max_i grad_i - N` (`grad_i = sum over classes holding i of reads / class proportion`). This bound is an
   upper limit of the distance between the current log-likelihood and its maximum (`em._squarem`, `done`).
4. The dashed line is the stop tolerance `min(GAP_TOL, DUAL_TOL) = min(0.5, 1e-4)` nats
   (`input/agreement.tsv`). The dot is the first iteration under it (17 on the toy); the counts there are
   6.9e-5 reads from the maximum-likelihood counts. Two engines that both stop under the line have
   log-likelihoods within 1e-4 nats of each other, but not the same bytes.
5. The table shows the measured largest difference between the engines: 0.028 reads at the default tolerance
   and 1.4e-8 reads when both are run to a 1e-10 certificate (`native/um-em/README.md`, "Measured"), with the
   limits the tests assert (`COUNT_TOL = 0.25`, `TIGHT_TOL = 1e-5` in `tests/test_native_em.py`).
6. Random parts: the native engine uses `rand_pcg` `Pcg64`, one generator per unit of work seeded from
   (key = seed and sample index, domain, part, replicate index), so a seed gives other draws than numpy and
   the result does not depend on `--threads`. Bootstrap and realization tables are compared as distributions.

#### Where in the code

- `src/unclassified_meta/em.py`: `_squarem` (stop test `done`), `_dual_gap`, `GAP_TOL`, `DUAL_TOL`,
  `expected_counts`, `imputations`, `engine`, `native_job`, `NATIVE_GENERATOR`, `NATIVE_SEED`
- `native/um-em/README.md` (agreement criteria, measured differences, timings), `native/um-em/src/`
- `native/um-fragments/README.md`, `native/um-fragments/tests/bench.py`
- `native/um-paf/README.md`, `native/um-paf/tests/bench.py`
- `tests/test_native_em.py`: `COUNT_TOL`, `TIGHT_TOL`

#### Limits

- The timings are single runs on a loaded machine with synthetic input; no real-data run was timed, and
  `panel-quant` / `taxa-table` were not timed end to end.
- The toy uses plain EM and the tangent-plane bound only. The code accelerates with SQUAREM, adds the dual
  bound (`_dual_gap`) and a Newton polish, and solves laminar groups in closed form.
- The script did not run either engine; the toy numbers come from the numpy lines in the script.
- `um-fragments centrifuge-audit` (the `classify-audit` helper) and `um-fragments control-grid` (the
  `control-summary` helper) have no timing in `native/um-fragments/README.md`, so they have no bar.
- Left out: `em.imputations` timing (201.0 s -> 65.5 s, 1 thread), the 3-thread row, the
  `parse_centrifuge` row with thresholds, and the distribution criteria (means within 5 standard errors,
  variance ratio 0.6-1.67).

Files: [`figures/alg25_engine_agreement_speed/`](figures/alg25_engine_agreement_speed) (input data, script, PNG, PDF, SVG).

## Did the species change, or the genes it carries?

![Did the species change, or the genes it carries?](figures/alg26_metapangenome/alg26_metapangenome.png)

Benchmark code (`benchmarks/metapangenome`), not a pipeline command. (a) The three catalogs and three read-assignment methods the benchmark crosses, and its three simulated regimes. (b) A worked example of regime 1: one species, three core and three accessory genes, one control and one treated sample. Gene depth divided by the depth of the species' core genes gives copies per cell; the lower table shows that a species estimate from all reference genes falls although the species did not change, while the core-only estimate stays flat. (c) Copies per cell of the six genes in both samples; the dashed line is one copy per cell.

#### Steps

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

#### Where in the code

- `benchmarks/metapangenome/evaluate.py`: `_quantify_sample_classes`, `_species_table_da_fit`,
  `_gene_carriage_table_fit`, `_ols_two_group_fit`, `_pool_or_single_test`,
  `check_structural_zero_no_threshold`, `evaluate_regimes`
- `benchmarks/metapangenome/simulate.py`: `simulate_regimes` (`_regime_spec`)
- `benchmarks/metapangenome/pangenome.py`: `augment_pangenome`, `GeneCluster`
- `benchmarks/metapangenome/__init__.py`: `main` (options and defaults)
- `benchmarks/metapangenome/README.md`

#### Limits

- The toy has one sample per group, so it shows the arithmetic only; the test needs at least two samples
  per group. The toy numbers are invented, with the carriage values of regime 1.
- With one species the relative abundance is always 1, so the slide shows depth (reads per bp).
- Left out: the species-level test with its median bias correction (`_species_table_da_fit`), the paired
  RNA layer and DNA-copy adjustment, the FDR and power tables (empirical FDR is the mean false discovery
  proportion per replicate), `case_summary.tsv`, external comparators (`--external-profiles`),
  the train/evaluation isolation checks, and how reads are assigned to clusters (equivalence classes).
- The script does not import the benchmark; the numbers were not checked by running it.

Files: [`figures/alg26_metapangenome/`](figures/alg26_metapangenome) (input data, script, PNG, PDF, SVG).

## Zymo mock community: which step recovers each kit species

![Zymo mock community: which step recovers each kit species](figures/alg27_zymo_benchmark/alg27_zymo_benchmark.png)

Benchmark script `benchmarks/metagenomics_eval/zymo_decomposition.py`; toy numbers. (a) The order of rules that decide whether a reference title or taxID is one of the kit species, applied to eight titles; the last column names the rule that decided. (b) One sample of 1,000 input fragments: counts per kit species after the baseline classifier, a larger database, and assembly plus panel; the recovery stage of each species; the remainder not assigned at the rank; and the L1 error against the expected shares. (c) Expected share and the shares found by the baseline and after assembly. (d) Expected shares are looked up by sample or by mixture label (even, log).

#### Steps

1. Matching (`_match_kit_species`). Rule 1: a title with a virus, phage, plasmid, satellite, viroid or
   transposon word, or taxID 12450, is never a kit species. Rule 2: a taxID decides when present; a known
   strain taxID is mapped to its species taxID (511145 -> 562) and looked up in the kit list; with
   `--nodes` the species is found on the path in `nodes.dmp`; a kit species among the lineage names also
   counts; any other taxID is not a kit species. Rule 3: without a taxID, a title holding `-like` is
   rejected (panel bins labeled "<title>-like"). Rule 4: the title must be a kit name or synonym
   (`Lactobacillus fermentum` -> `Limosilactobacillus fermentum`), alone or followed by a strain designation
   (`str.`, `strain`, `subsp.`, a token with a digit, or a designation such as `EGD-e`); a plain capitalized
   word after the name is not a designation.
2. The script applies these rules to `input/labels.tsv` with the regular expressions copied from the code.
3. Counts of all features that match one kit species are summed per sample for each step
   (`_profile_species_lookup`). All steps must report the same input total, which is the denominator.
4. `recovery_stage` (`decompose_zymo`): `baseline_detected` when the baseline count is at least
   `--min-count` (default 1.0); otherwise `db_expansion_only` when the `--expanded-db` count is; otherwise
   `assembly_recovered` when the `--assembly` count is; otherwise `still_missed`. Toy: two species at the
   baseline, one with the larger database, one after assembly.
5. Features that match no kit species are extra candidates: `non_kit_taxon`, `sequence_only_unresolved`
   (panel classes unmatched, like, protein_like) or `unresolved_at_rank`. Unassigned at the rank = input
   - kit counts - `non_kit_taxon` counts: 1,000 - 440 - 10 = 550 at the baseline, 78 after assembly.
6. Expected shares (`--expected-tsv`, column `expected_read_prop`; `_match_expected_row`): the one row that
   names the sample wins; otherwise rows with a blank sample whose `mixture` equals the sample's label from
   `--mixtures sample=even|log` (case ignored). No match leaves the error NA.
7. `read_prop_l1_<step>` = sum over kit species of |count / input - expected_read_prop|:
   0.560 (baseline), 0.345 (larger DB), 0.090 (assembly) on the toy.

#### Where in the code

- `benchmarks/metagenomics_eval/zymo_decomposition.py`: `normalize_species_label`, `_match_kit_species`,
  `REFERENCE_SUFFIX_RE`, `STRAIN_DESIGNATION_RE`, `LIKE_LABEL_RE`, `NON_TARGET_ORIGIN_RE`,
  `_profile_species_lookup`, `_unresolved_category`, `_resolve_stage_totals`, `_load_expected_table`,
  `_match_expected_row`, `decompose_zymo`, `main`
- `benchmarks/metagenomics_eval/adapters.py`: `UNRESOLVED_CLASSES`, `MethodProfile`
- `benchmarks/metagenomics_eval/README.md`

#### Limits

- All counts and expected shares are invented (four of the ten kit species); the real kit proportions are
  not shown. The script did not run `zymo_decomposition.py`.
- `zymo_decomposition.py` scores the ten Zymo kit species.
- The script's matcher leaves out the `--nodes` taxonomy walk and the lineage rule.
- The decomposition has no host or decoy class: fragments without a call at the scored rank are one
  remainder. Detection precision, recall, Bray-Curtis, RMSE, Spearman and decoy rates belong to
  `score_benchmark.py`, which scores the synthetic mock cohort, not the Zymo samples.
- Left out: `expected_genome_prop` (stored, no error computed), external profiles (`--external`),
  `assembly_unique_count`, `reconciliation_status`, and the sealed outputs (`zymo_species_decomposition.tsv`,
  `zymo_extra_candidates.tsv`, `zymo_summary.tsv`, `zymo_report.md`).

Files: [`figures/alg27_zymo_benchmark/`](figures/alg27_zymo_benchmark) (input data, script, PNG, PDF, SVG).
