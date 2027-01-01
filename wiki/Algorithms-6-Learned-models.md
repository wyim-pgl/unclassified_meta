[Algorithms](Algorithms.md) / Learned models: evidence layers and benchmarks

Each learned model is an added layer that is compared with the existing rule on held-out data.

* [A learned evidence layer for contigs without a database hit](#a-learned-evidence-layer-for-contigs-without-a-database-hit)
* [Grouping the contigs of one unknown organism into a bin](#grouping-the-contigs-of-one-unknown-organism-into-a-bin)
* [A calibrated confidence score for newly recovered taxa](#a-calibrated-confidence-score-for-newly-recovered-taxa)
* [Choosing which samples to analyze deeper within a CPU budget](#choosing-which-samples-to-analyze-deeper-within-a-cpu-budget)
* [Ranking samples for QC review by a multivariate anomaly score](#ranking-samples-for-qc-review-by-a-multivariate-anomaly-score)

## A learned evidence layer for contigs without a database hit

![A learned evidence layer for contigs without a database hit](figures/alg19_learned_unhit_classification/alg19_learned_unhit_classification.png)

Proposed design; only panel a runs today. (a) The implemented census: a contig counts as "no hit" when its category is `unclassified` and its best hit is empty. In the toy run 3 of 8 contigs have no hit and carry 180 of the 4,000 unclassified reads used (4.5%), which passes the gate. (b) The proposed layer: public models trained on sequence would label no-hit contigs and open reading frames and write the result to a separate column of `hit_evidence.tsv`. (c) The constraints the proposal fixes, and the planned comparison of alignment only against alignment plus the learned layer on taxa held out of the reference.

#### Steps

1. `python benchmarks/domain_repro/unhit_and_merge_audit.py unhit-census --run LABEL=RUN_DIR -o OUT` reads the
   sealed `contigs/contigs.fa`, `tables/contig_category.tsv`, `tables/contig_counts.tsv` and
   `tables/input_summary.tsv` of each run (panel a, file sheets).
2. A contig is "no hit" when `category == unclassified` and `best_hit` is empty (panel a, table rows c5, c6, c8).
3. The census sums the reads mapped back to these contigs and divides by `reads_used` of `input_summary.tsv`
   (the reads that were actually assembled; `unclassified_reads` when that column is absent). It also counts
   six-frame open reading frames of at least `--min-orf-aa` (default 60) amino acids (`--orf-mode stop_to_stop`).
4. Gate (panel a, box): `proceed_to_ml_evidence_eval` when the share is at least `--min-unhit-read-pct`
   (default 2.0) or the number of no-hit contigs is at least `--min-unhit-contigs` (default 25); otherwise
   `stop_small_unhit_pool`. Outputs: `unhit_contig_census.tsv`, `unhit_contigs_detail.tsv`, sealed.
5. Proposed (panel b): run candidate public models on the no-hit contigs and open reading frames only, and add
   their label as a separate column of `hit_evidence.tsv`; record model name, version and weight hash in
   `provenance.json`.
6. Proposed (panel c): keep counts, EM values and existing calls identical with the option on or off, and compare
   recovery and false assignments per held-out level with and without the layer.

#### Where in the code

- `benchmarks/domain_repro/unhit_and_merge_audit.py`: `run_unhit_census`, `count_6frame_orfs`, `build_parser`
  (options and defaults).
- `tests/test_unhit_and_merge_audit.py` (gate values).
- No code exists for the learned layer. `hit_evidence.tsv` is written by `src/unclassified_meta/taxa.py`.

#### Limits

- The learned layer, its option name and its output column are not implemented; panel b and c follow the open
  issue "learned classification for contigs/ORFs with no hit". The tool types named are candidates only.
- The labels in the panel c table are illustrative values typed into `input/contigs.tsv`, not model output.
- The toy has too few contigs to pass the contig-count threshold; it passes on the read share alone.
- Open reading frames are mentioned but not counted in the toy (no sequences in `input/`).
- The census script was read, not run, for this slide; the gate arithmetic is re-implemented in the slide script.

Files: [`figures/alg19_learned_unhit_classification/`](figures/alg19_learned_unhit_classification) (input data, script, PNG, PDF, SVG).

## Grouping the contigs of one unknown organism into a bin

![Grouping the contigs of one unknown organism into a bin](figures/alg20_contig_bin/alg20_contig_bin.png)

`contig-bin` on six toy contigs. (a) Inputs: length, GC, reference hit and read counts in six samples; the plot shows coverage as log(1 + reads per kb). (b) Evidence for pairs of contigs: GC difference, tetranucleotide (TNF) cosine similarity, Pearson and cosine similarity of coverage, and paired-end mate bridges, with the linking rule and the complete-linkage merge steps. (c) Result: c1, c2 and c3 form `bin_0001`; c4 and c5 fit but c5 has a reference hit, so the pair is only listed in `split_diagnosis.tsv`; c6 follows c1 across samples but differs in GC and stays alone. No model is trained: every threshold is a fixed option.

#### Steps

1. `unclassified-meta contig-bin --run RUN -o OUT [--bam FILE]` reads the sealed `contigs/contigs.fa`,
   `tables/contig_category.tsv` and `tables/contig_counts.tsv`. It has no metadata or group argument (panel a).
2. A contig can be binned when it is at least `--min-bin-contig-len` (500) bp long and has no reference hit
   (`--include-protein-like` also admits DIAMOND blastx contigs).
3. Per contig: GC fraction and the 136 reverse-complement-merged 4-mer frequencies (pseudocount 1, unit length).
   Per pair: TNF cosine similarity, Pearson r and cosine of log(1 + reads per kb) across samples, and the number
   of read pairs that bridge the ends of two contigs (`--min-mapq` 10, `--max-end-dist` 1000) (panel b, table).
4. A pair is linked when the GC difference is at most `--max-gc-diff` (0.05) and either mates are at least
   `--min-mate-links` (3) with TNF at least `--min-tnf-sim-mate` (0.85), or r is at least `--min-cov-corr` (0.90),
   cosine at least `--min-cov-cosine` (0.92) and TNF at least `--min-tnf-sim` (0.92). Coverage counts only with at
   least `--min-samples-coabundance` (6) samples and `--min-total-reads` (20) reads in two or more samples.
5. Inside each connected group, clusters merge by complete linkage, best mean pair score first; every pair across
   two clusters must pass the GC, coverage and TNF floor checks, and the mean TNF must reach the threshold
   (panel b, numbered merges). Contigs with different nucleotide reference hits never merge. The code keeps running
   totals per pair of neighboring clusters and a heap of candidate merges, so a merge does not rescan all pairs;
   the result is the same.
6. Outputs (panel c): `contig_bins.tsv`, `bin_summary.tsv`, `split_diagnosis.tsv`, sealed with `MANIFEST.json`.
   `split_diagnosis.tsv` lists pairs that pass step 4 but sit in two default panel rows
   (`anchored_vs_unmatched`, `multi_reference_hit`) and pairs in one row with incompatible composition
   (`lumped_incompatible`).
7. `panel-build --contig-bins OUT` (off by default) turns the members of a bin into one feature
   `denovo|bin_0001|unmatched`; without it each such contig is its own row.

#### Where in the code

- `src/unclassified_meta/contig_bins.py`: `_composition_features`, `_PairMetrics`, `_candidate_evidence_pairs`, `_pair_edge_evidence`,
  `_complete_linkage_bins`, `_extract_mate_bridges`, `_diagnose_splits`, `add_arguments`, `run_contig_bin`,
  `read_contig_bins`.
- `src/unclassified_meta/panel.py`: `define_features` (`contig_bins` argument), `run` (`--contig-bins`).
- `src/unclassified_meta/cli.py`: `contig-bin`, `panel-build --contig-bins`.

#### Limits

- TNF similarities and mate-bridge counts are toy values given in `input/pairs.tsv`; the slide does not compute
  them from sequences or alignments. Coverage statistics, links, merges and the split pair are computed by the
  script from `input/`.
- The toy bins and the split row were checked against `contig_bins._PairMetrics`,
  `_complete_linkage_bins` and `_diagnose_splits` of this worktree (same bin c1, c2, c3; same
  `anchored_vs_unmatched` pair c4, c5).
- The pair score (0.5 TNF + 0.5 r, plus 0.05 per mate bridge up to 20) is shown only as a number.
- The earlier proposal named learned binners (VAMB, SemiBin2 type); the implemented command uses no learned model.
- `lumped_incompatible` and `multi_reference_hit` rows are not in the example.

Files: [`figures/alg20_contig_bin/`](figures/alg20_contig_bin) (input data, script, PNG, PDF, SVG).

## A calibrated confidence score for newly recovered taxa

![A calibrated confidence score for newly recovered taxa](figures/alg21_recovery_confidence/alg21_recovery_confidence.png)

The recovery-confidence benchmark on invented data. (a) The evidence columns that enter the model, the columns that never do, and the four data splits: train fits the ridge logistic regression, dev recalibrates it and fixes the thresholds, test and external are only scored. (b) Seven test candidates with their evidence, the existing rule's call, the probability and the truth; below, correct and false calls of the rule, a unique-read ranking and the model, at the fixed thresholds and at the rule's number of false calls. (c) Reliability curve of the test probabilities in tenths, and the held-out comparison rule.

#### Steps

1. Build one table with a row per sample and candidate taxon (panel a). Features (`model.FEATURES`):
   `unique_reads` as log(1 + n), `unique_fraction`, `bootstrap_cv`, `identity`, `breadth`, `score_margin`,
   `tail_p`. The toy has three of them. Missing values take the training median; features are centered and scaled
   with training mean and SD.
2. `python -m benchmarks.recovery_confidence fit --table T --out MODEL`: on `train` rows, logistic regression with
   a free intercept and a unit ridge penalty on the slopes (panel a, first box; weights in panel b).
3. On `dev` rows, a sigmoid recalibration of the training logit, slope shrunk toward one. The existing rule's
   false calls on dev set the allowance; the lowest score threshold within it is stored for the model and for the
   unique-read ranking (panel a, second box; "p >= 0.27" in panel b).
4. `score` appends `recovery_probability` to `scores.tsv`; `evaluate --table TEST --model MODEL --out OUT`
   (`--bootstrap` 1000, `--seed` 104729) compares rule, unique-read ranking and model on `test` and `external`
   rows (panel b, lower table): calls at the fixed thresholds (`locked_*`) and correct calls when each ranking is
   cut at the rule's observed false calls (`matched_*`), with a paired bootstrap interval over independent units.
5. `calibration.tsv`: mean probability and observed fraction present per tenth of probability, and the Brier
   score (panel c).
6. Decision (panel c): `eligible_for_figure_review` only when, in the test set, its reference-holdout stratum and
   every cohort named with `--external-truth-dataset`, the interval against both baselines lies above zero and the
   fixed threshold adds correct calls without more false calls than the rule; `retain_existing_figure` when one of
   these fails; `pending_independent_evidence` when a cohort or its evidence is missing.
7. Leakage guards (panel a): a sample, unit or source genome may belong to one split and unit only; test and
   external rows may not reuse identifiers saved with the model; Zymo data are accepted only in `external`.

#### Where in the code

- `benchmarks/recovery_confidence/model.py`: `FEATURES`, `feature`, `validate`, `ridge_logit`, `fit`,
  `probability`, `select_cutoff`.
- `benchmarks/recovery_confidence/evaluation.py`: `RankedCalls.matched_tp`, `summarize`, `figure_decision`,
  `evaluate`.
- `benchmarks/recovery_confidence/__init__.py` (commands and options), `prepare_native.py` (the rule call is
  `assignment_confidence` in `moderate` or `high`), `src/unclassified_meta/uncertainty.py`: `classify`;
  `benchmarks/_provenance.py` (table reading, input snapshot and sealed output).

#### Limits

- `input/candidates.tsv` is invented: 40 units of five candidates drawn with a seeded generator (NumPy seed 24,
  the most readable of five seeds tried), with `rule_call = unique_fraction >= 0.5 and unique_reads >= 10` as a
  stand-in for the real rule. The numbers show the mechanics only and are not a performance estimate.
- The slide script re-implements fit, recalibration, thresholds, matched comparison, bootstrap and calibration.
  Its weights, thresholds, counts, interval and Brier score equal those of `benchmarks.recovery_confidence`
  (`model.fit`, `evaluation.evaluate`) run on the same table in this worktree.
- Not shown: `sequence_only` and `empty` rows, the per-reference-status strata, `prepare_native`, the sealed
  `provenance.json` with model and weight hashes, and version 1 models.
- This model is exploratory. `locked_*` is the operating point fixed on dev; `matched_*` is a curve comparison made
  after evaluation and is not a deployment threshold. Zymo runs are recognized by dataset name and two run
  accessions only.
- The seven rows of the panel b table are picked by the script to show each kind of agreement and disagreement.

Files: [`figures/alg21_recovery_confidence/`](figures/alg21_recovery_confidence) (input data, script, PNG, PDF, SVG).

## Choosing which samples to analyze deeper within a CPU budget

![Choosing which samples to analyze deeper within a CPU budget](figures/alg22_sample_selection/alg22_sample_selection.png)

The sample-selection benchmark on invented data. (a) Model inputs from the shallow pass, the target log(1 + new taxa / CPU hours) from the deep pass, and the splits: train fits a ridge regression, dev chooses the penalty, test is ranked once. (b) Eight held-out samples with their shallow features, predicted rate, both orders and the deep-pass cost and yield; below, which samples each order runs with 40% of the CPU hours. (c) New taxa recovered against the CPU-hour budget for the predicted-rate order, the unclassified-read order, the mean of 100 random orders and the best subset in hindsight, and the adoption rule.

#### Steps

1. Pair a shallow and a deep run of each sample. Features (`model.FEATURES`): `shallow_read_depth` as
   log(1 + n), `unclassified_fraction`, `duplication_rate`, `unique_support_fraction`, and optionally
   `shallow_assembled_fraction`, `kmer_diversity` (panel a).
2. `python -m benchmarks.sample_selection fit --table T --out MODEL`: closed-form ridge regression on
   z = log1p(`true_additional_taxa` / `additional_cpu_hours`) of the `train` rows, intercept not penalized; the
   penalty is the value of 0.01, 0.1, 1, 10, 100 with the lowest squared error on `dev`, ties to the stronger
   penalty (panel a, boxes).
3. `score` appends `predicted_recovery_per_cpu_hour` = max(0, expm1(z)) (panel b, "predicted taxa per h").
4. `evaluate --table HELDOUT --model MODEL` (`--budget-fractions` 0.2,0.4,0.6,0.8,1.0 or `--budgets`,
   `--seeds` 100, `--seed` 104729), per split and domain, labeled and unlabeled cohorts apart: for each budget the samples run in queue order. The
   first sample whose `additional_cpu_hours` does not fit uses up the rest of the budget and ends the queue; cheaper
   later samples are not picked instead, because the cost is not known before the run (`cost_knowledge=prospective`;
   panel b, lower part). Queues: `random`, `unclassified_reads_desc` (`shallow_read_depth` x
   `unclassified_fraction`), `predicted_rate_desc`. `oracle_upper_bound` is not a queue: it is the subset with the
   highest observed outcome whose observed cost fits the budget, an exact 0/1 knapsack
   (`cost_knowledge=ex_post_oracle`, `policy_role=oracle_reference_only`; panel c, dashed).
5. Outputs `budget_comparison.tsv`, `domain_summary.tsv`, `decision_summary.tsv`. `adopt_for_prioritization` needs
   at least one held-out domain with true labels and the predicted order above both the unclassified-read order
   and random, in mean recovery over the budgets below 100%, in every evaluated domain, and at least 5
   independent units (`unit_id`, `MIN_UNITS_FOR_ADOPTION`) in every labeled domain; otherwise
   `insufficient_gain_keep_heuristic` (panel c). The toy test set has 8 units.
6. Leakage guards (panel a): deep-pass columns are never features; a `unit_id` in two splits, or a test or
   external `unit_id` or `sample_id` saved with the model, stops the run.

#### Where in the code

- `benchmarks/sample_selection/model.py`: `FEATURES`, `DEEP_COLUMNS`, `ALPHAS`, `shallow_feature`, `validate`,
  `fit_ridge`, `fit`, `predict_rate`.
- `benchmarks/sample_selection/evaluation.py`: `_select_prospective_prefix`, `_solve_exact_knapsack`, `_evaluate_cohort`, `MIN_UNITS_FOR_ADOPTION`, `ADOPTION_RULE`,
  `evaluate`.
- `benchmarks/sample_selection/__init__.py` (commands and options); `benchmarks/_provenance.py` (table reading, input snapshot and sealed output, shared by the three benchmarks).

#### Limits

- `input/samples.tsv` is invented with a seeded generator (NumPy seed 1): yield falls with duplication and CPU
  hours rise with unclassified reads, so the unclassified-read order is poor by construction. With other seeds of
  the same generator (3 and 4 of the four tried) the 12-sample model lost to the read order. The slide shows the
  mechanics, not a result.
- The slide script re-implements fit, prediction and the budget walk; its penalty, predicted rates, recovered
  taxa per budget and decision equal those of `benchmarks.sample_selection` (`model.fit`, `evaluation.evaluate`)
  run on the same table in this worktree.
- `oracle_upper_bound` is the exact optimum over observed cost and outcome, so no queue can be above it. The slide
  calls it "best subset in hindsight" and finds it by trying all 256 subsets of the eight samples; the code uses a
  Pareto-frontier dynamic program (branch and bound for large outcome totals). It is a reference only and does
  not enter the adoption rule.
- A queue can leave budget unused: at 40% the predicted-rate queue finishes three samples in 10.5 of 13.2 CPU
  hours because the fourth does not fit; the code still reports the whole budget as used.
- Not shown: `supported_novel_candidates` for unlabeled field cohorts, `candidate_ids` and
  `missed_candidates_vs_full`, several domains, the SD of the random order.

Files: [`figures/alg22_sample_selection/`](figures/alg22_sample_selection) (input data, script, PNG, PDF, SVG).

## Ranking samples for QC review by a multivariate anomaly score

![Ranking samples for QC review by a multivariate anomaly score](figures/alg23_qc_anomaly/alg23_qc_anomaly.png)

The QC-anomaly benchmark on invented data. (a) The QC metrics that enter the model and how the reference of one domain and assay is estimated from clean training samples of two batches. (b) Eight held-out samples of a new batch, highest anomaly score first, with the existing rule's alerts, the largest metric deviations and the lab's QC record; below, anomalies found, false alarms and misses of the rule and of the top two by score. (c) Host fraction against unique support fraction: S4 passes each single limit but lies off the trend of the reference. The recommendation never allows automatic exclusion.

#### Steps

1. One row per sample with `sample_id`, `unit_id`, `batch_id`, `domain`, `assay`, `split` and QC metrics
   (`model.METRIC_SPECS`): `total_reads` as log(1 + n); `host_fraction`, `rrna_fraction`,
   `unclassified_fraction`, `unique_support_fraction` as logit; `duplication_rate` (panel a). The toy uses three.
2. `python -m benchmarks.qc_anomaly fit --table T --out MODEL` uses `train` and `reference` rows, without
   `confirmed_anomaly` rows and without reading `rule_flag`. Per (domain, assay), at least 4 clean samples: center
   = median of the batch medians; batch offsets shrunk toward zero; MAD scale; residuals clipped at 3.5 scales;
   Ledoit-Wolf shrinkage covariance; a diagonal between-batch variance (`--no-batch-adjustment` turns the batch
   part off) (panel a, list).
3. `score` writes `anomaly_score` (Mahalanobis distance; for a batch not seen in training the covariance is
   within-batch plus between-batch), `anomaly_rank_in_stratum` and `top_contributing_metrics` (panel b, columns
   "anomaly score" and "largest deviations"). The rank orders rows by the chi-square upper tail of the squared
   distance for the number of observed metrics (`chi2_tail_z`), so rows with different numbers of metrics share
   one scale; with all metrics present, as in the toy, this is the order of the score.
4. `evaluate --table T --model MODEL --review-budgets 5,10,20` on `test` and `external` rows: at the rule's
   number of alerts and at each budget, confirmed anomalies found, false alarms on normal samples and misses, for
   `existing_rule` and `multivariate_anomaly_rank` (panel b, lower table). The two are compared only at the
   rule's own alert count (`matched_rule_budget=true`); at other budgets `additional_found_vs_rule` is `NA`.
   `pending_review` and blank rows are ranked but counted separately. A row with no QC metric at all gets
   score `NA`, is not ranked and is counted in `n_unscorable_samples`; the rule's alerts and the confirmed total
   still count every held-out row, scorable or not.
5. Per split, domain, assay and batch: ROC AUC, average precision and the anomalies the rank finds at the rule's
   number of false alarms. `ranking_for_human_review_only` needs at least 5 independent units (`unit_id`) with a
   confirmed anomaly, at least one confirmed normal unit, and more anomalies found at matched false alarms; otherwise `do_not_adopt_auto_exclusion` (panel c).
6. Leakage guards (panel a): a `sample_id`, `unit_id` or `batch_id` shared by training and held-out rows stops
   the run; the truth is `independent_qc_status`, never `rule_flag`.

#### Where in the code

- `benchmarks/qc_anomaly/model.py`: `METRIC_SPECS`, `HUBER_CLIP`, `MIN_TRAIN_SAMPLES`, `validate`,
  `ledoit_wolf_covariance`, `_robust_scale`, `fit`, `chi2_tail_z`, `score_rows`, `_format_attributions`.
- `benchmarks/qc_anomaly/evaluation.py`: `RankedCalls.matched_tp`, `evaluate`,
  `MIN_CONFIRMED_FOR_REVIEW_ADOPTION`.
- `benchmarks/qc_anomaly/__init__.py` (commands and options); `benchmarks/_provenance.py` (table reading, input snapshot and sealed output).

#### Limits

- `input/qc_samples.tsv` is invented: 12 reference samples from a seeded generator (NumPy seed 3, of three
  tried) and 8 test samples typed by hand. `rule_flag` stands for an existing rule and was set as reads below
  5 million, host fraction above 0.90 or unique support below 0.30; the benchmark itself takes `rule_flag` as
  given and defines no limits.
- The slide script re-implements fit and scoring for one stratum; its scores, shrinkage and counts equal those of
  `benchmarks.qc_anomaly` (`model.fit`, `model.score_rows`, `evaluation.evaluate`) run on the same table in this
  worktree.
- The formula on the slide is the form the code evaluates (z by the marginal SD, R the correlation matrix); it is
  the same distance as (x - center)' covariance^-1 (x - center).
- Not shown: several strata, the `kappa` shrinkage of the batch offsets, ties, ROC AUC and average precision.
- Not shown: rows with some or all QC metrics missing (a partly missing row is scored on its observed metrics).
- With 2 confirmed anomalies (2 units) the toy cannot reach `ranking_for_human_review_only`.

Files: [`figures/alg23_qc_anomaly/`](figures/alg23_qc_anomaly) (input data, script, PNG, PDF, SVG).
