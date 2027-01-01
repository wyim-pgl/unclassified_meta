# Sample QC anomaly benchmark

These commands rank metagenomic and metatranscriptomic samples for human QC review using `(domain, assay)`-specific multivariate reference distributions and evaluate additional detections and false alarms against existing univariate QC rules.

Run from the repository root with the project environment active:

```bash
export PYTHONPATH=src:.
python -m benchmarks.qc_anomaly fit --table qc_samples.tsv --out work/qc_model
python -m benchmarks.qc_anomaly score --table qc_samples.tsv --model work/qc_model --out work/qc_scored
python -m benchmarks.qc_anomaly evaluate --table qc_samples.tsv --model work/qc_model --review-budgets 5,10,20 --out work/qc_eval
```

Repeat `--table` on `fit`, `score`, or `evaluate` to pass separately prepared cohorts with matching columns. Every command verifies upstream generation seals before reading inputs and seals its dedicated output directory with `provenance.json` (`model_sha256`, `covariance_sha256`, input digests, and producer tag).

## Input table schema

| Column | Values |
|---|---|
| `sample_id` | Unique sample identifier across all input rows. |
| `unit_id` | Biological or source sample unit. Repeated measurements of one biological specimen share `unit_id` and must stay in one split. |
| `batch_id` | Extraction, library, or sequencing run identifier. Training (`train`, `reference`) and held-out (`test`, `external`) splits must have zero `unit_id` and zero `batch_id` overlap. |
| `domain`, `assay` | Domain (for example `plant`, `environment`, `host_tissue`) and assay (`dna`, `rna`). Reference distributions are fitted independently per `(domain, assay)`. |
| `split` | `train` or `reference` for fitting; `test` or `external` for held-out evaluation. |
| `rule_flag` | Existing univariate QC rule alert (`0` or `1`). Required for `evaluate`; never used by `fit` or as ground truth. |
| `independent_qc_status` | Independent lab/operator QC outcome: `normal`, `confirmed_anomaly`, `pending_review`, blank, or `NA`. Required for `evaluate`. |

Supply at least one recognized QC metric column, either in raw units or pre-transformed (do not supply both forms of the same metric):

- `total_reads` (`>= 0`, transformed with `log1p` to `log_total_reads`) or `log_total_reads`
- `host_fraction` (`[0, 1]`, logit-transformed to `logit_host_fraction`) or `logit_host_fraction`
- `rrna_fraction` (`[0, 1]`, logit-transformed to `logit_rrna_fraction`) or `logit_rrna_fraction`
- `unclassified_fraction` (`[0, 1]`, logit-transformed to `logit_unclassified_fraction`) or `logit_unclassified_fraction`
- `unique_support_fraction` (`[0, 1]`, logit-transformed to `logit_unique_support_fraction`) or `logit_unique_support_fraction`
- `duplication_rate` (`[0, 1]`)

## Reference model and attribution

`fit` uses only `train` and `reference` rows, excludes known `confirmed_anomaly` rows from the clean reference estimate, and stays blind to `rule_flag` and held-out splits. Within each `(domain, assay)` stratum (minimum 4 clean training samples), it estimates:

1. A robust location (median across batch medians when multiple training batches exist) and MAD scale with Huber clipping (`|z| <= 3.5`).
2. Analytical Ledoit-Wolf shrinkage covariance on within-batch standardized residuals.
3. Empirical-Bayes shrunken random intercepts across training batches (unless `--no-batch-adjustment` is set) together with diagonal per-metric between-batch variance, preserving a global `(domain, assay)` reference distribution for unseen held-out batches without misflagging normal batch shifts.

`score` writes `qc_scores.tsv` with all original columns preserved plus:

- `anomaly_score`: nonnegative Mahalanobis distance under the `(domain, assay)` reference (marginalized over observed metrics; `NA` when all model QC metrics are missing).
- `anomaly_rank_in_stratum`: 1-based rank among scorable samples within `(split, domain, assay)`, most extreme first (`NA` for unscorable all-`NA` rows). The rank uses the chi-square upper tail of the squared distance for the number of observed metrics (`chi2_tail_z`), so that rows with different numbers of observed metrics are on one scale; it equals the descending order of `anomaly_score` when every row has all metrics.
- `top_contributing_metrics`: semicolon-delimited attribution signs and effective standardized deviations (for example `logit_unique_support_fraction(-3.2z);log_total_reads(+2.4z)`), or empty when unscorable.

## Anti-circularity and adoption gate

`evaluate` scores `test` and `external` splits after verifying zero `sample_id`, `unit_id`, and `batch_id` overlap against training rows. Rows with zero observed QC metrics are excluded from ranking and ROC/PR metrics and recorded under `n_unscorable_samples`. Ground truth comes exclusively from `independent_qc_status`: `pending_review`, blank, and `NA` rows are ranked and counted separately (`pending_review_in_top_k`, `n_pending_review`) and never enter normal or anomaly precision/recall denominators.

Outputs in `--out`:

- `review_budget_comparison.tsv`: evaluates `multivariate_anomaly_rank` across `--review-budgets` and against `existing_rule` at the rule's observed alert count $K_{\text{rule}}$ (`matched_rule_budget=true`, reporting `rule_total_alerts` and `rule_total_confirmed_found`; `additional_found_vs_rule` is `NA` at unmatched review budgets $K \neq K_{\text{rule}}$).
- `stratum_summary.tsv`: per `(split, domain, assay, batch_id)` sample and independent biological `unit_id` counts (`n_unscorable_samples`, `n_confirmed_anomaly_samples`, `n_confirmed_anomaly_units`, `n_normal_units`), tie-aware `roc_auc` and `average_precision` when at least one scorable confirmed unit of each class exists, matched-false-alarm gains, and `recommendation`.

The `recommendation` column enforces a two-tier safety gate on independent biological `unit_id`s:

- `do_not_adopt_auto_exclusion` whenever `n_confirmed_anomaly_units < 5`, `n_normal_units < 1`, or no additional confirmed anomalies are detected at matched false alarms on confirmed normal samples.
- `ranking_for_human_review_only` when `n_confirmed_anomaly_units >= 5`, `n_normal_units >= 1`, and additional confirmed anomalies are found at matched false alarms. Automatic sample exclusion is never recommended.
