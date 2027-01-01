# Ranking samples for QC review by a multivariate anomaly score

**Caption.** The QC-anomaly benchmark on invented data. (a) The QC metrics that enter the model and how the
reference of one domain and assay is estimated from clean training samples of two batches. (b) Eight held-out
samples of a new batch, highest anomaly score first, with the existing rule's alerts, the largest metric
deviations and the lab's QC record; below, anomalies found, false alarms and misses of the rule and of the top two
by score. (c) Host fraction against unique support fraction: S4 passes each single limit but lies off the trend
of the reference. The recommendation never allows automatic exclusion.

## Steps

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

## Where in the code

- `benchmarks/qc_anomaly/model.py`: `METRIC_SPECS`, `HUBER_CLIP`, `MIN_TRAIN_SAMPLES`, `validate`,
  `ledoit_wolf_covariance`, `_robust_scale`, `fit`, `chi2_tail_z`, `score_rows`, `_format_attributions`.
- `benchmarks/qc_anomaly/evaluation.py`: `RankedCalls.matched_tp`, `evaluate`,
  `MIN_CONFIRMED_FOR_REVIEW_ADOPTION`.
- `benchmarks/qc_anomaly/__init__.py` (commands and options); `benchmarks/_provenance.py` (table reading, input snapshot and sealed output).

## Limits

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
