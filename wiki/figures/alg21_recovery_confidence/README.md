# A calibrated confidence score for newly recovered taxa

**Caption.** The recovery-confidence benchmark on invented data. (a) The evidence columns that enter the model,
the columns that never do, and the four data splits: train fits the ridge logistic regression, dev recalibrates it
and fixes the thresholds, test and external are only scored. (b) Seven test candidates with their evidence, the
existing rule's call, the probability and the truth; below, correct and false calls of the rule, a unique-read
ranking and the model, at the fixed thresholds and at the rule's number of false calls. (c) Reliability curve of
the test probabilities in tenths, and the held-out comparison rule.

## Steps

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

## Where in the code

- `benchmarks/recovery_confidence/model.py`: `FEATURES`, `feature`, `validate`, `ridge_logit`, `fit`,
  `probability`, `select_cutoff`.
- `benchmarks/recovery_confidence/evaluation.py`: `RankedCalls.matched_tp`, `summarize`, `figure_decision`,
  `evaluate`.
- `benchmarks/recovery_confidence/__init__.py` (commands and options), `prepare_native.py` (the rule call is
  `assignment_confidence` in `moderate` or `high`), `src/unclassified_meta/uncertainty.py`: `classify`;
  `benchmarks/_provenance.py` (table reading, input snapshot and sealed output).

## Limits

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
