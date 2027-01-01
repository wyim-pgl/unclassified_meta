# Recovery confidence benchmark

These commands score a fixed table of previously unreported candidates at one taxonomic rank. They produce a separate report. The report appends a probability alongside the existing calls and counts. The example uses invented identifiers and counts to demonstrate the file format. It provides no empirical performance estimate.

Run from the repository root with the project environment active.

```bash
export PYTHONPATH=src:.
P=benchmarks/recovery_confidence
python -m benchmarks.recovery_confidence fit --table "$P/example_candidates.tsv" --out work/model
python -m benchmarks.recovery_confidence score --table "$P/example_candidates.tsv" --model work/model --out work/scored
python -m benchmarks.recovery_confidence evaluate --table "$P/example_candidates.tsv" --model work/model --out work/evaluation
```

`score` writes all input rows and columns to `scores.tsv`, appending `recovery_probability` to taxonomic candidates. Repeat `--table` on fit, score or evaluate to read separately prepared cohorts in command-line order. Inputs must have the same column names and rank. The command verifies each seal and checks the combined rows for group overlap. Every output directory has a `provenance.json` seal with each input path and checksum, model name, version, SHA-256 hashes of the learned weights and full model file, and artifact hashes. Consumers verify generated inputs before reading them. Each command requires its own output directory.

## Assemble the table

1. Freeze the assembly, reference release, sample universe, rank and candidate list before joining labels or examining marker data. Exclude taxa already reported by the original classifier. Collapse repeated features to one candidate per sample and taxon using the same prespecified aggregation for all three methods. Include candidates that failed the old reporting rule.
2. Record the rule as originally applied. For example, a benchmark of the published high-confidence category uses that category's binary call. Use evidence available at reporting time. Recompute any support statistic pooled across training and evaluation samples independently within the permitted sample scope. Keep estimators and threshold selection blind to held-out labels.
3. Join independently established presence/absence truth by sample and taxon at the fixed rank. Use genome-origin information for group allocation and scoring only. Exhaustive simulated truth can establish absence. Marker agreement can establish corroboration at a supported rank. An undetected marker, incomplete reference list, or failed assay leaves truth missing. Keep sequence-only evidence in separate records.
4. Allocate source genomes and biological samples jointly. Normalize aliases to one source ID. Assign a whole connected group of related genomes, samples and derivatives to a single independent unit and split. Keep samples used in a shared data-derived assembly or pooled evidence estimate together unless the upstream computation is repeated separately for each split. Put training examples in `train`, development examples in `dev`, independent simulation or reference-holdout examples in `test`, and Zymo even/log and paired field cohorts in `external`. Evaluate all held-out cohorts in one invocation to check their mutual separation. Repeated measurements or mixtures with shared source material belong in the same unit.

| Column | Values or units |
|---|---|
| `dataset`, `split` | Cohort identifier and one of `train`, `dev`, `test`, `external`. Use a dataset name containing `Zymo` for Zymo data. |
| `sample_id`, `unit_id` | Globally unique sample identifier and independent resampling unit. All rows from a sample must share an owner. |
| `source_genomes` | Source genome identifiers joined by `\|`. Supply every contributing origin, including shared derivatives. Unknown origins may be blank in external cohorts. A reference match alone does not establish sample origin. |
| `rank`, `candidate_id` | One rank throughout a model run. Each sample-candidate pair must be unique. Use an empty candidate ID for a sample with no candidates. |
| `kind`, `reference_status` | `taxon`, `sequence_only`, or `empty`; and `in_reference`, `held_out`, or `unknown`. Include one `empty` row for each sample with zero candidates so it contributes to the denominator. |
| `truth`, `rule_call` | Independent truth is `1`, `0`, blank, or `NA`. Complete binary labels and both classes are required for training and development. Supply the original binary rule call for each taxonomic candidate. |
| `unique_reads` | Observed nonnegative integer. Required for taxonomic candidates. |

Optional evidence columns are `breadth`, `identity`, `unique_fraction` and `tail_p` (fractions from zero to one), `bootstrap_cv` (nonnegative), and `score_margin` (signed difference in the upstream score's units). Blank and `NA` denote missing evidence. An all-missing training feature is omitted. Every feature used by a saved model must have a column at scoring time. Other columns pass through unchanged as text, including counts. Labels, rank, source genome identity, reference status, split assignments and the original rule call are excluded from model features.

For paired native taxa tables from the same run, the preparation command reads the baseline and merged generations, joins the sample design and optional independent truth, and writes a sealed candidate table. The design TSV requires `dataset`, `split`, `unit_id`, `sample_id` and `source_genomes`. The optional truth TSV uses `sample_id`, `candidate_id`, `truth` and `reference_status`. Missing labels stay unknown. The adapter selects candidates whose baseline count is below `--min-count` and whose merged count reaches the threshold. Supply `--uncertainty <matched-taxa-uncertainty-dir>` to read the feature's recorded `assignment_confidence` from `assignment_support.tsv` and each sample's bootstrap CV from `em_bootstrap_abundance.tsv`. The producer grades each feature across its full cohort using the cutoff selected for that run. Each eligible sample retains that grade. Both `moderate` and `high` yield a positive `rule_call`.

The adapter checks the uncertainty producer's merged-manifest digest. For older uncertainty outputs it checks the taxa and panel equivalence-class digests against the source generations recorded by the merge. This check needs the matching panel `provenance.json` at the path recorded by the uncertainty producer. If the evidence cannot be linked, rerun `taxa-uncertainty` on the merge.

The `rule_source` column identifies the recorded comparator as `taxa_uncertainty_assignment_support`. Without `--uncertainty`, the adapter reconstructs the count-only rule used by `da-robustness --taxa-table` and marks it `taxa_table_no_bootstrap`. That rule sums unique and expected counts from every sample in the dataset and split, including samples below the candidate threshold. It uses the default unique-fraction cutoff of 0.5 and leaves bootstrap CV missing.

Prepare each discovery cohort separately. A native uncertainty generation must contain exactly one dataset and split because its recorded grade pools every sample. For the count-only rule, a generation may cover one fitting role (train or dev), or held-out observations (test and/or external). A native count-table seal alone cannot establish that a pooled panel was fixed before the held-out samples were seen. For assessment on new samples, derive a panel using training-only material or use an independently frozen external panel. Record its identity and discovery sample set, then quantify the separate development and evaluation cohorts against that fixed panel. Keep any joint, data-dependent discovery upstream of each split isolated.

```bash
for split in train dev test external; do
  python -m benchmarks.recovery_confidence.prepare_native \
    --baseline "work/$split/baseline_taxa" --merged "work/$split/merged_taxa" \
    --design "work/$split/design.tsv" --truth "work/$split/truth.tsv" \
    --uncertainty "work/$split/taxa_uncertainty" --min-count 1 --out "work/$split/candidates"
done
python -m benchmarks.recovery_confidence fit \
  --table work/train/candidates/candidates.tsv --table work/dev/candidates/candidates.tsv \
  --out work/native_model
python -m benchmarks.recovery_confidence score \
  --table work/test/candidates/candidates.tsv --table work/external/candidates/candidates.tsv \
  --model work/native_model --out work/scored_native
python -m benchmarks.recovery_confidence evaluate \
  --table work/test/candidates/candidates.tsv --table work/external/candidates/candidates.tsv \
  --model work/native_model --out work/native_evaluation
```

The native fit example requires complete labels and both classes in each fitting split. Omit the optional `--truth` argument for an unlabelled external cohort. The tracked per-taxon manuscript summaries provide benchmark outcomes. They lack the full frozen candidate evidence table and independent source-group assignments needed to fit this model. The example and regression tests exercise the implementation. A manuscript comparison requires the corresponding independent cohorts.

## Model and thresholds

The baseline uses NumPy to fit a logistic model with an unpenalized intercept and a unit ridge penalty on slopes. Unique-read counts enter as `log1p(unique_reads)`. The training set supplies medians for missing features, centering and scaling. Development rows fit a sigmoid recalibration of the training logit, with the slope shrunk toward one. Each candidate receives a probability conditional on the frozen candidate universe. Calibration in a new cohort is measured empirically.

The fixed rule supplies the development FP allowance. For the calibrated model and the unique-read ranking, development selects the lowest observed threshold whose FP count does not exceed that allowance. Threshold ties remain together. If no threshold qualifies, that method makes zero calls. The fitted model records the thresholds, development FP count, sample denominator and source-group identifiers used to check later inputs.

## Independent evaluation

`comparisons.tsv` compares the fixed rule, unique-read ranking and calibrated model by test/external cohort, both overall and by reference status. The FP-per-sample denominator includes prespecified empty samples. Simulated samples, including empty samples, require source identifiers. An external sample with unknown origins still counts toward the sample denominator. Its cohort has no verified independent-unit count or bootstrap interval, including in reference-status strata. Three sets of columns answer different questions.

- `locked_*` reports what the development thresholds actually called in the independent cohort. With partial field truth, the table still gives counts of calls with known presence, known absence and unknown status. Accuracy and FP burden are marked unassessed.
- `matched_*` compares rankings at the rule's **observed** FP count in the evaluation cohort. The curve calculation includes a proportional share of the boundary score block to match the rule exactly. These are expected counts when a boundary block is drawn at random. The calculation uses held-out truth only to estimate a comparison point. Operational thresholds stay locked. The report separates newly correct calls, displaced correct calls and their net difference. Sequence-only candidates have their own totals.
- `delta_*_ci_*` gives paired 95% percentile bootstrap intervals for differences in correct calls **per sample** at matched FP. Each draw resamples independent units, includes every sample in each drawn unit and recomputes the rule budget and comparison point. The default is 1,000 draws with seed 104729. Fewer than two units or a single observed label class leaves intervals blank. Inspect unit counts when interpreting intervals from small cohorts. `condition_vs_unique` records improvement, deterioration or an inconclusive difference within each assessed stratum.

`calibration.tsv` gives independent reliability curves in fixed probability deciles, reporting sample-candidate count, mean probability and observed fraction present for each occupied bin. The logistic comparison row also reports the Brier score. Incompletely labelled strata have no calibration curve.

Before examining labels, name each external cohort that will supply independent truth for Figure 2. Pass its exact dataset ID to `evaluate --external-truth-dataset DATASET`, once per cohort (for example, once each for independently designed Zymo even and log cohorts if they are separate datasets). The evaluation seal records these names. Other external datasets, including paired field markers, appear in the comparison as corroboration. Adding them leaves the Figure 2 decision and other cohorts' bootstrap draws unchanged.

The decision uses each test cohort overall, the reported test strata where taxa were held out of the reference, and each designated external cohort overall. At least one reference-holdout test stratum is required. Missing cohorts, incomplete origin or interval evidence, and a count-only substitute for the original rule leave the decision `pending_independent_evidence`. With complete evidence, every required comparison must have positive lower confidence bounds against both baselines and more correct calls at the locked threshold within the rule's FP burden. Otherwise the decision is `retain_existing_figure`. The `eligible_for_figure_review` result leaves the decision to include a figure with the authors.

Version 2 uses the same row-wise probability calculation for development thresholds and subsequent scores. Version 1 models can still produce scores, calibration curves and matched-FP comparisons. The old logistic cutoff depended on batch size, so its locked calls stay blank with `locked_status=refit_required`. Refit the model to establish a reproducible development cutoff and record its comparator. Regenerate candidate tables produced by older versions of `prepare_native` before fitting or evaluating them.

To draw the reliability curves, use the lab Python installation with Seaborn and Matplotlib and supply the wiki style file.

```bash
python -m benchmarks.recovery_confidence plot --evaluation work/evaluation \
  --nature-style "$PGL_WIKI/paper-format/nature-figures/nature_style.py" --out work/calibration_figure
python work/calibration_figure/draw_calibration.py --out work/calibration_regenerated
```

The figure folder contains its input TSV, drawing script, style module and sealed PNG, PDF and SVG outputs. The plotting command requires at least one independently assessed overall cohort.
