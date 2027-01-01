# Choosing which samples to analyze deeper within a CPU budget

**Caption.** The sample-selection benchmark on invented data. (a) Model inputs from the shallow pass, the target
log(1 + new taxa / CPU hours) from the deep pass, and the splits: train fits a ridge regression, dev chooses the
penalty, test is ranked once. (b) Eight held-out samples with their shallow features, predicted rate, both
orders and the deep-pass cost and yield; below, which samples each order runs with 40% of the CPU hours.
(c) New taxa recovered against the CPU-hour budget for the predicted-rate order, the unclassified-read order, the
mean of 100 random orders and the best subset in hindsight, and the adoption rule.

## Steps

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

## Where in the code

- `benchmarks/sample_selection/model.py`: `FEATURES`, `DEEP_COLUMNS`, `ALPHAS`, `shallow_feature`, `validate`,
  `fit_ridge`, `fit`, `predict_rate`.
- `benchmarks/sample_selection/evaluation.py`: `_select_prospective_prefix`, `_solve_exact_knapsack`, `_evaluate_cohort`, `MIN_UNITS_FOR_ADOPTION`, `ADOPTION_RULE`,
  `evaluate`.
- `benchmarks/sample_selection/__init__.py` (commands and options); `benchmarks/_provenance.py` (table reading, input snapshot and sealed output, shared by the three benchmarks).

## Limits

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
