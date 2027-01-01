# Sample selection benchmark

These commands test whether predicting marginal recovery per additional CPU hour from a shallow pass recovers more novel taxa than simple heuristics when follow-up compute is capped. A sample with millions of unclassified reads can still be 90% PCR or low-complexity duplicates, burning assembly and protein-search hours for almost no new taxa. The benchmark measures that tradeoff directly on paired shallow/deep runs under fixed CPU-hour budgets.

Run from the repository root with the project environment active.

```bash
export PYTHONPATH=src:.
python -m benchmarks.sample_selection fit --table paired_train_dev.tsv --out work/selection_model
python -m benchmarks.sample_selection score --table shallow_candidates.tsv --model work/selection_model --out work/selection_scored
python -m benchmarks.sample_selection evaluate --table paired_heldout.tsv --model work/selection_model --budgets 2.5,5.0,10.0 --seeds 100 --out work/selection_eval
```

Repeat `--table` on `fit`, `score`, or `evaluate` to combine separately prepared cohorts with matching columns. Every command verifies upstream seals before reading and writes a `provenance.json` seal containing input paths and SHA-256 digests, model name and version, `model_sha256`, `weights_sha256`, and output artifact digests. Each step requires a dedicated output directory.

## Paired shallow/deep table schema

Assign biological samples to splits before examining deep-pass outcomes. Subsamples, technical replicates, or repeated shallow/deep pairs derived from the same original biological material must share one `unit_id` and stay in a single split. `fit`, `score`, and `evaluate` reject any `unit_id` that spans multiple splits or any `test`/`external` row whose `unit_id` or `sample_id` appeared in the saved `train`/`dev` set.

| Column | Values or units |
|---|---|
| `dataset`, `domain` | Cohort identifier and habitat or host domain (for example `plant`, `soil`, `marine`), nonempty without surrounding whitespace. |
| `split` | One of `train`, `dev`, `test`, `external`. |
| `unit_id`, `sample_id` | Biological source unit and unique row sample identifier. |
| `shallow_read_depth` | Positive read count from the shallow pass; transformed as `log1p(shallow_read_depth)`. |
| `unclassified_fraction` | Shallow-pass unclassified read fraction in `[0, 1]`. |
| `duplication_rate` | Shallow-pass read duplication fraction in `[0, 1]`. |
| `unique_support_fraction` | Fraction of shallow unclassified reads with unique support in `[0, 1]`. |
| `shallow_assembled_fraction`, `kmer_diversity` | Optional shallow-only features (`[0, 1]` and `>= 0`; blank or `NA` when missing). Omitted if missing across all training rows. |
| `additional_cpu_hours` | Positive follow-up CPU hours spent on the deep pass (`> 0`). Required for `fit` and `evaluate`. |
| `true_additional_taxa` | Nonnegative integer count of true newly recovered taxa in the deep pass, or `NA` for unlabeled field cohorts. Complete integer labels are required in `train` and `dev`. |
| `supported_novel_candidates` | Nonnegative integer count of supported novel candidates from the deep pass (used as the field proxy when ground truth is `NA`). Required for `fit` and `evaluate`. |
| `candidate_ids` | Optional `\|`-separated taxon or candidate IDs recovered by the deep pass (empty string when zero, `NA` when untracked). Used by `evaluate` to count distinct cohort-wide candidates and missed candidates. |

Deep-pass columns (`additional_cpu_hours`, `true_additional_taxa`, `supported_novel_candidates`, `candidate_ids`) never enter model features. `score` accepts tables that contain only identity and shallow feature columns and appends `predicted_recovery_per_cpu_hour` to `scores.tsv`.

## Rate model

`fit` trains a closed-form `ridge-log1p-rate` model (version 1) on `train` rows predicting:

```text
z = log1p(true_additional_taxa / additional_cpu_hours)
```

Missing optional shallow features use training medians, and each active feature is centered and scaled using `train` mean and standard deviation. The intercept is unpenalized. Ridge penalty `alpha` is chosen from `(0.01, 0.1, 1.0, 10.0, 100.0)` by minimizing `dev` mean squared error on `z`, breaking ties toward stronger shrinkage (`test` and `external` rows are ignored during fitting and hyperparameter selection). Predicted rates are `max(0, expm1(z_hat))`.

## Fixed-budget evaluation and decision rule

`evaluate` scores held-out splits (`test` and `external`) separately within each `(split, domain)` ground-truth (`true_additional_taxa`) and unlabeled field proxy (`supported_novel_candidates`) cohort across explicit `--budgets` (CPU hours) or `--budget-fractions` (default `0.2,0.4,0.6,0.8,1.0` of total cohort CPU hours). Candidate rows are canonically sorted by `sample_id` so input row permutations produce identical metrics. For each budget `B`, operational policies (`cost_knowledge=prospective`) run their priority queue sequentially without peeking at ex-post `additional_cpu_hours`: samples complete while `cumulative_cpu_hours <= B`, and the first sample exceeding remaining budget consumes the remaining allocation and halts the queue without cherry-picking cheaper later samples. Four policies are compared:

1. `random`: mean and sample SD across `--seeds` deterministic permutations seeded per `(split, domain)` tier from `--seed` (`cost_knowledge=prospective`).
2. `unclassified_reads_desc`: ranks by `shallow_read_depth * unclassified_fraction` (`cost_knowledge=prospective`).
3. `predicted_rate_desc`: ranks by the locked model's `predicted_recovery_per_cpu_hour` (`cost_knowledge=prospective`).
4. `oracle_upper_bound`: exact discrete 0/1 knapsack ceiling over observed `(additional_cpu_hours, outcome)` (`policy_role=oracle_reference_only`, `cost_knowledge=ex_post_oracle`).

Three sealed TSV files are written to `--out`:

- `budget_comparison.tsv`: per `(split, domain, outcome_metric, budget_cpu_hours, policy)` values of `cost_knowledge`, `actual_cpu_hours_used`, `samples_selected`, `true_additional_taxa_recovered` (`NA` when unlabeled), `supported_novel_candidates_recovered`, `distinct_candidates_recovered`, `missed_candidates_vs_full`, and their `*_sd` columns. When compute is concentrated on a subset of samples, `missed_candidates_vs_full` records how many distinct cohort-wide candidates were lost relative to running the full cohort.
- `domain_summary.tsv`: mean recovery and missed-candidate totals across constrained budgets (`B < total_cpu_hours`) per `(split, domain)`, recording `outperforms_heuristic`, `outperforms_random`, and per-domain `recommendation`.
- `decision_summary.tsv`: overall and per-split adoption decision (`adopt_for_prioritization` vs `insufficient_gain_keep_heuristic`). The overall decision recommends `adopt_for_prioritization` only when at least one held-out domain has ground-truth `true_additional_taxa` labels and `predicted_rate_desc` beats both `unclassified_reads_desc` and `random` in mean recovery across constrained budgets in every evaluated domain, and every labeled domain has at least 5 independent units (`unit_id`; otherwise the reason is `fewer_than_5_units_in_a_labeled_domain`); otherwise it records `insufficient_gain_keep_heuristic`.
