[Algorithms](Algorithms.md) / Stage 5: bleed floor, detection, differential abundance, robustness

From a count table to a tested difference between groups.

* [Reads leaked from other libraries: the bleed floor](#reads-leaked-from-other-libraries-the-bleed-floor)
* [Zeros with EM counts: the evidence behind presence and structural zeros](#zeros-with-em-counts-the-evidence-behind-presence-and-structural-zeros)
* [Differential abundance over imputed tables: ANCOM-BC2 and Rubin's rules](#differential-abundance-over-imputed-tables-ancom-bc2-and-rubins-rules)
* [Does a differential-abundance call survive other methods and other samples?](#does-a-differential-abundance-call-survive-other-methods-and-other-samples)

## Reads leaked from other libraries: the bleed floor

![Reads leaked from other libraries: the bleed floor](figures/alg15_bleed_floor/alg15_bleed_floor.png)

`bleed-floor` on a toy lane of four libraries (H1, H2 healthy; D1, D2 diseased) and three taxa. (a) The count table and, for every cell, `pooled_other`: the reads of the taxon in the other libraries of the lane. (b) The implied rate of each exposed marker, the leak rate of each library (the 0.10 quantile of those rates), the expected leak lambda = rate x pooled_other and the floor max(k x lambda, Poisson 0.999 quantile of lambda). (c) The flag of every cell, the observed counts against the floor, and the groups whose reads are all below the floor (`bleed_only_zero`). No count is changed; ANCOM-BC2's structural-zero rule still sees presence in those groups.

#### Steps

1. Input (panel a, top): a sealed `counts.tsv` of `taxa-table` or `panel-quant`, the metadata with `--group`, and
   optionally `--lane` (default: every sample on one lane). The toy table is `input/counts.tsv`.
2. `pooled_other[s,t]` (panel a, second table): the sum of taxon t over the other libraries of the lane of s.
3. Markers and exposure (panel a, notes): per lane, the `--markers` (50) taxa with the most reads, each with at
   least `--min-marker-reads` (100000). A marker is exposed in library s when its `pooled_other` there is at least
   `--min-marker-reads`. In the toy each virus is not exposed in the library where it lives (dash in panel b).
4. Rate per library (panel b, first table): r = (count + 0.5) / pooled_other for each exposed marker, zero counts
   included; `rate[s]` is the `--quantile` (0.10, linear interpolation) of these values. A library needs
   `--min-markers` (3) exposed markers and a rate of at most `--max-rate` (0.05), else it is `unassessed`.
   The toy has only three taxa, so it is run with `--min-markers 2`; this is written on the slide.
5. Expected leak (panel b, second table): lambda[s,t] = rate[s] x pooled_other[s,t].
6. Floor (panel b, third table): max(`--k` (3) x lambda, Poisson quantile of lambda at `--poisson-level` (0.999));
   0 where `pooled_other` is 0. The quantile decides where lambda is small (the three cells named under the table).
7. Flag per cell (panel c, table and plot): `zero` (count 0), `below_bleed_floor` (0 < count <= floor),
   `above_bleed_floor` (count > floor), `no_rate` (nonzero count in a library without a rate). The plot shows each
   toy cell against the floor curve; the dashed line is k x lambda alone.
8. Per group (panel c, bottom): `bleed_by_group.tsv` counts nonzero samples and samples above the floor per taxon and
   group. `bleed_only_zero` marks a group with reads but none above the floor.

The toy numbers were checked against `unclassified_meta.bleed.estimate`, `flags` and `by_group` (same rates, floors,
flags and group calls). The script itself does not import the package.

#### Where in the code

- `src/unclassified_meta/bleed.py`: `pooled_other`, `lane_markers`, `estimate` (exposure, implied rates, quantile,
  `--absent-markers`), `poisson_quantile`, `poisson_sf`, `floors`, `flags`, `by_group`, `run`, `load`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (each sealed input is read once and checked against its sha256)
- `src/unclassified_meta/cli.py`: the `bleed-floor` options and defaults
- `src/unclassified_meta/detection.py`: `load_bleed`, `_floors` (`detection --bleed-floor`)
- README.md, "Reads leaked from other libraries: `bleed-floor`"

#### Limits

- The toy uses `--min-markers 2`; with the default 3 the libraries H1, H2 and D1 would be `unassessed`. A real run
  rests on up to 50 markers, where the 0.10 quantile is far less sensitive to one marker.
- Not drawn: several lanes, `--absent-markers` (rate = sum(count) / sum(pooled_other) over known-absent pairs; one
  line of text only), the rate counts taken from `unique_counts.tsv` when the folder has one (else counts below 1
  set to 0), `tail_p`, `bleed_markers.tsv`, the `no_rate` and `zero` flags (text only), the empty
  `structural_zero_bleed_aware` when a library has no rate.
- The model assumes one leak rate per library for every taxon and that at least a share `--quantile` of the exposed
  markers is absent from the library.

Files: [`figures/alg15_bleed_floor/`](figures/alg15_bleed_floor) (input data, script, PNG, PDF, SVG).

## Zeros with EM counts: the evidence behind presence and structural zeros

![Zeros with EM counts: the evidence behind presence and structural zeros](figures/alg16_detection_structural_zero/alg16_detection_structural_zero.png)

`detection` for one toy taxon in three healthy and three diseased samples. (a) The per-sample evidence: LCA reads, unique reads, EM expected counts, the mean and nonzero share over four imputations, and the bleed floor with its flag; the plot shows the three count sources per sample. The healthy samples have no unique read, but EM gives two of them a fraction of a shared read. (b) The per-group summary: samples with count != 0, reads, and whether every sample of the group is 0, for each source. (c) What the tests downstream do: the structural zero is ANCOM-BC2's own rule on the table it is given, and the EM values stay as written.

#### Steps

1. Inputs: `--em`, a sealed `taxa-table --per-read --assign em` folder (`counts.tsv`, `unique_counts.tsv`,
   `imputations/counts_NNN.tsv`), the metadata with `--group`, optionally `--lca` (a `taxa-table --assign lca` folder
   of the same rank and taxonomy name) and `--bleed-floor` (a sealed `bleed-floor` folder made from the `--em` or
   `--lca` `counts.tsv`). Toy data: `input/evidence.tsv`, `input/imputations.tsv`.
2. Per sample (panel a): `lca_count`, `unique_count`, `em_expected`, `imputation_mean`, `imputation_nonzero_frac`
   (share of imputations with a count above 0), and with `--bleed-floor` `bleed_floor` and `bleed_flag`. A source
   that did not assess a row is written `NA` (for example LCA for a panel-only feature of a merged table).
3. Per group (panel b): for each source, `<source>_present_samples` (count != 0), `<source>_reads` (sum) and
   `struc_zero_<source>` (every sample of the group is 0). No threshold is applied to any value: 0.31 and 0.08
   expected reads count as present. With `--bleed-floor`: samples above the floor, `struc_zero_bleed_aware` and
   `bleed_only_zero`.
4. Imputations (panel b, notes): `imputation_all_zero_frac` is the share of imputations in which every sample of
   the group is 0 (healthy 0.50 in the toy); `inconsistent` is true when that share is strictly between 0 and 1.
5. Interpretation (panel b, notes): each group gets the first matching class (zero, shared only, LCA only, LCA zero,
   unique) from the summed unique, EM and LCA reads; the toy gives "shared only" for healthy and "unique" for
   diseased, joined with ` | `.
6. Downstream (panel c): `da` on the EM expected table sees two nonzero healthy samples, so ANCOM-BC2's rule (a group
   in which every sample has count exactly 0) does not call a structural zero and the taxon is tested.
   `da --imputations --struc-zero` finds healthy all zero in 2 of 4 fits, lists this in `mi_structural_zeros.tsv`
   and gives p = 1 without a pooled estimate. `da-robustness` sets `unique_zero_in_group`, which keeps the
   conclusion at `exploratory`.

The toy tables were checked against `unclassified_meta.detection.detection_tables` (same per-sample values, group
columns, bleed columns and interpretation text). The script does not import the package.

#### Where in the code

- `src/unclassified_meta/detection.py`: `load_em`, `load_lca`, `load_bleed`, `_lca_unassessed_mask` (NA rows),
  `detection_tables`, `_classify`, `interpretation`, `run`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (each sealed input is read once and checked against its sha256)
- `src/unclassified_meta/r/ancombc2.R`: `struc_zero`, `neg_lb`, `structural_zeros.tsv` (presence is count != 0)
- `src/unclassified_meta/da.py`: `combine_structural_zeros`, `combine_imputations`
- `src/unclassified_meta/robustness.py`: `group_unique_support`, `conclude` (condition 6)
- Reference.md, "Zeros with EM counts: `detection`"

#### Limits

- One taxon only; `detection_summary.tsv` (one row per feature, `struc_zero_levels_<source>`) is not drawn as a table.
- The bleed floor values of the toy are given as input, not computed (see `alg15_bleed_floor`).
- Panel c states what follows from the code paths; no ANCOM-BC2 fit was run on the toy taxon. That a taxon flagged
  by ANCOM-BC2 is missing from that fit's result table is taken from `r/ancombc2.R` and the README.
- `--neg-lb` (a sensitivity analysis of ANCOM-BC2) and `--feature` are not shown.
- A structural zero under LCA or unique reads is read evidence, not proof of biological absence.

Files: [`figures/alg16_detection_structural_zero/`](figures/alg16_detection_structural_zero) (input data, script, PNG, PDF, SVG).

## Differential abundance over imputed tables: ANCOM-BC2 and Rubin's rules

![Differential abundance over imputed tables: ANCOM-BC2 and Rubin's rules](figures/alg17_da_ancombc2_mi/alg17_da_ancombc2_mi.png)

`da --imputations` on toy fits. (a) ANCOM-BC2 is run on the EM expected table and on each of the M imputation tables; only the M imputation fits are pooled. (b) Pooling one taxon over M = 3 fits: the mean estimate, the within and between variance, the total variance, lambda (`fmi`), the Barnard-Rubin degrees of freedom and the two-sided p; the plot shows each fit and the pooled estimate with its standard error. (c) `mi_results.tsv` for five taxa with the BH-adjusted q, and `mi_structural_zeros.tsv`: structural zeros are counted per taxon over the fits and are never pooled.

#### Steps

1. Fits (panel a): `r/ancombc2.R` is run with the same `--formula`, `--group`, `--prv-cut` (0.10), `--alpha` (0.05)
   and `--p-adjust` on `counts.tsv` (written to `ancombc2_results.tsv`, never part of the pooling) and on every
   sealed `imputations/counts_NNN.tsv` (`imputations/ancombc2_results_NNN.tsv`; a fit's model warnings are kept as
   `imputations/warnings_NNN.txt`). LFC is a natural-log fold change. `--formula` and `--rand-formula` may hold
   only variable names and formula operators; a function call such as `log()` is refused before any fit runs.
2. Which fits count (panel c, notes): a fit counts for a taxon when its LFC, SE and p are finite and ANCOM-BC2 could
   test it. p = 1 with W != 0 is ANCOM-BC2's fill for a test with no residual degrees of freedom (`untestable`).
   A taxon is pooled only when all M fits count.
3. Degrees of freedom of a fit (panel b, table): ANCOM-BC2 does not write them, so they are recovered from the fit's
   own W and p; the median over the fits is nu_com (8.0 in the toy).
4. Rubin's rules (panel b): Q = mean LFC; W = mean SE^2; B = variance of the LFC (ddof 1); T = W + (1 + 1/M) B;
   pooled SE = sqrt(T); lambda = (1 + 1/M) B / T, written as `fmi_<term>`.
5. Barnard-Rubin (panel b): nu_m = (M - 1) / lambda^2; nu_obs = nu_com (nu_com + 1) / (nu_com + 3) x (1 - lambda);
   nu = 1 / (1/nu_m + 1/nu_obs); p from t = Q / sqrt(T) with nu degrees of freedom. In the toy every fit has
   p < 0.02 but the fits disagree, and the pooled p is 0.074.
6. Adjustment (panel c): `--p-adjust BH` (default; holm, BY, bonferroni, none also accepted) per term over every
   taxon tested in at least one fit. A taxon that is not pooled keeps p = 1 and stays in the family; `diff` needs
   q < `--alpha` and a pooled taxon.
7. Structural zeros (panel c, bottom; only with `--struc-zero`): each fit's `structural_zeros.tsv` is kept as
   `imputations/structural_zeros_NNN.tsv`; `mi_structural_zeros.tsv` gives `n_fits`, `n_fits_absent`,
   `frac_fits_absent`, `absent_in_groups` and `inconsistent` per taxon. The indicators are never pooled, and a taxon
   flagged in a fit gets no pooled LFC, SE or p other than p = 1.

The toy fits (`input/fits.tsv`; p values generated from a t distribution with 8 degrees of freedom) were checked
against `unclassified_meta.da.combine_imputations`: same pooled LFC, SE, df, fmi, p, q and status for all five taxa.
The script does not import the package; it uses `scipy.stats` for the t distribution.

#### Where in the code

- `src/unclassified_meta/da.py`: `check_formula`, `run_ancombc2`, `imputation_inputs`, `_fit_imputations`, `_untestable`,
  `combine_imputations`, `p_adjust`, `combine_structural_zeros`
- `src/unclassified_meta/em.py`: `rubin`, `df_from_p`, `two_sided_p`
- `src/unclassified_meta/r/ancombc2.R`: the fit (`pseudo_sens = TRUE`, `struc_zero`, `neg_lb`), `structural_zeros.tsv`
- `src/unclassified_meta/cli.py`: the `da` options and defaults
- `docs/MI_POOLING_AUDIT.md`; README.md, "Reads that fit several taxa: EM and multiple imputation"

#### Limits

- No ANCOM-BC2 fit is run for the slide: the per-fit LFC, SE, W and p are toy input.
- Not drawn: `diff_robust_<term>` (the pooled call and ANCOM-BC2's own `diff_robust` in at least half of the fits),
  `n_fits`, `n_untestable`, the statuses `untestable` and `not_estimated`, `--rand-formula`, `--neg-lb`,
  `--reference-level`, the batch R worker.
- M = 3 is for reading by hand; the README advises 10 imputations, and 20 or more when `fmi` is above 0.3.

Files: [`figures/alg17_da_ancombc2_mi/`](figures/alg17_da_ancombc2_mi) (input data, script, PNG, PDF, SVG).

## Does a differential-abundance call survive other methods and other samples?

![Does a differential-abundance call survive other methods and other samples?](figures/alg18_robustness/alg18_robustness.png)

`da-robustness` on toy results. (a) One prevalence filter, then ANCOM-BC2, ALDEx2 and LinDA (optionally MaAsLin 3) on the same samples, formula and reference level. (b) The primary fits of five taxa as a dot matrix: triangle up or down for the sign of the effect, filled when q < 0.05; next to it the number of significant methods and the concordance class. A call on which all three agree is reported as "Robust across three complementary differential abundance frameworks". (c) The replicate checks reported in separate columns: leave one unit out, the exact sign-flip test over units, the share check, and the rule behind `conclusion`.

#### Steps

1. Design (panel a): the prevalence filter `--prv-cut` (0.10) is applied once to the primary table and the methods'
   own filters are switched off; every method gets the same samples, `--formula`, reference level and `--p-adjust`
   (BH). `--methods` defaults to `ancombc2,aldex2,linda`; `maaslin3` is optional. Effects are on different scales
   (natural log, log2 CLR) and are compared by direction and rank only. `--formula` and `--rand-formula` may
   hold only variable names and formula operators; a function call such as `log()` is refused.
2. Concordance (panel b; `input/primary.tsv`): per taxon, n = methods with q < `--alpha` (0.05). The class is the
   first match: `none` (n = 0), `conflicting_direction` (the significant methods differ in sign), `single_method`
   (n = 1), `all_significant_same_direction` (every requested method), `majority_significant_same_direction` (more
   than half), `partial_significant_same_direction` (at most half; needs four methods).
3. Refits (panel b, bottom): unique-only table, bootstrap tables (`--bootstrap-fits`, default 20), posterior
   realizations (`--realization-fits` 10), leave-one-out tables and other prevalence cuts (`--prv-cuts` 0.25,0.5).
   Direction stability is the share of successful refits with the primary's sign, significance stability the
   share with q < alpha and that sign. When fewer than half of the requested bootstrap or realization fits
   succeeded, both are not assessed. Their p-values are never pooled.
4. Leave one unit out (panel c, first table; `input/loo.tsv`; `--unit`): a unit whose removal loses q < alpha is a
   driver and sets `single_sample_driven`; a leave-one-out fit counts as significant only when its effect has the
   primary's sign. `replicate_consistency` needs every leave-one-out fit to have succeeded, no driver and a
   leave-one-out direction stability of at least 0.9 in the significant methods.
5. Unit sign-flip test (panel c; `input/units.tsv`): the per-unit change of log10(CPM + 1); all 2^n sign patterns
   are enumerated and `unit_exact_p` is the share with |mean| at least as large. Three paired units cannot give less
   than 2/8 = 0.25 (`unit_exact_p_min`).
6. Share check (panel c, second table; `input/shares.tsv`): the sign of each significant method's effect against the
   log2 change of the taxon's share of the table. In the toy ANCOM-BC2 calls Bacterium D higher although its share fell.
7. Conclusion (panel c, bottom): `high_confidence` only when q < alpha in at least 2 methods with one direction,
   bootstrap and realization direction stability >= 0.9 and significance stability >= 0.8 in those methods,
   assignment confidence not low, abundance stability not unstable, `replicate_consistency` true,
   `unique_zero_in_group` not true and, with `--struc-zero`, no ANCOM-BC2 structural zero in a tested group;
   `not_significant` when no method has q < alpha; otherwise `exploratory`. The unit test and the share check do not
   enter this rule.

The toy tables were checked against `unclassified_meta.robustness`: `concordance_table` (same n and class for the
five taxa), `unit_exact_test_detail` (0.25, minimum 0.25) and `replicate_rows` (same stabilities and driver). The script
does not import the package.

#### Where in the code

- `src/unclassified_meta/robustness.py`: `prevalence_filter`, `classify_concordance`, `concordance_table`,
  `resample_stability`, `replicate_rows`, `zero_group_after_leaving_out`, `unit_exact_test_detail`, `unit_level`,
  `share_check`, `conclude`, `CONCLUSION_RULE`, `preferred_wording`, `add_arguments_robustness`
- `src/unclassified_meta/da.py`: `check_formula`
- `src/unclassified_meta/r/ancombc2.R`, `aldex2.R`, `linda.R`, `maaslin3.R`
- `docs/DESIGN_robustness.md`, section 3; README.md, "MaAsLin 3 (fourth method)"

#### Limits

- No method is run for the slide: effects and q values are toy input, chosen to show five classes.
- The leave-one-out table shows ANCOM-BC2 only; the real table has one row per method, taxon and left-out unit, and
  the special case of a group left with only zeros (`loo_zero_group`), untestable fits and failed fits is not drawn.
- The share check uses condition means; with `--unit` and paired units the code takes the median per-unit log2 change.
- Not drawn: bootstrap and realization fits themselves, `--rarefy-depth`, `--feature-subset`, `da-resolutions`,
  the Spearman rank correlation of effects, `mde_80`, the MaAsLin 3 prevalence model, `--maaslin3-in-conclusion`.
  MaAsLin 3 1.5.8 is installed into the same R environment as the three core methods and runs only when named
  in `--methods`.
- With `--taxa-table` and no bootstrap tables nothing reaches `high_confidence` (bootstrap stability not assessed).
- Agreement between the methods is not independent validation: they share the reads, the samples and the model.

Files: [`figures/alg18_robustness/`](figures/alg18_robustness) (input data, script, PNG, PDF, SVG).
