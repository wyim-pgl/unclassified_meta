# Does a differential-abundance call survive other methods and other samples?

![slide](alg18_robustness.png)

**Caption.** `da-robustness` on toy results. (a) One prevalence filter, then ANCOM-BC2, ALDEx2 and LinDA (optionally
MaAsLin 3) on the same samples, formula and reference level. (b) The primary fits of five taxa as a dot matrix:
triangle up or down for the sign of the effect, filled when q < 0.05; next to it the number of significant methods
and the concordance class. A call on which all three agree is reported as "Robust across three complementary
differential abundance frameworks". (c) The replicate checks reported in separate columns: leave one unit out, the
exact sign-flip test over units, the share check, and the rule behind `conclusion`.

## Steps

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

## Where in the code

- `src/unclassified_meta/robustness.py`: `prevalence_filter`, `classify_concordance`, `concordance_table`,
  `resample_stability`, `replicate_rows`, `zero_group_after_leaving_out`, `unit_exact_test_detail`, `unit_level`,
  `share_check`, `conclude`, `CONCLUSION_RULE`, `preferred_wording`, `add_arguments_robustness`
- `src/unclassified_meta/da.py`: `check_formula`
- `src/unclassified_meta/r/ancombc2.R`, `aldex2.R`, `linda.R`, `maaslin3.R`
- `docs/DESIGN_robustness.md`, section 3; README.md, "MaAsLin 3 (fourth method)"

## Limits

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
