# Differential abundance over imputed tables: ANCOM-BC2 and Rubin's rules

![slide](alg17_da_ancombc2_mi.png)

**Caption.** `da --imputations` on toy fits. (a) ANCOM-BC2 is run on the EM expected table and on each of the M
imputation tables; only the M imputation fits are pooled. (b) Pooling one taxon over M = 3 fits: the mean estimate,
the within and between variance, the total variance, lambda (`fmi`), the Barnard-Rubin degrees of freedom and the
two-sided p; the plot shows each fit and the pooled estimate with its standard error. (c) `mi_results.tsv` for five
taxa with the BH-adjusted q, and `mi_structural_zeros.tsv`: structural zeros are counted per taxon over the fits and
are never pooled.

## Steps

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

## Where in the code

- `src/unclassified_meta/da.py`: `check_formula`, `run_ancombc2`, `imputation_inputs`, `_fit_imputations`, `_untestable`,
  `combine_imputations`, `p_adjust`, `combine_structural_zeros`
- `src/unclassified_meta/em.py`: `rubin`, `df_from_p`, `two_sided_p`
- `src/unclassified_meta/r/ancombc2.R`: the fit (`pseudo_sens = TRUE`, `struc_zero`, `neg_lb`), `structural_zeros.tsv`
- `src/unclassified_meta/cli.py`: the `da` options and defaults
- `docs/MI_POOLING_AUDIT.md`; README.md, "Reads that fit several taxa: EM and multiple imputation"

## Limits

- No ANCOM-BC2 fit is run for the slide: the per-fit LFC, SE, W and p are toy input.
- Not drawn: `diff_robust_<term>` (the pooled call and ANCOM-BC2's own `diff_robust` in at least half of the fits),
  `n_fits`, `n_untestable`, the statuses `untestable` and `not_estimated`, `--rand-formula`, `--neg-lb`,
  `--reference-level`, the batch R worker.
- M = 3 is for reading by hand; the README advises 10 imputations, and 20 or more when `fmi` is above 0.3.
