# Zeros with EM counts: the evidence behind presence and structural zeros

![slide](alg16_detection_structural_zero.png)

**Caption.** `detection` for one toy taxon in three healthy and three diseased samples. (a) The per-sample evidence:
LCA reads, unique reads, EM expected counts, the mean and nonzero share over four imputations, and the bleed floor
with its flag; the plot shows the three count sources per sample. The healthy samples have no unique read, but EM
gives two of them a fraction of a shared read. (b) The per-group summary: samples with count != 0, reads, and whether
every sample of the group is 0, for each source. (c) What the tests downstream do: the structural zero is ANCOM-BC2's
own rule on the table it is given, and the EM values stay as written.

## Steps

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

## Where in the code

- `src/unclassified_meta/detection.py`: `load_em`, `load_lca`, `load_bleed`, `_lca_unassessed_mask` (NA rows),
  `detection_tables`, `_classify`, `interpretation`, `run`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (each sealed input is read once and checked against its sha256)
- `src/unclassified_meta/r/ancombc2.R`: `struc_zero`, `neg_lb`, `structural_zeros.tsv` (presence is count != 0)
- `src/unclassified_meta/da.py`: `combine_structural_zeros`, `combine_imputations`
- `src/unclassified_meta/robustness.py`: `group_unique_support`, `conclude` (condition 6)
- Reference.md, "Zeros with EM counts: `detection`"

## Limits

- One taxon only; `detection_summary.tsv` (one row per feature, `struc_zero_levels_<source>`) is not drawn as a table.
- The bleed floor values of the toy are given as input, not computed (see `alg15_bleed_floor`).
- Panel c states what follows from the code paths; no ANCOM-BC2 fit was run on the toy taxon. That a taxon flagged
  by ANCOM-BC2 is missing from that fit's result table is taken from `r/ancombc2.R` and the README.
- `--neg-lb` (a sensitivity analysis of ANCOM-BC2) and `--feature` are not shown.
- A structural zero under LCA or unique reads is read evidence, not proof of biological absence.
