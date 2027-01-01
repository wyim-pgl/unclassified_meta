# How sure is the assignment: realizations, read bootstrap and a confidence class

**Caption.** Three views of the uncertainty behind an EM count, for one example sample with three targets.
**a**, Posterior realizations: the shares of the candidates of a shared class are drawn from a Dirichlet
distribution and the shared reads are then drawn as whole reads; four of twenty realizations with their mean
and SD. **b**, Read bootstrap: all input fragments are drawn again with replacement as one multinomial over
the classes, unmapped reads included, and the EM is fitted again; four replicates and the summary of one
hundred. **c**, Bootstrap counts relative to the EM count, and the confidence class of each feature with the
rule that gives it.

## Steps

1. **Classes (a).** 700 input fragments: 300 only A, 8 only B, 100 shared by A and B, 150 only C, 142 unmapped.
   The EM count is A 397.40, B 10.60, C 150.
2. **Realizations (a).** For a laminar group the draw is exact: shares from Dirichlet(own reads + prior 0.5),
   then the shared reads as one multinomial of whole reads. Groups with crossing classes use a Gibbs chain of
   the same two draws (500 sweeps, started by importance resampling from 256 candidates). `em-uncertainty
   --realizations` (default 20) writes them; `panel-quant --imputations M` writes such tables for
   `da --imputations`, which pools the fits with Rubin's rules.
3. **Read bootstrap (b).** `--bootstraps` (default 100). Each replicate is one multinomial(input fragments,
   class fragments / input fragments) over the classes sorted by candidate tuple, the unmapped class included,
   so a replicate keeps the fragment total. The EM is refitted on the mapped classes of the replicate.
4. **Summary (b).** `em_bootstrap_abundance.tsv`: `em`, `boot_mean`, `boot_sd`, `boot_p2_5`, `boot_p97_5` and
   `boot_cv` (given when `boot_mean` is at least `--min-mean-for-cv`, default 1).
5. **taxa-uncertainty (b).** The same draw over the classifier's classes and its other reads; for a merged
   table whose panel counted the unclassified reads, one multinomial covers both sides.
6. **Confidence class (c).** `unique_fraction` = unique fragments / EM fragments, totals over samples.
   `low`: fraction below `--unique-fraction-cut` (default 0.5; `em_driven`), or fewer than 10 unique
   fragments, or median bootstrap CV above 0.5, or EM more than 2 x unique. `high`: not low, fraction at
   least 0.8, CV at most 0.2, identity class `same` or `reference`, not `mixed_identity`. `moderate`:
   otherwise. Here A is moderate (0.755), B is low (8 unique fragments), C is high.

## Where in the code

- `src/unclassified_meta/em.py`: `imputations`, `_Tree.flow`, `_chains`, `_sir_starts`, `PRIOR`, `SWEEPS`
- `src/unclassified_meta/uncertainty.py`: `resample_classes`, `_sample_task`, `run`, `classify`,
  `confidence_rule`, `add_arguments`
- `src/unclassified_meta/taxa_uncertainty.py`: `_sample_task` (the three bootstrap layouts), `_taxa_criteria`
- `src/unclassified_meta/panel.py`: `quantify` (`--imputations`), `src/unclassified_meta/em.py`: `rubin`

## Limits

- The toy group is laminar, so the script uses the closed form for the fit and the exact Dirichlet-tree draw.
  The Gibbs chain for crossing classes is described in one line and not run.
- The script uses the package's seeding (`default_rng([seed, 3, sample_index])` for the bootstrap, stream 4
  for the realizations) and the same order of draws. Its EM count, the first realizations and replicates,
  and the bootstrap mean and SD were compared once with `uncertainty._sample_task` and agree. This holds for
  `--engine python`; the native engine has its own random stream.
- One sample only: `boot_cv_median` is a median over samples and the totals are sums over samples.
- Not drawn: the alternative criteria (`even_split`, `any_candidate`), aggregation, the two output figures,
  the joint-EM layout of `taxa-uncertainty`, Rubin's rules themselves.
- The bootstrap and the realizations describe read sampling and assignment in one library. They are not
  biological replicates.

Run: `~/miniconda3/bin/python alg10_imputation_bootstrap.py`
