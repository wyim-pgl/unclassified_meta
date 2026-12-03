# Design: viral haplotype evidence, EM uncertainty and differential-abundance robustness

_2026-11-19. Extends the panel workflow (`panel-build` → `panel-quant` → `da`) and the EM work of
`src/unclassified_meta/em.py`. Nothing here changes a default of an existing command._

## Principles

1. **Sequence clusters are not haplotypes.** A 97/98/99 % identity cluster of contigs is an *operational
   sequence cluster*. It becomes a *candidate strain-like lineage* only when its members differ from other
   clusters inside homologous, overlapping regions (not merely by covering other parts of the genome), a
   *phased viral haplotype* only when reads link its distinguishing variants, and a *reference-supported viral
   strain* only when its consensus matches a reference genome closely over most of that genome. Every label is
   traceable to the rows that justify it.
2. **Observed counts are never overwritten.** Five matrices are kept apart: unique fragments, EM expected
   fragments, bootstrap realizations, normalized abundance, taxonomically aggregated abundance.
3. **Resampling is not replication.** Bootstrap replicates, EM/posterior realizations and technical replicates
   measure read-sampling and assignment instability. They are never counted as biological replicates, and their
   p-values are never pooled (Rubin's rules in `da --imputations` remain the one justified pooling, for the
   ANCOM-BC2 test of posterior imputations).
4. **Agreement is not validation.** ANCOM-BC2, ALDEx2 and LinDA are complementary frameworks applied to the same
   reads. Agreement is reported as *"robust across three complementary differential abundance frameworks"*,
   never as *"validated by three independent statistical methods"*.
5. **Dimensions stay separate.** Sequence-assignment confidence, abundance-estimation stability,
   differential-abundance support and cross-method agreement are reported as separate columns. The only
   combination is a rule-based `conclusion` (`high_confidence` / `exploratory`) whose rule is printed with it.

## Data flow

```
run ──► strain-evidence ──► viral_strain_clusters.tsv ──► panel-build --strain-clusters F --strain-resolution 98
            │                (+ overlap, haplotype tables)          (one feature per operational cluster)
            ▼
     reads (optional) → local phasing                       panel-quant (now also writes
                                                             equivalence_classes.tsv, unique_counts.tsv)
                                                                   │
                                                             em-uncertainty ──► bootstrap/ realizations/ matrices
                                                                   │            em_bootstrap_abundance.tsv
                                                                   │            em_assignment_uncertainty.tsv
                                                                   │            viral_unique_read_support.tsv
                                                                   ▼
                                                             da-robustness (ANCOM-BC2, ALDEx2, LinDA on the
                                                               primary, unique-only, bootstrap, realization,
                                                               leave-one-out and prevalence-filter matrices)
                                                                   │
                                                             da-resolutions (97 / 98 / 99 % panels)
```

## 1. `strain-evidence` (module `strains.py`)

Input: a finished `run` folder (`contigs/contigs.fa`, `tables/contig_category.tsv`, `references.used.json`),
the viral reference FASTA (the run's, or `--reference`), optionally a sample sheet / `--input-dir` for phasing.

1. Viral contigs with a BLASTN reference hit are grouped by that reference. Each group is aligned to its
   reference genome with `minimap2 -c --cs -x asm20` (all alignments, incl. supplementary).
2. **Overlap analysis.** For each pair of contigs on one reference: reference interval of each, overlap (bp),
   SNVs and indels between the two *inside the overlap only*, identity over the overlap, relation
   (`overlapping_identical`, `overlapping_divergent`, `disjoint` = a coverage difference, not divergence).
3. **Operational clusters** at each `--identity` (default 97,98,99): single linkage on pairs with overlap
   ≥ `--min-overlap` (200 bp) and overlap identity ≥ threshold. Contigs disjoint from all others stay singletons
   flagged `unresolved_disjoint` (they may belong to any cluster).
4. **Chimera / artifact flags**: split or non-collinear alignments, segments best matching different
   references, a jump in windowed identity along the contig, low aligned fraction.
5. **Variant phasing** (with reads): fragments aligned to the reference(s) with Bowtie 2 (pairs kept together);
   SNVs/indels called from the pileup (depth, alt count, allele frequency, base quality, both strands, binomial
   test against `--error-rate`); variant pairs linked by fragments covering both sites (2×2 tables, r², D');
   local blocks = consecutive variant sites spanned jointly by ≥ `--min-link` fragments; local haplotypes =
   complete allele patterns over a block, frequencies with bootstrap intervals; a pattern explainable as
   sequencing error of a more frequent neighbour is flagged `possible_error`. Read length, insert-size
   distribution, depth and the longest phasable span are reported per sample and reference.
   **Blocks are local**: no genome-wide haplotype is ever produced from disconnected blocks.
6. **Classification** per cluster and resolution (`viral_strain_clusters.tsv`):
   `operational_sequence_cluster` → `candidate_strain_lineage` (divergent from another cluster in an overlap
   ≥ min-overlap, not chimeric) → `phased_viral_haplotype` (≥ 2 of its distinguishing variants carried by one
   supported local haplotype; block ids listed) → `reference_supported_viral_strain` (consensus identity ≥
   `--reference-identity` 99 % over ≥ `--reference-cover` 80 % of the genome). The evidence columns name the
   overlap pairs and haplotype blocks used.

Outputs: `viral_cluster_overlap.tsv`, `viral_haplotype_evidence.tsv`, `viral_strain_clusters.tsv`,
`phasing_limits.tsv`, `figures/overlap_tracks_<ref>.png`, `figures/linkage_<ref>_<block>.png`, sealed
`MANIFEST.json`.

`panel-build --strain-clusters viral_strain_clusters.tsv --strain-resolution 98` splits each reference bin into
one feature per operational cluster (`feature_id` gets `|c98_NNN`, column `parent_feature` keeps the bin), so
that the panel can be quantified at each resolution.

## 2. `em-uncertainty` (module `uncertainty.py`)

Input: a sealed `panel-quant` folder (any `--ambiguous` mode), which now also writes
`equivalence_classes.tsv` (sample, candidates, fragments; every fragment once) and `unique_counts.tsv`.

- **Matrices**: `unique_counts.tsv` (copied), `em_expected_counts.tsv`, `bootstrap/counts_NNN.tsv`
  (`--bootstraps`, default 100), `realizations/counts_NNN.tsv` (`--realizations`, default 20; integer draws from
  the posterior assignment, `em.imputations`), `normalized_abundance.tsv` (EM fragments per million input
  fragments), `aggregated_counts.tsv` (by `--aggregate-by` column of features.tsv, `parent_feature` when present,
  or a `panel-taxonomy` table).
- **Read bootstrap**: within each sample, the fragments are resampled with replacement (multinomial over the
  equivalence classes, the unmapped class included, total = input fragments). A fragment is a read pair, so pairs
  stay together. The EM is refitted on every replicate. Seeds: `numpy.random.default_rng([seed, 3, sample_index])`.
- **Alternative mapping criteria**: unique only, even split of shared fragments, EM, and "any candidate"
  (every shared fragment counted for each of its candidates: an upper bound).
- `em_bootstrap_abundance.tsv` (feature × sample): EM point, bootstrap mean, SD, 2.5/97.5 percentiles, CV (when
  the mean ≥ 1 fragment).
- `em_assignment_uncertainty.tsv` (feature × sample): unique, shared (fragments in classes with this feature and
  others), EM, unique fraction of EM, realization SD and interval, even-split and any-candidate counts.
- `viral_unique_read_support.tsv` (feature): totals of the above, `em_driven` (unique fraction < 0.5),
  stability ratio across criteria, bootstrap CV, sequence evidence (identity class, mixed identity), and
  `assignment_confidence` (`high`, `moderate`, `low`) with the rule written in the file header.
- Figures: unique vs shared support per feature, bootstrap abundance distributions.

## 3. `da-robustness` (module `robustness.py`; R scripts `r/aldex2.R`, `r/linda.R`)

Methods: ANCOM-BC2 (existing `r/ancombc2.R`), ALDEx2 (`aldex.clr` + `aldex.glm`, Monte-Carlo Dirichlet
instances, `--mc-samples` 128), LinDA (`MicrobiomeStat::linda`, fixed or mixed formula). All three receive the
same samples, formula, reference level, and the same prevalence-filtered feature set (the filter is applied in
Python before any method runs, then the methods' own filters are switched off). Every method writes one
standardized table: `feature_id, term, effect, se, ci_low, ci_high, stat, p, q, effect_definition`.

- ANCOM-BC2: bias-corrected natural-log fold change; ALDEx2: CLR-scale glm coefficient (mean over Monte-Carlo
  instances); LinDA: bias-corrected CLR-scale coefficient (log2). Effects are compared by **direction and rank**,
  never as one quantity.
- ALDEx2's Dirichlet Monte Carlo models the sampling of counts *given* an integer table; it does not know which
  feature an ambiguous read belongs to. EM expected counts are rounded for ALDEx2 (documented); assignment
  uncertainty enters only through the realization and bootstrap tables.

Analyses (each method; `--bootstrap-fits`, `--realization-fits` choose how many tables are refitted):
primary (EM expected), unique-only, bootstrap tables, posterior realizations, leave-one-sample-out (or
leave-one-unit-out with `--unit`), alternative prevalence cuts (`--prv-cuts`).

Outputs:
- `differential_abundance_stability.tsv` (method × feature × term): primary effect/q, bootstrap effect median
  and 2.5/97.5 %, **directional stability** = share of resampled fits with the primary's sign,
  **significance stability** = share with q < alpha, the same for realizations, unique-only effect/q, filter
  sensitivity.
- `cross_method_concordance.tsv` (feature × term): methods tested, methods with q < alpha, sign per method,
  direction agreement, effects with their definitions, rank correlation summary in the header. No p-value pooling.
- `replicate_sensitivity.tsv`: per left-out sample/unit and summary rows: direction and significance stability,
  `single_sample_driven`, group sizes, largest single-sample share of a group's abundance, minimal detectable
  effect at 80 % power from the primary SE. Leave-one-out fits that return no effect for a feature (2026-11-30
  user decision, conservative): when the left-out unit held every non-zero count of one group of the term (that
  group is all zero without it; checked on the analysed counts of the fitted samples), the unit DRIVES the call:
  it is listed in `drivers` and `loo_zero_group`, counts as not same direction and not significant, and makes
  `single_sample_driven` true when the primary is significant. Any other fit without an effect is not assessed
  (`loo_untestable`, `loo_n_untestable`; `significant` and `same_direction` NA in its row) and left out of both
  stabilities and of `drivers`. Direction stability is computed over the fits with an effect, significance
  stability over the fits with a q (a finite effect without q is not a lost call). Each stability needs at least
  half of the leave-one-out fits eligible, else it is NaN and `replicate_consistency` is false.
  `same_direction` and `significant` are True / False / NA columns. `robustness_summary.tsv` carries
  `loo_n_untestable` (the largest count over the methods behind `replicate_consistency`).
- `robustness_summary.tsv`: one row per feature × term with the four dimensions as separate columns
  (`assignment_confidence`, `abundance_stability`, `da_support`, `cross_method_agreement`), replicate
  consistency, `robustness_basis` (which of method agreement / effect-direction stability / read-assignment
  stability / clustering-resolution stability / biological replicate consistency hold) and `conclusion`.
- `robustness_report.md`: design, n per group and power limits, wording rules, high-confidence vs exploratory
  findings, unit-level evidence, share direction check, rarefied fits, software versions, parameters, seeds.

Unit level, shares and depth (added 2026-11-30 after a review of the OSD18 run: 3 plants x 2 conditions x 3
replicates; replicate-level p-values treated replicates as independent, and macho carried ~9x more bacterial reads
per host read, so pseudo-count + CLR effects moved every non-zero genus up). None of these enters the conclusion
rule (a recorded user decision); they are separate columns and report sections.
- `unit_level.tsv` (with `--unit`, when every unit carries both conditions = paired, or one condition each =
  unpaired; a mixed design is reported as not computed): per feature x term x unit the replicate means of
  log10(CPM + 1) and of the share (CPM over the sample total of the table), the within-unit effect; SUMMARY rows
  with `unit_effect_median`, `units_same_direction` (units on the side of the mean unit effect / units),
  `unit_exact_p` (exact two-sided sign-flip over the 2^n patterns, or label permutation over the C(n, n1)
  labelings; Monte Carlo with 20000 draws beyond 2^16, `unit_p_method` = `exact` / `monte_carlo`),
  `unit_exact_p_min` (2 / 2^n paired; 2 / C(n, n1) for equal unpaired groups, else 1 / C(n, n1); Monte Carlo:
  max(that bound, 1 / (draws + 1))) and a paired / Welch t on the unit means (descriptive). Units without a finite
  mean are left out of n, the t, its df and the exact test. 3 paired units: p >= 0.25.
- Fitted cohort and contrast: the unit-level and share checks use the samples the R fits keep (no missing value
  in a `--formula` / `--rand-formula` variable; recorded as `fitted_samples` in `MANIFEST.json` and in the table
  headers). The reference level is resolved once (`--reference-level`, else as R codes the column: numeric labels
  in numeric order, TRUE / FALSE as logical, text by the locale's collation; when collations could disagree on the
  first text label the run stops and asks for `--reference-level`) and passed to every fit, leave-one-out,
  resampled and rarefied fits included. A group term of the unit / share checks missing from a primary result
  stops the run.
- `share_check.tsv` and `sample_shares.tsv` (always): share = count / sample total of the table; the share change
  is the median per-unit log2 change (paired units), the change of the condition means of unit means (unpaired),
  else of the sample means. `share_direction_agrees_<method>` compares the primary effect sign;
  `share_direction_agrees` (summary) uses the significant methods, all tested methods when none;
  `share_change_lt_1.5x` flags small share changes.
- `--feature-subset FILE` (one feature_id per line) restricts the table before the prevalence filter, so shares
  and rarefaction use the subset total. A list inside a folder this program wrote must be listed, unchanged, in
  that folder's manifest; a hand-made list elsewhere is accepted (its sha256 is recorded either way).
- `--rarefy-depth N` (0 = off, default) / `--rarefy-seeds K` (20): the counts of the tested features are made
  integer per sample with the total preserved (floor, then the remaining reads, column total rounded half up, to
  the largest fractional parts; ties by `numpy.random.default_rng([seed, 19, k, sample index])`; cell-wise rounding
  would turn four cells of 0.5 into zero reads) and rarefied without replacement to N per sample
  (`numpy.random.default_rng([seed, 17, k])`; samples below N left out), the primary fit of every method is rerun
  per seed with the primary reference level, and `rarefied_stability.tsv` gives the share of seeds with q < alpha
  and the direction stability; summary column `rarefied_support`. A level left with fewer than 2 samples is dropped
  from the rarefied fits and its term is not assessed; when the reference level is lost no rarefied fit is run and
  every term is not assessed (otherwise C would silently be compared with B instead of A). Rarefied tables are
  resamples of the same samples, not replicates.
- Figures: bootstrap effect distributions, direction-stability heatmap, concordance plot, replicate-level
  abundance plot.

`da-resolutions --run 97=DIR --run 98=DIR --run 99=DIR` → `multi_resolution_robustness.tsv`: per parent feature,
significance and direction at each resolution, consistent or not.

## 4. `da-robustness --taxa-table` (the full taxa table, 2026-11-30)

**Gap.** The chain above (`panel-quant --ambiguous em` → `em-uncertainty` → `da-robustness --em-uncertainty`)
quantifies only the reads given to `panel-quant`, which are the reads the classifier did not assign. For OSD18 RNA
tobamovirus the classifier assigned 11.16 M reads, and the robustness run quantified the 66,764 (0.6 %) left
unassigned. Its conclusions describe that remainder, not the organism. `taxa-table --per-read --assign em
--imputations M --merge-panel Q --panel-taxonomy T` already builds the table over all reads (classified + panel,
panel features collapsed into their taxon rows).

**What the taxa-table EM provides compared with what da-robustness needs**

| da-robustness input | em-uncertainty folder | taxa-table folder (`merged/`, or the unmerged `--assign em` folder) |
|---|---|---|
| primary (EM expected counts) | `em_expected_counts.tsv` | `counts.tsv` |
| unique-only table | `unique_counts.tsv` | unmerged: `unique_counts.tsv`. merged: **new**, written by the merge when the taxa side has `unique_counts.tsv` and the panel-quant folder seals `equivalence_classes.tsv` + `unique_counts.tsv`: taxa unique reads + panel fragments whose candidates all map to the row (`--ambiguous em`; a decoy or a feature of another row breaks it), or the collapsed panel counts (ledger policy, where counts are unique by construction). The two sides hold disjoint reads, so the sum is exact |
| realizations (posterior draws) | `realizations/counts_NNN.tsv` | `imputations/counts_NNN.tsv` (`em.imputations`; taxa stream 1, panel stream 2, merged per imputation) |
| read-bootstrap tables | `bootstrap/counts_NNN.tsv` | **with `taxa-uncertainty`**: written from `taxa/equivalence_classes.tsv` (and `quant/fragment_classes.tsv` when merged); without `taxa-uncertainty`, none |
| assignment confidence | `viral_unique_read_support.tsv` | with `taxa-uncertainty`: `assignment_support.tsv` (unique fraction + bootstrap CV). With `--taxa-table` directly: derived in `da-robustness` with CV undefined, at most `moderate`, written to `assignment_support.tsv` |
| bootstrap abundance CV | `em_bootstrap_abundance.tsv` | with `taxa-uncertainty`: `em_bootstrap_abundance.tsv`; directly from `--taxa-table`: **none**, so `abundance_stability` is `not_assessed` |
| normalized abundance | `normalized_abundance.tsv` | from the primary table (per million of the table's column sum), as for `--counts` |
| features | `--features` | the folder's `features.tsv` (`--features` is refused) |

**Full-sample read bootstrap (`taxa-uncertainty`, module `taxa_uncertainty.py`).** `taxa-table --per-read --assign em`
now writes `equivalence_classes.tsv` (`T_DROPPED_WHOLE`, `T_UNCLASSIFIED`, `T_BELOW`, and candidate token tuples per
sample) and `taxa-table --merge-panel` seals its `taxa_dir`, `taxa_manifest_sha256`, `panel_quant_dir`,
`panel_provenance_sha256`, and `reads_scope` in `MANIFEST.json`. `taxa-uncertainty --taxa-table DIR -o OUT` consumes
either an unmerged `taxa-table --per-read --assign em` folder or a `merged/` folder:
- For `reads_scope == 'unclassified'`, each replicate draws **one** joint multinomial of `total_input_reads` across the
  taxa equivalence classes (plus `dropped_whole`) and the panel classes (including unmapped), refits EM on both sides,
  and collapses panel features via `collapsed.tsv`.
- For `reads_scope == 'all'`, each side resamples its full read universe (`Multinomial(N_total)`), refits EM (or applies
  panel ledger policy), and merges/collapses per replicate.
- Writes `unique_counts.tsv`, `em_expected_counts.tsv`, `normalized_abundance.tsv`, `em_bootstrap_abundance.tsv`,
  `em_assignment_uncertainty.tsv`, `assignment_support.tsv`, `bootstrap/counts_NNN.tsv`, `realizations/counts_NNN.tsv`,
  and figures, sealed with `MANIFEST.json`.

**Interfaces.** `--taxa-table DIR` and `--taxa-uncertainty DIR` are mutually exclusive with `--em-uncertainty` and
`--counts`. Both carry manifests checked privately before reading, and record `taxa_table` (folder, step, imputations,
bootstraps, reads scope, unique table present) in `MANIFEST.json`. With `--taxa-table` directly, no feature can be
`high_confidence` (`not_assessed`); with `--taxa-uncertainty`, full-sample bootstrap stability and bootstrap CV are
assessed under the exact unchanged conclusion rule.

## Reproducibility

Every new folder is sealed with `MANIFEST.json` (parameters, seeds, input checksums, Python package versions,
R `sessionInfo()` per method, external tool versions); consumers verify before reading.
