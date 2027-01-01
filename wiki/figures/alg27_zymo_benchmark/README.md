# Zymo mock community: which step recovers each kit species

**Caption.** Benchmark script `benchmarks/metagenomics_eval/zymo_decomposition.py`; toy numbers. (a) The
order of rules that decide whether a reference title or taxID is one of the kit species, applied to eight
titles; the last column names the rule that decided. (b) One sample of 1,000 input fragments: counts per
kit species after the baseline classifier, a larger database, and assembly plus panel; the recovery stage
of each species; the remainder not assigned at the rank; and the L1 error against the expected shares.
(c) Expected share and the shares found by the baseline and after assembly. (d) Expected shares are
looked up by sample or by mixture label (even, log).

## Steps

1. Matching (`_match_kit_species`). Rule 1: a title with a virus, phage, plasmid, satellite, viroid or
   transposon word, or taxID 12450, is never a kit species. Rule 2: a taxID decides when present; a known
   strain taxID is mapped to its species taxID (511145 -> 562) and looked up in the kit list; with
   `--nodes` the species is found on the path in `nodes.dmp`; a kit species among the lineage names also
   counts; any other taxID is not a kit species. Rule 3: without a taxID, a title holding `-like` is
   rejected (panel bins labeled "<title>-like"). Rule 4: the title must be a kit name or synonym
   (`Lactobacillus fermentum` -> `Limosilactobacillus fermentum`), alone or followed by a strain designation
   (`str.`, `strain`, `subsp.`, a token with a digit, or a designation such as `EGD-e`); a plain capitalized
   word after the name is not a designation.
2. The script applies these rules to `input/labels.tsv` with the regular expressions copied from the code.
3. Counts of all features that match one kit species are summed per sample for each step
   (`_profile_species_lookup`). All steps must report the same input total, which is the denominator.
4. `recovery_stage` (`decompose_zymo`): `baseline_detected` when the baseline count is at least
   `--min-count` (default 1.0); otherwise `db_expansion_only` when the `--expanded-db` count is; otherwise
   `assembly_recovered` when the `--assembly` count is; otherwise `still_missed`. Toy: two species at the
   baseline, one with the larger database, one after assembly.
5. Features that match no kit species are extra candidates: `non_kit_taxon`, `sequence_only_unresolved`
   (panel classes unmatched, like, protein_like) or `unresolved_at_rank`. Unassigned at the rank = input
   - kit counts - `non_kit_taxon` counts: 1,000 - 440 - 10 = 550 at the baseline, 78 after assembly.
6. Expected shares (`--expected-tsv`, column `expected_read_prop`; `_match_expected_row`): the one row that
   names the sample wins; otherwise rows with a blank sample whose `mixture` equals the sample's label from
   `--mixtures sample=even|log` (case ignored). No match leaves the error NA.
7. `read_prop_l1_<step>` = sum over kit species of |count / input - expected_read_prop|:
   0.560 (baseline), 0.345 (larger DB), 0.090 (assembly) on the toy.

## Where in the code

- `benchmarks/metagenomics_eval/zymo_decomposition.py`: `normalize_species_label`, `_match_kit_species`,
  `REFERENCE_SUFFIX_RE`, `STRAIN_DESIGNATION_RE`, `LIKE_LABEL_RE`, `NON_TARGET_ORIGIN_RE`,
  `_profile_species_lookup`, `_unresolved_category`, `_resolve_stage_totals`, `_load_expected_table`,
  `_match_expected_row`, `decompose_zymo`, `main`
- `benchmarks/metagenomics_eval/adapters.py`: `UNRESOLVED_CLASSES`, `MethodProfile`
- `benchmarks/metagenomics_eval/README.md`

## Limits

- All counts and expected shares are invented (four of the ten kit species); the real kit proportions are
  not shown. The script did not run `zymo_decomposition.py`.
- `zymo_decomposition.py` scores the ten Zymo kit species.
- The script's matcher leaves out the `--nodes` taxonomy walk and the lineage rule.
- The decomposition has no host or decoy class: fragments without a call at the scored rank are one
  remainder. Detection precision, recall, Bray-Curtis, RMSE, Spearman and decoy rates belong to
  `score_benchmark.py`, which scores the synthetic mock cohort, not the Zymo samples.
- Left out: `expected_genome_prop` (stored, no error computed), external profiles (`--external`),
  `assembly_unique_count`, `reconciliation_status`, and the sealed outputs (`zymo_species_decomposition.tsv`,
  `zymo_extra_candidates.tsv`, `zymo_summary.tsv`, `zymo_report.md`).
