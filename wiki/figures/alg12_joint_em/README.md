# Joint EM: one fit for the classifier reads and the panel reads of a taxon

**Caption.** (a) The read classes of one sample from the two sealed class tables: the classifier side
(`taxa-table --per-read --assign em`) and the panel side (`panel-quant --ambiguous em`), with the class each one
becomes in the joint fit. `--panel-taxonomy` placed P1 and P2 on taxa A and B; P3 has no taxID; a decoy
stays a candidate. (b) Taxon A counted in two ways: `posthoc` fits each side alone and adds the rows
(16 + 4 = 20); `joint-em` sums classes with the same candidates and fits once (9 + 22 x 0.643 = 23.14).
(c) The merged counts under both modes with a bar plot (P3 is the same in both), and the panel reads per
feature in `collapsed.tsv`.

## Steps

1. Preconditions, checked by the code: the taxa table was made with `--per-read --assign em`, the panel with
   `panel-quant --ambiguous em` on the unclassified reads (`reads_scope` = `unclassified`), both with the same EM
   engine. Otherwise `--merge-mode joint-em` is refused. The default is `--merge-mode posthoc`.
2. Every panel candidate is projected into the token space of the taxa: a feature with status `collapsed` in the
   collapse plan becomes its taxon at the rank (P1 -> A, P2 -> B); any other feature becomes `#panel|<feature>`;
   a decoy becomes `#panel_decoy|<decoy>`. Unmapped fragments are not in the fit. Classifier-side tokens
   (`#dropped|`, `#unresolved|`, `#not_in_taxonomy|`) are kept as they are.
3. Classes with the same projected candidates are summed over the two sides ({A}: 8 + 1, {B}: 2 + 3,
   {A, B}: 10 + 12).
4. One EM (`em.expected_counts`) is fitted on the summed classes. Here A : B = 9 : 5, so A takes 0.643 of the 22
   shared reads.
5. Tokens are turned into rows: taxa and `#panel|` features are written; decoys and the `#` tokens of the
   classifier side compete for reads but get no row.
6. With `--imputations M` the M integer tables are drawn from the joint fit (its own random stream), not taken from
   the two sides.
7. `reconciliation.tsv` is filled by one E-step per side at the joint shares, so classified + panel reads still add
   up to the reads of the sample (20 + 25 here).
8. With `--panel-taxonomy`, `collapsed.tsv` lists every panel feature with its panel reads at the joint shares:
   each panel class is divided among its tokens by the joint shares, and features that share a token by their
   `panel-quant` counts (P1 = 1 + 12 x 0.643 = 8.71, P2 = 3 + 12 x 0.357 = 7.29, P3 = 4). Under `posthoc` the
   file holds the `panel-quant` counts (P1 4, P2 12, P3 4).

## Where in the code

- `src/unclassified_meta/joint_em.py`: `panel_token_map`, `project_panel_candidate`, `build_joint_classes`,
  `fit_joint_sample`, `target_feature_id`, `joint_unique_counts`
- `src/unclassified_meta/taxa.py`: `merge_with_panel` (branch `is_joint`), `collapse_plan`, `_parse_taxa_class_df`,
  `_parse_panel_class_df`
- `src/unclassified_meta/cli.py`: `--merge-mode` (choices `posthoc`, `joint-em`)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

## Limits

- The joint fit is one mixture: a taxon has one share for its classified reads and for its panel reads. Panel
  reads are the ones the classifier could not place, so this is an assumption; the slide states it and does not
  say which mode is closer to the truth.
- The two modes give the same counts for every group of candidates that has classes from one side only (P3), and
  when no feature is collapsed (without `--panel-taxonomy` no token is shared). They differ where a shared class
  meets candidates with reads on both sides.
- The toy fit is a plain EM loop; the numbers (posthoc A 20, B 16; joint A 23.142857, B 12.857143, P3 4) were
  checked against `em.expected_counts` and `joint_em.fit_joint_sample` of this worktree. The `collapsed.tsv`
  values follow `merge_with_panel` as read in the code; the merge itself was not run on sealed folders.
- The Python engine draws the reads of every class by conditional binomials (`em._draw_assignments`); only the
  native helper still draws classes of up to 16 reads one by one. A `--seed` therefore gives other imputation
  tables than before that change, from the same distribution.
- Not drawn: imputation draws, `unique_counts.tsv` of the merged rows, features with status `above_rank`,
  `dropped_lineage`, `not_in_taxonomy` (they stay `#panel|` tokens), the `--engine` check.
