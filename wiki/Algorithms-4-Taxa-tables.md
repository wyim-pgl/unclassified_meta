[Algorithms](Algorithms.md) / Stage 4: taxa tables, joint EM, effective abundance, panel taxonomy

How classifier reads and panel reads end in one table per rank.

* [One count table from per-read classifier lines and panel features](#one-count-table-from-per-read-classifier-lines-and-panel-features)
* [Joint EM: one fit for the classifier reads and the panel reads of a taxon](#joint-em-one-fit-for-the-classifier-reads-and-the-panel-reads-of-a-taxon)
* [Effective abundance: read counts divided by the length that can give a read](#effective-abundance-read-counts-divided-by-the-length-that-can-give-a-read)
* [One organism, one feature: a taxID for each panel feature](#one-organism-one-feature-a-taxid-for-each-panel-feature)

## One count table from per-read classifier lines and panel features

![One count table from per-read classifier lines and panel features](figures/alg11_taxa_table_merge/alg11_taxa_table_merge.png)

(a) The taxonomy of the index (family F, genus G, species A and B, strain A1) and the nine reads of one sample, with the accepted taxa of each read and its outcome under `--assign lca` and `--assign em`. (b) The count table at rank S and the ledger under both rules: LCA sends the two reads that fit A and B to the genus, above the rank; EM shares them 0.75 : 0.25. (c) `--merge-panel` with `--panel-taxonomy`: the three reads the classifier left were counted on the panel; feature P1 (taxID A1) is added to row A, P2 keeps its own row, the unmapped read is `panel_rest`, and the reconciliation adds up to nine reads.

#### Steps

1. Read the per-read file of each sample (`taxa-table --per-read --nodes --names --taxonomy-name`). Consecutive
   lines with one read ID are one read.
2. A line is accepted when score >= `--min-score` and hit length >= `--min-hitlen` (both default 0; the example
   uses 49 and 22). A read without an accepted line is `below_threshold` (it had lines) or `unclassified` (it had
   none). These are the reads `extract` writes with the same thresholds (r7, r8, r9).
3. `--assign lca` (default): a read with one accepted taxon is counted for it; with several, for their lowest
   common ancestor. The taxon is followed up to `--rank` (default S): strain A1 counts for species A (r2, r6).
   An ancestor above the rank is `unresolved_above_rank` and is not in the table (r4, r5: genus G).
4. `--assign em`: each accepted taxon is first followed up to the rank; reads with the same set of candidates
   form one class ({A}: 3, {B}: 1, {A, B}: 2). The maximum-likelihood shares (0.75, 0.25) divide the shared
   class: A = 3 + 2 x 0.75 = 4.5, B = 1 + 2 x 0.25 = 1.5. The table then holds expected reads (six decimals).
5. The ledger has one outcome per read: `kept_at_rank`, `unresolved_above_rank`, `dropped_lineages`
   (`--drop-lineage`), `below_threshold`, `unclassified` (and `rounding_residual`); they add up to
   `input_fragments`.
6. `--merge-panel QUANT/counts.tsv` (merge mode `posthoc`, the default) appends the panel features. With
   `--panel-taxonomy`, a feature whose taxID lies at or below the rank is added to that taxon's row (P1 into A);
   a feature without a taxID stays a row (P2). `merged/collapsed.tsv` lists every feature with its status.
7. `merged/reconciliation.tsv`: `classified_kept_at_rank` + `classified_dropped_lineages` +
   `classified_unresolved_above_rank` (+ `classified_rounding_residual`) + `panel_features` + `panel_rest` must
   equal `total_input_reads` when the panel was counted on the unclassified reads; if not, the merge stops.

#### Where in the code

- `src/unclassified_meta/extract.py`: `centrifuge_reads`, `centrifuge_read_hits` (what a read and an accepted line are)
- `src/unclassified_meta/taxa.py`: `build_table_from_per_read` (LCA, EM classes, ledger), `Taxonomy.lca`,
  `collapse_plan`, `apply_collapse`, `merge_with_panel`, `check_merge_mode`, `LEDGER_COLS`
- `src/unclassified_meta/em.py`: `expected_counts`
- `src/unclassified_meta/cli.py`: `taxa-table` options
- README: "Adding the classifier's taxa: `taxa-table`", "Reads that fit several taxa: EM and multiple imputation"

#### Limits

- The toy EM is a plain EM loop in the script. The pipeline solves laminar groups in closed form and other groups
  by SQUAREM with a certified stop; both give the maximum-likelihood counts. The toy counts (A 4.5, B 1.5) were
  checked against `em.expected_counts` of this worktree.
- Not drawn: `--drop-lineage`, taxa above the rank and taxIDs missing from the taxonomy as EM candidates;
  `--imputations`; Kraken-style reports as input; a panel counted on all reads (`--panel-lineage`, no
  reconciliation); `--merge-mode joint-em` (slide alg12); the statuses `above_rank`, `dropped_lineage` and
  `not_in_taxonomy` of `collapsed.tsv`.
- The panel side of the example uses the default `panel-quant --ambiguous ledger` (whole reads).
- Feature IDs are shown as A, B; the real IDs are `namespace|taxID|rank`.

Files: [`figures/alg11_taxa_table_merge/`](figures/alg11_taxa_table_merge) (input data, script, PNG, PDF, SVG).

## Joint EM: one fit for the classifier reads and the panel reads of a taxon

![Joint EM: one fit for the classifier reads and the panel reads of a taxon](figures/alg12_joint_em/alg12_joint_em.png)

(a) The read classes of one sample from the two sealed class tables: the classifier side (`taxa-table --per-read --assign em`) and the panel side (`panel-quant --ambiguous em`), with the class each one becomes in the joint fit. `--panel-taxonomy` placed P1 and P2 on taxa A and B; P3 has no taxID; a decoy stays a candidate. (b) Taxon A counted in two ways: `posthoc` fits each side alone and adds the rows (16 + 4 = 20); `joint-em` sums classes with the same candidates and fits once (9 + 22 x 0.643 = 23.14). (c) The merged counts under both modes with a bar plot (P3 is the same in both), and the panel reads per feature in `collapsed.tsv`.

#### Steps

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

#### Where in the code

- `src/unclassified_meta/joint_em.py`: `panel_token_map`, `project_panel_candidate`, `build_joint_classes`,
  `fit_joint_sample`, `target_feature_id`, `joint_unique_counts`
- `src/unclassified_meta/taxa.py`: `merge_with_panel` (branch `is_joint`), `collapse_plan`, `_parse_taxa_class_df`,
  `_parse_panel_class_df`
- `src/unclassified_meta/cli.py`: `--merge-mode` (choices `posthoc`, `joint-em`)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

#### Limits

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

Files: [`figures/alg12_joint_em/`](figures/alg12_joint_em) (input data, script, PNG, PDF, SVG).

## Effective abundance: read counts divided by the length that can give a read

![Effective abundance: read counts divided by the length that can give a read](figures/alg13_effective_abundance/alg13_effective_abundance.png)

(a) Where the length L of each row comes from in the example: three taxon rows from `--size-table` with `--seqid2taxid` (sequences summed per assembly, assemblies of a taxID averaged) and one panel feature from the panel's `features.tsv`; the notes list the other sources. (b) The three formulas and the worked table: effective length, reads per 1,000 bp (RPK) and the share of genome copies, for four rows of one sample. (c) Bar plot of the share of reads and the share of copies of each row, and the three files the command writes. The count table itself is only read.

#### Steps

1. `effective-abundance --table DIR` verifies the seal of a `taxa-table`, `taxa-table/merged` or `panel-quant`
   folder and reads `counts.tsv`, `features.tsv`, `collapsed.tsv` and `imputations/` from it.
2. Length of a taxon row: the entry of its taxID in `--size-table` (two columns: key, length in bp). Several
   entries with one key are combined by `--taxid-agg` (`mean` default, `median`, `max`, `sum`).
   With `--seqid2taxid` the keys are sequence IDs: the sequences of one assembly are summed (bacterium:
   chromosome + plasmid), and the assemblies of one taxID are then combined by `--taxid-agg` (fungus: mean of two
   genomes). The assembly is the third column of the file or, without one, a `GCF_`/`GCA_` accession inside the
   sequence ID; a sequence with neither counts as a genome of its own (virus). With `--nodes`, a taxon without an
   entry gets the `--taxid-agg` of the entries below it.
3. Length of a panel feature: `total_length` (`features.tsv` of the table, or of `--panel`). A feature of class
   `same` that includes its reference gets the reference length.
4. A taxon row with collapsed panel features (`--panel`): the larger of the reference length and the panel length.
   `--panel` must be the panel generation the table was made from; otherwise the command stops.
5. A length the given files cannot settle (a `same` feature with its reference included but no reference length;
   a taxon row with collapsed features and no `--panel`) is written `NA` with `length_source`
   `unassessed_undecomposable`. Its RPK is `NA`, and a sample with reads in such a row gets `NA` abundances.
   A row with no length at all stops the command; with `--allow-fallback-median` it gets the median L of the
   rows that have a finite one (`length_source` = `fallback_median`).
6. `L_eff = max(L - l_frag + 1, 1)` with `--fragment-length` (default 250); `--fragment-length 0` gives
   `max(L, 1)`.
7. `RPK = 1000 x c / L_eff`; relative abundance = `(c / L_eff) / sum over rows of (c / L_eff)`, per sample.
8. Outputs, sealed last: `effective_lengths.tsv`, `rpk_matrix.tsv`, `effective_abundance.tsv`, and
   `effective_abundance_uncertainty.tsv` (mean, SD, 2.5 % and 97.5 % quantile over the imputation tables) when
   the table has imputations.

#### Where in the code

- `src/unclassified_meta/effective_abundance.py`: `run_effective_abundance`, `_load_reference_sizes`,
  `_parse_seqid2taxid`, `_aggregate_lengths`, `_load_panel_features`, `_verify_panel_matches_table`, `_compute_effective_lengths`,
  `_compute_rpk_and_abundance`, `_build_uncertainty_table`, `add_arguments`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (every sealed input is read once and checked against its
  recorded sha256)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

#### Limits

- The example lengths end in 249 so that L_eff is a round number; they are not real genomes.
- A row shorter than the fragment gets L_eff = 1, so its RPK is 1000 x its reads; such rows can dominate the
  shares. The slide states the rule but does not show such a row.
- The rule for a taxon row with collapsed panel features is shortened on the slide. In the code the panel part is
  the summed length of the collapsed features that are not of class `same` or `reference` when a reference length
  is known; without one it is the largest of that sum, the reference sequence in the panel and the `same` features
  (their reference lengths combined by `--taxid-agg`).
- Without assembly information every sequence of a taxID is treated as a separate genome and the default `mean`
  averages them; a chromosome and its plasmid are summed only when they share an assembly.
- Not drawn: a row with `NA` length, the uncertainty table, `--taxid-agg` choices other than the default, `--nodes` roll-up on numbers.
- The toy lengths (4,000,249 / 30,000,249 / 6,249) were checked against `_load_reference_sizes` on the files in
  `input/`. The toy values (L_eff, RPK 1.0 / 0.2 / 50 / 50, shares 0.0099 / 0.0020 / 0.4941 / 0.4941) were checked against
  `_compute_effective_lengths` and `_compute_rpk_and_abundance` of this worktree.

Files: [`figures/alg13_effective_abundance/`](figures/alg13_effective_abundance) (input data, script, PNG, PDF, SVG).

## One organism, one feature: a taxID for each panel feature

![One organism, one feature: a taxID for each panel feature](figures/alg14_panel_taxonomy/alg14_panel_taxonomy.png)

(a) The three commands (or one with `--centrifuger-db`), the taxonomy of the index and the eight target sequences of four panel features with their accepted taxIDs, hit length and resulting taxon. (b) The three rules applied per feature by sequence length, the support of every taxon in feature P2, and the resulting `panel_taxonomy.tsv` rows; a note shows what `--min-cover 0.25` changes. (c) What the merge at rank S does with each feature (`collapsed.tsv` status) and the reads of one sample without and with the link: P1 joins row A (40 + 12 = 52) and the other features keep their rows.

#### Steps

1. `panel-taxonomy --panel PANEL --write-fasta OUT.fa` writes the target sequences (no decoys), each named with
   the panel generation.
2. Classify them with the index and `-k` used for the reads (`centrifuger -x INDEX -k 5 -u OUT.fa`).
3. `panel-taxonomy --panel PANEL --classified FILE --nodes --names -o DIR` builds the table. One command does all
   three: `--centrifuger-db PREFIX` (`-k` default 5, `--hitk-factor` default 40).
4. Per sequence: accepted taxIDs are those with score >= `--min-score` and hit length >= `--min-hitlen` (both
   default 0). `--min-hitlen auto` with `--control-summary` takes both thresholds from the reversed control reads
   (`--auto-target-pct`, `--auto-target-fdr-pct`, default 1.0 each; a given `--min-score` is kept). With `--min-cover` > 0 (default 0) a taxID also needs longest hit length / sequence length >=
   `--min-cover`. One taxID is taken as it is; several give their lowest common ancestor (c2: A and A1 -> A).
5. Per feature: classified fraction = length of the classified sequences / length of all its sequences. Below
   `--min-classified` (default 0.5) the feature gets no taxID: status `insufficient` (P3, 0.38) or
   `unclassified` when nothing was classified (P4).
6. Support of a taxon = length of the classified sequences at or below it / classified length. The feature gets
   the deepest taxon with support >= `--min-support` (default 0.8; must be above 0.5). P1: A (1.00). P2: A 0.60
   and B 0.40 fail, genus G 1.00 holds.
7. `taxa-table --merge-panel --panel-taxonomy` (needs `--per-read`, `--nodes`, `--names` and a panel counted on
   the unclassified reads): a taxID at or below `--rank` -> `collapsed`, the feature's reads are added to the
   taxon's row; above the rank -> `above_rank`; none -> `no_taxid`; in a dropped lineage -> `dropped_lineage`;
   unknown -> `not_in_taxonomy`. Only `collapsed` features leave their own row.

#### Where in the code

- `src/unclassified_meta/panel_taxonomy.py`: `write_fasta`, `build` (per-sequence taxon, `--min-cover`),
  `consensus` (the three rules), `classify_and_build` (one-command mode)
- `src/unclassified_meta/taxa.py`: `read_panel_taxonomy`, `collapse_plan`, `apply_collapse`, `merge_with_panel`
- `src/unclassified_meta/extract.py`: `centrifuge_read_hits` (`longest_hit=True`)
- `src/unclassified_meta/cli.py`: `panel-taxonomy` options; `src/unclassified_meta/control.py`:
  `resolve_cli_thresholds` (`--min-hitlen auto`)
- README: "One organism, one feature: `panel-taxonomy`"

#### Limits

- Support is measured in sequence length (bp of the feature's contigs and references), not in reads or fragments.
- How `--min-hitlen auto` chooses its thresholds from `--control-summary` is not drawn here.
- With `--min-cover` > 0, classifier output without score and hit-length columns leaves every sequence
  unclassified (no hit length to compare).
- Not drawn: the output columns `name`, `rank`, `mean_hit_cover`, `n_sequences`, `n_classified`; the checks that
  bind the classifier output to the panel generation and to the taxonomy files; statuses `dropped_lineage` and
  `not_in_taxonomy` at the merge.
- The read counts of panel (c) are invented for the example. The consensus results were checked against
  `panel_taxonomy.consensus` and `Taxonomy.lca` of this worktree.

Files: [`figures/alg14_panel_taxonomy/`](figures/alg14_panel_taxonomy) (input data, script, PNG, PDF, SVG).
