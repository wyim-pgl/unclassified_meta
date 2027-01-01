# One count table from per-read classifier lines and panel features

**Caption.** (a) The taxonomy of the index (family F, genus G, species A and B, strain A1) and the nine reads of
one sample, with the accepted taxa of each read and its outcome under `--assign lca` and `--assign em`.
(b) The count table at rank S and the ledger under both rules: LCA sends the two reads that fit A and B to the
genus, above the rank; EM shares them 0.75 : 0.25. (c) `--merge-panel` with `--panel-taxonomy`: the three reads
the classifier left were counted on the panel; feature P1 (taxID A1) is added to row A, P2 keeps its own row, the
unmapped read is `panel_rest`, and the reconciliation adds up to nine reads.

## Steps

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

## Where in the code

- `src/unclassified_meta/extract.py`: `centrifuge_reads`, `centrifuge_read_hits` (what a read and an accepted line are)
- `src/unclassified_meta/taxa.py`: `build_table_from_per_read` (LCA, EM classes, ledger), `Taxonomy.lca`,
  `collapse_plan`, `apply_collapse`, `merge_with_panel`, `check_merge_mode`, `LEDGER_COLS`
- `src/unclassified_meta/em.py`: `expected_counts`
- `src/unclassified_meta/cli.py`: `taxa-table` options
- README: "Adding the classifier's taxa: `taxa-table`", "Reads that fit several taxa: EM and multiple imputation"

## Limits

- The toy EM is a plain EM loop in the script. The pipeline solves laminar groups in closed form and other groups
  by SQUAREM with a certified stop; both give the maximum-likelihood counts. The toy counts (A 4.5, B 1.5) were
  checked against `em.expected_counts` of this worktree.
- Not drawn: `--drop-lineage`, taxa above the rank and taxIDs missing from the taxonomy as EM candidates;
  `--imputations`; Kraken-style reports as input; a panel counted on all reads (`--panel-lineage`, no
  reconciliation); `--merge-mode joint-em` (slide alg12); the statuses `above_rank`, `dropped_lineage` and
  `not_in_taxonomy` of `collapsed.tsv`.
- The panel side of the example uses the default `panel-quant --ambiguous ledger` (whole reads).
- Feature IDs are shown as A, B; the real IDs are `namespace|taxID|rank`.
