# One organism, one feature: a taxID for each panel feature

**Caption.** (a) The three commands (or one with `--centrifuger-db`), the taxonomy of the index and the eight
target sequences of four panel features with their accepted taxIDs, hit length and resulting taxon. (b) The
three rules applied per feature by sequence length, the support of every taxon in feature P2, and the resulting
`panel_taxonomy.tsv` rows; a note shows what `--min-cover 0.25` changes. (c) What the merge at rank S does with
each feature (`collapsed.tsv` status) and the reads of one sample without and with the link: P1 joins row A
(40 + 12 = 52) and the other features keep their rows.

## Steps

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

## Where in the code

- `src/unclassified_meta/panel_taxonomy.py`: `write_fasta`, `build` (per-sequence taxon, `--min-cover`),
  `consensus` (the three rules), `classify_and_build` (one-command mode)
- `src/unclassified_meta/taxa.py`: `read_panel_taxonomy`, `collapse_plan`, `apply_collapse`, `merge_with_panel`
- `src/unclassified_meta/extract.py`: `centrifuge_read_hits` (`longest_hit=True`)
- `src/unclassified_meta/cli.py`: `panel-taxonomy` options; `src/unclassified_meta/control.py`:
  `resolve_cli_thresholds` (`--min-hitlen auto`)
- README: "One organism, one feature: `panel-taxonomy`"

## Limits

- Support is measured in sequence length (bp of the feature's contigs and references), not in reads or fragments.
- How `--min-hitlen auto` chooses its thresholds from `--control-summary` is not drawn here.
- With `--min-cover` > 0, classifier output without score and hit-length columns leaves every sequence
  unclassified (no hit length to compare).
- Not drawn: the output columns `name`, `rank`, `mean_hit_cover`, `n_sequences`, `n_classified`; the checks that
  bind the classifier output to the panel generation and to the taxonomy files; statuses `dropped_lineage` and
  `not_in_taxonomy` at the merge.
- The read counts of panel (c) are invented for the example. The consensus results were checked against
  `panel_taxonomy.consensus` and `Taxonomy.lca` of this worktree.
