# Effective abundance: read counts divided by the length that can give a read

**Caption.** (a) Where the length L of each row comes from in the example: three taxon rows from `--size-table`
with `--seqid2taxid` (sequences summed per assembly, assemblies of a taxID averaged) and one panel feature from the panel's `features.tsv`;
the notes list the other sources. (b) The three formulas and the worked table: effective length, reads per
1,000 bp (RPK) and the share of genome copies, for four rows of one sample. (c) Bar plot of the share of reads and
the share of copies of each row, and the three files the command writes. The count table itself is only read.

## Steps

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

## Where in the code

- `src/unclassified_meta/effective_abundance.py`: `run_effective_abundance`, `_load_reference_sizes`,
  `_parse_seqid2taxid`, `_aggregate_lengths`, `_load_panel_features`, `_verify_panel_matches_table`, `_compute_effective_lengths`,
  `_compute_rpk_and_abundance`, `_build_uncertainty_table`, `add_arguments`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (every sealed input is read once and checked against its
  recorded sha256)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

## Limits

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
