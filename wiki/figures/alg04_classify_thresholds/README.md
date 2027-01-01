# Classify each read, then keep only assignments above two thresholds

![slide](alg04_classify_thresholds.png)

**Caption.** Stage 2 of the pipeline. (a) `classify-reads` runs Centrifuger on each sample and keeps its per-read
output, one line per assignment. Ten toy lines of eight reads show the rule: a line is accepted when it names a
sequence and a taxon and its score and hit length reach `--min-score` and `--min-hitlen`; a read is classified,
low score or unclassified. (b) Reversed control reads match no genome, so the share of them still classified at
a threshold is the chance-hit rate. The plot shows this rate and the false-discovery bound derived from it for
200 toy control and 200 toy real reads, and the cell that `--min-hitlen auto` takes. (c) `classify-audit`
reports which share of reads passes the chosen thresholds and how much of it lies beyond chance.

## Steps

1. **Classify (panel a, box).** `classify-reads --centrifuger-db PREFIX` runs
   `centrifuger -x PREFIX -k 5 --hitk-factor 40 -t 8 -1 R1 -2 R2` (single-end: `-u R1`) per sample and writes
   `reports/<sample>.cfr.tsv`. Options: `-k/--max-assignments` (default 5), `--hitk-factor` (40), `-t` (8).
2. **One line per assignment (panel a, table).** The eight columns are `readID seqID taxID score 2ndBestScore
   hitLength queryLength numMatches`. A read with several assignments has several consecutive lines (r2, r6).
3. **Accept or reject each line.** A line is accepted when `seqID` is not `unclassified`, `taxID` is not 0,
   `score >= --min-score` (default 0) and `hitLength >= --min-hitlen` (default 25 in `classify-reads`). r4 has
   hit length 28 and is accepted; r5 (22) and r6 (20) are not.
4. **One status per read.** Classified: at least one accepted line. Low score: assignments, but none accepted.
   Unclassified: no assignment. Classified reads are counted per taxon (`taxa-table --per-read`); low-score
   and unclassified reads are the ones `run` extracts and assembles, so every read is on exactly one side.
5. **Summary.** `classify_summary.tsv` holds `total_reads`, `classified_reads`, `low_score_reads`,
   `no_hit_reads` and `unclassified_reads` (= low score + no hit): 8, 4, 2, 2, 4 in the example.
6. **Control reads (panel b, boxes).** `control-reads` writes reversed, not reverse-complemented, copies of
   sampled reads (`--n-reads 100000`, `--seed 11`, read IDs prefixed `CTRL_`). The user classifies them with the
   same index and options. `control-summary` counts, for every cell of `--min-score-grid` x `--min-hitlen-grid`
   (`--min-hitlen-grid auto` = 0, 18, 20, 22, 24, 25-30, 32, 35, 40), the control reads that keep at least one
   assignment: the chance-hit rate C. When real reads are given too (same file, `--real-per-read` or
   `--real-reports`) it adds R, the share of real reads classified, the share beyond chance
   (R - C) / (100 - C) and the bound FDR upper = 100 x C / R.
7. **Pick the cell (panel b, plot and text).** `--min-hitlen auto --control-summary DIR_OR_TSV` reads the sealed
   `control_summary.tsv`. With real reads in it, a cell qualifies when C <= `--auto-target-pct` (1.0), R > 0 and
   FDR upper <= `--auto-target-fdr-pct` (1.0); among those the cell with the largest share of real reads beyond
   chance wins, ties going to the lower C, then the lower score, then the shorter hit length. Without real
   reads the least strict cell with C <= target wins (lowest score, then shortest hit length). A given
   `--min-score N` restricts the choice to cells of that score. Toy data: at hit length 25, C is 1.0 % but FDR
   upper is 1.33 %; at 27, C is 0.5 % and FDR upper 0.68 %, so `auto` gives 27 (control reads alone would give
   25). `control-summary` marks the same cell as `recommended`, with its own `--target-pct` / `--target-fdr-pct`.
   The choice is made on exact fractions recomputed from the counts in the table. A table that carries
   exact-fraction columns and whose stored rounded values differ from the recomputation by more than 1e-3 is
   refused; `control-summary` must be rerun.
8. **Where `auto` is accepted.** `run`, `extract`, `taxa-table --per-read`, `panel-taxonomy`, `classify-audit`
   and `full-pipeline`. `classify-reads` takes a number only (default 25); `full-pipeline` rewrites
   `classify_summary.tsv` at the calibrated values.
9. **Audit (panel c).** `classify-audit --reports reports.tsv --min-hitlen auto --control-summary DIR` writes
   `classification_audit_by_sample.tsv`. `classified_reads` and `beyond_chance_classified_pct` =
   (classified % - chance %) / (100 - chance %) are the numbers to cite; `unfiltered_any_hit_reads` also
   counts the reads below the thresholds and is not to be cited. Example: threshold 27, 4 of 8 reads
   classified, chance 0.5 %, beyond chance 49.7 %.

## Where in the code

- `src/unclassified_meta/classify_reads.py`: `classify_reads` (Centrifuger command, `classify_summary.tsv`)
- `src/unclassified_meta/extract.py`: `_iter_centrifuge`, `centrifuge_reads` (the line and read rule),
  `parse_centrifuge`, `parse_kraken2`, `parse_classifier`
- `src/unclassified_meta/control.py`: `reverse_fastq`, `make_controls`, `_read_hits`, `_Grid`, `_file_grids`, `summarise`,
  `parse_min_hitlen_arg`, `resolve_auto_thresholds`, `resolve_cli_thresholds`, `HITLEN_AUTO_GRID`
- `src/unclassified_meta/classify_audit.py`: `_audit_one_sample`, `_attach_control_columns`
- `src/unclassified_meta/cli.py`: `_threshold_args`, defaults of `classify-reads`, `control-reads`, `control-summary`
- `tests/test_auto_min_hitlen.py`
- Reference.md section 11

## Input and reproduction

All numbers are toy data in `input/`: `per_read.tsv` (8 reads, 10 lines), `control_per_read.tsv` (200 control
reads; best hit lengths 16-31 for 80 of them, no assignment for 120), `real_per_read.tsv` (200 real reads for
the calibration; 180 with an assignment) and `options.tsv` (the option values drawn). Scores in the toy files
are (hitLength - 15)^2; this only makes them look plausible and is not taken from the pipeline code. Run
`~/miniconda3/bin/python alg04_classify_thresholds.py`.

The script does not import the package. The toy results were checked against this worktree's code (native
helpers not built, so the Python code ran): `extract.parse_centrifuge(per_read.tsv, 0, 25)` gives 8 reads, 4 classified, 2 low score;
`control.summarise` on the control and real files with `HITLEN_AUTO_GRID` gives the same C, R and FDR upper per
cell and recommends hit length 27; `control.resolve_auto_thresholds` returns 27 (25 for a summary without real
reads); `classify_audit.run_classify_audit(min_hitlen="auto")` gives 4 classified, chance 0.5 %, beyond chance
49.7487 %.

## Limits

- The plot shows hit lengths 18-30 at score 0. The cells 0, 32, 35 and 40 of the grid are left out (C is 40 %
  at 0 and 0 % from 32 on, which a log axis cannot show). By default `control-summary` scans the score only
  (`--min-score-grid 0,16,...,300`, `--min-hitlen-grid 0`); a hit-length grid must be asked for.
- `--min-hitlen` defaults to 25 in `classify-reads`, `classify-audit` and `full-pipeline`, and to 0 in `run`,
  `extract`, `taxa-table --per-read` and `panel-taxonomy`; give the same values to every step of one analysis.
- Not drawn: the second estimate `empirical_fdr_pct` (FDR upper scaled by the share of unclassified real
  reads), the read-weighted chance-hit rate when several control and real files pair one to one by sample name
  (files that do not pair use the pooled rate), the seeded subsample of real reads
  (`--max-real-reads-per-file N`, `--seed 11`), reading the files in parallel (`-t`), per-cohort
  control summaries in `classify-audit`.
- Kraken2 output has no score or hit length: `C` is classified, `U` unclassified, and the thresholds are
  refused. The Kraken2 control summary has one cell.
- Not drawn: the hit-length bins and fallback taxIDs of `classify-audit`, its filtered `centrifuger-quant`
  reports, the native helper `um-fragments` (per-read parsing and `control-grid` counting), and the sealing of
  each output folder.
