# A learned evidence layer for contigs without a database hit

**Caption.** Proposed design; only panel a runs today. (a) The implemented census: a contig counts as "no hit"
when its category is `unclassified` and its best hit is empty. In the toy run 3 of 8 contigs have no hit and carry
180 of the 4,000 unclassified reads used (4.5%), which passes the gate. (b) The proposed layer: public models
trained on sequence would label no-hit contigs and open reading frames and write the result to a separate column
of `hit_evidence.tsv`. (c) The constraints the proposal fixes, and the planned comparison of alignment only against
alignment plus the learned layer on taxa held out of the reference.

## Steps

1. `python benchmarks/domain_repro/unhit_and_merge_audit.py unhit-census --run LABEL=RUN_DIR -o OUT` reads the
   sealed `contigs/contigs.fa`, `tables/contig_category.tsv`, `tables/contig_counts.tsv` and
   `tables/input_summary.tsv` of each run (panel a, file sheets).
2. A contig is "no hit" when `category == unclassified` and `best_hit` is empty (panel a, table rows c5, c6, c8).
3. The census sums the reads mapped back to these contigs and divides by `reads_used` of `input_summary.tsv`
   (the reads that were actually assembled; `unclassified_reads` when that column is absent). It also counts
   six-frame open reading frames of at least `--min-orf-aa` (default 60) amino acids (`--orf-mode stop_to_stop`).
4. Gate (panel a, box): `proceed_to_ml_evidence_eval` when the share is at least `--min-unhit-read-pct`
   (default 2.0) or the number of no-hit contigs is at least `--min-unhit-contigs` (default 25); otherwise
   `stop_small_unhit_pool`. Outputs: `unhit_contig_census.tsv`, `unhit_contigs_detail.tsv`, sealed.
5. Proposed (panel b): run candidate public models on the no-hit contigs and open reading frames only, and add
   their label as a separate column of `hit_evidence.tsv`; record model name, version and weight hash in
   `provenance.json`.
6. Proposed (panel c): keep counts, EM values and existing calls identical with the option on or off, and compare
   recovery and false assignments per held-out level with and without the layer.

## Where in the code

- `benchmarks/domain_repro/unhit_and_merge_audit.py`: `run_unhit_census`, `count_6frame_orfs`, `build_parser`
  (options and defaults).
- `tests/test_unhit_and_merge_audit.py` (gate values).
- No code exists for the learned layer. `hit_evidence.tsv` is written by `src/unclassified_meta/taxa.py`.

## Limits

- The learned layer, its option name and its output column are not implemented; panel b and c follow the open
  issue "learned classification for contigs/ORFs with no hit". The tool types named are candidates only.
- The labels in the panel c table are illustrative values typed into `input/contigs.tsv`, not model output.
- The toy has too few contigs to pass the contig-count threshold; it passes on the read share alone.
- Open reading frames are mentioned but not counted in the toy (no sequences in `input/`).
- The census script was read, not run, for this slide; the gate arithmetic is re-implemented in the slide script.
