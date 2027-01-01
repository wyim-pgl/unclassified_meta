# Grouping the contigs of one unknown organism into a bin

**Caption.** `contig-bin` on six toy contigs. (a) Inputs: length, GC, reference hit and read counts in six
samples; the plot shows coverage as log(1 + reads per kb). (b) Evidence for pairs of contigs: GC difference,
tetranucleotide (TNF) cosine similarity, Pearson and cosine similarity of coverage, and paired-end mate bridges,
with the linking rule and the complete-linkage merge steps. (c) Result: c1, c2 and c3 form `bin_0001`; c4 and c5
fit but c5 has a reference hit, so the pair is only listed in `split_diagnosis.tsv`; c6 follows c1 across
samples but differs in GC and stays alone. No model is trained: every threshold is a fixed option.

## Steps

1. `unclassified-meta contig-bin --run RUN -o OUT [--bam FILE]` reads the sealed `contigs/contigs.fa`,
   `tables/contig_category.tsv` and `tables/contig_counts.tsv`. It has no metadata or group argument (panel a).
2. A contig can be binned when it is at least `--min-bin-contig-len` (500) bp long and has no reference hit
   (`--include-protein-like` also admits DIAMOND blastx contigs).
3. Per contig: GC fraction and the 136 reverse-complement-merged 4-mer frequencies (pseudocount 1, unit length).
   Per pair: TNF cosine similarity, Pearson r and cosine of log(1 + reads per kb) across samples, and the number
   of read pairs that bridge the ends of two contigs (`--min-mapq` 10, `--max-end-dist` 1000) (panel b, table).
4. A pair is linked when the GC difference is at most `--max-gc-diff` (0.05) and either mates are at least
   `--min-mate-links` (3) with TNF at least `--min-tnf-sim-mate` (0.85), or r is at least `--min-cov-corr` (0.90),
   cosine at least `--min-cov-cosine` (0.92) and TNF at least `--min-tnf-sim` (0.92). Coverage counts only with at
   least `--min-samples-coabundance` (6) samples and `--min-total-reads` (20) reads in two or more samples.
5. Inside each connected group, clusters merge by complete linkage, best mean pair score first; every pair across
   two clusters must pass the GC, coverage and TNF floor checks, and the mean TNF must reach the threshold
   (panel b, numbered merges). Contigs with different nucleotide reference hits never merge. The code keeps running
   totals per pair of neighboring clusters and a heap of candidate merges, so a merge does not rescan all pairs;
   the result is the same.
6. Outputs (panel c): `contig_bins.tsv`, `bin_summary.tsv`, `split_diagnosis.tsv`, sealed with `MANIFEST.json`.
   `split_diagnosis.tsv` lists pairs that pass step 4 but sit in two default panel rows
   (`anchored_vs_unmatched`, `multi_reference_hit`) and pairs in one row with incompatible composition
   (`lumped_incompatible`).
7. `panel-build --contig-bins OUT` (off by default) turns the members of a bin into one feature
   `denovo|bin_0001|unmatched`; without it each such contig is its own row.

## Where in the code

- `src/unclassified_meta/contig_bins.py`: `_composition_features`, `_PairMetrics`, `_candidate_evidence_pairs`, `_pair_edge_evidence`,
  `_complete_linkage_bins`, `_extract_mate_bridges`, `_diagnose_splits`, `add_arguments`, `run_contig_bin`,
  `read_contig_bins`.
- `src/unclassified_meta/panel.py`: `define_features` (`contig_bins` argument), `run` (`--contig-bins`).
- `src/unclassified_meta/cli.py`: `contig-bin`, `panel-build --contig-bins`.

## Limits

- TNF similarities and mate-bridge counts are toy values given in `input/pairs.tsv`; the slide does not compute
  them from sequences or alignments. Coverage statistics, links, merges and the split pair are computed by the
  script from `input/`.
- The toy bins and the split row were checked against `contig_bins._PairMetrics`,
  `_complete_linkage_bins` and `_diagnose_splits` of this worktree (same bin c1, c2, c3; same
  `anchored_vs_unmatched` pair c4, c5).
- The pair score (0.5 TNF + 0.5 r, plus 0.05 per mate bridge up to 20) is shown only as a number.
- The earlier proposal named learned binners (VAMB, SemiBin2 type); the implemented command uses no learned model.
- `lumped_incompatible` and `multi_reference_hit` rows are not in the example.
