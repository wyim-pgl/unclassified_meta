[Algorithms](Algorithms.md) / Stages 2 and 3: classification, thresholds, assembly

How a read becomes classified or unclassified, how the thresholds are checked, and what happens to the unclassified reads.

* [Classify each read, then keep only assignments above two thresholds](#classify-each-read-then-keep-only-assignments-above-two-thresholds)
* [Assemble the unclassified reads, then give each contig one category](#assemble-the-unclassified-reads-then-give-each-contig-one-category)
* [How much of a contig is covered, and how reads are counted on contigs](#how-much-of-a-contig-is-covered-and-how-reads-are-counted-on-contigs)

## Classify each read, then keep only assignments above two thresholds

![Classify each read, then keep only assignments above two thresholds](figures/alg04_classify_thresholds/alg04_classify_thresholds.png)

Stage 2 of the pipeline. (a) `classify-reads` runs Centrifuger on each sample and keeps its per-read output, one line per assignment. Ten toy lines of eight reads show the rule: a line is accepted when it names a sequence and a taxon and its score and hit length reach `--min-score` and `--min-hitlen`; a read is classified, low score or unclassified. (b) Reversed control reads match no genome, so the share of them still classified at a threshold is the chance-hit rate. The plot shows this rate and the false-discovery bound derived from it for 200 toy control and 200 toy real reads, and the cell that `--min-hitlen auto` takes. (c) `classify-audit` reports which share of reads passes the chosen thresholds and how much of it lies beyond chance.

#### Steps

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

#### Where in the code

- `src/unclassified_meta/classify_reads.py`: `classify_reads` (Centrifuger command, `classify_summary.tsv`)
- `src/unclassified_meta/extract.py`: `_iter_centrifuge`, `centrifuge_reads` (the line and read rule),
  `parse_centrifuge`, `parse_kraken2`, `parse_classifier`
- `src/unclassified_meta/control.py`: `reverse_fastq`, `make_controls`, `_read_hits`, `_Grid`, `_file_grids`, `summarise`,
  `parse_min_hitlen_arg`, `resolve_auto_thresholds`, `resolve_cli_thresholds`, `HITLEN_AUTO_GRID`
- `src/unclassified_meta/classify_audit.py`: `_audit_one_sample`, `_attach_control_columns`
- `src/unclassified_meta/cli.py`: `_threshold_args`, defaults of `classify-reads`, `control-reads`, `control-summary`
- `tests/test_auto_min_hitlen.py`
- Reference.md section 11

#### Input and reproduction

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

#### Limits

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

Files: [`figures/alg04_classify_thresholds/`](figures/alg04_classify_thresholds) (input data, script, PNG, PDF, SVG).

## Assemble the unclassified reads, then give each contig one category

![Assemble the unclassified reads, then give each contig one category](figures/alg05_assemble_classify_contigs/alg05_assemble_classify_contigs.png)

Stage 3 of the pipeline (`run`). (a) The reads without an accepted classifier assignment are extracted per sample, subsampled, pooled over all samples and assembled once; contigs of at least 300 bp are kept and renamed. (b) Every contig then goes through the evidence layers from left to right. The column heads give the program and the default rule of each layer. Seven toy contigs show the outcomes: a boxed value is the hit that passes its layer and fixes the category, a value without a box is a hit that fails the rule, and an empty cell means the contig was not tested because an earlier layer had already taken it.

#### Steps

1. **Extract.** Reads with status low score or unclassified (slide 4; `--min-score`, `--min-hitlen`) are written
   to `unclassified_reads/` for every sample, all of them. The FASTQ must hold exactly the reads the classifier
   saw: the number of records and a checksum of the read IDs are compared, and every read to extract must be found.
2. **Subsample.** `seqtk sample -s 11` takes `--subsample` reads or pairs per sample (default 1,000,000;
   `all` keeps every read), `--seed 11`. The same subsample is used for assembly and for the read-back.
3. **Pool.** The subsamples of all samples are concatenated: one assembly per run (paired and single-end reads
   in separate pool files).
4. **Assemble.** `--assembler auto` (default) takes rnaSPAdes for `--mode rna` (the default mode) and PenguiN
   (`penguin guided_nuclassemble`) for `--mode dna`; a DNA pool of more than 50 million read pairs
   (`--large-pool-reads`) goes to MEGAHIT. Other choices: `megahit`, `metaspades`, `rnaviralspades`,
   `rnaspades+rnaviralspades`.
5. **Filter and rename.** Contigs shorter than `--min-contig-len` (300) are dropped; the rest are sorted by
   length and named `contig_000001`, ... in `contigs/contigs.fa`.
6. **Classify in fixed order (panel b).** Order: rRNA, organelle, host, virus, Centrifuger, Kraken2, fungal/protist
   organelle, ITS, eukaryote markers, protein (`priority` in the config). A layer without a reference is skipped
   (layers 2 and 6 to 9 in the example).
   After each layer the assigned contigs are removed from the query.
   - rRNA: BLASTN; alignments with identity >= 85 % and E <= 1e-20; their merged cover of the
     contig >= 0.5. contig_000002 has an rRNA-like stretch (cover 0.21) and goes on.
   - organelle (optional): the same with E <= 1e-10.
   - host: `minimap2 -x asm20`, each host genome in the given order; merged cover >= 0.5 (slide 6).
   - virus: BLASTN to viral genomes, alignment >= 100 bp and E <= 1e-10 (contig_000001). Contigs without such a
     hit go to DIAMOND blastx against viral proteins (E <= 1e-10); the hit is kept only when its bit score is
     higher than the contig's best plant-protein bit score (contig_000006: 212 against 96, kept;
     contig_000005: 88 against 240, dropped).
   - Centrifuger (optional): `-k 5`, hit length >= 60, score >= 0; the taxon's lineage gives the category
     (contig_000004: bacteria; contig_000005 fails with hit length 41).
   - Kraken2 (optional): low-complexity stretches are masked first (`sdust` or `dustmasker`), then
     `--minimum-hit-groups 3`; category from the lineage.
   - fungal/protist organelle, ITS, eukaryote markers (optional; not in the example): BLASTN to FASTA files
     whose headers carry `OX=<taxid>`. Hits within 95 % of the best bit score vote, and the lowest common
     ancestor of their taxIDs gives the category (`fungi`, `protozoa`, ...). With ITS or markers,
     `marker_cross_check.tsv` compares each contig's category with what the markers say.
   - protein: DIAMOND blastx `--sensitive`, E <= 1e-10 (contig_000005); `--extra-protein` adds sets that
     compete, and `--protein-ox-taxonomy` names the organism by the same 95 % lowest common ancestor.
   - BLASTN uses `-task dc-megablast`, or `megablast` for a reference of 2 GB or more, contigs of 150 MB or more,
     or a large product of the two sizes (`--blast-task auto`; viroids always use `blastn`).
   - No layer passed: `unclassified` (contig_000007).
7. **Output.** `tables/contig_category.tsv` with `category`, `layer`, `method`, `best_hit`, `identity`,
   `cover` and `reliability_note` (`short<1kb`, `protein_only`, `circular_overlap`).

#### Where in the code

- `src/unclassified_meta/pipeline.py`: `run`, `extract_all`, `extract_sample`, `subsample`
- `src/unclassified_meta/extract.py`: `filter_fastq`, `filter_fastq_pair`, `_check_counts`
- `src/unclassified_meta/assemble.py`: `choose_assembler`, `assemble`, `_run_penguin`, `_run_spades`,
  `filter_and_rename`
- `src/unclassified_meta/classify.py`: `Classifier.run`, `Classifier.layer`, `Classifier._centrifuger`,
  `Classifier._drop_cellular_homologs`, `parse_blast`, `parse_paf_cover`, `kraken_category`
- `src/unclassified_meta/config.py`: `DEFAULTS` (`priority`, `thresholds`, `subsample`, `min_contig_len`), `LAYERS`
- Reference.md sections 1 and 8

#### Input and reproduction

Toy data in `input/`: `contigs.tsv` (seven contigs), `hits.tsv` (their raw hits per layer), `thresholds.tsv`
(the defaults of `config.DEFAULTS` that are drawn), `layers.tsv` and `steps.tsv` (order and wording). The
script applies the layer rules to `hits.tsv` itself. Run
`~/miniconda3/bin/python alg05_assemble_classify_contigs.py`.

The script does not import the package, and the toy result was not run through the package: the layers call
BLAST, DIAMOND, minimap2 and Centrifuger on real sequences. The rules were copied by reading the functions above.

#### Limits

- Layers 7 to 9 share one column. Their defaults: alignment >= 150 bp, E <= 1e-10, identity >= 80 % (markers
  70 %), and cover >= 0.4 for organelles.
- Seven contigs are shown, not six, so that every outcome including `unclassified` appears once.
- The category of the protein layer is `protein` (Swiss-Prot Viridiplantae, plus the host proteome when given);
  with `--protein-ox-taxonomy` the UniProt `OX=` taxon decides the category instead. Not drawn.
- Not drawn in the virus layer: the extra virus FASTA (`--extra-virus-fasta`), the viroid FASTA (`--viroid`,
  BLASTN `-task blastn`, alignment >= 80 bp), TBLASTX (`--tblastx`). The comparison with plant proteins runs
  only when a protein reference is configured and only for hits found by DIAMOND alone.
- Centrifuger layer: with several best-scoring taxa the lowest common ancestor is used. Not drawn.
- Not drawn: the memory estimate before assembly, MEGAHIT options, the circular-overlap check, the caching of
  steps and the sealing of outputs.

Files: [`figures/alg05_assemble_classify_contigs/`](figures/alg05_assemble_classify_contigs) (input data, script, PNG, PDF, SVG).

## How much of a contig is covered, and how reads are counted on contigs

![How much of a contig is covered, and how reads are counted on contigs](figures/alg06_readback_paf_cover/alg06_readback_paf_cover.png)

Two small calculations of Stage 3 (`run`). (a) Host layer: minimap2 writes one PAF line per alignment of a contig. The table and the interval drawing show four toy lines of one 2,400 bp contig; the overlapping intervals are merged (blue), the merged length over the contig length is the cover, and the line with the most matches gives the best hit and the identity. (b) Read-back: Bowtie 2 aligns each sample's reads to the contigs. The table lists the SAM records of five toy read pairs and the contig each pair is counted for; the bars are the resulting fragments per category.

#### Steps

1. **Align contigs to the host (panel a).** `minimap2 -x asm20 --secondary=no -c <host.fa> <contigs>`; one PAF
   file per host genome. Columns used: 1 query, 2 query length, 3 start (0-based), 4 end, 6 target,
   10 matches, 11 alignment block length.
2. **Intervals.** Each line becomes the 1-based interval start+1 .. end on the contig (table, column
   "interval").
3. **Merge.** Intervals are sorted; an interval that overlaps or touches the current block extends it,
   otherwise a new block starts. Lines 1 and 2 merge to 1-1,300 (1,300 bp), lines 3 and 4 to 1,589-2,400
   (812 bp). All lines of the contig are merged, whatever their target sequence.
4. **Cover.** (1,300 + 812) / 2,400 = 0.88.
5. **Best hit and identity.** The line with the most matches (line 1, chr3, 860 matches) gives the hit;
   identity = 100 x matches / block = 100 x 860 / 905 = 95.03 %. Identity is reported, not thresholded.
6. **Decision.** Cover >= 0.5 (`thresholds.host.min_cover`): category `host:<name>`.
7. **Read-back (panel b).** `bowtie2 --very-fast --no-hd -x contigs -1 R1 -2 R2` (`readback_preset`), the
   subsampled reads of each sample against all contigs. The SAM stream is grouped by read name; one read pair
   (or one single-end read) is one fragment.
8. **One contig per fragment.** Records that are unmapped (0x4), secondary (0x100) or supplementary (0x800),
   or have RNAME `*`, are skipped. The fragment goes to the contig of mate 1, or of mate 2 when mate 1 is not
   aligned (p3). A pair on two contigs counts once, for mate 1's contig (p2). A pair with no alignment is not
   counted (p4).
9. **Per category.** Counts are summed by the category of each contig; `not_assembled` = reads used - aligned
   fragments = 5 - 4 = 1. The number of fragments seen must equal the number of reads Bowtie 2 reports; a
   Bowtie 2 log without that read-count summary stops the step.

#### Where in the code

- `src/unclassified_meta/classify.py`: `merged_cover`, `parse_paf_cover`, `parse_paf_cover_python`,
  `Classifier.layer` (branch `host`)
- `src/unclassified_meta/fragments.py`: `sam_fragments`, `primary_target`, `count_primary`, `run_bowtie2`
- `src/unclassified_meta/readback.py`: `build_index`, `count_sample`, `read_counts`, `category_counts`
- `src/unclassified_meta/pipeline.py`: `run` (read-back block)

#### Input and reproduction

Toy data in `input/`: `host_cactus.paf` (four PAF lines), `readback.sam` (ten SAM records without header),
`contig_category.tsv` and `options.tsv`. Run `~/miniconda3/bin/python alg06_readback_paf_cover.py`.

The script does not import the package. The toy results were checked against this worktree's code (native
helpers not built, so the Python code ran): `classify.parse_paf_cover_python` gives cover 0.88, hit chr3, identity 95.03;
`fragments.count_primary` gives 2 and 2 fragments from 5; `readback.category_counts` gives virus 2,
host:cactus 2, not_assembled 1.

#### Limits

- Cover counts aligned stretches on any target of that host genome, and identity comes from one line only; a
  contig can pass with several moderate alignments to different chromosomes.
- `merged_cover` is also used for the BLASTN layers (rRNA, organelle) on the alignments that pass identity and
  E-value; that use is on slide 5.
- The read-back keeps one alignment per mate (no `-k`): a read that fits several contigs is counted for the one
  Bowtie 2 reports. The competitive counting with equivalence classes and EM belongs to `panel-quant`
  (`count_classes`, `count_features`) and is not on this slide.
- Not drawn: the optional native helpers `um-paf` and `um-fragments`, which return the same numbers.

Files: [`figures/alg06_readback_paf_cover/`](figures/alg06_readback_paf_cover) (input data, script, PNG, PDF, SVG).
