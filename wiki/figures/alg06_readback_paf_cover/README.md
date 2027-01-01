# How much of a contig is covered, and how reads are counted on contigs

![slide](alg06_readback_paf_cover.png)

**Caption.** Two small calculations of Stage 3 (`run`). (a) Host layer: minimap2 writes one PAF line per
alignment of a contig. The table and the interval drawing show four toy lines of one 2,400 bp contig; the
overlapping intervals are merged (blue), the merged length over the contig length is the cover, and the line
with the most matches gives the best hit and the identity. (b) Read-back: Bowtie 2 aligns each sample's reads to
the contigs. The table lists the SAM records of five toy read pairs and the contig each pair is counted for;
the bars are the resulting fragments per category.

## Steps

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

## Where in the code

- `src/unclassified_meta/classify.py`: `merged_cover`, `parse_paf_cover`, `parse_paf_cover_python`,
  `Classifier.layer` (branch `host`)
- `src/unclassified_meta/fragments.py`: `sam_fragments`, `primary_target`, `count_primary`, `run_bowtie2`
- `src/unclassified_meta/readback.py`: `build_index`, `count_sample`, `read_counts`, `category_counts`
- `src/unclassified_meta/pipeline.py`: `run` (read-back block)

## Input and reproduction

Toy data in `input/`: `host_cactus.paf` (four PAF lines), `readback.sam` (ten SAM records without header),
`contig_category.tsv` and `options.tsv`. Run `~/miniconda3/bin/python alg06_readback_paf_cover.py`.

The script does not import the package. The toy results were checked against this worktree's code (native
helpers not built, so the Python code ran): `classify.parse_paf_cover_python` gives cover 0.88, hit chr3, identity 95.03;
`fragments.count_primary` gives 2 and 2 fragments from 5; `readback.category_counts` gives virus 2,
host:cactus 2, not_assembled 1.

## Limits

- Cover counts aligned stretches on any target of that host genome, and identity comes from one line only; a
  contig can pass with several moderate alignments to different chromosomes.
- `merged_cover` is also used for the BLASTN layers (rRNA, organelle) on the alignments that pass identity and
  E-value; that use is on slide 5.
- The read-back keeps one alignment per mate (no `-k`): a read that fits several contigs is counted for the one
  Bowtie 2 reports. The competitive counting with equivalence classes and EM belongs to `panel-quant`
  (`count_classes`, `count_features`) and is not on this slide.
- Not drawn: the optional native helpers `um-paf` and `um-fragments`, which return the same numbers.
