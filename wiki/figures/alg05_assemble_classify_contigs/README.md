# Assemble the unclassified reads, then give each contig one category

![slide](alg05_assemble_classify_contigs.png)

**Caption.** Stage 3 of the pipeline (`run`). (a) The reads without an accepted classifier assignment are
extracted per sample, subsampled, pooled over all samples and assembled once; contigs of at least 300 bp are
kept and renamed. (b) Every contig then goes through the evidence layers from left to right. The column heads
give the program and the default rule of each layer. Seven toy contigs show the outcomes: a boxed value is the
hit that passes its layer and fixes the category, a value without a box is a hit that fails the rule, and an
empty cell means the contig was not tested because an earlier layer had already taken it.

## Steps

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

## Where in the code

- `src/unclassified_meta/pipeline.py`: `run`, `extract_all`, `extract_sample`, `subsample`
- `src/unclassified_meta/extract.py`: `filter_fastq`, `filter_fastq_pair`, `_check_counts`
- `src/unclassified_meta/assemble.py`: `choose_assembler`, `assemble`, `_run_penguin`, `_run_spades`,
  `filter_and_rename`
- `src/unclassified_meta/classify.py`: `Classifier.run`, `Classifier.layer`, `Classifier._centrifuger`,
  `Classifier._drop_cellular_homologs`, `parse_blast`, `parse_paf_cover`, `kraken_category`
- `src/unclassified_meta/config.py`: `DEFAULTS` (`priority`, `thresholds`, `subsample`, `min_contig_len`), `LAYERS`
- Reference.md sections 1 and 8

## Input and reproduction

Toy data in `input/`: `contigs.tsv` (seven contigs), `hits.tsv` (their raw hits per layer), `thresholds.tsv`
(the defaults of `config.DEFAULTS` that are drawn), `layers.tsv` and `steps.tsv` (order and wording). The
script applies the layer rules to `hits.tsv` itself. Run
`~/miniconda3/bin/python alg05_assemble_classify_contigs.py`.

The script does not import the package, and the toy result was not run through the package: the layers call
BLAST, DIAMOND, minimap2 and Centrifuger on real sequences. The rules were copied by reading the functions above.

## Limits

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
