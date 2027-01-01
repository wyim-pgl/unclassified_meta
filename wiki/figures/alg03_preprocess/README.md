# Stage 1: remove low-quality, rRNA and host reads (preprocess)

![slide](alg03_preprocess.png)

**Caption.** (a) The filters of `preprocess`. Every sample goes through fastp; an RNA run then removes rRNA
reads with BBDuk and SortMeRNA and host reads with STAR, a DNA run removes host reads with Bowtie 2 and
samtools. The dashed box is optional: Bowtie 2 against host organelle genomes, in both modes. The names on the arrows are the columns of `preprocess_summary.tsv`, with the counts of two example
samples. (b) Six read pairs in DNA mode: a pair stays only when both mates are unmapped. (c) The files the
stage writes and the summary rows of the two examples. (d) Read pairs left after each step for the two
examples, and the mode that `full-pipeline` takes for each domain when none is set.

## Steps

1. `count_fastq` counts the records of R1: `raw_reads`.
2. fastp trims adapters and low-quality bases (extra flags: `--fastp-args`; skip: `--skip-fastp`). By default it
   also trims 3' poly-G tails of NovaSeq and NextSeq runs (`-g`; `--no-trim-poly-g`) and removes low-complexity
   reads (`-y -Y 30`; `--complexity-threshold N`, `--no-low-complexity-filter`). The R1 records left are
   `after_fastp`.
3. RNA mode with `--rrna <FASTA>`: BBDuk (`k=31`, `ref=<FASTA>`; `--skip-bbduk`) and then SortMeRNA
   (`--fastx --other`, for pairs `--paired_in --out2`; `--skip-sortmerna`); the reads SortMeRNA writes as
   "other" go on. Their count is `after_rrna`. Without `--rrna`, and always in DNA mode, `after_rrna` equals
   `after_fastp`.
4. DNA mode: `bowtie2 --local` (`--bowtie2-mode`) against the host index, then `samtools view -f 12 -F 256`,
   `samtools sort -n`, `samtools fastq`. Flag 12 keeps a read only when the read and its mate are unmapped;
   single-end samples use `-f 4`.
5. RNA mode: STAR against the host genome with `--outReadsUnmapped Fastx --outSAMtype None`; the files
   `Unmapped.out.mate1/2` are gzipped into `clean_reads/`.
6. `--host-index` is an existing index (Bowtie 2 prefix, STAR genome folder) or a FASTA; from a FASTA the index
   is built once under `work/`. It is required unless `--domain environment`; without it the reads are copied
   after step 2 or 3.
7. Host organelles (optional): with `--organelle-index` (a Bowtie 2 prefix or a FASTA) or `--organelle-species
   human,mouse --refs refs`, the reads left after the host are mapped with Bowtie 2 to those organelle genomes
   and only pairs with both mates unmapped stay. The count before this step is `after_host`. `full-pipeline
   --domain human` uses `refs/organelle/human_mitochondrion.fna` when it exists and nothing else is set.
   Fungal and protist organelles are never removed here; they are classified in Stage 3.
8. The clean files are counted: `clean_reads`, and `clean_pct = round(100 * clean_reads / raw_reads, 4)`.
9. `samplesheet.clean.tsv` (columns `sample`, `r1`, `r2`, `classifier_output`, `classifier`; the last two are
   `.` and `none`) and `preprocess_summary.tsv` are written, then the folder is sealed with `MANIFEST.json`.
10. Mode: `preprocess` needs `--mode dna|rna`. `full-pipeline` uses `mode` from the YAML or `--mode`; when
   neither is given it takes `DOMAIN_DEFAULT_MODE` (plant: rna; human, animal, environment: dna) and warns when
   that is not rna.

## Where in the code

- `src/unclassified_meta/preprocess.py`: `preprocess_samples`, `_run_fastp`, `_run_bbduk`, `_run_sortmerna`,
  `_run_bowtie2_deplete`, `_run_star_deplete`, `_resolve_bowtie2_index`, `_resolve_star_index`,
  `_clean_read_paths`
- `src/unclassified_meta/full_pipeline.py`: `DOMAIN_DEFAULT_MODE`, `default_full_config`, `load_full_config`,
  `_run_stage1_preprocess`
- `src/unclassified_meta/config.py`: `write_samplesheet`, `validate_samples`, `DOMAINS`
- `src/unclassified_meta/cli.py`: the `preprocess` parser (options and defaults)
- `configs/domains/{plant,human,animal,environment}.yaml`

## Limits

- The counts are invented for the example (`input/summary.tsv`, `input/pairs.tsv`); only the DNA example uses
  the organelle step; one run has one mode, so
  the two columns of panel c come from two runs.
- BBDuk and SortMeRNA are counted together: there is no column for the reads left after BBDuk alone.
- `low_complexity_reads` is taken from the fastp report, which counts reads; the other columns count R1 records.
- How STAR decides that a pair is unmapped is STAR's own rule and is not drawn; panel b is the DNA rule only.
- Not drawn: the per-sample step cache under `work/` (a sample is redone only when its inputs or options
  change), `--keep-work`, `--star-args`, `--bbduk-args`, and the stale-file clean-up before the seal.
- `full-pipeline` passes `assemble.references.rrna` as `--rrna` when `preprocess.rrna` is not set.
- Not drawn: the checks of the sample sheet before the first write (`validate_samples`); a sample name may hold
  letters, digits, `.`, `_` and `-` only, and a name made of dots only is refused.
