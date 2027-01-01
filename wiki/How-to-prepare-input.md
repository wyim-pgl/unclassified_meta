# How to prepare input

For each sample you need:

* **the reads**: paired-end `R1` and `R2` FASTQ files, or one single-end FASTQ file, gzipped or not;
* **optionally, the classifier's per-read output**. This is the file with one line per read, not the summary report.

* **Kraken2** `kraken2 --output sample.kraken2 ...`<br>
  lines start with `C` (classified) or `U` (unclassified)
* **Centrifuge** `centrifuge -S sample.centrifuge ...`<br>
  columns `readID seqID taxID score ...`
* **Centrifuger** `centrifuger ... > sample.cfr`<br>
  same columns as Centrifuge

Use the same FASTQ files that went into the classifier. If the classifier was run on trimmed reads, give the trimmed reads. The FASTQ file must hold exactly the reads that are in the classifier output; the run checks this and stops when they differ.

**No classifier output?** Give reads that are already unclassified, for example the files from Kraken2 `--unclassified-out`, or reads that did not map to the host genome. Every read is then treated as unclassified.

## Option A. A folder (no sample sheet)

Put all files in one folder with matching names:

```
reads/
  leaf1_R1.fastq.gz   leaf1_R2.fastq.gz   leaf1.kraken2        paired + Kraken2 output
  leaf2_1.fq.gz       leaf2_2.fq.gz       leaf2.centrifuge     paired + Centrifuge output
  root1.fastq.gz                          root1.cfr            single-end + Centrifuger output
  soil1_R1.fastq.gz   soil1_R2.fastq.gz                        no classifier output: all reads are used
```

Names that are recognised:

| File | Recognised endings |
|---|---|
| Reads | `NAME_R1` / `NAME_R2`, `NAME_1` / `NAME_2`, `NAME.R1` / `NAME.R2`, `NAME_R1_001` (Illumina), with `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz` |
| Kraken2 output | `NAME.kraken`, `NAME.kraken2`, `NAME.kraken.out`, `NAME.kraken2.out`, `NAME.k2` |
| Centrifuge output | `NAME.centrifuge`, `NAME.centrifuge.out` |
| Centrifuger output | `NAME.cfr`, `NAME.centrifuger`, `NAME.centrifuger.out` |

Report files (the percentage summaries) are recognised and ignored.

Always check what was detected before a long run:

```console
unclassified-meta detect --input-dir reads -o results
```

It prints one line per sample and writes `results/samplesheet.detected.tsv`. Then run with the same folder:

```console
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa -o results
```

## Option B. A sample sheet

Use a sample sheet when the files are in different folders or the names do not follow the rules above. It is a tab-separated file with a header:

```
sample	r1	r2	classifier_output	classifier
leaf1	reads/leaf1_R1.fastq.gz	reads/leaf1_R2.fastq.gz	reads/leaf1.kraken2	kraken2
leaf2	reads/leaf2_1.fq.gz	reads/leaf2_2.fq.gz	reads/leaf2.centrifuge	centrifuge
root1	reads/root1.fastq.gz	.	reads/root1.cfr	centrifuger
soil1	reads/soil1_R1.fastq.gz	reads/soil1_R2.fastq.gz	.	none
```

* `r2`, `classifier_output` and `classifier` may be `.` or empty.
* `classifier` is `kraken2`, `centrifuge`, `centrifuger` or `none`.
* Relative paths are relative to the folder of the sheet.
* Sample names may contain letters, digits, `.`, `_` and `-`. A name made only of dots is refused.

```console
unclassified-meta run --samples samples.tsv --refs refs --host myhost=host_genome.fa -o results
```

The file that `detect` writes has this format, so the easiest way to make a sheet is to run `detect` and edit its output.

## Common mistakes

* **The report was given, not the per-read output.** The run stops with `not Kraken2 per-read output ... pass the --output file, not the --report file`. Run Kraken2 again with `--output sample.kraken2`; `--report` can be added as well.
* **The FASTQ file and the classifier output do not hold the same reads.** The run stops with `N FASTQ records, but the classifier output has M reads` or `the FASTQ read IDs are not the reads of the classifier output`. Use the FASTQ files that went into the classifier.
* **R1 and R2 are not in the same order.** The run stops with `mate files out of sync at record N`, or with `hold different numbers of records: the mate files are not in sync`.
* **Score thresholds with Kraken2.** `--min-score` and `--min-hitlen` apply to Centrifuge and Centrifuger output only; with a Kraken2 sample the run stops. Use `kraken2 --confidence` when classifying instead.

To start from raw reads instead, without a classifier output, see [the five-stage pipeline](How-to-run-and-choose-options.md#the-five-stage-pipeline-full-pipeline): `preprocess` and `classify-reads` make the cleaned reads and the Centrifuger per-read files, each with a sample sheet in the format above.

Next: [How to run and choose options](How-to-run-and-choose-options.md).
