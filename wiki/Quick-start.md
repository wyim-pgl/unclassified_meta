## Table of contents
* [Introduction](#introduction)
* [Installation](#installation)
* [Walk-through example](#walk-through-example)
   - [Step 1. Make the example data](#step-1-make-the-example-data)
   - [Step 2. Check which samples are detected](#step-2-check-which-samples-are-detected)
   - [Step 3. Run the pipeline](#step-3-run-the-pipeline)
   - [Step 4. Open the report](#step-4-open-the-report)
   - [Step 5. Run your own data](#step-5-run-your-own-data)
* [Results explained](#results-explained)
* [Advanced topics](#advanced-topics)
* [Real-world examples](#real-world-examples)

## Introduction

Read classifiers such as Kraken2, Centrifuge and Centrifuger compare each read with a reference database. Reads from organisms that are missing from the database, or too different from it, come back *unclassified*. In plant RNA-seq and metagenome data this unknown share can be most of the reads.

`unclassified-meta` takes those reads and explains them:

* it **extracts** the unclassified reads of every sample and saves them as FASTQ files;
* it **joins** the reads of all samples into longer sequences (contigs);
* it **identifies** each contig, in a fixed order: plant rRNA, organelle, host genome, virus, other organisms (Centrifuger and Kraken2, both optional), plant protein;
* it **counts** how many reads of each sample belong to each identity;
* it writes tables, a bar chart, Sankey diagrams and one HTML report.

It accepts RNA-seq (`--mode rna`, assembled with rnaSPAdes) and DNA shotgun reads (`--mode dna`, PenguiN through 50 million pooled fragments and MEGAHIT above that size), paired-end or single-end.

This page covers that first part, the command `run`. Further commands count the organisms that were found in every sample and test for differences between groups of samples ([Differential abundance](Differential-abundance.md)), and `full-pipeline` chains everything from raw reads ([How to run and choose options](How-to-run-and-choose-options.md#the-five-stage-pipeline-full-pipeline)).

### Citation

There is no publication yet. Please cite the repository, <https://github.com/wyim-pgl/unclassified_meta>, and the tools the pipeline runs, listed at the end of the [Reference](Reference.md).

## Installation

You need Linux, [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html), about 10 GB of free disk and 16 GB of memory.

```console
git clone https://github.com/wyim-pgl/unclassified_meta.git
cd unclassified_meta
git rev-parse --short HEAD
eval "$(micromamba shell hook -s bash)"
micromamba create -y -f environment.yml
micromamba activate unclassified_meta
python -m pip install -e .
unclassified-meta --version
```

The last command prints the version, `0.1.0`. If any step fails, see [How to install](How-to-install.md).

## Walk-through example

The repository contains a small artificial data set, so you can try everything in a few minutes without downloading references. It has a "host" genome, two "viruses", a "bacterium", a plant gene and an rRNA, in three samples:

| Sample | Reads | Classifier output |
|---|---|---|
| S1 | paired-end | Kraken2 |
| S2 | paired-end | Centrifuge |
| S3 | single-end | none (all reads are treated as unclassified) |

Run the commands from the `unclassified_meta` folder, with the environment active.

#### Step 1. Make the example data

```console
python tests/make_synthetic.py example
```

This writes the folder `example/`:

```console
$ ls example example/reads
example:
host.fa  reads  refs

example/reads:
S1.kraken2  S1_R1.fastq.gz  S1_R2.fastq.gz  S2.centrifuge  S2_R1.fastq.gz  S2_R2.fastq.gz  S3.fastq.gz
```

`example/refs` has the same layout as the folder that `download-refs` makes for real data, only tiny.

#### Step 2. Check which samples are detected

```console
$ unclassified-meta detect --input-dir example/reads -o example_out
sample  R1              R2              classifier output  classifier
S1      S1_R1.fastq.gz  S1_R2.fastq.gz  S1.kraken2         kraken2
S2      S2_R1.fastq.gz  S2_R2.fastq.gz  S2.centrifuge      centrifuge
S3      S3.fastq.gz     -               -                  none
wrote example_out/samplesheet.detected.tsv
```

Each line is one sample: its name, the read files (`-` in the `R2` column means single-end), the classifier file, and the classifier that was recognised. If a sample is missing or paired wrongly, fix the file names; the rules are in [How to prepare input](How-to-prepare-input.md).

#### Step 3. Run the pipeline

```console
unclassified-meta run --input-dir example/reads --refs example/refs \
    --host testhost=example/host.fa --mode rna -t 4 --memory 8 --subsample all -o example_out
```

The log (`example_out/logs/pipeline.log`) lists every step and every program that is run. Without the time stamps and the `RUN` lines of the programs it reads:

```console
INFO extract unclassified reads: S1 (kraken2)
INFO extract unclassified reads: S2 (centrifuge)
INFO extract unclassified reads: S3 (none)
INFO assembler rnaspades, 17506 pooled reads (pairs counted once), estimated peak memory 5.1 GB
INFO contigs >= 300 bp: example_out/contigs/contigs.fa
INFO layer rrna      rRNA                        1 contigs
INFO layer host      host:testhost               1 contigs
INFO layer virus     virus                       2 contigs
INFO layer protein   protein                     1 contigs
INFO done: example_out/report.html
```

`--host NAME=FASTA` gives the host genome and a short name for it. `--subsample all` uses every read; for real data the default is 1,000,000 read pairs per sample.

#### Step 4. Open the report

Open `example_out/report.html` in a browser. The main table is `example_out/tables/read_category_by_sample.tsv`. In percent of each sample's unclassified reads:

| Category (%) | S1 | S2 | S3 |
|---|---:|---:|---:|
| Host | 16.6 | 11.4 | 21.3 |
| Viral | 74.6 | 82.1 | 65.7 |
| Protein | 5.0 | 3.4 | 3.6 |
| rRNA | 3.3 | 2.6 | 1.8 |
| Unclassified contig | 0.5 | 0.5 | 3.0 |
| Not assembled | 0.0 | 0.0 | 4.7 |

The run also draws the same numbers:

![bar chart of the example](figures/example_read_categories/example_read_categories.png)

[Follow the DAG and Sankey links](Outputs-explained.md#sankey) to see why 4,500 of the 6,030 unclassified S1 pairs give 74.6%. For your own samples check [tool roles](Tools.md) and [automatic reference downloads](How-to-get-references.md).

![Sankey diagram of the example](figures/example_sankey/example_sankey.png)

Virus A is found by BLASTN, because its genome is in the reference. Virus B has no similar genome in the reference, only a similar protein, and is found by DIAMOND blastx. S3 has no classifier output, so its "bacterial" reads stay unclassified; no bacterial reference was given, so they end up as unclassified contigs or as not assembled.

#### Try the DNA workflow

To test DNA mode on the same synthetic files, keep its output separate. The default assembler for this small pool is PenguiN.

```bash
unclassified-meta run --input-dir example/reads --refs example/refs \
    --host testhost=example/host.fa --mode dna -t 4 --memory 8 --subsample all -o example_dna
```

#### Step 5. Run your own data

Download the real references once (about 0.5 GB to download, 1.3 GB on disk, 5-20 minutes):

```console
unclassified-meta download-refs --outdir refs --threads 8
```

Put your FASTQ files and the classifier's per-read output files in one folder, then:

```console
unclassified-meta detect --input-dir reads -o results
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa \
    --mode rna --threads 16 --memory 64 -o results
```

Use `--mode dna` for DNA shotgun reads. If you only want the unclassified reads as FASTQ files, without assembly:

```console
unclassified-meta extract --input-dir reads -o results
```

The files are written to `results/unclassified_reads/`.

## Results explained

* `report.html`: one page with the tables, the bar chart and links to the Sankey diagrams.
* `unclassified_reads/`: the unclassified reads of every sample, as FASTQ. All of them, also when the analysis used a subsample.
* `tables/read_category_by_sample.tsv`: the share of each sample's unclassified reads in each category. This is the main result.
* `tables/reference_by_sample.tsv`: the closest reference of the contigs, for example the virus name, with the average identity per method. Nucleotide identity of 70-85 % means a relative of that virus, not the virus itself.
* `tables/contig_category.tsv`: one row per contig, with the check that identified it.
* `figures/`: the bar chart (PNG and PDF) and the Sankey diagrams (HTML).
* `contigs/contigs.fa`: the assembled contigs.

Every file is described in [Outputs explained](Outputs-explained.md).

## Advanced topics

* [How to install](How-to-install.md)
* [How to get the references](How-to-get-references.md)
* [How to prepare input](How-to-prepare-input.md)
* [How to run and choose options](How-to-run-and-choose-options.md)
* [Method](Method.md)
* [Differential abundance](Differential-abundance.md)
* [Algorithms in slides](Algorithms.md)
* [Troubleshooting and FAQ](Troubleshooting-FAQ.md)

## Real-world examples

Cactus (*Opuntia cochenillifera*) RNA-seq, three samples: Kraken2 classified 0.5-1.3 % of the read pairs that did not align to the cactus genome, and `unclassified-meta` assigned 93.7-96.7 % of the rest to plant viruses. See [Real-world examples](Real-world-examples.md).
