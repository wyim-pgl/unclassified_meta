# Method

## The idea in plain words

Think of each sample as a box of jigsaw pieces (reads). The classifier already placed the pieces that match its picture book (database). `unclassified-meta` joins the leftover pieces into larger patches (contigs), because a large patch is much easier to recognise than a single piece. Each patch is then compared, in a fixed order, with known pictures: ribosomal RNA, the host genome, viruses, other organisms and plant proteins. Finally every leftover piece is traced back to the patch it belongs to. That gives the share of each sample's unknown reads that is virus, host, bacteria and so on.

## The steps

```mermaid
flowchart TB
    A["Your reads (FASTQ)<br/>+ Kraken2 / Centrifuge per-read output"] --> B["1 Extract unclassified reads"]
    B --> C["2 Subsample<br/>1,000,000 read pairs per sample (default) or all"]
    C --> D["3 Pool all samples"]
    D --> E["4 Assemble into contigs<br/>RNA: rnaSPAdes / DNA: PenguiN"]
    E --> F["5 Keep contigs of 300 bp or more"]
    F --> G{"6 Identify each contig<br/>(first match wins)"}
    G -->|"a BLASTN"| G1["rRNA"]
    G -->|"b BLASTN (optional)"| G2["organelle genomes"]
    G -->|"c minimap2"| G3["host genome(s)"]
    G -->|"d BLASTN + DIAMOND blastx"| G4["virus"]
    G -->|"e Centrifuger, then Kraken2 (both optional)"| G5["bacteria / fungi / human / ..."]
    G -->|"f DIAMOND blastx"| G6["plant protein"]
    G -->|"no match"| G7["unclassified contig"]
    G1 & G2 & G3 & G4 & G5 & G6 & G7 --> H["7 Align each sample's reads back to the contigs (Bowtie 2)"]
    H --> I["8 Tables, bar chart, Sankey diagrams, report"]
```

**1. Extract.** The reads the classifier marked as unclassified are written to `unclassified_reads/`. For Kraken2 these are the `U` lines; for Centrifuge and Centrifuger the reads without a taxon and, with `--min-score` or `--min-hitlen`, the reads whose assignments are all below those thresholds.

**2. Subsample.** By default 1,000,000 read pairs per sample are drawn at random, with a fixed seed so that a rerun gives the same reads.

**3. Pool.** The reads of all samples are put together. The same contigs then exist for every sample, so the samples can be compared.

**4. Assemble.** Overlapping reads are joined into contigs: rnaSPAdes for RNA-seq, PenguiN for DNA (MEGAHIT and metaSPAdes can be chosen with `--assembler`).

**5. Filter.** Contigs shorter than 300 bp are dropped; they are too short to identify reliably.

**6. Identify.** Each contig is checked in a fixed order and gets the label of the **first** check it passes. The host genome is checked before the viruses, so a host gene is never counted as a virus.

**7. Count.** The reads of each sample are aligned back to the contigs. A read takes the label of its contig; a read that aligns to no contig is `not_assembled`. A read pair counts once: for the contig of mate 1, or of mate 2 when only mate 2 aligned. Counting reads, not contigs, matters: an abundant virus gives very many reads but only a few contigs.

**8. Report.**

## Which steps use BLAST and DIAMOND

| Check | Program | Compared with |
|---|---|---|
| rRNA | BLASTN (`dc-megablast`) | plant rRNA: SILVA 138.2 and Rfam 5.8S |
| organelle (optional) | BLASTN (`dc-megablast`) | your plastid and mitochondrial genomes |
| host | minimap2 (`-x asm20`) | your host genome(s) |
| virus | BLASTN (`dc-megablast`) and DIAMOND blastx | RefSeq viral genomes; RefSeq viral proteins |
| virus, your own set (optional) | BLASTN, and TBLASTX with `--tblastx` | the FASTA given with `--extra-virus-fasta` |
| viroid and small circular RNA (optional) | BLASTN (`-task blastn`, at least 80 bp) | the FASTA given with `--viroid` |
| other organisms (optional) | Centrifuger (hit length of at least 60), then Kraken2 | a Centrifuger index (`--centrifuger-db`); a Kraken2 database (`--kraken2-db`) |
| plant protein | DIAMOND blastx (`--sensitive`) | Swiss-Prot Viridiplantae, plus your host proteome if given |

BLAST+ and DIAMOND are installed with the environment. No public BLAST database is needed: the databases are built locally from the reference files.

TBLASTX is not run against all RefSeq viral genomes, because it is far too slow for thousands of contigs. DIAMOND blastx against the viral proteins finds the distant viruses instead.

## Two details worth knowing

**Viruses found only by protein.** A contig that matches a virus protein but no virus genome is called `virus` only if no plant protein matches it better. This avoids calling a host gene a virus because a giant virus carries a similar gene.

**The rRNA reference is plant-only.** It holds green-plant nuclear, plastid and mitochondrial rRNA and all Rfam 5.8S sequences. Bacterial, fungal and animal rRNA is left out on purpose, so those contigs remain available for the virus, Centrifuger, Kraken2 and protein checks.

## What the percentages do and do not say

* They are shares of **reads**, and of the unclassified reads unless stated otherwise (panel B of the bar chart and the Sankey diagrams also show all reads).
* A label names the **closest known reference**. At low identity it is a relative of that reference.
* With RNA-seq, a share is the amount of RNA from that group, which depends on how many organisms there are and on how active they are. With DNA shotgun reads it is closer to the abundance of the genomes.
* `unclassified` and `not_assembled` are what is still unknown after this analysis.

## Before and after `run`: the five stages

`run` is the third of five stages. Stage 1 (`preprocess`) trims the reads and removes rRNA and host reads, and stage 2 (`classify-reads`) classifies every read with Centrifuger. Stage 4 builds a panel from the contigs that `run` identified, counts the full set of unclassified fragments against it and combines these with the classifier counts. [EM distributes ambiguous fragments](Read-assignment.md). Stage 5 tests for differences between groups of samples (ANCOM-BC2, with ALDEx2 and LinDA as a check of robustness). `full-pipeline` chains the five stages; see [How to run and choose options](How-to-run-and-choose-options.md#the-five-stage-pipeline-full-pipeline) and [Differential abundance](Differential-abundance.md). Each algorithm is drawn with a small example in [Algorithms in slides](Algorithms.md).

## Programs

[See what each program receives, produces and when to use it](Tools.md).

rnaSPAdes and metaSPAdes (SPAdes), PenguiN, MEGAHIT, BLAST+, DIAMOND, minimap2, Bowtie 2, SAMtools, seqtk, seqkit, Kraken2 and Centrifuger; fastp, BBDuk, SortMeRNA and STAR in stage 1; ANCOM-BC2, ALDEx2, LinDA (MicrobiomeStat) and MaAsLin 3 in stage 5. The references to cite are listed at the end of the [tool references](Reference.md#14-tools-and-citations).
