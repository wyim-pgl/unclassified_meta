# How to run and choose options

[Tool roles](Tools.md) · [Automatic downloads](How-to-get-references.md) · [LCA and EM](Read-assignment.md) · [Output files](Outputs-explained.md)

## The basic command

```console
micromamba activate unclassified_meta
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa \
    --mode rna --threads 16 --memory 64 -o results
```

* `--input-dir reads` or `--samples samples.tsv`: the input, see [How to prepare input](How-to-prepare-input.md).
* `--refs refs`: the folder made by `download-refs`, see [How to get the references](How-to-get-references.md).
* `--host NAME=FASTA`: the host genome and a short name for it. Required, except with `--domain environment` (samples without a host, such as soil, water or a mock community).
* `--mode rna` for RNA-seq, `--mode dna` for DNA shotgun reads.

A run that stops (time limit, power cut) can be started again with the same command. Finished steps are skipped; their markers are in `results/work/.done/`. For a complete rerun, use a new output folder. A step is also redone on its own when its inputs or settings changed, for example another `--subsample`, together with every step that depends on it.

Every command locks its output folder while it runs. A second command on the same folder stops at once with `another run is using this folder`. No command writes into a folder that holds one of its inputs.

## Other commands

* `unclassified-meta extract --input-dir reads -o results`<br>
  only writes the unclassified reads of each sample to `results/unclassified_reads/`
* `unclassified-meta detect --input-dir reads -o results`<br>
  shows the detected samples and writes the sample sheet
* `unclassified-meta download-refs --outdir refs`<br>
  downloads and prepares the references
* `unclassified-meta seal-refs refs`<br>
  adopts a reference folder prepared by hand or copied from another machine
* `unclassified-meta config > my_config.yaml`<br>
  writes all settings of `run` with their defaults, to edit
* `unclassified-meta control-reads --input-dir reads -o control`<br>
  writes reversed control reads for a chance-hit test (see the thresholds section below)
* `unclassified-meta control-summary control/S1_ctrl.cfr.tsv -o control_summary`<br>
  chance-hit rate of the control reads for a grid of thresholds
* `unclassified-meta full-pipeline -c full_pipeline.yaml --samples raw_samples.tsv -o full_out`<br>
  all five stages from raw reads (see the last section but one)

The commands that build a panel, make count tables and test for differences (`panel-build`, `panel-quant`, `taxa-table`, `da`, `detection`, `bleed-floor`, `taxa-uncertainty`, `da-robustness`, `effective-abundance` and others) are on the page [Differential abundance](Differential-abundance.md). `unclassified-meta COMMAND --help` lists the options of any command.

## All options of `run`

* `--input-dir DIR`<br>
  detect samples from file names<br>
  Example `--input-dir reads`
* `--samples TSV`<br>
  use a sample sheet; give this or `--input-dir`<br>
  Example `--samples samples.tsv`
* `-o, --outdir DIR`<br>
  output folder<br>
  Default `results` · Example `-o results_run1`
* `-c, --config YAML`<br>
  settings file; options on the command line win<br>
  Example `-c my_config.yaml`
* `--mode rna|dna`<br>
  RNA-seq (assembler rnaSPAdes) or DNA shotgun (assembler PenguiN)<br>
  Default `rna` · Example `--mode dna`
* `--domain NAME`<br>
  `plant`, `human`, `animal` or `environment`; with `environment` no host genome is needed<br>
  Default `plant` · Example `--domain environment`
* `--refs DIR`<br>
  folder made by `download-refs`<br>
  Example `--refs refs`
* `--host NAME=FASTA`<br>
  host genome; repeat for several hosts, checked in the given order<br>
  Default required · Example `--host cactus=A.fa --host relative=B.fa`
* `--rrna FASTA`<br>
  plant rRNA<br>
  Default from `--refs` · Example `--rrna my_rrna.fa`
* `--virus FASTA`<br>
  virus genomes (BLASTN)<br>
  Default from `--refs` · Example `--virus refseq_viral.fna`
* `--virus-protein DMND|FASTA`<br>
  virus proteins (DIAMOND blastx)<br>
  Default from `--refs` · Example `--virus-protein viral.dmnd`
* `--protein DMND|FASTA`<br>
  cellular proteins (DIAMOND blastx)<br>
  Default from `--refs` · Example `--protein sprot_plants.dmnd`
* `--extra-protein DMND|FASTA`<br>
  another protein set that competes in the protein check, e.g. a fungal proteome; repeatable<br>
  Default none · Example `--extra-protein fungi.dmnd`
* `--protein-min-cover F`<br>
  smallest share of the contig (0-1) that one protein hit must cover<br>
  Default `0.0` · Example `--protein-min-cover 0.3`
* `--host-proteome FASTA`<br>
  proteins of your host, added to the protein check<br>
  Default none · Example `--host-proteome host.pep.fa`
* `--organelle FASTA`<br>
  host or food plastid and mitochondrial genomes (BLASTN); repeatable<br>
  Default none · Example `--organelle cp_mt.fa`
* `--organelle-species KEYS`<br>
  organelles of model species from `--refs` ([How to get references](How-to-get-references.md))<br>
  Default none · Example `--organelle-species human,yeast`
* `--microbial-organelle FASTA`<br>
  fungal and protist organelles with `OX=<taxid>`; a hit makes the contig `fungi` or `protozoa`, not host<br>
  Default none · Example `--microbial-organelle refs/organelle/microbial_organelle_ox.fna`
* `--its-fasta FASTA`<br>
  UNITE all-eukaryote ITS with `OX=<taxid>`; also writes `marker_cross_check.tsv`<br>
  Default none · Example `--its-fasta unite_euk.fa`
* `--euk-markers FASTA`<br>
  EukDetect2 single-copy eukaryote markers with `OX=<taxid>`; also writes `marker_cross_check.tsv`<br>
  Default none · Example `--euk-markers eukdetect.fa`
* `--extra-virus-fasta FASTA`<br>
  a small set of virus genomes you trust (BLASTN)<br>
  Default none · Example `--extra-virus-fasta my_viruses.fa`
* `--viroid FASTA`<br>
  curated viroid and small circular RNA sequences (BLASTN, `-task blastn`)<br>
  Default none · Example `--viroid viroids.fa`
* `--tblastx`<br>
  also TBLASTX against `--extra-virus-fasta`; slow, keep that file small<br>
  Default off · Example `--tblastx`
* `--kraken2-db DIR`<br>
  also classify the contigs with Kraken2 (bacteria, fungi, human ...)<br>
  Default none · Example `--kraken2-db k2_standard_08`
* `--no-kraken2-dust`<br>
  do not mask low-complexity stretches of the contigs (`sdust` or `dustmasker`) before Kraken2<br>
  Default masking on
* `--kraken2-min-hit-groups N`<br>
  Kraken2 `--minimum-hit-groups` for the contigs<br>
  Default `3` · Example `--kraken2-min-hit-groups 2`
* `--kraken2-confidence F`<br>
  Kraken2 `--confidence` for the contigs (0-1)<br>
  Default `0.0` · Example `--kraken2-confidence 0.1`
* `--centrifuger-db PREFIX`<br>
  also classify the contigs with a Centrifuger index, before Kraken2; repeatable<br>
  Default none · Example `--centrifuger-db cfr_core_nt`
* `--centrifuger-taxonomy DIR`<br>
  folder with `nodes.dmp` and `names.dmp` of that index<br>
  Default none · Example `--centrifuger-taxonomy tax`
* `--centrifuger-min-hitlen N`<br>
  shortest Centrifuger hit that classifies a contig<br>
  Default `60` · Example `--centrifuger-min-hitlen 80`
* `--centrifuger-min-score N`<br>
  lowest Centrifuger score that classifies a contig<br>
  Default `0` · Example `--centrifuger-min-score 100`
* `--centrifuger-hitk-factor N`<br>
  `centrifuger --hitk-factor` for the contigs; `0` is unrestricted<br>
  Default `40` · Example `--centrifuger-hitk-factor 0`
* `--protein-ox-taxonomy`<br>
  give a contig of the protein check the category of the protein's organism instead of `protein`: the lowest common ancestor of the `OX=` taxIDs of the hits within 95 % of the best bit score<br>
  Default off · Example `--protein-ox-taxonomy`
* `--protein-taxonomy DIR`<br>
  taxonomy folder (`nodes.dmp`) for `--protein-ox-taxonomy`; default is the Centrifuger or Kraken2 taxonomy<br>
  Default none · Example `--protein-taxonomy tax`
* `--subsample N|all`<br>
  reads (pairs) per sample used for assembly and counting<br>
  Default `1000000` · Example `--subsample 500000`
* `--seed N`<br>
  random seed of the subsampling<br>
  Default `11` · Example `--seed 42`
* `--memory GB`<br>
  memory for the assembler; also used for the warning<br>
  Default `32` · Example `--memory 120`
* `-t, --threads N`<br>
  CPU threads<br>
  Default `8` · Example `-t 32`
* `--assembler NAME`<br>
  `auto` (RNA: `rnaspades`; DNA: `penguin`, or `megahit` above `--large-pool-reads`), `penguin`, `rnaspades`, `rnaviralspades`, `rnaspades+rnaviralspades`, `megahit` or `metaspades`<br>
  Default `auto` · Example `--assembler megahit`
* `--megahit-preset NAME`<br>
  MEGAHIT `--presets`: `meta-large` or `meta-sensitive`; not together with `--megahit-k-list`<br>
  Default none · Example `--megahit-preset meta-large`
* `--megahit-k-list K1,K2,...`<br>
  MEGAHIT `--k-list`<br>
  Default none · Example `--megahit-k-list 21,29,39,59`
* `--megahit-min-count N`<br>
  MEGAHIT `--min-count`<br>
  Default none · Example `--megahit-min-count 3`
* `--large-pool-reads N`<br>
  DNA mode with `--assembler auto`: a pool with more read pairs than N is assembled with MEGAHIT; `0` keeps PenguiN<br>
  Default `50000000` · Example `--large-pool-reads 0`
* `--blast-task NAME`<br>
  BLASTN `-task`: `auto` uses `megablast` when the database is at least 2 GB or the contigs at least 150 MB, else `dc-megablast`; or `megablast`, `dc-megablast`, `blastn`<br>
  Default `auto` · Example `--blast-task megablast`
* `--min-contig-len N`<br>
  shortest contig that is kept<br>
  Default `300` · Example `--min-contig-len 500`
* `--keep-work`<br>
  keep the pooled reads in `work/`<br>
  Default off
* `--min-score N`<br>
  Centrifuge and Centrifuger only: an assignment with a lower score counts as unclassified<br>
  Default `0` · Example `--min-score 49`
* `--min-hitlen N|auto`<br>
  Centrifuge and Centrifuger only: an assignment with a shorter hit counts as unclassified; `auto` needs `--control-summary`<br>
  Default `0` · Example `--min-hitlen 22`
* `--control-summary DIR_OR_TSV`<br>
  `control-summary` folder, or its `control_summary.tsv`, for `--min-hitlen auto`<br>
  Default none · Example `--control-summary control_summary`
* `--auto-target-pct PCT`<br>
  accepted chance-hit rate of `--min-hitlen auto`, in percent<br>
  Default `1.0` · Example `--auto-target-pct 0.5`
* `--auto-target-fdr-pct PCT`<br>
  accepted upper bound of the read-level FDR of `--min-hitlen auto`, in percent<br>
  Default `1.0` · Example `--auto-target-fdr-pct 0.5`

`extract` takes the input options, `-t` (worker processes across samples, default 1) and the last five options of the table.

## Subsampling: 1 million read pairs, or all reads

By default 1,000,000 read pairs per sample (reads, for single-end data) are used for the assembly and for counting. This keeps memory and time modest and gives stable percentages for the main groups. The percentages are then applied to all unclassified reads of the sample in panel B of the bar chart and in the Sankey diagrams.

```console
unclassified-meta run ... --subsample all        # every read, for example to find rare organisms
unclassified-meta run ... --subsample 300000     # fewer reads, when memory is short
```

The complete set of unclassified reads is always saved in `unclassified_reads/`, whatever the subsample.

## Classifier thresholds: `--min-score` and `--min-hitlen`

Centrifuge and Centrifuger write a score and a hit length for every assignment. Short, low-scoring assignments are often chance hits. With `--min-score N --min-hitlen M`, a read whose assignments are all below the two numbers is treated as unclassified and is written to `unclassified_reads/` with the reads that had no hit at all. A read with several lines (Centrifuger `-k` above 1) stays classified when at least one line passes. Kraken2 output has no score column, so the two options stop with an error for Kraken2 samples.

Give the **same two numbers** to every step of one analysis (`run` or `extract`, `taxa-table --per-read`, `panel-taxonomy`, `classify-reads`, `classify-audit`), so that no read is lost between the classified and the unclassified side. `--min-score` defaults to zero. `--min-hitlen` defaults to zero for `run`, `extract`, `taxa-table --per-read` and `panel-taxonomy`, and to 25 for `classify-reads`, `classify-audit` and `full-pipeline`.

**How to choose the numbers.** Reverse the sequence of real reads (reversed, not reverse-complemented). Such control reads come from no genome, so every classification of a control read is a chance hit:

```console
# 1. make control reads (100,000 per sample by default; read IDs get the prefix CTRL_)
unclassified-meta control-reads --input-dir reads -o control --n-reads 100000

# 2. classify them yourself, with the SAME index and options as the real reads, without thresholds
centrifuger -x db/core -1 control/control_reads/S1_ctrl_R1.fastq.gz -2 control/control_reads/S1_ctrl_R2.fastq.gz \
    -t 32 -k 1 > control/S1_ctrl.cfr.tsv

# 3. chance-hit rate for a grid of thresholds
unclassified-meta control-summary control/S1_ctrl.cfr.tsv -o control_summary \
    --min-score-grid 0,16,25,36,49,64,81,100 --min-hitlen-grid 0,18,22,25 --target-pct 1
```

`control_summary/control_summary.tsv` has one row per pair of thresholds, with the share of control reads still classified (`control_classified_pct`, the chance-hit rate) and a `recommended` row: the least strict one that keeps the chance-hit rate at or below `--target-pct` (default 1 %). `control_summary/control_summary.png` shows the same as curves. Real reads can be counted in the same run (`--real-per-read FILE`, repeatable, or `--real-reports SHEET.tsv`); the table then also has `real_classified_pct`, `real_beyond_chance_pct` and an upper bound of the read-level FDR, and `--target-fdr-pct` (default 1 %) applies to it. `-t N` reads N per-read files in parallel, and the reads are counted by the Rust helper `um-fragments` when it is built.

**Letting the program choose.** `run`, `extract`, `taxa-table --per-read`, `panel-taxonomy`, `classify-audit` and `full-pipeline` accept `--min-hitlen auto --control-summary DIR_OR_TSV`; `classify-reads` takes a number only. Make the summary with `--min-hitlen-grid auto` (0, 18, 20, 22, 24, 25-30, 32, 35, 40), so that there are hit-length cells to choose from:

```console
unclassified-meta control-summary control/S1_ctrl.cfr.tsv --real-per-read cfr/S1.cfr.tsv \
    --min-hitlen-grid auto -t 4 -o control_summary
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa \
    --min-hitlen auto --control-summary control_summary -o results
```

* When the summary also holds real reads, a cell qualifies when its chance-hit rate is at most `--auto-target-pct` (default 1.0 %) and its upper bound of the read-level FDR, 100 x chance-hit rate / share of real reads classified, is at most `--auto-target-fdr-pct` (default 1.0 %). Among those, the cell with the largest share of real reads classified beyond chance is taken (ties: lower chance-hit rate, then lower score, then shorter hit length).
* Without real reads, the least strict cell that meets `--auto-target-pct` is taken.
* A `--min-score N` given together with `auto` is kept, and only cells of that score are considered.

Choose the thresholds per index and per data type: scores are on different scales for nucleotide and protein indexes. The slide for this step is on [Classification and assembly](Algorithms-2-Classification-and-assembly.md).

## Memory and the warning before assembly

The assembler needs the most memory. Before it starts, the pipeline estimates the peak memory from the number of pooled reads. When the estimate is above `--memory`, or above the free memory of the machine, it prints a **WARNING** with the subsample size that would fit.

Measured peak memory and time, 16 threads, on cactus RNA-seq read pairs that are mostly plant viruses:

**rnaSPAdes**

| Read pairs | Memory | Time |
|---:|---:|---:|
| 250,000 | 5.3 GB | 0:31 |
| 500,000 | 5.6 GB | 0:48 |
| 1,000,000 | 6.2 GB | 1:29 |
| 2,000,000 | 10.8 GB | 2:52 |
| 4,000,000 | 10.8 GB | 3:24 |

**MEGAHIT**

| Read pairs | Memory | Time |
|---:|---:|---:|
| 250,000 | 0.29 GB | 0:18 |
| 500,000 | 0.32 GB | 0:33 |
| 1,000,000 | 0.36 GB | 0:48 |
| 2,000,000 | 0.48 GB | 1:25 |
| 4,000,000 | 0.56 GB | 1:48 |

Memory follows the number of *different* sequences, not only the number of reads, so a diverse soil or gut metagenome needs more than these reads. The warning therefore uses a generous rule:

| Assembler | Estimated peak memory |
|---|---|
| rnaSPAdes (default for `--mode rna`) | 5 GB + 3 GB per million pooled read pairs |
| PenguiN (default for `--mode dna`) | 1.0 GB + 0.6 GB per million pooled read pairs |
| MEGAHIT | 0.5 GB + 0.5 GB per million pooled read pairs |
| metaSPAdes | 8 GB + 5 GB per million pooled read pairs (not measured) |

Example: 20 samples at the default subsample are 20 million pooled pairs, so rnaSPAdes is estimated at about 65 GB. The real peak of every run is written to `tables/resources.tsv`, so you can calibrate for your own data.

Reading the classifier output also takes memory: about 2 GB per 10 million reads of a per-read file.

## DNA: PenguiN, MEGAHIT or metaSPAdes

DNA mode uses PenguiN (`penguin guided_nuclassemble`) by default. Add `--assembler megahit` or `--assembler metaspades` to use MEGAHIT or metaSPAdes. With `--assembler auto`, a pool of more than 50 million read pairs (`--large-pool-reads`) goes to MEGAHIT; `--large-pool-reads 0` keeps PenguiN.

* PenguiN (default for `--mode dna`)<br>
  Contigs protein-guided nucleotide contigs; recovers divergent viral and microbial coding regions well · Memory low · Speed fast · Input paired-end, single-end, or both
* MEGAHIT<br>
  Contigs coding and non-coding DNA alike; somewhat more fragmented · Memory very low · Speed fast · Input paired-end, single-end, or both
* metaSPAdes<br>
  Contigs usually longer; handles mixtures of related strains better · Memory high · Speed several times slower · Input one paired-end library only

Longer contigs are easier to identify, so metaSPAdes can reduce the `unclassified` and `not assembled` shares. The goal here is the share of reads in each group, not finished genomes, so PenguiN or MEGAHIT is usually enough. Memory is the main limit for metaSPAdes, especially with `--subsample all`.

## Settings file

All settings of `run`, including the thresholds of each check, can be kept in a YAML file:

```console
unclassified-meta config > my_config.yaml
# edit my_config.yaml
unclassified-meta run -c my_config.yaml --input-dir reads -o results
```

The thresholds of the checks below can only be changed there (section `thresholds:`). Their defaults:

| Check | Rule |
|---|---|
| rRNA, organelle | at least 85 % identity over at least 50 % of the contig |
| host | at least 50 % of the contig aligned (`minimap2 -x asm20`) |
| virus, genomes | BLASTN alignment of at least 100 bp, E-value at most 1e-10 |
| virus proteins, plant proteins | DIAMOND blastx, E-value at most 1e-10 |
| Centrifuger index (optional) | hit length of at least 60, at most 5 assignments per contig (`-k 5`) |

`priority:` sets the order of the checks; the default is `rrna, organelle, host, virus, centrifuger, kraken2, microbial_organelle, its, euk_markers, protein`. A check without a reference is skipped. With `--its-fasta` or `--euk-markers`, `marker_cross_check.tsv` lists for each contig the category it received and what the ITS and marker hits say (`concordant`, `discordant`, `marker_only` or `no_marker_hit`).

## The five-stage pipeline: `full-pipeline`

`run` is the third of five stages. `full-pipeline` chains all of them, from raw FASTQ files to the statistics, and each stage is also a command of its own:

**1 `preprocess`**

- Command — `preprocess`
- What it does — read trimming (fastp); RNA: rRNA removal (BBDuk, SortMeRNA) and host removal (STAR); DNA: host removal (Bowtie 2 `--local`)
- Output folder of `full-pipeline` — `01_preprocess/`

**2 `classify`**

- Command — `classify-reads`
- What it does — Centrifuger classifies every read against a core index
- Output folder of `full-pipeline` — `02_classify/`

**3 `assemble`**

- Command — `run`
- What it does — unclassified reads, assembly, contig categories, read counts per contig
- Output folder of `full-pipeline` — `03_run/`

**4 `panel`**

- Command — `panel-build`, `panel-quant`, `panel-taxonomy`, `taxa-table` (and `contig-bin`, optional)
- What it does — panel of the contigs found, counts of every sample, merged with the classifier's taxa at each rank
- Output folder of `full-pipeline` — `04_panel/`, `04_quant_em/`, `04_ptx/`, `04_taxa_{G,S}_{lca,em}/`

**5 `stats`**

- Command — `taxa-uncertainty`, `bleed-floor`, `detection`, `da`, `da-robustness`
- What it does — read bootstrap, leakage floor, detection evidence, ANCOM-BC2, robustness
- Output folder of `full-pipeline` — `05_taxa_{G,S}_unc/`, `05_bleed_{G,S}*/`, `05_detection_{G,S}/`, `05_da_{G,S}_em_sz/`, `05_rob_{G,S}/`

The first column is the name used by `--from-stage` and `--to-stage`. Write a settings template for your kind of sample, fill in the references, the Centrifuger index with its `nodes.dmp` and `names.dmp`, and the metadata, then run:

```console
# 1. a template for the domain: plant, human, animal or environment
unclassified-meta config --full --domain human > full_pipeline_human.yaml

# 2. all five stages from raw reads
unclassified-meta full-pipeline -c full_pipeline_human.yaml --samples raw_samples.tsv -o full_out

# 3. samples without a host (soil, water, mock community): no host genome is needed
unclassified-meta config --full --domain environment > full_pipeline_env.yaml
unclassified-meta full-pipeline -c full_pipeline_env.yaml --domain environment --mode dna \
  --samples env_samples.tsv -o env_out

# 4. start from reads that are already cleaned
unclassified-meta full-pipeline -c full_pipeline_human.yaml --samples clean_samples.tsv \
  --from-stage classify --to-stage stats -o full_out
```

**`plant` (default)**

* Host required — yes
* Excluded lineages — `Viridiplantae,Metazoa`
* Use — plant metagenomes and metatranscriptomes

**`human`**

* Host required — yes
* Excluded lineages — `Metazoa`
* Use — human gut, tissue, clinical samples

**`animal`**

* Host required — yes
* Excluded lineages — `Metazoa`
* Use — animal and livestock microbiomes

**`environment`**

* Host required — no
* Excluded lineages — none
* Use — soil, water, wastewater, mock communities

`full-pipeline` runs `control-reads` and `control-summary` itself only with `classify.min_hitlen: auto` (or `--min-hitlen auto`), and `contig-bin` only with `panel.run_contig_bin: true`. `classify-audit` and `effective-abundance` are separate commands that you run on its output folders. Stage 5 needs `--metadata` and `--group` (or `stats.metadata` and `stats.group` in the file) and the R environment; `--skip-robustness` leaves `da-robustness` out. Stages 1 and 2 need programs that are not in `environment.yml`; see [How to install](How-to-install.md#optional-programs-for-stages-1-and-2).

The first two stages on their own:

```console
unclassified-meta preprocess --mode dna --samples raw.tsv --host-index host_bt2_prefix -t 16 -o 01_preprocess
unclassified-meta classify-reads --samples 01_preprocess/samplesheet.clean.tsv \
  --centrifuger-db cfr_core_nt -k 5 --min-hitlen 28 -t 16 -o 02_classify
```

`preprocess` writes `clean_reads/`, `samplesheet.clean.tsv` and `preprocess_summary.tsv`; `classify-reads` writes `reports/*.cfr.tsv`, `samplesheet.classified.tsv` (the input of `run`), `reports.tsv` (the input of `taxa-table --reports`) and `classify_summary.tsv`. The slides for all five stages start at [Algorithms in slides](Algorithms.md).

## Running on a cluster (Slurm)

```console
#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
eval "$(micromamba shell hook --shell bash)"
micromamba activate unclassified_meta
unclassified-meta run --samples samples.tsv --refs /path/refs --host myhost=/path/host_genome.fa \
    --mode rna -t 16 --memory 60 -o results
```

Set `--memory` a little below the memory you request from Slurm, and add the partition and account lines your cluster needs. For a sense of scale: three samples of 200,000 read pairs each, with the full references and a 1 Gb host genome, took 3 minutes with a peak of 6.0 GB.

Next: [Outputs explained](Outputs-explained.md).
