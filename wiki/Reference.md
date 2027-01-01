# Command reference

[Home](Home.md) · [Quick start](Quick-start.md) · [Benchmarks](Benchmarks.md)

## Contents

1. [How it works (diagram)](#1-how-it-works)
2. [Install (step by step, from micromamba)](#2-install-step-by-step)
3. [Download the references](#3-references-required)
4. [Prepare your input](#4-prepare-your-input)
5. [Run](#5-run)
6. [All options, with examples](#6-all-options)
7. [Worked example](#7-worked-example)
8. [Output files, one by one](#8-output-files)
9. [Memory, time and disk](#9-memory-time-and-disk)
10. [Differential abundance of selected microbial taxa (panel workflow)](#10-differential-abundance-of-selected-microbial-taxa-panel-workflow)
    (with [repeated measures](#repeated-measures---rand-formula) and
    [the classifier's taxa in the same table](#adding-the-classifiers-taxa-taxa-table),
    [reads that fit several taxa](#reads-that-fit-several-taxa-em-and-multiple-imputation),
    [zeros and the evidence behind them](#zeros-with-em-counts-detection),
    [reads leaked from other libraries](#reads-leaked-from-other-libraries-bleed-floor) and
    [one organism, one feature](#one-organism-one-feature-panel-taxonomy))
11. [Checking classifier thresholds with reversed control reads](#11-checking-classifier-thresholds-with-reversed-control-reads)
12. [End-to-end 5-stage pipeline (`full-pipeline`, `preprocess`, `classify-reads`)](#12-end-to-end-5-stage-pipeline-full-pipeline-preprocess-classify-reads)
13. [Troubleshooting / FAQ](#13-troubleshooting--faq)
14. [Tools and citations](#14-tools-and-citations)
15. [Acknowledgements](#15-acknowledgements)

Also: [optional Rust helpers](#optional-rust-helpers).

---

## 1. How it works

RNA: rnaSPAdes / DNA: PenguiN for standard pools, with an automatic switch to MEGAHIT above 50 million DNA fragments.

![Assembly and classification](figures/alg05_assemble_classify_contigs/alg05_assemble_classify_contigs.png)

*(The diagram above shows Stage 3 (`unclassified-meta run`), which explains the reads a classifier left unclassified. For the complete 5-stage raw-FASTQ-to-differential-abundance workflow diagram, including `preprocess`, `classify-reads`, `contig-bin`, `panel-build`, `joint-em`, `effective-abundance`, and `da-robustness`, see [Section 12](#12-end-to-end-5-stage-pipeline-full-pipeline-preprocess-classify-reads).)*

Unclassified fragments from all samples are assembled into contigs. Longer sequences can match a reference even when individual reads were too short for classification. Aligning each library back to the contigs gives the category counts for that sample.

**Why a fixed order?** A contig gets the label of the first check it passes. The host genome is checked
before the viral references, so a contig that passes the host check receives a host label.

**Which steps use BLAST and DIAMOND?** BLAST+ and DIAMOND are installed by the environment
(`environment.yml`):

**rRNA**

Program **BLASTN** (`--blast-task auto`: `dc-megablast`, or `megablast` when DB >= 2 GB or query >= 150 MB) · Against domain rRNA (`plant_rrna.fasta`, `metazoa_rrna.fasta`, or `eukaryote_rrna.fasta` from SILVA + Rfam 5.8S)

**organelle (optional)**

Program **BLASTN** (`auto`) · Against host / dietary plastid and mitochondrial genomes (`--organelle` or `--organelle-species`)

**host**

Program **minimap2** (`-x asm20`) · Against your host genome(s)

**virus**

Program **BLASTN** (`auto`, >= 100 bp, E <= 1e-10) **and DIAMOND blastx** (E <= 1e-10; switches `--sensitive` to fast mode above 200 MB query) · Against RefSeq viral genomes; RefSeq viral proteins

**virus, custom (optional)**

Program **BLASTN**, plus **TBLASTX** with `--tblastx` · Against your small virus FASTA (`--extra-virus-fasta`)

**viroid / small circular RNA (optional)**

Program **BLASTN** (`-task blastn`, >= 80 bp) · Against curated viroid / circular small-RNA nucleotide FASTA (`--viroid`)

**microbial contig taxonomy**

Program **Centrifuger** (hit length >= 60), then **Kraken2** (`sdust`/`dustmasker` low-complexity masking to `N`, `--minimum-hit-groups 3`) · Against index containing the target groups (`--centrifuger-db` / `--kraken2-db`) and its matching taxonomy

**microbial organelle & eukaryotic markers (optional)**

Program **BLASTN** (`auto`, top-5 % bitscore `OX=<taxid>` LCA) · Against Fungal/Protist RefSeq organelles (`--microbial-organelle`), UNITE ITS (`--its-fasta`), EukDetect2 single-copy markers (`--euk-markers`; also writes `tables/marker_cross_check.tsv`)

**cellular protein**

Program **DIAMOND blastx** (E <= 1e-10; optional `--protein-ox-taxonomy` top-5 % bitscore `OX=<taxid>` LCA) · Against Swiss-Prot Viridiplantae (+ `--host-proteome`), or a balanced multi-domain protein database (`--protein`, `--extra-protein`)

TBLASTX is not run against all RefSeq viral genomes because it is far too slow for thousands of contigs;
DIAMOND blastx against the viral proteins finds the divergent viruses instead.

---

## 2. Install, step by step

Use Bash on x86-64 Linux or WSL2. Allow about 10 GB for the core software and references
and at least 16 GB RAM for the example. Budget separately for real reads, the R environment
and any classifier index. On WSL2 keep environments and the package cache on the Linux filesystem.

**1. Get micromamba and Git.** If `git --version` and `micromamba --version` already work,
skip this block and keep your existing root prefix. On a new Ubuntu or Debian machine, install the prerequisites
and the [micromamba binary](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html)
as follows. On a shared cluster, use the site's Git and micromamba if available.

```bash
sudo apt-get update
sudo apt-get install -y git curl bzip2 ca-certificates wget
mkdir -p "$HOME/.local/bin"
curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest \
  | tar -xj -C "$HOME/.local" bin/micromamba
export PATH="$HOME/.local/bin:$PATH"
micromamba --version
```

**2. Clone the development repository.** Keep the directory in place after installation.

```bash
git clone https://github.com/wyim-pgl/unclassified_meta.git
cd unclassified_meta
git rev-parse --short HEAD
eval "$(micromamba shell hook -s bash)"
micromamba create -y -f environment.yml
micromamba activate unclassified_meta
python -m pip install -e .
unclassified-meta --version
unclassified-meta --help
```

In a new terminal, restore `PATH` if needed, run the shell hook and activate the same
environment. To run without activation, use `micromamba run -n unclassified_meta unclassified-meta --help`.
Keep the commit ID with the analysis. The version string alone cannot identify a checkout.

**3. Try the example before downloading references.** Run from the repository root.
The generator creates all inputs locally. The example uses four threads and an 8 GB assembler setting.

```bash
python tests/make_synthetic.py example
unclassified-meta detect --input-dir example/reads -o example_detect
unclassified-meta run --input-dir example/reads --refs example/refs --host testhost=example/host.fa \
  --mode rna -t 4 --memory 8 --subsample all -o example_out
test -s example_out/report.html && cat example_out/tables/input_summary.tsv
```

The `unclassified_reads` column should contain **6,030**, **5,846** and **5,630** for
S1, S2 and S3. Open `example_out/report.html`. For automated RNA and DNA checks run
`python -m pytest -q -rs tests/test_e2e.py`. Check for skipped tests if required tools are missing.

**4. Add only the packages your workflow uses.**

* Detection, extraction, assembly, read counting and panel construction<br>
  [environment.yml](../environment.yml) supplies Python 3.11, the Python libraries and command-line tools.
* Read existing Kraken2, Centrifuge or Centrifuger output<br>
  The core installation reads the files directly.
* Run Centrifuger yourself or use `--centrifuger-db`<br>
  `micromamba install -n unclassified_meta -c conda-forge -c bioconda centrifuger=1.2.0` and supply a matching index and taxonomy.
* Differential abundance and robustness<br>
  Use the R environment below for ANCOM-BC2, ALDEx2 and LinDA.
* Static Sankey PNGs alongside interactive HTML<br>
  Optional, in the Python environment run `python -m pip install kaleido==0.2.1`.
* Raw FASTQ through `full-pipeline`<br>
  `micromamba install -n unclassified_meta -c conda-forge -c bioconda fastp bbmap bioconda::sortmerna=4.3.6=h9ee0642_0 star=2.7.11b centrifuger=1.2.0`. See the [stage checklist](Run-guide.md).
* Fourth statistical method or compiled helpers<br>
  [MaAsLin 3](#maaslin-3-fourth-method) and [Rust](#optional-rust-helpers) are optional.

For statistics, create [environment-r.yml](../environment-r.yml) once. Keep the Python environment
active. Repeat the `export` in each new shell or batch job that runs statistics.

```bash
micromamba create -y -f environment-r.yml
export UNCLASSIFIED_META_RSCRIPT="$(micromamba run -n unclassified_meta_r which Rscript)"
"$UNCLASSIFIED_META_RSCRIPT" --vanilla -e 'print(sapply(c("ANCOMBC","ALDEx2","MicrobiomeStat"), function(p) as.character(packageVersion(p))))'
```

Expect ANCOMBC 2.14.0, ALDEx2 1.42.0 and MicrobiomeStat 1.4.
See [installation and troubleshooting](How-to-install.md) for dependency versions,
cluster setup and checks.

---

## 3. References (required)

For the plant/virome workflow, download and index the viral, rRNA and plant-protein references:

```bash
unclassified-meta download-refs --outdir refs --threads 8
```

It writes this layout (you then pass `--refs refs` to `run`):

```
refs/
  viral/refseq_viral.fna            RefSeq viral genomes  (+ BLAST index files refseq_viral.fna.n*)
  viral/refseq_viral_protein.dmnd   RefSeq viral proteins, DIAMOND database
  rrna/plant_rrna.fasta             plant nuclear/organellar rRNA (+ BLAST index files)
  rrna/metazoa_rrna.fasta           metazoan nuclear/mitochondrial rRNA (+ BLAST index files)
  rrna/eukaryote_rrna.fasta         all-eukaryote nuclear/organellar rRNA (+ BLAST index files)
  protein/sprot_viridiplantae.dmnd  Swiss-Prot plant proteins, DIAMOND database
  REFS_VERSION.tsv                  what was downloaded, from where, when, sizes, sequence counts
```

When `--refs` is passed to `run` or configured in `full-pipeline`, `--domain` picks the matching rRNA set automatically (`plant` uses `plant_rrna.fasta`, `human` and `animal` use `metazoa_rrna.fasta`, and `environment` uses `eukaryote_rrna.fasta`, falling back to `plant_rrna.fasta` in older reference folders).

**Organelle genomes (optional).** `download-refs --only organelle --taxonomy tax/` fetches the RefSeq
mitochondrion and plastid releases (or splits your own files given with `--organelle-fasta`) and sorts them by
lineage with `nodes.dmp` and `names.dmp`:

```
refs/organelle/
  host_dietary_organelle.fna        animal and plant organelles (host or food)
  viridiplantae_organelle.fna       plant organelles (used by --domain plant)
  metazoa_mitochondrion.fna         animal mitochondria
  human_mitochondrion.fna           human mitochondrion
  microbial_organelle_ox.fna        fungal and protist organelles, headers tagged OX=<taxid>
  models/<species>_organelle.fna    one file per model species (see --organelle-species)
```

Fungal and protist organelles are kept apart from host organelles so that a contig matching them is called
fungus or protist, not removed as host. `--organelle-species` takes these keys (comma-separated or repeated):
`human`, `mouse`, `rat`, `macaque`, `pig`, `cattle`, `sheep`, `dog`, `chicken`, `xenopus`, `zebrafish`,
`drosophila`, `celegans`, `honeybee`, `mosquito`, `arabidopsis`, `rice`, `maize`, `wheat`, `tomato`, `tobacco`,
`soybean`, `medicago`, `poplar`, `physcomitrium`, `chlamydomonas`, `yeast`, `fission_yeast`, `neurospora`,
`aspergillus_nidulans`, `candida`, `dictyostelium` (scientific names such as `homo_sapiens` also work).

For host samples, supply the host genome with `--host NAME=genome.fa`. For host-free mock or environmental samples use `--domain environment`.

### Organelle references and 32 model-species presets

Host and dietary plastid or mitochondrial DNA should be removed as decoys, whereas fungal and protist mitochondrial contigs belong to recoverable microbes. Build the split RefSeq organelle bundle once:

```bash
unclassified-meta download-refs --outdir refs --only organelle --taxonomy /path/to/taxdump -t 8
```

This writes `refs/organelle/` with:

* **Tier 1 (host and dietary depletion):** `human_mitochondrion.fna`, `mouse_mitochondrion.fna`, `metazoa_mitochondrion.fna`, `viridiplantae_organelle.fna`, and `host_dietary_organelle.fna` (BLAST indexes are built during `download-refs`; `preprocess` builds and caches Bowtie 2 indexes automatically when used in Stage 1).
* **Tier 2 (microbial recovery):** `microbial_organelle_ox.fna`, holding Fungal and Protist RefSeq organelle genomes annotated with `OX=<taxid>` headers for Stage 3 taxonomic assignment (`--microbial-organelle`).
* **32 model-species presets (`organelle/models/<species>_organelle.fna`, listed in `organelle/MODEL_SPECIES.tsv`):** `human`, `mouse`, `rat`, `macaque`, `pig`, `cattle`, `sheep`, `dog`, `chicken`, `xenopus`, `zebrafish`, `drosophila`, `celegans`, `honeybee`, `mosquito`, `arabidopsis`, `rice`, `maize`, `wheat`, `tomato`, `tobacco`, `soybean`, `medicago`, `poplar`, `physcomitrium`, `chlamydomonas`, `yeast` (*S. cerevisiae*), `fission_yeast` (*S. pombe*), `neurospora`, `aspergillus_nidulans`, `candida`, and `dictyostelium`. Circular organelle records include origin-spanning junction sequences so reads and contigs crossing position 1 align linearly. Pass `--organelle-species human,mouse` (or `--organelle-species yeast`) to `preprocess`, `run`, or `full-pipeline` together with `--refs refs`.

### Recover bacteria, archaea and protists from initially unclassified reads

Use a Centrifuger index containing the target groups and its matching taxonomy. A standalone `run` with an active Centrifuger or Kraken2 contig index can use that index alone. Supply rRNA, viral or protein references for additional evidence when available. For example, this full pipeline starts at read classification and finishes with a count table for a host-free shotgun sample:

```bash
unclassified-meta full-pipeline --domain environment --mode dna --input-dir reads \
  --from-stage classify --to-stage panel --core-centrifuger-db db/core \
  --nodes tax/nodes.dmp --names tax/names.dmp \
  --contig-centrifuger-db db/expanded --ranks S -o recovered
```

The first pass uses `db/core`. Reads without an assignment or below the read threshold enter assembly. The assembled contigs are classified against `db/expanded`. With no contig override the pipeline reuses the core index. For separate core and supplemental indexes, pass `--contig-centrifuger-db db/core --contig-centrifuger-db db/additional`. These indexes must share a taxonomy snapshot. In older full-pipeline YAML files, change `assemble.references.centrifuger_db: []` to `null` for core-index reuse. An explicit empty list disables this layer. For a contig index with a different taxonomy, set `assemble.references.centrifuger_taxonomy` to its own directory or its `{nodes, names}` paths.

In `03_run/tables/contig_category.tsv`, inspect `category`, `best_hit` (the classifier taxID) and `best_hit_title`. Bacterial and archaeal calls map to the Bacteria and Archaea branches of the taxonomy. The `protozoa` category covers recognized protist lineages such as SAR, Amoebozoa and Discoba. A hit resolved only to Eukaryota stays `other_eukaryote`. Contigs without supporting hits stay `unclassified`. The sample counts for recovered features are in `04_quant_em/counts.tsv`, with whole uniquely assigned fragments in `04_quant_em/unique_counts.tsv`. The combined table is `04_taxa_S_em/merged/counts.tsv`. A contig feature with an assignment only in the expanded index keeps its panel ID and label when the core index cannot place it at species rank.

For an optional human host decoy, use `download-refs --only human` for the official T2T genome, or add
`--human-fasta PATH` for a local FASTA. Both use the historical file `human/human_t2t_chm13v2.fna`
and version-table key `human_t2t_chm13v2` so existing host configurations, automatic discovery and
`seal-refs` continue to find the active decoy when switching sources. The name identifies that slot.
For a download generation, check `human/MANIFEST.json`: `source_mode=ncbi` records the official
accession; `source_mode=local_fasta` records the supplied filename and digest. Legacy seals without
source mode cannot authenticate an official origin. Requesting the official genome reports this before
replacing that legacy reference.

### Download links (all checked on 2026-11-17)

* [RefSeq viral genomes](https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/)<br>
  `viral.*.1.genomic.fna.gz` (currently `viral.1.1.genomic.fna.gz`) · 178 MB · 709 MB (FASTA 593 MB, 19,641 genomes + BLAST index) · virus layer, BLASTN
* RefSeq viral proteins<br>
  `viral.*.protein.faa.gz` (currently `viral.1.protein.faa.gz`) · 107 MB · 447 MB (FASTA 229 MB, 722,823 proteins + DIAMOND db 239 MB) · virus layer, DIAMOND blastx
* [SILVA 138.2 SSU](https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/)<br>
  `SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz` · 201 MB · rRNA total 71 MB (FASTA 53 MB, 37,663 sequences + BLAST index) · rRNA layer, BLASTN
* SILVA 138.2 LSU<br>
  `SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz` · 71 MB · (in rRNA total) · rRNA layer, BLASTN
* [Rfam 5.8S rRNA](https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/fasta_files/RF00002.fa.gz)<br>
  `RF00002.fa.gz` · 0.8 MB · (in rRNA total) · rRNA layer, BLASTN
* [Swiss-Prot Viridiplantae](https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=%28reviewed%3Atrue%29%20AND%20%28taxonomy_id%3A33090%29)<br>
  streamed FASTA (42,110 proteins on 2026-11-17) · 10 MB · 41 MB (FASTA 21 MB + DIAMOND db 21 MB) · protein layer, DIAMOND blastx
* [*optional* Kraken2 database](https://benlangmead.github.io/aws-indexes/k2)<br>
  e.g. Viral 0.5 GB archive / 0.6 GB index; Standard-8 5.5 / 7.5 GB; PlusPF 89.7 / 116.1 GB; Standard 84.6 / 109.4 GB (release 10/22/2026) · see left · see left · kraken2 layer

**Total disk for the required references: 1.3 GB after preparation; about 0.53 GB is downloaded, and about 1.8 GB is used at the peak while the downloaded `.gz` files still exist** (measured with `du -sh refs/` on
2026-11-17 on a Linux HPC login node; the full `download-refs` run took 2 min and 0.3 GB of memory there, RefSeq release 238). RefSeq viral grows with every release, so expect these numbers to
increase slowly. Downloaded `.gz` files are deleted after preparation unless you add `--keep-sources`.
`download-refs` prints the expected download and disk size first and warns when the folder does not have
enough free space. Typical download time: 5-20 minutes, depending on the network.

The rRNA set keeps only SILVA records whose taxonomy contains `;Chloroplastida;` (green-plant nuclear
18S/28S), `;Chloroplast;` (plastid 16S/23S) or `;Mitochondria;` (mitochondrial rRNA), plus all Rfam 5.8S
sequences, with U converted to T. Bacterial, fungal and animal rRNA is deliberately *not* included, so
those contigs stay available for the virus, Kraken2 and protein checks.

### Manual download (if you prefer, or if the machine running the pipeline has no internet)

```bash
mkdir -p refs/viral refs/rrna refs/protein && cd refs
# RefSeq viral (list the folder first; the number of viral.N files can grow)
curl -s https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/ | grep -o 'viral\.[0-9]*\.1\.genomic\.fna\.gz\|viral\.[0-9]*\.protein\.faa\.gz' | sort -u
wget https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.1.genomic.fna.gz
wget https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.protein.faa.gz
zcat viral.*.1.genomic.fna.gz > viral/refseq_viral.fna
zcat viral.*.protein.faa.gz > viral/refseq_viral_protein.faa
makeblastdb -in viral/refseq_viral.fna -dbtype nucl -out viral/refseq_viral.fna
diamond makedb --in viral/refseq_viral_protein.faa -d viral/refseq_viral_protein
# SILVA 138.2 + Rfam 5.8S (on a cluster: download on the LOGIN node; compute nodes may not reach arb-silva.de)
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz
wget https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/fasta_files/RF00002.fa.gz
# ... filtering is easiest with the tool itself, which reuses the files already present:
#     unclassified-meta download-refs --outdir refs --only rrna --keep-sources
# Swiss-Prot Viridiplantae
wget -O sprot_viridiplantae.faa.gz 'https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=%28reviewed%3Atrue%29%20AND%20%28taxonomy_id%3A33090%29'
zcat sprot_viridiplantae.faa.gz > protein/sprot_viridiplantae.faa
diamond makedb --in protein/sprot_viridiplantae.faa -d protein/sprot_viridiplantae
```

A folder prepared by hand like this (or copied from another machine) has no manifest yet, and `run` refuses
reference folders without one. Adopt it once; this checks that every expected FASTA holds sequences, builds
missing BLAST / DIAMOND databases, writes `MANIFEST.json` in `viral/`, `rrna/` and `protein/`, and records the
versions you give (the others are written as `unknown`):

```bash
# use the release numbers of the files you downloaded (RefSeq: the RELEASE_NUMBER file of the release folder)
unclassified-meta seal-refs refs --version refseq_viral_genomic=RELEASE --version refseq_viral_protein=RELEASE \
    --version plant_rrna=SILVA_138.2
```

Expected layout: `viral/refseq_viral.fna` plus `viral/refseq_viral_protein.dmnd` (or the `.faa` to build it
from), `rrna/plant_rrna.fasta`, and `protein/sprot_viridiplantae.dmnd` (or `.faa`). Run `seal-refs` again after
replacing any file in the folder.

Equivalent single command: `unclassified-meta download-refs --outdir refs`. To see what would be
downloaded without downloading: `unclassified-meta download-refs --outdir refs --dry-run`.
Downloaded parts are cached in `*/src/` (with `--keep-sources`) together with a small record of the URL and
release they came from; a part from another release (or, for sources without a release number, from another
day) is fetched again, and SILVA files are checked against the MD5 that SILVA publishes next to them.

### Reusing references you already have

* An existing plant rRNA FASTA (for example the SortMeRNA plant rRNA set):
  `unclassified-meta download-refs --outdir refs --rrna-fasta /path/plant_rrna.fasta`
* Any file can be given directly to `run` instead of `--refs`: `--rrna`, `--virus`, `--virus-protein`,
  `--protein` (FASTA or a DIAMOND `.dmnd`). BLAST indexes are built automatically when missing.
* Download only some sets: `--only viral rrna protein` (any subset).

---

## 4. Prepare your input

You need, for each sample:

* the reads: paired-end `R1` + `R2` FASTQ (gzipped or not), or one single-end FASTQ, **and**
* optionally the classifier's **per-read output** (not the summary report):
  * Kraken2: the file written by `kraken2 --output FILE` (lines start with `C` or `U`),
  * Centrifuge: `-S sample.centrifuge`. For Centrifuger, redirect standard output to `sample.cfr`. Both tables start with `readID seqID taxID score ...`.

If you have no classifier output, give reads that are already unclassified (for example Kraken2
`--unclassified-out` files, or reads that did not map to the host); every read is then treated as unclassified.

### Option A — a folder (simplest, no sample sheet)

Put everything in one folder with matching names:

```
reads/
  leaf1_R1.fastq.gz   leaf1_R2.fastq.gz   leaf1.kraken2        # paired + Kraken2 output
  leaf2_1.fq.gz       leaf2_2.fq.gz       leaf2.centrifuge     # paired + Centrifuge output
  root1.fastq.gz                          root1.cfr            # single-end + Centrifuger output
  soil1_R1.fastq.gz   soil1_R2.fastq.gz                        # no classifier output: all reads used
```

Recognised read names: `NAME_R1/_R2`, `NAME_1/_2`, `NAME.R1/.R2`, `NAME_R1_001` (Illumina), with
`.fastq`, `.fq`, `.fastq.gz` or `.fq.gz`. Recognised classifier outputs: `NAME.kraken`, `NAME.kraken2`,
`NAME.kraken.out`, `NAME.kraken2.out`, `NAME.k2` (Kraken2); `NAME.centrifuge`, `NAME.centrifuge.out`
(Centrifuge); `NAME.cfr`, `NAME.centrifuger`, `NAME.centrifuger.out` (Centrifuger). Kraken/Centrifuge
*report* files (percentage summaries) are recognised and ignored.

Check what was detected before running:

```bash
unclassified-meta detect --input-dir reads -o results
# prints one line per sample and writes results/samplesheet.detected.tsv
```

### Option B — a sample sheet

A tab-separated file with a header. `r2`, `classifier_output` and `classifier` may be `.` or empty.
Relative paths are relative to the sheet's folder.

```
sample	r1	r2	classifier_output	classifier
leaf1	reads/leaf1_R1.fastq.gz	reads/leaf1_R2.fastq.gz	reads/leaf1.kraken2	kraken2
leaf2	reads/leaf2_1.fq.gz	reads/leaf2_2.fq.gz	reads/leaf2.centrifuge	centrifuge
root1	reads/root1.fastq.gz	.	reads/root1.cfr	centrifuger
soil1	reads/soil1_R1.fastq.gz	reads/soil1_R2.fastq.gz	.	none
```

Sample names may contain letters, digits, `.`, `_` and `-`.

---

## 5. Run

<!-- readme-test: quickstart -->
```bash
micromamba activate unclassified_meta

# RNA-seq, references from download-refs, one host genome
unclassified-meta run --input-dir reads --refs refs --host cactus=genome.fa \
    --mode rna --threads 16 --memory 64 -o results

# Only extract the unclassified reads (no assembly)
unclassified-meta extract --input-dir reads -o extracted
```

A run that stops (time limit, power cut) can simply be started again with the same command: finished
steps are skipped (markers in `results/work/.done/`). Use a fresh output directory for a complete rerun. A step is
also redone on its own when its inputs or settings changed (for example another `--subsample`), together
with every step that depends on it.

**Slurm example**

```bash
#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
eval "$(micromamba shell hook --shell bash)"
micromamba activate unclassified_meta
unclassified-meta run --samples samples.tsv --refs /path/refs --host cactus=/path/genome.fa \
    --mode rna -t 16 --memory 60 -o results
```

---

### Safety model

What the program guarantees:

* **No input is ever modified.** Before its first write (the log file and the sample sheet included), every
  command checks that its output folder holds no input (not even through a symbolic or hard link), lies inside no
  input folder, and contains none of its inputs. Each file is written under a unique temporary name and renamed
  into place, so a link at an output path is replaced, never followed.
* **Interrupted or concurrent runs never publish mixed outputs.** A command locks its output folder; a second
  command on the same folder stops at once ("another run is using this folder"). An output folder must hold
  no symbolic links and no files with a second hard link (the output folder itself may be a link, e.g. to a
  scratch file system), and the log is opened without following links. Indirect inputs (reports listed in a
  report sheet, references a panel inherits from its run, FASTQs listed in a sample sheet) are checked too. A producing step marks its
  folder (`.unclassified_meta_generation`) and removes the old manifest before it changes anything, and writes
  the new manifest, with the checksum of every file, last. Cached steps are reused only when their recorded
  outputs still have the recorded checksums; changed contigs are classified and read back again.
* **Every consumer verifies its inputs.** panel-build checks the run's manifest and that every reference it
  uses has the content the run recorded; panel-quant checks the panel; taxa-table `--merge-panel` and `da` read
  only files listed in a verified manifest, and `da` and the merge read private copies whose checksums are
  checked again, so a table cannot change between the check and the read. The unclassified reads and
  `tables/input_summary.tsv` of `extract` / `run` are one sealed set, verified by panel-quant and
  control-reads. Tables made by hand are accepted by `da` only with
  `--unsealed-input` (and a warning).

Out of scope: editing files inside a sealed folder by hand while a command is reading it, and deliberately
swapping files or links for others between the check and the write (a malicious race).

## 6. All options

`unclassified-meta run` (everything can also be set in a YAML file with `-c config.yaml`; the command
line wins; `unclassified-meta config` prints all settings with their defaults).

* `--input-dir DIR`<br>
  detect samples from file names (section 4A)<br>
  Example `--input-dir reads`
* `--samples TSV`<br>
  use a sample sheet (section 4B); give this *or* `--input-dir`<br>
  Example `--samples samples.tsv`
* `-o, --outdir DIR`<br>
  output folder<br>
  Default `results` · Example `-o results_run1`
* `--mode rna|dna`<br>
  RNA-seq (default assembler rnaSPAdes) or DNA shotgun (default assembler PenguiN; auto-switches to MEGAHIT above `--large-pool-reads`)<br>
  Default `rna` · Example `--mode dna`
* `--domain`<br>
  domain preset (`plant`, `human`, `animal`, `environment`); selects domain rRNA/organelle defaults from `--refs` and makes `--host` optional for `environment`<br>
  Default `plant` · Example `--domain human`
* `--refs DIR`<br>
  folder made by `download-refs`; fills viral, domain rRNA, organelle and protein reference paths<br>
  Example `--refs refs`
* `--host NAME=FASTA`<br>
  host genome; repeat for more hosts, checked in the given order<br>
  Default **required** (not with `--domain environment`) · Example `--host cactus=Ococ.fa --host relative=Obas.fa`
* `--rrna FASTA`<br>
  domain rRNA FASTA<br>
  Default from `--refs` · Example `--rrna my_rrna.fa`
* `--virus FASTA`<br>
  virus genome FASTA (BLASTN)<br>
  Default from `--refs` · Example `--virus refseq_viral.fna`
* `--virus-protein DMND|FASTA`<br>
  virus proteins (DIAMOND blastx)<br>
  Default from `--refs` · Example `--virus-protein viral.dmnd`
* `--protein DMND|FASTA`<br>
  cellular proteins (DIAMOND blastx)<br>
  Default from `--refs` · Example `--protein sprot_plants.dmnd`
* `--extra-protein DMND|FASTA`<br>
  extra competitive protein database(s) added to the protein layer (repeatable)<br>
  Default none · Example `--extra-protein balanced.dmnd`
* `--protein-ox-taxonomy`<br>
  assign protein-layer contigs to `bacteria`/`archaea`/`fungi`/`protozoa` via top-5 % bitscore `OX=<taxid>` LCA (use a multi-domain competitive protein DB, not a single-kingdom subset)<br>
  Default off · Example `--protein-ox-taxonomy`
* `--protein-taxonomy DIR`<br>
  taxonomy folder (`nodes.dmp`, optional `merged.dmp`) for `OX=<taxid>` layers; defaults to `--centrifuger-taxonomy` or `--kraken2-db/taxonomy`<br>
  Default auto · Example `--protein-taxonomy tax`
* `--protein-min-cover F`<br>
  minimum query coverage fraction (0..1) for protein-layer calls<br>
  Default `0.0` · Example `--protein-min-cover 0.3`
* `--host-proteome FASTA`<br>
  your host's proteins, added to the protein check<br>
  Default none · Example `--host-proteome Ococ.pep.fa`
* `--organelle FASTA`<br>
  host / dietary plastid and mitochondrial genomes (BLASTN depletion)<br>
  Default from `--refs` (if built) · Example `--organelle cp_mt.fa`
* `--organelle-species LIST`<br>
  comma-separated or repeatable model-species organelle preset(s) from `--refs` (e.g. `human,mouse`, `yeast`, `arabidopsis`)<br>
  Default none · Example `--organelle-species human,mouse`
* `--microbial-organelle FASTA`<br>
  Fungal/Protist organelle FASTA with `OX=<taxid>` headers (recovers `fungi`/`protozoa`)<br>
  Default from `--refs` (if built) · Example `--microbial-organelle microbial_organelle_ox.fna`
* `--its-fasta FASTA`<br>
  UNITE eukaryote ITS FASTA with `OX=<taxid>` (classifies unbound ITS contigs and writes `tables/marker_cross_check.tsv`)<br>
  Default none · Example `--its-fasta unite_99_ox.fna`
* `--euk-markers FASTA`<br>
  EukDetect2 single-copy eukaryotic marker FASTA with `OX=<taxid>` (classifies and cross-checks eukaryotic contigs)<br>
  Default none · Example `--euk-markers eukdetect2_ox.fna`
* `--extra-virus-fasta FASTA`<br>
  a small virus set you trust (BLASTN; checked with RefSeq)<br>
  Default none · Example `--extra-virus-fasta cactus_viruses.fa`
* `--viroid FASTA`<br>
  curated viroid / circular small-RNA nucleotide FASTA (`-task blastn`, checked with RefSeq)<br>
  Default none · Example `--viroid viroids.fa`
* `--tblastx`<br>
  also TBLASTX against `--extra-virus-fasta` (slow; keep that file small)<br>
  Default off · Example `--tblastx`
* `--centrifuger-db PREFIX`<br>
  classify contigs with one or more Centrifuger index shards (repeatable)<br>
  Default none · Example `--centrifuger-db cfr_microbe`
* `--centrifuger-taxonomy DIR`<br>
  folder with `nodes.dmp` and `names.dmp` for `--centrifuger-db`<br>
  Default index inspect · Example `--centrifuger-taxonomy tax`
* `--centrifuger-min-hitlen N`<br>
  minimum hit length for Centrifuger contig classification (plus `--centrifuger-min-score`, `--centrifuger-hitk-factor`)<br>
  Default `60` · Example `--centrifuger-min-hitlen 60`
* `--kraken2-db DIR`<br>
  classify contigs with Kraken2 after low-complexity query DUST masking (`--no-kraken2-dust` disables masking)<br>
  Default none · Example `--kraken2-db k2_pluspf`
* `--kraken2-min-hit-groups N`<br>
  Kraken2 `--minimum-hit-groups` on contigs (plus `--kraken2-confidence F`, default `0.0`)<br>
  Default `3` · Example `--kraken2-min-hit-groups 3`
* `--subsample N|all`<br>
  reads (pairs) per sample used for assembly and counting<br>
  Default `1000000` · Example `--subsample 500000`, `--subsample all`
* `--seed N`<br>
  random seed of the subsampling<br>
  Default `11` · Example `--seed 42`
* `--memory GB`<br>
  memory for the assembler; also used for the memory warning<br>
  Default `32` · Example `--memory 120`
* `-t, --threads N`<br>
  CPU threads<br>
  Default `8` · Example `-t 32`
* `--assembler`<br>
  `auto` (rna: rnaspades; dna: penguin, or megahit above `--large-pool-reads`), `penguin`, `rnaspades`, `rnaviralspades`, `rnaspades+rnaviralspades`, `megahit`, `metaspades`<br>
  Default `auto` · Example `--assembler penguin`
* `--large-pool-reads N`<br>
  pooled unclassified DNA read pairs/reads above `N` switch `--assembler auto` from PenguiN to MEGAHIT (`0` disables)<br>
  Default `50000000` · Example `--large-pool-reads 50000000`
* `--blast-task TASK`<br>
  `auto` (`megablast` when reference DB >= 2 GB or query >= 150 MB, else `dc-megablast`; `viroid` always keeps `blastn`), `megablast`, `dc-megablast`, `blastn`<br>
  Default `auto` · Example `--blast-task auto`
* `--min-contig-len N`<br>
  shortest contig kept<br>
  Default `300` · Example `--min-contig-len 500`
* `--keep-work`<br>
  keep the pooled reads in `work/`<br>
  Default off
* `--min-score N`<br>
  Centrifuge / Centrifuger only: an assignment with a lower score counts as unclassified (see below)<br>
  Default `0` · Example `--min-score 49`
* `--min-hitlen N`<br>
  Centrifuge / Centrifuger only: an assignment with a shorter hit counts as unclassified. The default is `0` in `run`, `extract`, `taxa-table --per-read` and `panel-taxonomy`, but `25` in `classify-reads`, `classify-audit` and `full-pipeline`; give the same number to every step of one analysis<br>
  Default `0` · Example `--min-hitlen 22`

Thresholds (YAML only, `thresholds:` section): rRNA and organelle need >= 85 % identity over >= 50 % of
the contig; host needs >= 50 % of the contig aligned (`minimap2 -x asm20`); virus BLASTN needs an
alignment >= 100 bp with E <= 1e-10; microbial organelle needs >= 80 % identity, >= 150 bp aligned,
and >= 40 % of the contig; UNITE ITS needs >= 80 % identity over >= 150 bp; EukDetect2 markers need
>= 70 % identity over >= 150 bp; DIAMOND hits need E <= 1e-10. The check order is set by `priority:`
(default `rrna, organelle, host, virus, centrifuger, kraken2, microbial_organelle, its, euk_markers, protein`).
Keep `virus` ahead of bacterial indices so integrated prophages in bacterial reference genomes are not absorbed as `bacteria`, and keep nucleotide k-mer layers (`centrifuger`, `kraken2`) ahead of `protein`.

Other commands:

* `unclassified-meta extract --input-dir reads -o results [--min-score N] [--min-hitlen N]`<br>
  only write the unclassified reads per sample
* `unclassified-meta taxa-table --input-dir reports --suffix .kreport --report-format kraken2 --rank S -o taxa`<br>
  one-rank taxon x sample counts from Kraken-style reports, or with `--per-read` from Centrifuge(r) per-read output, for `da` (section 10)
* `unclassified-meta control-reads --input-dir reads -o control`<br>
  reversed control reads for a chance-hit test (section 11)
* `unclassified-meta verify-taxon --query hits.fa --target X=x.fa --competitor cp=chloroplast.fa -o verify`<br>
  BLASTN of reads or contigs called taxon X against X and its look-alikes (chloroplast, mitochondrion, close relatives); each query becomes `target_exclusive`, `target_preferred`, `ambiguous_tie`, `competitor_preferred`, `competitor_exclusive` or `unaligned` (bitscore margin `--min-bitscore-diff`, default 10). When `--max-target-seqs` cuts the hit list, no query is called exclusive
* `unclassified-meta control-summary control/S1_ctrl.cfr.tsv -o control_summary`<br>
  chance-hit rate per score / hit-length threshold (section 11)
* `unclassified-meta detect --input-dir reads`<br>
  show detected samples and write the sample sheet
* `unclassified-meta download-refs --outdir refs [--dry-run] [--only ...] [--rrna-fasta F]`<br>
  references
* `unclassified-meta seal-refs refs [--version NAME=VERSION ...]`<br>
  adopt a reference folder prepared by hand or copied from elsewhere (section 3)
* `unclassified-meta config > my_config.yaml`<br>
  write all settings with defaults, to edit

**Centrifuger thresholds (`--min-score`, `--min-hitlen`).** Centrifuge and Centrifuger write a score and a
hit length for every assignment. Short, low-scoring assignments are often chance hits, and
`centrifuger-quant --min-score N --min-length M` leaves them out of its report. Those reads must then not
vanish: give the **same two numbers** to `run` or `extract`, and every read whose assignments are all below
them is treated as unclassified and written to `unclassified_reads/` with the reads that had no hit at all.
A read with several lines (`-k` above 1) stays classified when at least one of its lines passes. The input
summary shows the split: `classified_reads` + `low_score_reads` + `no_hit_reads` = `total_reads`, and
`unclassified_reads` = `low_score_reads` + `no_hit_reads`. Kraken2 output has no score column, so the two
options stop with an error for Kraken2 samples (use `kraken2 --confidence` when classifying instead).
How to choose the numbers: section 11.

**Subsampling.** By default 1,000,000 read pairs per sample are used for assembly and counting, which
keeps memory and time modest and gives stable percentages (the percentages are then applied to all the
sample's unclassified reads in the bar chart panel B and the Sankey diagrams). Use `--subsample all` to
use every read, for example to recover rare organisms. The full set of unclassified reads is always saved
in `unclassified_reads/`, whatever the subsample.

**DNA: PenguiN, MEGAHIT or metaSPAdes?** DNA mode uses PenguiN (`penguin guided_nuclassemble`) by default for normal pools, and automatically switches `--assembler auto` to MEGAHIT when the pooled unclassified read set exceeds `--large-pool-reads` (default `50,000,000` read pairs/reads; set `--large-pool-reads 0` or `--assembler penguin` to force PenguiN at any pool size); pass `--assembler megahit` or `--assembler metaspades` to select MEGAHIT or metaSPAdes directly.

* PenguiN (default for `--mode dna`)<br>
  Contigs protein-guided nucleotide contigs; recovers divergent viral and microbial coding regions well · Memory low (warning model: 1.0 GB + 0.6 GB per million read pairs) · Speed fast · Input paired-end, single-end, or both (paired mates merged first via `penguin mergereads`)
* MEGAHIT (`--assembler megahit`)<br>
  Contigs general de Bruijn graph contigs (coding and non-coding); somewhat more fragmented · Memory very low (measured: 0.36 GB for 1 M read pairs; model: 0.5 GB + 0.5 GB per million) · Speed fast · Input paired-end, single-end, or both
* metaSPAdes (`--assembler metaspades`)<br>
  Contigs usually longer and more contiguous; handles mixtures of related strains well · Memory high; warning model: 8 GB + 5 GB per million read pairs · Speed several times slower · Input one paired-end library only; with single-end reads in the pool the run stops and asks for MEGAHIT

Points to weigh for this pipeline:

- PenguiN uses six-frame translation overlaps to guide nucleotide assembly, giving high sensitivity on divergent
  viral and microbial coding sequences while keeping memory low.
- MEGAHIT assembles non-coding and coding DNA alike with minimal memory; metaSPAdes produces longer contigs
  that can reduce the `unclassified` and `not assembled` shares when memory permits.
- The pipeline's goal is the share of reads in each class, not finished genomes. When contigs are at
  least 300 bp and the reads align back well, PenguiN or MEGAHIT is usually enough: in the cactus RNA-seq test
  only 4-5 % of the unclassified reads were not assembled.
- Unclassified reads from DNA metagenomes can be numerous, so memory is the main limit for metaSPAdes,
  especially with `--subsample all`. Keep the default subsample (1 M read pairs per sample) or raise
  `--memory` and watch the warning printed before assembly.

---

## 7. Worked example

The test data set in `tests/` is a small artificial example: a random "host" genome, two "viruses", a
"bacterium", a plant gene and an rRNA, with three samples (S1 paired + Kraken2, S2 paired + Centrifuge,
S3 single-end without classifier output).

```bash
python tests/make_synthetic.py example
unclassified-meta run --input-dir example/reads --refs example/refs --host testhost=example/host.fa \
    --mode rna -t 4 --memory 8 --subsample all -o example_out
```

Result (`example_out/tables/read_category_by_sample.tsv`, % of unclassified reads):

| Category (%) | S1 | S2 | S3 |
|---|---:|---:|---:|
| Host | 16.6 | 11.4 | 21.3 |
| Viral | 74.6 | 82.1 | 65.7 |
| Protein | 5.0 | 3.4 | 3.6 |
| rRNA | 3.3 | 2.6 | 1.8 |
| Unclassified contig | 0.5 | 0.5 | 3.0 |
| Not assembled | 0.0 | 0.0 | 4.7 |

S3 has no classifier output, so its "bacterial" reads stay in the unclassified pool; with no bacterial
reference given they end up as unclassified contigs or not assembled.

**Real data (2026-11-17).** Cactus (*O. cochenillifera*) RNA-seq read pairs that did not align to the
cactus genome (3 samples x 200,000 pairs) were classified with Kraken2 2.1.3 and the Standard-8 database
(k2_standard_08_GB_20261022): only 0.5-1.3 % were classified. `unclassified-meta run --mode rna` with the
cactus genome as host and the `download-refs` references then assigned **93.7-96.7 %** of the
unclassified pairs to viruses: 89.6 % of the unclassified pairs to one contig closest to a *Potexvirus* sp. genome
(NC_040842.1, 80.7 % nucleotide identity, so a related but different virus) and 5.8 % to Cactus
carlavirus 1 (89.0 % identity). Host 0.1-0.5 %, plant protein 0.2-1.0 %, not assembled 2.8-4.3 %. The
whole run took 2 min 53 s with a peak of 6.0 GB. Read pairs count even when only the second mate aligns.

The figures this run writes (`example_out/figures/`):

![bar chart, synthetic example](figures/example_read_categories/example_read_categories.png)

![Sankey, synthetic example](figures/example_sankey/example_sankey.png)

*Bar chart, panel A: each bar is one sample; colours show what its unclassified reads are, in % of the
unclassified reads. Panel B: the same, in % of all reads, with the reads the classifier already assigned
in dark grey. S3 has no classifier output, so panel B shows no dark grey for it.*

The same figures for the real cactus data:

![bar chart, cactus RNA-seq](figures/cactus_rnaseq_read_categories/cactus_rnaseq_read_categories.png)

![Sankey, cactus RNA-seq](figures/cactus_rnaseq_sankey/cactus_rnaseq_sankey.png)

Open `example_out/report.html` in a browser. Virus A is found by BLASTN (its genome is in the reference);
virus B has no similar genome in the reference, only a similar protein, and is found by DIAMOND blastx.

---

## 8. Output files

```
results/
  report.html                         one-page summary: tables, bar chart, links to the Sankey pages
  samplesheet.used.tsv                the samples as the pipeline understood them
  config.used.yaml                    every setting of this run (references, thresholds, subsample ...)
  unclassified_reads/                 the unclassified reads of every sample (all reads, not subsampled)
     S1_R1.fastq.gz, S1_R2.fastq.gz   paired samples
     S3.fastq.gz                      single-end samples
  tables/
     input_summary.tsv
     read_category_by_sample.tsv
     reference_by_sample.tsv
     contig_category.tsv
     contig_counts.tsv
     contig_names.tsv
     marker_cross_check.tsv          (when --its-fasta or --euk-markers is set: rows matching markers)
     resources.tsv
  figures/
     read_categories.png / .pdf / .svg
     sankey_all_samples.html (+ .png if kaleido is installed)
     sankey/<sample>.html (+ .png)
  contigs/contigs.fa                  the assembled contigs >= min length (names contig_000001 ...)
  logs/pipeline.log                   every command that was run, with times
  work/                               intermediate files (BLAST/DIAMOND results, read-back counts, assembly)
```

**`tables/input_summary.tsv`** — one row per sample: `total_reads` (reads, or read pairs, in the
classifier output), `classified_reads` (assigned by the classifier and passing `--min-score` /
`--min-hitlen`), `low_score_reads` (assigned, but only below those thresholds; 0 without thresholds),
`no_hit_reads` (not assigned at all), `unclassified_reads` (= `low_score_reads` + `no_hit_reads`: the reads
written to `unclassified_reads/` and explained by the pipeline), `reads_used` (after subsampling), `paired`,
`classifier`. `classified_reads` + `low_score_reads` + `no_hit_reads` always equals `total_reads`.

**`tables/read_category_by_sample.tsv`** — the main result. For each category (`host:NAME`, `virus`,
`rRNA`, `organelle`, `bacteria`/`fungi`/`human`/... from Centrifuger or Kraken2, `protein` = protein match,
`unclassified` = contig without any match, `not_assembled` = read that is not part of any contig):
`n_<category>` reads counted, `frac_<category>` fraction of the reads used (all fractions of a sample add
up to 1), `est_<category>` the fraction applied to all unclassified reads of the sample.

**`tables/reference_by_sample.tsv`** — which reference each contig matched best (`best_hit`,
`best_hit_title`, e.g. the virus name), with `n_contigs`, `reads_pooled`, `pct_of_reads_used_pooled`,
`blastn_identity`, `tblastx_identity`, `diamond_identity` and `minimap2_identity` (average % identity of the
matching contigs, weighted by reads, kept apart by method: BLASTN and minimap2 give nucleotide identity,
TBLASTX and DIAMOND amino-acid identity) and `pct_<sample>` for every sample. Low nucleotide identity (for
example 70-85 % for a virus) means a related but different strain or species.

**`tables/contig_category.tsv`** — one row per contig: `length`, `category`, `layer` (which check
assigned it), `method` (`blastn`, `blastn_extra`, `blastn_viroid`, `diamond_blastx`, `minimap2`, `kraken2` ...),
`best_hit`, `best_hit_title`, `identity`, `cover` (fraction of the contig aligned), plus reliability diagnostics
`circular_overlap_bp`, `circular_unit_len` (terminal direct overlap indicative of circular contigs),
`short_contig` (`length < 1000`), `protein_only` (`diamond_blastx`), and `reliability_note`. Unclassified contigs
showing terminal circularity with 120–600 nt unit length trigger a warning pointing to `--viroid`.

**`tables/contig_counts.tsv`** — raw read counts, contig x sample, from the read-back (not scaled, not
rounded). One read pair counts once: for the contig of mate 1, or of mate 2 when only mate 2 aligned.

**`tables/contig_names.tsv`** — new contig name, the assembler's original name, length.

**`tables/marker_cross_check.tsv`** — written when `--its-fasta` or `--euk-markers` matches at least one contig: records each matched contig's primary classification layer, UNITE ITS and/or EukDetect2 top-5 % `OX=` LCA taxon, and lineage agreement (`its_confirmed`, `euk_marker_confirmed`, or `marker_discordant:<category>`, mirrored in `contig_category.tsv` `reliability_note`).

**`tables/resources.tsv`** — the assembler's peak memory (`max_rss_gb`), run time (`wall`), the
estimate made beforehand (`estimated_gb`), the number of contigs kept, and the `classify_contigs` wall time.

**`figures/read_categories.png/.pdf/.svg`** — panel A: stacked bar per sample, % of unclassified reads in each
category; panel B (when classifier outputs were given): % of *all* reads, including those the classifier
had assigned.

**[Workflow DAG and file guide](Outputs-explained.md#dag)**. Open `report.html` in the run folder or `full_pipeline_report.html` at the pipeline root. The DAG shows which results feed later steps. [Trace a band from the pooled Sankey to sample S1](Outputs-explained.md#sankey).

**`figures/sankey_all_samples.html`, `figures/sankey/<sample>.html`** — interactive flow diagrams
(open in a browser; needs internet to load the plotting library): all reads → classified / unclassified
→ categories → the most common reference hits within each microbial category. A static PNG next to each HTML is written when the optional package `kaleido` is installed (`python -m pip install kaleido==0.2.1`); without it the run prints a note and keeps only the HTML.

---

## 9. Memory, time and disk

**Reading classifier output.** Every read ID of a per-read classifier file is kept in memory once, so that a
read whose lines appear in two separate places of the file is refused (it could otherwise be counted as
classified and extracted as unclassified at the same time), and the FASTQ is checked to hold exactly the
classifier's reads. Measured on a synthetic Centrifuger file of 15 million reads (1.09 GB, 2026-11-18): reading
it for `extract` peaked at 2.7 GB (71 s), `taxa-table --per-read` at 2.0 GB (56 s), i.e. about 130-180 bytes per
read. Plan roughly 2 GB per 10 million reads.

See [measured runtime and accuracy](Benchmarks.md) for the example data.

The assembler is the step that needs the most memory. Before assembling, the pipeline estimates the peak
memory from the number of pooled reads and prints a **WARNING** when the estimate exceeds `--memory` or
the free memory of the machine, with the subsample size that would fit.

**Measured peak memory and time** (`/usr/bin/time -v`, 16 threads, a Linux HPC node, 2026-11-17; input:
cactus RNA-seq read pairs without a genome alignment, mostly plant viruses):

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

The whole pipeline on 3 samples x 200,000 read pairs (600,000 pooled pairs, rnaSPAdes, the full RefSeq
viral / Swiss-Prot references and a 1 Gb host genome) took **3 min** with a peak of **6.0 GB**.

Assembler memory follows the number of *distinct* sequences (k-mers), not just the number of reads, so a
diverse soil or gut metagenome needs more than these virus-dominated reads. The warning therefore uses a
deliberately generous rule of thumb:

| Assembler | Estimated peak memory |
|---|---|
| rnaSPAdes (`--mode rna` default) | 5 GB + 3 GB per million pooled read pairs |
| PenguiN (`--mode dna` default) | 1.0 GB + 0.6 GB per million pooled read pairs |
| MEGAHIT (`--assembler megahit`) | 0.5 GB + 0.5 GB per million pooled read pairs |
| metaSPAdes (`--assembler metaspades`) | 8 GB + 5 GB per million pooled read pairs (not measured) |

Examples with the default 1,000,000 pairs per sample: 4 samples (4 M pairs) → rnaSPAdes about 17 GB,
PenguiN about 3.4 GB, MEGAHIT about 2.5 GB; 20 samples (20 M pairs) → rnaSPAdes about 65 GB (the pipeline warns when this is
more than `--memory`; lower `--subsample`, e.g. `--subsample 300000`, or use `--assembler megahit`).
The real peak is recorded in `tables/resources.tsv` after every run, so you can calibrate for your data.

Run time: BLASTN and DIAMOND against the references take minutes for a few thousand contigs; Bowtie 2
read-back takes about a minute per million read pairs with 16 threads.

Disk: the unclassified reads (about the size of the input FASTQ times the unclassified fraction), the
references (section 3), and `work/` (roughly 2-3 times the pooled reads during assembly; the pooled reads
are deleted at the end unless `--keep-work`).

---

<a id="10-differential-abundance-of-viruses--selected-taxa-panel-workflow"></a>

## 10. Differential abundance of selected microbial taxa (panel workflow)

**Question this answers.** "Is virus X more abundant in treated plants than in controls?" — for the viruses
(or other selected groups) that `unclassified-meta run` found in the unclassified reads.

**Why a separate workflow.** The percentages of `run` describe the unclassified reads, often from a
subsample. A statistical comparison between groups needs something stricter: every read of every sample
counted exactly once, by the same rule, against the same sequences. So we build a small reference "panel"
from the result of `run` and count the reads of every sample against it. The taxa the classifier did
assign (Kraken2 / Centrifuger reports) can be added to the same table at ONE taxonomic rank with
`taxa-table` (below); rows of different ranks overlap and are never added up.

![Panel construction](figures/alg07_panel_build/alg07_panel_build.png)

### Words used here

- **Feature**: one row of the count table; a virus (or other target) as far as the data can tell them
  apart. Features are named after the closest known reference genome:
  - `X` — the contigs match reference genome X at 95 % nucleotide identity or more.
  - `X-like` — they match X less closely. This is a relative of X, not X itself.
  - `X-like (protein only)` — no similar genome is known; only a protein of X is similar.
  - `unmatched sequence cluster N` — contigs without any match, grouped by sequence similarity
    (only when you include the `unclassified` category).
  - `X (reference genome)` — the reference genome of an `X-like` feature, kept separate so that reads of
    the real X, if a sample has it, are not mixed with X-like.
- **Decoy**: sequences that are in the panel only to catch reads that are *not* the targets (host genome,
  rRNA, the other contigs of the run). Without them, a host read that is slightly similar to a virus contig
  could be forced onto it. Decoy reads are reported, not tested.
- **Fragment**: one read pair (paired-end) or one read (single-end). Each fragment is counted once.

### Step by step

**1. Set up R once.** If R is already set up, go straight to step 2.

```bash
micromamba create -y -f environment-r.yml          # skip if created in section 2
export UNCLASSIFIED_META_RSCRIPT="$(micromamba run -n unclassified_meta_r which Rscript)"
```

**2. Run the pipeline as usual** (section 5). The default subsample is fine here: the subsample is only
used to assemble the contigs.

**3. Build the panel** from the finished run:

```bash
unclassified-meta panel-build --run results -o panel -t 16
```

It reuses the host genome, rRNA and virus references of the run. It prints the list of features; check it.
Every virus contig becomes part of a feature, also a short contig with a weak match (in the cactus test, six
contigs of 400-800 bp matched giant-virus genomes next to the two real viruses). To keep only the features
you trust, write the contig names you want (first column of `results/tables/contig_category.tsv`) into a
file and pass it with `--contigs`.
The default target categories are `virus,bacteria,archaea,fungi,protozoa`. Use `--categories virus` to reproduce a virus-only panel or `--categories bacteria,archaea,protozoa` to select those three groups. Add `unclassified` to include unnamed sequence clusters. Other options include `--contigs my_contigs.txt` (pick contigs by name
instead), `--extra-targets genomes.fa` (add your own target genomes, one feature per sequence),
`--same-identity 95` (the X versus X-like threshold).

**4. Count all reads of every sample.** Give the *original* FASTQ files (the same folder or sample sheet
you gave to `run`). (To combine the panel with the classifier's taxa you can count the unclassified reads
instead; see "Adding the classifier's taxa" below.)

```bash
unclassified-meta panel-quant --panel panel --input-dir reads -o quant -t 16
```

**5. Write the metadata file** `metadata.tsv` (tab-separated). It needs a `sample` column with the same
sample names as in `quant/counts.tsv`, one column with the groups to compare, and optional further columns
(batch, time point ...):

```
sample	group	batch
plantA1	control	b1
plantA2	control	b2
plantB1	infected	b1
plantB2	infected	b2
```

**6. Test for differences:**

```bash
unclassified-meta da --counts quant/counts.tsv --features quant/features.tsv --metadata metadata.tsv \
    --group group --reference-level control -o da \
    --rscript "$(micromamba run -n unclassified_meta_r which Rscript)"
```

`--reference-level` is the group the others are compared with. To adjust for another column use
`--formula "group + batch"`. When several samples come from the same plant, plot or animal, add
`--rand-formula "(1|unit)"` (see "Repeated measures" below). Instead of `--rscript` you can set the
variable `UNCLASSIFIED_META_RSCRIPT`.

### How reads are counted, in plain words

Every read pair is aligned to the panel. Bowtie 2 reports up to 10 places per read; only the best-matching
places are used (several places only when they match equally well).

* its best matches are all in one feature (either mate, or both)<br>
  that feature, once
* its best matches are in two or more features<br>
  `ambiguous` (not counted for any feature)
* it matches a feature and a decoy equally well<br>
  `ambiguous_decoy`
* it matches two or more decoy classes equally well, and no feature<br>
  `decoy_mixed`
* it matches only the host genome / rRNA / other contigs<br>
  `decoy_host:<name>` / `decoy_rrna` / `decoy_other_contigs`
* it matches nothing in the panel<br>
  `unmapped`

Each read pair gets exactly one of these outcomes; the program stops if the outcomes of a sample do not add
up to its number of read pairs.

### Output files

```
panel/
  features.tsv        the features: id, label, closest reference, identity class, number and length of sequences
  seq2feature.tsv     which panel sequence belongs to which feature or decoy
  decoys.tsv          the decoy sets
  panel.fa, index/    the panel sequences and their Bowtie 2 index
  provenance.json     input files with checksums, tool versions, parameters, reference release
quant/
  counts.tsv          raw read-pair counts, feature x sample (whole numbers; the input of the test)
  ledger.tsv          per sample: read pairs in, assigned to features, ambiguous, decoys, unmapped, time, memory
  features.tsv        copy of the panel's feature table
  provenance.json     panel id, Bowtie 2 options, input files, reads scope (all reads or unclassified reads)
taxa/                 (taxa-table)
  counts.tsv          read counts, taxon x sample, at the chosen rank
  features.tsv        feature id (namespace|taxID|rank), name, lineage
  ledger.tsv          per sample: reads in the report, unclassified, dropped, kept, unresolved above the rank
  unique_counts.tsv   only with --assign em: same rows and samples as counts.tsv, whole reads whose candidate set
                      is that taxon alone (the evidence that does not depend on how shared reads are divided)
  equivalence_classes.tsv  only with --per-read --assign em: per-sample candidate sets and whole-read outcomes
                      for full-sample bootstrap resampling (`taxa-uncertainty`)
  contamination_qc.tsv  only with --per-read: per-sample human (taxID 9606) and dropped/unclassified QC metrics
  hit_evidence.tsv    only with --per-read when score/hitLength columns exist: per-taxon hit length/score stats
                      (`short_hit_only` flags taxa whose max hitLength < 30 bp)
  imputations/        only with --imputations: counts_NNN.tsv and ledger_NNN.tsv (whole reads, one per draw)
  merged/             (with --merge-panel) counts.tsv, features.tsv (column `source`: panel or background),
                      merge_summary.tsv, reconciliation.tsv (unique counts are not merged: they exist only in
                      the taxa-table folder itself)
da/
  ancombc2_results.tsv   one row per tested feature (lines starting with # give version, settings, the
                         random-effect structure and warnings)
  volcano.png/.pdf       effect size against significance
  feature_abundance.png/.pdf   share of each sample's assigned read pairs, per group, for the top features
  structural_zeros.tsv   only with --struc-zero: one row per feature ANCOM-BC2 assessed (columns below); the
                         flagged ones are left out of the tests in ancombc2_results.tsv (the header says how many)
  mi_results.tsv         only with --imputations: the fits combined with Rubin's rules
  mi_structural_zeros.tsv  only with --imputations --struc-zero: how the zero pattern varies over the fits
  imputations/           only with --imputations: ancombc2_results_NNN.tsv (and structural_zeros_NNN.tsv with
                         --struc-zero), one per fit
  warnings.txt, session_info.txt
detection/            (detection) detection_by_sample.tsv, detection_by_group.tsv, detection_summary.tsv
bleed_floor/          (bleed-floor) bleed_rates.tsv, bleed_markers.tsv, bleed_flags.tsv, bleed_by_group.tsv
```

**Reading `ancombc2_results.tsv`.** For a comparison "infected versus control" the columns end in
`_groupinfected`:

- `lfc_...` — log fold change (natural log; divide by 0.693 for log2). Positive = more in that group than in
  the reference group.
- `q_...` — P value adjusted for the number of features.
- `diff_...` — `TRUE` when `q` is below alpha (0.05).
- `diff_robust_...` — `TRUE` when the feature is significant **and** the result does not depend on how zero
  counts are handled. **Use this column as the answer.**
- `passed_ss_...` — the zero-handling (pseudo-count sensitivity) check on its own.

**Reading `ledger.tsv`.** Look at it before the statistics. Large `ambiguous` numbers mean two features are
too similar to tell apart (consider them as one). Large `unmapped` numbers are expected when the panel holds
only viruses. Samples with very few `assigned_to_features` carry little information.

### Limits (read before interpreting)

- **Replicates.** The test needs biological replicates: it stops below 2 samples per group and warns below 5.
  With 2-4 per group expect to detect only large differences.
- **Small panels.** ANCOM-BC2 corrects for differences in sequencing depth and composition by looking at
  all features together, assuming that most of them do not change. With fewer than 50 features (typical
  for a virus panel) this correction is weak: read a result as "this virus changed *relative to the other
  viruses of the panel*". A change shared by all viruses, for example a higher total virus load, is not
  detectable this way. The program prints this warning and writes it into the result file. The remedy is to
  add the taxa the classifier found as background features (`taxa-table --merge-panel`, below).
- **RNA-seq is not abundance of organisms.** With RNA-seq a feature count is the amount of RNA from that
  virus or organism in the sample: for RNA viruses, genomes plus transcripts; for cellular organisms, how
  many there are *and* how active they are. With DNA shotgun data it is the abundance of the genomes.
- **`X-like` is a closest-reference bin, not a species.** Two different viruses with the same closest
  reference fall in one feature (`mixed_identity = True` in `features.tsv` is a hint), and one virus can be
  split when its contigs match two references. Inspect the contigs of a significant feature before naming a
  species.
- **No reads is not absence.** A feature with zero reads in a group may simply be below detection.
  `--struc-zero` (treat it as truly absent) is therefore off by default. With it, ANCOM-BC2 flags a feature in a
  group when every retained sample of the group has count 0 (its own rule: a count != 0 is present), leaves the
  flagged features out of the tests (no fold change, standard error or P value is produced for them) and the program
  writes `structural_zeros.tsv`:
  `feature_id`, `label`, ANCOM-BC2's own indicator per group (`structural_zero (<group> = L)`),
  `flagged_by_ancombc2`, `absent_in_groups` / `absent_in_a_group` (groups in which every retained sample has count
  0), and for every group level L, on the samples ANCOM-BC2 kept: `samples (<group> = L)`,
  `present_samples (<group> = L)` (count != 0), `reads (<group> = L)` (sum, fractions kept) and
  `max_count (<group> = L)`. With expected counts from EM (`--assign em`) a fraction of a shared read is a nonzero
  count, so a group can count as present on 0.33 of a read; these columns show it, and
  [`detection`](#zeros-with-em-counts-detection) sets the unique-read, LCA and EM evidence side by side, and
  [`bleed-floor`](#reads-leaked-from-other-libraries-bleed-floor) shows which nonzero counts leakage between
  libraries of a lane could explain. Nothing
  is rounded or cut. `--neg-lb` (also flag features with a negative lower bound in a group) is a sensitivity
  analysis.
- **Samples removed by ANCOM-BC2's filters** (`--lib-cut`, prevalence) are named in the header, and the group
  sizes and random-effect units are checked again on the samples that remain.
- **Host decoy and RNA-seq.** Reads that span introns do not align to the host genome with Bowtie 2, so
  `decoy_host` undercounts host reads in RNA-seq. This does not affect the feature counts.

### Repeated measures: `--rand-formula`

Samples are often not independent: three leaves of one plant, or the same plot sampled three times. Treating
them as independent makes differences look more certain than they are. Tell `da` which samples belong
together by adding a column to the metadata and naming it in `--rand-formula`:

```
sample	group	unit
p1_rep1	control	plant1
p1_rep2	control	plant1
p2_rep1	control	plant2
...
```

```bash
unclassified-meta da --counts quant/counts.tsv --features quant/features.tsv --metadata metadata.tsv \
    --group group --reference-level control --rand-formula "(1|unit)" -o da --rscript "$UNCLASSIFIED_META_RSCRIPT" -t 4
```

`(1|unit)` means "every unit has its own baseline level" (a random intercept, fitted by ANCOM-BC2 with lme4).
The program checks the column first and writes what it found into the result header, for example
`rand_formula: (1|unit) [unit: 12 units, 2-2 samples per unit, units per group control=6, infected=6]`.

- It **stops** when the column is missing or when every unit has only one sample (then there is nothing to
  separate from the ordinary sample-to-sample variation; leave the option out).
- It **warns** when a group has fewer than 3 units, or when some units have a single sample. The group
  comparison rests on the number of *units*, not of samples: 2 groups x 4 plants x 3 leaves is 8 independent
  units, not 24.
- Features seen in few samples can make lme4 refuse the fit. Raise `--prv-cut` first; `--lme-relax-checks`
  switches two of lme4's checks off and prints a warning, because
  the unit variance of such features cannot really be estimated.
- It is slow: a few minutes for some dozens of features (`-t` uses several cores).

### Adding the classifier's taxa: `taxa-table`

The panel holds what was found in the **unclassified** reads. The classifier's own result (bacteria, fungi,
known viruses ...) can be put in the same table. This gives one test over both, and it supplies the many
"background" features ANCOM-BC2 needs for its bias correction (the small-panel limit above).

`taxa-table` has two kinds of input. Use one of them:

**Kraken-style report (default)**

* File per sample — `kraken2 --report`, `centrifuger-kreport`, or `centrifuger-quant --output-format 3`
* Also needed — `--report-format kraken2`, `centrifuger-kreport` or `centrifuger-quant` (not guessed: it sets how exactly every row must satisfy clade reads = own reads + children's clade reads; centrifuger-quant rounds each row)
* Thresholds — already applied when the report was made
* Read with several assignments (`-k` > 1) — as the report's maker decided (`centrifuger-quant` splits the read evenly)
* Use it when — you have Kraken2 reports, or already made `centrifuger-quant` reports

**Centrifuge / Centrifuger per-read output (`--per-read`)**

* File per sample — the per-read table (`readID seqID taxID score ...`), the same file `run` / `extract` read
* Also needed — the taxonomy of the index: `--nodes nodes.dmp --names names.dmp`, and `--taxonomy-name`
* Thresholds — `--min-score` / `--min-hitlen`, the same numbers as for `extract`
* Read with several assignments (`-k` > 1) — counted once, for the lowest common ancestor of its accepted taxa
* Use it when — you use Centrifuger and want one command, with a guarantee that no read is lost

**From reports:**

```bash
unclassified-meta taxa-table --input-dir reports --suffix .quant.kreport --report-format centrifuger-quant --rank S \
    --drop-lineage Viridiplantae,Metazoa --namespace cfr_core_nt -o taxa
```

**From per-read output** (no `centrifuger-quant` run needed):

```bash
# the taxonomy an index was built with; for a prebuilt Centrifuger index, write it out once (seconds):
centrifuger-inspect -x db/core --taxonomy-tree > nodes.dmp
centrifuger-inspect -x db/core --name-table    > names.dmp

unclassified-meta taxa-table --input-dir cfr --suffix .cfr.tsv --per-read \
    --nodes nodes.dmp --names names.dmp --taxonomy-name ncbi_core_nt_2025 \
    --min-score 49 --min-hitlen 22 --rank S --drop-lineage Viridiplantae,Metazoa -o taxa
```

How a read is counted here:

1. The same rule as in `extract` decides whether the read is classified: at least one of its lines must have
   score >= `--min-score` and hit length >= `--min-hitlen`. (The two commands share this piece of code, so
   they cannot disagree.) Otherwise it is `below_threshold` (it had assignments) or `unclassified` (it had
   none); these are exactly the reads `extract` writes with the same thresholds.
2. A classified read with one accepted taxon is counted for it. With several accepted taxa (`-k` above 1) it
   is counted **once, for their lowest common ancestor**: two species of one genus give the genus.
   `centrifuger-quant` instead splits such a read evenly between the taxa. The LCA rule never assigns a read
   to a species it only partly supports, and it sends more reads to `unresolved_above_rank`.
3. The taxon is followed up the taxonomy to the chosen rank: a strain is counted for its species. A taxon
   above the rank (a genus, when you ask for species) is `unresolved_above_rank`, also a taxID that is missing
   from the taxonomy files (reported as `not_in_taxonomy`; use the files that belong to the index).

`--taxonomy-name` (the same option as `--namespace`) is required here: it names the taxonomy in the feature
IDs (`ncbi_core_nt_2025|562|S`).

Check on the synthetic test data (`tests/test_ported_units.py`): for every pair of thresholds tried, the
`unclassified` + `below_threshold` reads of the table are exactly the reads `extract` writes, the ledger closes,
and reads with several accepted taxa are counted at their lowest common ancestor.

Both kinds of input follow the same rules for the table:

- **One rank only** (`--rank S` species, `G` genus ...). A report is a tree: the reads of a species are also
  in its genus, family and so on. The table therefore takes the rows of one rank and uses their *clade* read
  count (column 2 of the report: the reads of the row and of everything below it). The percentage in column 1
  is never used (in `centrifuger-quant` reports it is an estimated abundance, not a share of reads).
- **`--drop-lineage`** removes a row and everything below it, by name or taxID (host plants, animals ...).
  A name that occurs in no report is an error, so a typing mistake cannot pass silently.
- **`--suffix`** is the ending of the report files; the sample name is the file name without it. If the
  ending fits two reports of one sample (`X.kreport` and `X.quant.kreport` with `--suffix .kreport`) the
  program stops and asks for a more specific ending; otherwise reads would be counted twice. A table with
  the columns `sample` and `report` (`--reports sheet.tsv`) works too.
- **`--namespace`** is the first part of the feature IDs (`cfr_core_nt|562|S`). Name the index you used, so
  that taxIDs from different taxonomies (NCBI, GTDB) are never mixed up.

`taxa/ledger.tsv` shows, per sample, where every read of the report went:

| Column | Meaning |
|---|---|
| `input_fragments` | all reads in the report or in the per-read file |
| `unclassified` | reads without any assignment (the report's `unclassified` row; `centrifuger-quant` reports have none: 0) |
| `below_threshold` | `--per-read` only: reads with assignments, all below `--min-score` / `--min-hitlen` (0 for reports) |
| `dropped_lineages` | reads in the lineages you dropped |
| `kept_at_rank` | reads in the rows of the chosen rank: the counts of the table |
| `unresolved_above_rank` | reads assigned above that rank (to a genus, a family, the root ...). They are **not** in the table |
| `rounding_residual` | 0 for Kraken2; `centrifuger-quant` rounds every row, which can leave a few reads |

The six parts always add up to `input_fragments`. With `--per-read`, `unclassified` + `below_threshold` is
the number of reads `extract` writes for the sample. A large `unresolved_above_rank` at species rank is normal
(reads that fit several species go to their common ancestor); a genus table loses fewer reads.

Check on real reports (2026-11-18): the three Kraken2 Standard-8 reports of the cactus samples of section 7
(200,000 read pairs each) gave 62 species; every ledger closed exactly, with 98.7-99.5 % `unclassified`,
0.5-1.3 % `kept_at_rank` and at most 0.03 % `unresolved_above_rank`.

For taxa alone, use `taxa/counts.tsv` and `taxa/features.tsv` in `da`. To add a panel,
choose one of the two workflows below. Each writes a separate merged table.

**Two ways to combine them. Which one to use:**

**A. Unclassified-side panel (disjoint reads)**

* `panel-quant` input — the `unclassified_reads/` folder of `run` / `extract`
* What the panel counts — only reads the classifier did **not** assign (plus low-score reads)
* Can a read be in both tables? — no: the two read sets are disjoint
* `--panel-lineage` — not needed
* Check — `merged/reconciliation.tsv`: classified + unclassified side = all reads of the sample (the run stops if not)
* Use it when — you want "what the classifier found" + "what is in the rest" in one table (the usual case with a large classifier database)

**B. All-reads panel**

* `panel-quant` input — the original FASTQ files
* What the panel counts — every read, also reads the classifier assigned
* Can a read be in both tables? — yes, for organisms that are in the panel **and** in the classifier database
* `--panel-lineage` — **required**: the panel's lineage (e.g. `Viruses`) is removed from the reports
* Check — none possible
* Use it when — the panel should be the only source for its organisms (e.g. all virus counts from one method), or you have no per-read classifier output

```bash
# A: panel counted on the unclassified reads; nothing has to be dropped
unclassified-meta panel-quant --panel panel --input-dir results/unclassified_reads -o quant_un -t 16
unclassified-meta taxa-table --input-dir reports --suffix .quant.kreport --report-format centrifuger-quant --rank S \
    --merge-panel quant_un/counts.tsv -o taxa

# B: build a virus-only panel for this all-reads merge with --panel-lineage Viruses
unclassified-meta panel-build --run results --categories virus -o virus_panel -t 16
unclassified-meta panel-quant --panel virus_panel --input-dir reads -o quant -t 16
unclassified-meta taxa-table --input-dir reports --suffix .quant.kreport --report-format centrifuger-quant --rank S \
    --merge-panel quant/counts.tsv --panel-lineage Viruses -o taxa_all
```

For workflow A, test the merged counts as follows. For B, use `taxa_all/merged/` for both inputs.

```bash
unclassified-meta da --counts taxa/merged/counts.tsv --features taxa/merged/features.tsv \
    --metadata metadata.tsv --group group --reference-level control -o da_merged
```

`panel-quant` records which of the two it did (`reads_scope` in `quant/provenance.json`; it recognises the
`unclassified_reads/` folder, or set `--reads-scope all|unclassified`), and the merge follows that record.

In mode A, `merged/reconciliation.tsv` has one row per sample:
`classified_kept_at_rank` + `classified_dropped_lineages` + `classified_unresolved_above_rank`
(+ `classified_rounding_residual`) + `panel_features` + `panel_rest` (ambiguous, decoys, unmapped) =
`total_input_reads`. If it does not add up, the report (or per-read table) and the unclassified reads were not
made from the same classifier run or with the same `--min-score` / `--min-hitlen`, and the merge stops.

What remains to keep in mind:

- In mode A the same organism can appear twice, as the classifier's taxon and as an `X-like` feature from the
  unclassified reads. They are different reads (well-matching versus divergent), so they are separate rows.
- In mode B, organisms outside the dropped lineage that are both in the panel and in the classifier
  database would still be counted twice. Keep the panel to one lineage and drop that lineage.
- Both tables must come from the **same read files** of each sample (same trimming, same host removal),
  otherwise the two parts of a sample are not on the same scale.
- Panel features and taxa are counted by different methods (alignment to contigs, classification by an
  index). A constant difference in efficiency per feature does not disturb the comparison *between groups*
  for that feature; differences that vary from sample to sample do.
- Names in the reports are labels. IDs are `namespace|taxID|rank`; a taxID is only meaningful together with
  the index it came from. There is no translation between NCBI and GTDB names.

### Reads that fit several taxa: EM and multiple imputation

Centrifuger run with `-k` > 1 reports every equally good taxon of a read on its own line, and a panel fragment can
align equally well to two features. How such a read is counted changes the result:

| treatment | used by | bias |
|---|---|---|
| lowest common ancestor | `taxa-table --per-read` default, Centrifuger `-k 1` | the read leaves the rank; closely related taxa lose reads |
| even split | the read-count column of `centrifuger-quant` | a rare relative gains reads from a common one |
| not counted | `panel-quant` default (ledger `ambiguous`) | close relatives lose reads |
| **EM share** | `--assign em` / `--ambiguous em` | each read is shared by the estimated abundance of its candidates |

With `--assign em` (taxa-table) or `--ambiguous em` (panel-quant), reads with the same candidate set are grouped and
the maximum-likelihood proportions are found by EM, learnt mainly from the reads that fit one candidate. Reads of a
dropped lineage, above the rank or not in the taxonomy (taxa-table) and decoys (panel-quant) compete as candidates,
so no read is forced onto a taxon. This is the E-step of `centrifuger-quant`'s abundance EM, applied to read counts
without genome-length scaling (`centrifuger-quant` 1.2.0 uses its EM for the abundance column only and splits the
read counts evenly). The tables then hold expected reads, with six decimals; ANCOM-BC2 accepts non-integer counts.

The expected counts are one estimate, and a test on them treats the shares as if they were observed: a taxon with
0.01 expected reads in every sample counts as present everywhere for ANCOM-BC2's prevalence filter and
structural-zero check. Use that fit as a quick look; the combined test below is the result to report.

How the expected counts are computed: candidates that share reads form independent groups. A group whose read
classes are laminar (any two classes disjoint or nested; on real Centrifuger output most groups) has a closed-form
maximum-likelihood solution, the Dirichlet tree. Any other group is fitted by EM accelerated with SQUAREM until its
log-likelihood is certified to be within 1e-4 of its maximum. The certificate is the Lagrangian dual of the
mixture likelihood: for any positive class weights it bounds the maximum from above, so the bound is rigorous. With
the weights at the current fit it is the tangent-plane bound, and lowering the weights of the few classes that hold
a tiny-share candidate makes it much tighter. Before 2026-11-19 the EM stopped when the tangent-plane bound reached
0.5. That bound can stay open for 10^5 iterations after the likelihood has stopped changing: EM grows a small share
only by the factor gradient / N per iteration, and N is every read of the group. The estimator remains the maximum-likelihood share.

`--imputations M` writes M integer tables drawn from the posterior of the assignment (Jeffreys Dirichlet prior,
0.5 per candidate), so the tables carry both the uncertainty of which candidate a read came from and of the
proportions themselves. Laminar groups are drawn exactly from their Dirichlet-tree posterior (shared reads carry
no information on how the candidates below them divide, so e.g. one A-only read among a million A/B reads gives
B the Beta(0.5, 1.5) posterior share). Groups with crossing classes use a data-augmentation chain (500 sweeps)
started by sampling-importance-resampling from the exact posterior of their largest-read laminar part, weighted
by the likelihood of the crossing classes; when those crossing classes hold very many reads the start, and with
it the draws, are approximate. `fmi` and the per-imputation results show how much the assignment matters. Each sample
and each side (taxa, panel) has its own random stream. The same `--seed` gives the same tables on every run. The
chains of all groups and all M imputations run side by side as arrays, and the reads of a class are drawn together
as one multinomial, by conditional binomials (the Rust engine `um-em` draws classes of up to 16 reads read by
read). The draws follow the same distributions as before 2026-11-19, and as before the change of 2026-12-08 to
conditional binomials for every class, but use the random numbers in a different order, so a seed gives different
tables than it did then (see [engine agreement](Algorithms-7-Native-helpers-and-benchmarks.md)). `da --imputations` fits ANCOM-BC2 on every table and
combines the fits with Rubin's rules and the Barnard-Rubin degrees of freedom, starting from each feature's
complete-data degrees of freedom in ANCOM-BC2's own t test (`mi_results.tsv`): a difference that depends on how the
ambiguous reads are assigned gets a larger standard error, and `fmi_<term>` is the share of the variance that
comes from the assignment (lambda = (1 + 1/M) B / T; Rubin's gamma, which adds a small-df correction, is larger).
The Barnard-Rubin degrees of freedom stay below the complete-data ones even when
every imputation gives the same estimate (nu_com (nu_com + 1) / (nu_com + 3), e.g. 8.46 for 10; the formula of mice),
so the pooled test is somewhat more conservative than a single ANCOM-BC2 fit; in a simulation with six samples per
group and little assignment uncertainty this lowered the power from 12 % (LCA) to 5 % at an unchanged
false-discovery rate (`docs/reports/simulation_em_mi_20261119/`). A
feature that is not estimable in every fit (filtered, structural zero, failed fit, or a test ANCOM-BC2 could not
run) gets p = 1 and stays in the multiple-testing adjustment. ANCOM-BC2 cannot test a feature whose linear model
has no residual degrees of freedom (nonzero in no more samples than the design has columns); it then reports p = 1
with a nonzero W, which a real two-sided test never gives (p = 1 only at W = 0). The fits that could test such a
feature are not pooled on their own: they are the imputations that happened to give it enough nonzero samples, and
pooling them alone makes sparse features look significant. `n_fits_<term>` counts the fits that estimated and tested
the feature, `n_untestable_<term>` those that could not test it, and `status_<term>` gives the reason: `pooled`,
`untestable` (no fit could test it), `partly_untestable`, `not_estimated` (no finite estimate in any fit) or
`incomplete` (missing, or without a finite p, in some fits). Fits with different coefficients, or fewer than two
fits, are refused.
The adjustment family is every feature tested in at least one fit; a feature removed by the prevalence filter in
every fit is not tested, exactly as in a single ANCOM-BC2 run.
`diff_robust_<term>` needs the combined call and ANCOM-BC2's own `diff_robust` in at least half of the fits.
With `--struc-zero`, every fit's `structural_zeros.tsv` is kept as `imputations/structural_zeros_NNN.tsv` and
`mi_structural_zeros.tsv` summarises them per feature: `n_fits` (fits that assessed the feature), `n_fits_absent`
(fits in which it is absent from every sample of a group), `frac_fits_absent`, `absent_in_groups` (`B` when all
absent fits agree, else each group set with its number of fits, e.g. `B (3); A (1)`), `absent_in_every_fit`,
`inconsistent` (absent in some fits and not in others) and `n_fits_flagged_by_ancombc2`. This is a descriptive
stability metric: structural-zero indicators are never pooled or merged into a P value, and a feature flagged in
any fit keeps p = 1 and no combined estimate in `mi_results.tsv`.

Use the same read thresholds for `run` and `taxa-table`. This example uses the standalone defaults (both zero). Prepare `ptx` first with [panel-taxonomy](#one-organism-one-feature-panel-taxonomy).

```bash
# Count only unclassified fragments for this merge
unclassified-meta panel-quant --panel panel --input-dir results/unclassified_reads --ambiguous em --imputations 10 -o quant_em
# taxa: Centrifuger -k 5 output, EM shares, 10 imputations
unclassified-meta taxa-table --reports reports.tsv --per-read --nodes cfr_nr.nodes.dmp --names cfr_nr.names.tsv \
    --taxonomy-name cfr_nr_2026 --rank S --drop-lineage Viridiplantae,Metazoa \
    --assign em --imputations 10 --merge-panel quant_em/counts.tsv --panel-taxonomy ptx/panel_taxonomy.tsv -o taxa_S
# test: the expected table plus every imputation, combined
unclassified-meta da --counts taxa_S/merged/counts.tsv --features taxa_S/merged/features.tsv --metadata meta.tsv \
    --group condition --reference-level healthy --formula "condition + plant" --imputations -o da_S
```

Give both sides the same number of `--imputations` (the seeds may differ). A side counted without EM (LCA, or the
panel ledger policy) has no assignment uncertainty and contributes its one table to every imputation; a side
counted with EM but without imputations is refused by the merge. `--p-adjust` defaults to BH (false discovery
rate), for the expected-count fit and the combined fits alike; ANCOM-BC2's own default, holm, controls the
family-wise error rate and is stricter. With `--imputations` it accepts holm, BH, BY, bonferroni and none. Ten imputations are enough when the assignment share of the variance is small (`fmi`
below 0.3); use 20 or more when it is larger.

### Zeros with EM counts: `detection`

A feature that has no read of its own in a group can still receive part of a shared read there under EM (for
example one read that fits it and one other taxon equally well gives each 0.5). ANCOM-BC2 then sees a nonzero count,
does not call a structural zero, and can report a finite fold change for a group in which the feature has no
direct evidence. The EM values are kept as they are; `detection` shows what the zero pattern rests on:

```bash
unclassified-meta detection --em taxa_S_em --lca taxa_S_lca --metadata meta.tsv --group condition -o det_S
# only some features (repeatable; feature ID or label):
unclassified-meta detection --em taxa_S_em --metadata meta.tsv --group condition \
    --feature "Sclerotinia nivalis" -o det_sn
```

`--em` is a `taxa-table --per-read --assign em` folder (its `counts.tsv`, `unique_counts.tsv` and imputation
tables are verified against its manifest before they are read); `--lca` (optional) is a `taxa-table --assign lca`
folder made with the same rank and taxonomy name. Rows are matched by `feature_id`, samples by the metadata column
`sample`. Every source uses ANCOM-BC2's rule, count != 0 is present, and no threshold is applied:

- `detection_by_sample.tsv`: `feature_id`, `label`, `sample`, `level` (the value of `--group`), `lca_count`,
  `unique_count`, `em_expected`, `imputation_mean`, `imputation_nonzero_frac` (share of imputations with a count
  above 0).
- `detection_by_group.tsv`: per feature and level, `n_samples`; per source (`lca`, `unique`, `em_expected`)
  `<source>_present_samples` and `<source>_reads`; `imputation_all_zero_frac` (share of imputations in which every
  sample of the level is 0); `struc_zero_lca`, `struc_zero_unique`, `struc_zero_em_expected` (every sample of the
  level is 0 under that source).
- `detection_summary.tsv`: per feature, `struc_zero_levels_<source>`, `imputation_all_zero_frac (<group> = L)` per
  level, `inconsistent` (a level is a structural zero in some imputations and not in others) and `interpretation`.

LCA columns appear only with `--lca`, imputation columns only when the EM folder holds imputations. Each level gets
the first matching class below (u = unique reads, e = EM expected count, l = LCA reads, summed over the level):

| class | rule | text |
|---|---|---|
| zero | u = 0, e = 0 and l = 0 (or no `--lca`) | zero in every source in L |
| shared only | u = 0, e != 0 | no unique-read support in L; EM expected count there comes only from shared reads |
| LCA only | u = 0, e = 0, l != 0 | LCA reads but no unique or EM expected reads in L |
| LCA zero | u != 0, l = 0 | LCA zero but unique reads present in L |
| unique | u != 0 | unique-read support in L |

When all levels fall in one class the text reads "... in every level" ("zero in every source" for the zero class);
otherwise the statements are joined with ` | `. A "shared only" level is where an ANCOM-BC2 result on the expected
table rests on the division of shared reads; the imputation columns and `mi_structural_zeros.tsv` show how often
that level is empty when the shared reads are drawn whole.

### Reads leaked from other libraries: `bleed-floor`

Libraries sequenced on one lane exchange a small share of their reads (index hopping, carry-over). A virus with
millions of reads in some libraries then shows tens to thousands of reads in libraries where it is absent. ANCOM-BC2's structural-zero
rule (count != 0 is present) cannot tell such reads from real ones. `bleed-floor` reports, next to the counts, which
nonzero counts are no larger than leakage could explain. **It changes no count**: the ANCOM-BC2 input and its
structural-zero call stay as they are; the floor is evidence to read beside them.

```bash
unclassified-meta bleed-floor --counts taxa_S_em/counts.tsv --metadata meta.tsv --group condition -o bleed_S
# several lanes (metadata column), taxa known to be absent from some samples, a stricter floor:
unclassified-meta bleed-floor --counts taxa_S_em/counts.tsv --metadata meta.tsv --group condition \
    --lane lane --absent-markers absent.tsv --k 5 -o bleed_S
# the floor next to the detection evidence (off by default; without it detection's outputs are unchanged):
unclassified-meta detection --em taxa_S_em --metadata meta.tsv --group condition --bleed-floor bleed_S -o det_S
```

`--counts` is a sealed `counts.tsv` of `taxa-table` or `panel-quant` (verified against its manifest). For sample s,
taxon t, with `pooled_other[s,t]` the reads of t in the other samples of the same lane (`--lane`; default one lane):

- model: the reads of t in s that leaked from the other libraries are Poisson with mean
  `lambda[s,t] = rate[s] x pooled_other[s,t]`. For a taxon absent from s every read of it is leak; for a taxon truly
  present the count is far larger.
- rate counts: the rate is estimated from whole reads, the `unique_counts.tsv` sealed next to the `counts.tsv`
  (`taxa-table --assign em`) when there is one, otherwise the counts with values below 1 set to 0, so that a
  fraction of a shared EM read cannot pull the rate towards zero. The floor applies to `--counts` as written.
- markers, per lane: the `--markers` (50) taxa with the most rate-count reads on the lane, each with at least
  `--min-marker-reads` (100000) of them. In sample s a marker is *exposed* when the other samples of its lane hold
  at least `--min-marker-reads` of its reads, so that a leak at a rate of 1 / 100000 or more leaves a read.
- rate: the `--quantile` (0.10) of `(count + 0.5) / pooled_other` over the exposed markers, **zeros included**
  (an exposed marker with no read is evidence of a low rate; leaving zeros out let truly present markers set the
  rate). The median is reported next to it. A sample with fewer than `--min-markers` (3) exposed markers, or whose
  quantile is above `--max-rate` (0.05, a rate of real reads rather than of leakage), is `unassessed`: no rate,
  and its nonzero counts are `no_rate`.
- `--absent-markers` (TSV `feature_id`, `sample`): pairs known to be absent. Such a sample's rate is
  sum(count) / sum(pooled_other) over its pairs, which needs no quantile. Pairs with pooled_other 0 carry no
  information; they are left out with a warning.
- floor `= max(k x lambda, Poisson upper quantile of lambda at --poisson-level)` (`--k` 3, level 0.999), and 0
  where pooled_other is 0 (a library alone on its lane: nothing can leak into it, so every read is above the
  floor). A cell with 0 < count <= floor is `below_bleed_floor`. `tail_p` is `P(X >= count | lambda)`.

The Poisson quantile matters when the expected leak is below a few reads: at lambda 0.3, k x lambda is 0.9 but a
leak leaves 1-2 reads in about 3.6 % of libraries; the 0.999 quantile (3 reads) keeps such cells below the floor.

Assumptions: at least a share `--quantile` of the exposed markers is absent from the sample, and the leak rate is
the same for every taxon of a sample. When the true rate is far below 1 / pooled_other the zeros put the estimate
near 0.5 / pooled_other, an upper bound, which raises that sample's floor slightly. When nearly every marker is
truly present the quantile is a rate of real reads: above `--max-rate` the sample is left unassessed; below it the
floor is too high. Check `n_markers`, `n_zero_markers` and `bleed_markers.tsv`, and give `--absent-markers` when
taxa are known to be absent.

Changed output values (issues #4, #5): earlier versions left zero-count markers out of the quantile, chose markers
on totals over all lanes, used floor = k x lambda, gave a library alone on its lane `no_rate`, and called a sample
without a rate `none`. Rates and floors of folders made by those versions differ; run `bleed-floor` again. No count
and no ANCOM-BC2 input or structural-zero call is affected.

* `bleed_rates.tsv`<br>
  sample, lane, method (`marker_quantile`, `absent_markers`, `unassessed`), rate, quantile, n_markers, n_zero_markers, median_rate, rate_counts (`unique_counts`, `counts`)
* `bleed_markers.tsv`<br>
  sample, feature_id, label, count, rate_count, pooled_other (of the rate counts), implied_rate ((rate_count + 0.5) / pooled_other), used (exposed)
* `bleed_flags.tsv`<br>
  feature_id, label, sample, level, lane, count, pooled_other, expected_leak (lambda), floor, tail_p, flag (`zero`, `below_bleed_floor`, `above_bleed_floor`, `no_rate`)
* `bleed_by_group.tsv`<br>
  per feature and level: n_samples, n_nonzero, n_above_floor, n_no_rate, `structural_zero_ancombc2_rule` (no nonzero sample), `structural_zero_bleed_aware` (no sample above its floor), `bleed_only_zero` (bleed-aware zero while ANCOM-BC2's rule sees presence)

The reverse of `bleed_only_zero` cannot occur (a level with only zeros has no sample above the floor). With
`detection --bleed-floor` (a folder made from the `--em` or `--lca` `counts.tsv`, matched by checksum) the
detection tables gain `bleed_floor` and `bleed_flag` per sample, `<source>_above_bleed_floor_samples`,
`struc_zero_bleed_aware` and `bleed_only_zero` per level, and `struc_zero_levels_bleed_aware` per feature. A
`bleed_only_zero` level is one where an ANCOM-BC2 fold change rests on reads that leakage alone could explain;
report it as such rather than as presence.

### One organism, one feature: `panel-taxonomy`

A panel feature holds reads the classifier did not assign; the same organism often also has classified reads in a
background taxon row. Without a link, `da` tests it twice (e.g. contigs labelled "Cactus virus X-like" at 70 %
identity and the classified taxon Opuntia potexvirus A). `panel-taxonomy` classifies the panel's own sequences
with the index used for the reads and gives each feature the deepest taxon that holds at least 80 % of its
classified sequence length (`--min-support`), when at least half of its length was classified (`--min-classified`).
A hit of a sequence counts only when it covers at least `--min-cover` of that sequence (default 0, off; 0.25-0.5
keeps a new contig from being collapsed on a short shared stretch). `--min-hitlen auto` with `--control-summary`
takes the hit-length and score thresholds from the reversed-read controls (section 11, "Letting the program choose").
`taxa-table --merge-panel --panel-taxonomy` then adds a feature assigned at or below `--rank` to that taxon's row
(only for a panel counted on the unclassified reads; with all reads counted it is refused):
the two sides hold disjoint reads, so the row is the organism's total. Features without a taxon at the rank stay
features; `merged/collapsed.tsv` lists every panel feature with its outcome and reads.

```bash
unclassified-meta panel-taxonomy --panel panel --write-fasta panel_targets.fa
centrifuger -x cfr_nr -k 5 -u panel_targets.fa -t 16 > panel_targets.cfr.tsv        # the reads' index and -k
unclassified-meta panel-taxonomy --panel panel --classified panel_targets.cfr.tsv \
    --nodes cfr_nr.nodes.dmp --names cfr_nr.names.tsv -o ptx
```

### Real-data check (2026-11-18)

The panel workflow was run on the three cactus samples of section 7 (200,000 read pairs each). `panel-build` took
14 min 46 s and 4.3 GB, almost all of it for the Bowtie 2 index of the 1 Gb host genome used as decoy;
`panel-quant` took 23 s and 1.6 GB. The potexvirus-like and the Cactus carlavirus 1-like contigs became separate
features, every read pair of every sample had exactly one outcome in the ledger, and almost no read went to the
reference genomes themselves, as expected for viruses that are only 80.7 % and 89.0 % identical to them
(section 7). No ANCOM-BC2 was run on these samples (there are no groups to compare).

The design, the counting rule and how each point of the design review was handled are in
[`docs/DESIGN_centrifuger_ancombc.md`](../docs/DESIGN_centrifuger_ancombc.md).

### Strains, read-assignment uncertainty and robustness of differential abundance

Four commands extend the panel workflow. The design, the rules and the exact output columns are in
[`docs/DESIGN_robustness.md`](../docs/DESIGN_robustness.md); each table also states its own rules in its `#` header lines.

```bash
# 1. how the viral contigs relate to each other and to their reference genome; local haplotypes from the reads
unclassified-meta strain-evidence --run run --input-dir reads -o strains          # --identity 97,98,99
# 2. one panel feature per 98 % cluster (repeat with 97 and 99 for the resolution check)
unclassified-meta panel-build --run run -o panel98 --strain-clusters strains/viral_strain_clusters.tsv \
    --strain-resolution 98
unclassified-meta panel-quant --panel panel98 --input-dir reads --ambiguous em -o quant98
# 3. unique vs shared read support, read bootstrap (100) and posterior realizations (20) of the EM counts
unclassified-meta em-uncertainty --quant quant98 -o unc98 -t 8
# 4. ANCOM-BC2, ALDEx2 and LinDA on the same samples, formula and features, refitted on bootstrap and realization
#    tables, without each sample (or each --unit, e.g. plant) and at other prevalence cuts
unclassified-meta da-robustness --em-uncertainty unc98 --features quant98/features.tsv --metadata meta.tsv \
    --group condition --formula 'condition + plant' --unit plant -t 12 -o da98
unclassified-meta da-resolutions --run 97=da97 --run 98=da98 --run 99=da99 -o resolutions
```

**What the words mean.** A 97/98/99 % cluster is an *operational sequence cluster*: contigs that look alike, not
a proven strain. `strain-evidence` upgrades a cluster only with evidence, and names that evidence in the table:
*candidate strain-like lineage* (it differs from another cluster inside a region both cover, not merely by covering
another part of the genome, and no member looks chimeric), *phased viral haplotype* (read pairs carry at least
two of its distinguishing variants together in one local block), *reference-supported viral strain* (its
consensus matches a reference genome at ≥ 99 % over ≥ 80 % of it). With PE150 reads a block spans at most the
fragment length (`phasing_limits.tsv` gives read length, insert size, depth and the longest phasable span), so
haplotypes are **local**: no genome-wide haplotype is claimed from separate blocks.

**Five count matrices stay separate**: fragments counted for one feature only (`unique_counts.tsv`, as observed),
EM expected fragments, bootstrap realizations, normalized abundance (per million input fragments) and abundance
summed per parent feature or taxon. A feature whose abundance comes mostly from shared fragments is marked
`em_driven` and its `assignment_confidence` is low.

**What the bootstrap measures.** Fragments (read pairs, so mates stay together) are resampled within each sample
and the EM is refitted. This measures read sampling and read-assignment instability. It is **not** biological
replication: bootstrap tables, realizations and technical replicates are never counted as replicates, and their
p-values are never pooled. (`da --imputations` pools ANCOM-BC2 fits of posterior imputations with Rubin's rules;
that is the one justified combination.) ALDEx2's own Monte-Carlo instances model the counting noise of a given
table, not which feature an ambiguous read belongs to; that uncertainty enters only through the realization and
bootstrap tables.

**Reading the result.** `robustness_summary.tsv` keeps four dimensions in separate columns: sequence-assignment
confidence, abundance-estimation stability, differential-abundance support and cross-method agreement, plus
replicate consistency and (with `--resolution-table`) clustering-resolution stability. `conclusion` is
`high_confidence` only when the printed rule holds (significant in ≥ 2 methods in one direction, stable under
bootstrap and realizations, assignment not low, abundance not unstable, no single sample or unit drives it);
everything else significant is `exploratory`. A result significant in all three methods can still be exploratory.
Write *"robust across three complementary differential abundance frameworks"*, not *"validated by three
independent statistical methods"*: the methods analyse the same reads. With about three replicates per group,
read `replicate_sensitivity.tsv` (leave-one-out, single-sample share, minimal detectable effect) and treat a
non-significant feature as *not detected*, not as *no effect*.

**Units, shares and depth.** Every method's p-value treats the replicates of one plant as independent. With
`--unit plant`, `unit_level.tsv` averages the replicates per plant and condition (log10 CPM + 1, and share), takes
the within-plant difference (or, when each plant has one condition, the difference of the condition means of the
plant means) and runs an exact sign-flip (paired) or label-permutation (unpaired) test over plants. With 3 plants
in a paired design that test cannot go below p = 0.25 (2 of 2³ sign patterns); the report section *Unit-level
evidence* prints this minimum and calls the replicate-level p-values descriptive. `robustness_summary.tsv` gains
`unit_effect_median`, `units_same_direction` (`k/n`), `unit_exact_p`, `unit_exact_p_min` and `unit_p_method`
(`exact`, or `monte_carlo` above 2^16 patterns, whose minimum is at least 1/20001); the `high_confidence` rule is
unchanged. The unit and share checks use the samples the fits keep (no missing model variable) and the same
reference level as every fit: give `--reference-level` when the group labels are text whose order depends on the
locale (e.g. `control`, `Treated`, `beta`); numeric labels are ordered numerically, as R does. `share_check.tsv` (always written) compares each method's effect sign with
the change of the feature's share of the table (count / sample total; `sample_shares.tsv`): when one condition
carries far more reads of the table (e.g. more bacterial reads per host read), compositional methods with
pseudo-counts can call a genus *up* although its share fell. Such calls are listed under *Share direction check*
("call likely driven by total load / depth"); `share_change_lt_1.5x` flags small share changes.
`--feature-subset bacteria.txt` (one `feature_id` per line) restricts the table first, so the subset total is the
share denominator (a list inside a folder this program sealed must match its manifest). `--rarefy-depth N
--rarefy-seeds 20` refits the primary analysis on tables rarefied without replacement to N reads per sample (EM
counts are made integer per sample with the total preserved; samples below N are left out with a warning) and
writes `rarefied_stability.tsv` and the summary column `rarefied_support` (share of seeds significant, direction
stability per method; `not_assessed` for a term whose reference or tested level keeps fewer than 2 samples, since
the contrast is pinned to the primary reference level).

```bash
unclassified-meta da-robustness --em-uncertainty unc98 --features quant98/features.tsv --metadata meta.tsv \
    --group condition --formula 'condition + plant' --unit plant --feature-subset bacteria.txt \
    --rarefy-depth 20000 --rarefy-seeds 20 -t 12 -o da98_bact
```

**Robustness of the full taxa table (`--taxa-table` and `taxa-uncertainty`).** `em-uncertainty` sees only the reads
`panel-quant` counted, which are the reads the classifier left unassigned. For an organism the classifier also finds,
these reads may account for only part of its abundance. To test the whole organism **including a full-sample read bootstrap**, run
`taxa-uncertainty` on the `--assign em` taxa table or its `merged/` folder and pass `--taxa-uncertainty` to
`da-robustness`:

```bash
unclassified-meta taxa-table --per-read --input-dir cfr --suffix .cfr.tsv --nodes nodes.dmp --names names.dmp \
    --taxonomy-name nt --assign em --imputations 20 --merge-panel quant98/counts.tsv \
    --panel-taxonomy ptx/panel_taxonomy.tsv -o taxa_em
unclassified-meta taxa-uncertainty --taxa-table taxa_em/merged --bootstraps 100 --realizations 20 -t 8 -o taxa_unc
unclassified-meta da-robustness --taxa-uncertainty taxa_unc --metadata meta.tsv --group condition \
    --formula 'condition + plant' --unit plant --bootstrap-fits 20 --realization-fits 20 -t 12 -o da_taxa
```

`counts.tsv` (EM expected counts over all reads) is the primary table, `unique_counts.tsv` the unique-only
table, the imputations are the posterior realizations, and `features.tsv` comes from the folder (no
`--features`). The merge now also writes `unique_counts.tsv` when the taxa table was made with `--assign em` and the
panel-quant folder holds `equivalence_classes.tsv`. A panel fragment counts as unique for a row when every
candidate it has falls in that row. `assignment_confidence` comes from the unique share of the EM counts
(`assignment_support.tsv`), and without `taxa-uncertainty` (`--taxa-table` directly) the bootstrap stabilities and
bootstrap CV are *not assessed*, so no feature of a `--taxa-table` run can be `high_confidence`. Running
`taxa-uncertainty` first reads `equivalence_classes.tsv` (and `quant98/fragment_classes.tsv` when merged, using one
joint multinomial over `total_input_reads` when `reads_scope == 'unclassified'`, or independent full-universe
multinomials when `reads_scope == 'all'`) and writes full-sample `bootstrap/counts_NNN.tsv` and
`em_bootstrap_abundance.tsv`, allowing `da-robustness --taxa-uncertainty` to assess `high_confidence` under the
unchanged conclusion rule. Note also that `da --imputations -t N` fits the `M` ANCOM-BC2 imputation runs in parallel
across up to `N` worker processes.

**R packages.** `da-robustness` needs ALDEx2 and MicrobiomeStat (LinDA) in the R environment
(`environment-r.yml`; for an existing environment:
`micromamba install -n unclassified_meta_r -c conda-forge -c bioconda bioconductor-aldex2=1.42.0 r-microbiomestat=1.4`).

### Optional recovery-confidence benchmark

From a source checkout, `python -m benchmarks.recovery_confidence.prepare_native` prepares a candidate table
from a sealed classifier table and its matched merged table. Use `python -m benchmarks.recovery_confidence`
to fit a reporting-only score, score candidates and evaluate new correct calls at a matched false-positive
burden. Reserve Zymo even/log for external evaluation. The [benchmark guide](../benchmarks/recovery_confidence/README.md)
describes the splits, evidence columns, calibration and outputs.

### MaAsLin 3 (fourth method)

MaAsLin 3 is installed in the same `unclassified_meta_r` environment as ANCOM-BC2, ALDEx2 and LinDA; no separate environment is needed. `environment-r.yml` installs the dependencies. Install MaAsLin 3 1.5.8 from the pinned source below. Run the commands from the repository root, after `micromamba create -y -f environment-r.yml`.

```bash
m3_src=$(mktemp -d)
curl -fL -o "$m3_src/maaslin3.tar.gz" \
  https://codeload.github.com/biobakery/maaslin3/tar.gz/d5f36fbc0a6a77001f0736ae389618fba07b1e1f
(cd "$m3_src" && echo '9bc2a8fe4964ef4e5cf834045f1c1784c8f6c53e5db09a279b882b21632b2b0f  maaslin3.tar.gz' | sha256sum -c -) && \
  micromamba run -n unclassified_meta_r R CMD INSTALL "$m3_src/maaslin3.tar.gz"
micromamba run -n unclassified_meta_r Rscript -e 'cat(as.character(packageVersion("maaslin3")), "\n")'   # 1.5.8
export UNCLASSIFIED_META_RSCRIPT=$(micromamba run -n unclassified_meta_r which Rscript)
UNCLASSIFIED_META_REQUIRE_MAASLIN3=1 PYTHONPATH=src:. micromamba run -n unclassified_meta \
  python -m pytest -q tests/test_maaslin3_contract.py tests/test_robustness.py -k 'real_maaslin3 or four_real_methods'
```

If micromamba cannot find the environment by name (its root prefix differs from where the environment lives), use the path instead: `micromamba run -p <env path> ...`. Recreating `unclassified_meta_r` from `environment-r.yml` removes MaAsLin 3; rerun the block above.

Use `--methods ancombc2,aldex2,linda,maaslin3` to include the fourth method. The MaAsLin 3 table reports the median-adjusted effect and the package's individual p-value. An undefined median or p-value leaves the effect and direction unassessed. The package supplies the standard error for the original coefficient, so the median-contrast standard error, statistic and confidence limits are NA in the standardized table.

---

## 11. Checking classifier thresholds with reversed control reads

**Problem.** With a very large index and a short minimum hit length, a classifier assigns many reads by
chance: a short stretch of almost any read matches something in a database of that size. Nothing in the normal
output shows how many of the assignments are of this kind.

**Idea** (contributed by Eli Holschbach). Reverse the sequence of real reads (reversed, **not**
reverse-complemented: `AACGT` becomes `TGCAA`). Such reads keep their length and base composition but come
from no genome. Every classification of a control read is a chance hit, so the share of control reads that
gets classified is the chance-hit rate of your settings.

Replace `db/core` with the prefix of your classifier index.

**Three steps** (the summary goes to its own folder, `control_summary/`; `control/` belongs to `control-reads`):

<!-- readme-test: control -->
```bash
# 1. make control reads (100,000 per sample by default; read IDs get the prefix CTRL_)
unclassified-meta control-reads --input-dir reads -o control --n-reads 100000

# 2. classify them yourself, with the SAME index and options as the real reads, without thresholds
#    (the pipeline does not run the classifier: the index is too large). Example for Centrifuger:
centrifuger -x db/core -1 control/control_reads/S1_ctrl_R1.fastq.gz -2 control/control_reads/S1_ctrl_R2.fastq.gz \
    -t 32 -k 1 > control/S1_ctrl.cfr.tsv
#    You may also add the control reads to the real reads and classify once; the prefix tells them apart.

# 3. chance-hit rate for a grid of thresholds
unclassified-meta control-summary control/S1_ctrl.cfr.tsv -o control_summary \
    --min-score-grid 0,16,25,36,49,64,81,100 --min-hitlen-grid 0,18,22,25 --target-pct 1
```

With several per-read files, `-t N` reads N files at once. Real reads given with `--real-per-read` or
`--real-reports` are all counted by default. `--max-real-reads-per-file N` counts a random sample of N reads per
file instead (the same sample for the same `--seed`, default 11); each file still weighs by its true number of
reads. Control and real files are paired by sample name, never by their order. When every sample pairs, each
sample's chance-hit rate is weighted by its share of the real reads, so differences in depth alone do not create
signal beyond chance; when the names do not pair one to one, the pooled control rate is used and a warning is logged.

`control_summary/control_summary.tsv` has one row per combination of thresholds:

| Column | Meaning |
|---|---|
| `min_hitlen`, `min_score` | the thresholds of this row |
| `control_classified_pct` | share of control reads still classified = chance-hit rate |
| `real_classified_pct` | share of real reads still classified (only when the file also holds real reads) |
| `real_beyond_chance_pct` | estimate of the real reads classified beyond chance: (real - control) / (100 - control) |
| `meets_target` | chance-hit rate at or below `--target-pct` (default 1 %) |
| `recommended` | the least strict row that meets the target |

`control_summary/control_summary.png` shows the same as curves. With Kraken2 (`--classifier kraken2`) there is no score in the
output, so the table has one row: the chance-hit rate at the settings you classified with (repeat with other
`--confidence` values to compare).

**Letting the program choose (`--min-hitlen auto`).** `run`, `extract`, `taxa-table --per-read`, `panel-taxonomy`,
`classify-audit` and `full-pipeline` accept `--min-hitlen auto --control-summary DIR_OR_TSV` (the sealed
`control-summary` folder or its `control_summary.tsv`); `classify-reads` takes a number only. Make the summary with
`--min-hitlen-grid auto` (0, 18, 20, 22, 24, 25-30, 32, 35, 40) so that there are hit-length cells to choose from.

* When the summary also holds real reads, a cell qualifies when its chance-hit rate is at most `--auto-target-pct`
  (default 1.0 %) and its upper bound of the read-level FDR, 100 x chance-hit rate / share of real reads classified,
  is at most `--auto-target-fdr-pct` (default 1.0 %). Among those, the cell with the largest share of real reads
  classified beyond chance is taken (ties: lower chance-hit rate, then lower score, then shorter hit length).
* Without real reads, the least strict cell that meets `--auto-target-pct` is taken.
* A `--min-score N` given together with `auto` is kept, and only cells of that score are considered.

`full-pipeline` with `auto` makes the control reads and the summary itself and passes the chosen numbers on.

**Using the thresholds safely.** Once chosen, the same two numbers go to **both** places, so that no read is
lost between them:

```bash
unclassified-meta run --input-dir reads --min-score 49 --min-hitlen 22 \
    --refs refs --host plant=genome.fa -o filtered
unclassified-meta taxa-table --reports reports.tsv --per-read --min-score 49 --min-hitlen 22 \
    --nodes tax/nodes.dmp --names tax/names.dmp --taxonomy-name core --rank S -o filtered_taxa
# or, with centrifuger-quant reports instead of --per-read:
centrifuger-quant -x db/core -c S1.cfr.tsv --min-score 49 --min-length 22 --output-format 3 > S1.quant.kreport
```

Reads at or above the thresholds are in the taxon table; reads below them are in
`unclassified_reads/` and are explained by the pipeline. `taxa-table --merge-panel` checks that the two parts
add up (mode A above). Choose the thresholds per index and per data type: scores are on different scales for
nucleotide and protein indexes, and a protein index needs its own control run.

---

## 12. End-to-end 5-stage pipeline (`full-pipeline`, `preprocess`, `classify-reads`)

In addition to running each step independently, `unclassified-meta` chains the full 5-stage DNA/RNA metagenome and metatranscriptome workflow from raw FASTQ reads through host and rRNA depletion, core classification, unclassified contig recovery, panel quantification, cross-sample bleed-floor QC, and multi-framework differential abundance analysis. Every step seals its output folder (`MANIFEST.json` or `provenance.json`) last, and every downstream step verifies those SHA-256 checksums before reading.

### Complete 5-stage workflow diagram

![Five stages](figures/alg01_overview/alg01_overview.png)

[Worked example with 30 fragments](Read-assignment.md) · [Why compare ANCOM-BC2, ALDEx2 and LinDA?](Differential-abundance.md#why-three-methods)

### Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches

When `panel-quant` runs on the `unclassified_reads/` extracted by `run` (`reads_scope == "unclassified"`), every read in a sample belongs either to the classifier side or to the panel side, never both. With `--panel-taxonomy`, panel contigs that belong to a known species at or below `--rank` collapse into that taxon's row ("one organism, one feature"), while novel contigs stay distinct panel features:

![Joint EM](figures/alg12_joint_em/alg12_joint_em.png)

**1. Cohort & QC**

- Subcommand — `preprocess`
- What it runs — `fastp` (`-g` poly-G trim and `-y -Y 30` low-complexity filter ON by default) -> DNA: `Bowtie2 --local` vs. host (+ optional `--organelle-index` / `--organelle-species`); RNA: `BBDuk` + `SortMeRNA` (domain rRNA) -> `STAR` vs. host
- Sealed outputs — `01_preprocess/clean_reads/`, `samplesheet.clean.tsv`, `preprocess_summary.tsv` (`low_complexity_reads`, `after_host`)

**2. Core Classify**

- Subcommand — `classify-reads` (+ optional `control-reads`, `control-summary`, `classify-audit`)
- What it runs — `centrifuger` per-read pass (`-1/-2` paired, `-u` single-end, `-k`, `--hitk-factor`), plus optional reversed-read chance-hit calibration and threshold-enforced `.kreport` audit
- Sealed outputs — `02_classify/reports/*.cfr.tsv`, `samplesheet.classified.tsv`, `reports.tsv`, `classify_summary.tsv`

**3. Unclassified Recovery**

- Subcommand — `run`
- What it runs — Unclassified extraction, subsampling/pooling, `PenguiN` (DNA default; auto-switches to `MEGAHIT` above `--large-pool-reads` 50M pairs) or `rnaSPAdes` (RNA default) / `MEGAHIT` / `metaSPAdes` assembly, 10-layer adaptive-BLAST (`auto` -> `megablast` on >= 2 GB DB) + DUST-masked Kraken2 + `OX=` organelle/ITS/EukDetect2/protein classification, Bowtie 2 read-back
- Sealed outputs — `03_run/`

**4. Panel, Binning, EM & Merge**

- Subcommand — `contig-bin` (optional), `panel-build`, `panel-quant`, `panel-taxonomy`, `taxa-table`
- What it runs — Optional label-blind multi-evidence contig binning (`--contig-bins`), competitive Bowtie 2 panel, SQUAREM EM + imputations (`--ambiguous em --imputations M`), one-shot `panel-taxonomy --centrifuger-db`, and per-rank LCA + EM merged tables (`--merge-mode posthoc` default, or `joint-em`)
- Sealed outputs — `04_contig_bins/`, `04_panel/`, `04_quant_em/`, `04_ptx/`, `04_taxa_{G,S}_{lca,em}/`

**5. QC, DA, Tiers & Length Normalization**

- Subcommand — `taxa-uncertainty`, `bleed-floor`, `detection`, `da`, `da-robustness`, `effective-abundance` (optional)
- What it runs — Full-sample read bootstraps, cross-sample bleed floor, detection evidence (`NA` on unassessed panel-only LCA cells), ANCOM-BC2 with structural zeros and Rubin pooling (`--p-adjust BH`), cross-framework robustness (ANCOM-BC2, LinDA, ALDEx2; robust across three complementary differential abundance frameworks), and optional effective-length RPK / cellular relative abundance
- Sealed outputs — `05_taxa_{G,S}_unc/`, `05_bleed_{G,S}*/`, `05_detection_{G,S}/`, `05_da_{G,S}_em_sz/`, `05_rob_{G,S}/`

`full-pipeline` runs the stage commands of this table. It runs `control-reads` and `control-summary` only with
`classify.min_hitlen: auto`, and `contig-bin` only with `panel.run_contig_bin`; `classify-audit` and
`effective-abundance` are separate commands that you run on its output folders.

First follow the [input checklist](Run-guide.md#step-2-supply-the-files-that-the-template-leaves-empty) for references, taxonomy and metadata.
Generate a full YAML configuration template tailored to any of the four omics domains (`plant`, `human`,
`animal`, or host-free `environment`) and run all five stages (or start/stop at any stage with
`--from-stage` / `--to-stage`):

```bash
# 1. Print a 5-stage YAML template for your domain (plant | human | animal | environment)
unclassified-meta config --full --domain human > full_pipeline_human.yaml
unclassified-meta config --full --domain environment > full_pipeline_env.yaml

# Edit both files with the paths and metadata for the corresponding study.
# 2. Run all 5 stages end-to-end from raw reads
unclassified-meta full-pipeline -c full_pipeline_human.yaml --samples raw_samples.tsv -o full_out

# 3. Host-free environmental metagenome / mock community (no --host-index or --host needed)
unclassified-meta full-pipeline -c full_pipeline_env.yaml --domain environment --mode dna \
  --samples env_samples.tsv -o env_out

# 4. Or start from already host-depleted FASTQs (Stage 2) or pre-classified .cfr.tsv (Stage 3)
unclassified-meta full-pipeline -c full_pipeline_human.yaml --samples clean_samples.tsv \
  --from-stage classify --to-stage stats -o full_out
```

### Finding results and checking progress

Open **`full_pipeline_report.html`** in the output folder after a successful run. It links to the
output folders for completed steps, the configuration, the log and the overview figure.
When assembly ran, the report also links to `03_run/report.html` for read categories and Sankey diagrams.

* `full_pipeline_summary.tsv`<br>
  Stage, step, output folder, status and elapsed seconds. Times include setup between step boundaries. Skipped steps have zero elapsed time.
* `logs/full_pipeline.log`<br>
  Append-only log of commands, completed and skipped steps, timings and errors. Step logs contain the messages for that step.
* `figures/pipeline_overview/overview.png`, `.pdf`, `.svg`<br>
  Time by stage and read counts from the steps run in this invocation.
* `figures/pipeline_overview/input/`<br>
  `steps.tsv` and `reads.tsv` used to draw the figure. Each paired fragment counts once.
* `MANIFEST.json`<br>
  SHA-256 checksums for the completed summary, report, figure files and configuration. The running log is excluded because later runs append to it.

Read counts overlap across processing steps. For example, assembly input can be a subsample of the
unclassified reads. A panel-only or statistics-only invocation shows timings alone. Skipped stages
do not contribute values from earlier runs.

To redraw the figure from its checked inputs, use the same Python environment as the pipeline.
The script writes `redrawn/` beside itself and leaves the original results unchanged.

```bash
python full_out/figures/pipeline_overview/render.py
```

**`plant` (default)**

- Host genome required? — Yes
- Default rRNA & organelle sets (with `--refs`) — `plant_rrna.fasta`; Stage 3 `viridiplantae_organelle.fna` + `microbial_organelle_ox.fna`
- Default `--drop-lineage` — `Viridiplantae,Metazoa`
- Typical use — Plant metagenomes & metatranscriptomes

**`human`**

- Host genome required? — Yes
- Default rRNA & organelle sets (with `--refs`) — `metazoa_rrna.fasta`; Stage 1 `human_mitochondrion.fna`, Stage 3 `host_dietary_organelle.fna` + `microbial_organelle_ox.fna`
- Default `--drop-lineage` — `Metazoa`
- Typical use — Human gut, tissue, clinical metagenomics / RNA-seq

**`animal`**

- Host genome required? — Yes
- Default rRNA & organelle sets (with `--refs`) — `metazoa_rrna.fasta`; Stage 3 `host_dietary_organelle.fna` + `microbial_organelle_ox.fna` (add `--organelle-species mouse` etc. for Stage 1)
- Default `--drop-lineage` — `Metazoa`
- Typical use — Animal, livestock & model-organism microbiomes

**`environment`**

- Host genome required? — **No** (optional)
- Default rRNA & organelle sets (with `--refs`) — `eukaryote_rrna.fasta`; Stage 3 `microbial_organelle_ox.fna` (no host organelle depletion by default)
- Default `--drop-lineage` — *(none)*
- Typical use — Soil, water, wastewater, air & mock communities

For a standalone DNA analysis, the commands below keep the same read threshold through
classification, assembly and merging. Supply `raw.tsv`, the host index and FASTA, `refs/`,
the Centrifuger prefix and matching taxonomy, and a two-column genome size table.
The last step uses 250 bp as an example fragment length. Set it for your libraries.

```bash
unclassified-meta preprocess --mode dna --samples raw.tsv --host-index host_bt2_prefix -t 16 -o 01_preprocess
unclassified-meta classify-reads --samples 01_preprocess/samplesheet.clean.tsv \
  --centrifuger-db cfr_core_nt -k 5 --min-hitlen 28 -t 16 -o 02_classify
unclassified-meta classify-audit --reports 02_classify/reports.tsv \
  --min-hitlen 28 -o 02_classify_audit
unclassified-meta run --samples 02_classify/samplesheet.classified.tsv --mode dna --min-hitlen 28 \
  --refs refs --host plant=genome.fa --centrifuger-db cfr_core_nt --centrifuger-taxonomy tax -o 03_run
unclassified-meta contig-bin --run 03_run -o 04_contig_bins
unclassified-meta panel-build --run 03_run --contig-bins 04_contig_bins -t 16 -o 04_panel
unclassified-meta panel-quant --panel 04_panel --input-dir 03_run/unclassified_reads \
  --reads-scope unclassified --ambiguous em --imputations 10 -t 16 -o 04_quant_em
unclassified-meta panel-taxonomy --panel 04_panel --centrifuger-db cfr_core_nt \
  --nodes tax/nodes.dmp --names tax/names.dmp --min-hitlen 28 -t 16 -o 04_ptx
unclassified-meta taxa-table --reports 02_classify/reports.tsv --per-read \
  --nodes tax/nodes.dmp --names tax/names.dmp --taxonomy-name ncbi_core_nt \
  --min-hitlen 28 --rank S --assign em --imputations 10 --merge-panel 04_quant_em/counts.tsv \
  --panel-taxonomy 04_ptx/panel_taxonomy.tsv --merge-mode joint-em -o 04_taxa_S_em
unclassified-meta effective-abundance --table 04_taxa_S_em/merged \
  --panel 04_panel --size-table genome_sizes.tsv --fragment-length 250 -o 05_eff_abundance_S
```

**Stage 1 options.** `preprocess` trims 3' poly-G tails (NovaSeq / NextSeq; `--no-trim-poly-g` to skip) and
removes low-complexity reads with fastp (`-y -Y 30`; `--complexity-threshold N`, `--no-low-complexity-filter`
to skip). Both are on by default. Host organelle reads are removed after the host with `--organelle-index`
(a Bowtie 2 prefix or a FASTA) or `--organelle-species human,mouse --refs refs`; `full-pipeline --domain human`
uses `refs/organelle/human_mitochondrion.fna` when it exists.

The defaults of `taxa-table --assign lca`, `panel-quant --ambiguous ledger`, `taxa-table --merge-mode posthoc`
and `da --p-adjust BH` are unchanged. Defaults that changed: `preprocess` now trims poly-G tails and filters
low-complexity reads, Kraken2 masks low-complexity stretches of the contigs, and `--assembler auto` uses
MEGAHIT for DNA pools above 50 million read pairs. Optional Stage 1-2 tools (`fastp`,
`bbduk.sh`, `sortmerna`, `STAR`, `centrifuger`) are checked lazily only when those stages are invoked.

---

## 13. Troubleshooting / FAQ

**`ERROR: missing references ... Run unclassified-meta download-refs first`** — give `--refs refs` (the
folder made by `download-refs`) or the individual files, and a host genome with `--host`.

**`required tool(s) not on PATH`** — the environment is not active: `micromamba activate unclassified_meta`.

**`not Kraken2 per-read output ... pass the --output file, not the --report file`** — you gave the
summary report. Re-run Kraken2 with `--output sample.kraken2` (you can add `--report` as well).

**`N FASTQ records, but the classifier output has M reads`** (error) — the FASTQ must hold exactly the reads the
classifier saw. Use the same FASTQ files that went into the classifier, not trimmed or filtered copies.

**`mate files out of sync at record N`** (error) — R1 and R2 do not list the same reads in the same order.

**The assembler was killed / `std::bad_alloc` / out of memory** — lower `--subsample`, or request more
memory and raise `--memory`. MEGAHIT needs much less memory than rnaSPAdes; `--assembler megahit` also
works for RNA-seq.

**No samples detected with `--input-dir`** — check the file names (section 4A) and run
`unclassified-meta detect --input-dir DIR`.

**Can I use it without Kraken2/Centrifuge output?** Yes: give reads that are already unclassified (or
host-unmapped). The classifier columns in the tables are then 0.

**Can I add my own virus sequences?** Yes: `--extra-virus-fasta my_viruses.fa` (and `--tblastx` for
distant matches, if the file is small).

**Why are percentages computed on 1 million reads?** Assembly memory grows with the number of reads. One
million pairs per sample are enough for stable percentages of the major groups; the full unclassified
read set is still saved. Use `--subsample all` when you need rare groups.

**How do I rerun only the tables and figures?** Delete nothing; run the same command again — finished
steps are skipped and the tables, figures and report are rewritten.

**Downloads fail on a compute node.** Some clusters block outgoing connections on compute nodes. Run
`download-refs` on the login node (SILVA in particular), then point `--refs` at that folder.

---

## 14. Tools and citations

Please cite the tools the pipeline runs:

* PenguiN — Jochheim A. et al. (2024) Nucleic Acids Research 52: e44. doi:10.1093/nar/gkae260
* rnaSPAdes / SPAdes — Bushmanova E. et al. (2019) GigaScience 8: giz100. doi:10.1093/gigascience/giz100
* MEGAHIT — Li D. et al. (2015) Bioinformatics 31: 1674-1676. doi:10.1093/bioinformatics/btv033
* BLAST+ — Camacho C. et al. (2009) BMC Bioinformatics 10: 421. doi:10.1186/1471-2105-10-421
* DIAMOND — Buchfink B., Reuter K., Drost H.-G. (2021) Nature Methods 18: 366-368. doi:10.1038/s41592-021-01101-x
* minimap2 — Li H. (2018) Bioinformatics 34: 3094-3100. doi:10.1093/bioinformatics/bty191
* Bowtie 2 — Langmead B., Salzberg S.L. (2012) Nature Methods 9: 357-359. doi:10.1038/nmeth.1923
* SAMtools — Danecek P. et al. (2021) GigaScience 10: giab008. doi:10.1093/gigascience/giab008
* seqtk — https://github.com/lh3/seqtk
* Kraken2 — Wood D.E., Lu J., Langmead B. (2019) Genome Biology 20: 257. doi:10.1186/s13059-019-1891-0
* Centrifuge — Kim D. et al. (2016) Genome Research 26: 1721-1729. doi:10.1101/gr.210641.116
* Centrifuger — Song L., Langmead B. (2024) Genome Biology 25: 106. doi:10.1186/s13059-024-03244-4
* SILVA — Quast C. et al. (2013) Nucleic Acids Research 41: D590-D596. doi:10.1093/nar/gks1219
* Rfam — Kalvari I. et al. (2021) Nucleic Acids Research 49: D192-D200. doi:10.1093/nar/gkaa1047
* RefSeq — O'Leary N.A. et al. (2016) Nucleic Acids Research 44: D733-D745. doi:10.1093/nar/gkv1189
* UniProt — The UniProt Consortium (2025) Nucleic Acids Research 53: D609-D617. doi:10.1093/nar/gkae1010
* ANCOM-BC2 (panel workflow, `da`) — Lin H., Peddada S.D. (2024) Nature Methods 21: 83-91. doi:10.1038/s41592-023-02092-7
* lme4 (`da --rand-formula`) — Bates D. et al. (2015) Journal of Statistical Software 67(1). doi:10.18637/jss.v067.i01
* seqkit — https://github.com/shenwei356/seqkit
* Plotly, matplotlib, pandas.

## 15. Acknowledgements

Ideas for the reversed-read control, score thresholds for Centrifuger output, single-rank taxon tables and
random-effect support were contributed by Eli Holschbach.

License: MIT. Contact: Won Yim (wyim@unr.edu).

## Optional Rust helpers

Three small programs in [`native/`](../native) (`um-fragments`, `um-paf`, `um-em`; Rust 1.86) do the slowest loops.
The Python engine runs by default. Keep the same EM engine for all steps in one analysis.

```bash
cargo build --release --locked --manifest-path native/Cargo.toml
```

* The helpers are looked for in `$UNCLASSIFIED_META_NATIVE_DIR`, then in `native/target/release`, then on `PATH`.
  `UNCLASSIFIED_META_NATIVE=0` turns them off.
* `um-fragments` (SAM and classifier-output parsing, `classify-audit`, `control-summary`) and `um-paf` are used
  whenever they are found, and return the same values as the Python code.
* `um-em` is used only with `--engine native` (`panel-quant`, `taxa-table`, `full-pipeline`, the uncertainty
  commands; default `--engine python`). Its expected counts agree with the Python engine within the convergence
  tolerance; its random draws come from another generator. A step refuses EM tables that the other engine made.

Details and timings: [`native/um-fragments/README.md`](../native/um-fragments/README.md),
[`native/um-paf/README.md`](../native/um-paf/README.md), [`native/um-em/README.md`](../native/um-em/README.md).
