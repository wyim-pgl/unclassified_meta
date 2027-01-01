[Home](Home.md) · [한국어](ko/Tools.md) · [Installation](How-to-install.md) · [Download references](How-to-get-references.md)

## Which programs do I need?

**The [three-sample example](Quick-start.md) starts at stage 3.** It supplies read assignments and tiny references. You can run it in the base environment without installing the raw-read tools or R.

| What you have | Where to start |
|---|---|
| Raw FASTQ | Stage 1. Filter reads, then classify them. |
| Clean FASTQ | Stage 2. Use `--from-stage classify`. |
| FASTQ and matching per-read calls | Stage 3. Use `run` or `--from-stage assemble`. |
| A summary without read IDs | Use `taxa-table` for counts. Extraction requires individual read IDs. |

`command -v fastp bbduk.sh sortmerna STAR centrifuger penguin` only checks which executables your shell can find. A path means an executable is available. This check neither runs the analysis nor confirms that the databases are present.

## 1. Clean raw reads

For RNA with an rRNA reference and host genome, the usual order is **fastp → BBDuk → SortMeRNA → STAR**. For DNA with a host genome, use **fastp → Bowtie 2**. A host-free `environment` analysis can omit host removal.

| Program | What passes to the next step |
|---|---|
| `fastp` | Trims poor ends and filters low-quality or low-complexity reads. The retained FASTQ goes to the next filter. |
| BBDuk (`bbduk.sh` in `bbmap`) | Screens RNA reads for short sequence matches to ribosomal RNA (rRNA). Passes the remaining reads to SortMeRNA. |
| `sortmerna` | Aligns the remaining reads to the rRNA reference for a second check. Keeps the nonmatching reads. |
| `STAR` | Aligns RNA reads to the host, allowing for splice junctions. Keeps reads left unmapped by the host alignment. |
| `bowtie2` and `samtools` | Remove host matches from DNA and recover the remaining FASTQ. Bowtie 2 also handles optional organelle removal. |

BBDuk and SortMeRNA run in sequence when RNA and an rRNA reference are supplied. `preprocess.skip_bbduk` and `preprocess.skip_sortmerna` control them separately. See `01_preprocess/preprocess_summary.tsv` for retention and `samplesheet.clean.tsv` for the files passed on.

## 2. Assign reads

`centrifuger` searches cleaned fragments against the supplied core index. `02_classify/reports/*.cfr.tsv` records per-read candidates. `reports.tsv` lists those reports and `samplesheet.classified.tsv` pairs them with FASTQ. The threshold decides which reads go to assembly.

Already have Kraken2, Centrifuge or Centrifuger per-read files? [Pair them with FASTQ](How-to-prepare-input.md) and use `run`. Kraken2 can also check assembled sequences. Bracken and `centrifuger-quant` are [comparison methods](Benchmarks.md#public-mock-communities). The pipeline fits its own EM.

## 3. Explain unclassified reads

| Program | What it produces or checks |
|---|---|
| `seqtk` | Selects reads for assembly when subsampling is requested. All extracted fragments remain in `unclassified_reads/`. |
| `penguin` (PenguiN in `plass`) | Joins DNA reads into contigs. With automatic selection it handles pools of up to 50 million reads or pairs. |
| MEGAHIT, metaSPAdes | MEGAHIT takes larger DNA pools automatically. Either assembler can be selected explicitly. |
| rnaSPAdes | The automatic RNA assembler. The assembled sequences go to `contigs/contigs.fa`. |
| `minimap2` | Checks contigs against the host genome. This catches host sequence that reached assembly. |
| BLAST+ | `makeblastdb` indexes nucleotide references. `blastn` checks rRNA, organelles and viral sequences. Optional `tblastx` compares translated sequences. |
| DIAMOND | Compares translated contigs with protein references. A protein match can explain a sequence even when its species is uncertain. |
| Bowtie 2 | Maps the selected fragments back to contigs. Counts by sample feed the [Sankey diagrams](Outputs-explained.md#sankey). |

## 4. Count without double counting

`panel-build` groups selected sequences into features and adds competing sequences called decoys. `seqkit` or `samtools faidx` retrieves sequences. Bowtie 2 maps the unclassified reads to the panel. Optional Centrifuger checks link features to taxa. `taxa-table` merges the two sources. [See how 30 fragments are counted](Read-assignment.md).

## 5. Compare groups

Stop at `--to-stage panel` for counts. With replicated groups and metadata, R runs [ANCOM-BC2, ALDEx2 and LinDA](Differential-abundance.md#why-three-methods). Python builds the tables and reports. Plotly draws interactive HTML. Kaleido adds optional PNG copies of Sankey diagrams.

Optional Rust helpers speed up fragment counting (`um-fragments`), alignment summaries (`um-paf`) and EM (`um-em` with `--engine native`). [Compare measured times](Benchmarks.md#computing-time) or open the [output guide](Outputs-explained.md).
