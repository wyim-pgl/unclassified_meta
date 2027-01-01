[Home](Home.md) · [Installation](How-to-install.md) · [Three-sample example](Quick-start.md)

## Choose a starting point

For the complete list of 27 commands see the [five-stage guide](Run-guide.md). Run `unclassified-meta COMMAND --help` with a name from this table.

| Starting material or question | Commands in order |
|---|---|
| FASTQ with or without per-read output | `detect` → `extract` to stop at FASTQ, or `run` for a report |
| New or previously prepared references | `download-refs` or `seal-refs` |
| Reuse settings | `config` → edit YAML → `run -c` |
| Chance matches in classifier output | `control-reads` → external classifier → `control-summary` |
| Common targets across samples | `panel-build` → `panel-quant` |
| One count per taxon | `taxa-table` alone, or `panel-taxonomy` before merging panel counts |
| Replicated groups | `da` |
| Evidence for small counts or zeros | `bleed-floor` → `detection` |
| Assignment uncertainty | `em-uncertainty` for panel counts or `taxa-uncertainty` for taxon counts → `da-robustness` |
| Sensitivity to operational cluster definitions | `strain-evidence` → repeat panel analysis at each resolution → `da-resolutions` |

The [statistics page](Differential-abundance.md) gives the command sequences for the last six rows.

For raw reads use `preprocess` and `classify-reads` or start `full-pipeline`. The separate checks are `classify-audit`, `verify-taxon`, `contig-bin` and `effective-abundance`.

## Your own reads

Place the FASTQ files in `reads/`. Pair names such as `leaf_R1.fastq.gz` and `leaf_R2.fastq.gz`. A single-end sample can be `root.fastq.gz`. Use the exact FASTQ files supplied to the classifier, in the same order.

| File to put beside `leaf_R1.fastq.gz` | Source |
|---|---|
| `leaf.kraken2` | Kraken2 per-read `--output` |
| `leaf.centrifuge` | Centrifuge `-S` |
| `leaf.cfr` | Centrifuger standard output |
| No classifier file | All supplied reads enter the unclassified pool |

Use only one per-read file per sample. Summary reports go to `taxa-table`. Check the detected file names, especially samples marked `none`.

```bash
unclassified-meta detect --input-dir reads -o check
cat check/samplesheet.detected.tsv
unclassified-meta extract --samples check/samplesheet.detected.tsv -o extracted
```

For custom names, copy the [sample sheet template](https://github.com/wyim-pgl/unclassified_meta/blob/main/config/samples_example.tsv). Use tab-separated columns `sample`, `r1`, `r2`, `classifier_output` and `classifier`. Paths are relative to the sheet. Use `.` for unavailable files and `none` when there is no classifier. Check `extracted/tables/input_summary.tsv`.

## References and assembly

For new references, use a machine with internet access. The dry run lists the planned files. The second command downloads and indexes the reference sets. Keep `refs/REFS_VERSION.tsv`.

```bash
unclassified-meta download-refs --outdir refs --dry-run
unclassified-meta download-refs --outdir refs --threads 8
```

If you already have the [required layout](Reference.md#3-references-required), keep the entire directory with its manifests. For a manually prepared directory, check its source releases and run `unclassified-meta seal-refs refs` with the corresponding `--version NAME=VERSION` entries. The host FASTA and classifier databases are separate. Use `--domain environment` for host-free data. For index-only recovery, see the [reference guide](How-to-get-references.md).

Choose **one** mode for a real dataset. Replace `genome.fa` with the host genome. `--samples` and `--input-dir` are alternatives. Use one output directory per analysis.

```bash
unclassified-meta run --input-dir reads --refs refs --host plant=genome.fa \
  --mode rna -t 8 --memory 32 -o results
```

```bash
unclassified-meta run --samples check/samplesheet.detected.tsv --refs refs --host plant=genome.fa \
  --mode dna --assembler megahit -t 8 --memory 32 -o results_dna
```

- `--assembler auto` selects `rnaspades` for RNA and `penguin` for DNA. Above 50 million pooled DNA fragments it selects `megahit`. The example selects MEGAHIT explicitly. Other choices are `rnaviralspades`, `rnaspades+rnaviralspades` and `metaspades`. Check the assembler's paired-read requirements before changing modes.
- `--subsample` defaults to 1,000,000 pairs or single reads per sample. `--subsample all` uses every unclassified fragment. Review [memory and disk estimates](Reference.md#9-memory-time-and-disk).
- To add a contig classifier, supply `--kraken2-db db/k2` or `--centrifuger-db db/core --centrifuger-taxonomy tax`. The latter needs a prefix and its matching `tax/nodes.dmp` and `tax/names.dmp`.
- For settings shared across runs, save `unclassified-meta config > settings.yaml`, edit the references and use `unclassified-meta run -c settings.yaml --input-dir reads -o configured`. Explicit CLI flags override YAML.

## Check classifier thresholds

Make reversed controls, classify them with the same index and settings as the original reads, then summarize the per-read output. This example assumes paired sample `leaf`, a Centrifuger index prefix `db/core` and five candidate assignments per read.

```bash
unclassified-meta control-reads --input-dir reads --n-reads 100000 -o control
centrifuger -x db/core -k 5 -1 control/control_reads/leaf_ctrl_R1.fastq.gz \
  -2 control/control_reads/leaf_ctrl_R2.fastq.gz > leaf_ctrl.cfr.tsv
unclassified-meta control-summary leaf_ctrl.cfr.tsv --min-hitlen-grid 0,20,25,30 -o control_summary
```

For single-end reads use `-u`. Review the [chance-hit table](Reference.md#11-checking-classifier-thresholds-with-reversed-control-reads). Apply matching `--min-hitlen` and `--min-score` values to extraction and taxon counting for Centrifuge or Centrifuger. Both default to zero. Kraken2 has its own classification settings.

## Slurm

Save this as `run.sbatch` and submit with `sbatch run.sbatch` from the directory containing `reads/`, `refs/` and `genome.fa`. Adjust resources and site account settings. Install micromamba and the environment on a filesystem visible to compute nodes.

```bash
#!/bin/bash
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=1-00:00:00
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"
micromamba run -n unclassified_meta unclassified-meta run --input-dir reads \
  --refs refs --host plant=genome.fa --mode rna -t "$SLURM_CPUS_PER_TASK" \
  --memory 32 -o batch_results
```

Check `sacct -j JOB_ID --format=JobID,State,ExitCode,MaxRSS,ReqMem,Elapsed,Timelimit`, the log, `batch_results/report.html`, `tables/input_summary.tsv` and `MANIFEST.json` under the output directory. Verify sample names and totals. For an interrupted analysis, rerun the same command in the same directory after the earlier process exits. Keep manifests together with the files they describe.
