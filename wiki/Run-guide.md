[Home](Home.md) · [Installation](How-to-install.md) · [한국어 실행 안내](ko/How-to-run-and-choose-options.md)

[Tools by stage](Tools.md) · [Download references](How-to-get-references.md) · [Workflow DAG and file guide](Outputs-explained.md) · [LCA and EM](Read-assignment.md)

## Introduction

Start at the stage that matches your inputs. Use `git rev-parse HEAD` and `unclassified-meta --help` to record the revision and available commands.

![Five-stage workflow](figures/alg01_overview/alg01_overview.png)

| Starting point | Commands | Guide |
|---|---|---|
| Test data | `detect`, `extract`, `run` | [Local example](Quick-start.md) |
| Reference files | `download-refs`, `seal-refs` | [Reference layout](How-to-get-references.md) |
| Raw FASTQ | `config`, `full-pipeline` or `preprocess` → `classify-reads` → `run` | [Five stages](#walk-through-example) |
| Per-read assignments | `control-reads`, `control-summary`, `classify-audit` | [Thresholds](How-to-run-and-choose-options.md#classifier-thresholds---min-score-and---min-hitlen) |
| Assembled sequences | `verify-taxon`, `contig-bin`, `panel-build`, `panel-quant` | [Separate analyses](#separate-analyses) |
| Classifier and panel counts | `panel-taxonomy`, `taxa-table`, `effective-abundance` | [Taxon tables](Differential-abundance.md) |
| Replicated groups | `bleed-floor`, `detection`, `da` | [Statistics and metadata](Differential-abundance.md) |
| Assignment and clustering checks | `em-uncertainty`, `taxa-uncertainty`, `da-robustness`, `strain-evidence`, `da-resolutions` | [Sensitivity analyses](Differential-abundance.md) |

## Installation

The [base environment](../environment.yml) includes PenguiN from `plass` and the other assemblers. Raw DNA preprocessing adds fastp. For RNA add BBDuk (BBMap), SortMeRNA and STAR. Stage 2 uses Centrifuger. For the complete tool set run the [additional install](How-to-install.md#optional-programs-for-stages-1-and-2), then check the executable paths. [See the input and output of each tool](Tools.md).

```bash
command -v fastp bbduk.sh sortmerna STAR centrifuger penguin
unclassified-meta full-pipeline --help
```

Stage 5 needs [the R environment](How-to-install.md#optional-the-r-environment-for-differential-abundance). The [MaAsLin 3 instructions](Reference.md#maaslin-3-fourth-method) include the source checksum, installation into the same R environment and integration tests. For the fourth method, select `--methods ancombc2,aldex2,linda,maaslin3` on `da-robustness`. Optional [Rust helpers](Reference.md#optional-rust-helpers) require Rust 1.86 or later and Cargo. Use the same EM engine for the entire analysis.

## Walk-through example

These are templates for your data. Use the [local example](Quick-start.md) first if you have no classifier index.

#### Step 1. Choose a domain and check sample names

```bash
unclassified-meta detect --input-dir reads -o check
unclassified-meta config --full --domain plant > study.yaml
```

Choose `plant`, `human`, `animal` or `environment`. The [annotated templates](../configs/domains) list the fields. Set `mode` explicitly to `rna` or `dna`. Use the same working directory for relative configuration paths. Read paths in [a sample sheet](How-to-prepare-input.md) are relative to that sheet.

#### Step 2. Supply the files that the template leaves empty

* `preprocess.host_index`<br>
  Host FASTA, Bowtie 2 prefix for DNA or STAR genome directory for RNA. Optional for host-free `environment` samples.
* `preprocess.rrna`<br>
  For RNA, a matching rRNA FASTA, or supply a reference bundle with the domain-specific rRNA file.
* `classify.centrifuger_db`<br>
  Centrifuger core index prefix.
* `classify.nodes`, `classify.names`, `classify.taxonomy_name`<br>
  Matching taxonomy files and the name of this taxonomy release.
* `assemble.references.refs_dir`<br>
  Prepared reference directory, e.g. `refs` for a plant run. Specify separate reference paths as needed.
* `assemble.references.host`<br>
  Host FASTA list, e.g. `["plant=genome.fa"]`. This field is separate from the stage 1 index. Leave `[]` for host-free samples.
* `stats.metadata`, `stats.group`, `stats.reference_level`<br>
  TSV containing `sample` and the group column, that column's name, and the baseline group. Add `unit`, `formula` or `rand_formula` according to the design.

#### Step 3. Run through the panel or include statistics

Choose one endpoint. The first command stops after counting and needs no R. The second includes the statistical analysis for replicated samples. The resource settings in the YAML must fit the machine and index.

```bash
unclassified-meta full-pipeline -c study.yaml --samples check/samplesheet.detected.tsv \
  --to-stage panel -o counts_only
```

```bash
export UNCLASSIFIED_META_RSCRIPT="$(micromamba run -n unclassified_meta_r which Rscript)"
unclassified-meta full-pipeline -c study.yaml --samples check/samplesheet.detected.tsv -o study_out
```

For cleaned reads start at `--from-stage classify` with a clean sheet. For a sheet that includes per-read outputs use `--from-stage assemble`. Later restarts need the corresponding verified upstream outputs. See [the stage and output map](How-to-run-and-choose-options.md#the-five-stage-pipeline-full-pipeline).

## Results explained

Start at `full_pipeline_summary.tsv` and `full_pipeline_report.html`. Check the sample totals in `03_run/tables/input_summary.tsv`. Inspect the per-rank reconciliation in `04_taxa_S_em/merged/reconciliation.tsv` before reading statistical results. Preserve complete output directories with their manifests.

## Advanced topics

### Separate analyses

These commands assume the completed run above. The audit below uses the default stage 2 hit length of 25. For another cutoff use the value recorded for that run. Standalone `run` defaults to zero. Select `--min-hitlen auto` explicitly for control-based calibration.

```bash
unclassified-meta classify-audit --reports study_out/02_classify/reports.tsv --min-hitlen 25 -o audit
unclassified-meta contig-bin --run study_out/03_run -o bins
```

Inspect `audit/classification_audit_summary.tsv`. To include bins in a new full analysis, set `panel.run_contig_bin: true`. Set `panel.merge_mode: joint-em` for joint estimation or keep `posthoc` for the default merge. For DNA, automatic assembly switches from PenguiN to MEGAHIT above 50 million pooled fragments. Set `assemble.assembler: penguin` explicitly to repeat a PenguiN analysis at any pool size.

For a competitive check, supply the query sequences, target and competing reference FASTAs. For length-adjusted abundance, supply a two-column ID and genome-length TSV and replace 250 with your fragment length in bases.

```bash
unclassified-meta verify-taxon --query hits.fa --target candidate=target.fa \
  --competitor plastid=plastid.fa -o verify
unclassified-meta effective-abundance --table study_out/04_taxa_S_em/merged \
  --panel study_out/04_panel --size-table genome_sizes.tsv --fragment-length 250 -o effective
```

Keep the original count tables as inputs to `da`. See the [benchmark suites](../benchmarks/README.md) for separate evaluation runs and the [Slurm example](How-to-run-and-choose-options.md#running-on-a-cluster-slurm) for batch execution.

## Real-world examples

See [two public mock communities](Benchmarks.md#public-mock-communities) and [cactus RNA-seq](Real-world-examples.md).
