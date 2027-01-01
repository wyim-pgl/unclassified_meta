# Outputs explained

[한국어](ko/Outputs-explained.md) · [DAG](#dag) · [All stages](#output-folders) · [Run files](#run-files) · [Sankey](#sankey) · [Statistics](Differential-abundance.md#why-three-methods)

**Open the report in the directory you passed to `-o`.** Keep it with its subfolders so the relative links work.

- `full-pipeline` → `full_pipeline_report.html`<br>
  The DAG, completed steps and each step’s **Open first** link

- `run` → `report.html`<br>
  Totals, category counts, sequences and Sankey diagrams

- `extract` → `tables/input_summary.tsv`<br>
  Extracted fragments in `unclassified_reads/`. This command stops before assembly and plotting.

## DAG

The workflow DAG (directed acyclic graph) shows which steps supply data to later steps. Arrows show dependencies. The [Sankey](#sankey) uses band width to show quantities.

[![Classified reads go to the merge. Unclassified reads go through assembly and panel counting before the merge.](figures/workflow_dag/dag.png)](figures/workflow_dag/dag.pdf)

- **Top branch.** Read-level assignments supply the classifier counts. **Bottom branch.** Only unclassified fragments enter recovery. Stage 3 can assemble a subset. Stage 4 maps the full unclassified set back to the selected panel. The two branches meet in the [taxon table](Read-assignment.md).
- Both reports link to `figures/workflow_dag/dag.png`, `dag.pdf` and `dag.svg`. Standalone `run` shows the split, number used for assembly and contig count. A partial `full-pipeline` shows skipped stages with dashed borders. Only steps completed in this invocation have output links. Older reports need a new run with the updated code to show a DAG.
- `input/nodes.tsv` lists each node ID, its parents and its label. Run `python figures/workflow_dag/render.py` from the output root with the package active to redraw into `redrawn/`. Original files stay intact.

## Output folders

Every path below is relative to the full pipeline output. Only selected steps appear. **G** means genus and **S** means species. In the examples below replace `S` with `G` for genus results. Do not add counts across ranks or across steps.

### Run record and read processing

- **Output root**<br>
  `full_pipeline_summary.tsv` lists each step, status, path and elapsed seconds. Check `config.full.used.yaml` and `logs/full_pipeline.log` for settings and commands.

- `figures/pipeline_overview/`<br>
  `overview.png`, PDF and SVG show duration and counts. `input/steps.tsv` and `input/reads.tsv` supply the plotted values. `render.py` redraws them.

- `01_preprocess/`<br>
  `preprocess_summary.tsv` follows raw → after fastp → after rRNA → after host → clean. `clean_pct` is 100 × clean/raw. `samplesheet.clean.tsv` points to `clean_reads/`.

- `02_classify/`<br>
  `classify_summary.tsv` counts assignments after thresholds. `reports/*.cfr.tsv` holds individual calls. `reports.tsv` lists them. `samplesheet.classified.tsv` connects them to reads.

- `02_control_reads/`, `02_control_classify/`, `02_control_summary/`<br>
  Optional calibration. Follow `control_samples.tsv` to `reports.tsv` and `control_summary.tsv` for the cutoff.

- `03_run/`<br>
  [`report.html` and the full file list](#run-files). This folder is the standalone `run` output.

### Panel and merged tables

- `04_contig_bins/` is optional. `contig_bins.tsv` links contigs to bins. `bin_summary.tsv` and `split_diagnosis.tsv` explain the grouping.
- `04_panel/` holds `panel.fa`, its `index/`, `features.tsv`, `seq2feature.tsv` and `decoys.tsv`. Start with the list of features, then trace each sequence to its feature or decoy.
- `04_quant_em/ledger.tsv` accounts for assignments, ties, decoys and unmapped reads. `counts.tsv` is the panel matrix. Compare `unique_counts.tsv` and `equivalence_classes.tsv` to see which counts rely on EM.
- `04_ptx/panel_taxonomy.tsv`, when requested, links features to taxa. `04_taxa_S_lca/` is the conservative classifier summary. `04_taxa_S_em/` contains the classifier EM counts, features, ledger and optional `imputations/`.
- **Before testing**, open `04_taxa_S_em/merged/reconciliation.tsv`. Check that each sample balances and review `merged/merge_summary.tsv`. `merged/counts.tsv` contains features by sample and `merged/features.tsv` explains the row IDs. `collapsed.tsv`, when present, shows shared taxa. Do not add the classifier table to this merged table again.

### Group comparisons

- `05_taxa_S_unc/`<br>
  `assignment_support.tsv` for unique evidence and `em_bootstrap_abundance.tsv` for variability. `bootstrap/` and `realizations/` contain repeated draws.

- `05_bleed_S/` and `05_bleed_S_merged/`<br>
  `bleed_by_group.tsv` summarizes potential sample leakage for classifier and merged counts respectively. Inspect `bleed_flags.tsv` for flagged values.

- `05_detection_S/`<br>
  `detection_summary.tsv` summarizes presence. `detection_by_sample.tsv` shows which samples support it.

- `05_da_S_em_sz/`<br>
  `ancombc2_results.tsv` gives effects and adjusted P values. Check `structural_zeros.tsv` and `mi_results.tsv` when enabled. See the `volcano` and `feature_abundance` plots for effects and sample shares. Check `warnings.txt` and `session_info.txt` before interpretation.

- `05_rob_S/`<br>
  Start with `robustness_summary.tsv`, then `cross_method_concordance.tsv` and `fit_status.tsv`. [How to read the three methods](Differential-abundance.md#why-three-methods).

<details><summary>Other commands you may run separately</summary>

`detect` produces `samplesheet.detected.tsv`. `download-refs` and `seal-refs` record reference versions in `REFS_VERSION.tsv`. `config` prints a template. `classify-audit` produces `classification_audit_summary.tsv`. `verify-taxon` writes `competitive_summary.tsv` and `competitive_hits.tsv`.

`effective-abundance` writes `effective_abundance.tsv` for length-adjusted comparisons. Keep the original counts for group tests. `em-uncertainty` writes `em_bootstrap_abundance.tsv`. `strain-evidence` reports `viral_strain_clusters.tsv`. `da-resolutions` compares grouping choices in `multi_resolution_robustness.tsv`. See [all commands](Run-guide.md).

</details>

## Run files

Inside `03_run/` or a standalone output folder, check **input_summary.tsv → read_category_by_sample.tsv → reference_by_sample.tsv**. They answer how many fragments entered, which categories explain them and which references support those categories.

<details><summary>Expand the file tree</summary>

```
results/
  report.html                  one-page summary: tables, bar chart, links to the Sankey diagrams
  samplesheet.used.tsv         the samples as the pipeline understood them
  config.used.yaml             every setting of this run (references, thresholds, subsample ...)
  references.used.json         the reference files of this run, with sizes and checksums
  MANIFEST.json                the seal of the run: checksums of the contigs and tables, written last
  unclassified_reads/          the unclassified reads of every sample (all of them, not the subsample)
     S1_R1.fastq.gz  S1_R2.fastq.gz     paired samples
     S3.fastq.gz                        single-end samples
     MANIFEST.json                      the seal of this folder
  tables/
     input_summary.tsv
     read_category_by_sample.tsv
     reference_by_sample.tsv
     contig_category.tsv
     contig_counts.tsv
     contig_names.tsv
     marker_cross_check.tsv      optional marker evidence
     resources.tsv
  figures/
     read_categories.png, .pdf, .svg
     workflow_dag/               dag.png, dag.pdf, dag.svg, render.py and input/nodes.tsv
     sankey_all_samples.html
     sankey/<sample>.html
  contigs/contigs.fa           the assembled contigs (contig_000001 ...)
  logs/pipeline.log            every command that was run, with times
  work/                        intermediate files
```

</details>

## Sankey

**Where does this result come from?** `run` maps selected unclassified fragments back to assembled contigs, totals their categories and draws the report. In `full-pipeline` this happens in **stage 3**, before panel counting, EM merging and group tests. Those later estimates do not feed this chart.

1. Open `example_out/report.html` in a browser. For a full run, open `full_pipeline_report.html` and follow **Read categories and Sankey diagrams** to `03_run/report.html`.
2. Under **Sankey diagrams (interactive)** select **sankey_all_samples** for the pooled file `figures/sankey_all_samples.html` or **S1** for `figures/sankey/S1.html`. Replace `S1` with your sample ID from `samplesheet.used.tsv`.
3. Hover over a band to see its count. For paired-end data both mates together count once. The chart loads Plotly over the internet. Without a connection use `figures/read_categories.png` or [enable static Sankey PNGs](How-to-install.md#optional-static-sankey-images) before running.

![Simplified pooled example showing 12,997 viral fragments](figures/example_sankey/example_sankey.png)

### Follow S1 through the three tables

Look in the `tables/` folder of the [worked example](Quick-start.md).

- **Input → classified or unclassified** · 7,330 = 1,300 + 6,030 pairs<br>
  `input_summary.tsv`

- **Unclassified → virus** · 4,500 ÷ 6,030 = **74.6%**<br>
  `read_category_by_sample.tsv`

- **Virus → closest matches** · 3,000 to A and 1,500 to B<br>
  `reference_by_sample.tsv`, column `pct_S1`

The same 4,500 pairs are **61.4% of all 7,330 S1 pairs**. Only the denominator changed. A closest match is sequence evidence. In this example A matches at nucleotide level and B at protein level.

In the pooled chart, 19,640 input fragments split into 2,134 classified and 17,506 unclassified. The viral branch is 4,500 + 4,800 + 3,697 = **12,997 of 17,506 (74.2%)**. This is a ratio of totals. Averaging the three sample percentages would give equal weight to libraries of different sizes.

<details><summary>How subsampling and the final reference bands work</summary>

With `--subsample all`, `n_virus` and `est_virus` agree. If 100 of 1,000 selected fragments match and 6,000 were unclassified, `frac_virus` = 0.10 and `est_virus` = round(0.10 × 6,000) = 600. The diagram shows the estimated 600. Each sample is scaled before pooling. Rounding categories separately can leave a small difference in the sum.

The last column uses each reference's `pct_<sample>` divided by 100 and multiplied by that sample's unclassified count. Within a microbial category the diagram labels up to eight hits with at least 1% of that category's reference weight. Remaining hits share an “other” band. [Counting and plotting code](../src/unclassified_meta/plots.py)

</details>

## The categories

Every contig, and every read that belongs to it, gets one of these labels:

| Category | Meaning |
|---|---|
| `host:NAME` | the contig aligns to the host genome you gave as `NAME` |
| `rRNA` | ribosomal RNA matching the selected reference |
| `organelle` | host or food plastid or mitochondrial genome (only with `--organelle` or `--organelle-species`) |
| `virus` | similar to a virus genome or a virus protein, or to a sequence of `--extra-virus-fasta` or `--viroid` |
| `bacteria`, `fungi`, `human`, ... | assigned by Centrifuger or Kraken2 (only with `--centrifuger-db` or `--kraken2-db`) |
| `protein` | similar to a plant protein, but not found in the host genome |
| `unclassified` | a contig that matches none of the references |
| `not_assembled` | a fragment that did not map back to a retained contig |

## tables/input_summary.tsv

One row per sample.

```
sample  paired  classifier  total_reads  classified_reads  low_score_reads  no_hit_reads  unclassified_reads  reads_used
S1      True    kraken2     7330         1300              0                6030          6030                6030
S2      True    centrifuge  6680         834               0                5846          5846                5846
S3      False   none        5630         0                 0                5630          5630                5630
```

* `total_reads`: reads, or read pairs, in the classifier output.
* `classified_reads`: reads the classifier had assigned, and that pass `--min-score` and `--min-hitlen`.
* `low_score_reads`: reads that were assigned, but only below those thresholds; 0 without thresholds.
* `no_hit_reads`: reads that were not assigned at all.
* `unclassified_reads`: `low_score_reads` + `no_hit_reads`, the reads this pipeline works on.
* `reads_used`: after subsampling.

`classified_reads` + `low_score_reads` + `no_hit_reads` always equals `total_reads`.

## tables/read_category_by_sample.tsv

The main result. For each category there are three columns:

* `n_<category>`: reads counted;
* `frac_<category>`: fraction of the reads used. The fractions of a sample add up to 1;
* `est_<category>`: the fraction applied to all unclassified reads of the sample.

## tables/reference_by_sample.tsv

Which reference the contigs matched best, for example the virus name.

```
category       best_hit              best_hit_title                              n_contigs  reads_pooled  blastn_identity  diamond_identity  minimap2_identity
host:testhost  chr1                  chr1                                        1          2866                                             99.99
virus          NC_900001.1           NC_900001.1 Test virus A, complete genome   1          9500          89.78
virus          YP_900002.1           YP_900002.1 polyprotein [Test virus B]      1          3497                           100.0
```

The file also has the columns `pct_of_reads_used_pooled`, `tblastx_identity` and one `pct_<sample>` per sample; they are left out above. The four identity columns are the average identity of the matching contigs, weighted by reads and kept apart by method: `blastn_identity` and `minimap2_identity` are nucleotide identity, `tblastx_identity` and `diamond_identity` amino-acid identity. **Low nucleotide identity, for example 70-85 % for a virus, means a relative of that reference, not the same strain or species.** A `best_hit` that starts with `YP_` or `NP_` is a protein: the contig was found only at the protein level.

## tables/contig_category.tsv

One row per contig: `length`, `category`, `layer` (the check that assigned it), `method` (`blastn`, `blastn_extra`, `blastn_viroid`, `diamond_blastx`, `minimap2`, `kraken2` ...), `best_hit`, `best_hit_title`, `identity` and `cover` (fraction of the contig that is aligned). Five further columns help to judge a contig: `circular_overlap_bp` and `circular_unit_len` (the two ends of the contig repeat each other, as in a circular sequence), `short_contig` (shorter than 1,000 bp), `protein_only` (found by DIAMOND blastx only) and `reliability_note`. For an unclassified contig that looks circular with a unit of 120-600 nt the run prints a warning that points to `--viroid`.

## tables/contig_counts.tsv, tables/contig_names.tsv and tables/resources.tsv

* `contig_counts.tsv`: read counts, contig x sample, as counted (not scaled, not rounded). One read pair counts once: for the contig of mate 1, or of mate 2 when only mate 2 aligned.
* `contig_names.tsv`: the new contig name, the assembler's original name and the length.
* `resources.tsv`: the assembler's peak memory (`max_rss_gb`), run time (`wall`), the estimate made beforehand (`estimated_gb`) and the number of contigs kept.
  Read `wall` as minutes:seconds or hours:minutes:seconds. For example, `0:02.80` is 2.80 seconds and `0:01:30` is 90 seconds. A plus sign separates component times. `max_rss_gb` reports peak memory in GiB.

## figures/read_categories.png

![bar chart](figures/example_read_categories/example_read_categories.png)

* **Panel A**: one bar per sample. The colours show what the unclassified reads are, in percent of the unclassified reads.
* **Panel B**: the same in percent of *all* reads. The reads the classifier had already assigned are dark grey. A sample without classifier output, such as S3, has no dark grey part.

## unclassified_reads/

The unclassified reads of each sample as gzipped FASTQ, ready for any other analysis. For a sample without classifier output, where every read is unclassified, the file is a full copy of your input, never a link. `unclassified-meta extract` stops after this step: it writes this folder, `tables/input_summary.tsv`, the sample sheet and the log, and does no assembly.

## Sealed folders: MANIFEST.json and provenance.json

Every command writes the manifest of its output folder last (`MANIFEST.json`, or `provenance.json` for a panel and its counts), with the checksums of the files that later commands read. Every later command checks the manifest before it reads the folder, and stops when a file is missing or was changed. Do not edit files inside an output folder; copy them first. A folder without a manifest is the folder of a command that did not finish: run it again. The slide is on [Overview, sealing, Stage 1](Algorithms-1-Overview-sealing-and-preprocessing.md).

## Disk space

Plan for the unclassified reads (about the size of the input FASTQ files times the unclassified fraction), the references, and `work/`, which needs roughly 2-3 times the size of the pooled reads during assembly. The pooled reads are deleted at the end unless you add `--keep-work`.
