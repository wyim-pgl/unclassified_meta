# Differential abundance of viruses and selected taxa

[Why three methods?](#why-three-methods) · [Count 30 fragments](Read-assignment.md) · [Find the results](Outputs-explained.md#group-comparisons)

## Table of contents
* [Introduction](#introduction)
* [Installation](#installation)
* [Walk-through example](#walk-through-example)
   - [Step 1. Build the panel](#step-1-build-the-panel)
   - [Step 2. Count all reads of every sample](#step-2-count-all-reads-of-every-sample)
   - [Step 3. Write the metadata file](#step-3-write-the-metadata-file)
   - [Step 4. Test for differences](#step-4-test-for-differences)
* [Results explained](#results-explained)
* [Advanced topics](#advanced-topics)
   - [Adding the classifier's taxa: taxa-table](#adding-the-classifiers-taxa-taxa-table)
   - [Reads that fit several taxa: EM and imputations](#reads-that-fit-several-taxa-em-and-imputations)
   - [Zeros and the evidence behind them: detection](#zeros-and-the-evidence-behind-them-detection)
   - [Reads leaked from other libraries: bleed-floor](#reads-leaked-from-other-libraries-bleed-floor)
   - [Read bootstrap of the whole table: taxa-uncertainty](#read-bootstrap-of-the-whole-table-taxa-uncertainty)
   - [Three methods on the same table: da-robustness](#three-methods-on-the-same-table-da-robustness)
   - [Counts per genome length: effective-abundance](#counts-per-genome-length-effective-abundance)
   - [Further commands](#further-commands)
* [Limits to keep in mind](#limits-to-keep-in-mind)
* [Algorithms in slides](#algorithms-in-slides)

## Why three methods?

**`da` tests for a group difference with ANCOM-BC2. `da-robustness` checks whether that finding depends on the statistical model.** A sample with twice as many reads can have twice the counts without a change in community composition. Also, when one taxon takes up more of the library, the shares of other taxa can fall. The three methods handle these effects differently.

| Method | What it checks |
|---|---|
| ANCOM-BC2 | Adjusts for sampling and measurement biases when estimating group differences. Check the estimated effect and sensitivity to zeros. |
| ALDEx2 | Draws plausible compositions from the counts, then compares each feature with the geometric mean of the reference set. This shows how sampling uncertainty affects a relative difference. |
| LinDA | Fits a linear model to centered log ratios and estimates a shared compositional bias from the distribution of coefficients. It tests whether the effect remains after that correction. |

**Example.** With control as the reference, an ANCOM-BC2 `lfc_` of +0.693 corresponds to roughly twice the estimated abundance. Look at the matching `q_` (adjusted P value) and `passed_ss_` (sensitivity to zeros). `diff_robust_` describes the ANCOM-BC2 check only. ALDEx2 and LinDA use log2-based coefficients here. Compare direction and adjusted significance for the same contrast. The raw coefficients use different scales.

1. Check `fit_status.tsv` for successful fits. An unavailable test is different from a nonsignificant one.
2. Read `cross_method_concordance.tsv`. If two methods find an increase at `q < 0.05` and the third gives `q = 0.12`, two support the increase at that cutoff. A significant decrease in the third would be a directional conflict.
3. Read `robustness_summary.tsv` for `conclusion`. Agreement alone does not establish `high_confidence`. Check assignment support, resampling stability and the effect of leaving out one biological unit. Keep structural zeros separate from estimated fold changes.

These methods reuse the same samples. Never average their P values. MaAsLin 3 is an optional fourth comparison. [How ambiguous fragments entered the count table](Read-assignment.md) · [Run the comparison](#three-methods-on-the-same-table-da-robustness)

In the [40-sample example](IBD40.md), follow the same features through the q value cutoff, the check for sensitivity to zeros and the cross-method comparison.

## Introduction

**The question.** "Is virus X more abundant in treated plants than in controls?", for the viruses, or other selected groups, that `unclassified-meta run` found in the unclassified reads.

**Why `run` alone is not enough.** The percentages of `run` describe the unclassified reads, often from a subsample. A statistical comparison between groups of samples needs something stricter: every read of every sample counted exactly once, by one rule, against the same sequences. So a small reference, the *panel*, is built from the result of `run`, and the reads of every sample are counted against it. The taxa the classifier did assign can be added to the same table at one taxonomic rank.

```mermaid
flowchart TB
    R["unclassified-meta run<br/>(you already have this: contigs + what each contig is)"]
    B["panel-build<br/>features = virus contigs + the reference genomes they match<br/>decoys = host genome, rRNA, the other contigs"]
    Q["panel-quant<br/>ALL reads of every sample -> Bowtie 2 -> one outcome per read pair"]
    C["counts.tsv (feature x sample)<br/>ledger.tsv (where every read pair went)"]
    M["metadata.tsv<br/>sample, group"]
    D["da (ANCOM-BC2 in R)<br/>which features differ between groups"]
    O["ancombc2_results.tsv, volcano plot, abundance plot"]
    T["taxa-table (optional)<br/>the classifier's taxa at one rank,<br/>merged in as background features"]
    R --> B --> Q --> C --> D --> O
    M --> D
    T -.-> C
```

Three words are used throughout:

* **Feature**: one row of the count table; a virus, or another target, as far as the data can tell them apart. A feature is named after the closest known reference genome: `X` (the contigs match reference genome X at 95 % nucleotide identity or more), `X-like` (they match X less closely: a relative of X, not X itself), `X-like (protein only)` (no similar genome is known, only a protein of X is similar), `unmatched sequence cluster N` (contigs without any match, only when the `unclassified` category is included) and `X (reference genome)` (the reference genome of an `X-like` feature, kept separate).
* **Decoy**: sequences that are in the panel only to catch reads that are not targets: host genome, rRNA and the other contigs of the run. Decoy reads are reported, not tested.
* **Fragment**: one read pair, or one single-end read. Each fragment is counted once.

All commands on this page are part of `main` (version 0.1.0). `unclassified-meta da --help` shows whether your checkout has them.

## Installation

The counting commands use the environment `unclassified_meta`. The tests (`da`, `da-robustness`) run R packages from a second environment, `unclassified_meta_r`:

```console
micromamba create -y -f environment-r.yml
export UNCLASSIFIED_META_RSCRIPT=$(micromamba run -n unclassified_meta_r which Rscript)
```

It holds ANCOM-BC2, ALDEx2 1.42.0 and MicrobiomeStat 1.4 (LinDA). The optional fourth method, MaAsLin 3 1.5.8, is installed into the same environment; see [How to install](How-to-install.md#optional-the-r-environment-for-differential-abundance). Instead of the variable you can give `--rscript` to each command.

## Walk-through example

You need a finished `run` (here in `results/`, see [Quick start](Quick-start.md)), the FASTQ files it was made from (here in `reads/`), and at least two samples per group.

#### Step 1. Build the panel

```console
unclassified-meta panel-build --run results -o panel -t 16
```

The command reuses the host genome, rRNA and virus references of the run and prints the list of features; check it. Every virus contig becomes part of a feature, also a short contig with a weak match. To keep only the contigs you trust, write their names (first column of `results/tables/contig_category.tsv`) into a file and pass it with `--contigs`. Other useful options: `--categories virus,bacteria` (which contig categories become features; default `virus`), `--extra-targets genomes.fa` (your own target genomes, one feature per sequence) and `--same-identity 95` (the limit between `X` and `X-like`).

#### Step 2. Count all reads of every sample

Give the original FASTQ files, the same folder or sample sheet you gave to `run`:

```console
unclassified-meta panel-quant --panel panel --input-dir reads -o quant -t 16
```

Every read pair is aligned to the panel with Bowtie 2 and gets exactly one outcome:

* its best matches are all in one feature<br>
  that feature, once
* its best matches are in two or more features<br>
  `ambiguous` (counted for no feature)
* it matches a feature and a decoy equally well<br>
  `ambiguous_decoy`
* it matches two or more decoy classes equally well, and no feature<br>
  `decoy_mixed`
* it matches only the host genome, rRNA or other contigs<br>
  `decoy_host:<name>`, `decoy_rrna`, `decoy_other_contigs`
* it matches nothing in the panel<br>
  `unmapped`

The program stops if the outcomes of a sample do not add up to its number of read pairs.

#### Step 3. Write the metadata file

`metadata.tsv` is tab-separated. It needs a `sample` column with the sample names of `quant/counts.tsv`, one column with the groups to compare, and optional further columns:

```
sample	group	batch
plantA1	control	b1
plantA2	control	b2
plantB1	infected	b1
plantB2	infected	b2
```

#### Step 4. Test for differences

```console
unclassified-meta da --counts quant/counts.tsv --features quant/features.tsv --metadata metadata.tsv \
    --group group --reference-level control -o da \
    --rscript "$(micromamba run -n unclassified_meta_r which Rscript)"
```

`--reference-level` is the group the others are compared with. To adjust for another column use `--formula "group + batch"`. P values are adjusted with BH by default (`--p-adjust`). When several samples come from the same plant, plot or animal, name the metadata column that says so:

```console
unclassified-meta da --counts quant/counts.tsv --features quant/features.tsv --metadata metadata.tsv \
    --group group --reference-level control --rand-formula "(1|unit)" -o da --rscript "$UNCLASSIFIED_META_RSCRIPT" -t 4
```

`(1|unit)` gives every unit its own baseline level (a random intercept, fitted by ANCOM-BC2 with lme4). The command stops when the column is missing or every unit has only one sample, and warns when a group has fewer than 3 units.

## Results explained

```
panel/
  features.tsv        the features: id, label, closest reference, identity class, number and length of sequences
  seq2feature.tsv     which panel sequence belongs to which feature or decoy
  decoys.tsv          the decoy sets
  panel.fa, index/    the panel sequences and their Bowtie 2 index
  provenance.json     input files with checksums, tool versions, parameters, reference release
quant/
  counts.tsv          raw read-pair counts, feature x sample (the input of the test)
  ledger.tsv          per sample: read pairs in, assigned to features, ambiguous, decoys, unmapped, time, memory
  features.tsv        copy of the panel's feature table
  provenance.json     panel id, Bowtie 2 options, input files, reads scope (all reads or unclassified reads)
da/
  ancombc2_results.tsv   one row per tested feature (lines starting with # give version, settings and warnings)
  volcano.png/.pdf       effect size against significance
  feature_abundance.png/.pdf   share of each sample's assigned read pairs, per group, for the top features
  structural_zeros.tsv   only with --struc-zero
  mi_results.tsv         only with --imputations: the fits combined with Rubin's rules
  warnings.txt, session_info.txt
```

**Read `ledger.tsv` before the statistics.** Large `ambiguous` numbers mean two features are too similar to tell apart. Large `unmapped` numbers are expected when the panel holds only viruses. Samples with very few `assigned_to_features` carry little information.

**Reading `ancombc2_results.tsv`.** For a comparison "infected versus control" the columns end in `_groupinfected`:

* `lfc_...`: log fold change (natural log; divide by 0.693 for log2). Positive means more in that group than in the reference group.
* `q_...`: P value adjusted for the number of features.
* `diff_...`: `TRUE` when `q` is below alpha (0.05).
* `diff_robust_...`: `TRUE` when the feature is significant **and** the result does not depend on how zero counts are handled. **Use this column as the answer.**
* `passed_ss_...`: the zero-handling (pseudo-count sensitivity) check on its own.

## Advanced topics

### Adding the classifier's taxa: taxa-table

The panel holds what was found in the unclassified reads. `taxa-table` makes a taxon x sample table of what the classifier did assign, at one rank, and can merge it with the panel table. This gives one test over both, and the many background features that ANCOM-BC2 needs for its bias correction. From Kraken-style reports:

```console
unclassified-meta taxa-table --input-dir reports --suffix .quant.kreport --report-format centrifuger-quant --rank S \
    --drop-lineage Viridiplantae,Metazoa --namespace cfr_core_nt -o taxa
```

From Centrifuge or Centrifuger per-read output (`--per-read`, with the taxonomy of the index), which guarantees that no read is lost between the two sides:

```console
unclassified-meta taxa-table --input-dir cfr --suffix .cfr.tsv --per-read \
    --nodes nodes.dmp --names names.dmp --taxonomy-name ncbi_core_nt_2025 \
    --min-score 49 --min-hitlen 22 --rank S --drop-lineage Viridiplantae,Metazoa -o taxa
```

To merge with a panel, count the panel on the unclassified reads, so that the two read sets are disjoint, and add `--merge-panel`:

```console
unclassified-meta panel-quant --panel panel --input-dir results/unclassified_reads -o quant_un -t 16
unclassified-meta taxa-table --input-dir reports --suffix .quant.kreport --report-format centrifuger-quant --rank S \
    --merge-panel quant_un/counts.tsv -o taxa
```

`taxa/` holds `counts.tsv`, `features.tsv` (IDs `namespace|taxID|rank`) and `ledger.tsv` (per sample: reads in, unclassified, below threshold, dropped lineages, kept at the rank, unresolved above the rank; the parts add up to the input). `taxa/merged/` holds the merged `counts.tsv` and `features.tsv` for `da`, and `reconciliation.tsv`: classified side + unclassified side = all reads of the sample, or the merge stops. A panel counted on all reads needs `--panel-lineage Viruses` instead, which removes that lineage from the classifier side.

The same organism often has reads on both sides. `panel-taxonomy` gives each panel feature the taxID of the classifier's taxonomy, and `taxa-table --merge-panel --panel-taxonomy` then adds a feature to its taxon's row, so that one organism is one feature:

```console
unclassified-meta panel-taxonomy --panel panel --write-fasta panel_targets.fa
centrifuger -x cfr_nr -k 5 -u panel_targets.fa -t 16 > panel_targets.cfr.tsv        # the reads' index and -k
unclassified-meta panel-taxonomy --panel panel --classified panel_targets.cfr.tsv \
    --nodes cfr_nr.nodes.dmp --names cfr_nr.names.tsv -o ptx
```

### Reads that fit several taxa: EM and imputations

Follow [one sample through LCA, EM, posthoc and Joint EM](Read-assignment.md) before choosing the merge rule.

Centrifuger with `-k` above 1 reports every equally good taxon of a read, and a panel fragment can align equally well to two features. By default such a read goes to the lowest common ancestor (`taxa-table --assign lca`) or is booked as `ambiguous` (`panel-quant --ambiguous ledger`). With `--assign em` and `--ambiguous em` it is shared among its candidates by their estimated abundance, and `--imputations M` also writes M whole-number tables in which every such read is drawn to one candidate. `da --imputations` fits ANCOM-BC2 on every table and combines the fits with Rubin's rules, so that the test includes the uncertainty of the read assignment:

```console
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

Give both sides the same number of imputations. The folders gain `unique_counts.tsv` (whole reads whose only candidate is that row), `equivalence_classes.tsv` and `imputations/`; `da` writes `mi_results.tsv`, where `fmi_<term>` is the share of the variance that comes from the assignment. Ten imputations are enough when `fmi` is below 0.3. `--merge-mode joint-em` fits one EM across the classifier side and the panel side instead of adding two separately fitted tables.

### Zeros and the evidence behind them: detection

Under EM a feature without a read of its own in a group can still receive part of a shared read there. ANCOM-BC2 then sees a nonzero count and does not call a structural zero. The EM values are kept as they are; `detection` shows what the zero pattern rests on:

```console
unclassified-meta detection --em taxa_S_em --lca taxa_S_lca --metadata meta.tsv --group condition -o det_S
```

`--em` is a `taxa-table --per-read --assign em` folder, `--lca` (optional) a `taxa-table --assign lca` folder of the same reads. Every source uses ANCOM-BC2's rule, a count that is not 0 is present, and no threshold is applied. Outputs: `detection_by_sample.tsv` (per feature and sample: LCA count, unique count, EM expected count, imputation mean), `detection_by_group.tsv` (per feature and group: samples present and reads per source, and whether every sample is 0) and `detection_summary.tsv` (per feature, with an `interpretation` such as "no unique-read support in L; EM expected count there comes only from shared reads").

### Reads leaked from other libraries: bleed-floor

Libraries sequenced on one lane exchange a small share of their reads (index hopping, carry-over). A virus with millions of reads in some libraries then shows tens to thousands of reads in libraries where it is absent. `bleed-floor` estimates a leak rate per sample from the most abundant taxa of the lane and reports which nonzero counts are no larger than leakage could explain. **It changes no count**; the floor is evidence to read beside the test.

```console
unclassified-meta bleed-floor --counts taxa_S_em/counts.tsv --metadata meta.tsv --group condition -o bleed_S
```

Add `--lane lane` when the samples were sequenced on several lanes (a metadata column), and `--absent-markers absent.tsv` for taxa known to be absent from some samples. Outputs: `bleed_rates.tsv` (rate per sample), `bleed_markers.tsv` (the marker taxa behind it), `bleed_flags.tsv` (per cell: expected leak, floor and the flag `zero`, `below_bleed_floor`, `above_bleed_floor` or `no_rate`) and `bleed_by_group.tsv` (per feature and group, with `bleed_only_zero`: present by ANCOM-BC2's rule, but no sample above its floor). `detection --bleed-floor bleed_S` puts the floor next to the detection evidence.

### Read bootstrap of the whole table: taxa-uncertainty

`taxa-uncertainty` resamples the reads of each sample, refits the EM, and writes bootstrap tables and posterior realizations for a `taxa-table --per-read --assign em` folder or its `merged/` folder:

```console
unclassified-meta taxa-uncertainty --taxa-table taxa_em/merged --bootstraps 100 --realizations 20 -t 8 -o taxa_unc
```

Outputs include `bootstrap/counts_NNN.tsv`, `em_bootstrap_abundance.tsv` and `assignment_support.tsv` (the unique share of each feature's EM count). The bootstrap measures read sampling and read-assignment instability. It is not biological replication: bootstrap tables are never counted as replicates, and their P values are never pooled. For a panel table alone, `em-uncertainty --quant quant98 -o unc98 -t 8` does the same.

### Three methods on the same table: da-robustness

`da-robustness` runs ANCOM-BC2, ALDEx2 and LinDA on the same samples, formula and features, and refits them on bootstrap and realization tables, without each sample (or each `--unit`, for example each plant) and at other prevalence cuts:

```console
unclassified-meta da-robustness --taxa-uncertainty taxa_unc --metadata meta.tsv --group condition \
    --formula 'condition + plant' --unit plant --bootstrap-fits 20 --realization-fits 20 -t 12 -o da_taxa
```

`robustness_summary.tsv` keeps four things in separate columns: sequence-assignment confidence, abundance-estimation stability, differential-abundance support and cross-method agreement. `conclusion` is `high_confidence` only when a feature is significant in at least two methods in one direction, stable under bootstrap and realizations, its assignment is not low, its abundance is not unstable and no single sample or unit drives it; everything else significant is `exploratory`. Further tables: `cross_method_concordance.tsv`, `differential_abundance_stability.tsv`, `replicate_sensitivity.tsv` (leave-one-out), `unit_level.tsv` (with `--unit`: an exact test over units), `share_check.tsv` (does the effect agree with the change of the feature's share of the table) and the report `robustness_report.md`.

For a result that holds in all three methods, write "Robust across three complementary differential abundance frameworks". The methods analyse the same reads, so they are not independent confirmations. `--methods ancombc2,aldex2,linda,maaslin3` adds MaAsLin 3 as a fourth method; by default it enters the concordance but not the `high_confidence` rule.

### Counts per genome length: effective-abundance

A long genome gives more reads than a short one at the same number of cells. `effective-abundance` divides the counts of a sealed table by the length that can give a read, `L_eff = max(L - fragment length + 1, 1)`, and writes reads per 1,000 bp (RPK) and relative abundance. It reads the table and never changes the counts that `da` uses:

```console
unclassified-meta effective-abundance --table 04_taxa_S_em/merged \
  --panel 04_panel --size-table genome_sizes.tsv --fragment-length 250 -o 05_eff_abundance_S
```

`--size-table` is a two-column TSV: taxID, sequence ID or accession, and the genome length in bp. Outputs: `effective_lengths.tsv`, `rpk_matrix.tsv` and `effective_abundance.tsv`.

### Further commands

| Command | What it does |
|---|---|
| `strain-evidence` | how the viral contigs relate to each other and to their reference genome: 97/98/99 % clusters, chimera flags, local read-based haplotypes |
| `em-uncertainty` | unique against shared read support, read bootstrap and posterior realizations of a `panel-quant` table |
| `da-resolutions` | whether `da-robustness` results agree across clustering resolutions (97, 98, 99 %) |
| `contig-bin` | groups contigs without a match into bins (sequence composition, co-abundance across samples, read-pair links) for `panel-build --contig-bins` |
| `classify-audit` | per-read accounting of a Centrifuger classification at given thresholds |
| `verify-taxon` | competitive BLASTN check of sequences against a target genome and its near neighbours or organelles |

The first three are used together for a panel with one feature per sequence cluster:

```console
unclassified-meta strain-evidence --run run --input-dir reads -o strains          # --identity 97,98,99
unclassified-meta panel-build --run run -o panel98 --strain-clusters strains/viral_strain_clusters.tsv \
    --strain-resolution 98
unclassified-meta panel-quant --panel panel98 --input-dir reads --ambiguous em -o quant98
unclassified-meta em-uncertainty --quant quant98 -o unc98 -t 8
unclassified-meta da-robustness --em-uncertainty unc98 --features quant98/features.tsv --metadata meta.tsv \
    --group condition --formula 'condition + plant' --unit plant -t 12 -o da98
unclassified-meta da-resolutions --run 97=da97 --run 98=da98 --run 99=da99 -o resolutions
```

A 97/98/99 % cluster is an operational sequence cluster: contigs that look alike, not a proven strain.

## Limits to keep in mind

* **Replicates.** The test needs biological replicates: it stops below 2 samples per group and warns below 5. With two to four per group only large differences can be detected.
* **Small panels.** ANCOM-BC2 corrects for sequencing depth by looking at all features together and assuming that most of them do not change. With fewer than 50 features, typical for a virus panel, this correction is weak, and a result reads as "this virus changed relative to the other features of the panel". The remedy is to add the classifier's taxa as background features (`taxa-table --merge-panel`).
* **RNA-seq is not abundance of organisms.** With RNA-seq a count is the amount of RNA from that virus or organism. With DNA shotgun reads it is closer to the abundance of the genomes.
* **`X-like` is a closest-reference bin, not a species.** The contigs of a significant feature should be inspected before a species is named.
* **No reads is not absence.** A feature with zero reads in a group may be below detection. `--struc-zero` (treat it as truly absent) is off by default; with it, ANCOM-BC2 uses its own rule (a count that is not 0 is present), leaves the flagged features out of the tests and the program writes `structural_zeros.tsv`. No count is rounded or cut.

## Algorithms in slides

Each step has a slide with a small example that can be checked by hand:

* [Panel and EM](Algorithms-3-Panel-and-EM.md): `panel-build`, `panel-quant`, the EM assignment, its uncertainty.
* [Taxa tables](Algorithms-4-Taxa-tables.md): `taxa-table`, joint EM, `effective-abundance`, `panel-taxonomy`.
* [Statistics](Algorithms-5-Statistics.md): `bleed-floor`, `detection`, `da` with imputations, `da-robustness`.
* [Learned models](Algorithms-6-Learned-models.md) and [Rust helpers and benchmarks](Algorithms-7-Native-helpers-and-benchmarks.md).

The full description of every option and output column is in sections 10 to 12 of the [Reference](Reference.md).

## Real-world examples

See the [cactus panel counts](Reference.md#real-data-check-2026-11-18) and [replicated statistical example](Panel-example.md).
