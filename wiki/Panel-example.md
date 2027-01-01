[Home](Home.md) · [Workflows](Workflows.md) · [Detailed statistical methods](Reference.md#10-differential-abundance-of-selected-microbial-taxa-panel-workflow)

## Introduction

Use a common panel to count the same features across libraries. Use a taxon table if you have classifier reports. Compare groups only when you have replicated samples and matching metadata. The three-sample read example checks counting. The separate 24-sample example below checks the statistical model.

## Installation

For counting, use [the Python environment](How-to-install.md). Before running `da` or `da-robustness`, also create the R environment and set `UNCLASSIFIED_META_RSCRIPT`. ANCOM-BC2, ALDEx2 and LinDA are the default methods. [MaAsLin 3](Reference.md#maaslin-3-fourth-method) is optional.

## Walk-through example

#### Step 1. Count the three read libraries

Complete the [RNA example](Quick-start.md#step-3-run-the-pipeline), then run

```bash
unclassified-meta panel-build --run example_out -o example_panel -t 4
unclassified-meta panel-quant --panel example_panel --input-dir example/reads -o example_quant -t 4
cat example_quant/counts.tsv
unclassified-meta em-uncertainty --quant example_quant -o example_unc -t 4
```

With the default ledger policy, ambiguous fragments appear in the ledger. Inspect `example_quant/ledger.tsv` and `example_unc/em_assignment_uncertainty.tsv`. The latter separates unique support from the expected allocation of shared fragments.

#### Step 2. Test R with replicated data

```bash
python tests/make_synthetic_counts.py example_counts
unclassified-meta da --unsealed-input --counts example_counts/counts.tsv \
  --features example_counts/features.tsv --metadata example_counts/metadata.tsv \
  --group group --reference-level H --rand-formula '(1|unit)' -t 4 -o example_da
cat example_counts/truth.tsv
head -n 20 example_da/ancombc2_results.tsv
```

The generator makes two groups, six units per group and two measurements per unit. The random intercept accounts for the repeated measurements. This stand-alone generator produces plain tables without pipeline manifests. Omit `--unsealed-input` for pipeline outputs and keep their original directories intact.

## Results explained

- `counts.tsv` has features in rows and sample IDs in columns. The example panel assigns 4,500, 4,800 and 3,700 fragments across its features for S1, S2 and S3.
- In the independent R example, `taxon_003` and `taxon_017` should have positive `lfc_groupM` and true `diff_robust_groupM`. `truth.tsv` lists the simulated changes.
- For real data, prepare a TSV with `sample` and the grouping column (here `group`). Match the IDs exactly. Add covariates or unit identifiers only when the design warrants them. Read the [interpretation limits](Reference.md#limits-read-before-interpreting) for small panels.

## Advanced topics

### Count one rank

Choose one source. For Kraken2 **summary reports** named `S1.kreport` and so on, use

```bash
unclassified-meta taxa-table --input-dir reports --suffix .kreport --report-format kraken2 --rank S -o taxa
```

For Centrifuger reports, use `--report-format centrifuger-kreport` or `--report-format centrifuger-quant` as appropriate. Use `--rank G` for genus. For Centrifuger **per-read** files, supply the corresponding taxonomy and a TSV `reports.tsv` with `sample` and `report` columns. These examples use zero read thresholds, matching the standalone defaults.

```bash
unclassified-meta taxa-table --reports reports.tsv --per-read --nodes tax/nodes.dmp --names tax/names.dmp \
  --taxonomy-name core --rank S --assign lca -o taxa_lca
unclassified-meta taxa-table --reports reports.tsv --per-read --nodes tax/nodes.dmp --names tax/names.dmp \
  --taxonomy-name core --rank S --assign em --imputations 10 -o taxa_em
```

LCA assigns a read to its lowest common ancestor. EM distributes its expected count across candidates. Each imputation assigns the fragment to one candidate.

### Combine disjoint counts

For a real `results/` run from [your own reads](Workflows.md#references-and-assembly), build a panel and count **only the unclassified fragments** before merging with classified reads. Use the same classifier index, taxonomy, assignment limit and thresholds throughout. Here `db/core` and `-k 5` stand for the original Centrifuger settings.

```bash
unclassified-meta panel-build --run results -o panel
unclassified-meta panel-quant --panel panel --input-dir results/unclassified_reads \
  --ambiguous em --imputations 10 -o quant_em
unclassified-meta panel-taxonomy --panel panel --write-fasta panel_targets.fa
centrifuger -x db/core -k 5 -u panel_targets.fa > panel_targets.cfr.tsv
unclassified-meta panel-taxonomy --panel panel --classified panel_targets.cfr.tsv \
  --nodes tax/nodes.dmp --names tax/names.dmp -o ptx
unclassified-meta taxa-table --reports reports.tsv --per-read --nodes tax/nodes.dmp --names tax/names.dmp \
  --taxonomy-name core --rank S --assign em --imputations 10 \
  --merge-panel quant_em/counts.tsv --panel-taxonomy ptx/panel_taxonomy.tsv -o combined
unclassified-meta da --counts combined/merged/counts.tsv --features combined/merged/features.tsv \
  --metadata metadata.tsv --group group --reference-level control --imputations -o da_merged
```

Check `combined/merged/collapsed.tsv` to see which panel features map to the same taxon. The two sides use the same number of imputations. Inspect `da_merged/mi_results.tsv` for combined estimates.

### Check small counts and robustness

Use the unmerged `taxa_em` and `taxa_lca` runs above with matching samples. The leakage estimate and detection columns are additional evidence. Preserve the original counts and structural-zero calls.

```bash
unclassified-meta bleed-floor --counts taxa_em/counts.tsv --metadata metadata.tsv --group group -o bleed
unclassified-meta detection --em taxa_em --lca taxa_lca --metadata metadata.tsv --group group --bleed-floor bleed -o det
unclassified-meta taxa-uncertainty --taxa-table taxa_em --bootstraps 100 --realizations 20 -t 8 -o taxa_unc
unclassified-meta da-robustness --taxa-uncertainty taxa_unc --metadata metadata.tsv --group group \
  --methods ancombc2,aldex2,linda -t 8 -o robust
```

For panel-only resampling, use `em-uncertainty` as in step 1, then give `da-robustness` the `--em-uncertainty` folder and `--features` file from the same analysis. Resampling adds no independent biological units.

## Real-world examples

The [cluster resolution example](Reference.md#strains-read-assignment-uncertainty-and-robustness-of-differential-abundance) uses `strain-evidence` and repeats the panel workflow at 97%, 98% and 99% identity. Use `da-resolutions` only after all three robustness analyses finish. These are operational sequence clusters. A cluster label alone cannot establish strain identity.
