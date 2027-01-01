[Home](Home.md) · [한국어](ko/Paper-figures.md) · [Benchmarks](Benchmarks.md) · [Supplementary figures S1–S15](Supplementary-figures.md)

## Manuscript figures

Select a figure to open its full-resolution PNG. The figure numbers and legends follow the manuscript. The study uses six synthetic samples with 14 target species each. The [quick benchmark](Benchmarks.md) uses four samples with 11 target species each.

[Overview](#graphical-abstract) · [1](#figure-1) · [2](#figure-2) · [3](#figure-3) · [4](#figure-4) · [5](#figure-5) · [6](#figure-6)

### Graphical abstract

[![Study overview](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Graphical_Abstract.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Graphical_Abstract.png)

The four parts of the graphical abstract summarize the analysis. The [workflow guide](Run-guide.md) maps them to five executable stages.

### Figure 1

[![Workflow and read accounting](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_1.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_1.png)

**Figure 1. Architecture and manifest-sealed data flow of `unclassified-meta`.** Host depletion and primary k-mer classification partition sequencing fragments cleanly into classified and unclassified branches (A). De novo assembly, multilevel homology screening, competitive Bowtie 2 panel construction, and sliding-window contig taxonomy recover divergent and novel features without double counting reads (B). Equivalence-class SQUAREM EM, Joint EM compartment merging, multiple imputation via Rubin's rules, and cross-framework differential abundance inference complete the statistical pipeline (C).

### Figure 2

[![Species detection and sequence recovery](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_2.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_2.png)

**Figure 2. Species detection and sequence recovery in defined and synthetic communities.** (A) Expected species detected and taxa outside the expected list in the even and logarithmic ZymoBIOMICS standards. Each taxon required at least one estimated fragment. (B) Mean species precision and recall for seven methods across six synthetic samples. (C) Species assignments and sequence recovery by reference status in the synthetic community. (D) Read pairs left unclassified by both Kraken2 Standard-8 and the restricted Centrifuger index, grouped by the stage that recovered them.

### Figure 3

[![Abundance estimates](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_3.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_3.png)

**Figure 3. Abundance quantification accuracy across taxonomic assignment and expectation-maximization strategies.** Ground-truth versus estimated read proportions across synthetic divergent mock strategies (Mock-ref Kraken2, unclassified-meta Kraken2, mock k-mer LCA, even split, standalone EM, post-hoc panel EM, and Joint EM) (A). Mean absolute proportion error across synthetic divergent mock replicates stratified by abundance range and reference novelty (B). Total-fragment L1 error across the 10 expected species of the ZymoBIOMICS even (`ERR2984773`) and logarithmic (`ERR2935805`) standards comparing Kraken2 Standard-8, `core_nt` LCA, `centrifuger-quant`, Bracken Standard-8, `unclassified-meta` post-hoc EM, and `unclassified-meta` Joint EM (C).

### Figure 4

[![Statistical validity](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_4.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_4.png)

**Figure 4. Statistical validity across structural-zero leakage, confidence interval coverage, power, and imputation sensitivity.** Structural-zero false call rate across increasing ambiguous read shares in 100 Monte Carlo datasets (A). Median-centered 95% confidence interval coverage, statistical power, estimability rate, unchanged-sister BH false-positive rate, and global-null false-positive rate across methods (B). The first four measures average ten conditions with simulated changes. The global-null rate averages two conditions. Sensitivity of power, 95% CI coverage, estimability, and true-zero false calls across imputation counts `m` (`5`, `10`, `20`) at prior weight `0.1` (C).

### Figure 5

[![Public datasets](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_5.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_5.png)

**Figure 5. Read retention and marker concordance in public sequencing datasets.** Read pairs retained after quality filtering, ribosomal RNA removal, and host read removal in two tomato RNA-seq libraries (A). Paired 16S rRNA amplicons in soil (B) and ITS2 amplicons in the infant gut (C) supported a subset of species calls. Each species and sample pair was counted at the first stage that assigned at least one expected fragment, using the lowest common ancestor (LCA), background expectation maximization (EM), or EM with the assembly panel. Bars give the fraction of eligible pairs supported by the marker, and dots give the fraction in each library with eligible pairs. Read assignments in pig gut metagenomes (D).

### Figure 6

[![Runtime and memory](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_6.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_6.png)

**Figure 6. Runtime, memory use, and species detection across sequencing depths.** Wall time and peak resident set size (RSS) in MiB for six simulated samples (A). Speedup relative to four threads for one million read pairs from the logarithmic ZymoBIOMICS standard (B). Timing covered classification through panel quantification for `unclassified-meta` and classification for Kraken2. The depth series also included panel taxonomy, Joint EM, and species scoring (C). Each depth used eight threads and three timing runs on the same read pairs. Species recall and precision used the 10 expected species and a threshold of one estimated fragment per species.
