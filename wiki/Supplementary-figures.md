[Home](Home.md) · [한국어](ko/Supplementary-figures.md) · [Benchmarks](Benchmarks.md) · [Main figures](Paper-figures.md)

## Supplementary figures

Select a figure to open its full-resolution PNG. The figure numbers and legends follow the manuscript.

[S1](#figure-s1) · [S2](#figure-s2) · [S3](#figure-s3) · [S4](#figure-s4) · [S5](#figure-s5) · [S6](#figure-s6) · [S7](#figure-s7) · [S8](#figure-s8) · [S9](#figure-s9) · [S10](#figure-s10) · [S11](#figure-s11) · [S12](#figure-s12) · [S13](#figure-s13) · [S14](#figure-s14) · [S15](#figure-s15)

### Figure S1

[![Five-stage workflow](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S1.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S1.png)

**Figure S1. Detailed five-stage `unclassified-meta` analytical workflow and stage verification contracts.** Data flow across preprocessing, empirical chance-hit threshold calibration, de novo assembly and multi-stage homology screening, decoy-competed panel quantification with SQUAREM Joint EM, and structural-zero-guarded multi-framework differential abundance inference.

### Figure S2

[![Reference resources](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S2.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S2.png)

**Figure S2. Checksum-verified reference databases, host decoys, and marker indices across pipeline stages.** Counts of curated reference resources grouped by analytical stage (A) and resource-to-consumer mappings used across classification, assembly homology screening, host competition, and marker validation (B).

### Figure S3

[![Evidence categories](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S3.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S3.png)

**Figure S3. Taxonomic assignments and sequence recovery in the synthetic community.** Each of six samples contained 14 target species. The bars distinguish correctly named species, targets with sequence evidence alone, and undetected targets.

### Figure S4

[![Individual synthetic samples](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S4.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S4.png)

**Figure S4. Replicate-level benchmark on the synthetic divergent mock community (samples A1-A3 and B1-B3).** Per-replicate species recall (A), total proportion L1 error (B), Bray-Curtis dissimilarity (C), and Spearman rank correlation (D) comparing Mock-ref Kraken2, mock k-mer LCA, even split, EM without panel, and `unclassified-meta` Joint EM.

### Figure S5

[![Single-isolate accuracy](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S5.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S5.png)

**Figure S5. Taxonomic assignments and sequence recovery across 22 single-isolate libraries.** The denominator is the number of read pairs retained after quality filtering in each development (n = 10) and confirmatory (n = 12) library. Percentage of fragments assigned to the correct species across the 11 isolates represented at species rank in the restricted reference (A). Percentage of fragments assigned to the correct genus across the 11 isolates absent at species rank from the restricted reference (B). Percentage of fragments assigned to incorrect species or recovered as unnamed panel features across the same 11 held-out isolates (C).

### Figure S6

[![Estimation errors](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S6.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S6.png)

**Figure S6. Estimation error in simulations and defined gut standards.** Root mean square error of the estimated effects at 20,000 reads across 100 replicates per ambiguity level (A). Composition L1 error across all predicted bacterial species in two NIBSC gut reference standards comparing Kraken2 Standard-8, Bracken Standard-8, restricted-reference LCA, centrifuger-quant, expanded-reference LCA, and unclassified-meta Joint EM (B).

### Figure S7

[![Uncertainty and power](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S7.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S7.png)

**Figure S7. Assignment uncertainty, confidence interval coverage, and power.** Mean fraction of missing information (FMI) for taxa with a simulated change (A) and median-centered 95% confidence interval coverage for those taxa (B). Error bars span 1.96 Monte Carlo standard errors across 100 simulated datasets per condition. Observed false discovery rate (FDR) and power at 19 adjusted P value cutoffs in the structural-zero simulation (C) and at 5,000 reads with 75% shared reads (D). Lines connect points in cutoff order. The FDR axis is linear to 0.1% and logarithmic above 0.1%. Dashed vertical lines mark 1% and 5% FDR. Power at the 0.05 cutoff for EM with multiple imputation in the condition in D, grouped by each test's FMI (E). Counts are taxon tests across 100 datasets.

### Figure S8

[![Multiple imputation](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S8.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S8.png)

**Figure S8. Multiple-imputation sensitivity to Dirichlet prior pseudo-count and imputation count (*m*).** Mean structural-zero nonzero leakage rate (A) and low-depth statistical power and Benjamini-Hochberg false discovery rate (B) across 100 Monte Carlo replicates with 95% Monte Carlo intervals.

### Figure S9

[![Structural zeros](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S9.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S9.png)

**Figure S9. Structural-zero table leakage, detector flagging rate, and false call rate across quantification and inference workflows.** Comparison of nonzero count leakage, ANCOM-BC2 count != 0 structural-zero detection, and false significant calls across 100 Monte Carlo structural-zero datasets.

### Figure S10

[![Milk kefir](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S10.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S10.png)

**Figure S10. Genus abundance in 12 milk kefir libraries.** Each sampling scheme used 50,000 single-end reads per library, for 600,000 reads in total. Mean absolute differences from paired 16S rRNA amplicon estimates for seven methods (A). The assembly panel added 430 *Leuconostoc* reads and one *Acetobacter* read across four libraries under uniform sampling (B). Sampling the first 50,000 reads per library added 514 *Leuconostoc* reads.

### Figure S11

[![Read processing](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S11.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S11.png)

**Figure S11. Read processing in public sequencing datasets.** Counts of read pairs retained at each processing step in tomato RNA-seq, pig gut, human gut, and soil libraries. The tomato libraries are SRR25521605 and SRR7975914 from PRJNA494932.

### Figure S12

[![Python and Rust](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S12.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S12.png)

**Figure S12. Python reference versus static Rust native helper benchmarks.** Median wall-clock runtime across replicates (A) and corresponding acceleration factor (B) for `um-em`, `um-fragments`, and `um-paf`.

### Figure S13

[![Detection thresholds](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S13.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S13.png)

**Figure S13. Detection thresholds and taxon grouping in two ZymoBIOMICS standards.** Precision, recall, and F1 across minimum shares of all input fragments in the even (A) and logarithmic (B) standards. The first point requires one estimated fragment. The grouped analysis adds taxID 96241 to the kit label for *Bacillus subtilis* and taxIDs 40410 and 192011 to that for *Cryptococcus neoformans* before applying each threshold. The primary Joint EM series retains the original species labels.

### Figure S14

[![Overlapping labels](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S14.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S14.png)

**Figure S14. Species abundance error by label overlap and panel ambiguity.** Background and panel classes had disjoint labels (A-C) or shared labels (D-F). The second category, Y, was absent (A, D), followed the same 60% background and 40% panel allocation as X (B, E), or contributed only to the panel (C, F). For each sample, L1 error summed the absolute differences between estimated and true species proportions across named categories, with all 6,000 counts in the denominator. The separate-row analysis retained unnamed panel counts outside the named categories. Points show means across 50 simulated cohorts of 10 samples. Error bars span 1.96 Monte Carlo standard errors. Positions within each probability are offset horizontally for clarity.

### Figure S15

[![Logarithmic mixture](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S15.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_S15.png)

**Figure S15. Detection across the concentration range of the logarithmic ZymoBIOMICS standard.** Rows show the expected genomic DNA percentages of the ten species in ERR2935805. Colors show each species as a percentage of all species assignments by each method, including assignments outside the standard. A call required at least one estimated fragment. Gray cells mark species outside the reference scope.
