[Home](Home.md) · [한국어](ko/IBD40.md) · [Benchmarks](Benchmarks.md) · [Counting rules](Read-assignment.md) · [Group tests](Differential-abundance.md#why-three-methods)

## What changed when we accounted for ambiguous reads?

In **40 samples**, ANCOM-BC2 found **1,138** features with `q < 0.05` using the classifier's estimated counts. When we repeated the assignments and pooled the estimates, **4** passed that cutoff. Including assembled sequences in the same analysis gave **47** candidates. **None met the high-confidence criteria** in the Joint EM robustness analysis.

These counts describe the same 20 people with Crohn's disease and 20 non-IBD controls, one sample per person from [BioProject PRJNA398089](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA398089). We compared diagnosis groups with non-IBD as the reference. Unlike the [mock communities](Benchmarks.md#public-mock-communities), this cohort has no known list of true differences. More candidates do not establish greater accuracy.

## 1. Follow one result through the analysis

**Core EM** distributes reads with multiple candidate taxa using classifier evidence. **Joint EM** also uses the panel built from unclassified reads. Features with a supported taxonomic match can join the corresponding taxon. Others remain separate. The two catalogs contained 30,709 and 35,019 features, respectively. Their difference of 4,310 counts features, not newly identified species.

| Count table | Expected counts | After 20 imputations |
|---|---:|---:|
| Core EM | 1,138 / 17,498 | 4 / 16,895 |
| Joint EM | 1,660 / 20,395 | 47 / 19,786 |

**Read each cell as candidates / features evaluated.** The numerator counts features with a Benjamini–Hochberg adjusted P value (`q`) below 0.05. The first analysis uses one table of expected counts. Multiple imputation (MI) draws 20 plausible whole-count tables for the same samples and pools the model estimates using Rubin's rules. Its denominator counts features with a pooled estimate. The multiple-testing adjustment also accounts for features without a complete estimate by assigning P = 1.

All four Core MI candidates were among the 47 Joint MI candidates. Of the 47, **16** were taxon rows, **24** were protein-similarity features (`protein_like`) and **7** were contig features labeled by Centrifuger. The 47 features include the four shared candidates. Neither the 47 nor the difference of 43 measures species recovery.

## 2. Compare seven input tables

We applied ANCOM-BC2 to each table with a 10% prevalence filter. The first column of numbers counts features with a reported q value for the group comparison. The last column counts features that also passed the ANCOM-BC2 sensitivity check for handling zeros (`diff_robust`).

| Input | Tested | q < 0.05 | Stable |
|---|---:|---:|---:|
| Core EM | 17,498 | 1,138 | 0 |
| Joint EM | 20,395 | 1,660 | 0 |
| Kraken2 | 8,168 | 1,631 | 0 |
| Bracken | 8,168 | 1,930 | 0 |
| Sylph | 1,242 | 335 | 0 |
| MetaPhlAn 4 | 238 | 74 | 0 |
| mOTUs 3 | 220 | 33 | 0 |

Bracken produced more candidates than Kraken2 on the same number of evaluated features. No candidate from either analysis passed the additional sensitivity check. The input catalogs differed. A feature missing from a profiler's table cannot be tested in that table.

**How to check the denominators.** In the [comparison data](figures/benchmark/input/ibd40_comparison.tsv), `output_features` counts output rows, `finite_q` counts rows with a numeric q value, and `q_lt_0.05` counts those below the cutoff. For MI we count only pooled rows. `NA` means that a field does not apply.

## 3. Check whether the finding holds

- **Another statistical method.** ALDEx2, LinDA and the MaAsLin 3 abundance model each yielded zero features with `q < 0.05` in the seven primary analyses. For MaAsLin 3 on Joint EM, 20,594 output rows included 20,395 numeric abundance q values. The other 199 rows do not count as nonsignificant tests.
- **Another model of the same input.** Across 30 [MaAsLin 3 runs](figures/benchmark/input/ibd40_maaslin3.tsv), no abundance, prevalence or joint test passed the cutoff. These are 24 Core analyses, five external profiles and one Joint EM analysis. The MaAsLin 3 joint test combines abundance and prevalence. Joint EM estimates read assignments.
- **Robustness across analyses.** The Joint EM check completed all 192 model fits, 64 each for ANCOM-BC2, ALDEx2 and LinDA. Of 20,594 features, 1,660 were exploratory, 18,934 were nonsignificant and zero were high-confidence. This check uses the primary counts and sensitivity analyses. The 47 pooled MI candidates answer a separate question.

## 4. Find these values in your own output

1. In `ancombc2_results.tsv` compare `q_diagnosisCD` with `diff_robust_diagnosisCD`. Replace `diagnosisCD` with the contrast in your study.
2. In `mi_results.tsv` select `status_diagnosisCD = pooled`. Check the q value and the number of fits contributing to it.
3. In `fit_status.tsv` check that the intended fits succeeded. In `robustness_summary.tsv` read `conclusion`. See the [output directory guide](Outputs-explained.md#group-comparisons).

The Joint EM workflow took **28 h 11 min 57 s** from assembly through statistics, including **11 h 50 min 1 s** for the robustness step. Preprocessing and initial read classification had already finished. Individual statistical fits on precomputed external profiles covered less work, so these times cannot rank profilers by speed.
