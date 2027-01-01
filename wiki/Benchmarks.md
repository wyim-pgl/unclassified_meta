[Home](Home.md) · [한국어](ko/Benchmarks.md) · [Run the small test](#installation-check) · [40 gut samples](#ibd40) · [Benchmark code](../benchmarks/README.md)

## What does assembly add?

**In six synthetic samples, the panel with Joint EM correctly named 9 of 14 species per sample. Four others had sequence evidence only.** In the Zymo standards, a larger reference found both missing kit species before assembly. Assembly still recovered additional fragments. These are different outcomes.

[Species and time](#six-synthetic-samples) · [Kraken2, Bracken and Centrifuger](#public-mock-communities) · [Read recovery](#read-recovery) · [Runtime and memory](#computing-time) · [Python vs Rust](#python-and-rust)

## Six synthetic samples

Each sample contained 14 known species. **Recall** divides correct names by 14. **Precision** divides correct names by all reported species names. All seven methods had 100% precision in this simulation. A sequence-only match never counts toward species recall. [LCA uses the shared ancestor. EM splits ambiguous counts.](Read-assignment.md)

| Method | Recall | L1 error | Time (s) |
|---|---:|---:|---:|
| Kraken2 | 51.2% | 0.5789 | 1.55 |
| Kraken2 + panel | 51.2% | 0.5789 | 43.02 |
| Mock LCA | 44.0% | 0.5839 | 12.91 |
| Mock equal split | 44.0% | 0.5792 | 11.67 |
| Mock EM | 44.0% | 0.5537 | 12.99 |
| Panel + posthoc EM | 64.3% | 0.3836 | 46.67 |
| Panel + Joint EM | 64.3% | 0.3836 | 46.53 |

Recall and error are means across samples. **Time (s) is elapsed seconds for all six samples**, one 16-thread run per workflow including shared steps. Kraken2 used a mock reference. The last five rows start from a simulated k-mer matcher that writes Centrifuger-format records. They measure assignment policies, not native Centrifuger speed. The equal-split timing covers the shared classification pass.

- **What improved?** From mock EM to panel + Joint EM, recall increased by 20.2 percentage points using unrounded values. L1 fell by 30.7% and elapsed time increased by 33.54 seconds. The comparison adds assembly, panel mapping and taxonomic assignment as well as the merge.
- **Which targets changed?** For three divergent strains per sample (two bacteria and one virus), the species was correct in 1 of 18 cases with mock LCA, 7 with Kraken2 and 18 with either panel EM workflow. A correct species name does not establish strain identity.
- **What stayed the same?** Adding the panel to Kraken2 alone recovered sequences for the remaining sources without improving named recall. Posthoc and Joint EM agreed to the precision shown. [How each rule counts 30 fragments](Read-assignment.md).

[Counts and resource use](figures/benchmark/input/six_sample_comparison.tsv) · [Species by sample](Supplementary-figures.md#figure-s3) · [Recovery by reference status](Paper-figures.md#figure-2)

## Public mock communities

Each ZymoBIOMICS standard contains eight bacteria and two yeasts. Methods saw the same cleaned fragments within each mixture. Even ([ERR2984773](https://www.ebi.ac.uk/ena/browser/view/ERR2984773)) has 8,723,192 fragments. Log ([ERR2935805](https://www.ebi.ac.uk/ena/browser/view/ERR2935805)) has 46,475,242 and spans a wider abundance range. One fragment means one pair or one single-end read.

**Kit** counts kit species with at least one estimated fragment. The count was the same in both mixtures. **L1** sums absolute differences between estimated and expected DNA shares across the ten species, using all input fragments as the denominator. Lower is better. An expected share of 10% and an estimate of 7% contribute 0.03. L1 is an error score, not a percentage of reads recovered.

| Method | Kit | Even L1 | Log L1 |
|---|---:|---:|---:|
| Kraken2 Standard-8 | 8/10 | 0.8512 | 0.9711 |
| Bracken Standard-8 | 8/10 | **0.3944** | 0.2580 |
| Centrifuger restricted | 8/10 | 0.6383 | 0.9097 |
| Centrifuger-quant | 8/10 | 0.4978 | 0.4751 |
| Centrifuger `core_nt` LCA | 10/10 | 0.7086 | 0.8733 |
| `unclassified-meta` posthoc EM | 10/10 | 0.4719 | **0.0714** |
| `unclassified-meta` Joint EM | 10/10 | 0.4719 | **0.0714** |

**Among these seven methods, with all input fragments as the denominator, Bracken had the lowest error in Even and both panel EM methods had the lowest in Log.** The ranking changes with the denominator, reference and method set, as shown [below](#when-the-ranking-changes). Bracken re-estimates abundance from Kraken2 output. `centrifuger-quant` is a separate comparator. The panel methods use the project's own EM. Against `core_nt` LCA, panel EM lowered Log L1 from 0.8733 to 0.0714. Both the counting rule and assembly changed.

The two yeasts became detectable with `core_nt`. Assembly added **zero new kit species**. At the one-fragment threshold, Joint EM also reported 878 names outside the Even list and 1,104 outside the Log list. Finding 10/10 expected species gives 100% recall. Only 10 of 888 reported names in Even were on the list (1.13% precision).

[All seven methods](figures/benchmark/input/zymo_method_comparison.tsv) · [Stage counts](figures/benchmark/input/zymo_summary.tsv) · [Unrounded errors for three stages](figures/benchmark/input/zymo_read_share_error.tsv) · [Scoring](../benchmarks/metagenomics_eval/zymo_decomposition.py) · [Threshold sensitivity](Supplementary-figures.md#figure-s13)

### When the ranking changes

- **Predicted shares rescaled.** Divide the estimated counts for the ten species by their sum before rounding. Keep the published DNA proportions unchanged. Bracken gives L1 errors of 0.4013 (Even) and 0.0438 (Log). Joint EM gives 0.5256 and 0.0663. The published proportions for Log sum to 0.99968769, which explains the small change when both distributions are rescaled below.
- **One dominant species.** *Listeria monocytogenes* is 89.1% of the expected Log DNA and accounts for 93.2% of the drop from Kraken2 to Joint EM. Over the other nine species the summed error is 0.0252 for Bracken and 0.0385 for Joint EM.
- **Reference.** Bracken used Standard-8 (8.1 GB). The panel EM rows used `core_nt`. With the restricted index, Joint EM reached 0.3648 in Even, below Bracken. The two yeasts then remained unnamed panel features.
- **Other profilers.** With both predicted and expected DNA shares rescaled, Sylph was lower than Joint EM in Even (0.2946 against 0.5256) and Log (0.0336 against 0.0661). It detected 9 and 6 of the ten species.
- **Another staggered standard.** In NIBSC Gut-HiLo-RR, Bracken (0.3696) and Sylph (0.4255) were lower than Joint EM (0.4338) on the same rescaled scale.

[Rescaled errors for every method](figures/benchmark/input/rescaled_error.tsv). Compare `dna` rows only with `dna` rows. The `genome_copy` rows use a different truth.

### Read recovery

Start with **only pairs left unclassified by both Kraken2 Standard-8 and restricted Centrifuger**. Each pair appears in exactly one of the four outcomes below. The denominator is 244,885 pairs in Even and 265,300 in Log.

| First evidence | Even pairs | Log pairs |
|---|---:|---:|
| Broader reference | 238,732 (97.49%) | 253,567 (95.58%) |
| Assembly with taxon | 222 (0.09%) | 1,345 (0.51%) |
| Assembly, sequence only | 2,484 (1.01%) | 4,449 (1.68%) |
| Still unresolved | 3,447 (1.41%) | 5,939 (2.24%) |

In Log, 11,733 pairs remained after expanding the reference. Percentages are rounded separately. Assembly recovered 1,345 + 4,449 = **5,794 of those 11,733 pairs (49.4%)**. The same 5,794 are **2.18% of the original 265,300**. A taxon assignment can be above species rank. The 1,345 count pairs, not species.

[Counts and exact percentages](figures/benchmark/input/zymo_read_recovery.tsv) · [Figure 2D](Paper-figures.md#figure-2)

<details><summary>Do other standards give the same ranking? Two NIBSC gut mixtures</summary>

All methods below detected 19 of 19 expected bacterial species in both mixtures. Here composition L1 normalizes over all predicted bacterial species. Compare within this table because Zymo used all input fragments instead.

| Method | Gut-Mix-RR | Gut-HiLo-RR |
|---|---:|---:|
| Kraken2 | 0.4902 | 0.5329 |
| Bracken | **0.3913** | **0.4157** |
| Restricted LCA | 0.5155 | 0.5252 |
| Centrifuger-quant | 0.4999 | 0.5868 |
| Expanded LCA | 0.4296 | 0.5329 |
| Background EM, no panel | 0.3962 | 0.4446 |
| Joint EM | 0.3962 | 0.4446 |

Background EM already reached the Joint EM error before assembly.

[Species counts and composition error](figures/benchmark/input/nibsc_composition.tsv) · [Figure S6B](Supplementary-figures.md#figure-s6)

</details>

## Computing time

For one million read pairs from Log, each cell is the **mean elapsed time in seconds over three runs** on Intel Xeon E5-2683 v4 nodes. Kraken2 Standard-8 timed classification alone. `unclassified-meta` timed `core_nt` classification through panel counting. Compare thread settings **within a column**. Neither column includes group tests.

| Threads | Kraken2 (s) | Through panel (s) |
|---:|---:|---:|
| 4 | 9.40 | 1,296.77 (21 min 37 s) |
| 8 | 9.41 | 856.04 (14 min 16 s) |
| 16 | 9.28 | 750.78 (12 min 31 s) |

Going from 4 to 16 threads cut the panel workflow time by about 9 minutes (1.73× speedup). Peak resident memory at 16 threads was about 8.0 GiB for Kraken2 and 198.0 GiB through panel counting. The indexes and tasks differ. [All timing runs](figures/benchmark/input/thread_scaling.tsv)

**How does input size change the result?** A separate 8-thread series also includes panel taxonomy, Joint EM and scoring. This explains the longer time at one million pairs. Each row averages three runs on the same subset.

| Read pairs | Seconds | Recall | Precision |
|---:|---:|---:|---:|
| 500,000 | 854.90 (14 min 15 s) | 100% | 13.70% |
| 1 million | 1,084.11 (18 min 4 s) | 100% | 9.71% |
| 2 million | 1,586.53 (26 min 27 s) | 100% | 7.46% |
| 5 million | 3,032.24 (50 min 32 s) | 100% | 4.83% |

At the one-fragment threshold the expected list was already complete at the smallest depth. More names outside the list passed the threshold at greater depth. [Depth measurements](figures/benchmark/input/depth_scaling.tsv) · [Figure 6](Paper-figures.md#figure-6)

### Python and Rust

**All times below are seconds per operation.** Each implementation ran three times on one thread. Sorting the three Python times for 20 imputations gives 38.20, **40.19**, 42.34 seconds. The middle value is the median. Each run drew all 20 tables from 6,860 input items. The time covers the entire set of 20.

| Task | Python (s) | Rust (s) | Ratio |
|---|---:|---:|---:|
| EM counts, 6,860 items | 0.1182 | 0.0553 | 2.14× |
| 20 draws | 40.1946 | 20.4923 | 1.96× |
| 50,000 controls | 1.5317 | 1.4813 | 1.03× |
| Read 50,000 calls | 0.6729 | 0.0318 | 21.13× |
| 200,000 PAF rows | 0.9924 | 0.2923 | 3.40× |

The speed ratio divides Python time by Rust time before rounding. Reading a classifier file 21.13× faster changes just that step. [All 30 timings](figures/benchmark/input/python_vs_rust_runs.tsv) · [Medians](figures/benchmark/input/python_vs_rust_benchmark.tsv)

<details><summary>Separate timing of panel uncertainty for six samples</summary>

One thread took 92.1 seconds (1 min 32.1 s) with Python and 10.2 seconds with Rust. With six threads this took 21.8 and 5.2 seconds respectively. [Nine timings](figures/alg25_engine_agreement_speed/input/timings.tsv) · [Agreement checks](Algorithms-7-Native-helpers-and-benchmarks.md)

![Times for individual operations](figures/alg25_engine_agreement_speed/alg25_engine_agreement_speed.png)

</details>

## IBD40

Across the same 40 samples, 1,138 Core EM and 1,660 Joint EM features met the ANCOM-BC2 adjusted P value cutoff of 0.05. Pooling 20 imputations left **4 and 47 candidates**, respectively. No Joint EM feature met the high-confidence criteria. These counts measure evidence for group differences. Species recovery requires a different benchmark. [Compare five external profilers and see the denominators](IBD40.md).

## Installation check

This four-sample exercise uses **11 species per sample**, a different design from the six-sample study above. Use the [base environment](How-to-install.md) in the repository root and a fresh output directory. The example builds a local index without external downloads.

```bash
git rev-parse HEAD
unclassified-meta --version
kraken2 --version
command -v kraken2-build penguin bowtie2 blastn diamond
OMP_NUM_THREADS=4 python -m benchmarks.metagenomics_eval.run_benchmark \
  --outdir benchmark42 --seed 42 --depth 1.0 -t 4
cat benchmark42/results/benchmark_report.md
cut -f1-9 benchmark42/results/benchmark_per_sample.tsv
```

All methods correctly named 6 of 11 species. Precision was 6/6 = 100%, recall was 6/11 = 54.5%, and their harmonic mean (F1) was 0.706. Panel workflows also recovered sequences from the other five sources. Bray–Curtis divides L1 by the sum of observed and expected shares. Both errors are best at zero.

| Profile | L1 | Bray–Curtis |
|---|---:|---:|
| Kraken2 | 0.4709 | 0.3658 |
| Kraken2 + panel | 0.4709 | 0.3658 |
| Mock LCA | 0.4936 | 0.3767 |
| Mock equal split | 0.4876 | 0.3620 |
| Mock EM | 0.4589 | 0.3408 |
| Mock EM + panel | 0.4589 | 0.3408 |

![Four-sample installation check](figures/benchmark/benchmark.png)

[Summary](figures/benchmark/input/benchmark_summary.tsv) · [Sample rows](figures/benchmark/input/benchmark_per_sample.tsv) · [Step times and memory](figures/benchmark/input/step_resources.tsv)

Use `benchmark_per_taxon.tsv` to inspect individual calls. Keep `MANIFEST.json` with the outputs. In the resource tables, `wall_s` is elapsed time, `cpu_s` sums CPU time and `peak_rss_mb` records peak resident memory in MiB. A blank field means the measurement was unavailable.

[Structural zeros](../benchmarks/sim_structural_zero/README.md) · [Metapangenomes](../benchmarks/metapangenome/README.md) · [Recovery confidence](../benchmarks/recovery_confidence/README.md) · [Sample selection](../benchmarks/sample_selection/README.md) · [QC](../benchmarks/qc_anomaly/README.md)
