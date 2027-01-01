## Introduction

These pages explain the algorithms of `unclassified-meta` one slide at a time. Every slide follows a small example with numbers that can be checked by hand, from the input of a step to its output.

* One slide per algorithm, 16:9, ready to be shown in a lab meeting.
* The numbers on a slide are computed by its script from the files in its `input/` folder.
* Names, options and defaults were read from the code. Where the code and the README differ, the slide follows the code and the page says so under Limits.
* Each slide links to a page with the steps in words and the functions that implement them.

[한국어](ko/Algorithms.md)

## Slides

### Overview, sealed folders and Stage 1

The whole workflow on one slide, the seal that connects the steps, and read cleaning.

#### [From raw reads to differential abundance in five stages](Algorithms-1-Overview-sealing-and-preprocessing.md#from-raw-reads-to-differential-abundance-in-five-stages)

[![From raw reads to differential abundance in five stages](figures/alg01_overview/alg01_overview.png)](Algorithms-1-Overview-sealing-and-preprocessing.md#from-raw-reads-to-differential-abundance-in-five-stages)

(a) The five stages of `full-pipeline`. Stages 1 to 3 are one command each (`preprocess`, `classify-reads`, `run`) and the boxes are the steps inside it; in Stages 4 and 5 every box is one command, with the folder it writes on the right. Dashed boxes are optional. The sheet under each stage is the sealed output that the next stage reads. (b) The read pairs of one example sample in RNA mode. The left bar splits 10,000 raw pairs into the pairs removed in Stage 1 and the 4,000 clean pairs; the right bar splits those 4,000 into the classifier side and the panel side, and the six parts add up to the total again.

#### [An output folder is sealed last and checked before it is read](Algorithms-1-Overview-sealing-and-preprocessing.md#an-output-folder-is-sealed-last-and-checked-before-it-is-read)

[![An output folder is sealed last and checked before it is read](figures/alg02_seal_verify/alg02_seal_verify.png)](Algorithms-1-Overview-sealing-and-preprocessing.md#an-output-folder-is-sealed-last-and-checked-before-it-is-read)

(a) One output folder at four moments while `taxa-table` writes it again: sealed by an earlier run, after `begin()`, after the files are written, and after `seal()`. Each row is a file with the first characters of its sha256; grey rows are absent files. The line under each box says whether a consumer would accept the folder at that moment. (b) The manifest that `seal()` writes. (c) The checks of `verify()` in the order of the code. (d) Four changes made to the sealed folder and the error the next step raises; the checksums and the messages are computed by the script from the example files.

#### [Stage 1: remove low-quality, rRNA and host reads (preprocess)](Algorithms-1-Overview-sealing-and-preprocessing.md#stage-1-remove-low-quality-rrna-and-host-reads-preprocess)

[![Stage 1: remove low-quality, rRNA and host reads (preprocess)](figures/alg03_preprocess/alg03_preprocess.png)](Algorithms-1-Overview-sealing-and-preprocessing.md#stage-1-remove-low-quality-rrna-and-host-reads-preprocess)

(a) The filters of `preprocess`. Every sample goes through fastp; an RNA run then removes rRNA reads with BBDuk and SortMeRNA and host reads with STAR, a DNA run removes host reads with Bowtie 2 and samtools. The dashed box is optional: Bowtie 2 against host organelle genomes, in both modes. The names on the arrows are the columns of `preprocess_summary.tsv`, with the counts of two example samples. (b) Six read pairs in DNA mode: a pair stays only when both mates are unmapped. (c) The files the stage writes and the summary rows of the two examples. (d) Read pairs left after each step for the two examples, and the mode that `full-pipeline` takes for each domain when none is set.

### Stages 2 and 3: classification, thresholds, assembly

How a read becomes classified or unclassified, how the thresholds are checked, and what happens to the unclassified reads.

#### [Classify each read, then keep only assignments above two thresholds](Algorithms-2-Classification-and-assembly.md#classify-each-read-then-keep-only-assignments-above-two-thresholds)

[![Classify each read, then keep only assignments above two thresholds](figures/alg04_classify_thresholds/alg04_classify_thresholds.png)](Algorithms-2-Classification-and-assembly.md#classify-each-read-then-keep-only-assignments-above-two-thresholds)

Stage 2 of the pipeline. (a) `classify-reads` runs Centrifuger on each sample and keeps its per-read output, one line per assignment. Ten toy lines of eight reads show the rule: a line is accepted when it names a sequence and a taxon and its score and hit length reach `--min-score` and `--min-hitlen`; a read is classified, low score or unclassified. (b) Reversed control reads match no genome, so the share of them still classified at a threshold is the chance-hit rate. The plot shows this rate and the false-discovery bound derived from it for 200 toy control and 200 toy real reads, and the cell that `--min-hitlen auto` takes. (c) `classify-audit` reports which share of reads passes the chosen thresholds and how much of it lies beyond chance.

#### [Assemble the unclassified reads, then give each contig one category](Algorithms-2-Classification-and-assembly.md#assemble-the-unclassified-reads-then-give-each-contig-one-category)

[![Assemble the unclassified reads, then give each contig one category](figures/alg05_assemble_classify_contigs/alg05_assemble_classify_contigs.png)](Algorithms-2-Classification-and-assembly.md#assemble-the-unclassified-reads-then-give-each-contig-one-category)

Stage 3 of the pipeline (`run`). (a) The reads without an accepted classifier assignment are extracted per sample, subsampled, pooled over all samples and assembled once; contigs of at least 300 bp are kept and renamed. (b) Every contig then goes through the evidence layers from left to right. The column heads give the program and the default rule of each layer. Seven toy contigs show the outcomes: a boxed value is the hit that passes its layer and fixes the category, a value without a box is a hit that fails the rule, and an empty cell means the contig was not tested because an earlier layer had already taken it.

#### [How much of a contig is covered, and how reads are counted on contigs](Algorithms-2-Classification-and-assembly.md#how-much-of-a-contig-is-covered-and-how-reads-are-counted-on-contigs)

[![How much of a contig is covered, and how reads are counted on contigs](figures/alg06_readback_paf_cover/alg06_readback_paf_cover.png)](Algorithms-2-Classification-and-assembly.md#how-much-of-a-contig-is-covered-and-how-reads-are-counted-on-contigs)

Two small calculations of Stage 3 (`run`). (a) Host layer: minimap2 writes one PAF line per alignment of a contig. The table and the interval drawing show four toy lines of one 2,400 bp contig; the overlapping intervals are merged (blue), the merged length over the contig length is the cover, and the line with the most matches gives the best hit and the identity. (b) Read-back: Bowtie 2 aligns each sample's reads to the contigs. The table lists the SAM records of five toy read pairs and the contig each pair is counted for; the bars are the resulting fragments per category.

### Stage 4: panel, equivalence classes, EM and its uncertainty

How assembled contigs become countable features and how reads that fit several features are assigned.

#### [panel-build: contigs become features, everything else becomes a decoy](Algorithms-3-Panel-and-EM.md#panel-build-contigs-become-features-everything-else-becomes-a-decoy)

[![panel-build: contigs become features, everything else becomes a decoy](figures/alg07_panel_build/alg07_panel_build.png)](Algorithms-3-Panel-and-EM.md#panel-build-contigs-become-features-everything-else-becomes-a-decoy)

How `panel-build` turns the contigs of a finished `run` into a quantification panel. **a**, Seven example contigs with their category, the method that classified them, the closest reference, the identity of that hit and the pooled read-back fragments. **b**, The features: contigs with the same closest reference form one bin; the fragment-weighted nucleotide identity decides between class `same` and `like`; a protein-only hit gives `protein_like`; unmatched contigs are clustered. The reference genome of a `like` bin is a feature of its own. **c**, Every sequence of `panel.fa` with the feature or decoy class that `seq2feature.tsv` records for it.

#### [panel-quant: one candidate set per fragment, then equivalence classes](Algorithms-3-Panel-and-EM.md#panel-quant-one-candidate-set-per-fragment-then-equivalence-classes)

[![panel-quant: one candidate set per fragment, then equivalence classes](figures/alg08_equivalence_classes/alg08_equivalence_classes.png)](Algorithms-3-Panel-and-EM.md#panel-quant-one-candidate-set-per-fragment-then-equivalence-classes)

How `panel-quant` counts reads against a panel of targets and decoys. **a**, Ten example fragments with the alignments Bowtie 2 reports and their scores; only the alignments at the best score define the candidate set of a fragment. **b**, Fragments with the same candidate set are pooled into equivalence classes; each class has one outcome under the ledger policy. **c**, The counts of the sample under `--ambiguous ledger` (default), where a class with several candidates is counted for no feature, and under `--ambiguous em`, where its fragments are shared among the candidates. The bar plot compares the three features.

#### [EM assignment: reads that fit several targets are shared by estimated abundance](Algorithms-3-Panel-and-EM.md#em-assignment-reads-that-fit-several-targets-are-shared-by-estimated-abundance)

[![EM assignment: reads that fit several targets are shared by estimated abundance](figures/alg09_em_assignment/alg09_em_assignment.png)](Algorithms-3-Panel-and-EM.md#em-assignment-reads-that-fit-several-targets-are-shared-by-estimated-abundance)

The EM behind `--ambiguous em` and `--assign em` (`em.expected_counts`). **a**, Six example equivalence classes of one sample, the log-likelihood of the target proportions, and what is decided before any iteration: independent groups, targets whose best share is exactly zero, and the closed form for laminar groups. **b**, E-step and M-step with the expected reads, the log-likelihood and the certified bound of the first EM steps, one step computed by hand, and the counts as they are written. **c**, The certified bound per EM step for plain EM and for SQUAREM, with the stop level, and the acceleration rule.

#### [How sure is the assignment: realizations, read bootstrap and a confidence class](Algorithms-3-Panel-and-EM.md#how-sure-is-the-assignment-realizations-read-bootstrap-and-a-confidence-class)

[![How sure is the assignment: realizations, read bootstrap and a confidence class](figures/alg10_imputation_bootstrap/alg10_imputation_bootstrap.png)](Algorithms-3-Panel-and-EM.md#how-sure-is-the-assignment-realizations-read-bootstrap-and-a-confidence-class)

Three views of the uncertainty behind an EM count, for one example sample with three targets. **a**, Posterior realizations: the shares of the candidates of a shared class are drawn from a Dirichlet distribution and the shared reads are then drawn as whole reads; four of twenty realizations with their mean and SD. **b**, Read bootstrap: all input fragments are drawn again with replacement as one multinomial over the classes, unmapped reads included, and the EM is fitted again; four replicates and the summary of one hundred. **c**, Bootstrap counts relative to the EM count, and the confidence class of each feature with the rule that gives it.

### Stage 4: taxa tables, joint EM, effective abundance, panel taxonomy

How classifier reads and panel reads end in one table per rank.

#### [One count table from per-read classifier lines and panel features](Algorithms-4-Taxa-tables.md#one-count-table-from-per-read-classifier-lines-and-panel-features)

[![One count table from per-read classifier lines and panel features](figures/alg11_taxa_table_merge/alg11_taxa_table_merge.png)](Algorithms-4-Taxa-tables.md#one-count-table-from-per-read-classifier-lines-and-panel-features)

(a) The taxonomy of the index (family F, genus G, species A and B, strain A1) and the nine reads of one sample, with the accepted taxa of each read and its outcome under `--assign lca` and `--assign em`. (b) The count table at rank S and the ledger under both rules: LCA sends the two reads that fit A and B to the genus, above the rank; EM shares them 0.75 : 0.25. (c) `--merge-panel` with `--panel-taxonomy`: the three reads the classifier left were counted on the panel; feature P1 (taxID A1) is added to row A, P2 keeps its own row, the unmapped read is `panel_rest`, and the reconciliation adds up to nine reads.

#### [Joint EM: one fit for the classifier reads and the panel reads of a taxon](Algorithms-4-Taxa-tables.md#joint-em-one-fit-for-the-classifier-reads-and-the-panel-reads-of-a-taxon)

[![Joint EM: one fit for the classifier reads and the panel reads of a taxon](figures/alg12_joint_em/alg12_joint_em.png)](Algorithms-4-Taxa-tables.md#joint-em-one-fit-for-the-classifier-reads-and-the-panel-reads-of-a-taxon)

(a) The read classes of one sample from the two sealed class tables: the classifier side (`taxa-table --per-read --assign em`) and the panel side (`panel-quant --ambiguous em`), with the class each one becomes in the joint fit. `--panel-taxonomy` placed P1 and P2 on taxa A and B; P3 has no taxID; a decoy stays a candidate. (b) Taxon A counted in two ways: `posthoc` fits each side alone and adds the rows (16 + 4 = 20); `joint-em` sums classes with the same candidates and fits once (9 + 22 x 0.643 = 23.14). (c) The merged counts under both modes with a bar plot (P3 is the same in both), and the panel reads per feature in `collapsed.tsv`.

#### [Effective abundance: read counts divided by the length that can give a read](Algorithms-4-Taxa-tables.md#effective-abundance-read-counts-divided-by-the-length-that-can-give-a-read)

[![Effective abundance: read counts divided by the length that can give a read](figures/alg13_effective_abundance/alg13_effective_abundance.png)](Algorithms-4-Taxa-tables.md#effective-abundance-read-counts-divided-by-the-length-that-can-give-a-read)

(a) Where the length L of each row comes from in the example: three taxon rows from `--size-table` with `--seqid2taxid` (sequences summed per assembly, assemblies of a taxID averaged) and one panel feature from the panel's `features.tsv`; the notes list the other sources. (b) The three formulas and the worked table: effective length, reads per 1,000 bp (RPK) and the share of genome copies, for four rows of one sample. (c) Bar plot of the share of reads and the share of copies of each row, and the three files the command writes. The count table itself is only read.

#### [One organism, one feature: a taxID for each panel feature](Algorithms-4-Taxa-tables.md#one-organism-one-feature-a-taxid-for-each-panel-feature)

[![One organism, one feature: a taxID for each panel feature](figures/alg14_panel_taxonomy/alg14_panel_taxonomy.png)](Algorithms-4-Taxa-tables.md#one-organism-one-feature-a-taxid-for-each-panel-feature)

(a) The three commands (or one with `--centrifuger-db`), the taxonomy of the index and the eight target sequences of four panel features with their accepted taxIDs, hit length and resulting taxon. (b) The three rules applied per feature by sequence length, the support of every taxon in feature P2, and the resulting `panel_taxonomy.tsv` rows; a note shows what `--min-cover 0.25` changes. (c) What the merge at rank S does with each feature (`collapsed.tsv` status) and the reads of one sample without and with the link: P1 joins row A (40 + 12 = 52) and the other features keep their rows.

### Stage 5: bleed floor, detection, differential abundance, robustness

From a count table to a tested difference between groups.

#### [Reads leaked from other libraries: the bleed floor](Algorithms-5-Statistics.md#reads-leaked-from-other-libraries-the-bleed-floor)

[![Reads leaked from other libraries: the bleed floor](figures/alg15_bleed_floor/alg15_bleed_floor.png)](Algorithms-5-Statistics.md#reads-leaked-from-other-libraries-the-bleed-floor)

`bleed-floor` on a toy lane of four libraries (H1, H2 healthy; D1, D2 diseased) and three taxa. (a) The count table and, for every cell, `pooled_other`: the reads of the taxon in the other libraries of the lane. (b) The implied rate of each exposed marker, the leak rate of each library (the 0.10 quantile of those rates), the expected leak lambda = rate x pooled_other and the floor max(k x lambda, Poisson 0.999 quantile of lambda). (c) The flag of every cell, the observed counts against the floor, and the groups whose reads are all below the floor (`bleed_only_zero`). No count is changed; ANCOM-BC2's structural-zero rule still sees presence in those groups.

#### [Zeros with EM counts: the evidence behind presence and structural zeros](Algorithms-5-Statistics.md#zeros-with-em-counts-the-evidence-behind-presence-and-structural-zeros)

[![Zeros with EM counts: the evidence behind presence and structural zeros](figures/alg16_detection_structural_zero/alg16_detection_structural_zero.png)](Algorithms-5-Statistics.md#zeros-with-em-counts-the-evidence-behind-presence-and-structural-zeros)

`detection` for one toy taxon in three healthy and three diseased samples. (a) The per-sample evidence: LCA reads, unique reads, EM expected counts, the mean and nonzero share over four imputations, and the bleed floor with its flag; the plot shows the three count sources per sample. The healthy samples have no unique read, but EM gives two of them a fraction of a shared read. (b) The per-group summary: samples with count != 0, reads, and whether every sample of the group is 0, for each source. (c) What the tests downstream do: the structural zero is ANCOM-BC2's own rule on the table it is given, and the EM values stay as written.

#### [Differential abundance over imputed tables: ANCOM-BC2 and Rubin's rules](Algorithms-5-Statistics.md#differential-abundance-over-imputed-tables-ancom-bc2-and-rubins-rules)

[![Differential abundance over imputed tables: ANCOM-BC2 and Rubin's rules](figures/alg17_da_ancombc2_mi/alg17_da_ancombc2_mi.png)](Algorithms-5-Statistics.md#differential-abundance-over-imputed-tables-ancom-bc2-and-rubins-rules)

`da --imputations` on toy fits. (a) ANCOM-BC2 is run on the EM expected table and on each of the M imputation tables; only the M imputation fits are pooled. (b) Pooling one taxon over M = 3 fits: the mean estimate, the within and between variance, the total variance, lambda (`fmi`), the Barnard-Rubin degrees of freedom and the two-sided p; the plot shows each fit and the pooled estimate with its standard error. (c) `mi_results.tsv` for five taxa with the BH-adjusted q, and `mi_structural_zeros.tsv`: structural zeros are counted per taxon over the fits and are never pooled.

#### [Does a differential-abundance call survive other methods and other samples?](Algorithms-5-Statistics.md#does-a-differential-abundance-call-survive-other-methods-and-other-samples)

[![Does a differential-abundance call survive other methods and other samples?](figures/alg18_robustness/alg18_robustness.png)](Algorithms-5-Statistics.md#does-a-differential-abundance-call-survive-other-methods-and-other-samples)

`da-robustness` on toy results. (a) One prevalence filter, then ANCOM-BC2, ALDEx2 and LinDA (optionally MaAsLin 3) on the same samples, formula and reference level. (b) The primary fits of five taxa as a dot matrix: triangle up or down for the sign of the effect, filled when q < 0.05; next to it the number of significant methods and the concordance class. A call on which all three agree is reported as "Robust across three complementary differential abundance frameworks". (c) The replicate checks reported in separate columns: leave one unit out, the exact sign-flip test over units, the share check, and the rule behind `conclusion`.

### Learned models: evidence layers and benchmarks

Each learned model is an added layer that is compared with the existing rule on held-out data.

#### [A learned evidence layer for contigs without a database hit](Algorithms-6-Learned-models.md#a-learned-evidence-layer-for-contigs-without-a-database-hit)

[![A learned evidence layer for contigs without a database hit](figures/alg19_learned_unhit_classification/alg19_learned_unhit_classification.png)](Algorithms-6-Learned-models.md#a-learned-evidence-layer-for-contigs-without-a-database-hit)

Proposed design; only panel a runs today. (a) The implemented census: a contig counts as "no hit" when its category is `unclassified` and its best hit is empty. In the toy run 3 of 8 contigs have no hit and carry 180 of the 4,000 unclassified reads used (4.5%), which passes the gate. (b) The proposed layer: public models trained on sequence would label no-hit contigs and open reading frames and write the result to a separate column of `hit_evidence.tsv`. (c) The constraints the proposal fixes, and the planned comparison of alignment only against alignment plus the learned layer on taxa held out of the reference.

#### [Grouping the contigs of one unknown organism into a bin](Algorithms-6-Learned-models.md#grouping-the-contigs-of-one-unknown-organism-into-a-bin)

[![Grouping the contigs of one unknown organism into a bin](figures/alg20_contig_bin/alg20_contig_bin.png)](Algorithms-6-Learned-models.md#grouping-the-contigs-of-one-unknown-organism-into-a-bin)

`contig-bin` on six toy contigs. (a) Inputs: length, GC, reference hit and read counts in six samples; the plot shows coverage as log(1 + reads per kb). (b) Evidence for pairs of contigs: GC difference, tetranucleotide (TNF) cosine similarity, Pearson and cosine similarity of coverage, and paired-end mate bridges, with the linking rule and the complete-linkage merge steps. (c) Result: c1, c2 and c3 form `bin_0001`; c4 and c5 fit but c5 has a reference hit, so the pair is only listed in `split_diagnosis.tsv`; c6 follows c1 across samples but differs in GC and stays alone. No model is trained: every threshold is a fixed option.

#### [A calibrated confidence score for newly recovered taxa](Algorithms-6-Learned-models.md#a-calibrated-confidence-score-for-newly-recovered-taxa)

[![A calibrated confidence score for newly recovered taxa](figures/alg21_recovery_confidence/alg21_recovery_confidence.png)](Algorithms-6-Learned-models.md#a-calibrated-confidence-score-for-newly-recovered-taxa)

The recovery-confidence benchmark on invented data. (a) The evidence columns that enter the model, the columns that never do, and the four data splits: train fits the ridge logistic regression, dev recalibrates it and fixes the thresholds, test and external are only scored. (b) Seven test candidates with their evidence, the existing rule's call, the probability and the truth; below, correct and false calls of the rule, a unique-read ranking and the model, at the fixed thresholds and at the rule's number of false calls. (c) Reliability curve of the test probabilities in tenths, and the held-out comparison rule.

#### [Choosing which samples to analyze deeper within a CPU budget](Algorithms-6-Learned-models.md#choosing-which-samples-to-analyze-deeper-within-a-cpu-budget)

[![Choosing which samples to analyze deeper within a CPU budget](figures/alg22_sample_selection/alg22_sample_selection.png)](Algorithms-6-Learned-models.md#choosing-which-samples-to-analyze-deeper-within-a-cpu-budget)

The sample-selection benchmark on invented data. (a) Model inputs from the shallow pass, the target log(1 + new taxa / CPU hours) from the deep pass, and the splits: train fits a ridge regression, dev chooses the penalty, test is ranked once. (b) Eight held-out samples with their shallow features, predicted rate, both orders and the deep-pass cost and yield; below, which samples each order runs with 40% of the CPU hours. (c) New taxa recovered against the CPU-hour budget for the predicted-rate order, the unclassified-read order, the mean of 100 random orders and the best subset in hindsight, and the adoption rule.

#### [Ranking samples for QC review by a multivariate anomaly score](Algorithms-6-Learned-models.md#ranking-samples-for-qc-review-by-a-multivariate-anomaly-score)

[![Ranking samples for QC review by a multivariate anomaly score](figures/alg23_qc_anomaly/alg23_qc_anomaly.png)](Algorithms-6-Learned-models.md#ranking-samples-for-qc-review-by-a-multivariate-anomaly-score)

The QC-anomaly benchmark on invented data. (a) The QC metrics that enter the model and how the reference of one domain and assay is estimated from clean training samples of two batches. (b) Eight held-out samples of a new batch, highest anomaly score first, with the existing rule's alerts, the largest metric deviations and the lab's QC record; below, anomalies found, false alarms and misses of the rule and of the top two by score. (c) Host fraction against unique support fraction: S4 passes each single limit but lies off the trend of the reference. The recommendation never allows automatic exclusion.

### Rust helpers and benchmarks

The optional Rust helpers, how they compare with the Python code, and two benchmarks.

#### [Optional Rust helpers and how Python calls them](Algorithms-7-Native-helpers-and-benchmarks.md#optional-rust-helpers-and-how-python-calls-them)

[![Optional Rust helpers and how Python calls them](figures/alg24_native_helpers/alg24_native_helpers.png)](Algorithms-7-Native-helpers-and-benchmarks.md#optional-rust-helpers-and-how-python-calls-them)

(a) `native.find(tool)`: the switch `UNCLASSIFIED_META_NATIVE`, then three places in a fixed order; a path means the helper runs, `None` means the Python code runs. The table below it applies the rule to three tools on a toy machine. (b) The nine helper calls of the three crates in `native/` (dark red), the Python function each replaces (navy) and what passes through the pipes. (c) Every signal a helper can return and what the Python caller does with it, including the "defer" answer of `um-paf`. (d) `um-em` is not picked up on its own: it is the EM engine selected with `--engine native`, recorded in the manifest.

#### [Python engine and Rust helpers: agreement and speed](Algorithms-7-Native-helpers-and-benchmarks.md#python-engine-and-rust-helpers-agreement-and-speed)

[![Python engine and Rust helpers: agreement and speed](figures/alg25_engine_agreement_speed/alg25_engine_agreement_speed.png)](Algorithms-7-Native-helpers-and-benchmarks.md#python-engine-and-rust-helpers-agreement-and-speed)

(a) Wall-clock seconds of nine calls with the Python code (navy) and with the Rust helper (dark red), on a log axis, grouped by helper. The two annotated ratios are the largest (`em.expected_counts` on one large sample, 17×) and the smallest (`strains.read_paf`, 1.1×). (b) What "agree within the convergence tolerance" means for `um-em`: on a toy set of six equivalence classes the certified gap between the log-likelihood and its maximum falls with every EM iteration; both engines may stop only below min(`gap_tol`, `dual_tol`) = 1e-4 nats. The table gives the largest count difference measured between the engines, and the text explains why random draws differ.

#### [Did the species change, or the genes it carries?](Algorithms-7-Native-helpers-and-benchmarks.md#did-the-species-change-or-the-genes-it-carries)

[![Did the species change, or the genes it carries?](figures/alg26_metapangenome/alg26_metapangenome.png)](Algorithms-7-Native-helpers-and-benchmarks.md#did-the-species-change-or-the-genes-it-carries)

Benchmark code (`benchmarks/metapangenome`), not a pipeline command. (a) The three catalogs and three read-assignment methods the benchmark crosses, and its three simulated regimes. (b) A worked example of regime 1: one species, three core and three accessory genes, one control and one treated sample. Gene depth divided by the depth of the species' core genes gives copies per cell; the lower table shows that a species estimate from all reference genes falls although the species did not change, while the core-only estimate stays flat. (c) Copies per cell of the six genes in both samples; the dashed line is one copy per cell.

#### [Zymo mock community: which step recovers each kit species](Algorithms-7-Native-helpers-and-benchmarks.md#zymo-mock-community-which-step-recovers-each-kit-species)

[![Zymo mock community: which step recovers each kit species](figures/alg27_zymo_benchmark/alg27_zymo_benchmark.png)](Algorithms-7-Native-helpers-and-benchmarks.md#zymo-mock-community-which-step-recovers-each-kit-species)

Benchmark script `benchmarks/metagenomics_eval/zymo_decomposition.py`; toy numbers. (a) The order of rules that decide whether a reference title or taxID is one of the kit species, applied to eight titles; the last column names the rule that decided. (b) One sample of 1,000 input fragments: counts per kit species after the baseline classifier, a larger database, and assembly plus panel; the recovery stage of each species; the remainder not assigned at the rank; and the L1 error against the expected shares. (c) Expected share and the shares found by the baseline and after assembly. (d) Expected shares are looked up by sample or by mixture label (even, log).

## How the slides are made

Each slide has its own folder under [`figures/`](figures) with the input data, the script and the outputs. The script reads only `input/` and writes the PNG, PDF and SVG again when it is run. The drawing rules are in [`figures/slide_style.py`](figures/slide_style.py), and [`figures/build_pages.py`](figures/build_pages.py) builds these pages from the README of each slide.

```console
python wiki/figures/alg09_em_assignment/alg09_em_assignment.py
python wiki/figures/build_pages.py
```
