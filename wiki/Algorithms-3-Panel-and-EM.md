[Algorithms](Algorithms.md) / Stage 4: panel, equivalence classes, EM and its uncertainty

How assembled contigs become countable features and how reads that fit several features are assigned.

* [panel-build: contigs become features, everything else becomes a decoy](#panel-build-contigs-become-features-everything-else-becomes-a-decoy)
* [panel-quant: one candidate set per fragment, then equivalence classes](#panel-quant-one-candidate-set-per-fragment-then-equivalence-classes)
* [EM assignment: reads that fit several targets are shared by estimated abundance](#em-assignment-reads-that-fit-several-targets-are-shared-by-estimated-abundance)
* [How sure is the assignment: realizations, read bootstrap and a confidence class](#how-sure-is-the-assignment-realizations-read-bootstrap-and-a-confidence-class)

## panel-build: contigs become features, everything else becomes a decoy

![panel-build: contigs become features, everything else becomes a decoy](figures/alg07_panel_build/alg07_panel_build.png)

How `panel-build` turns the contigs of a finished `run` into a quantification panel. **a**, Seven example contigs with their category, the method that classified them, the closest reference, the identity of that hit and the pooled read-back fragments. **b**, The features: contigs with the same closest reference form one bin; the fragment-weighted nucleotide identity decides between class `same` and `like`; a protein-only hit gives `protein_like`; unmatched contigs are clustered. The reference genome of a `like` bin is a feature of its own. **c**, Every sequence of `panel.fa` with the feature or decoy class that `seq2feature.tsv` records for it.

#### Steps

1. **Select contigs (a).** `--categories` (default `virus`; the example uses `virus,unclassified`) or
   `--contigs FILE` picks the contigs of `tables/contig_category.tsv` that become targets. Contig k7 (bacteria)
   is not selected.
2. **Bin by closest reference (b).** A contig with a nucleotide hit goes to the bin of its `best_hit`. The
   identity of the bin is the mean BLASTN identity weighted by the fragments of `tables/contig_counts.tsv`
   (contig length when that table is missing): (99.1 x 900 + 93.0 x 60) / 960 = 98.72. At or above
   `--same-identity` (default 95) the class is `same` and the label is the reference name; below it the class is
   `like` and the label ends in `-like`.
3. **Protein-only hits.** A contig classified by `diamond_blastx` is binned by the organism in the protein
   title; class `protein_like`, label `X-like (protein only)`.
4. **Contigs without a hit.** BLASTN (megablast) among them; pairs with at least 90 % identity over at least
   50 % of the shorter contig are joined by single linkage. Each cluster is one feature,
   `denovo|cluster_NNNN|unmatched`. With `--contig-bins` the bins of `contig-bin` are used instead.
5. **Reference genomes.** Unless `--no-reference-genomes` is given, the genome a nucleotide bin is named after
   is added: to the same feature for a `same` bin, as a separate `...|reference` feature next to a `like` bin.
6. **Decoys (c).** Host genome(s), the rRNA reference and the run's other contigs are appended as
   `decoy_host:<name>`, `decoy_rrna` and `decoy_other_contigs` (`--no-host-decoy`, `--no-rrna-decoy`,
   `--no-other-contig-decoy`). Contigs whose category is a loaded host or rRNA are not added a second time.
7. **Files.** `panel.fa` and its Bowtie 2 index, `features.tsv`, `seq2feature.tsv` (sequence,
   feature_or_decoy, kind, source), `decoys.tsv` (decoy, source, n_sequences, total_length) and, written last,
   `provenance.json` (panel_id, artifact identities, parameters, namespaces, input checksums, tool versions,
   numbers of features, target and decoy sequences).

#### Where in the code

- `src/unclassified_meta/panel.py`: `define_features`, `_bin_row` (bins, weighted identity, class, label)
- `src/unclassified_meta/panel.py`: `cluster_unmatched`, `single_linkage` (unmatched contigs)
- `src/unclassified_meta/panel.py`: `build_panel` (reference genomes, decoys, `seq2feature.tsv`, provenance)
- `src/unclassified_meta/panel.py`: `refs_namespaces` (namespace strings), `verify_panel` (the seal check)
- `src/unclassified_meta/cli.py`: `panel-build` options and defaults

#### Limits

- The contigs, accessions and the namespace strings (`refseq_viral_r230`, `refseq_viral_protein_r230`) are
  invented for the example; real namespaces carry the release recorded by the run.
- Not drawn: `--strain-clusters` (one feature per strain cluster, `parent_feature`), `--contig-bins`,
  `--extra-targets`, Kraken2/Centrifuger contig bins, the `mixed_identity`, `short_contigs_only` and
  `circular_candidate` columns, and the checks of references against `references.used.json`.
- The script follows `define_features` on the toy table without importing the package. The feature ids, labels
  and the weighted identity were compared once with `panel.define_features` and agree.

Run: `~/miniconda3/bin/python alg07_panel_build.py`

Files: [`figures/alg07_panel_build/`](figures/alg07_panel_build) (input data, script, PNG, PDF, SVG).

## panel-quant: one candidate set per fragment, then equivalence classes

![panel-quant: one candidate set per fragment, then equivalence classes](figures/alg08_equivalence_classes/alg08_equivalence_classes.png)

How `panel-quant` counts reads against a panel of targets and decoys. **a**, Ten example fragments with the alignments Bowtie 2 reports and their scores; only the alignments at the best score define the candidate set of a fragment. **b**, Fragments with the same candidate set are pooled into equivalence classes; each class has one outcome under the ledger policy. **c**, The counts of the sample under `--ambiguous ledger` (default), where a class with several candidates is counted for no feature, and under `--ambiguous em`, where its fragments are shared among the candidates. The bar plot compares the three features.

#### Steps

1. **Align (a).** Bowtie 2 with `--sensitive -k 10` (`--preset`, `-k/--max-alignments`) aligns the reads of a
   sample to `panel/index`, targets and decoys together.
2. **Best alignments (a).** For each mate the alignments whose `AS` equals that mate's best score are kept;
   lower-scoring ones are ignored (f01). For read pairs the kept alignments of both mates are pooled.
3. **Candidate set (a).** Each kept sequence is looked up in `seq2feature.tsv`. Two sequences of the same
   feature give one candidate (f02). The sorted set of features and decoy classes is the fragment's class; an
   empty set means unmapped (f10).
4. **Equivalence classes (b).** Fragments are counted per class and written to `equivalence_classes.tsv`
   (sample, candidates, fragments). `unique_counts.tsv` holds the classes with one target only.
5. **Ledger policy (b, c).** One target: counted for that feature. Several targets: `ambiguous`. Targets and
   decoys: `ambiguous_decoy`. One decoy class: `decoy_<class>`. Several decoy classes: `decoy_mixed`. No
   candidate: `unmapped`. Under `--ambiguous ledger` `counts.tsv` holds whole numbers.
6. **EM policy (c).** Under `--ambiguous em` the mapped classes are fitted by `em.expected_counts`; decoys
   compete as candidates. Features get expected fragments (6 decimals) in `counts.tsv`; decoy classes get
   theirs in `ledger.tsv`; `ambiguous`, `ambiguous_decoy` and `decoy_mixed` are then 0.
7. **Check.** In both modes the outcomes of a sample must add up to its input fragments (10 here).

#### Where in the code

- `src/unclassified_meta/fragments.py`: `run_bowtie2`, `sam_fragments`, `best_refs`, `fragment_class`,
  `count_classes`, `outcome_of_class`
- `src/unclassified_meta/panel.py`: `quantify`, `_ledger_policy`, `write_class_tables`, `load_seq2feature`
- `src/unclassified_meta/em.py`: `expected_counts`, `round_preserving`
- `native/um-fragments`: optional helper with the same counting loop

#### Limits

- The example uses single reads and short sequence names (`c1`, `chr1`); real panel sequences are named
  `contig|...`, `ref|...`, `decoy|host:<name>|...`. A, B and C stand for feature ids.
- The script fits the toy classes with plain EM from the package's start and stops on the tangent-plane bound;
  the package accelerates the same map with SQUAREM. The toy result was compared once with
  `em.expected_counts` and agrees to all 6 written decimals.
- Not drawn: `--reads-scope`, the per-sample cache, `--imputations`, the provenance seal.

Run: `~/miniconda3/bin/python alg08_equivalence_classes.py`

Files: [`figures/alg08_equivalence_classes/`](figures/alg08_equivalence_classes) (input data, script, PNG, PDF, SVG).

## EM assignment: reads that fit several targets are shared by estimated abundance

![EM assignment: reads that fit several targets are shared by estimated abundance](figures/alg09_em_assignment/alg09_em_assignment.png)

The EM behind `--ambiguous em` and `--assign em` (`em.expected_counts`). **a**, Six example equivalence classes of one sample, the log-likelihood of the target proportions, and what is decided before any iteration: independent groups, targets whose best share is exactly zero, and the closed form for laminar groups. **b**, E-step and M-step with the expected reads, the log-likelihood and the certified bound of the first EM steps, one step computed by hand, and the counts as they are written. **c**, The certified bound per EM step for plain EM and for SQUAREM, with the stop level, and the acceleration rule.

#### Steps

1. **Classes (a).** Input is `{candidate set: reads}`; here 108 reads in six classes over targets A-D.
2. **Groups (a).** Targets that share no read are fitted separately (`_class_components`).
3. **Dominated targets (a).** D occurs only together with A, and A is in more classes: moving D's share to A
   never lowers the likelihood, so D is set to exactly 0 before the fit (`dominated`).
4. **Laminar groups (a).** When any two classes of a group are nested or disjoint the maximum has a closed
   form (`_Tree.flow`): a child's share is the reads below it over the reads below its parent. The example has
   crossing classes ({A, B} and {B, C}) and needs EM.
5. **Start (b).** Every shared class is split evenly among its non-dominated candidates: 58, 36, 14, 0.
6. **E-step and M-step (b).** Expected reads x_i = theta_i * sum over the classes with i of n_j / (share of
   the class); new proportions theta_i = x_i / N. The table lists steps 0-4 and the last plain EM step.
7. **Stop rule (b, c).** The bound max_i(x_i / theta_i) - N limits how far the log-likelihood is below its
   maximum. The fit stops when the bound, or the tighter dual bound of `_dual_gap`, is at most
   min(`gap_tol` 0.5, `dual_tol` 1e-4). `max_iter` is 200000; a fit that does not get there has
   `converged = False` and `panel-quant` stops with an error.
8. **SQUAREM (c).** From two EM steps the code extrapolates, takes one more EM step and keeps the result only
   if the log-likelihood is not below that of the second EM step; otherwise the step length moves toward the
   plain EM step. The example needs 22 plain EM steps or 4 SQUAREM iterations (12 EM steps).
9. **Rounding (b).** `round_preserving` writes 6 decimals and rounds the largest remainders up so that the
   written counts still add up to the reads.

#### Where in the code

- `src/unclassified_meta/em.py`: `expected_counts`, `_class_components`, `_fit_component`, `dominated`
- `src/unclassified_meta/em.py`: `_Classes.estep`, `_Classes.loglik`, `_grad`, `_gap`, `_dual_gap`, `_squarem`
- `src/unclassified_meta/em.py`: `_Tree` (laminar closed form), `round_preserving`, `GAP_TOL`, `DUAL_TOL`
- `native/um-em` (`--engine native`): the same kernel in Rust; `native/um-em/README.md`

#### Limits

- The script implements plain EM, SQUAREM (scheme S3 with backtracking) and both bounds on the toy classes. It
  leaves out `_newton_polish`, which the package tries only every 128th iteration of small slow groups.
- The x axis of the plot counts EM steps computed; one SQUAREM iteration costs two EM steps plus one per
  extrapolation tried. The package reports SQUAREM iterations (4 here).
- The plot shows the tangent-plane bound for both methods; the package may stop slightly earlier on the dual
  bound. On the toy classes the script's SQUAREM result was compared once with `em.expected_counts`: the same
  counts and the same 4 iterations.
- No genome-length scaling is drawn because the code has none: the EM works on read counts.

Run: `~/miniconda3/bin/python alg09_em_assignment.py`

Files: [`figures/alg09_em_assignment/`](figures/alg09_em_assignment) (input data, script, PNG, PDF, SVG).

## How sure is the assignment: realizations, read bootstrap and a confidence class

![How sure is the assignment: realizations, read bootstrap and a confidence class](figures/alg10_imputation_bootstrap/alg10_imputation_bootstrap.png)

Three views of the uncertainty behind an EM count, for one example sample with three targets. **a**, Posterior realizations: the shares of the candidates of a shared class are drawn from a Dirichlet distribution and the shared reads are then drawn as whole reads; four of twenty realizations with their mean and SD. **b**, Read bootstrap: all input fragments are drawn again with replacement as one multinomial over the classes, unmapped reads included, and the EM is fitted again; four replicates and the summary of one hundred. **c**, Bootstrap counts relative to the EM count, and the confidence class of each feature with the rule that gives it.

#### Steps

1. **Classes (a).** 700 input fragments: 300 only A, 8 only B, 100 shared by A and B, 150 only C, 142 unmapped.
   The EM count is A 397.40, B 10.60, C 150.
2. **Realizations (a).** For a laminar group the draw is exact: shares from Dirichlet(own reads + prior 0.5),
   then the shared reads as one multinomial of whole reads. Groups with crossing classes use a Gibbs chain of
   the same two draws (500 sweeps, started by importance resampling from 256 candidates). `em-uncertainty
   --realizations` (default 20) writes them; `panel-quant --imputations M` writes such tables for
   `da --imputations`, which pools the fits with Rubin's rules.
3. **Read bootstrap (b).** `--bootstraps` (default 100). Each replicate is one multinomial(input fragments,
   class fragments / input fragments) over the classes sorted by candidate tuple, the unmapped class included,
   so a replicate keeps the fragment total. The EM is refitted on the mapped classes of the replicate.
4. **Summary (b).** `em_bootstrap_abundance.tsv`: `em`, `boot_mean`, `boot_sd`, `boot_p2_5`, `boot_p97_5` and
   `boot_cv` (given when `boot_mean` is at least `--min-mean-for-cv`, default 1).
5. **taxa-uncertainty (b).** The same draw over the classifier's classes and its other reads; for a merged
   table whose panel counted the unclassified reads, one multinomial covers both sides.
6. **Confidence class (c).** `unique_fraction` = unique fragments / EM fragments, totals over samples.
   `low`: fraction below `--unique-fraction-cut` (default 0.5; `em_driven`), or fewer than 10 unique
   fragments, or median bootstrap CV above 0.5, or EM more than 2 x unique. `high`: not low, fraction at
   least 0.8, CV at most 0.2, identity class `same` or `reference`, not `mixed_identity`. `moderate`:
   otherwise. Here A is moderate (0.755), B is low (8 unique fragments), C is high.

#### Where in the code

- `src/unclassified_meta/em.py`: `imputations`, `_Tree.flow`, `_chains`, `_sir_starts`, `PRIOR`, `SWEEPS`
- `src/unclassified_meta/uncertainty.py`: `resample_classes`, `_sample_task`, `run`, `classify`,
  `confidence_rule`, `add_arguments`
- `src/unclassified_meta/taxa_uncertainty.py`: `_sample_task` (the three bootstrap layouts), `_taxa_criteria`
- `src/unclassified_meta/panel.py`: `quantify` (`--imputations`), `src/unclassified_meta/em.py`: `rubin`

#### Limits

- The toy group is laminar, so the script uses the closed form for the fit and the exact Dirichlet-tree draw.
  The Gibbs chain for crossing classes is described in one line and not run.
- The script uses the package's seeding (`default_rng([seed, 3, sample_index])` for the bootstrap, stream 4
  for the realizations) and the same order of draws. Its EM count, the first realizations and replicates,
  and the bootstrap mean and SD were compared once with `uncertainty._sample_task` and agree. This holds for
  `--engine python`; the native engine has its own random stream.
- One sample only: `boot_cv_median` is a median over samples and the totals are sums over samples.
- Not drawn: the alternative criteria (`even_split`, `any_candidate`), aggregation, the two output figures,
  the joint-EM layout of `taxa-uncertainty`, Rubin's rules themselves.
- The bootstrap and the realizations describe read sampling and assignment in one library. They are not
  biological replicates.

Run: `~/miniconda3/bin/python alg10_imputation_bootstrap.py`

Files: [`figures/alg10_imputation_bootstrap/`](figures/alg10_imputation_bootstrap) (input data, script, PNG, PDF, SVG).
