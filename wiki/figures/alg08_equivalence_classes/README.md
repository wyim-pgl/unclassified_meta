# panel-quant: one candidate set per fragment, then equivalence classes

**Caption.** How `panel-quant` counts reads against a panel of targets and decoys. **a**, Ten example fragments
with the alignments Bowtie 2 reports and their scores; only the alignments at the best score define the
candidate set of a fragment. **b**, Fragments with the same candidate set are pooled into equivalence classes;
each class has one outcome under the ledger policy. **c**, The counts of the sample under `--ambiguous ledger`
(default), where a class with several candidates is counted for no feature, and under `--ambiguous em`, where
its fragments are shared among the candidates. The bar plot compares the three features.

## Steps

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

## Where in the code

- `src/unclassified_meta/fragments.py`: `run_bowtie2`, `sam_fragments`, `best_refs`, `fragment_class`,
  `count_classes`, `outcome_of_class`
- `src/unclassified_meta/panel.py`: `quantify`, `_ledger_policy`, `write_class_tables`, `load_seq2feature`
- `src/unclassified_meta/em.py`: `expected_counts`, `round_preserving`
- `native/um-fragments`: optional helper with the same counting loop

## Limits

- The example uses single reads and short sequence names (`c1`, `chr1`); real panel sequences are named
  `contig|...`, `ref|...`, `decoy|host:<name>|...`. A, B and C stand for feature ids.
- The script fits the toy classes with plain EM from the package's start and stops on the tangent-plane bound;
  the package accelerates the same map with SQUAREM. The toy result was compared once with
  `em.expected_counts` and agrees to all 6 written decimals.
- Not drawn: `--reads-scope`, the per-sample cache, `--imputations`, the provenance seal.

Run: `~/miniconda3/bin/python alg08_equivalence_classes.py`
