# panel-build: contigs become features, everything else becomes a decoy

**Caption.** How `panel-build` turns the contigs of a finished `run` into a quantification panel. **a**, Seven
example contigs with their category, the method that classified them, the closest reference, the identity of
that hit and the pooled read-back fragments. **b**, The features: contigs with the same closest reference form
one bin; the fragment-weighted nucleotide identity decides between class `same` and `like`; a protein-only hit
gives `protein_like`; unmatched contigs are clustered. The reference genome of a `like` bin is a feature of its
own. **c**, Every sequence of `panel.fa` with the feature or decoy class that `seq2feature.tsv` records for it.

## Steps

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

## Where in the code

- `src/unclassified_meta/panel.py`: `define_features`, `_bin_row` (bins, weighted identity, class, label)
- `src/unclassified_meta/panel.py`: `cluster_unmatched`, `single_linkage` (unmatched contigs)
- `src/unclassified_meta/panel.py`: `build_panel` (reference genomes, decoys, `seq2feature.tsv`, provenance)
- `src/unclassified_meta/panel.py`: `refs_namespaces` (namespace strings), `verify_panel` (the seal check)
- `src/unclassified_meta/cli.py`: `panel-build` options and defaults

## Limits

- The contigs, accessions and the namespace strings (`refseq_viral_r230`, `refseq_viral_protein_r230`) are
  invented for the example; real namespaces carry the release recorded by the run.
- Not drawn: `--strain-clusters` (one feature per strain cluster, `parent_feature`), `--contig-bins`,
  `--extra-targets`, Kraken2/Centrifuger contig bins, the `mixed_identity`, `short_contigs_only` and
  `circular_candidate` columns, and the checks of references against `references.used.json`.
- The script follows `define_features` on the toy table without importing the package. The feature ids, labels
  and the weighted identity were compared once with `panel.define_features` and agree.

Run: `~/miniconda3/bin/python alg07_panel_build.py`
