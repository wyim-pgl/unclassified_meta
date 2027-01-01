# From raw reads to differential abundance in five stages

![slide](alg01_overview.png)

**Caption.** (a) The five stages of `full-pipeline`. Stages 1 to 3 are one command each (`preprocess`,
`classify-reads`, `run`) and the boxes are the steps inside it; in Stages 4 and 5 every box is one command,
with the folder it writes on the right. Dashed boxes are optional. The sheet under each stage is the sealed
output that the next stage reads. (b) The read pairs of one example sample in RNA mode. The left bar splits
10,000 raw pairs into the pairs removed in Stage 1 and the 4,000 clean pairs; the right bar splits those 4,000
into the classifier side and the panel side, and the six parts add up to the total again.

## Steps

1. **Stage 1, `preprocess`.** fastp trims the reads and drops low-complexity reads. In DNA mode Bowtie 2 `--local` maps them to the host index
   and only pairs with both mates unmapped stay. In RNA mode BBDuk and SortMeRNA remove rRNA reads, then STAR
   maps to the host genome and the unmapped reads stay. With `--organelle-index` or `--organelle-species`
   Bowtie 2 then removes host-organelle reads in both modes. Output: `01_preprocess/` (`clean_reads/`,
   `samplesheet.clean.tsv`, `preprocess_summary.tsv`).
2. **Stage 2, `classify-reads`.** Centrifuger writes up to 5 assignments per read (`-k 5`, `--hitk-factor 40`).
   An assignment is accepted when its score is at least `--min-score` (0) and its hit length at least
   `--min-hitlen` (25, the `full-pipeline` and `classify-reads` default). Output: `02_classify/`
   (`reports/*.cfr.tsv`, `reports.tsv`, `samplesheet.classified.tsv`, `classify_summary.tsv`). With
   `classify.min_hitlen: auto` (`--min-hitlen auto`) and no `--control-summary`, `full-pipeline` also runs
   `control-reads` (`--n-reads 50000`, `02_control_reads/`), `classify-reads` on them
   (`02_control_classify/`) and `control-summary` (`02_control_summary/`, targets 1 % chance hits and 1 % FDR),
   takes the thresholds from that table, rewrites `classify_summary.tsv` and uses the same thresholds in Stages
   3 and 4. `classify-audit` is a separate command that `full-pipeline` does not run.
3. **Stage 3, `run`.** Reads without an accepted assignment are written to `unclassified_reads/`, pooled over
   samples and assembled (`assembler: auto` is rnaSPAdes in RNA mode and PenguiN in DNA mode, or MEGAHIT for a DNA
   pool above 50 million read pairs). Each contig gets one
   category from an ordered list of layers (rRNA, organelle, host, virus, k-mer database, fungal and protist markers, protein; the first
   match wins) and the reads are mapped back per sample. Output: `03_run/`.
4. **Stage 4.** `contig-bin` (only with `panel.run_contig_bin: true`), `panel-build` (`04_panel/`),
   `panel-quant --ambiguous em --imputations 10` on the unclassified reads (`04_quant_em/`), `panel-taxonomy`
   (`04_ptx/`), and per rank `taxa-table --assign lca` (`04_taxa_<rank>_lca/`) and `taxa-table --assign em
   --merge-panel` (`04_taxa_<rank>_em/`, merged table in `merged/`).
5. **Stage 5, per rank.** `taxa-uncertainty` (100 bootstraps, 10 realizations), `bleed-floor` on the taxa table
   and on the merged table, `detection`, `da` (ANCOM-BC2 with `--struc-zero`, pooled over the imputations,
   `--p-adjust BH`) and `da-robustness` (ANCOM-BC2, ALDEx2 and LinDA; skipped with `stats.skip_robustness`).
   `effective-abundance` is a separate optional command.
6. **Panel b.** Stage 1 records `raw_reads`, `after_fastp`, `after_rrna`, `after_host` and `clean_reads`; the example
   has no organelle step, so the last two are equal. Of the clean pairs,
   those with an accepted assignment are counted by `taxa-table` (kept at the rank, in a dropped lineage, or
   unresolved above the rank); the others are counted once by `panel-quant` (panel features, decoys, unmapped).
   `merged/reconciliation.tsv` checks that the two sides add up to the sample's input reads.

## Where in the code

- `src/unclassified_meta/full_pipeline.py`: `STAGES`, `DEFAULT_FULL_CONFIG`, `_run_stage1_preprocess` to
  `_run_stage5_stats`, `run_full_pipeline` (folder names and the options passed to each command)
- `src/unclassified_meta/preprocess.py`: `preprocess_samples`
- `src/unclassified_meta/classify_reads.py`; `src/unclassified_meta/extract.py`: `centrifuge_reads` (accepted
  assignment)
- `src/unclassified_meta/assemble.py`: `choose_assembler`; `src/unclassified_meta/classify.py` (layer order)
- `src/unclassified_meta/panel.py`: `quantify` (ledger of the panel side); `src/unclassified_meta/taxa.py`: `LEDGER_COLS`,
  `merge_with_panel` (reconciliation)
- Reference.md section 12

## Limits

- The counts in panel b are invented for the example (`input/partition.tsv`); they are not from a real sample.
- Folder names are shown for rank S only; `panel.ranks` defaults to G and S and every per-rank folder exists
  for both.
- Only the main hand-over between stages is drawn. `taxa-table` also reads the reports of Stage 2, and
  `panel-quant` reads `03_run/unclassified_reads/`.
- With `--ambiguous ledger` (the `panel-quant` default outside `full-pipeline`) the panel side has two more
  ledger columns for ambiguous fragments; they are not drawn.
- The seal file is `MANIFEST.json`, except `provenance.json` in `04_panel/` and `04_quant_em/` (slide 2).
