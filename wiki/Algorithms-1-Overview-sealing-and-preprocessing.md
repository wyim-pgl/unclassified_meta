[Algorithms](Algorithms.md) / Overview, sealed folders and Stage 1

The whole workflow on one slide, the seal that connects the steps, and read cleaning.

* [From raw reads to differential abundance in five stages](#from-raw-reads-to-differential-abundance-in-five-stages)
* [An output folder is sealed last and checked before it is read](#an-output-folder-is-sealed-last-and-checked-before-it-is-read)
* [Stage 1: remove low-quality, rRNA and host reads (preprocess)](#stage-1-remove-low-quality-rrna-and-host-reads-preprocess)

## From raw reads to differential abundance in five stages

![From raw reads to differential abundance in five stages](figures/alg01_overview/alg01_overview.png)

(a) The five stages of `full-pipeline`. Stages 1 to 3 are one command each (`preprocess`, `classify-reads`, `run`) and the boxes are the steps inside it; in Stages 4 and 5 every box is one command, with the folder it writes on the right. Dashed boxes are optional. The sheet under each stage is the sealed output that the next stage reads. (b) The read pairs of one example sample in RNA mode. The left bar splits 10,000 raw pairs into the pairs removed in Stage 1 and the 4,000 clean pairs; the right bar splits those 4,000 into the classifier side and the panel side, and the six parts add up to the total again.

#### Steps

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

#### Where in the code

- `src/unclassified_meta/full_pipeline.py`: `STAGES`, `DEFAULT_FULL_CONFIG`, `_run_stage1_preprocess` to
  `_run_stage5_stats`, `run_full_pipeline` (folder names and the options passed to each command)
- `src/unclassified_meta/preprocess.py`: `preprocess_samples`
- `src/unclassified_meta/classify_reads.py`; `src/unclassified_meta/extract.py`: `centrifuge_reads` (accepted
  assignment)
- `src/unclassified_meta/assemble.py`: `choose_assembler`; `src/unclassified_meta/classify.py` (layer order)
- `src/unclassified_meta/panel.py`: `quantify` (ledger of the panel side); `src/unclassified_meta/taxa.py`: `LEDGER_COLS`,
  `merge_with_panel` (reconciliation)
- Reference.md section 12

#### Limits

- The counts in panel b are invented for the example (`input/partition.tsv`); they are not from a real sample.
- Folder names are shown for rank S only; `panel.ranks` defaults to G and S and every per-rank folder exists
  for both.
- Only the main hand-over between stages is drawn. `taxa-table` also reads the reports of Stage 2, and
  `panel-quant` reads `03_run/unclassified_reads/`.
- With `--ambiguous ledger` (the `panel-quant` default outside `full-pipeline`) the panel side has two more
  ledger columns for ambiguous fragments; they are not drawn.
- The seal file is `MANIFEST.json`, except `provenance.json` in `04_panel/` and `04_quant_em/` (slide 2).

Files: [`figures/alg01_overview/`](figures/alg01_overview) (input data, script, PNG, PDF, SVG).

## An output folder is sealed last and checked before it is read

![An output folder is sealed last and checked before it is read](figures/alg02_seal_verify/alg02_seal_verify.png)

(a) One output folder at four moments while `taxa-table` writes it again: sealed by an earlier run, after `begin()`, after the files are written, and after `seal()`. Each row is a file with the first characters of its sha256; grey rows are absent files. The line under each box says whether a consumer would accept the folder at that moment. (b) The manifest that `seal()` writes. (c) The checks of `verify()` in the order of the code. (d) Four changes made to the sealed folder and the error the next step raises; the checksums and the messages are computed by the script from the example files.

#### Steps

1. Before any write a command calls `refuse_overlap(outputs, inputs)`: it stops when an output is an input
   file, through the same path, a symbolic link or a hard link.
2. `previous_artifacts(folder)` reads `{file: sha256}` from the old manifest, so that the files of the earlier
   run can be recognized later.
3. `begin(folder, producer)` writes the marker `.unclassified_meta_generation` (it holds the producer name) and
   then deletes the old manifest. From here on the folder has a marker and no seal, and no consumer reads it.
4. `remove_stale(folder, previous, keep)` deletes files that the earlier run sealed and this run does not write
   (here `unique_counts.tsv`). It deletes a file only when its name matches `STALE_NAME`, it is a regular file
   inside the folder, not reached through a link, and its sha256 is still the sealed one.
5. Each file is written with `staged(path)`: a uniquely named `.<name>.<random>.part` file in the same folder,
   then `os.replace` into place. On an error only the temporary file is removed.
6. `seal(folder, files, record)` writes the manifest last, also through `staged`: the step record, the time
   (`sealed`) and `artifacts`, the sha256 of every listed file. A call with no files raises `ManifestError`.
7. A consumer calls `verify(folder, required=...)`. It fails when the manifest is missing, is not readable
   JSON, lists no artifacts, does not list a required file, or when a listed file is missing or has another
   sha256. A missing file and a changed file give the same message ("changed after they were sealed"); the
   missing one is named `<file>: missing` (`_changed_label`).
8. `verify_file(path)` also requires that the file itself is listed. `verify_consumed(paths)` checks only the
   files that will be read, refuses a folder with a marker and no manifest, and does not check folders that
   this program did not write.

#### Where in the code

- `src/unclassified_meta/manifest.py`: `MARKER`, `begin`, `invalidate`, `previous_artifacts`, `STALE_NAME`,
  `remove_stale`, `seal`, `verify`, `_changed_label`, `resolve_artifact`, `verify_file`, `verify_consumed`, `sealed_bytes`, `private_copies`
- `src/unclassified_meta/io_utils.py`: `staged`, `refuse_overlap`, `same_file`, `preflight`, `folder_lock`
- `src/unclassified_meta/taxa.py`: `_write_table` (`previous_artifacts`, `begin`, `remove_stale`, staged
  writes, `seal`: the order the slide follows), `merge_with_panel` (the consumer of panel d, `what="taxa tables"`)
- `src/unclassified_meta/panel.py`: `build_panel` (writes `provenance.json` last), `verify_panel`,
  `write_quant_provenance`, `verify_quant`

#### Limits

- The four files are a short example (`input/files.tsv`); a real `taxa-table --assign em` folder also holds
  `equivalence_classes.tsv` and `imputations/`. The folder is simulated in memory by the script. The same
  files were written to disk and run through the real `manifest` module once; the checksums and the four
  messages were identical.
- The order of `remove_stale` differs between commands: `taxa-table` calls it right after `begin`,
  `preprocess` and `classify-reads` just before `seal`.
- `panel-quant` seals with `manifest.seal(..., name="provenance.json")`. `panel-build` writes its
  `provenance.json` itself (with `staged`, last); `verify_panel` then makes the same missing/changed checks but
  raises `StepError` with its own wording.
- Not drawn: `private_copies` (a consumer copies its inputs and checks the copies), `sealed_bytes` (a consumer
  reads a sealed file once and checks those bytes against the manifest record), `folder_lock`,
  `preflight` (no links inside an output folder), and the sha256 cache for files of 1 MiB or more.
- The time in the manifest is an example value.

Files: [`figures/alg02_seal_verify/`](figures/alg02_seal_verify) (input data, script, PNG, PDF, SVG).

## Stage 1: remove low-quality, rRNA and host reads (preprocess)

![Stage 1: remove low-quality, rRNA and host reads (preprocess)](figures/alg03_preprocess/alg03_preprocess.png)

(a) The filters of `preprocess`. Every sample goes through fastp; an RNA run then removes rRNA reads with BBDuk and SortMeRNA and host reads with STAR, a DNA run removes host reads with Bowtie 2 and samtools. The dashed box is optional: Bowtie 2 against host organelle genomes, in both modes. The names on the arrows are the columns of `preprocess_summary.tsv`, with the counts of two example samples. (b) Six read pairs in DNA mode: a pair stays only when both mates are unmapped. (c) The files the stage writes and the summary rows of the two examples. (d) Read pairs left after each step for the two examples, and the mode that `full-pipeline` takes for each domain when none is set.

#### Steps

1. `count_fastq` counts the records of R1: `raw_reads`.
2. fastp trims adapters and low-quality bases (extra flags: `--fastp-args`; skip: `--skip-fastp`). By default it
   also trims 3' poly-G tails of NovaSeq and NextSeq runs (`-g`; `--no-trim-poly-g`) and removes low-complexity
   reads (`-y -Y 30`; `--complexity-threshold N`, `--no-low-complexity-filter`). The R1 records left are
   `after_fastp`.
3. RNA mode with `--rrna <FASTA>`: BBDuk (`k=31`, `ref=<FASTA>`; `--skip-bbduk`) and then SortMeRNA
   (`--fastx --other`, for pairs `--paired_in --out2`; `--skip-sortmerna`); the reads SortMeRNA writes as
   "other" go on. Their count is `after_rrna`. Without `--rrna`, and always in DNA mode, `after_rrna` equals
   `after_fastp`.
4. DNA mode: `bowtie2 --local` (`--bowtie2-mode`) against the host index, then `samtools view -f 12 -F 256`,
   `samtools sort -n`, `samtools fastq`. Flag 12 keeps a read only when the read and its mate are unmapped;
   single-end samples use `-f 4`.
5. RNA mode: STAR against the host genome with `--outReadsUnmapped Fastx --outSAMtype None`; the files
   `Unmapped.out.mate1/2` are gzipped into `clean_reads/`.
6. `--host-index` is an existing index (Bowtie 2 prefix, STAR genome folder) or a FASTA; from a FASTA the index
   is built once under `work/`. It is required unless `--domain environment`; without it the reads are copied
   after step 2 or 3.
7. Host organelles (optional): with `--organelle-index` (a Bowtie 2 prefix or a FASTA) or `--organelle-species
   human,mouse --refs refs`, the reads left after the host are mapped with Bowtie 2 to those organelle genomes
   and only pairs with both mates unmapped stay. The count before this step is `after_host`. `full-pipeline
   --domain human` uses `refs/organelle/human_mitochondrion.fna` when it exists and nothing else is set.
   Fungal and protist organelles are never removed here; they are classified in Stage 3.
8. The clean files are counted: `clean_reads`, and `clean_pct = round(100 * clean_reads / raw_reads, 4)`.
9. `samplesheet.clean.tsv` (columns `sample`, `r1`, `r2`, `classifier_output`, `classifier`; the last two are
   `.` and `none`) and `preprocess_summary.tsv` are written, then the folder is sealed with `MANIFEST.json`.
10. Mode: `preprocess` needs `--mode dna|rna`. `full-pipeline` uses `mode` from the YAML or `--mode`; when
   neither is given it takes `DOMAIN_DEFAULT_MODE` (plant: rna; human, animal, environment: dna) and warns when
   that is not rna.

#### Where in the code

- `src/unclassified_meta/preprocess.py`: `preprocess_samples`, `_run_fastp`, `_run_bbduk`, `_run_sortmerna`,
  `_run_bowtie2_deplete`, `_run_star_deplete`, `_resolve_bowtie2_index`, `_resolve_star_index`,
  `_clean_read_paths`
- `src/unclassified_meta/full_pipeline.py`: `DOMAIN_DEFAULT_MODE`, `default_full_config`, `load_full_config`,
  `_run_stage1_preprocess`
- `src/unclassified_meta/config.py`: `write_samplesheet`, `validate_samples`, `DOMAINS`
- `src/unclassified_meta/cli.py`: the `preprocess` parser (options and defaults)
- `configs/domains/{plant,human,animal,environment}.yaml`

#### Limits

- The counts are invented for the example (`input/summary.tsv`, `input/pairs.tsv`); only the DNA example uses
  the organelle step; one run has one mode, so
  the two columns of panel c come from two runs.
- BBDuk and SortMeRNA are counted together: there is no column for the reads left after BBDuk alone.
- `low_complexity_reads` is taken from the fastp report, which counts reads; the other columns count R1 records.
- How STAR decides that a pair is unmapped is STAR's own rule and is not drawn; panel b is the DNA rule only.
- Not drawn: the per-sample step cache under `work/` (a sample is redone only when its inputs or options
  change), `--keep-work`, `--star-args`, `--bbduk-args`, and the stale-file clean-up before the seal.
- `full-pipeline` passes `assemble.references.rrna` as `--rrna` when `preprocess.rrna` is not set.
- Not drawn: the checks of the sample sheet before the first write (`validate_samples`); a sample name may hold
  letters, digits, `.`, `_` and `-` only, and a name made of dots only is refused.

Files: [`figures/alg03_preprocess/`](figures/alg03_preprocess) (input data, script, PNG, PDF, SVG).
