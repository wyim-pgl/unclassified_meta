# Optional Rust helpers and how Python calls them

**Caption.** (a) `native.find(tool)`: the switch `UNCLASSIFIED_META_NATIVE`, then three places in a fixed
order; a path means the helper runs, `None` means the Python code runs. The table below it applies the rule
to three tools on a toy machine. (b) The nine helper calls of the three crates in `native/` (dark red), the
Python function each replaces (navy) and what passes through the pipes. (c) Every signal a helper can
return and what the Python caller does with it, including the "defer" answer of `um-paf`. (d) `um-em` is not
picked up on its own: it is the EM engine selected with `--engine native`, recorded in the manifest.

## Steps

1. `native.find(tool)` returns `None` when `UNCLASSIFIED_META_NATIVE` is `0`, `false`, `no` or `off`
   (default `1`). Otherwise it returns the first executable among
   `$UNCLASSIFIED_META_NATIVE_DIR/<tool>`, `native/target/release/<tool>` next to the checkout, and `<tool>`
   on `PATH`. Known tools: `um-em`, `um-fragments`, `um-paf` (`native.TOOLS`).
2. Worked example (`input/find_example.tsv`): `um-fragments` exists only in place 2, so `find` returns
   place 2; `um-paf` exists in all three, so place 1 wins; `um-em` exists nowhere, so `find` returns `None`.
   With the switch at `0` all three are `None`. The script applies the search order to the table.
3. Panel b (`input/helpers.tsv`). `um-fragments sam-primary` and `sam-classes --map FILE` read the Bowtie 2
   output pipe as their standard input and return count rows plus the number of fragments; `sam-classes`
   gets the sequence -> feature map as a temporary binary file. `um-fragments kraken2 FILE` and
   `centrifuge [--min-score N] [--min-hitlen N] FILE` stream the IDs of the reads to extract, a separator line
   and `total, classified, low-score, sum h, sum h^2` (the last two are the `io_utils.IdChecksum` of every read ID). `um-fragments centrifuge-audit [--min-score N] [--min-hitlen N]
   [--fallback-taxid ID]... FILE` does the per-read accounting of one sample for the `classify-audit` command
   (`classify_audit._audit_one_sample`) and prints one line of 11 counts: total, unfiltered_any, no_hit,
   classified, named_classified, fallback_only, below_threshold, hl_lt25, hl_25_29, hl_ge30, unclassified.
   `um-fragments control-grid --scores N,.. --hitlens N,.. [--prefix P] [--all-control] FILE` builds the
   threshold grids of one Centrifuge(r) file for `control-summary` (`control._file_grids`): a format line
   `um-fragments control-grid 1`, then one line each for the control and the real reads with the read count
   and the (hit-length cutoff x score bin) counts. `control-summary --threads` runs one file per worker.
   `um-paf cover FILE` and `segments FILE` print integer tables that
   end with `#um-paf<TAB>ok<TAB><rows>`. `um-em fit | impute | resample` reads a job text (`um-em 1`, `params`,
   `key`, `draws`, `block`..., `end`) on standard input and prints `point` / `boot` / `real` records and `end`.
4. `um-fragments` and `um-paf` are used whenever they are found; the result must equal the Python result
   (values, order, error type and message). `um-fragments` is used only for a Bowtie 2 stream of
   `run_bowtie2` that nothing has read, when the text is decoded as strict UTF-8, and for Centrifuge
   thresholds that are plain 64-bit integers. `centrifuge-audit` is used under the same two conditions
   (strict UTF-8, plain 64-bit integer thresholds), only with the default Bloom filter size and fallback
   taxIDs that are non-empty text without surrounding blanks. `control-grid` is used for Centrifuge(r) files
   (not Kraken2), without `--max-real-reads-per-file`, for strict UTF-8 text and 64-bit grid values.
   `um-paf` returns integers only, and Python computes
   `round(100 * matches / block, 2)` and `covered / qlen`.
5. Panel c (`input/outcomes.tsv`). `um-fragments`: exit 3 with a last stderr line
   `UMERR<TAB>kind<TAB>hex text` becomes the exception of Python's own parser (`ValueError`, `KeyError`, or
   that of `int(text)`, `int(float(text))`, `normalise_read_id(text)`); any other non-zero exit is a
   `StepError` (`native.raise_helper_error`). For `centrifuge-audit` the kinds `centrifuge-audit-columns`
   and `centrifuge-blocks` become the `ValueError` of the Python audit (fewer than 6 columns; a read in
   separated blocks), and an answer without 11 fields is a `StepError`. For `control-grid` the kinds
   `control-columns` and `centrifuge-blocks` become the `ValueError` of the Python code; exit 2 (a build
   without the subcommand) and any other format line are a `StepError` that asks for a rebuild. A
   `kraken2` / `centrifuge` answer whose counts do not add up is a `StepError` too. `um-paf`: `#um-paf<TAB>defer<TAB><reason>` hands the file back
   and the Python parser reads it; exit 65 is a `ValueError` with the helper's message; another exit or a
   missing closing line is a `StepError` (`classify.run_um_paf`). `um-em`: a non-zero exit or incomplete
   output is a `RuntimeError` (`em.native_job`). No failure falls back to Python.
6. Panel d. `--engine python` is the default and starts no helper. `--engine native` fails before any work
   when `um-em` is not found. The engine is kept in `UNCLASSIFIED_META_EM_ENGINE` for worker processes.
   Manifests record `"engine": "native"` and `"engine_native": {helper, helper_sha256, generator, seed_derivation,
   sampling, tolerance}` (`em.engine_record`). `em.require_engine_of` refuses EM tables made by the other engine in
   `taxa-uncertainty` and in `taxa-table --merge-panel --merge-mode joint-em`.

## Where in the code

- `src/unclassified_meta/native.py`: `find`, `enabled`, `version`, `utf8_strict`, `raise_helper_error`
- `src/unclassified_meta/fragments.py`: `_helper_for`, `_helper_rows`, `native_count_primary`,
  `native_count_classes`, `count_primary`, `count_classes`, `count_features`, `run_bowtie2`
- `src/unclassified_meta/extract.py`: `_native_parse`, `_fits_helper`, `parse_kraken2`, `parse_centrifuge`
- `src/unclassified_meta/classify_audit.py`: `_native_audit`, `_audit_one_sample` (uses `extract._fits_helper`)
- `src/unclassified_meta/control.py`: `_native_grids`, `_file_grids`, `NATIVE_GRID_FORMAT`
- `src/unclassified_meta/classify.py`: `run_um_paf`, `parse_paf_cover`, `parse_paf_cover_python`
- `src/unclassified_meta/strains.py`: `read_paf`, `parse_paf`, `parse_cs`
- `src/unclassified_meta/em.py`: `engine`, `set_engine`, `native_binary`, `native_job`, `engine_record`,
  `require_engine_of`, `add_engine_argument`
- `native/um-fragments/README.md`, `native/um-paf/README.md`, `native/um-em/README.md`, `native/Cargo.toml`

## Limits

- `native/` has three crates (`um-em`, `um-fragments`, `um-paf`). The Centrifuge audit and the control grid
  are subcommands of `um-fragments` (`src/audit.rs`, `src/control.rs`), not crates of their own; the two-pass
  Bloom-filter check for reads in separated blocks is not drawn.
- The toy machine of panel a is invented; no binary was built or run for this slide.
- Left out: the exact job and output formats, exit codes 1 and 2 of `um-fragments` (I/O and usage errors,
  both `StepError`), the known cases where the helper refuses a value Python accepts (`StepError` with the
  advice to rerun with `UNCLASSIFIED_META_NATIVE=0`), `UNCLASSIFIED_META_EM_THREADS`, and timings
  (see `alg25_engine_agreement_speed`).
