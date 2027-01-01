# An output folder is sealed last and checked before it is read

![slide](alg02_seal_verify.png)

**Caption.** (a) One output folder at four moments while `taxa-table` writes it again: sealed by an earlier
run, after `begin()`, after the files are written, and after `seal()`. Each row is a file with the first
characters of its sha256; grey rows are absent files. The line under each box says whether a consumer would
accept the folder at that moment. (b) The manifest that `seal()` writes. (c) The checks of `verify()` in the
order of the code. (d) Four changes made to the sealed folder and the error the next step raises; the
checksums and the messages are computed by the script from the example files.

## Steps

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

## Where in the code

- `src/unclassified_meta/manifest.py`: `MARKER`, `begin`, `invalidate`, `previous_artifacts`, `STALE_NAME`,
  `remove_stale`, `seal`, `verify`, `_changed_label`, `resolve_artifact`, `verify_file`, `verify_consumed`, `sealed_bytes`, `private_copies`
- `src/unclassified_meta/io_utils.py`: `staged`, `refuse_overlap`, `same_file`, `preflight`, `folder_lock`
- `src/unclassified_meta/taxa.py`: `_write_table` (`previous_artifacts`, `begin`, `remove_stale`, staged
  writes, `seal`: the order the slide follows), `merge_with_panel` (the consumer of panel d, `what="taxa tables"`)
- `src/unclassified_meta/panel.py`: `build_panel` (writes `provenance.json` last), `verify_panel`,
  `write_quant_provenance`, `verify_quant`

## Limits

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
