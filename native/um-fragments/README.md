# um-fragments

An optional native helper for the per-read text loops of `unclassified_meta`. The Python code stays the reference implementation and runs whenever the helper is not built or is switched off (`UNCLASSIFIED_META_NATIVE=0`). Using the helper must not change any output.

```bash
# Rust 1.86; from the repository root
cargo build --release --locked -p um-fragments --manifest-path native/Cargo.toml
native/target/release/um-fragments --version        # um-fragments 0.1.0
```

Python finds the binary through `unclassified_meta.native.find("um-fragments")`: `UNCLASSIFIED_META_NATIVE_DIR`, then `native/target/release`, then `PATH`. The only dependency outside the standard library is `flate2` (gzip input), pinned exactly.

## What it replaces

| Subcommand | Python function | Input | What comes back |
|---|---|---|---|
| `sam-primary` | `fragments.count_primary` | SAM on standard input | fragments per reference sequence, number of fragments |
| `sam-classes --map FILE` | `fragments.count_classes`, and `count_features` through it | SAM on standard input | fragments per class of best-scoring features, number of fragments |
| `kraken2 FILE[.gz]` | `extract.parse_kraken2` | Kraken2 per-read output | the IDs of the reads to extract, the three counts and a checksum of every read ID |
| `centrifuge [--min-score N] [--min-hitlen N] FILE[.gz]` | `extract.parse_centrifuge` | Centrifuge / Centrifuger per-read output | the same |
| `centrifuge-audit [--min-score N] [--min-hitlen N] [--fallback-taxid ID]... FILE[.gz]` | `classify_audit._audit_one_sample` | Centrifuge / Centrifuger per-read output | the 11 threshold-accounted read counts |
| `control-grid --scores N,.. --hitlens N,.. [--prefix P] [--all-control] FILE[.gz]` | `control._file_grids` (control-summary, Centrifuge(r), not the `--max-real-reads-per-file` subsample) | Centrifuge / Centrifuger per-read output | a format line (`um-fragments control-grid 1`; Python refuses any other and asks for a rebuild), then the read count and the (hit-length cutoff x score bin) counts of the control and of the real reads |

The whole loop moves, including the aggregation: `sam_fragments`, `primary_target`, `best_refs` and `fragment_class` for SAM, `centrifuge_reads` and `normalise_read_id` for the classifier output. Python never receives one object per SAM record.

- **SAM.** `fragments.run_bowtie2` marks the Bowtie 2 output stream it hands to `consume`. When `count_primary`, `count_classes` or `count_features` gets a marked stream, the helper inherits Bowtie 2's pipe as its standard input and Python reads only the count table. `count_classes` sends the sequence -> feature map as a temporary binary file (`u32 length, name, u32 rank` per sequence, the rank being the feature's position among the sorted distinct features) and gets each class back as its ranks. `count_features` is computed from the classes with `outcome_of_class`. Lines from anything else (a list, an ordinary file object) stay in Python, and so does a map whose values are not `str`. A `consume` that calls one of the three functions must not read from the stream first.
- **Classifier output.** The callers (`pipeline`, `classify_reads`) need the read IDs as Python sets, so these are streamed: the IDs of the reads to extract in file order, a separator line, then `total <tab> classified <tab> low-score <tab> sum h <tab> sum h^2`, where the last two numbers are a checksum of every read ID (`io_utils.IdChecksum`). Python fills the set without a Python-level loop and stops when the number of IDs does not equal total minus classified. `centrifuge_reads` and `centrifuge_read_hits` (used by `taxa-table` and the panel taxonomy) are generators with per-read consumers and are not replaced.

## How equality is kept

The helper reads text the way Python does: UTF-8 with errors as errors, universal newlines (`\r\n` and a lone `\r` end a line), `str.split`/`strip` whitespace including U+001C-U+001F, `int()` literals (sign, surrounding whitespace, single underscores, the 4300-digit limit) and `float()` literals truncated like `int(float(x))`. Details that are easy to lose are kept on purpose: a three-column SAM line keeps its line end in the reference name, the `AS:i` tag is read before the flag, a class is looked up only for the best-scoring alignments, a Centrifuge hit length is parsed only when the score passes, counters keep first-appearance order, and gzip input may have several members and zero padding.

Exit status 0 is success, 1 an I/O failure, 2 a usage error and 3 input that the Python parser refuses as well. For status 3 the last line of standard error is `UMERR <tab> kind <tab> hex text`, and Python raises what its own parser raises: the same `ValueError` text for a line that is not Kraken2 or Centrifuge output or a read that occurs twice, the same `KeyError` for a sequence missing from the feature map, and for a number or read ID the exception of `int(text)`, `int(float(text))` or `normalise_read_id(text)` itself. Any other non-zero exit raises `StepError` with the helper's standard error. There is no silent fallback after a failure.

Known differences, all of them failures and never a different result:

- A number written with non-ASCII digits or padded with non-ASCII whitespace, and an `AS:i` score beyond 128 bits, are accepted by Python and refused by the helper (`StepError` naming the value, with the advice to rerun with `UNCLASSIFIED_META_NATIVE=0`).
- A damaged gzip file fails with `StepError` instead of `EOFError` / `BadGzipFile`; bytes that are not UTF-8 raise `UnicodeDecodeError` in both, with a different position in the message.
- When several sequences of one fragment are missing from the feature map, Python names one of them in set order and the helper names the first.
- `run_bowtie2` reports `max_rss_gb` as the largest child process so far, which now includes the helper (a few MB plus the feature map).

The helper is used only when Python would decode the text as UTF-8 (`strict`), and for Centrifuge thresholds that are plain integers within 64 bits; otherwise the Python code runs.

## Verification

```bash
cargo test -p um-fragments --manifest-path native/Cargo.toml
E=/path/to/micromamba/envs
UNCLASSIFIED_META_NATIVE_DIR=native/target/release PYTHONPATH=src PATH=$E/unclassified_meta/bin:$PATH \
  python -m pytest -q -p no:warnings -rs tests/test_native_fragments.py
```

The Rust unit tests cover line reading, the Python number and whitespace rules and each subcommand; `tests/cli.rs` covers the exit statuses, the error line, `--version` and gzip input. `tests/test_native_fragments.py` runs every input twice, with `UNCLASSIFIED_META_NATIVE=0` and `=1`, and asks for the same value in the same order or the same exception with the same message. The SAM comparisons go through `run_bowtie2` with a stand-in `bowtie2`, the route `panel-quant` and the read-back step use. Covered: paired and single records, secondary and supplementary alignments, missing `AS` tags, header lines, short and malformed lines, line-end variants, the score and hit-length thresholds, empty and gzip input, and seeded random inputs (20,000 fragments; 60,000 reads). The tests that compare skip when the helper is not built; one test shows that the Python code runs with `UNCLASSIFIED_META_NATIVE=0`, and one that a helper exiting non-zero raises with its standard error.

## Timing

`tests/bench.py` writes synthetic inputs, times each function with the helper off and on in one process, and checks that the two results are equal.

```bash
PYTHONPATH=src UNCLASSIFIED_META_NATIVE_DIR=native/target/release \
  python native/um-fragments/tests/bench.py /path/to/workdir --reads 2000000
```

One run with 2,000,000 simulated fragments / reads, helper built with Rust 1.86 (`--release`), Python 3.11.18:

| Function | Input lines | Python (s) | Helper (s) | Ratio |
|---|---:|---:|---:|---:|
| `count_primary` | 4,799,370 (1.7 GB SAM) | 18.0 | 7.2 | 2.5 |
| `count_classes` | 4,799,370 (1.7 GB SAM) | 37.5 | 12.4 | 3.0 |
| `parse_kraken2` | 2,000,000 | 3.2 | 2.7 | 1.2 |
| `parse_centrifuge` | 2,501,283 | 5.6 | 3.5 | 1.6 |
| `parse_centrifuge`, min score 150, min hit length 60 | 2,501,283 | 8.5 | 3.9 | 2.2 |

All five results were equal. Read these numbers as a rough guide only: the machine (Intel Xeon E5-1650 v4, 12 logical cores, WSL2) was shared and overloaded during the run (load average 25 at the start, 13 at the end), each value is a single measurement, and an earlier run under heavier load had `parse_kraken2` slower with the helper (5.7 s Python, 7.5 s helper, before the read IDs were stored without one allocation each). The SAM times include a `cat` of the file through a pipe in place of Bowtie 2; with the real aligner the alignment itself dominates and the gain is the Python process no longer sharing a core's worth of parsing with it. The classifier parsers gain least because both implementations end by building the same Python sets of read IDs, which the helper cannot shorten.
