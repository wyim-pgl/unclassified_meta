# um-paf

An optional Rust helper for the two places where unclassified_meta reads minimap2 PAF files in Python loops. The Python code stays as the reference implementation and as the fallback; the helper must give the same result on every file, so using it never changes an output.

| Mode | Replaces | Rust does | Python still does |
|---|---|---|---|
| `um-paf cover FILE.paf` | `classify.parse_paf_cover` (host layer of `classify`) | reads every line, keeps the best target per query (most matches, first on a tie), merges the query intervals (`merged_cover`) | divides and rounds: `round(100 * matches / block, 2)` and `covered / qlen` |
| `um-paf segments FILE.paf` | `strains.parse_paf` + `strains.parse_cs` (`strain-evidence`, `minimap2 -c --cs`) | skips secondary alignments, reads the cs string into differences, checks the cs end against the PAF column | builds the `Segment` and `Diff` records from the columns (`strains.read_paf`); `build_track` is unchanged |

```bash
# Rust 1.86, standard library only (no dependencies)
cargo build --release --locked -p um-paf --manifest-path native/Cargo.toml
native/target/release/um-paf --version        # um-paf 0.1.0
```

Python finds the binary only through `unclassified_meta.native.find("um-paf")`: `UNCLASSIFIED_META_NATIVE_DIR`, then `native/target/release`, then `PATH`. `UNCLASSIFIED_META_NATIVE=0` switches it off. Without the binary the Python parsers run as before.

## Output

`cover` prints one line per query in order of first appearance: `query target matches block qlen covered_bp`. `segments` prints one line per kept alignment in file order: `contig qlen qstart qend strand ref rlen rstart rend mapq pos kind ref alt`, where the last four columns are parallel comma-separated lists with one item per difference (`pos` 0-based on the reference, `kind` snv | ins | del, bases in upper case). Both end with a closing line `#um-paf<TAB>ok<TAB><rows>`; Python refuses a table without it or with another row count.

| Exit | Meaning | Python caller |
|---|---|---|
| 0, closing line `ok` | the table is complete | uses it |
| 0, only `#um-paf<TAB>defer<TAB><reason>` | the helper hands the file back | runs the Python parser on the file |
| 65 | malformed input; stderr is exactly the message of Python's `ValueError` | raises `ValueError` with that message |
| 2 | usage error | raises `StepError` with stderr |
| anything else | failure | raises `StepError` with stderr; never a fallback |

## Why the results are identical

- **Floats are Python's.** The helper returns integers only. The identity and cover fractions are computed in Python with the same expressions as the reference, so `round(x, 2)` is not re-implemented.
- **Order.** Queries keep the order of their first line and alignments keep file order, which is the dict and list order of the reference.
- **Errors.** A missing cs tag, an unreadable cs string (first 60 characters quoted), a spliced cs token and a cs end that disagrees with the PAF column give the same `ValueError` text. The checks run in the reference's order, and the first malformed line decides.
- **Only inputs that can be read the same way are answered.** Python reads the file as text (locale encoding, universal newlines) and converts with `int()`, which also takes spaces, underscores, non-ASCII digits and numbers of any size, and quotes the text in its own error. The helper answers only for ASCII files whose integer fields are a plain optional sign and digits within 64 bits; it treats `\n`, `\r\n` and a lone `\r` as line ends as Python does. For anything else, or a file it cannot open, it prints `defer` and Python reads the file itself, so those values and errors are Python's own. A missing file for `cover` is answered in Python before the helper starts (empty result).

Checks:

```bash
cargo test -p um-paf --manifest-path native/Cargo.toml     # unit tests + command line contract
E=/path/to/micromamba/envs
PYTHONPATH=src PATH=$E/unclassified_meta/bin:$PATH python -m pytest -q -rs tests/test_native_paf.py
```

`tests/test_native_paf.py` runs both implementations on the same files and compares values, order, `repr` of the results and error type and message: overlapping and adjacent intervals, ties for the best target, zero block and query length, identities on a rounding boundary (0.125, 2.675, 1.005, ...), secondary alignments, every cs operation, the error paths, short lines, missing files, deferred inputs, Windows line ends and seeded random files (20,000 and 6,000 lines). Tests that need the binary skip when it is not built; the fallback and helper-failure tests use a stand-in script and always run.

## Timing

`tests/bench.py` writes a synthetic `minimap2 -c --cs` PAF with a fixed seed, checks that both implementations agree and prints the best of three wall-clock times, measured from the caller's side (starting the helper and building the Python objects included).

```bash
PYTHONPATH=src UNCLASSIFIED_META_NATIVE_DIR=<dir with um-paf> python native/um-paf/tests/bench.py WORKDIR 1000000
```

1,000,000 lines (124 MB, about 4.5 differences per alignment, 5 % secondary), Python 3.11.18, PAF on the local Linux file system (`/tmp`):

| Call | Python | With um-paf | Ratio | Helper process alone |
|---|---|---|---|---|
| `classify.parse_paf_cover` | 4.68 s | 1.51 s | 3.1x | 0.79 s |
| `strains.read_paf` | 28.02 s | 26.10 s | 1.1x | 1.44 s |

A run with the earlier `pos:kind:ref:alt` item format gave 5.33 s / 1.52 s (3.5x) for cover and 26.19 s / 27.68 s (0.9x) for segments; the parallel-list columns replaced it.

Caveats: one run on a shared 12-thread workstation (Xeon E5-1650 v4, WSL2) with a load average of 13-15 from other jobs, so the numbers are indicative only. `segments` is **not meaningfully faster** end to end: the helper reads the file and all cs strings in 1.4 s, but about 25 s go to building some 950,000 `Segment` and 4.3 million frozen-dataclass `Diff` objects in Python (and the garbage collector passes they trigger), which both paths pay. A real gain there needs `build_track` to stop requiring one Python object per difference, which would change the Python code beyond a like-for-like port. The PAFs of `strain-evidence` (viral contigs against a few references) are also far smaller than this benchmark.
