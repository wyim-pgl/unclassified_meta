# um-em: the read-assignment EM in Rust (`--engine native`)

`um-em` is a second engine for the EM of `src/unclassified_meta/em.py`: expected counts (`em.expected_counts`),
posterior realizations (`em.imputations`) and the read bootstrap around them. It is selected explicitly with
`--engine native`; the default stays `--engine python`, which never starts a helper.

The two engines share the model, the start, the SQUAREM scheme, the stop test, the tolerances, the prior and
the rounding. They do **not** give the same bytes: the order of floating-point sums differs, and the native
engine has its own random stream. Every output records which engine made it.

## What is ported

| Python (`em.py`) | Rust | notes |
|---|---|---|
| `_class_components` | `kernel::groups` | independent groups, order of first appearance |
| `_Tree`, `_Tree.flow` (closed form for laminar groups) | `kernel::Tree` | |
| `dominated` | `kernel::dominated` | |
| `_Classes.sums / estep / loglik`, `_grad` | `kernel::Flat` | |
| `_dual_gap` (certificate added for slow fits) | `Flat::dual_gap` | same three trial levels |
| `_newton_polish` (commit `b0b6249`) | `Flat::newton_polish` | `numpy.linalg.lstsq` replaced by a Jacobi eigen-solution of the symmetric system with the same cut (eps x n x largest) |
| `_squarem`, `_fit_component`, `expected_counts` | `Flat::squarem`, `kernel::fit_group`, `kernel::fit` | same `Fit` fields: counts, iterations, converged |
| `imputations`, `_Tree.flow(draw=True)`, `_laminar_part`, `_TreeDraw`, `_sir_starts`, `_chains`, `_draw_assignments` | `draw.rs` | one chain per realization and group instead of all chains as arrays: the same distributions |
| `uncertainty.resample_classes` and the replicate loop of `uncertainty._sample_task` / `taxa_uncertainty._sample_task` | `um-em resample` (`main.rs`) | one call per sample does the fit, all bootstrap refits and all realizations |

Left in Python on purpose (one implementation, under 1 % of the time): `em.round_preserving`, the projection
of taxon tokens (`taxa._outcome_of_token`), decoy filtering, the panel collapse, the ledger policy
(`panel._ledger_policy`), every table, ledger and manifest. Constants are not copied into Rust: `GAP_TOL`,
`DUAL_TOL`, `PRIOR`, `SWEEPS`, `EXPAND`, `SIR_CANDIDATES` and `max_iter` travel with every job.

Subcommands (`um-em --version` prints `um-em <version>`; the job format is described in `src/job.rs`):

```
um-em fit      [--threads N] [--input FILE]    expected reads
um-em impute   [--threads N] [--input FILE]    posterior realizations
um-em resample [--threads N] [--input FILE]    fit + read bootstrap refits + realizations
```

Input is whole numbers (reads, target numbers) plus the tolerances written with Python's `repr`; floats in the
output use Rust's shortest round-trip formatting, which Python's `float()` reads back to the same double. A
helper that exits non-zero makes the Python side raise `RuntimeError` with its message.

## Where the pipeline runs this EM (all go through the one dispatch in `em.py`)

| call site | function | what `--engine native` changes |
|---|---|---|
| `panel-quant --ambiguous em` | `panel.py` `quantify` -> `em.expected_counts` | `counts.tsv`, EM columns of `ledger.tsv` |
| `panel-quant --imputations` | `panel.py` `quantify` -> `em.imputations` | `imputations/counts_NNN.tsv`, `ledger_NNN.tsv` |
| `taxa-table --per-read --assign em` | `taxa.py` `build_table_from_per_read` -> `em.expected_counts` | `counts.tsv`, EM columns of `ledger.tsv` |
| `taxa-table --imputations` | `taxa.py` -> `em.imputations` | imputation tables |
| `em-uncertainty` | `uncertainty.py` `_sample_task` | point, bootstrap and realization tables (`um-em resample`) |
| `taxa-uncertainty` | `taxa_uncertainty.py` `_sample_task` / `_panel_fit_and_real` | the same (`um-em resample`, both sides) |
| `full-pipeline` | runs the commands above in process | forwards the engine to them |

Not EM call sites: `taxa-table --merge-panel` adds finished tables (it records `taxa_engine` / `panel_engine`
of its inputs); `da --imputations` reads the imputation tables and pools with `em.rubin`, which is plain
arithmetic and stays in Python; `robustness.py` reads sealed folders.

`em.expected_counts` and `em.imputations` ask `em.engine()` first. The engine is set by `--engine`
(`em.use_engine` in `cli.main`), kept in `UNCLASSIFIED_META_EM_ENGINE` so worker processes follow it, and
restored when the command ends. `--engine native` without a built helper fails before any work
("needs the um-em helper ..."); there is no fall back. Defaults are unchanged: `--assign lca`,
`--ambiguous ledger`, `--engine python`.

Manifest / provenance fields (sealed last, as before): `"engine": "python"` or `"engine": "native"` plus
`"engine_native": {helper, generator, seed_derivation, sampling, tolerance}`; `em-uncertainty` also replaces
its `rng` text. A step that ran no EM (LCA, ledger policy) records no engine.

## Random stream of the native engine

- Generator: `rand_pcg` 0.3.1 `Pcg64` (PCG XSL RR 128/64), `rand` 0.8.5, `rand_distr` 0.4.3, pinned exactly.
  It is **not** numpy's stream (numpy seeds through SeedSequence and uses other sampling algorithms); matching
  numpy was not attempted.
- One generator per unit of work, seeded from the words (key..., number of key words, domain, part, index)
  through a SplitMix64 mixing chain (`rng::seed_words`): domain 1 = bootstrap replicate `index` of resampling
  universe `part`; domain 2 = realization `index` of class block `part`. Results therefore do not depend on
  `--threads`.
- Key: `(seed, sample_index)` for `em-uncertainty` / `taxa-uncertainty`; for `em.imputations` two 64-bit words
  drawn from the numpy generator the caller passes (so seed, side and sample index select the stream as before).
- Sampling: bootstrap = one multinomial(reads, class reads / reads) per replicate by conditional binomials in
  class order (classes sorted by candidate tuple, other reads last); Dirichlet = gamma variates
  (Marsaglia-Tsang) normalised; multinomial = conditional binomials (`rand_distr::Binomial`: inversion / BTPE);
  classes of up to `EXPAND` (16) reads = one uniform per read against the cumulative weights; SIR start = 256
  Dirichlet-tree candidates, one picked by a uniform against the cumulative weights.

## Agreement with the Python engine

Criteria (asserted in `tests/test_native_em.py`):

- Both engines stop only when the log-likelihood is certified within `min(GAP_TOL, DUAL_TOL)` = 1e-4 nats of
  its maximum, so their log-likelihoods differ by at most 1e-4.
- Expected counts: within 0.25 reads at the default tolerance, within 1e-5 reads when both engines are run to
  a 1e-10 certificate. Exact zeros (dominated targets) are exact zeros in both. Where the likelihood is flat
  (targets the data do not separate) only the likelihood and the identified margins are compared.
- Totals: the counts add up to the reads (relative 1e-12); ledgers close as in the Python tests; every
  realization keeps every read in whole reads.
- Not produced by the EM (`unique_counts.tsv`, equivalence classes, `features.tsv`, aggregation tables, the
  unique / shared / even-split / any-candidate columns): byte-identical.
- Random parts: the same bytes for a seed at any thread count; replicate means within 5 standard errors and
  variances within a factor 0.6-1.67 of the Python engine's, with fixed seeds; exact posterior / binomial
  moments where they exist.

Measured:

| case | result |
|---|---|
| 12 crossing groups of the profile input, default tolerance | 10 groups: same iteration count, max difference 2.8e-11 reads; 2 slow groups (65 and 88 / 78 iterations): 0.0025 and 0.028 reads, log-likelihood +6.3e-6 and +9.1e-7 nats (native - Python) |
| the same, both engines at 1e-10 | max 1.4e-8 reads, log-likelihood within 3.4e-11 |
| large sample (64,489 classes, 39,440 ambiguous, 28,001 targets, 6,677,321 reads) | 98 iterations in both; max 0.027 reads; 123 of 28,001 targets differ by more than 1e-6; log-likelihood -2.0e-5 nats; total -1.9e-8 reads |
| bootstrap, 400 replicates, 5 targets (`tests/test_uncertainty.py` classes) | mean differences up to 2.1 standard errors; variance ratio 0.93-1.05 |
| realizations, 400 | mean differences up to 0.55 standard errors; variance ratio 1.07-1.10; unique-only target exactly 50 in both |

The files of the two engines differ in the last written decimals wherever a slow group is involved, and in
every bootstrap and realization table. That is expected and is why the engine is recorded.

## Timings (WSL2 development machine, 2026-12-08; other jobs were running on it)

`em-uncertainty`, whole command, profile input (6 samples, 400 features, 100 bootstraps, 20 realizations):

| threads | python | native |
|---|---|---|
| 1 | 92.1 s | 10.2 s |
| 3 | 33.9 s | 6.1 s |
| 6 | 21.8 s | 5.2 s |

About 5 s of every run are the figures and the 128 tables, which both engines write the same way. One sample
task alone: 14.2 s python, 1.3 s native.

One large sample (sizes above), the two calls `panel-quant --ambiguous em` and `taxa-table --assign em` make:

| | python | native, 1 thread | native, 6 threads |
|---|---|---|---|
| `em.expected_counts` | 11.1 s | 0.66 s | 0.42 s |
| `em.imputations`, M = 10 | 201.0 s | 65.5 s | 15.0 s |

The fit time of the native engine is mostly writing the job and reading the result in Python. Both commands
spend most of their run reading alignments or classifier output, which the engine does not touch
(`docs/BENCHMARK_em.md`); those end-to-end runs were not timed here.

## Profile of the Python engine (why these parts)

Synthetic sealed `panel-quant` folder: 6 samples, 400 features (about 10 % with no reads), 761-771 classes and
100,000-149,000 fragments per sample; per sample 12 groups of 12 features with crossing classes, about 128
laminar pairs, unique-only features, a decoy and an unmapped class. `em-uncertainty` with defaults, 1 thread,
cProfile, 123.6 s under the profiler (60.5 s without, on an idle machine):

| part | cumulative s | share |
|---|---|---|
| `uncertainty._sample_task` (6 samples) | 118.0 | 95.5 % |
| - `em.expected_counts` (606 fits) | 93.9 | 76.0 % |
| -- `em._squarem` (7,272 crossing groups) | 72.6 | 58.7 % |
| --- stop test `done` -> `_grad`, `_dual_gap` | 43.4 | 35.1 % |
| --- `_Classes.loglik` | 10.2 | 8.3 % |
| --- `_Classes.estep` | 8.1 | 6.6 % |
| -- `_Tree.flow` (laminar groups) | 8.1 | 6.6 % |
| - `em.imputations` | 23.2 | 18.7 % |
| figures (matplotlib) | 3.2 | 2.6 % |
| table writing (128 files) | 1.3 | 1.1 % |

Per sample task, 99 % is inside `em.py` (`expected_counts` 70-76 %, `imputations` 25-29 %); the resampling
draw, rounding, projection and collapse are about 1 %. The cost is per-call numpy overhead on small arrays,
not arithmetic, which is why a plain loop in Rust is about ten times faster.

Bit identity with numpy was examined first and is not attainable for this code: `np.dot` (OpenBLAS `ddot`,
kernel chosen per CPU) differed from a left-to-right sum in 7,932 of 20,000 random vectors, and the
log-likelihood it computes decides the SQUAREM backtracking; the Gibbs chains draw from numpy's `Generator`
at every step. Hence an explicit engine with agreement criteria instead of a silent replacement.

## Build and check

```bash
export PATH="$CARGO_HOME/bin:$PATH"
cargo build --release --locked -p um-em --manifest-path native/Cargo.toml
cargo test -p um-em --manifest-path native/Cargo.toml
native/um-em/check-fixture.sh /tmp/um-em-build        # unit tests, build, then tests/test_native_em.py
```

The helper is found through `unclassified_meta.native.find("um-em")`: `UNCLASSIFIED_META_NATIVE_DIR`,
`native/target/release`, then `PATH`. `UNCLASSIFIED_META_EM_THREADS` (set from `--threads` by the CLI) is the
number of threads of one `fit` / `impute` call; it does not change any number.

Rust unit tests (25): closed forms for single, shared and nested classes; the certified maximum against a long
plain EM; dominated targets; exchangeable targets; independence of groups; the dual bound as a certificate;
the least-squares solver; a billion-read slow fit; stream reproducibility and the documented seed chain;
multinomial, gamma and binomial moments; beta-binomial posterior of a shared class; read-by-read against
multinomial assignment; the laminar part; job order of the worker pool.

## Not done

- `da --imputations` is tested with ANCOM-BC2 replaced by a stub (as `tests/test_em_da.py` does); no R run
  with native imputation tables was made.
- `panel-quant` and `taxa-table` were not timed end to end on real-size inputs, and no real-data
  comparison was run.
- `README.md` at the repository root does not mention `--engine` yet.
