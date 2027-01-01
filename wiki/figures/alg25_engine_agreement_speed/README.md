# Python engine and Rust helpers: agreement and speed

**Caption.** (a) Wall-clock seconds of nine calls with the Python code (navy) and with the Rust helper (dark
red), on a log axis, grouped by helper. The two annotated ratios are the largest (`em.expected_counts` on one
large sample, 17×) and the smallest (`strains.read_paf`, 1.1×). (b) What "agree within the convergence
tolerance" means for `um-em`: on a toy set of six equivalence classes the certified gap between the
log-likelihood and its maximum falls with every EM iteration; both engines may stop only below
min(`gap_tol`, `dual_tol`) = 1e-4 nats. The table gives the largest count difference measured between the
engines, and the text explains why random draws differ.

## Steps

1. Panel a reads `input/timings.tsv`. Each row is one call timed with the helper off and on. All numbers are
   development measurements of 2026-12-08 on one shared workstation (Intel Xeon E5-1650 v4, 12 logical cores,
   WSL2, other jobs running), synthetic input, single runs (best of three for the two `um-paf` rows). They
   are copied from the "Timing(s)" sections of `native/um-em/README.md`, `native/um-fragments/README.md` and
   `native/um-paf/README.md` (the `source` column names the file).
2. `um-fragments` and `um-paf` are picked up automatically when built and return the same result as the Python
   code, so only time changes. `um-em` runs only with `--engine native` (default `--engine python`).
3. Panel b reads `input/toy_classes.tsv` (classes A 30, B 12, C 6, AB 24, BC 18, AC 10 reads). The script runs
   plain EM from the even split and, at every iteration, computes the tangent-plane bound
   `max_i grad_i - N` (`grad_i = sum over classes holding i of reads / class proportion`). This bound is an
   upper limit of the distance between the current log-likelihood and its maximum (`em._squarem`, `done`).
4. The dashed line is the stop tolerance `min(GAP_TOL, DUAL_TOL) = min(0.5, 1e-4)` nats
   (`input/agreement.tsv`). The dot is the first iteration under it (17 on the toy); the counts there are
   6.9e-5 reads from the maximum-likelihood counts. Two engines that both stop under the line have
   log-likelihoods within 1e-4 nats of each other, but not the same bytes.
5. The table shows the measured largest difference between the engines: 0.028 reads at the default tolerance
   and 1.4e-8 reads when both are run to a 1e-10 certificate (`native/um-em/README.md`, "Measured"), with the
   limits the tests assert (`COUNT_TOL = 0.25`, `TIGHT_TOL = 1e-5` in `tests/test_native_em.py`).
6. Random parts: the native engine uses `rand_pcg` `Pcg64`, one generator per unit of work seeded from
   (key = seed and sample index, domain, part, replicate index), so a seed gives other draws than numpy and
   the result does not depend on `--threads`. Bootstrap and realization tables are compared as distributions.

## Where in the code

- `src/unclassified_meta/em.py`: `_squarem` (stop test `done`), `_dual_gap`, `GAP_TOL`, `DUAL_TOL`,
  `expected_counts`, `imputations`, `engine`, `native_job`, `NATIVE_GENERATOR`, `NATIVE_SEED`
- `native/um-em/README.md` (agreement criteria, measured differences, timings), `native/um-em/src/`
- `native/um-fragments/README.md`, `native/um-fragments/tests/bench.py`
- `native/um-paf/README.md`, `native/um-paf/tests/bench.py`
- `tests/test_native_em.py`: `COUNT_TOL`, `TIGHT_TOL`

## Limits

- The timings are single runs on a loaded machine with synthetic input; no real-data run was timed, and
  `panel-quant` / `taxa-table` were not timed end to end.
- The toy uses plain EM and the tangent-plane bound only. The code accelerates with SQUAREM, adds the dual
  bound (`_dual_gap`) and a Newton polish, and solves laminar groups in closed form.
- The script did not run either engine; the toy numbers come from the numpy lines in the script.
- `um-fragments centrifuge-audit` (the `classify-audit` helper) and `um-fragments control-grid` (the
  `control-summary` helper) have no timing in `native/um-fragments/README.md`, so they have no bar.
- Left out: `em.imputations` timing (201.0 s -> 65.5 s, 1 thread), the 3-thread row, the
  `parse_centrifuge` row with thresholds, and the distribution criteria (means within 5 standard errors,
  variance ratio 0.6-1.67).
