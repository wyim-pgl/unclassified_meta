# EM assignment: reads that fit several targets are shared by estimated abundance

**Caption.** The EM behind `--ambiguous em` and `--assign em` (`em.expected_counts`). **a**, Six example
equivalence classes of one sample, the log-likelihood of the target proportions, and what is decided before
any iteration: independent groups, targets whose best share is exactly zero, and the closed form for laminar
groups. **b**, E-step and M-step with the expected reads, the log-likelihood and the certified bound of the
first EM steps, one step computed by hand, and the counts as they are written. **c**, The certified bound per
EM step for plain EM and for SQUAREM, with the stop level, and the acceleration rule.

## Steps

1. **Classes (a).** Input is `{candidate set: reads}`; here 108 reads in six classes over targets A-D.
2. **Groups (a).** Targets that share no read are fitted separately (`_class_components`).
3. **Dominated targets (a).** D occurs only together with A, and A is in more classes: moving D's share to A
   never lowers the likelihood, so D is set to exactly 0 before the fit (`dominated`).
4. **Laminar groups (a).** When any two classes of a group are nested or disjoint the maximum has a closed
   form (`_Tree.flow`): a child's share is the reads below it over the reads below its parent. The example has
   crossing classes ({A, B} and {B, C}) and needs EM.
5. **Start (b).** Every shared class is split evenly among its non-dominated candidates: 58, 36, 14, 0.
6. **E-step and M-step (b).** Expected reads x_i = theta_i * sum over the classes with i of n_j / (share of
   the class); new proportions theta_i = x_i / N. The table lists steps 0-4 and the last plain EM step.
7. **Stop rule (b, c).** The bound max_i(x_i / theta_i) - N limits how far the log-likelihood is below its
   maximum. The fit stops when the bound, or the tighter dual bound of `_dual_gap`, is at most
   min(`gap_tol` 0.5, `dual_tol` 1e-4). `max_iter` is 200000; a fit that does not get there has
   `converged = False` and `panel-quant` stops with an error.
8. **SQUAREM (c).** From two EM steps the code extrapolates, takes one more EM step and keeps the result only
   if the log-likelihood is not below that of the second EM step; otherwise the step length moves toward the
   plain EM step. The example needs 22 plain EM steps or 4 SQUAREM iterations (12 EM steps).
9. **Rounding (b).** `round_preserving` writes 6 decimals and rounds the largest remainders up so that the
   written counts still add up to the reads.

## Where in the code

- `src/unclassified_meta/em.py`: `expected_counts`, `_class_components`, `_fit_component`, `dominated`
- `src/unclassified_meta/em.py`: `_Classes.estep`, `_Classes.loglik`, `_grad`, `_gap`, `_dual_gap`, `_squarem`
- `src/unclassified_meta/em.py`: `_Tree` (laminar closed form), `round_preserving`, `GAP_TOL`, `DUAL_TOL`
- `native/um-em` (`--engine native`): the same kernel in Rust; `native/um-em/README.md`

## Limits

- The script implements plain EM, SQUAREM (scheme S3 with backtracking) and both bounds on the toy classes. It
  leaves out `_newton_polish`, which the package tries only every 128th iteration of small slow groups.
- The x axis of the plot counts EM steps computed; one SQUAREM iteration costs two EM steps plus one per
  extrapolation tried. The package reports SQUAREM iterations (4 here).
- The plot shows the tangent-plane bound for both methods; the package may stop slightly earlier on the dual
  bound. On the toy classes the script's SQUAREM result was compared once with `em.expected_counts`: the same
  counts and the same 4 iterations.
- No genome-length scaling is drawn because the code has none: the EM works on read counts.

Run: `~/miniconda3/bin/python alg09_em_assignment.py`
