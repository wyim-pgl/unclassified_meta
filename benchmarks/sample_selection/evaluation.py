"""Fixed CPU-hour budget comparisons for shallow-feature sample prioritization."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import json
import math

import numpy as np

from .model import parse_candidate_ids, parse_cpu_hours, parse_nonneg_int, predict_rate


# Like QC's MIN_CONFIRMED_FOR_REVIEW_ADOPTION: a point estimate over fewer independent units is not evidence to adopt.
MIN_UNITS_FOR_ADOPTION = 5
POLICIES = ("random", "unclassified_reads_desc", "predicted_rate_desc", "oracle_upper_bound")

BUDGET_COLUMNS = (
    "split",
    "domain",
    "outcome_metric",
    "budget_cpu_hours",
    "policy",
    "policy_role",
    "cost_knowledge",
    "actual_cpu_hours_used",
    "samples_selected",
    "true_additional_taxa_recovered",
    "true_additional_taxa_recovered_sd",
    "supported_novel_candidates_recovered",
    "supported_novel_candidates_recovered_sd",
    "distinct_candidates_recovered",
    "distinct_candidates_recovered_sd",
    "missed_candidates_vs_full",
    "missed_candidates_vs_full_sd",
)

DOMAIN_COLUMNS = (
    "split",
    "domain",
    "n_samples",
    "n_units",
    "total_cpu_hours",
    "outcome_metric",
    "n_constrained_budgets",
    "mean_predicted_recovery",
    "mean_heuristic_recovery",
    "mean_random_recovery",
    "mean_oracle_recovery",
    "mean_gain_vs_heuristic",
    "mean_gain_vs_random",
    "budgets_beating_heuristic",
    "budgets_losing_to_heuristic",
    "mean_missed_candidates_predicted",
    "mean_missed_candidates_heuristic",
    "outperforms_heuristic",
    "outperforms_random",
    "recommendation",
)

DECISION_COLUMNS = (
    "scope",
    "n_domains",
    "n_labeled_domains",
    "n_unlabeled_domains",
    "domains_outperforming_heuristic",
    "domains_outperforming_random",
    "mean_gain_vs_heuristic",
    "mean_gain_vs_random",
    "recommendation",
    "reason",
    "rule",
)

ADOPTION_RULE = (
    "adopt_for_prioritization iff >=1 ground-truth labeled held-out domain is evaluated "
    "and predicted_rate_desc exceeds both unclassified_reads_desc and random in mean recovery "
    "across constrained CPU-hour budgets in every evaluated domain"
)


def _fmt(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    v = float(value)
    if v.is_integer():
        return f"{v:.1f}"
    return f"{v:.6f}".rstrip("0").rstrip(".")


def _mean_sd(values: list[float]) -> tuple[float, float]:
    arr = np.asarray(values, dtype=float)
    mean = float(arr.mean())
    sd = float(arr.std(ddof=1)) if len(arr) >= 2 else 0.0
    return mean, sd


def _select_prospective_prefix(order, costs, budget: float) -> tuple[float, list[int]]:
    """Run ranked samples sequentially under a hard CPU-hour cap without ex-post cost lookahead."""
    tol = 1e-12 * max(1.0, budget)
    selected: list[int] = []
    used = 0.0
    for idx in order:
        if used >= budget - tol:
            break
        next_used = math.fsum((*(costs[i] for i in selected), costs[idx]))
        if next_used <= budget + tol:
            selected.append(idx)
            used = next_used
        else:
            # Without ex-post runtime knowledge, launching the next queued sample consumes the
            # remaining budget cap before completing and halts the queue without cherry-picking.
            used = float(budget)
            break
    return used, selected


def _knapsack_branch_and_bound(
    ordered_items: list[int],
    exact_costs: list[Fraction],
    values: list[int],
    exact_cap: Fraction,
) -> list[int]:
    m = len(ordered_items)
    best_val = 0
    best_sel: tuple[int, ...] = ()
    chosen: list[int] = []

    def fractional_upper_bound(pos: int, cur_cost: Fraction, cur_val: int) -> int:
        rem = exact_cap - cur_cost
        bound = Fraction(cur_val)
        for k in range(pos, m):
            item = ordered_items[k]
            c = exact_costs[item]
            v = values[item]
            if c <= rem:
                rem -= c
                bound += v
            else:
                if rem > 0:
                    bound += Fraction(v) * (rem / c)
                break
        return int(bound)

    def dfs(pos: int, cur_cost: Fraction, cur_val: int) -> None:
        nonlocal best_val, best_sel
        if cur_val > best_val:
            best_val = cur_val
            best_sel = tuple(sorted(chosen))
        if pos == m:
            return
        if fractional_upper_bound(pos, cur_cost, cur_val) <= best_val:
            return
        item = ordered_items[pos]
        next_cost = cur_cost + exact_costs[item]
        if next_cost <= exact_cap:
            chosen.append(item)
            dfs(pos + 1, next_cost, cur_val + values[item])
            chosen.pop()
        dfs(pos + 1, cur_cost, cur_val)

    dfs(0, Fraction(0), 0)
    return list(best_sel)


def _solve_exact_knapsack(costs: list[float], values: list[int], budget: float) -> tuple[float, list[int]]:
    """Solve exact discrete 0/1 knapsack under sum(costs[i]) <= budget + tol."""
    tol = 1e-12 * max(1.0, budget)
    n = len(costs)
    full_cost = math.fsum(costs)
    if full_cost <= budget + tol:
        return full_cost, list(range(n))

    exact_costs = [Fraction(c) for c in costs]
    exact_cap = Fraction(budget) + Fraction(tol)

    pos_items = [i for i in range(n) if exact_costs[i] <= exact_cap and values[i] > 0]
    if not pos_items:
        return 0.0, []

    ordered_items = sorted(pos_items, key=lambda i: (-Fraction(values[i]) / exact_costs[i], i))
    total_possible_val = sum(values[i] for i in ordered_items)
    if total_possible_val > 50_000:
        sel = _knapsack_branch_and_bound(ordered_items, exact_costs, values, exact_cap)
        return math.fsum(costs[j] for j in sel), sel

    frontier: list[tuple[Fraction, int, tuple[int, ...]]] = [(Fraction(0), 0, ())]
    for idx in ordered_items:
        c_i = exact_costs[idx]
        v_i = values[idx]
        added = []
        for cost_s, val_s, sub in frontier:
            new_cost = cost_s + c_i
            if new_cost <= exact_cap:
                added.append((new_cost, val_s + v_i, (*sub, idx)))
        if not added:
            continue
        merged = sorted((*frontier, *added), key=lambda st: (st[0], -st[1], tuple(-j for j in sorted(st[2]))))
        pruned: list[tuple[Fraction, int, tuple[int, ...]]] = []
        best_val = -1
        for st in merged:
            if st[1] > best_val:
                pruned.append(st)
                best_val = st[1]
        frontier = pruned

    best = max(frontier, key=lambda st: (st[1], -st[0], tuple(-j for j in sorted(st[2]))))
    sel = sorted(best[2])
    return math.fsum(costs[j] for j in sel), sel


def _evaluate_cohort(split: str, domain: str, cohort: list[dict], model: dict, *, budgets, budget_fractions, seeds: int, seed: int):
    cohort = sorted(cohort, key=lambda r: r["sample_id"])
    n = len(cohort)
    costs = [parse_cpu_hours(r["additional_cpu_hours"]) for r in cohort]
    total_cpu = math.fsum(costs)
    if budgets is not None:
        raw_b = [float(b) for b in budgets]
        if len(set(raw_b)) != len(raw_b):
            raise ValueError("budgets must not contain duplicate values")
        cohort_budgets = sorted(raw_b)
    else:
        raw_f = [float(f) for f in budget_fractions]
        if len(set(raw_f)) != len(raw_f):
            raise ValueError("budget_fractions must not contain duplicate values")
        cohort_budgets = [total_cpu if f == 1.0 else f * total_cpu for f in sorted(raw_f)]

    true_taxa = [parse_nonneg_int(r["true_additional_taxa"], "true_additional_taxa", allow_missing=True) for r in cohort]
    labeled = all(t is not None for t in true_taxa)
    outcome_metric = "true_additional_taxa" if labeled else "supported_novel_candidates"
    supported = [parse_nonneg_int(r["supported_novel_candidates"], "supported_novel_candidates") for r in cohort]
    oracle_values = [int(t) for t in true_taxa] if labeled else [int(s) for s in supported]

    cands_tracked = False
    parsed_cands = None
    full_cands: frozenset[str] = frozenset()
    if "candidate_ids" in cohort[0]:
        raw_parsed = [parse_candidate_ids(r["candidate_ids"]) for r in cohort]
        if all(c is not None for c in raw_parsed):
            cands_tracked = True
            parsed_cands = raw_parsed
            full_cands = frozenset().union(*parsed_cands)

    unclassified_reads = [float(r["shallow_read_depth"]) * float(r["unclassified_fraction"]) for r in cohort]
    pred_rates = predict_rate(cohort, model)

    heur_order = sorted(range(n), key=lambda i: (-unclassified_reads[i], cohort[i]["sample_id"]))
    pred_order = sorted(range(n), key=lambda i: (-float(pred_rates[i]), cohort[i]["sample_id"]))

    stream_key = [split, domain] if labeled else [split, domain, "supported_novel_candidates"]
    stream = hashlib.sha256(json.dumps(stream_key).encode()).digest()
    rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=tuple(stream)))
    random_orders = [rng.permutation(n).tolist() for _ in range(seeds)]

    def score_selection(selected: list[int]):
        true_sum = float(sum(true_taxa[i] for i in selected)) if labeled else None
        supp_sum = float(sum(supported[i] for i in selected))
        if cands_tracked:
            sel_cands = frozenset().union(*(parsed_cands[i] for i in selected)) if selected else frozenset()
            distinct = float(len(sel_cands))
            missed = float(len(full_cands) - len(sel_cands))
        else:
            distinct = None
            missed = None
        return true_sum, supp_sum, distinct, missed

    budget_rows = []
    by_budget_policy = {}

    for b in cohort_budgets:
        for policy in POLICIES:
            is_oracle = policy == "oracle_upper_bound"
            role = "oracle_reference_only" if is_oracle else "operational"
            cost_knowledge = "ex_post_oracle" if is_oracle else "prospective"
            if policy == "random":
                used_vals, sel_vals, true_vals, supp_vals, dist_vals, miss_vals = [], [], [], [], [], []
                for order in random_orders:
                    used, sel = _select_prospective_prefix(order, costs, b)
                    t_sum, s_sum, d_cnt, m_cnt = score_selection(sel)
                    used_vals.append(used)
                    sel_vals.append(float(len(sel)))
                    if labeled:
                        true_vals.append(t_sum)
                    supp_vals.append(s_sum)
                    if cands_tracked:
                        dist_vals.append(d_cnt)
                        miss_vals.append(m_cnt)
                used_mean, _ = _mean_sd(used_vals)
                sel_mean, _ = _mean_sd(sel_vals)
                true_mean, true_sd = _mean_sd(true_vals) if labeled else (None, None)
                supp_mean, supp_sd = _mean_sd(supp_vals)
                dist_mean, dist_sd = _mean_sd(dist_vals) if cands_tracked else (None, None)
                miss_mean, miss_sd = _mean_sd(miss_vals) if cands_tracked else (None, None)
            elif is_oracle:
                used_mean, sel = _solve_exact_knapsack(costs, oracle_values, b)
                sel_mean = float(len(sel))
                true_mean, supp_mean, dist_mean, miss_mean = score_selection(sel)
                true_sd = 0.0 if labeled else None
                supp_sd = 0.0
                dist_sd = 0.0 if cands_tracked else None
                miss_sd = 0.0 if cands_tracked else None
            else:
                order = heur_order if policy == "unclassified_reads_desc" else pred_order
                used_mean, sel = _select_prospective_prefix(order, costs, b)
                sel_mean = float(len(sel))
                true_mean, supp_mean, dist_mean, miss_mean = score_selection(sel)
                true_sd = 0.0 if labeled else None
                supp_sd = 0.0
                dist_sd = 0.0 if cands_tracked else None
                miss_sd = 0.0 if cands_tracked else None

            primary_val = true_mean if labeled else supp_mean
            by_budget_policy[(b, policy)] = dict(primary=primary_val, missed=miss_mean)
            budget_rows.append(
                dict(
                    split=split,
                    domain=domain,
                    outcome_metric=outcome_metric,
                    budget_cpu_hours=_fmt(b),
                    policy=policy,
                    policy_role=role,
                    cost_knowledge=cost_knowledge,
                    actual_cpu_hours_used=_fmt(used_mean),
                    samples_selected=_fmt(sel_mean),
                    true_additional_taxa_recovered=_fmt(true_mean),
                    true_additional_taxa_recovered_sd=_fmt(true_sd),
                    supported_novel_candidates_recovered=_fmt(supp_mean),
                    supported_novel_candidates_recovered_sd=_fmt(supp_sd),
                    distinct_candidates_recovered=_fmt(dist_mean),
                    distinct_candidates_recovered_sd=_fmt(dist_sd),
                    missed_candidates_vs_full=_fmt(miss_mean),
                    missed_candidates_vs_full_sd=_fmt(miss_sd),
                )
            )

    constrained = [b for b in cohort_budgets if b < total_cpu - 1e-12 * max(1.0, total_cpu)]
    eval_budgets = constrained if constrained else cohort_budgets

    mean_pred = float(np.mean([by_budget_policy[(b, "predicted_rate_desc")]["primary"] for b in eval_budgets]))
    mean_heur = float(np.mean([by_budget_policy[(b, "unclassified_reads_desc")]["primary"] for b in eval_budgets]))
    mean_rand = float(np.mean([by_budget_policy[(b, "random")]["primary"] for b in eval_budgets]))
    mean_orac = float(np.mean([by_budget_policy[(b, "oracle_upper_bound")]["primary"] for b in eval_budgets]))
    gain_heur = mean_pred - mean_heur
    gain_rand = mean_pred - mean_rand

    beats_heur = sum(
        by_budget_policy[(b, "predicted_rate_desc")]["primary"]
        > by_budget_policy[(b, "unclassified_reads_desc")]["primary"] + 1e-12
        for b in constrained
    )
    loses_heur = sum(
        by_budget_policy[(b, "predicted_rate_desc")]["primary"]
        < by_budget_policy[(b, "unclassified_reads_desc")]["primary"] - 1e-12
        for b in constrained
    )

    if cands_tracked:
        miss_pred = float(np.mean([by_budget_policy[(b, "predicted_rate_desc")]["missed"] for b in eval_budgets]))
        miss_heur = float(np.mean([by_budget_policy[(b, "unclassified_reads_desc")]["missed"] for b in eval_budgets]))
    else:
        miss_pred = None
        miss_heur = None

    out_heur = bool(constrained) and gain_heur > 1e-12
    out_rand = bool(constrained) and gain_rand > 1e-12
    n_units = len({r["unit_id"] for r in cohort})
    enough_units = n_units >= MIN_UNITS_FOR_ADOPTION
    rec = "adopt_for_prioritization" if (out_heur and out_rand and enough_units) else "insufficient_gain_keep_heuristic"

    domain_row = dict(
        split=split,
        domain=domain,
        n_samples=str(n),
        n_units=str(n_units),
        total_cpu_hours=_fmt(total_cpu),
        outcome_metric="true_additional_taxa" if labeled else "supported_novel_candidates",
        n_constrained_budgets=str(len(constrained)),
        mean_predicted_recovery=_fmt(mean_pred),
        mean_heuristic_recovery=_fmt(mean_heur),
        mean_random_recovery=_fmt(mean_rand),
        mean_oracle_recovery=_fmt(mean_orac),
        mean_gain_vs_heuristic=_fmt(gain_heur),
        mean_gain_vs_random=_fmt(gain_rand),
        budgets_beating_heuristic=str(beats_heur),
        budgets_losing_to_heuristic=str(loses_heur),
        mean_missed_candidates_predicted=_fmt(miss_pred),
        mean_missed_candidates_heuristic=_fmt(miss_heur),
        outperforms_heuristic="true" if out_heur else "false",
        outperforms_random="true" if out_rand else "false",
        recommendation=rec,
    )
    meta = dict(
        split=split,
        labeled=labeled,
        out_heur=out_heur,
        out_rand=out_rand,
        gain_heur=gain_heur,
        gain_rand=gain_rand,
        enough_units=enough_units,
    )
    return budget_rows, domain_row, meta


def _summarize_decision(scope: str, metas: list[dict]) -> dict:
    n_dom = len(metas)
    n_lab = sum(m["labeled"] for m in metas)
    n_unlab = n_dom - n_lab
    n_heur = sum(m["out_heur"] for m in metas)
    n_rand = sum(m["out_rand"] for m in metas)
    mean_gain_h = float(np.mean([m["gain_heur"] for m in metas]))
    mean_gain_r = float(np.mean([m["gain_rand"] for m in metas]))

    if n_lab == 0:
        rec = "insufficient_gain_keep_heuristic"
        reason = "no_labeled_heldout_domain"
    elif not all(m["enough_units"] for m in metas if m["labeled"]):
        rec = "insufficient_gain_keep_heuristic"
        reason = f"fewer_than_{MIN_UNITS_FOR_ADOPTION}_units_in_a_labeled_domain"
    elif n_heur < n_dom:
        rec = "insufficient_gain_keep_heuristic"
        reason = "does_not_beat_unclassified_reads_heuristic_in_all_domains"
    elif n_rand < n_dom:
        rec = "insufficient_gain_keep_heuristic"
        reason = "does_not_beat_random_in_all_domains"
    else:
        rec = "adopt_for_prioritization"
        reason = "beats_heuristic_and_random_across_domains"

    return dict(
        scope=scope,
        n_domains=str(n_dom),
        n_labeled_domains=str(n_lab),
        n_unlabeled_domains=str(n_unlab),
        domains_outperforming_heuristic=str(n_heur),
        domains_outperforming_random=str(n_rand),
        mean_gain_vs_heuristic=_fmt(mean_gain_h),
        mean_gain_vs_random=_fmt(mean_gain_r),
        recommendation=rec,
        reason=reason,
        rule=ADOPTION_RULE,
    )


def evaluate(rows, model, *, budgets=None, budget_fractions=None, seeds=100, seed=104729):
    if seeds < 1:
        raise ValueError("--seeds must be at least 1")
    heldout_by_dataset = defaultdict(list)
    for row in rows:
        if row["split"] in {"test", "external"}:
            heldout_by_dataset[(row["split"], row["domain"], row["dataset"])].append(row)
    if not heldout_by_dataset:
        raise ValueError("evaluate requires test or external rows")

    cohorts = defaultdict(list)
    for (split, domain, dataset), ds_rows in sorted(heldout_by_dataset.items()):
        parsed_truth = [
            parse_nonneg_int(r["true_additional_taxa"], "true_additional_taxa", allow_missing=True)
            for r in ds_rows
        ]
        has_labeled = any(t is not None for t in parsed_truth)
        has_missing = any(t is None for t in parsed_truth)
        if has_labeled and has_missing:
            raise ValueError(
                f"dataset {dataset!r} in ({split}, {domain}) mixes labeled and NA true_additional_taxa"
            )
        cohorts[(split, domain, has_labeled)].extend(ds_rows)

    budget_rows = []
    domain_rows = []
    metas = []
    for split, domain, is_labeled in sorted(cohorts, key=lambda k: (k[0], k[1], not k[2])):
        b_rows, d_row, meta = _evaluate_cohort(
            split,
            domain,
            cohorts[(split, domain, is_labeled)],
            model,
            budgets=budgets,
            budget_fractions=budget_fractions,
            seeds=seeds,
            seed=seed,
        )
        budget_rows.extend(b_rows)
        domain_rows.append(d_row)
        metas.append(meta)

    overall = _summarize_decision("overall", metas)
    decision_rows = [overall]
    splits_present = sorted({m["split"] for m in metas})
    for sp in splits_present:
        decision_rows.append(_summarize_decision(f"split:{sp}", [m for m in metas if m["split"] == sp]))

    return budget_rows, domain_rows, decision_rows, overall["recommendation"]
