"""Non-circular evaluation of multivariate QC anomaly ranking against existing threshold rules."""
from __future__ import annotations

from collections import defaultdict
import math

import numpy as np

from .model import EVAL_SPLITS, MISSING, score_rows


MIN_CONFIRMED_FOR_REVIEW_ADOPTION = 5

BUDGET_COLUMNS = (
    "split",
    "domain",
    "assay",
    "review_budget_k",
    "method",
    "matched_rule_budget",
    "rule_total_alerts",
    "rule_total_confirmed_found",
    "confirmed_anomalies_found",
    "additional_found_vs_rule",
    "false_alarms_on_normal",
    "missed_confirmed_anomalies",
    "pending_review_in_top_k",
)

STRATUM_COLUMNS = (
    "split",
    "domain",
    "assay",
    "batch_id",
    "n_total",
    "n_unscorable_samples",
    "n_confirmed_anomaly",
    "n_confirmed_anomaly_samples",
    "n_confirmed_anomaly_units",
    "n_normal",
    "n_normal_units",
    "n_pending_review",
    "roc_auc",
    "average_precision",
    "rule_alerts",
    "rule_confirmed_found",
    "rule_false_alarms",
    "mv_found_at_matched_fp",
    "additional_found_at_matched_fp",
    "recommendation",
)


class RankedCalls:
    """Tie-aware score block ranker for matched false-alarm comparisons."""

    def __init__(self, scores: np.ndarray, truth: np.ndarray):
        self.order = np.argsort(-scores, kind="stable")
        ordered = scores[self.order]
        self.starts = np.r_[0, 1 + np.flatnonzero(ordered[1:] != ordered[:-1])]
        self.truth = truth[self.order]

    def matched_tp(self, fp_budget: float) -> float:
        tp = np.add.reduceat(self.truth.astype(float), self.starts)
        fp = np.add.reduceat((1 - self.truth).astype(float), self.starts)
        cumulative_fp = fp.cumsum()
        boundary = int(np.searchsorted(cumulative_fp, fp_budget, side="right"))
        total = float(tp[:boundary].sum())
        if boundary < len(tp) and fp[boundary] > 0:
            remaining = fp_budget - (float(cumulative_fp[boundary - 1]) if boundary else 0.0)
            if remaining > 0:
                total += float(tp[boundary]) * (remaining / float(fp[boundary]))
        return total


def roc_auc_score(scores: np.ndarray, truth: np.ndarray) -> float:
    """Tie-aware Mann-Whitney ROC AUC on confirmed binary labels."""
    order = np.argsort(scores, kind="stable")
    sorted_scores = scores[order]
    sorted_truth = truth[order]
    n = len(scores)
    starts = np.r_[0, 1 + np.flatnonzero(sorted_scores[1:] != sorted_scores[:-1])]
    ends = np.r_[starts[1:], n]
    ranks = np.empty(n, dtype=float)
    for s, e in zip(starts, ends):
        ranks[s:e] = 0.5 * ((s + 1) + e)
    n_pos = int(sorted_truth.sum())
    n_neg = n - n_pos
    pos_rank_sum = float(ranks[sorted_truth == 1].sum())
    return (pos_rank_sum - 0.5 * n_pos * (n_pos + 1)) / (n_pos * n_neg)


def average_precision_score(scores: np.ndarray, truth: np.ndarray) -> float:
    """Tie-aware step-wise precision-recall integral on confirmed binary labels."""
    order = np.argsort(-scores, kind="stable")
    sorted_scores = scores[order]
    sorted_truth = truth[order]
    starts = np.r_[0, 1 + np.flatnonzero(sorted_scores[1:] != sorted_scores[:-1])]
    tp_block = np.add.reduceat(sorted_truth.astype(float), starts)
    n_block = np.add.reduceat(np.ones_like(sorted_truth, dtype=float), starts)
    cum_tp = tp_block.cumsum()
    cum_n = n_block.cumsum()
    n_pos = float(sorted_truth.sum())
    active = tp_block > 0
    return float(np.sum((tp_block[active] / n_pos) * (cum_tp[active] / cum_n[active])))


def _fmt_count(value: float) -> str:
    if abs(value - round(value)) <= 1e-9:
        return str(int(round(value)))
    return f"{value:.4f}"


def parse_review_budgets(spec: str) -> tuple[int, ...]:
    parts = [p.strip() for p in spec.split(",") if p.strip()]
    if not parts:
        raise ValueError("--review-budgets requires at least one positive integer")
    budgets = []
    for part in parts:
        val = int(part)
        if val <= 0:
            raise ValueError("review budgets must be positive integers")
        budgets.append(val)
    return tuple(sorted(set(budgets)))


def evaluate(headers, rows, model: dict, review_budgets: tuple[int, ...] = (5, 10, 20)):
    eval_rows = sorted((r for r in rows if r["split"] in EVAL_SPLITS), key=lambda r: r["sample_id"])
    if not eval_rows:
        raise ValueError("evaluate requires test or external rows")

    _, ranks, _ = score_rows(headers, eval_rows, model)
    # Rank within (split, domain, assay) on the df-aware tail; -rank keeps that order for AUC/AP and top-k.
    scores = np.array([np.nan if r is None else -float(r) for r in ranks], dtype=float)

    by_cohort: dict[tuple[str, str, str], list[int]] = defaultdict(list)
    by_stratum_batch: dict[tuple[str, str, str, str], list[int]] = defaultdict(list)
    for idx, r in enumerate(eval_rows):
        by_cohort[(r["split"], r["domain"], r["assay"])].append(idx)
        by_stratum_batch[(r["split"], r["domain"], r["assay"], r["batch_id"])].append(idx)

    budget_records: list[dict[str, str | int]] = []
    for (split, domain, assay), indices in sorted(by_cohort.items()):
        scorable = [i for i in indices if not math.isnan(float(scores[i]))]
        ordered = sorted(scorable, key=lambda i: (-float(scores[i]), eval_rows[i]["sample_id"]))
        statuses = [eval_rows[i]["independent_qc_status"] for i in ordered]

        is_conf = [st == "confirmed_anomaly" for st in statuses]
        is_norm = [st == "normal" for st in statuses]
        is_pend = [st == "pending_review" or st in MISSING for st in statuses]

        # The rule and the confirmed total cover every held-out row, scorable by the model or not.
        all_st = [eval_rows[i]["independent_qc_status"] for i in indices]
        rules = [eval_rows[i]["rule_flag"] == "1" for i in indices]
        total_conf = sum(st == "confirmed_anomaly" for st in all_st)
        k_rule = sum(rules)
        rule_tp = sum(r and st == "confirmed_anomaly" for r, st in zip(rules, all_st))
        rule_fp = sum(r and st == "normal" for r, st in zip(rules, all_st))
        rule_pend = sum(r and (st == "pending_review" or st in MISSING) for r, st in zip(rules, all_st))

        budgets = sorted({*([k_rule] if k_rule > 0 else []), *review_budgets})
        for k in budgets:
            is_matched = k == k_rule
            matched_str = "true" if is_matched else "false"
            if is_matched:
                budget_records.append(
                    dict(
                        split=split,
                        domain=domain,
                        assay=assay,
                        review_budget_k=k,
                        method="existing_rule",
                        matched_rule_budget="true",
                        rule_total_alerts=k_rule,
                        rule_total_confirmed_found=rule_tp,
                        confirmed_anomalies_found=rule_tp,
                        additional_found_vs_rule=0,
                        false_alarms_on_normal=rule_fp,
                        missed_confirmed_anomalies=total_conf - rule_tp,
                        pending_review_in_top_k=rule_pend,
                    )
                )
            top = min(k, len(ordered))
            mv_tp = sum(is_conf[:top])
            mv_fp = sum(is_norm[:top])
            mv_pend = sum(is_pend[:top])
            budget_records.append(
                dict(
                    split=split,
                    domain=domain,
                    assay=assay,
                    review_budget_k=k,
                    method="multivariate_anomaly_rank",
                    matched_rule_budget=matched_str,
                    rule_total_alerts=k_rule,
                    rule_total_confirmed_found=rule_tp,
                    confirmed_anomalies_found=mv_tp,
                    additional_found_vs_rule=(mv_tp - rule_tp) if is_matched else "NA",
                    false_alarms_on_normal=mv_fp,
                    missed_confirmed_anomalies=total_conf - mv_tp,
                    pending_review_in_top_k=mv_pend,
                )
            )

    stratum_records: list[dict[str, str | int]] = []
    for (split, domain, assay, batch_id), indices in sorted(by_stratum_batch.items()):
        n_total = len(indices)
        scorable_idx = [i for i in indices if not math.isnan(float(scores[i]))]
        n_unscorable = n_total - len(scorable_idx)

        conf_idx = [i for i in scorable_idx if eval_rows[i]["independent_qc_status"] == "confirmed_anomaly"]
        norm_idx = [i for i in scorable_idx if eval_rows[i]["independent_qc_status"] == "normal"]
        pend_idx = [
            i
            for i in scorable_idx
            if eval_rows[i]["independent_qc_status"] == "pending_review"
            or eval_rows[i]["independent_qc_status"] in MISSING
        ]

        n_conf = len(conf_idx)
        n_conf_units = len({eval_rows[i]["unit_id"] for i in conf_idx})
        n_norm = len(norm_idx)
        n_norm_units = len({eval_rows[i]["unit_id"] for i in norm_idx})
        n_pend = len(pend_idx)

        rule_alerts = sum(eval_rows[i]["rule_flag"] == "1" for i in indices)
        rule_conf = sum(eval_rows[i]["rule_flag"] == "1" and eval_rows[i]["independent_qc_status"] == "confirmed_anomaly"
                        for i in indices)
        rule_fa = sum(eval_rows[i]["rule_flag"] == "1" and eval_rows[i]["independent_qc_status"] == "normal"
                      for i in indices)

        auc_str = ""
        ap_str = ""
        mv_matched_str = ""
        add_matched_str = ""
        additional_at_matched_fp = 0.0

        if n_conf_units >= 1 and n_norm_units >= 1:
            labelled = conf_idx + norm_idx
            sub_scores = np.array([scores[i] for i in labelled], dtype=float)
            sub_truth = np.array([1 if i in set(conf_idx) else 0 for i in labelled], dtype=int)
            auc_str = f"{roc_auc_score(sub_scores, sub_truth):.6f}"
            ap_str = f"{average_precision_score(sub_scores, sub_truth):.6f}"
            mv_matched = RankedCalls(sub_scores, sub_truth).matched_tp(float(rule_fa))
            additional_at_matched_fp = mv_matched - float(rule_conf)
            mv_matched_str = _fmt_count(mv_matched)
            add_matched_str = _fmt_count(additional_at_matched_fp)

        if (
            n_conf_units >= MIN_CONFIRMED_FOR_REVIEW_ADOPTION
            and n_norm_units >= 1
            and additional_at_matched_fp > 0.0
        ):
            recommendation = "ranking_for_human_review_only"
        else:
            recommendation = "do_not_adopt_auto_exclusion"

        stratum_records.append(
            dict(
                split=split,
                domain=domain,
                assay=assay,
                batch_id=batch_id,
                n_total=n_total,
                n_unscorable_samples=n_unscorable,
                n_confirmed_anomaly=n_conf,
                n_confirmed_anomaly_samples=n_conf,
                n_confirmed_anomaly_units=n_conf_units,
                n_normal=n_norm,
                n_normal_units=n_norm_units,
                n_pending_review=n_pend,
                roc_auc=auc_str,
                average_precision=ap_str,
                rule_alerts=rule_alerts,
                rule_confirmed_found=rule_conf,
                rule_false_alarms=rule_fa,
                mv_found_at_matched_fp=mv_matched_str,
                additional_found_at_matched_fp=add_matched_str,
                recommendation=recommendation,
            )
        )

    total_eval_confirmed_units = len(
        {
            eval_rows[i]["unit_id"]
            for i in range(len(eval_rows))
            if not math.isnan(float(scores[i]))
            and eval_rows[i]["independent_qc_status"] == "confirmed_anomaly"
        }
    )
    any_review_eligible = any(r["recommendation"] == "ranking_for_human_review_only" for r in stratum_records)
    overall_recommendation = (
        "ranking_for_human_review_only"
        if total_eval_confirmed_units >= MIN_CONFIRMED_FOR_REVIEW_ADOPTION and any_review_eligible
        else "do_not_adopt_auto_exclusion"
    )
    return budget_records, stratum_records, overall_recommendation
