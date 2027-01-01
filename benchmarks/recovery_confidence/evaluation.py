"""Matched false-positive comparisons for fixed candidate lists at one rank."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json

import numpy as np

from .model import MISSING, origins_declared, probability


METHODS = ("rule", "unique_reads", "logistic")
GROUP = ("dataset", "split", "reference_status")
SUMMARY = (*GROUP, "evidence_role", "rule_sources", "method", "status", "reason", "n_samples", "n_units", "origins_complete", "n_taxa", "n_labelled", "sequence_only",
           "sequence_only_confirmed", "threshold", "locked_status", "locked_calls", "locked_known_present", "locked_known_absent",
           "locked_unknown", "locked_fp", "locked_tp", "locked_fp_per_sample",
           "locked_delta_tp_vs_rule", "locked_fp_relation_vs_rule",
           "matched_fp_per_sample", "matched_tp", "matched_new_correct_vs_rule", "matched_lost_correct_vs_rule", "delta_tp_vs_rule", "delta_per_sample_ci_low",
           "delta_per_sample_ci_high", "delta_tp_vs_unique", "delta_vs_unique_per_sample_ci_low",
           "delta_vs_unique_per_sample_ci_high", "condition_vs_unique", "brier")
CALIBRATION = (*GROUP, "bin_low", "bin_high", "n", "mean_probability", "observed_fraction")


class RankedCalls:
    def __init__(self, scores, truth):
        self.order = np.argsort(-scores, kind="stable")
        ordered = scores[self.order]
        self.starts = np.r_[0, 1 + np.flatnonzero(ordered[1:] != ordered[:-1])]
        self.truth = truth[self.order]

    def matched_tp(self, weights, fp_budget, include_tp=None):
        """Take score blocks in order; fractionally include the boundary tie block."""
        weights = weights[self.order]
        true_mass = weights * self.truth
        if include_tp is not None:
            true_mass = true_mass * include_tp[self.order]
        tp = np.add.reduceat(true_mass, self.starts)
        fp = np.add.reduceat(weights * (1 - self.truth), self.starts)
        cumulative_fp = fp.cumsum()
        boundary = np.searchsorted(cumulative_fp, fp_budget, side="right")
        total = tp[:boundary].sum()
        if boundary < len(tp):
            remaining = fp_budget - (cumulative_fp[boundary - 1] if boundary else 0)
            total += tp[boundary] * remaining / fp[boundary]
        return float(total)


def summarize(key, cohort, subset, model, repeats, rng):
    taxa = [r for r in subset if r["kind"] == "taxon"]
    seq = [r for r in subset if r["kind"] == "sequence_only"]
    units = sorted({r["unit_id"] for r in cohort})
    unit_index = {name: i for i, name in enumerate(units)}
    samples = {r["sample_id"]: unit_index[r["unit_id"]] for r in cohort}
    n_samples = len(samples)
    by_unit = np.bincount(list(samples.values()), minlength=len(units))
    row_units = np.array([unit_index[r["unit_id"]] for r in taxa], dtype=int)
    n_labelled = sum(r["truth"] not in MISSING for r in taxa)
    origins_complete = all(origins_declared(r) for r in cohort)
    sources = sorted({r.get("rule_source", "provided_rule_call") for r in taxa})
    base = dict(zip(GROUP, key), origins_complete=origins_complete, rule_sources="|".join(sources),
                n_samples=n_samples, n_units=len(units) if origins_complete else None, n_taxa=len(taxa), n_labelled=n_labelled,
                sequence_only=len(seq), sequence_only_confirmed=sum(r["truth"] == "1" for r in seq))
    labels = np.array([r["truth"] for r in taxa], dtype=str)
    known = np.isin(labels, ["0", "1"])
    scores = {"rule": np.array([int(r["rule_call"]) for r in taxa]),
              "unique_reads": np.array([float(r["unique_reads"]) for r in taxa]),
              "logistic": probability(taxa, model) if taxa else np.empty(0)}
    frozen = {}
    for method in METHODS:
        threshold = 1 if method == "rule" else model["thresholds"][method]
        rec = dict(method=method, threshold=threshold if threshold is not None else "no_calls")
        frozen[method] = rec
        if method == "logistic" and model.get("version") == 1:
            rec["locked_status"] = "refit_required"
            continue
        calls = np.zeros(len(taxa), dtype=bool) if threshold is None else scores[method] >= threshold
        rec.update(locked_status="evaluated", locked_calls=int(calls.sum()),
                   locked_known_present=int((calls & (labels == "1")).sum()),
                   locked_known_absent=int((calls & (labels == "0")).sum()), locked_unknown=int((calls & ~known).sum()))

    if not taxa or n_labelled != len(taxa):
        reason = "incomplete truth" if taxa else "no taxonomic candidates"
        return [dict(base, **frozen[m], status="unassessed", reason=reason) for m in METHODS], []

    truth = labels.astype(int)
    probs = scores["logistic"]
    curve = []
    bins = np.minimum((probs * 10).astype(int), 9)
    for i in np.unique(bins):
        inside = bins == i
        curve.append(dict(zip(GROUP, key), bin_low=i / 10, bin_high=(i + 1) / 10, n=int(inside.sum()),
                          mean_probability=float(probs[inside].mean()), observed_fraction=float(truth[inside].mean())))

    ranked = {m: RankedCalls(scores[m], truth) for m in ("logistic", "unique_reads")}

    def matched(weights):
        rule_calls = weights * scores["rule"]
        tp = np.sum(rule_calls * truth)
        fp = np.sum(rule_calls * (1 - truth))
        return np.array([tp, *(ranked[m].matched_tp(weights, fp) for m in METHODS[1:])]), fp

    totals, fp = matched(np.ones(len(taxa)))
    deltas = np.empty((0, len(METHODS)))
    if origins_complete and len(units) >= 2 and len(np.unique(truth)) == 2:
        # All rows of the same source/sample cluster move together in each paired draw.
        deltas = np.empty((repeats, len(METHODS)))
        for b in range(repeats):
            multiplicities = np.bincount(rng.integers(len(units), size=len(units)), minlength=len(units))
            resampled, _ = matched(multiplicities[row_units])
            deltas[b] = resampled / (multiplicities @ by_unit)

    records = []
    for i, method in enumerate(METHODS):
        new_correct = 0. if method == "rule" else ranked[method].matched_tp(
            np.ones(len(taxa)), fp, include_tp=1 - scores["rule"])
        rec = dict(base, **frozen[method], status="assessed", reason="",
                   matched_fp_per_sample=fp/n_samples, matched_tp=totals[i], delta_tp_vs_rule=totals[i] - totals[0],
                   matched_new_correct_vs_rule=new_correct, matched_lost_correct_vs_rule=new_correct + totals[0] - totals[i],
                   delta_tp_vs_unique=totals[i] - totals[1], condition_vs_unique="insufficient_units_or_classes",
                   brier=float(np.mean((probs - truth)**2)) if method == "logistic" else "")
        if rec["locked_status"] == "evaluated":
            locked_fp, locked_tp = rec["locked_known_absent"], rec["locked_known_present"]
            rec.update(locked_fp=locked_fp, locked_tp=locked_tp, locked_fp_per_sample=locked_fp/n_samples,
                       locked_delta_tp_vs_rule=locked_tp - frozen["rule"]["locked_known_present"],
                       locked_fp_relation_vs_rule="equal" if locked_fp == fp else "lower" if locked_fp < fp else "higher")
        if len(deltas):
            low, high = np.quantile(deltas[:, i] - deltas[:, 0], [.025, .975])
            low_u, high_u = np.quantile(deltas[:, i] - deltas[:, 1], [.025, .975])
            rec.update(delta_per_sample_ci_low=low, delta_per_sample_ci_high=high,
                       delta_vs_unique_per_sample_ci_low=low_u, delta_vs_unique_per_sample_ci_high=high_u,
                       condition_vs_unique="improvement" if low_u > 0 else "worse" if high_u < 0 else "no_clear_gain")
        records.append(rec)
    return records, curve


def figure_decision(comparison, model, external_truth):
    tests = [r for r in comparison if r["method"] == "logistic" and r["split"] == "test"]
    held_out = [r for r in tests if r["reference_status"] == "held_out"]
    external = [r for r in comparison if r["method"] == "logistic" and r["split"] == "external"
                and r["reference_status"] == "all" and r["dataset"] in external_truth]
    required = [r for r in tests if r["reference_status"] == "all"] + held_out + external
    recorded = {"provided_rule_call", "taxa_uncertainty_assignment_support"}
    dev_sources = set(model.get("dev_rule_sources", []))
    if (not held_out or not external_truth or {r["dataset"] for r in external} != external_truth
            or model.get("version") == 1 or not dev_sources or not dev_sources <= recorded):
        return "pending_independent_evidence"
    for r in required:
        if (r.get("delta_per_sample_ci_low") is None or not r["origins_complete"]
                or not set(r["rule_sources"].split("|")) <= recorded):
            return "pending_independent_evidence"
    if any(r["delta_per_sample_ci_low"] <= 0 or r["condition_vs_unique"] != "improvement"
           or r["locked_fp_relation_vs_rule"] == "higher" or r["locked_delta_tp_vs_rule"] <= 0
           for r in required):
        return "retain_existing_figure"
    return "eligible_for_figure_review"


def evaluate(rows, model, repeats, seed, external_truth_datasets=()):
    if repeats < 2:
        raise ValueError("bootstrap needs at least two replicates")
    cohorts = defaultdict(list)
    for row in rows:
        if row["split"] in {"test", "external"}:
            cohorts[row["dataset"], row["split"]].append(row)
    if not cohorts:
        raise ValueError("evaluate needs test or external rows")
    comparison, calibration = [], []
    external_truth = set(external_truth_datasets)
    for (dataset, split), cohort in sorted(cohorts.items()):
        levels = ["all", *sorted({r["reference_status"] for r in cohort if r["kind"] != "empty"})]
        for level in levels:
            subset = cohort if level == "all" else [r for r in cohort if r["reference_status"] == level]
            key = (dataset, split, level)
            # Adding a corroborative cohort must not change another cohort's bootstrap draws.
            stream = hashlib.sha256(json.dumps(key).encode()).digest()
            rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=tuple(stream)))
            comp, curve = summarize(key, cohort, subset, model, repeats, rng)
            role = "test" if split == "test" else "external_truth" if dataset in external_truth else "corroboration"
            for record in comp:
                record["evidence_role"] = role
            comparison.extend(comp)
            calibration.extend(curve)
    return comparison, calibration, figure_decision(comparison, model, external_truth)
