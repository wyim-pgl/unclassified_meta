"""Rigorous scoring metrics and resource benchmarking against ground truth."""
from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Set
import math
import os
import re
import resource
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from unclassified_meta import manifest
from unclassified_meta.io_utils import staged

from .adapters import MethodProfile, TruthContext, load_truth_context
from .generate_mock import DECOY_SOURCES


def measure_command(
    cmd: list[str],
    *,
    env: dict[str, str] | None = None,
    cwd: str | Path | None = None,
    check: bool = True,
) -> dict[str, Any]:
    """Execute a subprocess and capture wall time (s), CPU time (s), and peak RSS (MB)."""
    use_gnu_time = shutil.which("/usr/bin/time") is not None
    run_env = os.environ.copy()
    if env:
        run_env.update(env)

    t0 = time.monotonic()
    if use_gnu_time:
        with tempfile.NamedTemporaryFile(mode="w+", suffix=".time", delete=False) as tf:
            time_file = Path(tf.name)
        try:
            wrapped = ["/usr/bin/time", "-v", "-o", str(time_file), *cmd]
            proc = subprocess.run(wrapped, cwd=cwd, env=run_env, capture_output=True, text=True)
            wall_s = time.monotonic() - t0
            time_text = time_file.read_text() if time_file.exists() else ""
        finally:
            time_file.unlink(missing_ok=True)
        rss_kb = _parse_time_kb(time_text)
        cpu_s = _parse_time_cpu(time_text)
    else:
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        proc = subprocess.run(cmd, cwd=cwd, env=run_env, capture_output=True, text=True)
        wall_s = time.monotonic() - t0
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu_s = max(0.0, (after.ru_utime - before.ru_utime) + (after.ru_stime - before.ru_stime))
        rss_kb = float(after.ru_maxrss)

    if check and proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (exit {proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return {
        "returncode": proc.returncode,
        "wall_s": round(wall_s, 4),
        "cpu_s": round(cpu_s, 4),
        "peak_rss_mb": round(rss_kb / 1024.0, 3),
        "stdout": proc.stdout,
        "stderr": proc.stderr,
    }


def _parse_time_kb(text: str) -> float:
    m = re.search(r"Maximum resident set size \(kbytes\):\s*([0-9]+)", text)
    return float(m.group(1)) if m else 0.0


def _parse_time_cpu(text: str) -> float:
    u = re.search(r"User time \(seconds\):\s*([0-9.]+)", text)
    s = re.search(r"System time \(seconds\):\s*([0-9.]+)", text)
    return (float(u.group(1)) if u else 0.0) + (float(s.group(1)) if s else 0.0)


def spearman_rho(x: np.ndarray, y: np.ndarray) -> float:
    """Compute Spearman rank correlation using pandas rank + numpy without scipy."""
    if len(x) < 2:
        return float("nan")
    rx = pd.Series(x).rank(method="average").to_numpy(dtype=float)
    ry = pd.Series(y).rank(method="average").to_numpy(dtype=float)
    dx = rx - rx.mean()
    dy = ry - ry.mean()
    denom = float(np.sqrt(np.sum(dx * dx) * np.sum(dy * dy)))
    if denom <= 0.0:
        return float("nan")
    return float(np.sum(dx * dy) / denom)


def _prf(tp: int, fp: int, fn: int) -> tuple[float, float, float]:
    prec = tp / (tp + fp) if tp + fp else float("nan")
    rec = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * tp / (2 * tp + fp + fn) if tp + fp + fn else float("nan")
    return prec, rec, f1


def _parse_mock_read_origin(read_id: str, sample: str) -> str | None:
    """Extract source tag ('tax91003', 'host', 'rrna', 'plant_gene', ...) from mock read ID."""
    prefix = f"{sample}_"
    body = read_id[len(prefix):] if read_id.startswith(prefix) else read_id
    if "_" not in body:
        return None
    return body.rsplit("_", 1)[0]


def _read_errors_by_origin(
    assignments: dict[str, Set[str]], sample: str, method: str,
    true_counts: dict[str, float], decoys: dict[str, float] | None, decoy_taxids: set[str],
) -> tuple[dict[str, int], int] | None:
    """Count wrong calls only after every traceable origin reconciles to its truth count."""
    observed: Counter[str] = Counter()
    misassigned = {tid: 0 for tid, count in true_counts.items() if count > 0}
    decoy_misassigned = 0
    for rid, tids in assignments.items():
        source = _parse_mock_read_origin(rid, sample)
        if source in DECOY_SOURCES or (decoys is not None and source in decoys):
            if decoys is not None:
                observed[source] += 1
            if tids - decoy_taxids:
                decoy_misassigned += 1
        elif source and source.startswith("tax"):
            observed[source] += 1
            tid = source[3:]
            if tid in misassigned and tids - {tid}:
                misassigned[tid] += 1
        else:
            return None  # Opaque instrument IDs provide no fragment-level truth.

    expected = {f"tax{tid}": count for tid, count in true_counts.items()}
    if decoys is not None:
        expected.update(decoys)
    for source in sorted(observed.keys() | expected.keys()):
        count = expected.get(source, 0)
        if observed[source] != count:
            raise ValueError(f"{method}: origin {source} in sample {sample} has {observed[source]} fragments, "
                             f"but truth specifies {count:g}")
    return misassigned, decoy_misassigned


def _sample_truth_input_total(
    st: pd.DataFrame,
    sample: str,
    true_total_microbial: float,
    decoy_counts: dict[str, dict[str, float]],
    truth_ctx: TruthContext,
) -> float:
    """Resolve sample ground-truth total input fragments (microbial + negative-control/decoy reads)."""
    decoy_tot = (
        float(sum(decoy_counts[sample].values()))
        if sample in decoy_counts
        else float(truth_ctx.decoy_totals.get(sample, 0.0))
    )
    inferred_tot = 0.0
    if "true_prop_total" in st.columns and true_total_microbial > 0:
        prop_tot_sum = float(pd.to_numeric(st["true_prop_total"], errors="coerce").fillna(0.0).sum())
        if prop_tot_sum > 0:
            inferred_tot = true_total_microbial / prop_tot_sum
            if abs(inferred_tot - round(inferred_tot)) < 1e-3:
                inferred_tot = float(round(inferred_tot))
    explicit_tot = 0.0
    for col in ("total_input_reads", "true_total_reads", "sample_total_reads"):
        if col in st.columns:
            vals = pd.to_numeric(st[col], errors="coerce").dropna()
            if not vals.empty:
                explicit_tot = max(explicit_tot, float(vals.max()))
    return max(true_total_microbial + decoy_tot, inferred_tot, explicit_tot, true_total_microbial)


def score_profile(
    profile: MethodProfile,
    truth_ctx: TruthContext,
    *,
    truth_decoys_tsv: str | Path | None = None,
    min_count: float = 1.0,
    min_prop: float = 0.0,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Score one MethodProfile against ground truth.

    Returns `(summary_df, per_sample_df, per_taxon_df)`.
    """
    tdf = truth_ctx.truth_df.copy()
    samples = truth_ctx.samples
    if "rank" in tdf and set(tdf["rank"]) != {profile.rank}:
        raise ValueError(f"{profile.method}: profile rank {profile.rank} does not match truth ranks")
    if not samples or set(samples) != set(profile.samples):
        raise ValueError(f"{profile.method}: profile samples {profile.samples} do not match truth samples {samples}")
    matrices = [profile.proportions] if profile.counts is None else [profile.counts, profile.proportions]
    if any(set(m.columns) != set(samples) for m in matrices):
        raise ValueError(f"{profile.method}: matrix columns do not match truth samples")

    decoy_counts: dict[str, dict[str, float]] = {}
    if truth_decoys_tsv is not None and Path(truth_decoys_tsv).exists():
        source_tags = {decoy_id: tag for tag, (decoy_id, _) in DECOY_SOURCES.items()}
        ddf = pd.read_csv(truth_decoys_tsv, sep="\t").set_index("decoy_id").rename(index=source_tags)
        if not ddf.index.is_unique:
            raise ValueError(f"{truth_decoys_tsv}: duplicate decoy origins")
        for s in samples:
            if s in ddf.columns:
                decoy_counts[s] = ddf[s].astype(float).to_dict()

    sequence_truth = {}
    meta_rule_map = {}
    if not profile.feature_meta.empty:
        meta_rule_map = dict(zip(profile.feature_meta["feature_key"], profile.feature_meta["match_rule"]))
        if "sequence_truth_key" in profile.feature_meta:
            sequence_truth = dict(zip(profile.feature_meta["feature_key"], profile.feature_meta["sequence_truth_key"]))

    held_pairs = (
        tdf[tdf["db_status"] == "held_out"][["taxon_id", "sister_taxid"]]
        .drop_duplicates()
        .to_records(index=False)
    )
    held_pairs = [(str(h), str(sis)) for h, sis in held_pairs if str(sis)]

    per_sample_rows = []
    per_taxon_rows = []

    for s in samples:
        st = tdf[tdf["sample"] == s].set_index("taxon_id")
        true_counts = st["true_read_pairs"].astype(float).to_dict()
        true_total_microbial = float(sum(true_counts.values()))
        if "true_prop_microbial" in st.columns and true_total_microbial > 0:
            true_comp_props = st["true_prop_microbial"].astype(float).to_dict()
        else:
            true_comp_props = {
                k: (v / true_total_microbial if true_total_microbial > 0 else 0.0)
                for k, v in true_counts.items()
            }
        db_status_of = st["db_status"].astype(str).to_dict()
        present_truth = {k for k, v in true_counts.items() if v > 0}

        def _is_non_taxon(key: str) -> bool:
            return (
                meta_rule_map.get(key) == "unresolved_at_rank"
                or key.startswith("decoy:")
                or meta_rule_map.get(key) in ("decoy_taxid", "sequence_alignment_decoy")
            )

        truth_input_total = _sample_truth_input_total(st, s, true_total_microbial, decoy_counts, truth_ctx)
        if truth_input_total > 0:
            true_total_props = {k: (v / truth_input_total) for k, v in true_counts.items()}
        elif "true_prop_total" in st.columns:
            true_total_props = st["true_prop_total"].astype(float).to_dict()
        else:
            true_total_props = dict(true_comp_props)

        is_total_input = profile.proportion_scale == "total_input"
        pred_p_series = profile.proportions[s] if s in profile.proportions.columns else pd.Series(dtype=float)
        if profile.counts is not None and s in profile.counts.columns:
            pred_c_series = profile.counts[s]
            pred_counts = {str(k): float(v) for k, v in pred_c_series.items() if float(v) > 0}
            detected = {k for k, v in pred_counts.items() if v >= min_count}
            all_pred_sum = float(sum(pred_counts.values()))
            excess_predicted_reads = max(0.0, all_pred_sum - truth_input_total)
            predicted_to_input_ratio = (all_pred_sum / truth_input_total) if truth_input_total > 0 else float("nan")
            pred_props: dict[str, float] | None = (
                {k: (v / truth_input_total if truth_input_total > 0 else 0.0) for k, v in pred_counts.items()}
                if is_total_input
                else None
            )
            resolved_pred_sum = float(sum(v for k, v in pred_counts.items() if not _is_non_taxon(k)))
            pred_comp_props = {
                k: (v / resolved_pred_sum if (not _is_non_taxon(k) and resolved_pred_sum > 0) else 0.0)
                for k, v in pred_counts.items()
            }
        else:
            pred_counts = None
            excess_predicted_reads = float("nan")
            predicted_to_input_ratio = float("nan")
            raw_pp = {str(k): float(v) for k, v in pred_p_series.items() if float(v) > 0}
            raw_pp_sum = float(sum(raw_pp.values()))
            scaled_pp = {k: v / raw_pp_sum for k, v in raw_pp.items()} if raw_pp_sum > 1.0 + 1e-6 else raw_pp
            detected = {k for k, v in scaled_pp.items() if v > min_prop}
            pred_props = scaled_pp if is_total_input else None
            resolved_pred_sum = float(sum(v for k, v in scaled_pp.items() if not _is_non_taxon(k)))
            pred_comp_props = {
                k: (v / resolved_pred_sum if (not _is_non_taxon(k) and resolved_pred_sum > 0) else 0.0)
                for k, v in scaled_pp.items()
            }

        # Only taxonomic calls count as detections. An independently matched assembly
        # can support sequence recovery even when its taxon was never called.
        unresolved = {k for k in detected if meta_rule_map.get(k) == "unresolved_at_rank"}
        detected -= unresolved
        detected = {k for k in detected if not k.startswith("decoy:")}
        sequence_only = {sequence_truth.get(k) for k in unresolved} & (present_truth - detected)

        # Stratified detection
        tp_all = len(detected & present_truth)
        fp_all = len(detected - present_truth)
        fn_all = len(present_truth - detected)
        prec_all, rec_all, f1_all = _prf(tp_all, fp_all, fn_all)

        in_db_truth = {k for k in present_truth if db_status_of[k] in ("in_db", "viral_known")}
        held_truth = {k for k in present_truth if db_status_of[k] == "held_out"}
        vir_all_truth = {k for k in present_truth if db_status_of[k].startswith("viral_")}
        vir_div_truth = {
            k for k in present_truth
            if db_status_of[k] in ("viral_nt_divergent", "viral_protein_only", "viral_novel")
        }

        in_db_rec = len(detected & in_db_truth) / len(in_db_truth) if in_db_truth else float("nan")
        held_rec = len(detected & held_truth) / len(held_truth) if held_truth else float("nan")
        vir_all_rec = len(detected & vir_all_truth) / len(vir_all_truth) if vir_all_truth else float("nan")
        vir_div_rec = len(detected & vir_div_truth) / len(vir_div_truth) if vir_div_truth else float("nan")

        # Union of rank-resolved microbial calls and truth-present taxa for quantification error
        pred_taxon_keys = {k for k in (pred_props if pred_props is not None else pred_comp_props) if not _is_non_taxon(k)}
        quant_keys = sorted(present_truth | pred_taxon_keys | detected)
        all_keys = sorted(present_truth | set(pred_props or {}) | set(pred_comp_props) | set(pred_counts or {}) | detected)

        if pred_props is not None:
            p_t = np.array([true_total_props.get(k, 0.0) for k in quant_keys], dtype=float)
            p_h = np.array([pred_props.get(k, 0.0) for k in quant_keys], dtype=float)
            prop_l1 = float(np.sum(np.abs(p_h - p_t)))
            prop_denom = float(np.sum(p_h + p_t))
            prop_bc = (
                float(prop_l1 / prop_denom)
                if prop_denom > 0
                else (0.0 if true_total_microbial == 0 and prop_l1 == 0.0 else 1.0)
            )
            prop_rmse = float(np.sqrt(np.mean((p_h - p_t) ** 2))) if quant_keys else 0.0
            prop_rho = spearman_rho(p_t, p_h)

            # Spearman across truth-present microbial taxa only
            truth_keys_sorted = sorted(present_truth)
            p_t_only = np.array([true_total_props[k] for k in truth_keys_sorted], dtype=float)
            p_h_only = np.array([pred_props.get(k, 0.0) for k in truth_keys_sorted], dtype=float)
            prop_rho_truth = spearman_rho(p_t_only, p_h_only)
        else:
            prop_l1 = prop_bc = prop_rmse = prop_rho = prop_rho_truth = float("nan")

        # Within-target / within-microbial compositional quantification error (summing to 1 across resolved taxa)
        if true_total_microbial > 0:
            c_pt = np.array([true_comp_props.get(k, 0.0) for k in quant_keys], dtype=float)
            c_ph = np.array([pred_comp_props.get(k, 0.0) for k in quant_keys], dtype=float)
            comp_l1 = float(np.sum(np.abs(c_ph - c_pt)))
            comp_denom = float(np.sum(c_ph + c_pt))
            comp_bc = float(comp_l1 / comp_denom) if comp_denom > 0 else 1.0
            comp_rmse = float(np.sqrt(np.mean((c_ph - c_pt) ** 2))) if quant_keys else 0.0
            comp_rho = spearman_rho(c_pt, c_ph)
        else:
            comp_l1 = comp_bc = comp_rmse = comp_rho = float("nan")

        if pred_counts is not None:
            c_t = np.array([true_counts.get(k, 0.0) for k in quant_keys], dtype=float)
            c_h = np.array([pred_counts.get(k, 0.0) for k in quant_keys], dtype=float)
            count_l1 = float(np.sum(np.abs(c_h - c_t)))
            c_true_sum = float(np.sum(c_t))
            count_rel_l1 = float(count_l1 / c_true_sum) if c_true_sum > 0 else float("nan")
            c_denom = float(np.sum(c_h + c_t))
            count_bc = (
                float(count_l1 / c_denom)
                if c_denom > 0
                else (0.0 if c_true_sum == 0 and count_l1 == 0.0 else 1.0)
            )
            count_rmse = float(np.sqrt(np.mean((c_h - c_t) ** 2))) if quant_keys else 0.0
            count_rho = spearman_rho(c_t, c_h)
            assigned_microbial = float(sum(pred_counts.get(k, 0.0) for k in present_truth))
            assigned_ratio = float(assigned_microbial / c_true_sum) if c_true_sum > 0 else float("nan")
        else:
            count_l1 = count_rel_l1 = count_bc = count_rmse = count_rho = assigned_ratio = float("nan")

        # Decoy FP metrics (table-level & optional read-level)
        decoy_table_reads = 0.0
        if pred_counts is not None:
            for k, val in pred_counts.items():
                if k.startswith("decoy:") or meta_rule_map.get(k) in ("decoy_taxid", "sequence_alignment_decoy"):
                    decoy_table_reads += val

        decoy_fp_readlevel = float("nan")
        decoy_reads_misassigned = float("nan")
        held_false_assign_readlevel = float("nan")
        held_reads_misassigned = float("nan")

        misassigned_by_origin = {}
        if profile.read_assignments is not None and s in profile.read_assignments:
            decoys = decoy_counts.get(s)
            read_errors = _read_errors_by_origin(
                profile.read_assignments[s], s, profile.method, true_counts, decoys, truth_ctx.decoy_taxids,
            )
            if read_errors is not None:
                misassigned_by_origin, decoy_mis = read_errors
                decoy_reads_misassigned = float(decoy_mis)
                n_decoys_true = sum(decoys.values()) if decoys is not None else 0
                if n_decoys_true > 0:
                    decoy_fp_readlevel = decoy_mis / n_decoys_true
                held_reads_misassigned = sum(misassigned_by_origin[h] for h in held_truth)
                held_tot_sum = sum(true_counts[h] for h in held_truth)
                if held_tot_sum > 0:
                    held_false_assign_readlevel = held_reads_misassigned / held_tot_sum

        # Table-level held-out sister spillover rate
        sister_ids = sorted({sis for _, sis in held_pairs})
        held_true_sum_c = sum(true_counts.get(h, 0.0) for h, _ in held_pairs)
        held_true_sum_p = sum(true_total_props.get(h, 0.0) for h, _ in held_pairs)
        if pred_counts is not None and held_true_sum_c > 0:
            excess_c = sum(max(0.0, pred_counts.get(sis, 0.0) - true_counts.get(sis, 0.0)) for sis in sister_ids)
            held_sister_spillover = float(excess_c / held_true_sum_c)
        elif pred_props is not None and held_true_sum_p > 0:
            excess_p = sum(max(0.0, pred_props.get(sis, 0.0) - true_total_props.get(sis, 0.0)) for sis in sister_ids)
            held_sister_spillover = float(excess_p / held_true_sum_p)
        else:
            held_sister_spillover = float("nan")

        per_sample_rows.append({
            "method": profile.method,
            "sample": s,
            "tp": tp_all,
            "sequence_only_truth_taxa": len(sequence_only) if sequence_truth else float("nan"),
            "fp": fp_all,
            "fn": fn_all,
            "precision": round(prec_all, 6),
            "recall": round(rec_all, 6),
            "f1": round(f1_all, 6),
            "in_db_recall": round(in_db_rec, 6),
            "held_out_recall": round(held_rec, 6),
            "viral_all_recall": round(vir_all_rec, 6),
            "viral_divergent_recall": round(vir_div_rec, 6),
            "prop_l1": round(prop_l1, 6) if not math.isnan(prop_l1) else float("nan"),
            "prop_bray_curtis": round(prop_bc, 6) if not math.isnan(prop_bc) else float("nan"),
            "prop_rmse": round(prop_rmse, 6) if not math.isnan(prop_rmse) else float("nan"),
            "prop_spearman": round(prop_rho, 6) if not math.isnan(prop_rho) else float("nan"),
            "prop_spearman_truth": round(prop_rho_truth, 6) if not math.isnan(prop_rho_truth) else float("nan"),
            "composition_l1": round(comp_l1, 6) if not math.isnan(comp_l1) else float("nan"),
            "composition_bray_curtis": round(comp_bc, 6) if not math.isnan(comp_bc) else float("nan"),
            "composition_rmse": round(comp_rmse, 6) if not math.isnan(comp_rmse) else float("nan"),
            "composition_spearman": round(comp_rho, 6) if not math.isnan(comp_rho) else float("nan"),
            "count_l1": round(count_l1, 4) if not math.isnan(count_l1) else float("nan"),
            "count_rel_l1": round(count_rel_l1, 6) if not math.isnan(count_rel_l1) else float("nan"),
            "count_bray_curtis": round(count_bc, 6) if not math.isnan(count_bc) else float("nan"),
            "count_rmse": round(count_rmse, 4) if not math.isnan(count_rmse) else float("nan"),
            "count_spearman": round(count_rho, 6) if not math.isnan(count_rho) else float("nan"),
            "assigned_microbial_ratio": round(assigned_ratio, 6) if not math.isnan(assigned_ratio) else float("nan"),
            "excess_predicted_reads": round(excess_predicted_reads, 4) if not math.isnan(excess_predicted_reads) else float("nan"),
            "predicted_to_input_ratio": round(predicted_to_input_ratio, 6) if not math.isnan(predicted_to_input_ratio) else float("nan"),
            "decoy_assigned_count": decoy_table_reads if pred_counts is not None else float("nan"),
            "decoy_fpr_readlevel": round(decoy_fp_readlevel, 6) if not math.isnan(decoy_fp_readlevel) else float("nan"),
            "decoy_reads_misassigned": decoy_reads_misassigned,
            "held_out_sister_spillover": round(held_sister_spillover, 6) if not math.isnan(held_sister_spillover) else float("nan"),
            "held_out_false_assign_readlevel": (
                round(held_false_assign_readlevel, 6) if not math.isnan(held_false_assign_readlevel) else float("nan")
            ),
            "held_out_reads_misassigned": held_reads_misassigned,
        })

        for k in all_keys:
            tc = true_counts.get(k, 0.0)
            tp_val = true_total_props.get(k, 0.0)
            tc_prop = true_comp_props.get(k, 0.0)
            pc = pred_counts.get(k, 0.0) if pred_counts is not None else float("nan")
            pp = pred_props.get(k, 0.0) if pred_props is not None else float("nan")
            pc_prop = pred_comp_props.get(k, 0.0)
            status = db_status_of.get(k, "false_positive")
            if meta_rule_map.get(k) == "unresolved_at_rank":
                status = "unresolved"
            elif k.startswith("decoy:"):
                status = "decoy"
            per_taxon_rows.append({
                "method": profile.method,
                "sample": s,
                "feature_key": k,
                "taxon_name": truth_ctx.taxon_names.get(k, k),
                "db_status": status,
                "sequence_truth_key": sequence_truth.get(k, ""),
                "match_rule": meta_rule_map.get(k, "absent"),
                "taxon_detected": int(k in detected),
                "sequence_only_detected": int(k in sequence_only),
                "misassigned_reads": misassigned_by_origin.get(k, float("nan")),
                "evaluated_reads": tc if k in misassigned_by_origin else float("nan"),
                "sample_input_total": truth_input_total if truth_input_total > 0 else float("nan"),
                "true_count": tc,
                "pred_count": pc,
                "true_prop": round(tp_val, 8),
                "pred_prop": round(pp, 8) if not math.isnan(pp) else float("nan"),
                "abs_prop_error": round(abs(pp - tp_val), 8) if not math.isnan(pp) else float("nan"),
                "true_composition_prop": round(tc_prop, 8),
                "pred_composition_prop": round(pc_prop, 8),
                "abs_composition_error": round(abs(pc_prop - tc_prop), 8) if true_total_microbial > 0 else float("nan"),
                "abs_count_error": round(abs(pc - tc), 4) if not math.isnan(pc) else float("nan"),
            })

    per_sample_df = pd.DataFrame(per_sample_rows)
    per_taxon_df = pd.DataFrame(per_taxon_rows)

    metric_cols = [c for c in per_sample_df.columns if c not in ("method", "sample")]
    summary: dict[str, Any] = {
        "method": profile.method,
        "rank": profile.rank,
        "n_samples": len(samples),
    }
    for col in metric_cols:
        vals = pd.to_numeric(per_sample_df[col], errors="coerce")
        summary[col] = round(float(vals.mean()), 6) if vals.notna().any() else float("nan")
    summary["wall_s"] = profile.resources.get("wall_s", float("nan"))
    summary["cpu_s"] = profile.resources.get("cpu_s", float("nan"))
    summary["peak_rss_mb"] = profile.resources.get("peak_rss_mb", float("nan"))

    return pd.DataFrame([summary]), per_sample_df, per_taxon_df


def score_multiple(
    profiles: list[MethodProfile],
    truth_ctx: TruthContext,
    *,
    truth_decoys_tsv: str | Path | None = None,
    min_count: float = 1.0,
    min_prop: float = 0.0,
    outdir: str | Path | None = None,
    step_resources: pd.DataFrame | list[dict[str, Any]] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Score multiple MethodProfiles and optionally write summary/per-sample/per-taxon TSVs and Markdown report."""
    summaries, per_samples, per_taxa = [], [], []
    for prof in profiles:
        s_df, ps_df, pt_df = score_profile(
            prof,
            truth_ctx,
            truth_decoys_tsv=truth_decoys_tsv,
            min_count=min_count,
            min_prop=min_prop,
        )
        summaries.append(s_df)
        per_samples.append(ps_df)
        per_taxa.append(pt_df)

    summary_all = pd.concat(summaries, ignore_index=True) if summaries else pd.DataFrame()
    per_sample_all = pd.concat(per_samples, ignore_index=True) if per_samples else pd.DataFrame()
    per_taxon_all = pd.concat(per_taxa, ignore_index=True) if per_taxa else pd.DataFrame()

    if outdir is not None:
        od = Path(outdir)
        preserve_existing_resources = step_resources is None and (od / "step_resources.tsv").is_file()
        written_names = [
            "benchmark_summary.tsv",
            "benchmark_per_sample.tsv",
            "benchmark_per_taxon.tsv",
            "benchmark_report.md",
        ]
        if step_resources is not None or preserve_existing_resources:
            written_names.append("step_resources.tsv")
        allowed = {
            "benchmark_summary.tsv",
            "benchmark_per_sample.tsv",
            "benchmark_per_taxon.tsv",
            "benchmark_report.md",
            "step_resources.tsv",
        }
        previous = manifest.previous_artifacts(od)
        manifest.begin(od, "score-benchmark")
        with staged(od / "benchmark_summary.tsv") as tmp:
            summary_all.to_csv(tmp, sep="\t", index=False)
        with staged(od / "benchmark_per_sample.tsv") as tmp:
            per_sample_all.to_csv(tmp, sep="\t", index=False)
        with staged(od / "benchmark_per_taxon.tsv") as tmp:
            per_taxon_all.to_csv(tmp, sep="\t", index=False)
        with staged(od / "benchmark_report.md") as tmp:
            tmp.write_text(format_markdown_report(summary_all))
        if step_resources is not None:
            res_df = (
                step_resources
                if isinstance(step_resources, pd.DataFrame)
                else pd.DataFrame(
                    step_resources,
                    columns=["method", "step", "wall_s", "cpu_s", "peak_rss_mb"] if not step_resources else None,
                )
            )
            with staged(od / "step_resources.tsv") as tmp:
                res_df.to_csv(tmp, sep="\t", index=False)
        manifest.remove_stale(od, previous, written_names, allowed_names=allowed)
        manifest.seal(od, written_names, {"step": "score-benchmark"})

    return summary_all, per_sample_all, per_taxon_all


def format_markdown_report(summary_df: pd.DataFrame) -> str:
    if summary_df.empty:
        return "# Benchmark Report\n\nNo methods scored.\n"
    groups = {
        "Species calls": ["precision", "recall", "f1"],
        "Recovery": ["sequence_only_truth_taxa", "in_db_recall", "held_out_recall", "viral_divergent_recall"],
        "Input proportions": ["prop_l1", "prop_bray_curtis", "prop_spearman"],
        "Microbial composition": ["composition_l1", "composition_bray_curtis", "composition_spearman"],
        "Read counts": ["count_rel_l1", "count_bray_curtis", "excess_predicted_reads", "predicted_to_input_ratio"],
        "Assignment errors": ["held_out_sister_spillover", "held_out_false_assign_readlevel", "decoy_fpr_readlevel"],
        "Resources": ["wall_s", "peak_rss_mb"],
    }
    lines = ["# Metagenomics Benchmark Summary", "", "Full results in [benchmark_summary.tsv](benchmark_summary.tsv).", ""]
    for title, metrics in groups.items():
        keep = [m for m in metrics if m in summary_df]
        if not keep:
            continue
        lines.extend([f"## {title}", "", "| Method | Metric | Value |", "|---|---|---:|"])
        for _, row in summary_df.iterrows():
            method = str(row["method"]).replace("|", "&#124;").replace("\n", " ")
            for metric in keep:
                v = row[metric]
                value = "NA" if pd.isna(v) else f"{v:.4f}" if isinstance(v, float) else str(v)
                lines.append(f"| {method} | {metric} | {value} |")
        lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--truth", required=True, help="Path to truth.tsv")
    ap.add_argument("--truth-decoys", default=None, help="Path to truth_decoys.tsv")
    ap.add_argument("--rank", default="S")
    ap.add_argument("--min-count", type=float, default=1.0)
    ap.add_argument("--kraken2-reports", nargs="*", default=[], help="name=dir_or_file pairs for Kraken2")
    ap.add_argument("--bracken-tables", nargs="*", default=[], help="name=combined_bracken.tsv pairs")
    ap.add_argument("--metaphlan-tables", nargs="*", default=[], help="name=merged_metaphlan.tsv pairs")
    ap.add_argument("--unclassified-meta", nargs="*", default=[], help="name=outdir pairs for unclassified_meta")
    ap.add_argument("-o", "--outdir", required=True)
    args = ap.parse_args(argv)

    from . import adapters

    truth_ctx = load_truth_context(args.truth)
    profiles: list[MethodProfile] = []

    def _parse_pair(item: str) -> tuple[str, Path]:
        name, _, path = item.partition("=")
        if not path:
            raise ValueError(f"Expected NAME=PATH, got {item!r}")
        return name, Path(path)

    for item in args.kraken2_reports:
        name, p = _parse_pair(item)
        reps = {s: p / f"{s}.kreport" for s in truth_ctx.samples if (p / f"{s}.kreport").exists()}
        profiles.append(adapters.parse_kraken2_reports(reps, rank=args.rank, truth_ctx=truth_ctx, method_name=name))
    for item in args.bracken_tables:
        name, p = _parse_pair(item)
        profiles.append(adapters.parse_bracken(p, rank=args.rank, truth_ctx=truth_ctx, method_name=name))
    for item in args.metaphlan_tables:
        name, p = _parse_pair(item)
        profiles.append(adapters.parse_metaphlan4(p, rank=args.rank, truth_ctx=truth_ctx, method_name=name))
    for item in args.unclassified_meta:
        name, p = _parse_pair(item)
        profiles.append(adapters.parse_unclassified_meta(p, rank=args.rank, truth_ctx=truth_ctx, method_name=name))

    decoys_p = args.truth_decoys or (Path(args.truth).parent / "truth_decoys.tsv")
    score_multiple(
        profiles,
        truth_ctx,
        truth_decoys_tsv=decoys_p if Path(decoys_p).exists() else None,
        min_count=args.min_count,
        outdir=args.outdir,
    )
    print(f"Wrote benchmark scores to {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
