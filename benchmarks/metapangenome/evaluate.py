"""Evaluate Reference Baseline vs Augmented Metapangenome crossed with LCA, EM expected, and EM+MI (Barnard-Rubin)."""
from __future__ import annotations

import csv
import io
import math
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Mapping, Sequence

import numpy as np

from unclassified_meta import da, em, manifest

from . import PROVENANCE, publish_provenance, snapshot_input, tsv_bytes
from .pangenome import GeneCluster, PangenomeCatalog, load_pangenome
from .simulate import REGIME_1, REGIME_2, REGIME_3, REGIMES, check_train_eval_independence

CATALOG_MODES = ("reference_baseline", "reference_core_only", "augmented_pangenome")
ASSIGNMENT_METHODS = ("lca", "em_expected", "em_mi")
RNA_NORM_UNADJUSTED = "rna_unadjusted"
RNA_NORM_COPY_ADJUSTED = "rna_dna_copy_adjusted"

CATALOG_CATEGORY_LABELS: Mapping[str, str] = {
    "reference_baseline": "Reference baseline",
    "reference_core_only": "Core-only baseline",
    "augmented_pangenome": "Augmented metapangenome",
    "external": "External comparator",
}
# Pseudo-depth for external profiles reported in non-count units (coverage, percent, fraction).
EXTERNAL_NONCOUNT_DEPTH = 1e6


def method_category_label(catalog: str) -> str:
    """Return canonical method category distinguishing built-in baselines from external comparators."""
    return CATALOG_CATEGORY_LABELS.get(catalog, "External comparator")


REGIME_COMPARISON_COLUMNS = (
    "regime",
    "catalog",
    "method",
    "method_category",
    "n_replicates",
    "species_l1_error",
    "species_rmse",
    "focal_species_lfc_mae",
    "absent_sister_false_reads",
    "absent_sister_false_signal",
    "signal_unit",
    "absent_sister_sz_preserved",
    "absent_sister_imputation_sz_rate",
    "lca_species_lost_reads",
    "accessory_carriage_rmse",
    "rna_unadjusted_lfc_rmse",
    "rna_copy_adjusted_lfc_rmse",
)

EXTERNAL_COUNT_UNITS: Mapping[str, str] = {
    "reads": "reads",
    "read": "reads",
    "read_count": "reads",
    "read_counts": "reads",
    "counts": "counts",
    "count": "counts",
    "fragments": "fragments",
    "fragment": "fragments",
    "fragment_count": "fragments",
    "fragment_counts": "fragments",
}

EXTERNAL_NON_COUNT_UNITS: Mapping[str, str] = {
    "relative_abundance": "relative_abundance",
    "rel_abundance": "relative_abundance",
    "proportion": "proportion",
    "fraction": "proportion",
    "coverage": "coverage",
    "species_coverage": "coverage",
    "median_marker_coverage": "coverage",
    "depth": "coverage",
    "rpkm": "rpkm",
    "tpm": "tpm",
    "cpm": "cpm",
    "fpkm": "fpkm",
}

EXTERNAL_SPECIES_VALUE_COLUMNS = (
    "reads",
    "read_counts",
    "read_count",
    "counts",
    "count",
    "fragments",
    "fragment_counts",
    "fragment_count",
    "rel_abundance",
    "relative_abundance",
    "proportion",
    "species_coverage",
    "median_marker_coverage",
    "coverage",
    "rpkm",
    "tpm",
    "cpm",
    "fpkm",
    "value",
    "signal",
    "abundance",
)

FDR_POWER_COLUMNS = (
    "regime",
    "level",
    "catalog",
    "method",
    "method_category",
    "n_hypotheses",
    "n_positive_truth",
    "n_null_truth",
    "discoveries",
    "true_discoveries",
    "false_discoveries",
    "empirical_fdr",
    "pooled_fdr",
    "power",
    "false_positive_rate",
    "matched_power_target",
    "fd_at_matched_power",
    "matched_power_status",
)

RNA_ADJUSTMENT_COLUMNS = (
    "regime",
    "catalog",
    "method",
    "method_category",
    "normalization",
    "lfc_rmse",
    "constitutive_copy_shift_fp_rate",
    "induced_power",
    "empirical_fdr",
    "pooled_fdr",
)

CASE_SUMMARY_COLUMNS = (
    "regime",
    "level",
    "feature_id",
    "method",
    "truth_status",
    "baseline_metric",
    "core_only_metric",
    "augmented_metric",
    "expected_mechanism",
    "interpretation_shift",
    "observed_conclusion",
)


def _parse_metric_float(raw: object) -> float | None:
    """Parse a formatted metric token into a finite float, or None when NA / unassessed."""
    if raw is None:
        return None
    if isinstance(raw, (int, float)):
        v = float(raw)
        return v if math.isfinite(v) else None
    s = str(raw).strip()
    if not s or s.upper() in {"NA", "NAN"}:
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def classify_case_shift(
    level: str,
    *,
    baseline_val: object,
    augmented_val: object,
    alpha: float = 0.05,
) -> tuple[str, str]:
    """Derive (interpretation_shift, observed_conclusion) dynamically from measured baseline vs augmented metrics."""
    tol = 1e-9
    fp_target = max(alpha * 2.0, 0.15)

    if level == "intra_species_gene":
        b = _parse_metric_float(baseline_val)
        a = _parse_metric_float(augmented_val)
        if b is None or a is None:
            return "not_assessed", "not_assessed: baseline or augmented power is NA"
        if abs(b) <= tol and abs(a) <= tol:
            return "no_change_both_zero", f"no_change_both_zero: baseline and augmented power are both {a:.6f}"
        if abs(a - b) <= tol:
            return "no_change", f"no_change: power remained {a:.6f}"
        if a > b + tol:
            return "improved_recovery", f"improved_recovery: power increased from {b:.6f} to {a:.6f}"
        return "regressed", f"regressed: power decreased from {b:.6f} to {a:.6f}"

    if level in {"species", "paired_rna_copy_adjustment"}:
        b = _parse_metric_float(baseline_val)
        a = _parse_metric_float(augmented_val)
        label_metric = "FPR" if level == "species" else "constitutive_FP"
        resolved_tag = (
            "resolved_false_positives" if level == "species" else "resolved_copy_confounding"
        )
        if b is None or a is None:
            return "not_assessed", f"not_assessed: baseline or augmented {label_metric} is NA"
        if abs(b) <= tol and abs(a) <= tol:
            return "no_change_both_zero", f"no_change_both_zero: baseline and augmented {label_metric} are both {a:.6f}"
        if abs(a - b) <= tol:
            return "no_change", f"no_change: {label_metric} remained {a:.6f}"
        if a > b + tol:
            return "regressed", f"regressed: {label_metric} increased from {b:.6f} to {a:.6f}"
        if a <= fp_target + tol:
            return resolved_tag, f"{resolved_tag}: {label_metric} decreased from {b:.6f} to {a:.6f}"
        return (
            "partially_reduced_false_positives",
            f"partially_reduced_false_positives: {label_metric} decreased from {b:.6f} to {a:.6f} (above {fp_target:.2f})",
        )

    if level == "structural_zero":
        if not (isinstance(baseline_val, tuple) and len(baseline_val) == 2 and isinstance(augmented_val, tuple) and len(augmented_val) == 2):
            return "not_assessed", "not_assessed: missing structural-zero metric tuple"
        b_reads = _parse_metric_float(baseline_val[0])
        b_sz = _parse_metric_float(baseline_val[1])
        a_reads = _parse_metric_float(augmented_val[0])
        a_sz = _parse_metric_float(augmented_val[1])
        if b_reads is None or b_sz is None or a_reads is None or a_sz is None:
            return "not_assessed", "not_assessed: absent-sister false_reads or sz_preserved is NA"
        if abs(b_reads) <= tol and abs(a_reads) <= tol and abs(b_sz - 1.0) <= tol and abs(a_sz - 1.0) <= tol:
            return (
                "no_change_both_zero",
                "no_change_both_zero: absent-sister false_reads=0.000000 and sz_preserved=1.000000 in both",
            )
        if abs(a_reads - b_reads) <= tol and abs(a_sz - b_sz) <= tol:
            return (
                "no_change",
                f"no_change: false_reads={a_reads:.6f} and sz_preserved={a_sz:.6f} unchanged",
            )
        if a_reads > b_reads + tol or a_sz < b_sz - tol:
            return (
                "regressed",
                f"regressed: false_reads shifted {b_reads:.6f}->{a_reads:.6f}, sz_preserved {b_sz:.6f}->{a_sz:.6f}",
            )
        if abs(a_reads) <= tol and abs(a_sz - 1.0) <= tol:
            return (
                "structural_zero_restored",
                f"structural_zero_restored: false_reads reduced {b_reads:.6f}->0.000000, sz_preserved {b_sz:.6f}->1.000000",
            )
        return (
            "partially_reduced_leakage",
            f"partially_reduced_leakage: false_reads reduced {b_reads:.6f}->{a_reads:.6f}, sz_preserved {b_sz:.6f}->{a_sz:.6f}",
        )

    raise ValueError(f"unsupported case summary level {level!r}")


def check_structural_zero_no_threshold(group_counts: Sequence[float]) -> bool:
    """Exact ANCOM-BC2 structural-zero rule: True iff group is non-empty and EVERY sample has finite count == 0.

    Never thresholds or rounds fractional EM counts,
    and never classifies empty groups or missing (NaN) measurements as structural zeros.
    """
    return bool(group_counts) and all(math.isfinite(float(c)) and float(c) == 0.0 for c in group_counts)


def _ols_two_group_fit(ctrl_vals: np.ndarray, trt_vals: np.ndarray) -> tuple[float, float, float]:
    """Two-group linear contrast (trt - ctrl) returning (estimate, pooled_se, df_complete)."""
    n0, n1 = len(ctrl_vals), len(trt_vals)
    df = float(n0 + n1 - 2)
    if n0 < 2 or n1 < 2 or df <= 0:
        return float("nan"), float("nan"), float("nan")
    est = float(np.mean(trt_vals) - np.mean(ctrl_vals))
    ss = float(np.sum((ctrl_vals - np.mean(ctrl_vals)) ** 2) + np.sum((trt_vals - np.mean(trt_vals)) ** 2))
    s2 = ss / df
    se = math.sqrt(max(s2 * (1.0 / n0 + 1.0 / n1), 1e-18))
    return est, se, df


def _load_equiv_table(raw_bytes: bytes) -> dict[tuple[str, int, str], dict[tuple[str, ...], int]]:
    """Parse equivalence-class TSV into {(regime, rep, sample_id): {candidate_tuple: reads}}."""
    out: dict[tuple[str, int, str], dict[tuple[str, ...], int]] = defaultdict(dict)
    reader = csv.DictReader(io.StringIO(raw_bytes.decode("utf-8"), newline=""), delimiter="\t")
    for row in reader:
        key = (row["regime"], int(row["replicate"]), row["sample_id"])
        cands_raw = row["candidates"].strip()
        reads = int(row["reads"])
        if reads <= 0:
            continue
        if cands_raw == "#unmapped" or not cands_raw:
            cls = ()
        else:
            cls = tuple(c for c in cands_raw.split("|") if c)
        out[key][cls] = out[key].get(cls, 0) + reads
    return out


def _quantify_sample_classes(
    classes_with_unmapped: Mapping[tuple[str, ...], int],
    catalog_mode: str,
    method: str,
    cluster_by_id: Mapping[str, GeneCluster],
    active_species: Sequence[str],
    n_imputations: int,
    rng: np.random.Generator,
) -> dict:
    """Quantify one sample's equivalence classes under (catalog_mode, method).

    Returns:
    - cluster_point: {cluster_id: float}
    - species_count_point: {species: float}  (exact unthresholded count for structural-zero & DA)
    - species_rel_point: {species: float}    (length-normalized relative abundance)
    - lca_species_lost: float                (reads lost above species rank by multi-species ambiguity)
    - cluster_draws: list[{cluster_id: float}] | None (length M for em_mi)
    - species_count_draws: list[{species: float}] | None (length M for em_mi)
    """
    mapped_classes = {k: int(n) for k, n in classes_with_unmapped.items() if k and n > 0}

    if catalog_mode == "reference_baseline":
        allowed_ids = {
            cid for cid, cl in cluster_by_id.items()
            if cl.source_type != "unclassified_contig_augmented"
        }
        # Baseline whole-genome paradigm: every reference cluster belongs to its reference species
        species_clusters = {
            sp: [
                cid for cid in allowed_ids
                if cluster_by_id[cid].assigned_species == sp
            ]
            for sp in active_species
        }
        species_lengths = {
            sp: float(sum(cluster_by_id[cid].length_bp for cid in cids))
            for sp, cids in species_clusters.items()
        }
    elif catalog_mode == "reference_core_only":
        allowed_ids = {
            cid for cid, cl in cluster_by_id.items()
            if cl.source_type != "unclassified_contig_augmented"
        }
        # Unconfounded core-only reference control: exact same core species estimator as augmented_pangenome,
        # without unclassified contig pangenome augmentation or cross-species mobile-homolog resolution
        species_clusters = {
            sp: [
                cid for cid in allowed_ids
                if cluster_by_id[cid].assigned_species == sp and cluster_by_id[cid].source_type == "reference_core"
            ]
            for sp in active_species
        }
        species_lengths = {
            sp: float(sum(cluster_by_id[cid].length_bp for cid in cids))
            for sp, cids in species_clusters.items()
        }
    elif catalog_mode == "augmented_pangenome":
        allowed_ids = set(cluster_by_id.keys())
        # Augmented metapangenome paradigm: cellular species abundance comes from species core clusters;
        # shared_across_species / species_unresolved clusters never inflate species counts
        species_clusters = {
            sp: [
                cid for cid, cl in cluster_by_id.items()
                if cl.assigned_species == sp and cl.source_type == "reference_core"
            ]
            for sp in active_species
        }
        species_lengths = {
            sp: float(sum(cluster_by_id[cid].length_bp for cid in cids))
            for sp, cids in species_clusters.items()
        }
    else:
        raise ValueError(f"unknown catalog_mode {catalog_mode!r}")

    def _effective_species_of(cid: str) -> str:
        cl = cluster_by_id[cid]
        if catalog_mode == "augmented_pangenome" and (
            cl.assigned_species == "species_unresolved" or cl.shared_across_species
        ):
            return "species_unresolved"
        return cl.assigned_species

    lca_species_lost = 0.0
    if method == "lca":
        cluster_point: dict[str, float] = {}
        species_direct: dict[str, float] = {sp: 0.0 for sp in active_species}
        for k, n in mapped_classes.items():
            if len(k) == 1:
                cluster_point[k[0]] = cluster_point.get(k[0], 0.0) + float(n)
            sp_set = {_effective_species_of(cid) for cid in k}
            if len(sp_set) > 1:
                lca_species_lost += float(n)
            else:
                only_sp = next(iter(sp_set))
                if only_sp != "species_unresolved":
                    if catalog_mode == "reference_baseline":
                        species_direct[only_sp] = species_direct.get(only_sp, 0.0) + float(n)
                    else:
                        # Augmented species cellular abundance uses core clusters
                        if all(cluster_by_id[cid].source_type == "reference_core" for cid in k):
                            species_direct[only_sp] = species_direct.get(only_sp, 0.0) + float(n)

        depths = {
            sp: (species_direct[sp] / species_lengths[sp] if species_lengths[sp] > 0 else 0.0)
            for sp in active_species
        }
        tot_d = sum(depths.values())
        species_rel = {sp: (depths[sp] / tot_d if tot_d > 0 else 0.0) for sp in active_species}
        return {
            "cluster_point": cluster_point,
            "species_count_point": species_direct,
            "species_rel_point": species_rel,
            "lca_species_lost": lca_species_lost,
            "cluster_draws": None,
            "species_count_draws": None,
        }

    fit = em.expected_counts(mapped_classes)
    if method == "em_expected":
        cluster_point = {cid: float(v) for cid, v in fit.counts.items()}
        sp_counts = {
            sp: float(sum(cluster_point.get(cid, 0.0) for cid in species_clusters[sp]))
            for sp in active_species
        }
        depths = {
            sp: (sp_counts[sp] / species_lengths[sp] if species_lengths[sp] > 0 else 0.0)
            for sp in active_species
        }
        tot_d = sum(depths.values())
        species_rel = {sp: (depths[sp] / tot_d if tot_d > 0 else 0.0) for sp in active_species}
        return {
            "cluster_point": cluster_point,
            "species_count_point": sp_counts,
            "species_rel_point": species_rel,
            "lca_species_lost": 0.0,
            "cluster_draws": None,
            "species_count_draws": None,
        }

    if method == "em_mi":
        raw_draws = em.imputations(mapped_classes, fit, m=n_imputations, rng=rng)
        cluster_draws = [{cid: float(v) for cid, v in d.items()} for d in raw_draws]
        sp_draws = [
            {
                sp: float(sum(d.get(cid, 0.0) for cid in species_clusters[sp]))
                for sp in active_species
            }
            for d in cluster_draws
        ]
        # Posterior mean point summary for continuous L1/RMSE metrics (structural zeros use exact draws!)
        all_cids = {cid for d in cluster_draws for cid in d}
        cluster_point = {
            cid: float(np.mean([d.get(cid, 0.0) for d in cluster_draws]))
            for cid in all_cids
        }
        sp_counts = {
            sp: float(np.mean([sd[sp] for sd in sp_draws]))
            for sp in active_species
        }
        depths = {
            sp: (sp_counts[sp] / species_lengths[sp] if species_lengths[sp] > 0 else 0.0)
            for sp in active_species
        }
        tot_d = sum(depths.values())
        species_rel = {sp: (depths[sp] / tot_d if tot_d > 0 else 0.0) for sp in active_species}
        return {
            "cluster_point": cluster_point,
            "species_count_point": sp_counts,
            "species_rel_point": species_rel,
            "lca_species_lost": 0.0,
            "cluster_draws": cluster_draws,
            "species_count_draws": sp_draws,
        }

    raise ValueError(f"unknown assignment method {method!r}")


def _species_table_da_fit(
    species_list: Sequence[str],
    ctrl_samples: Sequence[str],
    trt_samples: Sequence[str],
    counts_by_sample: Mapping[str, Mapping[str, float]],
    lengths_by_species: Mapping[str, float],
) -> dict[str, tuple[float, float, float, bool]]:
    """Bias-corrected log2 differential abundance fit on one complete species count table.

    Respects exact ANCOM-BC2 structural-zero rule (all(count == 0) in either group -> NaN est/se/df)
    and median-comparison compositional bias correction.
    Returns {species: (lfc, se, df, is_sz)}.
    """
    all_samples = [*ctrl_samples, *trt_samples]
    non_sz_species: list[str] = []
    sz_flags: dict[str, bool] = {}
    missing_flags: dict[str, bool] = {}
    for sp in species_list:
        c_grp = [float(counts_by_sample[s].get(sp, 0.0)) for s in ctrl_samples]
        t_grp = [float(counts_by_sample[s].get(sp, 0.0)) for s in trt_samples]
        has_missing = (not c_grp) or (not t_grp) or any(not math.isfinite(v) for v in (*c_grp, *t_grp))
        missing_flags[sp] = has_missing
        if has_missing:
            sz_flags[sp] = False
            continue
        is_sz = check_structural_zero_no_threshold(c_grp) or check_structural_zero_no_threshold(t_grp)
        sz_flags[sp] = is_sz
        if not is_sz:
            non_sz_species.append(sp)

    out: dict[str, tuple[float, float, float, bool]] = {}
    if not non_sz_species:
        for sp in species_list:
            out[sp] = (float("nan"), float("nan"), float("nan"), sz_flags[sp])
        return out

    # Sample-by-species log2 depth matrix for non-structural-zero species
    mat = np.zeros((len(non_sz_species), len(all_samples)), dtype=float)
    for i, sp in enumerate(non_sz_species):
        length_kb = max(lengths_by_species.get(sp, 1000.0) / 1000.0, 1e-6)
        for j, s in enumerate(all_samples):
            mat[i, j] = math.log2((counts_by_sample[s].get(sp, 0.0) + 0.5) / length_kb)

    # Contrast-level median compositional bias correction (LinDA / ANCOM-BC2 / MaAsLin3 median comparison):
    # center each sample by its CLR mean, fit raw OLS contrasts, subtract the median contrast across species,
    # and include leave-one-sample-out jackknife variance of the median bias estimate in total SE.
    clr = mat - mat.mean(axis=0, keepdims=True)
    n0 = len(ctrl_samples)
    n1 = len(trt_samples)
    raw_ests = np.zeros(len(non_sz_species), dtype=float)
    raw_ses = np.zeros(len(non_sz_species), dtype=float)
    raw_dfs = np.zeros(len(non_sz_species), dtype=float)
    for i in range(len(non_sz_species)):
        est, se, df = _ols_two_group_fit(clr[i, :n0], clr[i, n0:])
        raw_ests[i] = est
        raw_ses[i] = se
        raw_dfs[i] = df

    bias_hat = float(np.median(raw_ests))
    # Leave-one-sample-out jackknife variance of the median contrast across species
    jk_biases: list[float] = []
    for drop_idx in range(len(all_samples)):
        if drop_idx < n0:
            c_idx = [k for k in range(n0) if k != drop_idx]
            t_idx = list(range(n0, n0 + n1))
        else:
            c_idx = list(range(n0))
            t_idx = [k for k in range(n0, n0 + n1) if k != drop_idx]
        if c_idx and t_idx:
            jk_contrasts = clr[:, t_idx].mean(axis=1) - clr[:, c_idx].mean(axis=1)
            jk_biases.append(float(np.median(jk_contrasts)))
    n_jk = len(jk_biases)
    var_bias = (
        float(((n_jk - 1) / n_jk) * np.sum((np.asarray(jk_biases) - np.mean(jk_biases)) ** 2))
        if n_jk > 1 else 0.0
    )

    for sp in species_list:
        if missing_flags[sp]:
            out[sp] = (float("nan"), float("nan"), float("nan"), False)
        elif sz_flags[sp]:
            out[sp] = (float("nan"), float("nan"), float("nan"), True)
    for i, sp in enumerate(non_sz_species):
        est = float(raw_ests[i] - bias_hat)
        se = math.sqrt(max(raw_ses[i] ** 2 + var_bias, 1e-18))
        out[sp] = (est, se, float(raw_dfs[i]), False)
    return out


def _gene_carriage_table_fit(
    testable_clusters: Sequence[GeneCluster],
    core_clusters_by_species: Mapping[str, Sequence[GeneCluster]],
    ctrl_samples: Sequence[str],
    trt_samples: Sequence[str],
    cluster_counts_by_sample: Mapping[str, Mapping[str, float]],
) -> dict[str, tuple[float, float, float, bool]]:
    """Per-cell intra-species carriage log2 contrast: log2(gene_depth) - log2(species_core_depth)."""
    out: dict[str, tuple[float, float, float, bool]] = {}
    all_samples = [*ctrl_samples, *trt_samples]
    n0 = len(ctrl_samples)

    core_depth_log2: dict[tuple[str, str], float] = {}
    core_sz: dict[str, bool] = {}
    for sp, cores in core_clusters_by_species.items():
        tot_len = float(sum(c.length_bp for c in cores))
        c_grp = [sum(cluster_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores) for s in ctrl_samples]
        t_grp = [sum(cluster_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores) for s in trt_samples]
        core_sz[sp] = check_structural_zero_no_threshold(c_grp) or check_structural_zero_no_threshold(t_grp)
        for s in all_samples:
            c_sum = sum(cluster_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores)
            core_depth_log2[(sp, s)] = math.log2((c_sum + 0.5) / max(tot_len, 1.0))

    for cl in testable_clusters:
        cid = cl.cluster_id
        sp = cl.assigned_species
        c_grp = [cluster_counts_by_sample[s].get(cid, 0.0) for s in ctrl_samples]
        t_grp = [cluster_counts_by_sample[s].get(cid, 0.0) for s in trt_samples]
        if core_sz.get(sp, True) or check_structural_zero_no_threshold(c_grp) or check_structural_zero_no_threshold(t_grp):
            out[cid] = (float("nan"), float("nan"), float("nan"), True)
            continue
        vals = np.array([
            math.log2((cluster_counts_by_sample[s].get(cid, 0.0) + 0.5) / float(cl.length_bp))
            - core_depth_log2[(sp, s)]
            for s in all_samples
        ], dtype=float)
        est, se, df = _ols_two_group_fit(vals[:n0], vals[n0:])
        out[cid] = (est, se, df, False)
    return out


def _rna_table_fit(
    testable_clusters: Sequence[GeneCluster],
    core_clusters_by_species: Mapping[str, Sequence[GeneCluster]],
    ctrl_samples: Sequence[str],
    trt_samples: Sequence[str],
    rna_counts_by_sample: Mapping[str, Mapping[str, float]],
    dna_counts_by_sample: Mapping[str, Mapping[str, float]] | None,
) -> dict[str, tuple[float, float, float, bool]]:
    """RNA differential transcription fit, either unadjusted (dna_counts_by_sample=None) or DNA-copy-adjusted."""
    out: dict[str, tuple[float, float, float, bool]] = {}
    all_samples = [*ctrl_samples, *trt_samples]
    n0 = len(ctrl_samples)

    rna_core_log2: dict[tuple[str, str], float] = {}
    dna_core_log2: dict[tuple[str, str], float] = {}
    sp_sz: dict[str, bool] = {}

    for sp, cores in core_clusters_by_species.items():
        tot_len = max(float(sum(c.length_bp for c in cores)), 1.0)
        rc = [sum(rna_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores) for s in ctrl_samples]
        rt = [sum(rna_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores) for s in trt_samples]
        is_sz = check_structural_zero_no_threshold(rc) or check_structural_zero_no_threshold(rt)
        if dna_counts_by_sample is not None:
            dc = [sum(dna_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores) for s in ctrl_samples]
            dt = [sum(dna_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores) for s in trt_samples]
            is_sz = is_sz or check_structural_zero_no_threshold(dc) or check_structural_zero_no_threshold(dt)
        sp_sz[sp] = is_sz
        for s in all_samples:
            r_sum = sum(rna_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores)
            rna_core_log2[(sp, s)] = math.log2((r_sum + 0.5) / tot_len)
            if dna_counts_by_sample is not None:
                d_sum = sum(dna_counts_by_sample[s].get(c.cluster_id, 0.0) for c in cores)
                dna_core_log2[(sp, s)] = math.log2((d_sum + 0.5) / tot_len)

    for cl in testable_clusters:
        cid = cl.cluster_id
        sp = cl.assigned_species
        rc = [rna_counts_by_sample[s].get(cid, 0.0) for s in ctrl_samples]
        rt = [rna_counts_by_sample[s].get(cid, 0.0) for s in trt_samples]
        bad = sp_sz.get(sp, True) or check_structural_zero_no_threshold(rc) or check_structural_zero_no_threshold(rt)
        if dna_counts_by_sample is not None:
            dc = [dna_counts_by_sample[s].get(cid, 0.0) for s in ctrl_samples]
            dt = [dna_counts_by_sample[s].get(cid, 0.0) for s in trt_samples]
            bad = bad or check_structural_zero_no_threshold(dc) or check_structural_zero_no_threshold(dt)
        if bad:
            out[cid] = (float("nan"), float("nan"), float("nan"), True)
            continue
        vals = []
        for s in all_samples:
            r_gene = math.log2((rna_counts_by_sample[s].get(cid, 0.0) + 0.5) / float(cl.length_bp)) - rna_core_log2[(sp, s)]
            if dna_counts_by_sample is not None:
                d_gene = math.log2((dna_counts_by_sample[s].get(cid, 0.0) + 0.5) / float(cl.length_bp)) - dna_core_log2[(sp, s)]
                vals.append(r_gene - d_gene)
            else:
                vals.append(r_gene)
        arr = np.asarray(vals, dtype=float)
        est, se, df = _ols_two_group_fit(arr[:n0], arr[n0:])
        out[cid] = (est, se, df, False)
    return out


def _pool_or_single_test(
    feature_ids: Sequence[str],
    fits_per_imputation: Sequence[Mapping[str, tuple[float, float, float, bool]]],
    p_adjust_method: str,
) -> dict[str, dict]:
    """Compute two-sided p & BH q-values for M=1 (LCA/EM expected) or M>1 via em.rubin (Barnard-Rubin)."""
    nf = len(feature_ids)
    m = len(fits_per_imputation)
    if nf == 0:
        return {}
    if m == 1:
        single = fits_per_imputation[0]
        raw_p = np.full(nf, np.nan)
        ests = np.full(nf, np.nan)
        ses = np.full(nf, np.nan)
        sz_frac = np.zeros(nf)
        for i, fid in enumerate(feature_ids):
            est, se, df, is_sz = single[fid]
            sz_frac[i] = 1.0 if is_sz else 0.0
            if not is_sz and math.isfinite(est) and math.isfinite(se) and se > 0:
                ests[i] = est
                ses[i] = se
                raw_p[i] = em.two_sided_p(est / se, df)
        q_vals = da.p_adjust(raw_p, p_adjust_method)
        return {
            fid: {
                "lfc": float(ests[i]),
                "se": float(ses[i]),
                "p": float(raw_p[i]),
                "q": float(q_vals[i]),
                "sz_fraction": float(sz_frac[i]),
            }
            for i, fid in enumerate(feature_ids)
        }

    est_mat = np.full((nf, m), np.nan)
    se_mat = np.full((nf, m), np.nan)
    df_com = np.full(nf, np.nan)
    sz_counts = np.zeros(nf, dtype=float)
    for col, fit_map in enumerate(fits_per_imputation):
        for row_idx, fid in enumerate(feature_ids):
            est, se, df, is_sz = fit_map[fid]
            if is_sz:
                sz_counts[row_idx] += 1.0
            else:
                est_mat[row_idx, col] = est
                se_mat[row_idx, col] = se
                df_com[row_idx] = df

    pooled = em.rubin(est_mat, se_mat, df_complete=df_com)
    q_vals = da.p_adjust(pooled["p"], p_adjust_method)
    return {
        fid: {
            "lfc": float(pooled["estimate"][i]),
            "se": float(pooled["se"][i]),
            "p": float(pooled["p"][i]),
            "q": float(q_vals[i]),
            "sz_fraction": float(sz_counts[i] / m),
        }
        for i, fid in enumerate(feature_ids)
    }


def _interpolate_fd_at_matched_power(
    records: Sequence[tuple[float, int]],
    target_power: float,
) -> tuple[str, str]:
    """Interpolate expected false discoveries when sweeping ascending p-values to reach target_power.

    Ties in p-value share boundary blocks proportionally (matching recovery_confidence conventions).
    Untested / structural-zero hypotheses (NaN p) cannot be called and sit after p = 1.
    """
    n_pos = sum(1 for _, truth in records if truth == 1)
    if n_pos == 0:
        return "NA", "no_positive_truth"
    target_tp = target_power * float(n_pos)
    finite_blocks: dict[float, list[int]] = defaultdict(list)
    for p_val, truth in records:
        if math.isfinite(p_val):
            finite_blocks[float(p_val)].append(int(truth))

    cum_tp = 0.0
    cum_fp = 0.0
    for p_key in sorted(finite_blocks):
        block = finite_blocks[p_key]
        b_tp = float(sum(1 for t in block if t == 1))
        b_fp = float(sum(1 for t in block if t == 0))
        if cum_tp + b_tp >= target_tp - 1e-12:
            need = max(0.0, target_tp - cum_tp)
            frac = (need / b_tp) if b_tp > 0 else 0.0
            return f"{(cum_fp + frac * b_fp):.4f}", "reached"
        cum_tp += b_tp
        cum_fp += b_fp
    return "NA", "power_not_reached"


def _mean_per_replicate_fdp(
    calls_by_rep: Mapping[object, tuple[int, int]],
    replicate_keys: Sequence[object],
) -> float:
    """Compute empirical FDR = E_r[FDP_r] across replicates (FDP_r = V_r / R_r if R_r > 0 else 0.0)."""
    keys = list(dict.fromkeys(replicate_keys))
    if not keys:
        return 0.0
    fdps: list[float] = []
    for rk in keys:
        r_disc, r_fp = calls_by_rep.get(rk, (0, 0))
        fdps.append((float(r_fp) / float(r_disc)) if r_disc > 0 else 0.0)
    return float(np.mean(fdps))


def _summarize_hypothesis_outcomes(
    outcomes: Sequence[tuple[object, float, float, int]],
    regime: str,
    level: str,
    catalog: str,
    method: str,
    alpha: float,
    target_power: float,
    *,
    replicate_keys: Sequence[object] | None = None,
    assessed: bool = True,
) -> dict:
    """Summarize (replicate_key, p, q, truth) outcomes across replicates into one FDR/power summary row."""
    category = method_category_label(catalog)
    if not assessed:
        return {
            "regime": regime,
            "level": level,
            "catalog": catalog,
            "method": method,
            "method_category": category,
            "n_hypotheses": "NA",
            "n_positive_truth": "NA",
            "n_null_truth": "NA",
            "discoveries": "NA",
            "true_discoveries": "NA",
            "false_discoveries": "NA",
            "empirical_fdr": "NA",
            "pooled_fdr": "NA",
            "power": "NA",
            "false_positive_rate": "NA",
            "matched_power_target": f"{target_power:.2f}",
            "fd_at_matched_power": "NA",
            "matched_power_status": "not_assessed",
        }
    n_hyp = len(outcomes)
    n_pos = sum(1 for _, _, _, t in outcomes if t == 1)
    n_null = sum(1 for _, _, _, t in outcomes if t == 0)
    called = [(rk, p, q, t) for rk, p, q, t in outcomes if math.isfinite(q) and q <= alpha]
    n_disc = len(called)
    tp = sum(1 for _, _, _, t in called if t == 1)
    fp = sum(1 for _, _, _, t in called if t == 0)
    pooled_fdr_val = (float(fp) / float(n_disc)) if n_disc > 0 else 0.0

    rep_keys = list(replicate_keys) if replicate_keys is not None else [rk for rk, _, _, _ in outcomes]
    calls_by_rep: dict[object, list[int]] = {}
    for rk, _, _, t in called:
        slot = calls_by_rep.setdefault(rk, [0, 0])
        slot[0] += 1
        if t == 0:
            slot[1] += 1
    fdr_val = _mean_per_replicate_fdp(
        {rk: (vals[0], vals[1]) for rk, vals in calls_by_rep.items()},
        rep_keys,
    )

    power_str = f"{(float(tp) / float(n_pos)):.6f}" if n_pos > 0 else "NA"
    fpr_str = f"{(float(fp) / float(n_null)):.6f}" if n_null > 0 else "NA"
    fd_matched, status = _interpolate_fd_at_matched_power([(p, t) for _, p, _, t in outcomes], target_power)
    return {
        "regime": regime,
        "level": level,
        "catalog": catalog,
        "method": method,
        "method_category": category,
        "n_hypotheses": n_hyp,
        "n_positive_truth": n_pos,
        "n_null_truth": n_null,
        "discoveries": n_disc,
        "true_discoveries": tp,
        "false_discoveries": fp,
        "empirical_fdr": f"{fdr_val:.6f}",
        "pooled_fdr": f"{pooled_fdr_val:.6f}",
        "power": power_str,
        "false_positive_rate": fpr_str,
        "matched_power_target": f"{target_power:.2f}",
        "fd_at_matched_power": fd_matched,
        "matched_power_status": status,
    }


def parse_external_profiles(path: str | Path) -> tuple[str, list[dict], dict]:
    """Parse external MIDAS v3 / StrainPGC profile TSV on matching estimands.

    Accepted columns:
    - tool (optional; defaults to file stem, e.g. 'midas3' or 'strainpgc')
    - sample_id (required)
    - level / record_type ('species' or 'gene'; inferred when cluster_id is blank vs non-blank)
    - species (or species_id, required)
    - cluster_id (or gene_id, blank for species rows)
    - rel_abundance / species_coverage / median_marker_coverage (for species rows)
    - copy_number_per_cell / copy_number (for intra-species gene rows: gene_depth / species_core_depth)
    """
    fp = Path(path)
    raw, sha, _ = snapshot_input(fp)
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t")
    fields = set(reader.fieldnames or ())
    if "sample_id" not in fields or not ({"species", "species_id"} & fields):
        raise ValueError(f"{fp}: external profile requires 'sample_id' and 'species' (or 'species_id') columns")

    rows = list(reader)
    if not rows:
        raise ValueError(f"{fp}: external profile table is empty")

    tool_names = {r.get("tool", "").strip() for r in rows if r.get("tool", "").strip()}
    if len(tool_names) > 1:
        raise ValueError(f"{fp}: external profile file must contain one tool per file, got {sorted(tool_names)}")
    tool = next(iter(tool_names)) if tool_names else fp.stem

    parsed: list[dict] = []
    # Group species signals per sample in case unnormalized values were supplied instead of closed rel_abundance
    sp_cov_by_sample: dict[str, dict[str, float]] = defaultdict(dict)
    species_units_seen: set[str] = set()
    gene_rows: list[dict] = []
    gene_keys: set[tuple[str, str]] = set()

    def _parse_nonneg_or_na(raw_str: str, ctx: str) -> float:
        tok = raw_str.strip()
        if tok.upper() in {"NA", "NAN"}:
            return float("nan")
        val = float(tok)
        if math.isnan(val):
            return float("nan")
        if not math.isfinite(val) or val < 0.0:
            raise ValueError(f"{fp}: {ctx} must be a non-negative finite number or NA, got {raw_str!r}")
        return val

    def _resolve_species_unit(explicit_unit: str, col_name: str) -> str:
        if explicit_unit:
            if explicit_unit in EXTERNAL_COUNT_UNITS:
                return EXTERNAL_COUNT_UNITS[explicit_unit]
            if explicit_unit in EXTERNAL_NON_COUNT_UNITS:
                return EXTERNAL_NON_COUNT_UNITS[explicit_unit]
            raise ValueError(f"{fp}: unsupported external species unit/scale {explicit_unit!r}")
        if col_name in EXTERNAL_COUNT_UNITS:
            return EXTERNAL_COUNT_UNITS[col_name]
        if col_name in EXTERNAL_NON_COUNT_UNITS:
            return EXTERNAL_NON_COUNT_UNITS[col_name]
        raise ValueError(
            f"{fp}: generic species column {col_name!r} requires an explicit 'unit' or 'scale' column"
        )

    for r in rows:
        sid = r["sample_id"].strip()
        sp = (r.get("species") or r.get("species_id") or "").strip()
        cid = (r.get("cluster_id") or r.get("gene_id") or "").strip()
        kind = (r.get("level") or r.get("record_type") or ("gene" if cid else "species")).strip().lower()
        if kind == "species":
            val_raw = None
            matched_col = ""
            for col_cand in EXTERNAL_SPECIES_VALUE_COLUMNS:
                if r.get(col_cand) not in (None, ""):
                    val_raw = r[col_cand]
                    matched_col = col_cand
                    break
            if val_raw is None:
                raise ValueError(
                    f"{fp}: species row for ({sid}, {sp}) requires a value column "
                    f"(e.g. rel_abundance, species_coverage, reads, counts, or value+unit)"
                )
            explicit_u = (r.get("unit") or r.get("scale") or "").strip().lower()
            norm_unit = _resolve_species_unit(explicit_u, matched_col)
            species_units_seen.add(norm_unit)
            if sp in sp_cov_by_sample[sid]:
                raise ValueError(f"{fp}: duplicate species row for ({sid}, {sp})")
            sp_cov_by_sample[sid][sp] = _parse_nonneg_or_na(val_raw, f"species value for ({sid}, {sp})")
        elif kind in {"gene", "intra_species_gene"}:
            val_raw = r.get("copy_number_per_cell") if r.get("copy_number_per_cell") not in (None, "") else r.get("copy_number")
            if not cid or val_raw is None or val_raw == "":
                raise ValueError(f"{fp}: gene row for ({sid}, {sp}) requires cluster_id and copy_number_per_cell")
            # The evaluator keys gene rows by (sample, cluster); a repeat would silently overwrite.
            if (sid, cid) in gene_keys:
                raise ValueError(f"{fp}: duplicate gene row for ({sid}, {cid})")
            gene_keys.add((sid, cid))
            gene_rows.append({
                "sample_id": sid,
                "species": sp,
                "cluster_id": cid,
                "copy_number_per_cell": _parse_nonneg_or_na(val_raw, f"copy_number_per_cell for ({sid}, {cid})"),
            })
        else:
            raise ValueError(f"{fp}: unsupported external profile level {kind!r}")

    if len(species_units_seen) > 1:
        raise ValueError(f"{fp}: mixed species units/scales in one external profile file: {sorted(species_units_seen)}")
    species_unit = next(iter(species_units_seen)) if species_units_seen else "NA"
    is_count_unit = species_unit in set(EXTERNAL_COUNT_UNITS.values())

    for sid, sp_map in sp_cov_by_sample.items():
        has_na = any(not math.isfinite(v) for v in sp_map.values())
        tot = sum(sp_map.values()) if not has_na else float("nan")
        for sp, val in sp_map.items():
            rel_val = float("nan") if has_na else ((val / tot) if tot > 0 else 0.0)
            parsed.append({
                "level": "species",
                "sample_id": sid,
                "species": sp,
                "raw_value": val,
                "rel_abundance": rel_val,
                "signal_unit": species_unit,
                "is_count_unit": is_count_unit,
            })
    for gr in gene_rows:
        parsed.append({"level": "gene", **gr})

    return tool, parsed, {
        "path": str(fp),
        "sha256": sha,
        "tool": tool,
        "species_signal_unit": species_unit,
        "species_is_count_unit": is_count_unit,
    }


def _format_alpha(alpha: float) -> str:
    return f"{alpha:.2f}" if abs(alpha - round(alpha, 2)) < 1e-9 else f"{alpha:g}"


def build_decomposition_figure(
    comp_rows: Sequence[Mapping[str, str]],
    fdr_rows: Sequence[Mapping[str, str]],
    *,
    alpha: float = 0.05,
):
    """Build publication-ready 2-panel matplotlib Figure separating catalog design from assignment method."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Okabe-Ito colorblind-safe palette (Nature figure specification)
    method_colors = {
        "lca": "#E69F00",
        "em_expected": "#56B4E9",
        "em_mi": "#0072B2",
    }
    method_labels = {
        "lca": "LCA",
        "em_expected": "EM expected",
        "em_mi": "EM + MI (Barnard-Rubin)",
    }
    ext_palette = ("#009E73", "#CC79A7", "#D55E00")

    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8,
        "axes.titlesize": 8.5,
        "axes.labelsize": 8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }

    with plt.rc_context(rc):
        fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.09, 3.15), dpi=300)
        # --- Panel a: 2 x 3 decomposition of Species Relative-Abundance L1 Error across Regimes 1-3 ---
        regime_short = [
            (REGIME_1, "Regime 1\n(Accessory shift,\nfixed species)"),
            (REGIME_2, "Regime 2\n(2.5x species shift,\nfixed strains)"),
            (REGIME_3, "Regime 3\n(Absent sister Y,\n97% core homologs)"),
        ]
        comp_lookup = {(r["regime"], r["catalog"], r["method"]): r for r in comp_rows}
        x_centers = np.arange(len(regime_short), dtype=float)
        slots = [
            ("reference_baseline", "lca"),
            ("reference_baseline", "em_expected"),
            ("reference_baseline", "em_mi"),
            ("augmented_pangenome", "lca"),
            ("augmented_pangenome", "em_expected"),
            ("augmented_pangenome", "em_mi"),
        ]
        width = 0.125
        offsets = (np.arange(len(slots)) - (len(slots) - 1) / 2.0) * width

        for s_idx, (cat, meth) in enumerate(slots):
            vals = [
                float(comp_lookup[(reg, cat, meth)]["species_l1_error"])
                if (reg, cat, meth) in comp_lookup and comp_lookup[(reg, cat, meth)]["species_l1_error"] != "NA"
                else 0.0
                for reg, _ in regime_short
            ]
            is_base = cat == "reference_baseline"
            cat_lbl = "Baseline" if is_base else "Augmented"
            ax_a.bar(
                x_centers + offsets[s_idx],
                vals,
                width=width * 0.92,
                color="white" if is_base else method_colors[meth],
                edgecolor=method_colors[meth] if is_base else "#222222",
                hatch="///" if is_base else None,
                linewidth=0.8 if is_base else 0.5,
                label=f"{cat_lbl} + {method_labels[meth]}",
            )

        ax_a.set_xticks(x_centers)
        ax_a.set_xticklabels([lbl for _, lbl in regime_short])
        ax_a.set_ylabel("Species relative-abundance L1 error")
        ax_a.set_title("Species-level confounding & homologous recovery", pad=6)
        ax_a.set_ylim(bottom=0.0)
        ax_a.spines["top"].set_visible(False)
        ax_a.spines["right"].set_visible(False)
        ax_a.legend(frameon=False, loc="upper right", ncol=1, handlelength=1.4)
        ax_a.text(-0.14, 1.06, "a", transform=ax_a.transAxes, fontsize=10, fontweight="bold", va="top")

        # --- Panel b: Intra-species accessory shift Power vs Empirical FDR (all_regimes) ---
        gene_fdr_rows = [
            r for r in fdr_rows
            if r["regime"] == "all_regimes"
            and r["level"] == "intra_species_gene"
            and r["empirical_fdr"] != "NA"
            and r.get("matched_power_status") != "not_assessed"
        ]
        alpha_str = _format_alpha(alpha)
        ax_b.axvline(alpha, color="#666666", linestyle="--", linewidth=0.7, label=f"Nominal FDR ({alpha_str})")
        ext_idx = 0
        for r in gene_fdr_rows:
            cat = r["catalog"]
            meth = r["method"]
            fdr_v = float(r["empirical_fdr"])
            pow_v = float(r["power"]) if r["power"] != "NA" else 0.0
            if cat == "reference_baseline" and meth in method_colors:
                color = method_colors[meth]
                marker = "s"
                mfc = "white"
                lbl = f"Baseline + {method_labels[meth]}"
            elif cat == "reference_core_only" and meth in method_colors:
                color = method_colors[meth]
                marker = "D"
                mfc = "#E5E5E5"
                lbl = f"Core-only baseline + {method_labels[meth]}"
            elif cat == "augmented_pangenome" and meth in method_colors:
                color = method_colors[meth]
                marker = "o"
                mfc = color
                lbl = f"Augmented + {method_labels[meth]}"
            else:
                color = ext_palette[ext_idx % len(ext_palette)]
                ext_idx += 1
                marker = "^"
                mfc = color
                lbl = f"External comparator ({meth})"
            ax_b.plot(
                [fdr_v],
                [pow_v],
                marker=marker,
                markersize=6.0,
                markerfacecolor=mfc,
                markeredgecolor=color,
                markeredgewidth=1.2,
                linestyle="none",
                label=lbl,
            )

        ax_b.set_xlabel("Empirical FDR (intra-species accessory carriage)")
        ax_b.set_ylabel("Empirical power (intra-species accessory shift)")
        ax_b.set_title("Intra-species gene-content FDR vs power", pad=6)
        max_x = max([0.12, alpha + 0.03] + [float(r["empirical_fdr"]) + 0.03 for r in gene_fdr_rows])
        ax_b.set_xlim(-0.01, min(1.02, max_x))
        ax_b.set_ylim(-0.03, 1.05)
        ax_b.spines["top"].set_visible(False)
        ax_b.spines["right"].set_visible(False)
        ax_b.legend(frameon=False, loc="lower right", handletextpad=0.4)
        ax_b.text(-0.14, 1.06, "b", transform=ax_b.transAxes, fontsize=10, fontweight="bold", va="top")

        fig.tight_layout(w_pad=1.8)
        return fig


def render_decomposition_figure(
    comp_rows: Sequence[Mapping[str, str]],
    fdr_rows: Sequence[Mapping[str, str]],
    *,
    alpha: float = 0.05,
) -> tuple[bytes, bytes]:
    """Render publication-ready 2-panel decomposition figure (PNG 300 dpi + vector PDF).

    Panel a separates Reference Baseline vs Augmented Metapangenome across LCA / EM expected / EM+MI
    on species relative-abundance L1 error across the 3 regimes.
    Panel b decomposes intra-species accessory gene-shift power vs empirical FDR across the built-in
    catalog modes (including Core-only baseline) and any External comparators, marking the actual
    evaluation `alpha` nominal FDR target line.
    """
    import matplotlib.pyplot as plt

    fig = build_decomposition_figure(comp_rows, fdr_rows, alpha=alpha)
    try:
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            png_file = tmp_path / "metapangenome_decomposition.png"
            pdf_file = tmp_path / "metapangenome_decomposition.pdf"
            fig.savefig(png_file, dpi=300, bbox_inches="tight")
            fig.savefig(pdf_file, bbox_inches="tight", metadata={"CreationDate": None})
            return png_file.read_bytes(), pdf_file.read_bytes()
    finally:
        plt.close(fig)


def evaluate_regimes(
    pangenome_dir: str | Path,
    sim_dir: str | Path,
    out_dir: str | Path,
    *,
    external_profile_paths: Sequence[str | Path] = (),
    n_imputations: int = 16,
    alpha: float = 0.05,
    p_adjust_method: str = "BH",
    target_power: float = 0.80,
    seed: int = 20261210,
) -> dict:
    """Evaluate Reference Baseline vs Augmented Metapangenome x {LCA, EM expected, EM+MI} (+ external comparators)."""
    da.check_p_adjust(p_adjust_method)
    if n_imputations < 2:
        raise ValueError("n_imputations must be >= 2 for Barnard-Rubin multiple imputation")
    if not (0.0 < alpha < 1.0) or not (0.0 < target_power <= 1.0):
        raise ValueError("alpha in (0, 1) and target_power in (0, 1] are required")

    pg_folder = Path(pangenome_dir)
    sim_folder = Path(sim_dir)
    catalog = load_pangenome(pg_folder)
    _, pg_tsv_sha, _ = snapshot_input(pg_folder / "gene_clusters.tsv", required_seal=True)
    _, pg_fa_sha, _ = snapshot_input(pg_folder / "pangenome.fa", required_seal=True)

    sim_rec = manifest.verify(
        sim_folder,
        PROVENANCE,
        required=(
            "sample_truth.tsv",
            "gene_truth.tsv",
            "dna_equivalence_baseline.tsv",
            "dna_equivalence_augmented.tsv",
        ),
        what="simulated metapangenome benchmark",
    )
    if sim_rec.get("producer") != "metapangenome-simulate":
        raise ValueError(f"{sim_folder}: expected producer 'metapangenome-simulate', got {sim_rec.get('producer')!r}")
    if (
        sim_rec.get("pangenome_gene_clusters_sha256") != pg_tsv_sha
        or sim_rec.get("pangenome_fasta_sha256") != pg_fa_sha
    ):
        raise ValueError(f"{sim_folder} was simulated against a different pangenome catalog than {pg_folder}")

    st_bytes, st_sha, _ = snapshot_input(sim_folder / "sample_truth.tsv", required_seal=True)
    gt_bytes, gt_sha, _ = snapshot_input(sim_folder / "gene_truth.tsv", required_seal=True)
    db_bytes, db_sha, _ = snapshot_input(sim_folder / "dna_equivalence_baseline.tsv", required_seal=True)
    da_bytes, da_sha, _ = snapshot_input(sim_folder / "dna_equivalence_augmented.tsv", required_seal=True)

    has_rna = bool(sim_rec.get("include_rna")) and (sim_folder / "rna_equivalence_baseline.tsv").exists()
    rb_bytes, ra_bytes = b"", b""
    rb_sha, ra_sha = "", ""
    if has_rna:
        rb_bytes, rb_sha, _ = snapshot_input(sim_folder / "rna_equivalence_baseline.tsv", required_seal=True)
        ra_bytes, ra_sha, _ = snapshot_input(sim_folder / "rna_equivalence_augmented.tsv", required_seal=True)

    sample_truth_rows = list(csv.DictReader(io.StringIO(st_bytes.decode("utf-8"), newline=""), delimiter="\t"))
    gene_truth_rows = list(csv.DictReader(io.StringIO(gt_bytes.decode("utf-8"), newline=""), delimiter="\t"))

    # Strict train/eval non-overlap check on BOTH recorded provenance AND sample_truth rows!
    eval_samples = set(sim_rec.get("eval_samples", ())) | {r["sample_id"] for r in sample_truth_rows}
    eval_genomes = set(sim_rec.get("eval_source_genomes", ())) | {
        g for r in sample_truth_rows for g in r["source_genomes"].split("|") if g
    }
    check_train_eval_independence(catalog, eval_samples, eval_genomes)

    focal_sp = str(sim_rec["focal_species"])
    absent_sister = str(sim_rec["absent_sister_species"])
    cluster_by_id = {c.cluster_id: c for c in catalog.clusters}
    active_species = sorted({r["species"] for r in sample_truth_rows})
    core_clusters_by_species = {
        sp: [c for c in catalog.clusters if c.assigned_species == sp and c.source_type == "reference_core"]
        for sp in active_species
    }
    baseline_species_lengths = {
        sp: float(sum(
            c.length_bp for c in catalog.clusters
            if c.assigned_species == sp and c.source_type != "unclassified_contig_augmented"
        ))
        for sp in active_species
    }
    augmented_core_lengths = {
        sp: float(sum(c.length_bp for c in core_clusters_by_species[sp]))
        for sp in active_species
    }

    # Index sample structure and ground truth
    samples_by_reg_rep_cond: dict[tuple[str, int, str], list[str]] = defaultdict(list)
    seen_sample_order: set[tuple[str, int, str, str]] = set()
    true_rel_ab: dict[tuple[str, str], float] = {}
    true_sp_da: dict[tuple[str, str], int] = {}
    true_sp_lfc: dict[tuple[str, str], float] = {}
    reps_by_regime: dict[str, set[int]] = defaultdict(set)

    for r in sample_truth_rows:
        reg = r["regime"]
        rep = int(r["replicate"])
        sid = r["sample_id"]
        cond = r["condition"]
        sp = r["species"]
        reps_by_regime[reg].add(rep)
        if (reg, rep, cond, sid) not in seen_sample_order:
            seen_sample_order.add((reg, rep, cond, sid))
            samples_by_reg_rep_cond[(reg, rep, cond)].append(sid)
        true_rel_ab[(sid, sp)] = float(r["true_rel_abundance"])
        true_sp_da[(reg, sp)] = int(r["true_species_da"])
        true_sp_lfc[(reg, sp)] = float(r["true_species_lfc"])

    gene_truth_by_reg: dict[tuple[str, str], dict] = {}
    for r in gene_truth_rows:
        gene_truth_by_reg[(r["regime"], r["cluster_id"])] = {
            "species": r["species"],
            "source_type": r["source_type"],
            "ctrl": float(r["true_carriage_control"]),
            "trt": float(r["true_carriage_treated"]),
            "da": int(r["true_carriage_da"]),
            "lfc": float(r["true_carriage_lfc"]),
            "rna_lfc": float(r["true_rna_lfc"]),
            "rna_de": int(r["true_rna_de"]),
        }

    testable_acc_clusters = [
        c for c in catalog.clusters
        if c.source_type != "reference_core"
        and c.assigned_species not in {"species_unresolved", absent_sister}
    ]

    dna_tables = {
        "reference_baseline": _load_equiv_table(db_bytes),
        "reference_core_only": _load_equiv_table(db_bytes),
        "augmented_pangenome": _load_equiv_table(da_bytes),
    }
    rna_tables = (
        {
            "reference_baseline": _load_equiv_table(rb_bytes),
            "reference_core_only": _load_equiv_table(rb_bytes),
            "augmented_pangenome": _load_equiv_table(ra_bytes),
        }
        if has_rna
        else {}
    )

    comp_rows: list[dict] = []
    fdr_rows: list[dict] = []
    rna_summary_rows: list[dict] = []

    all_rep_keys = [
        (reg, rep)
        for reg in REGIMES
        for rep in sorted(reps_by_regime[reg])
    ]
    pooled_sp_outcomes: dict[tuple[str, str], list[tuple[tuple[str, int], float, float, int]]] = defaultdict(list)
    pooled_gene_outcomes: dict[tuple[str, str], list[tuple[tuple[str, int], float, float, int]]] = defaultdict(list)

    for cat_mode in CATALOG_MODES:
        sp_len_map = baseline_species_lengths if cat_mode == "reference_baseline" else augmented_core_lengths
        for method in ASSIGNMENT_METHODS:
            # Deterministic RNG stream per (cat_mode, method)
            combo_offset = CATALOG_MODES.index(cat_mode) * 10 + ASSIGNMENT_METHODS.index(method)
            rng = np.random.default_rng(seed + combo_offset)

            for regime in REGIMES:
                reps = sorted(reps_by_regime[regime])
                regime_rep_keys = [(regime, rep) for rep in reps]
                l1_errors: list[float] = []
                sq_errors: list[float] = []
                focal_lfc_errs: list[float] = []
                sister_false_reads: list[float] = []
                sister_sz_preserved: list[float] = []
                sister_imp_sz_rates: list[float] = []
                lca_lost_list: list[float] = []
                carriage_sq_errs: list[float] = []

                sp_outcomes: list[tuple[tuple[str, int], float, float, int]] = []
                gene_outcomes: list[tuple[tuple[str, int], float, float, int]] = []

                rna_unadj_sq_errs: list[float] = []
                rna_adj_sq_errs: list[float] = []
                rna_unadj_outcomes: list[tuple[tuple[str, int], str, float, float, int]] = []
                rna_adj_outcomes: list[tuple[tuple[str, int], str, float, float, int]] = []

                for rep in reps:
                    rep_key = (regime, rep)
                    ctrl_sids = samples_by_reg_rep_cond[(regime, rep, "control")]
                    trt_sids = samples_by_reg_rep_cond[(regime, rep, "treated")]
                    rep_sids = [*ctrl_sids, *trt_sids]

                    dna_q = {
                        sid: _quantify_sample_classes(
                            dna_tables[cat_mode].get((regime, rep, sid), {}),
                            cat_mode,
                            method,
                            cluster_by_id,
                            active_species,
                            n_imputations,
                            rng,
                        )
                        for sid in rep_sids
                    }

                    # Sample-level abundance errors & LCA losses
                    for sid in rep_sids:
                        q = dna_q[sid]
                        lca_lost_list.append(q["lca_species_lost"])
                        l1 = sum(abs(q["species_rel_point"][sp] - true_rel_ab[(sid, sp)]) for sp in active_species)
                        mse = np.mean([
                            (q["species_rel_point"][sp] - true_rel_ab[(sid, sp)]) ** 2
                            for sp in active_species
                        ])
                        l1_errors.append(float(l1))
                        sq_errors.append(float(mse))
                        sister_false_reads.append(float(q["species_count_point"][absent_sister]))

                        # Per-cell accessory carriage estimation accuracy: gene_depth / species_core_depth
                        cond_is_trt = sid in trt_sids
                        for cl in testable_acc_clusters:
                            gt = gene_truth_by_reg[(regime, cl.cluster_id)]
                            true_c = gt["trt"] if cond_is_trt else gt["ctrl"]
                            cores = core_clusters_by_species[cl.assigned_species]
                            core_len = float(sum(c.length_bp for c in cores))
                            core_cnt = sum(q["cluster_point"].get(c.cluster_id, 0.0) for c in cores)
                            core_depth = core_cnt / max(core_len, 1.0)
                            if cat_mode in ("reference_baseline", "reference_core_only") and cl.source_type == "unclassified_contig_augmented":
                                est_c = 0.0
                            else:
                                g_depth = q["cluster_point"].get(cl.cluster_id, 0.0) / float(cl.length_bp)
                                est_c = (g_depth / core_depth) if core_depth > 0 else 0.0
                            carriage_sq_errs.append((est_c - true_c) ** 2)

                    # Absent sister structural-zero preservation (ANCOM-BC2 rule: count == 0 across group)
                    if method != "em_mi":
                        sz_c = check_structural_zero_no_threshold(
                            [dna_q[s]["species_count_point"][absent_sister] for s in ctrl_sids]
                        )
                        sz_t = check_structural_zero_no_threshold(
                            [dna_q[s]["species_count_point"][absent_sister] for s in trt_sids]
                        )
                        both_sz = 1.0 if (sz_c and sz_t) else 0.0
                        sister_sz_preserved.append(both_sz)
                        sister_imp_sz_rates.append(both_sz)
                    else:
                        imp_both: list[float] = []
                        for m_idx in range(n_imputations):
                            sz_c = check_structural_zero_no_threshold(
                                [dna_q[s]["species_count_draws"][m_idx][absent_sister] for s in ctrl_sids]
                            )
                            sz_t = check_structural_zero_no_threshold(
                                [dna_q[s]["species_count_draws"][m_idx][absent_sister] for s in trt_sids]
                            )
                            imp_both.append(1.0 if (sz_c and sz_t) else 0.0)
                        rate = float(np.mean(imp_both))
                        sister_imp_sz_rates.append(rate)
                        sister_sz_preserved.append(1.0 if rate == 1.0 else 0.0)

                    # --- Species-level differential test ---
                    if method != "em_mi":
                        sp_fits = [
                            _species_table_da_fit(
                                active_species,
                                ctrl_sids,
                                trt_sids,
                                {s: dna_q[s]["species_count_point"] for s in rep_sids},
                                sp_len_map,
                            )
                        ]
                    else:
                        sp_fits = [
                            _species_table_da_fit(
                                active_species,
                                ctrl_sids,
                                trt_sids,
                                {s: dna_q[s]["species_count_draws"][m_idx] for s in rep_sids},
                                sp_len_map,
                            )
                            for m_idx in range(n_imputations)
                        ]
                    sp_res = _pool_or_single_test(active_species, sp_fits, p_adjust_method)
                    focal_est = sp_res[focal_sp]["lfc"]
                    if math.isfinite(focal_est):
                        focal_lfc_errs.append(abs(focal_est - true_sp_lfc[(regime, focal_sp)]))
                    for sp in active_species:
                        outcome = (rep_key, sp_res[sp]["p"], sp_res[sp]["q"], true_sp_da[(regime, sp)])
                        sp_outcomes.append(outcome)
                        pooled_sp_outcomes[(cat_mode, method)].append(outcome)

                    # --- Intra-species accessory gene-cluster differential carriage test ---
                    acc_ids = [c.cluster_id for c in testable_acc_clusters]
                    if method != "em_mi":
                        gene_fits = [
                            _gene_carriage_table_fit(
                                testable_acc_clusters,
                                core_clusters_by_species,
                                ctrl_sids,
                                trt_sids,
                                {s: dna_q[s]["cluster_point"] for s in rep_sids},
                            )
                        ]
                    else:
                        gene_fits = [
                            _gene_carriage_table_fit(
                                testable_acc_clusters,
                                core_clusters_by_species,
                                ctrl_sids,
                                trt_sids,
                                {s: dna_q[s]["cluster_draws"][m_idx] for s in rep_sids},
                            )
                            for m_idx in range(n_imputations)
                        ]
                    gene_res = _pool_or_single_test(acc_ids, gene_fits, p_adjust_method)
                    for cid in acc_ids:
                        truth_da = gene_truth_by_reg[(regime, cid)]["da"]
                        outcome = (rep_key, gene_res[cid]["p"], gene_res[cid]["q"], truth_da)
                        gene_outcomes.append(outcome)
                        pooled_gene_outcomes[(cat_mode, method)].append(outcome)

                    # --- Paired RNA + DNA copy-number normalization ---
                    if has_rna:
                        rna_q = {
                            sid: _quantify_sample_classes(
                                rna_tables[cat_mode].get((regime, rep, sid), {}),
                                cat_mode,
                                method,
                                cluster_by_id,
                                active_species,
                                n_imputations,
                                rng,
                            )
                            for sid in rep_sids
                        }
                        if method != "em_mi":
                            unadj_fits = [
                                _rna_table_fit(
                                    testable_acc_clusters,
                                    core_clusters_by_species,
                                    ctrl_sids,
                                    trt_sids,
                                    {s: rna_q[s]["cluster_point"] for s in rep_sids},
                                    None,
                                )
                            ]
                            adj_fits = [
                                _rna_table_fit(
                                    testable_acc_clusters,
                                    core_clusters_by_species,
                                    ctrl_sids,
                                    trt_sids,
                                    {s: rna_q[s]["cluster_point"] for s in rep_sids},
                                    {s: dna_q[s]["cluster_point"] for s in rep_sids},
                                )
                            ]
                        else:
                            unadj_fits = [
                                _rna_table_fit(
                                    testable_acc_clusters,
                                    core_clusters_by_species,
                                    ctrl_sids,
                                    trt_sids,
                                    {s: rna_q[s]["cluster_draws"][m_idx] for s in rep_sids},
                                    None,
                                )
                                for m_idx in range(n_imputations)
                            ]
                            adj_fits = [
                                _rna_table_fit(
                                    testable_acc_clusters,
                                    core_clusters_by_species,
                                    ctrl_sids,
                                    trt_sids,
                                    {s: rna_q[s]["cluster_draws"][m_idx] for s in rep_sids},
                                    {s: dna_q[s]["cluster_draws"][m_idx] for s in rep_sids},
                                )
                                for m_idx in range(n_imputations)
                            ]
                        unadj_res = _pool_or_single_test(acc_ids, unadj_fits, p_adjust_method)
                        adj_res = _pool_or_single_test(acc_ids, adj_fits, p_adjust_method)
                        for cid in acc_ids:
                            gt = gene_truth_by_reg[(regime, cid)]
                            true_rlfc = gt["rna_lfc"]
                            true_rde = gt["rna_de"]
                            u_est = unadj_res[cid]["lfc"]
                            a_est = adj_res[cid]["lfc"]
                            if math.isfinite(u_est):
                                rna_unadj_sq_errs.append((u_est - true_rlfc) ** 2)
                            elif true_rde == 1:
                                rna_unadj_sq_errs.append(true_rlfc ** 2)
                            if math.isfinite(a_est):
                                rna_adj_sq_errs.append((a_est - true_rlfc) ** 2)
                            elif true_rde == 1:
                                rna_adj_sq_errs.append(true_rlfc ** 2)
                            rna_unadj_outcomes.append((rep_key, cid, unadj_res[cid]["p"], unadj_res[cid]["q"], true_rde))
                            rna_adj_outcomes.append((rep_key, cid, adj_res[cid]["p"], adj_res[cid]["q"], true_rde))

                rna_u_rmse = f"{math.sqrt(float(np.mean(rna_unadj_sq_errs))):.6f}" if rna_unadj_sq_errs else "NA"
                rna_a_rmse = f"{math.sqrt(float(np.mean(rna_adj_sq_errs))):.6f}" if rna_adj_sq_errs else "NA"

                mean_sister_reads = f"{float(np.mean(sister_false_reads)):.6f}"
                comp_rows.append({
                    "regime": regime,
                    "catalog": cat_mode,
                    "method": method,
                    "method_category": method_category_label(cat_mode),
                    "n_replicates": len(reps),
                    "species_l1_error": f"{float(np.mean(l1_errors)):.6f}",
                    "species_rmse": f"{math.sqrt(float(np.mean(sq_errors))):.6f}",
                    "focal_species_lfc_mae": f"{float(np.mean(focal_lfc_errs)):.6f}" if focal_lfc_errs else "NA",
                    "absent_sister_false_reads": mean_sister_reads,
                    "absent_sister_false_signal": mean_sister_reads,
                    "signal_unit": "reads",
                    "absent_sister_sz_preserved": f"{float(np.mean(sister_sz_preserved)):.6f}",
                    "absent_sister_imputation_sz_rate": f"{float(np.mean(sister_imp_sz_rates)):.6f}",
                    "lca_species_lost_reads": f"{float(np.mean(lca_lost_list)):.6f}",
                    "accessory_carriage_rmse": f"{math.sqrt(float(np.mean(carriage_sq_errs))):.6f}",
                    "rna_unadjusted_lfc_rmse": rna_u_rmse,
                    "rna_copy_adjusted_lfc_rmse": rna_a_rmse,
                })

                fdr_rows.append(_summarize_hypothesis_outcomes(
                    sp_outcomes,
                    regime,
                    "species",
                    cat_mode,
                    method,
                    alpha,
                    target_power,
                    replicate_keys=regime_rep_keys,
                ))
                fdr_rows.append(_summarize_hypothesis_outcomes(
                    gene_outcomes,
                    regime,
                    "intra_species_gene",
                    cat_mode,
                    method,
                    alpha,
                    target_power,
                    replicate_keys=regime_rep_keys,
                ))

                if has_rna:
                    for norm_name, out_list, rmse_str in (
                        (RNA_NORM_UNADJUSTED, rna_unadj_outcomes, rna_u_rmse),
                        (RNA_NORM_COPY_ADJUSTED, rna_adj_outcomes, rna_a_rmse),
                    ):
                        const_shift = [
                            (p, q)
                            for _, cid, p, q, rde in out_list
                            if rde == 0 and gene_truth_by_reg[(regime, cid)]["da"] == 1
                        ]
                        # A regime without such genes has no rate: write NA, not 0 (issue #135).
                        const_fp = (
                            f"{sum(1 for _, q in const_shift if math.isfinite(q) and q <= alpha) / len(const_shift):.6f}"
                            if const_shift else "NA"
                        )
                        induced = [(p, q) for _, _, p, q, rde in out_list if rde == 1]
                        ind_pow = (
                            f"{sum(1 for _, q in induced if math.isfinite(q) and q <= alpha) / len(induced):.6f}"
                            if induced else "NA"
                        )
                        called_rna = [(rk, rde) for rk, _, _, q, rde in out_list if math.isfinite(q) and q <= alpha]
                        pooled_rna_fdr = (
                            float(sum(1 for _, rde in called_rna if rde == 0)) / len(called_rna)
                            if called_rna else 0.0
                        )
                        rna_calls_by_rep: dict[object, list[int]] = {}
                        for rk, rde in called_rna:
                            slot = rna_calls_by_rep.setdefault(rk, [0, 0])
                            slot[0] += 1
                            if rde == 0:
                                slot[1] += 1
                        emp_fdr = _mean_per_replicate_fdp(
                            {rk: (vals[0], vals[1]) for rk, vals in rna_calls_by_rep.items()},
                            regime_rep_keys,
                        )
                        rna_summary_rows.append({
                            "regime": regime,
                            "catalog": cat_mode,
                            "method": method,
                            "method_category": method_category_label(cat_mode),
                            "normalization": norm_name,
                            "lfc_rmse": rmse_str,
                            "constitutive_copy_shift_fp_rate": const_fp,
                            "induced_power": ind_pow,
                            "empirical_fdr": f"{emp_fdr:.6f}",
                            "pooled_fdr": f"{pooled_rna_fdr:.6f}",
                        })

            # Pooled all_regimes FDR/power rows (averaging FDP across all independent replicate experiments)
            fdr_rows.append(_summarize_hypothesis_outcomes(
                pooled_sp_outcomes[(cat_mode, method)],
                "all_regimes",
                "species",
                cat_mode,
                method,
                alpha,
                target_power,
                replicate_keys=all_rep_keys,
            ))
            fdr_rows.append(_summarize_hypothesis_outcomes(
                pooled_gene_outcomes[(cat_mode, method)],
                "all_regimes",
                "intra_species_gene",
                cat_mode,
                method,
                alpha,
                target_power,
                replicate_keys=all_rep_keys,
            ))

    # --- External pangenome comparator adapter (MIDAS v3 / StrainPGC TSV outputs) ---
    required_eval_samples = {r["sample_id"] for r in sample_truth_rows}
    external_input_records: list[dict] = []
    for ext_path in external_profile_paths:
        tool, ext_records, ext_rec = parse_external_profiles(ext_path)
        external_input_records.append(ext_rec)
        ext_sp_rel: dict[tuple[str, str], float] = {}
        ext_sp_raw: dict[tuple[str, str], float] = {}
        ext_gene_cn: dict[tuple[str, str], float] = {}
        sp_samples: set[str] = set()
        gene_samples: set[str] = set()
        for r in ext_records:
            if r["level"] == "species":
                sp_samples.add(r["sample_id"])
                ext_sp_rel[(r["sample_id"], r["species"])] = float(r["rel_abundance"])
                ext_sp_raw[(r["sample_id"], r["species"])] = float(r["raw_value"])
            else:
                gene_samples.add(r["sample_id"])
                ext_gene_cn[(r["sample_id"], r["cluster_id"])] = float(r["copy_number_per_cell"])

        has_ext_species = bool(sp_samples)
        has_ext_genes = bool(gene_samples)
        ext_species_unit = str(ext_rec.get("species_signal_unit", "NA")) if has_ext_species else "NA"
        ext_is_count_unit = bool(ext_rec.get("species_is_count_unit", False)) and has_ext_species
        if has_ext_species:
            missing_sp = sorted(required_eval_samples - sp_samples)
            if missing_sp:
                raise ValueError(
                    f"external profile {tool!r} is missing species rows for evaluation samples: "
                    f"{', '.join(missing_sp[:5])}"
                )
        if has_ext_genes:
            missing_gene = sorted(required_eval_samples - gene_samples)
            if missing_gene:
                raise ValueError(
                    f"external profile {tool!r} is missing gene rows for evaluation samples: "
                    f"{', '.join(missing_gene[:5])}"
                )

        ext_pooled_sp: list[tuple[tuple[str, int], float, float, int]] = []
        ext_pooled_gene: list[tuple[tuple[str, int], float, float, int]] = []
        for regime in REGIMES:
            reps = sorted(reps_by_regime[regime])
            regime_rep_keys = [(regime, rep) for rep in reps]
            l1s, sqs, lfc_errs, sis_false, sis_sz, c_sqs = [], [], [], [], [], []
            sp_out: list[tuple[tuple[str, int], float, float, int]] = []
            g_out: list[tuple[tuple[str, int], float, float, int]] = []

            for rep in reps:
                rep_key = (regime, rep)
                ctrl_sids = samples_by_reg_rep_cond[(regime, rep, "control")]
                trt_sids = samples_by_reg_rep_cond[(regime, rep, "treated")]
                rep_sids = [*ctrl_sids, *trt_sids]

                if has_ext_species:
                    for sid in rep_sids:
                        sp_rels = [ext_sp_rel.get((sid, sp), 0.0) for sp in active_species]
                        if all(math.isfinite(v) for v in sp_rels):
                            l1s.append(
                                sum(abs(sp_rels[idx] - true_rel_ab[(sid, sp)]) for idx, sp in enumerate(active_species))
                            )
                            sqs.append(float(np.mean([
                                (sp_rels[idx] - true_rel_ab[(sid, sp)]) ** 2 for idx, sp in enumerate(active_species)
                            ])))
                        sis_val = ext_sp_raw.get((sid, absent_sister), 0.0)
                        if math.isfinite(sis_val):
                            sis_false.append(sis_val)

                    c_sis = [ext_sp_raw.get((s, absent_sister), 0.0) for s in ctrl_sids]
                    t_sis = [ext_sp_raw.get((s, absent_sister), 0.0) for s in trt_sids]
                    if all(math.isfinite(v) for v in (*c_sis, *t_sis)):
                        sz_c = check_structural_zero_no_threshold(c_sis)
                        sz_t = check_structural_zero_no_threshold(t_sis)
                        sis_sz.append(1.0 if (sz_c and sz_t) else 0.0)

                    sp_fit = _species_table_da_fit(
                        active_species,
                        ctrl_sids,
                        trt_sids,
                        # Count units are fitted as reported; other units as relative abundance at one fixed
                        # depth, so the 0.5 pseudocount does not depend on the reporting unit (issue #135).
                        {s: {sp: (ext_sp_raw.get((s, sp), 0.0) if ext_is_count_unit
                                  else ext_sp_rel.get((s, sp), 0.0) * EXTERNAL_NONCOUNT_DEPTH)
                             for sp in active_species} for s in rep_sids},
                        {sp: 1000.0 for sp in active_species},
                    )
                    sp_res = _pool_or_single_test(active_species, [sp_fit], p_adjust_method)
                    if math.isfinite(sp_res[focal_sp]["lfc"]):
                        lfc_errs.append(abs(sp_res[focal_sp]["lfc"] - true_sp_lfc[(regime, focal_sp)]))
                    for sp in active_species:
                        o = (rep_key, sp_res[sp]["p"], sp_res[sp]["q"], true_sp_da[(regime, sp)])
                        sp_out.append(o)
                        ext_pooled_sp.append(o)

                if has_ext_genes:
                    for sid in rep_sids:
                        cond_is_trt = sid in trt_sids
                        for cl in testable_acc_clusters:
                            cn_val = ext_gene_cn.get((sid, cl.cluster_id), float("nan"))
                            if math.isfinite(cn_val):
                                gt = gene_truth_by_reg[(regime, cl.cluster_id)]
                                true_c = gt["trt"] if cond_is_trt else gt["ctrl"]
                                c_sqs.append((cn_val - true_c) ** 2)

                    # External per-cell copy-number contrast on log2(copy_number_per_cell + 0.01)
                    g_fit: dict[str, tuple[float, float, float, bool]] = {}
                    n0 = len(ctrl_sids)
                    for cl in testable_acc_clusters:
                        cid = cl.cluster_id
                        c_vals = [ext_gene_cn.get((s, cid), float("nan")) for s in ctrl_sids]
                        t_vals = [ext_gene_cn.get((s, cid), float("nan")) for s in trt_sids]
                        if any(not math.isfinite(v) for v in (*c_vals, *t_vals)):
                            g_fit[cid] = (float("nan"), float("nan"), float("nan"), False)
                        elif check_structural_zero_no_threshold(c_vals) or check_structural_zero_no_threshold(t_vals):
                            g_fit[cid] = (float("nan"), float("nan"), float("nan"), True)
                        else:
                            arr = np.log2(np.asarray([*c_vals, *t_vals], dtype=float) + 0.01)
                            est, se, df = _ols_two_group_fit(arr[:n0], arr[n0:])
                            g_fit[cid] = (est, se, df, False)
                    acc_ids = [c.cluster_id for c in testable_acc_clusters]
                    g_res = _pool_or_single_test(acc_ids, [g_fit], p_adjust_method)
                    for cid in acc_ids:
                        o = (rep_key, g_res[cid]["p"], g_res[cid]["q"], gene_truth_by_reg[(regime, cid)]["da"])
                        g_out.append(o)
                        ext_pooled_gene.append(o)

            ext_false_sig = f"{float(np.mean(sis_false)):.6f}" if (has_ext_species and sis_false) else "NA"
            ext_false_reads = ext_false_sig if (ext_is_count_unit and ext_false_sig != "NA") else "NA"
            comp_rows.append({
                "regime": regime,
                "catalog": "external",
                "method": tool,
                "method_category": method_category_label("external"),
                "n_replicates": len(reps),
                "species_l1_error": f"{float(np.mean(l1s)):.6f}" if (has_ext_species and l1s) else "NA",
                "species_rmse": f"{math.sqrt(float(np.mean(sqs))):.6f}" if (has_ext_species and sqs) else "NA",
                "focal_species_lfc_mae": f"{float(np.mean(lfc_errs)):.6f}" if (has_ext_species and lfc_errs) else "NA",
                "absent_sister_false_reads": ext_false_reads,
                "absent_sister_false_signal": ext_false_sig,
                "signal_unit": ext_species_unit,
                "absent_sister_sz_preserved": f"{float(np.mean(sis_sz)):.6f}" if (has_ext_species and sis_sz) else "NA",
                "absent_sister_imputation_sz_rate": f"{float(np.mean(sis_sz)):.6f}" if (has_ext_species and sis_sz) else "NA",
                "lca_species_lost_reads": "NA",
                "accessory_carriage_rmse": f"{math.sqrt(float(np.mean(c_sqs))):.6f}" if (has_ext_genes and c_sqs) else "NA",
                "rna_unadjusted_lfc_rmse": "NA",
                "rna_copy_adjusted_lfc_rmse": "NA",
            })
            fdr_rows.append(_summarize_hypothesis_outcomes(
                sp_out,
                regime,
                "species",
                "external",
                tool,
                alpha,
                target_power,
                replicate_keys=regime_rep_keys,
                assessed=has_ext_species,
            ))
            fdr_rows.append(_summarize_hypothesis_outcomes(
                g_out,
                regime,
                "intra_species_gene",
                "external",
                tool,
                alpha,
                target_power,
                replicate_keys=regime_rep_keys,
                assessed=has_ext_genes,
            ))

        fdr_rows.append(_summarize_hypothesis_outcomes(
            ext_pooled_sp,
            "all_regimes",
            "species",
            "external",
            tool,
            alpha,
            target_power,
            replicate_keys=all_rep_keys,
            assessed=has_ext_species,
        ))
        fdr_rows.append(_summarize_hypothesis_outcomes(
            ext_pooled_gene,
            "all_regimes",
            "intra_species_gene",
            "external",
            tool,
            alpha,
            target_power,
            replicate_keys=all_rep_keys,
            assessed=has_ext_genes,
        ))

    # Build case_summary.tsv comparing biological interpretation across reference_baseline, reference_core_only,
    # and augmented_pangenome (Issue #68 case summary deliverable)
    comp_idx = {(r["regime"], r["catalog"], r["method"]): r for r in comp_rows}
    fdr_idx = {(r["regime"], r["level"], r["catalog"], r["method"]): r for r in fdr_rows}
    case_rows: list[dict] = []
    for method in ("em_expected", "em_mi"):
        b1 = fdr_idx.get((REGIME_1, "species", "reference_baseline", method), {})
        c1 = fdr_idx.get((REGIME_1, "species", "reference_core_only", method), {})
        a1 = fdr_idx.get((REGIME_1, "species", "augmented_pangenome", method), {})
        b1_fpr = b1.get("false_positive_rate", "NA")
        c1_fpr = c1.get("false_positive_rate", "NA")
        a1_fpr = a1.get("false_positive_rate", "NA")
        sp_shift, sp_concl = classify_case_shift("species", baseline_val=b1_fpr, augmented_val=a1_fpr, alpha=alpha)
        case_rows.append({
            "regime": REGIME_1,
            "level": "species",
            "feature_id": focal_sp,
            "method": method,
            "truth_status": "constant_species_shifting_accessory",
            "baseline_metric": f"FPR={b1_fpr}",
            "core_only_metric": f"FPR={c1_fpr}",
            "augmented_metric": f"FPR={a1_fpr}",
            "expected_mechanism": "false_species_DA_resolved_to_intra_species_accessory_shift",
            "interpretation_shift": sp_shift,
            "observed_conclusion": sp_concl,
        })
        bg = fdr_idx.get((REGIME_1, "intra_species_gene", "reference_baseline", method), {})
        cg = fdr_idx.get((REGIME_1, "intra_species_gene", "reference_core_only", method), {})
        ag = fdr_idx.get((REGIME_1, "intra_species_gene", "augmented_pangenome", method), {})
        bg_pow = bg.get("power", "NA")
        cg_pow = cg.get("power", "NA")
        ag_pow = ag.get("power", "NA")
        g_shift, g_concl = classify_case_shift(
            "intra_species_gene",
            baseline_val=bg_pow,
            augmented_val=ag_pow,
            alpha=alpha,
        )
        case_rows.append({
            "regime": REGIME_1,
            "level": "intra_species_gene",
            "feature_id": f"{focal_sp}:accessory_panel",
            "method": method,
            "truth_status": "shifting_accessory_carriage",
            "baseline_metric": f"power={bg_pow}",
            "core_only_metric": f"power={cg_pow}",
            "augmented_metric": f"power={ag_pow}",
            "expected_mechanism": "unclassified_contig_accessory_gain_recovered",
            "interpretation_shift": g_shift,
            "observed_conclusion": g_concl,
        })
        b3 = comp_idx.get((REGIME_3, "reference_baseline", method), {})
        c3 = comp_idx.get((REGIME_3, "reference_core_only", method), {})
        a3 = comp_idx.get((REGIME_3, "augmented_pangenome", method), {})
        b3_fr = b3.get("absent_sister_false_reads", "NA")
        b3_sz = b3.get("absent_sister_sz_preserved", "NA")
        c3_fr = c3.get("absent_sister_false_reads", "NA")
        c3_sz = c3.get("absent_sister_sz_preserved", "NA")
        a3_fr = a3.get("absent_sister_false_reads", "NA")
        a3_sz = a3.get("absent_sister_sz_preserved", "NA")
        sz_shift, sz_concl = classify_case_shift(
            "structural_zero",
            baseline_val=(b3_fr, b3_sz),
            augmented_val=(a3_fr, a3_sz),
            alpha=alpha,
        )
        case_rows.append({
            "regime": REGIME_3,
            "level": "structural_zero",
            "feature_id": absent_sister,
            "method": method,
            "truth_status": "absent_sister_species_mobile_homolog",
            "baseline_metric": f"false_reads={b3_fr};sz={b3_sz}",
            "core_only_metric": f"false_reads={c3_fr};sz={c3_sz}",
            "augmented_metric": f"false_reads={a3_fr};sz={a3_sz}",
            "expected_mechanism": "mobile_homolog_leakage_absorbed_structural_zero_preserved",
            "interpretation_shift": sz_shift,
            "observed_conclusion": sz_concl,
        })
    if has_rna:
        rna_idx = {(r["regime"], r["catalog"], r["method"], r["normalization"]): r for r in rna_summary_rows}
        for method in ("em_expected", "em_mi"):
            ru = rna_idx.get((REGIME_1, "augmented_pangenome", method, RNA_NORM_UNADJUSTED), {})
            ra = rna_idx.get((REGIME_1, "augmented_pangenome", method, RNA_NORM_COPY_ADJUSTED), {})
            ru_fp = ru.get("constitutive_copy_shift_fp_rate", "NA")
            ra_fp = ra.get("constitutive_copy_shift_fp_rate", "NA")
            r_shift, r_concl = classify_case_shift(
                "paired_rna_copy_adjustment",
                baseline_val=ru_fp,
                augmented_val=ra_fp,
                alpha=alpha,
            )
            case_rows.append({
                "regime": REGIME_1,
                "level": "paired_rna_copy_adjustment",
                "feature_id": f"{focal_sp}:constitutive_accessory_transcripts",
                "method": method,
                "truth_status": "constitutive_expression_dna_copy_shift",
                "baseline_metric": f"constitutive_FP={ru_fp}",
                "core_only_metric": "NA",
                "augmented_metric": f"constitutive_FP={ra_fp}",
                "expected_mechanism": "dna_copy_driven_apparent_DE_separated_from_true_transcriptional_regulation",
                "interpretation_shift": r_shift,
                "observed_conclusion": r_concl,
            })

    png_bytes, pdf_bytes = render_decomposition_figure(comp_rows, fdr_rows, alpha=alpha)

    artifacts: dict[str, bytes] = {
        "regime_comparison.tsv": tsv_bytes(REGIME_COMPARISON_COLUMNS, comp_rows),
        "fdr_power_summary.tsv": tsv_bytes(FDR_POWER_COLUMNS, fdr_rows),
        "case_summary.tsv": tsv_bytes(CASE_SUMMARY_COLUMNS, case_rows),
        "metapangenome_decomposition.png": png_bytes,
        "metapangenome_decomposition.pdf": pdf_bytes,
    }
    if has_rna:
        artifacts["rna_copy_adjustment.tsv"] = tsv_bytes(RNA_ADJUSTMENT_COLUMNS, rna_summary_rows)

    input_paths = [
        pg_folder / "gene_clusters.tsv",
        pg_folder / "pangenome.fa",
        sim_folder / "sample_truth.tsv",
        sim_folder / "gene_truth.tsv",
        sim_folder / "dna_equivalence_baseline.tsv",
        sim_folder / "dna_equivalence_augmented.tsv",
        *[Path(p) for p in external_profile_paths],
    ]
    if has_rna:
        input_paths.extend([
            sim_folder / "rna_equivalence_baseline.tsv",
            sim_folder / "rna_equivalence_augmented.tsv",
        ])

    seen_method_pairs: list[dict] = []
    seen_pair_keys: set[tuple[str, str]] = set()
    for r in comp_rows:
        pk = (r["catalog"], r["method"])
        if pk not in seen_pair_keys:
            seen_pair_keys.add(pk)
            seen_method_pairs.append({
                "catalog": r["catalog"],
                "method": r["method"],
                "category": method_category_label(r["catalog"]),
                "is_external": r["catalog"] not in CATALOG_MODES,
            })

    record = {
        "schema_version": 1,
        "em_engine": em.engine(),
        "n_imputations": int(n_imputations),
        "alpha": float(alpha),
        "p_adjust": p_adjust_method,
        "target_power": float(target_power),
        "seed": int(seed),
        "method_categories": seen_method_pairs,
        "inputs": {
            "pangenome_gene_clusters_sha256": pg_tsv_sha,
            "pangenome_fasta_sha256": pg_fa_sha,
            "sample_truth_sha256": st_sha,
            "gene_truth_sha256": gt_sha,
            "dna_equivalence_baseline_sha256": db_sha,
            "dna_equivalence_augmented_sha256": da_sha,
            "rna_equivalence_baseline_sha256": rb_sha,
            "rna_equivalence_augmented_sha256": ra_sha,
            "external_profiles": external_input_records,
        },
    }
    return publish_provenance(out_dir, "evaluate", artifacts, record, inputs=input_paths)
