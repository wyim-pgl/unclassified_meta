"""Domain- and assay-stratified robust Mahalanobis sample QC anomaly model."""
from __future__ import annotations

from collections import defaultdict
import math

import numpy as np


MODEL = "robust-mahalanobis-lw"
VERSION = 1
TRAIN_SPLITS = ("train", "reference")
EVAL_SPLITS = ("test", "external")
ROLES = frozenset((*TRAIN_SPLITS, *EVAL_SPLITS))
MISSING = frozenset({"", "NA"})
STATUS_VALUES = frozenset({"normal", "confirmed_anomaly", "pending_review", "", "NA"})
BASE_DESIGN = ("sample_id", "unit_id", "batch_id", "domain", "assay", "split")
SCORE_COLUMNS = ("anomaly_score", "anomaly_rank_in_stratum", "top_contributing_metrics")
MIN_TRAIN_SAMPLES = 4
HUBER_CLIP = 3.5
BATCH_SHRINKAGE_KAPPA = 2.0

# (canonical_feature_name, raw_column_name, transform_kind)
METRIC_SPECS = (
    ("log_total_reads", "total_reads", "count"),
    ("logit_host_fraction", "host_fraction", "logit"),
    ("logit_rrna_fraction", "rrna_fraction", "logit"),
    ("logit_unclassified_fraction", "unclassified_fraction", "logit"),
    ("logit_unique_support_fraction", "unique_support_fraction", "logit"),
    ("duplication_rate", "duplication_rate", "fraction"),
)
SPEC_BY_CANONICAL = {canon: (raw, kind) for canon, raw, kind in METRIC_SPECS}


def _logit(p: float, eps: float = 1e-6) -> float:
    clipped = min(max(p, eps), 1.0 - eps)
    return math.log(clipped / (1.0 - clipped))


def resolve_feature_columns(headers: list[str] | tuple[str, ...]) -> dict[str, tuple[str, bool]]:
    """Map canonical feature name -> (input_column_name, needs_raw_transform)."""
    header_set = set(headers)
    resolved: dict[str, tuple[str, bool]] = {}
    for canon, raw, _ in METRIC_SPECS:
        if canon != raw and canon in header_set and raw in header_set:
            raise ValueError(f"cannot supply both {raw} and {canon} in the same table")
        if raw in header_set and canon != raw:
            resolved[canon] = (raw, True)
        elif canon in header_set:
            resolved[canon] = (canon, False)
    return resolved


def extract_metric(row: dict[str, str], canon: str, col: str, transform_raw: bool) -> float:
    raw_val = row.get(col, "")
    if raw_val in MISSING:
        return np.nan
    v = float(raw_val)
    if not math.isfinite(v):
        raise ValueError(f"{col} must be finite or missing")
    _, kind = SPEC_BY_CANONICAL[canon]
    if transform_raw:
        if kind == "count":
            if v < 0:
                raise ValueError(f"{col} must be nonnegative")
            return math.log1p(v)
        if kind == "logit":
            if not 0.0 <= v <= 1.0:
                raise ValueError(f"{col} must be in [0, 1]")
            return _logit(v)
    if kind == "fraction" and not 0.0 <= v <= 1.0:
        raise ValueError(f"{col} must be in [0, 1]")
    return v


def stratum_key(domain: str, assay: str) -> str:
    return f"{domain}\t{assay}"


def validate(headers, rows, model=None, *, require_eval_columns: bool = False):
    header_set = set(headers)
    required = set(BASE_DESIGN)
    if require_eval_columns:
        required |= {"rule_flag", "independent_qc_status"}
    missing = required - header_set
    if missing:
        raise ValueError("missing required columns: " + ", ".join(sorted(missing)))
    if not rows:
        raise ValueError("QC sample table is empty")
    already_scored = set(SCORE_COLUMNS) & header_set
    if already_scored:
        raise ValueError("input already contains scored output columns: " + ", ".join(sorted(already_scored)))

    resolved = resolve_feature_columns(headers)
    if not resolved:
        raise ValueError("table contains no recognized QC metric columns")
    if model is not None:
        missing_features = [f for f in model["features"] if f not in resolved]
        if missing_features:
            raise ValueError("input is missing QC metrics required by the fitted model: " + ", ".join(missing_features))

    saved_ids = (
        {k: set(v) for k, v in model["training_ids"].items()}
        if model is not None
        else {"sample_id": set(), "unit_id": set(), "batch_id": set()}
    )
    has_rule = "rule_flag" in header_set
    has_status = "independent_qc_status" in header_set
    active_features = model["features"] if model is not None else list(resolved)

    seen_samples: set[str] = set()
    unit_split: dict[str, str] = {}
    train_ids: dict[str, set[str]] = {"sample_id": set(), "unit_id": set(), "batch_id": set()}
    eval_ids: dict[str, set[str]] = {"sample_id": set(), "unit_id": set(), "batch_id": set()}

    for row in rows:
        for col in BASE_DESIGN:
            val = row[col]
            if val != val.strip() or not val:
                raise ValueError(f"{col} must be nonempty with no surrounding whitespace")
        split = row["split"]
        if split not in ROLES:
            raise ValueError(f"unknown split: {split}")
        if has_rule and row["rule_flag"] not in {"0", "1"}:
            raise ValueError("rule_flag must be 0 or 1")
        if has_status and row["independent_qc_status"] not in STATUS_VALUES:
            raise ValueError(f"invalid independent_qc_status: {row['independent_qc_status']}")

        sid = row["sample_id"]
        if sid in seen_samples:
            raise ValueError(f"duplicate sample_id: {sid}")
        seen_samples.add(sid)

        uid = row["unit_id"]
        if unit_split.setdefault(uid, split) != split:
            raise ValueError(f"unit_id {uid} overlaps multiple splits")

        for canon in active_features:
            col, is_raw = resolved[canon]
            extract_metric(row, canon, col, is_raw)

        if model is not None and stratum_key(row["domain"], row["assay"]) not in model["strata"]:
            raise ValueError(f"unseen (domain, assay) stratum: ({row['domain']}, {row['assay']})")

        bucket = train_ids if split in TRAIN_SPLITS else eval_ids
        bucket["sample_id"].add(sid)
        bucket["unit_id"].add(uid)
        bucket["batch_id"].add(row["batch_id"])

        if model is not None and split in EVAL_SPLITS:
            for group in ("sample_id", "unit_id", "batch_id"):
                if row[group] in saved_ids[group]:
                    raise ValueError(f"{group} {row[group]} overlaps saved training/reference data")

    for group in ("sample_id", "unit_id", "batch_id"):
        overlap = sorted(train_ids[group] & eval_ids[group])
        if overlap:
            raise ValueError(f"{group} {overlap[0]} overlaps training and held-out evaluation splits")

    return {k: sorted(v) for k, v in train_ids.items()}


def ledoit_wolf_covariance(z: np.ndarray, min_shrinkage: float = 1e-3) -> tuple[np.ndarray, float]:
    """Analytical Ledoit-Wolf shrinkage covariance toward isotropic scaled identity."""
    n, p = z.shape
    sample_cov = (z.T @ z) / max(n, 1)
    sample_cov = 0.5 * (sample_cov + sample_cov.T)
    mu = float(np.trace(sample_cov)) / p
    if mu <= 1e-12:
        return np.eye(p, dtype=float), 1.0
    target = mu * np.eye(p, dtype=float)
    delta2 = float(np.sum((sample_cov - target) ** 2)) / p
    if delta2 <= 1e-12:
        return target, 1.0
    row_norm4 = float(np.sum(np.sum(z * z, axis=1) ** 2))
    cov_norm2 = float(np.sum(sample_cov ** 2))
    beta2 = min(delta2, max(0.0, (row_norm4 - n * cov_norm2) / (n * n * p)))
    shrinkage = float(np.clip(beta2 / delta2, min_shrinkage, 1.0))
    cov = (1.0 - shrinkage) * sample_cov + shrinkage * target
    return 0.5 * (cov + cov.T), shrinkage


def _robust_scale(residuals: np.ndarray) -> np.ndarray:
    centered = residuals - np.median(residuals, axis=0)
    mad = 1.4826 * np.median(np.abs(centered), axis=0)
    fallback_sd = np.maximum(np.std(residuals, axis=0), 1e-3)
    return np.where(mad > 1e-6, mad, fallback_sd)


def fit(headers, rows, training_ids: dict[str, list[str]], *, batch_adjustment: bool = True) -> dict:
    """Fit per-(domain, assay) robust Mahalanobis reference distributions on train/reference splits only.

    Strictly blind to held-out splits ('test', 'external') and never inspects 'rule_flag'.
    Known 'confirmed_anomaly' rows in training are excluded from the clean reference estimate.
    """
    train_rows = sorted((r for r in rows if r["split"] in TRAIN_SPLITS), key=lambda r: r["sample_id"])
    if not train_rows:
        raise ValueError("fit requires train or reference rows")

    clean_candidates = [r for r in train_rows if r.get("independent_qc_status", "") != "confirmed_anomaly"]
    if not clean_candidates:
        raise ValueError("no non-anomalous training rows available to fit reference distribution")

    resolved = resolve_feature_columns(headers)
    clean_all = [
        r
        for r in clean_candidates
        if any(not math.isnan(extract_metric(r, canon, col, is_raw)) for canon, (col, is_raw) in resolved.items())
    ]
    if not clean_all:
        raise ValueError("all QC metric columns are missing in training rows")

    features = [
        canon
        for canon, (col, is_raw) in resolved.items()
        if any(not math.isnan(extract_metric(r, canon, col, is_raw)) for r in clean_all)
    ]
    if not features:
        raise ValueError("all QC metric columns are missing in training rows")

    by_stratum: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for r in clean_all:
        by_stratum[(r["domain"], r["assay"])].append(r)

    all_strata = {(r["domain"], r["assay"]) for r in train_rows}
    missing_strata = sorted(all_strata - set(by_stratum))
    if missing_strata:
        dom, asy = missing_strata[0]
        raise ValueError(f"stratum ({dom}, {asy}) has no clean training rows")

    p = len(features)
    strata_models: dict[str, dict] = {}
    for (domain, assay), s_rows in sorted(by_stratum.items()):
        if len(s_rows) < MIN_TRAIN_SAMPLES:
            raise ValueError(
                f"stratum ({domain}, {assay}) needs at least {MIN_TRAIN_SAMPLES} clean training samples, got {len(s_rows)}"
            )
        raw_mat = np.array(
            [[extract_metric(r, canon, *resolved[canon]) for canon in features] for r in s_rows],
            dtype=float,
        )
        if np.any(np.all(np.isnan(raw_mat), axis=0)):
            raise ValueError(f"stratum ({domain}, {assay}) has an entirely missing QC metric")
        col_medians = np.nanmedian(raw_mat, axis=0)
        filled = np.where(np.isnan(raw_mat), col_medians, raw_mat)

        batches = sorted({r["batch_id"] for r in s_rows})
        batch_offsets: dict[str, list[float]] = {}
        batch_counts: dict[str, int] = {}

        if batch_adjustment and len(batches) >= 2:
            batch_idx = {b: i for i, b in enumerate(batches)}
            row_b = np.array([batch_idx[r["batch_id"]] for r in s_rows], dtype=int)
            batch_meds = np.array([np.median(filled[row_b == i], axis=0) for i in range(len(batches))], dtype=float)
            counts = np.array([int(np.sum(row_b == i)) for i in range(len(batches))], dtype=float)
            mu_global = np.median(batch_meds, axis=0)
            raw_within_scale = _robust_scale(filled - batch_meds[row_b])
            raw_within_var = raw_within_scale ** 2
            raw_between_var = np.sum((batch_meds - mu_global) ** 2, axis=0) / max(len(batches) - 1, 1)
            kappa_vec = raw_within_var / np.maximum(raw_between_var, 0.25 * raw_within_var)
            weights = counts[:, None] / (counts[:, None] + kappa_vec[None, :])
            shrunk_u = weights * (batch_meds - mu_global)
            residuals = filled - (mu_global + shrunk_u[row_b])
            between_var = np.sum(shrunk_u ** 2, axis=0) / max(len(batches) - 1, 1)
            cov_between = np.diag(between_var)
            for i, b in enumerate(batches):
                batch_offsets[b] = shrunk_u[i].tolist()
                batch_counts[b] = int(counts[i])
        else:
            mu_global = np.median(filled, axis=0)
            residuals = filled - mu_global
            cov_between = np.zeros((p, p), dtype=float)
            kappa_vec = np.full(p, BATCH_SHRINKAGE_KAPPA, dtype=float)

        scale_within = _robust_scale(residuals)
        z_within = np.clip(residuals / scale_within, -HUBER_CLIP, HUBER_CLIP)
        z_within = z_within - z_within.mean(axis=0)
        cov_z, shrinkage = ledoit_wolf_covariance(z_within)
        cov_within = (scale_within[:, None] * cov_z) * scale_within[None, :]
        cov_within = 0.5 * (cov_within + cov_within.T)

        strata_models[stratum_key(domain, assay)] = dict(
            domain=domain,
            assay=assay,
            n_clean_train=len(s_rows),
            n_train_batches=len(batches),
            mu_global=mu_global.tolist(),
            scale_within=scale_within.tolist(),
            cov_within=cov_within.tolist(),
            cov_between=cov_between.tolist(),
            lw_shrinkage=shrinkage,
            kappa=kappa_vec.tolist(),
            batch_offsets=batch_offsets,
            batch_counts=batch_counts,
        )

    return dict(
        model=MODEL,
        version=VERSION,
        features=features,
        batch_adjustment=bool(batch_adjustment),
        strata=strata_models,
        training_ids=training_ids,
    )


def _format_attributions(features: list[str], z: np.ndarray, eff_z: np.ndarray) -> str:
    order = sorted(
        range(len(features)),
        key=lambda j: (-abs(float(eff_z[j])), -abs(float(z[j])), j),
    )
    significant = [j for j in order if abs(float(eff_z[j])) >= 1.0]
    chosen = significant[:3] if significant else order[: min(2, len(features))]
    parts = []
    for j in chosen:
        val = round(float(eff_z[j]), 1)
        if val == 0.0:
            val = 0.0
        parts.append(f"{features[j]}({val:+.1f}z)")
    return ";".join(parts)


def chi2_tail_z(d2: float, df: int) -> float:
    """Normal deviate of the chi-square(df) upper tail at d2 (Wilson-Hilferty), so rows with different numbers of
    observed metrics rank on one scale; larger means more extreme."""
    h = 2.0 / (9.0 * df)
    return ((d2 / df) ** (1.0 / 3.0) - (1.0 - h)) / math.sqrt(h)


def score_rows(headers, rows, model: dict) -> tuple[np.ndarray, list[int | None], list[str]]:
    """Compute row-wise Mahalanobis anomaly scores, within-stratum ranks, and metric attributions.

    The score is the Mahalanobis distance sqrt(d2); ranks use its chi-square tail for the number of observed
    metrics (`chi2_tail_z`), because d2 grows with the metric count.

    Rows where all model QC metrics are missing (0 observed features) are marked unscorable
    (score = NaN, rank = None, attribution = '') rather than imputed to the reference center.
    """
    resolved = resolve_feature_columns(headers)
    features: list[str] = model["features"]
    scores = np.empty(len(rows), dtype=float)
    tails = np.full(len(rows), np.nan)
    attributions: list[str] = []

    for idx, row in enumerate(rows):
        raw_vals = [extract_metric(row, canon, *resolved[canon]) for canon in features]
        obs_idx = [j for j, v in enumerate(raw_vals) if not math.isnan(v)]
        if not obs_idx:
            scores[idx] = np.nan
            attributions.append("")
            continue

        s = model["strata"][stratum_key(row["domain"], row["assay"])]
        mu_global = np.array(s["mu_global"], dtype=float)
        cov_within = np.array(s["cov_within"], dtype=float)
        cov_between = np.array(s["cov_between"], dtype=float)
        batch_id = row["batch_id"]
        if model.get("batch_adjustment", True) and batch_id in s["batch_offsets"]:
            offset = np.array(s["batch_offsets"][batch_id], dtype=float)
            n_b = float(s["batch_counts"][batch_id])
            kappa = np.asarray(s["kappa"], dtype=float)
            r_b = np.sqrt(kappa / (n_b + kappa))
            scaled_between = np.outer(r_b, r_b) * cov_between
        else:
            offset = np.zeros_like(mu_global)
            scaled_between = cov_between

        x_obs = np.array([raw_vals[j] for j in obs_idx], dtype=float)
        center_obs = (mu_global + offset)[obs_idx]
        delta = x_obs - center_obs
        cov_full = cov_within + scaled_between
        cov = cov_full[np.ix_(obs_idx, obs_idx)]
        marginal_sd = np.sqrt(np.maximum(np.diag(cov), 1e-12))
        z = delta / marginal_sd
        corr = cov / np.outer(marginal_sd, marginal_sd)
        corr = 0.5 * (corr + corr.T)
        np.fill_diagonal(corr, 1.0)

        q = np.linalg.solve(corr, z)
        d2 = max(0.0, float(np.dot(z, q)))
        scores[idx] = math.sqrt(d2)
        tails[idx] = chi2_tail_z(d2, len(obs_idx))

        contrib_sq = np.maximum(0.0, z * q)
        signs = np.where(z >= 0.0, 1.0, -1.0)
        eff_z = signs * np.sqrt(contrib_sq)
        obs_features = [features[j] for j in obs_idx]
        attributions.append(_format_attributions(obs_features, z, eff_z))

    ranks: list[int | None] = [None] * len(rows)
    groups: dict[tuple[str, str, str], list[int]] = defaultdict(list)
    for idx, row in enumerate(rows):
        if not math.isnan(float(scores[idx])):
            groups[(row["split"], row["domain"], row["assay"])].append(idx)
    for indices in groups.values():
        ordered = sorted(indices, key=lambda i: (-float(tails[i]), rows[i]["sample_id"]))
        for rank, i in enumerate(ordered, start=1):
            ranks[i] = rank

    return scores, ranks, attributions
