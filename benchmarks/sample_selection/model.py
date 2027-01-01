"""Shallow-only features, biological unit split isolation, and log1p Ridge rate regression."""
from __future__ import annotations

import math

import numpy as np


MODEL = "ridge-log1p-rate"
VERSION = 1
IDENTITY = ("dataset", "domain", "split", "unit_id", "sample_id")
REQUIRED_SHALLOW = (
    "shallow_read_depth",
    "unclassified_fraction",
    "duplication_rate",
    "unique_support_fraction",
)
OPTIONAL_SHALLOW = ("shallow_assembled_fraction", "kmer_diversity")
FEATURES = (*REQUIRED_SHALLOW, *OPTIONAL_SHALLOW)
DEEP_COLUMNS = ("additional_cpu_hours", "true_additional_taxa", "supported_novel_candidates", "candidate_ids")
ROLES = {"train", "dev", "test", "external"}
MISSING = {"", "NA"}
ALPHAS = (0.01, 0.1, 1.0, 10.0, 100.0)


def shallow_feature(row, name):
    raw = row.get(name, "")
    if raw in MISSING:
        if name in REQUIRED_SHALLOW:
            raise ValueError(f"{name} is required for every sample")
        return np.nan
    v = float(raw)
    if not math.isfinite(v):
        raise ValueError(f"{name} must be finite")
    if name == "shallow_read_depth":
        if v <= 0:
            raise ValueError("shallow_read_depth must be positive")
        return math.log1p(v)
    if name in {"unclassified_fraction", "duplication_rate", "unique_support_fraction", "shallow_assembled_fraction"}:
        if not 0.0 <= v <= 1.0:
            raise ValueError(f"{name} must be in [0,1]")
        return v
    if name == "kmer_diversity":
        if v < 0.0:
            raise ValueError("kmer_diversity must be nonnegative")
        return v
    raise ValueError(f"forbidden or unknown feature column: {name}")


def parse_nonneg_int(raw, name, *, allow_missing=False):
    if raw in MISSING:
        if allow_missing:
            return None
        raise ValueError(f"{name} is required")
    v = float(raw)
    if not math.isfinite(v) or v < 0 or not v.is_integer():
        raise ValueError(f"{name} must be a nonnegative integer")
    return int(v)


def parse_cpu_hours(raw):
    if raw in MISSING:
        raise ValueError("additional_cpu_hours is required")
    v = float(raw)
    if not math.isfinite(v) or v <= 0.0:
        raise ValueError("additional_cpu_hours must be positive")
    return v


def parse_candidate_ids(raw):
    """Return None when candidate_ids is NA (untracked), frozenset() when empty, or frozenset of IDs."""
    if raw == "NA":
        return None
    if raw == "":
        return frozenset()
    parts = raw.split("|")
    cleaned = []
    for tok in parts:
        if not tok or tok != tok.strip() or tok == "NA":
            raise ValueError(f"malformed candidate_ids token in {raw!r}")
        cleaned.append(tok)
    return frozenset(cleaned)


def validate(headers, rows, *, mode, model=None):
    required = set(IDENTITY) | set(REQUIRED_SHALLOW)
    if mode in {"fit", "evaluate"}:
        required |= {"additional_cpu_hours", "true_additional_taxa", "supported_novel_candidates"}
    missing = required - set(headers)
    if missing:
        raise ValueError("missing required columns: " + ", ".join(sorted(missing)))
    if not rows:
        raise ValueError("sample table is empty")
    if "predicted_recovery_per_cpu_hour" in headers:
        raise ValueError("input already contains predicted_recovery_per_cpu_hour; supply the unscored sample table")
    if model is not None:
        bad_features = set(model.get("features", ())) - set(FEATURES)
        if bad_features:
            raise ValueError("model contains non-shallow features: " + ", ".join(sorted(bad_features)))
        if not set(model["features"]).issubset(headers):
            raise ValueError("input is missing shallow feature columns required by the fitted model")

    dev_units = set(model["development_ids"]["unit"]) if model else set()
    dev_samples = set(model["development_ids"]["sample"]) if model else set()
    seen_samples = set()
    unit_splits = {}

    for row in rows:
        for col in IDENTITY:
            if row[col] != row[col].strip() or not row[col]:
                raise ValueError(f"{col} must be nonempty without surrounding whitespace")
        split = row["split"]
        if split not in ROLES:
            raise ValueError(f"unknown split: {split}")
        sample_id = row["sample_id"]
        unit_id = row["unit_id"]
        if sample_id in seen_samples:
            raise ValueError(f"duplicate sample_id: {sample_id}")
        seen_samples.add(sample_id)

        if unit_splits.setdefault(unit_id, split) != split:
            raise ValueError(f"unit_id {unit_id} spans multiple splits ({unit_splits[unit_id]} vs {split})")
        if model and split in {"test", "external"}:
            if unit_id in dev_units:
                raise ValueError(f"unit_id {unit_id} overlaps saved train/dev data")
            if sample_id in dev_samples:
                raise ValueError(f"sample_id {sample_id} overlaps saved train/dev data")

        for fname in FEATURES:
            if fname in headers:
                shallow_feature(row, fname)

        if mode in {"fit", "evaluate"} or "additional_cpu_hours" in headers and row["additional_cpu_hours"] not in MISSING:
            parse_cpu_hours(row["additional_cpu_hours"])
        if mode in {"fit", "evaluate"} or "true_additional_taxa" in headers:
            parse_nonneg_int(row.get("true_additional_taxa", ""), "true_additional_taxa", allow_missing=True)
        if mode in {"fit", "evaluate"}:
            parse_nonneg_int(
                row["supported_novel_candidates"],
                "supported_novel_candidates",
                allow_missing=(mode == "fit"),
            )
        elif "supported_novel_candidates" in headers and row["supported_novel_candidates"] not in MISSING:
            parse_nonneg_int(row["supported_novel_candidates"], "supported_novel_candidates", allow_missing=False)
        if "candidate_ids" in headers:
            parse_candidate_ids(row["candidate_ids"])

    return {
        "unit": sorted(u for u, sp in unit_splits.items() if sp in {"train", "dev"}),
        "sample": sorted(r["sample_id"] for r in rows if r["split"] in {"train", "dev"}),
    }


def matrix(rows, names):
    return np.array([[shallow_feature(r, name) for name in names] for r in rows], dtype=float)


def transform(raw, medians, means, scales):
    return (np.where(np.isnan(raw), medians, raw) - means) / scales


def fit_ridge(x, z, alpha):
    design = np.column_stack((np.ones(len(x)), x))
    penalty = np.eye(design.shape[1]) * float(alpha)
    penalty[0, 0] = 0.0
    lhs = design.T @ design + penalty
    rhs = design.T @ z
    return np.linalg.solve(lhs, rhs)


def predict_log1p(x, weights):
    w = np.asarray(weights, dtype=float)
    return w[0] + np.sum(x * w[1:], axis=1)


def predict_rate(rows, model):
    if not rows:
        return np.empty(0, dtype=float)
    x = transform(
        matrix(rows, model["features"]),
        np.asarray(model["medians"], dtype=float),
        np.asarray(model["means"], dtype=float),
        np.asarray(model["scales"], dtype=float),
    )
    z_hat = np.clip(predict_log1p(x, model["weights"]), -20.0, 20.0)
    return np.maximum(0.0, np.expm1(z_hat))


def _target_log1p_rate(rows, split_name):
    rates = []
    for r in rows:
        taxa = parse_nonneg_int(r["true_additional_taxa"], "true_additional_taxa", allow_missing=True)
        if taxa is None:
            raise ValueError(f"{split_name} rows require labeled integer true_additional_taxa")
        cpu = parse_cpu_hours(r["additional_cpu_hours"])
        rates.append(taxa / cpu)
    return np.log1p(np.asarray(rates, dtype=float))


def fit(headers, rows, groups):
    train = sorted((r for r in rows if r["split"] == "train"), key=lambda r: r["sample_id"])
    dev = sorted((r for r in rows if r["split"] == "dev"), key=lambda r: r["sample_id"])
    if len(train) < 2 or len(dev) < 1:
        raise ValueError("fit requires at least 2 train rows and 1 dev row")

    z_train = _target_log1p_rate(train, "train")
    z_dev = _target_log1p_rate(dev, "dev")

    names = [f for f in FEATURES if f in headers and any(r[f] not in MISSING for r in train)]
    raw_train = matrix(train, names)
    medians = np.nanmedian(raw_train, axis=0)
    filled = np.where(np.isnan(raw_train), medians, raw_train)
    means = filled.mean(axis=0)
    scales = filled.std(axis=0)
    scales[scales == 0.0] = 1.0

    x_train = transform(raw_train, medians, means, scales)
    x_dev = transform(matrix(dev, names), medians, means, scales)

    best_alpha = None
    best_mse = None
    best_weights = None
    dev_curve = {}
    # Iterate from strongest to weakest regularization so ties prefer stronger shrinkage.
    for alpha in sorted(ALPHAS, reverse=True):
        w = fit_ridge(x_train, z_train, alpha)
        pred_dev = predict_log1p(x_dev, w)
        mse = float(np.mean(np.square(pred_dev - z_dev)))
        dev_curve[str(alpha)] = mse
        if best_mse is None or mse < best_mse - 1e-12:
            best_mse = mse
            best_alpha = float(alpha)
            best_weights = w

    return dict(
        model=MODEL,
        version=VERSION,
        target="log1p(true_additional_taxa / additional_cpu_hours)",
        features=names,
        alpha=best_alpha,
        alpha_grid=list(ALPHAS),
        dev_log1p_mse=best_mse,
        dev_alpha_mse=dev_curve,
        medians=medians.tolist(),
        means=means.tolist(),
        scales=scales.tolist(),
        weights=best_weights.tolist(),
        development_ids=groups,
        n_train=len(train),
        n_dev=len(dev),
    )
