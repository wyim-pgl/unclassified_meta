"""Predeclared evidence, grouped splits, and a regularized logistic score."""
from __future__ import annotations

import math

import numpy as np


MODEL = "ridge-logistic-platt"
VERSION = 2
FEATURES = ("unique_reads", "unique_fraction", "bootstrap_cv", "identity", "breadth", "score_margin", "tail_p")
ROLES = {"train", "dev", "test", "external"}
DESIGN = ("dataset", "split", "unit_id", "sample_id", "source_genomes", "rank",
          "candidate_id", "kind", "reference_status", "truth", "rule_call", "unique_reads")
MISSING = {"", "NA"}


def feature(row, name):
    raw = row.get(name, "")
    if raw in MISSING:
        return np.nan
    v = float(raw)
    if not math.isfinite(v):
        raise ValueError(f"{name} must be finite or missing")
    if name in {"breadth", "identity", "tail_p", "unique_fraction"} and not 0 <= v <= 1:
        raise ValueError(f"{name} must be in [0,1]")
    if name == "unique_reads" and (v < 0 or not v.is_integer()):
        raise ValueError("unique_reads must be a nonnegative integer")
    if name == "bootstrap_cv" and v < 0:
        raise ValueError("bootstrap_cv must be nonnegative")
    return math.log1p(v) if name == "unique_reads" else v


def origins_declared(row):
    return all(value.strip() not in MISSING for value in row["source_genomes"].split("|"))


def group_ids(row):
    yield "sample", row["sample_id"]
    yield "unit", row["unit_id"]
    for genome in row["source_genomes"].split("|"):
        if genome.strip() not in MISSING:
            yield "genome", genome.strip()


def validate(headers, rows, model=None):
    missing = set(DESIGN) - set(headers)
    if missing:
        raise ValueError("missing design columns: " + ", ".join(sorted(missing)))
    if not rows:
        raise ValueError("candidate table is empty")
    if "recovery_probability" in headers:
        raise ValueError("input already contains recovery_probability; supply the fixed candidate table")
    ranks = {r["rank"] for r in rows}
    if len(ranks) != 1 or "" in ranks or (model and ranks != {model["rank"]}):
        raise ValueError("a benchmark must use one common, nonempty rank, matching the model")
    development_ids = {k: set(v) for k, v in model["development_ids"].items()} if model else {}
    seen = {}
    identifiers = set()
    samples = {}
    for row in rows:
        split, kind = row["split"], row["kind"]
        if any(row[k] != row[k].strip() for k in ("dataset", "rank", "candidate_id", "sample_id", "unit_id")):
            raise ValueError("identifiers must have no surrounding whitespace")
        if split not in ROLES or kind not in {"taxon", "sequence_only", "empty"}:
            raise ValueError("unknown split or candidate kind")
        if any(not row[k].strip() for k in ("dataset", "sample_id", "unit_id")):
            raise ValueError("dataset, sample_id, and unit_id are required")
        # shortcut: Zymo is recognised by dataset name and two run accessions only, so a renamed Zymo run in a
        # training split passes; check source_genomes against the kit list if Zymo-derived data are ever relabelled.
        if split != "external" and ("zymo" in row["dataset"].lower() or "prjeb29504" in row["dataset"].lower() or
                                     row["sample_id"] in {"ERR2984773", "ERR2935805"}):
            raise ValueError("Zymo is reserved for external evaluation")
        if split != "external" and not origins_declared(row):
            raise ValueError("source_genomes is required for every simulated sample")
        if row["reference_status"] not in {"held_out", "in_reference", "unknown"}:
            raise ValueError("unknown reference_status")
        if row["truth"] not in {"0", "1"} | MISSING:
            raise ValueError("truth must be 0, 1, or missing")
        if kind == "taxon":
            if row["rule_call"] not in {"0", "1"} or row["unique_reads"] in MISSING:
                raise ValueError("a taxon needs its binary rule_call and observed unique_reads")
            for name in FEATURES:
                feature(row, name)
        if bool(row["candidate_id"]) != (kind != "empty"):
            raise ValueError("supply one candidate_id per candidate and none for empty samples")
        # An empty sentinel stands alone. A taxon and a sequence-only record cannot share an ID.
        sample = row["sample_id"]
        key = (sample, row["candidate_id"])
        if key in identifiers:
            raise ValueError(f"duplicate sample-candidate: {key}")
        identifiers.add(key)
        sample_design = (row["dataset"], kind == "empty")
        if samples.setdefault(sample, sample_design) != sample_design:
            raise ValueError(f"inconsistent dataset or empty marker for {sample}")
        for group, value in group_ids(row):
            # This also keeps source-related descendants in the same bootstrap unit.
            owner = (split, row["unit_id"])
            if seen.setdefault((group, value), owner) != owner:
                raise ValueError(f"{group} {value} overlaps independent units or splits")
            if model and split in {"test", "external"} and value in development_ids[group]:
                raise ValueError(f"{group} {value} overlaps saved training/development data")
    return {group: sorted(v for (k, v), (role, _) in seen.items()
                          if k == group and role in {"train", "dev"})
            for group in ("sample", "genome", "unit")}


def sigmoid(x):
    # exp(-abs(x)) stays finite at either end of the real line.
    e = np.exp(-np.abs(x))
    return np.where(x >= 0, 1 / (1 + e), e / (1 + e))


def ridge_logit(x, y, prior):
    """Newton iterations with backtracking on summed logistic loss + L2/2 (free intercept)."""
    design = np.column_stack((np.ones(len(x)), x))
    prior = np.array(prior, dtype=float)
    beta = prior.copy()
    penalty = np.eye(len(beta))
    penalty[0, 0] = 0

    def loss(b):
        z = design @ b
        return np.logaddexp(0, (1 - 2 * y) * z).sum() + .5 * np.square(b[1:] - prior[1:]).sum()

    for _ in range(100):
        p = sigmoid(design @ beta)
        grad = design.T @ (p - y) + penalty @ (beta - prior)
        if np.max(np.abs(grad)) <= 1e-8 * max(1, len(y)):
            return beta.tolist()
        hessian = design.T @ ((p * (1 - p))[:, None] * design) + penalty
        step = np.linalg.solve(hessian, grad)
        initial_loss = loss(beta)
        for halving in range(40):
            updated = beta - step / (2 ** halving)
            if loss(updated) <= initial_loss:
                beta = updated
                break
        else:
            break
    raise ValueError("logistic fit did not converge")


def matrix(rows, names):
    return np.array([[feature(r, name) for name in names] for r in rows], dtype=float)


def transform(raw, medians, means, scales):
    return (np.where(np.isnan(raw), medians, raw) - means) / scales


def linear_predictor(x, weights):
    # Reduce across features in a fixed order for each row, including singleton strata.
    return weights[0] + np.sum(x * weights[1:], axis=1)


def probability(rows, model):
    x = transform(matrix(rows, model["features"]), model["medians"], model["means"], model["scales"])
    logits = linear_predictor(x, model["weights"])
    intercept, slope = model["calibration_weights"]
    return sigmoid(intercept + slope * logits)


def select_cutoff(scores, y, fp_budget):
    """Least stringent deterministic threshold satisfying the dev FP allowance; ties stay together."""
    order = np.argsort(-scores, kind="stable")
    ordered = scores[order]
    false_calls = np.cumsum(1 - y[order])
    ends = np.r_[ordered[:-1] != ordered[1:], True]
    eligible = ordered[ends & (false_calls <= fp_budget)]
    return float(eligible[-1]) if len(eligible) else None


def fit(headers, rows, groups):
    train, dev = ([r for r in rows if r["split"] == split and r["kind"] == "taxon"]
                  for split in ("train", "dev"))
    for name, sample in (("train", train), ("dev", dev)):
        if {r["truth"] for r in sample} != {"0", "1"}:
            raise ValueError(f"{name} needs complete labels including positives and negatives")
    names = [f for f in FEATURES if f in headers and any(r[f] not in MISSING for r in train)]
    raw = matrix(train, names)
    medians = np.nanmedian(raw, axis=0)
    filled = np.where(np.isnan(raw), medians, raw)
    means, scales = filled.mean(axis=0), filled.std(axis=0)
    scales[scales == 0] = 1
    y = np.array([int(r["truth"]) for r in train])
    weights = ridge_logit(transform(raw, medians, means, scales), y, np.zeros(len(names) + 1))
    dev_x = transform(matrix(dev, names), medians, means, scales)
    dev_y = np.array([int(r["truth"]) for r in dev])
    dev_logits = linear_predictor(dev_x, weights)
    calibration = ridge_logit(dev_logits[:, None], dev_y, [0., 1.])
    model = dict(model=MODEL, version=VERSION, rank=train[0]["rank"], features=names,
                 medians=medians.tolist(), means=means.tolist(), scales=scales.tolist(),
                 weights=weights, calibration_weights=calibration, development_ids=groups)
    budget = sum(r["rule_call"] == "1" and r["truth"] == "0" for r in dev)
    model["thresholds"] = {
        "logistic": select_cutoff(probability(dev, model), dev_y, budget),
        "unique_reads": select_cutoff(np.array([float(r["unique_reads"]) for r in dev]), dev_y, budget),
    }
    model["dev_rule_sources"] = sorted({r.get("rule_source", "provided_rule_call") for r in dev})
    model["dev_false_positives"] = budget
    model["dev_samples"] = len({r["sample_id"] for r in rows if r["split"] == "dev"})
    return model
