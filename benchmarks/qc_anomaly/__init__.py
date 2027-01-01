"""Opt-in multivariate sample QC anomaly ranking and non-circular evaluation."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from benchmarks import _provenance
from benchmarks._provenance import PROVENANCE, json_bytes, tsv
from unclassified_meta import manifest

from .evaluation import BUDGET_COLUMNS, STRATUM_COLUMNS, evaluate, parse_review_budgets
from .model import MODEL, SCORE_COLUMNS, VERSION, fit, score_rows, validate


ALLOWED_ARTIFACTS = frozenset(
    {"model.json", "qc_scores.tsv", "review_budget_comparison.tsv", "stratum_summary.tsv"}
)


def snapshot(path: Path, *, required_seal: bool = False):
    """Read bytes checked against any upstream generation seal."""
    return _provenance.snapshot(path, what="QC anomaly inputs", required_seal=required_seal)


def covariance_digest(model: dict) -> str:
    payload = [
        (
            key,
            s["mu_global"],
            s["cov_within"],
            s["cov_between"],
            sorted(s["batch_offsets"].items()),
        )
        for key, s in sorted(model["strata"].items())
    ]
    serialized = json.dumps(payload, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()


def publish(out: Path, step: str, artifacts: dict[str, bytes], record: dict) -> None:
    _provenance.publish(out, f"qc-anomaly-{step}", artifacts, record, allowed_names=ALLOWED_ARTIFACTS)


def read_tables(paths: list[Path]):
    manifest.verify_consumed(paths, what="QC anomaly input tables")
    return _provenance.read_tables(paths, snapshot_fn=snapshot, kind="QC table", reorder=True)


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for cmd in ("fit", "score", "evaluate"):
        p = sub.add_parser(cmd)
        p.add_argument(
            "--table",
            required=True,
            action="append",
            type=Path,
            help="sample QC TSV; repeat for separately prepared cohorts with the same schema",
        )
        p.add_argument("--out", required=True, type=Path, help="dedicated output directory")
        if cmd == "fit":
            p.add_argument(
                "--no-batch-adjustment",
                action="store_true",
                help="disable multi-batch random-intercept centering in training",
            )
        else:
            p.add_argument("--model", required=True, type=Path, help="sealed fit directory")
        if cmd == "evaluate":
            p.add_argument(
                "--review-budgets",
                default="5,10,20",
                help="comma-separated top-K human review budgets (default: 5,10,20)",
            )
    args = parser.parse_args(argv)
    from unclassified_meta.io_utils import preflight
    in_paths = [*args.table]
    if args.command != "fit":
        in_paths.extend([args.model, args.model / "model.json", args.model / PROVENANCE])
    preflight(f"qc-anomaly-{args.command}", in_paths, owned_dirs=[args.out])

    headers, rows, inputs = read_tables(args.table)
    model = None
    provenance: dict = dict(
        model=MODEL,
        version=VERSION,
        numpy_version=np.__version__,
        input_tables=inputs,
    )
    if len(inputs) == 1:
        provenance["table_sha256"] = inputs[0]["sha256"]

    if args.command != "fit":
        manifest.verify_consumed([args.model / "model.json"], what="fitted QC anomaly model")
        blob, model_sha, rec = snapshot(args.model / "model.json", required_seal=True)
        model = json.loads(blob)
        cov_sha = covariance_digest(model)
        if (
            rec.get("producer") != "qc-anomaly-fit"
            or rec.get("model_sha256") != model_sha
            or rec.get("covariance_sha256") != cov_sha
            or model.get("model") != MODEL
            or model.get("version") != VERSION
            or rec.get("version") != model["version"]
        ):
            raise ValueError("unsupported QC anomaly model or inconsistent model provenance")
        provenance["model_sha256"] = model_sha

    training_ids = validate(
        headers,
        rows,
        model,
        require_eval_columns=(args.command == "evaluate"),
    )

    if args.command == "fit":
        model = fit(
            headers,
            rows,
            training_ids,
            batch_adjustment=not args.no_batch_adjustment,
        )
        blob = json_bytes(model)
        provenance["model_sha256"] = hashlib.sha256(blob).hexdigest()
        artifacts = {"model.json": blob}
    elif args.command == "score":
        scores, ranks, attributions = score_rows(headers, rows, model)
        scored_rows = []
        for row, sc, rk, attr in zip(rows, scores, ranks, attributions):
            out_row = dict(row)
            if np.isnan(sc):
                out_row["anomaly_score"] = "NA"
                out_row["anomaly_rank_in_stratum"] = "NA"
                out_row["top_contributing_metrics"] = ""
            else:
                out_row["anomaly_score"] = f"{float(sc):.6f}"
                out_row["anomaly_rank_in_stratum"] = str(rk)
                out_row["top_contributing_metrics"] = attr
            scored_rows.append(out_row)
        artifacts = {"qc_scores.tsv": tsv([*headers, *SCORE_COLUMNS], scored_rows)}
    else:
        budgets = parse_review_budgets(args.review_budgets)
        budget_rows, stratum_rows, overall_rec = evaluate(headers, rows, model, review_budgets=budgets)
        artifacts = {
            "review_budget_comparison.tsv": tsv(BUDGET_COLUMNS, budget_rows),
            "stratum_summary.tsv": tsv(STRATUM_COLUMNS, stratum_rows),
        }
        provenance.update(
            review_budgets=list(budgets),
            overall_recommendation=overall_rec,
        )

    cov_sha = covariance_digest(model)
    provenance["covariance_sha256"] = cov_sha
    provenance["weights_sha256"] = cov_sha
    publish(args.out, args.command, artifacts, provenance)
