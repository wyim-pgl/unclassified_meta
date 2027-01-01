"""Benchmarking shallow-feature sample prioritization under fixed CPU-hour budgets."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from benchmarks import _provenance
from benchmarks._provenance import PROVENANCE, json_bytes, tsv
from unclassified_meta import manifest

from .evaluation import BUDGET_COLUMNS, DECISION_COLUMNS, DOMAIN_COLUMNS, evaluate
from .model import MODEL, VERSION, fit, predict_rate, validate


ALLOWED_OUTPUTS = frozenset(
    {
        "model.json",
        "scores.tsv",
        "budget_comparison.tsv",
        "domain_summary.tsv",
        "decision_summary.tsv",
    }
)


def snapshot(path: Path, *, required_seal: bool = False):
    """Verify upstream seal before reading and confirm bytes did not change while reading."""
    return _provenance.snapshot(path, what="sample selection inputs", required_seal=required_seal)


def weights_digest(model: dict) -> str:
    payload = json.dumps(model["weights"], separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(payload).hexdigest()


def publish(out: Path, step: str, artifacts: dict[str, bytes], record: dict) -> None:
    _provenance.publish(out, f"sample-selection-{step}", artifacts, record, allowed_names=ALLOWED_OUTPUTS)


def read_tables(paths: list[Path]):
    manifest.verify_consumed(paths, what="sample selection inputs")
    return _provenance.read_tables(paths, snapshot_fn=snapshot, kind="sample table")


def _parse_float_list(raw: str, *, flag: str) -> list[float]:
    parts = [p.strip() for p in raw.split(",") if p.strip()]
    if not parts:
        raise ValueError(f"{flag} requires at least one numeric value")
    values = [float(p) for p in parts]
    if any(not np.isfinite(v) or v <= 0.0 for v in values):
        raise ValueError(f"{flag} values must be finite and positive")
    if len(set(values)) != len(values):
        raise ValueError(f"{flag} must not contain duplicate values")
    return sorted(values)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for cmd in ("fit", "score", "evaluate"):
        p = sub.add_parser(cmd)
        p.add_argument(
            "--table",
            required=True,
            action="append",
            type=Path,
            help="paired shallow/deep sample TSV; repeat for separately prepared cohorts",
        )
        p.add_argument("--out", required=True, type=Path, help="dedicated output directory")
        if cmd != "fit":
            p.add_argument("--model", required=True, type=Path, help="sealed fit directory")
        if cmd == "evaluate":
            bgroup = p.add_mutually_exclusive_group()
            bgroup.add_argument(
                "--budgets",
                type=str,
                default=None,
                help="comma-separated CPU-hour budgets (e.g. 1.0,2.5,5.0,10.0)",
            )
            bgroup.add_argument(
                "--budget-fractions",
                type=str,
                default=None,
                help="comma-separated fractions of cohort CPU hours (default: 0.2,0.4,0.6,0.8,1.0)",
            )
            p.add_argument("--seeds", default=100, type=int, help="deterministic RNG draws for random baseline")
            p.add_argument("--seed", default=104729, type=int, help="base RNG seed for random baseline")
    args = parser.parse_args(argv)
    from unclassified_meta.io_utils import preflight
    in_paths = [*args.table]
    if args.command != "fit":
        in_paths.extend([args.model, args.model / "model.json", args.model / PROVENANCE])
    preflight(f"sample-selection-{args.command}", in_paths, owned_dirs=[args.out])

    headers, rows, inputs = read_tables(args.table)
    model = None
    provenance = dict(
        model=MODEL,
        version=VERSION,
        numpy_version=np.__version__,
        input_tables=inputs,
    )
    if len(inputs) == 1:
        provenance["table_sha256"] = inputs[0]["sha256"]

    if args.command != "fit":
        blob, model_sha, rec = snapshot(args.model / "model.json", required_seal=True)
        model = json.loads(blob)
        expected_w_sha = weights_digest(model)
        if (
            rec.get("producer") != "sample-selection-fit"
            or rec.get("model_sha256") != model_sha
            or rec.get("weights_sha256") != expected_w_sha
            or model.get("model") != MODEL
            or model.get("version") != VERSION
            or rec.get("version") != model["version"]
        ):
            raise ValueError("unsupported model or inconsistent model/weight provenance")
        provenance["model_sha256"] = model_sha

    groups = validate(headers, rows, mode=args.command, model=model)
    if args.command == "fit":
        model = fit(headers, rows, groups)
        blob = json_bytes(model)
        provenance["model_sha256"] = hashlib.sha256(blob).hexdigest()
        artifacts = {"model.json": blob}
    elif args.command == "score":
        scored_rows = [dict(r) for r in rows]
        for row, pred in zip(scored_rows, predict_rate(scored_rows, model)):
            row["predicted_recovery_per_cpu_hour"] = f"{float(pred):.8f}"
        artifacts = {"scores.tsv": tsv([*headers, "predicted_recovery_per_cpu_hour"], scored_rows)}
    else:
        budgets = _parse_float_list(args.budgets, flag="--budgets") if args.budgets is not None else None
        fractions = None
        if budgets is None:
            raw_frac = args.budget_fractions if args.budget_fractions is not None else "0.2,0.4,0.6,0.8,1.0"
            fractions = _parse_float_list(raw_frac, flag="--budget-fractions")
            if any(f > 1.0 for f in fractions):
                raise ValueError("--budget-fractions values must be in (0, 1]")
        budget_rows, domain_rows, decision_rows, overall_decision = evaluate(
            rows,
            model,
            budgets=budgets,
            budget_fractions=fractions,
            seeds=args.seeds,
            seed=args.seed,
        )
        artifacts = {
            "budget_comparison.tsv": tsv(BUDGET_COLUMNS, budget_rows),
            "domain_summary.tsv": tsv(DOMAIN_COLUMNS, domain_rows),
            "decision_summary.tsv": tsv(DECISION_COLUMNS, decision_rows),
        }
        provenance.update(
            seeds=args.seeds,
            seed=args.seed,
            budgets=budgets,
            budget_fractions=fractions,
            recommendation=overall_decision,
        )

    provenance["weights_sha256"] = weights_digest(model)
    publish(args.out, args.command, artifacts, provenance)
