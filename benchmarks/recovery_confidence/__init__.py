"""Opt-in reporting and independent evaluation of a recovery confidence score."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from benchmarks import _provenance
from benchmarks._provenance import PROVENANCE, json_bytes, tsv
from unclassified_meta import manifest

from .evaluation import CALIBRATION, SUMMARY, evaluate
from .model import MODEL, VERSION, fit, probability, validate



def _resolve_sealed_target(path: Path) -> tuple[Path, str, bool]:
    folder, rel = manifest.resolve_artifact(path)
    if manifest.is_generated(folder):
        return folder, rel, True
    abs_p = path.absolute()
    for anc in abs_p.parents:
        if manifest.is_generated(anc):
            return anc, abs_p.relative_to(anc).as_posix(), True
    return folder, rel, False


def snapshot(path, *, required_seal=False):
    """Use the bytes actually checked against an upstream seal, including for provenance."""
    path = Path(path)
    folder, rel, in_generated = _resolve_sealed_target(path)
    rec = {}
    if required_seal or in_generated:
        for seal_name in (PROVENANCE, manifest.NAME):
            if (folder / seal_name).exists():
                rec = manifest.verify(folder, seal_name, what="recovery confidence inputs")
                if rel not in (rec.get("artifacts") or {}):
                    raise manifest.ManifestError(
                        f"{path} is not covered by the manifest {folder / seal_name}; use the sealed files "
                        f"({', '.join(sorted(rec['artifacts']))})"
                    )
                break
        else:
            rec = manifest.verify_file(path, what="recovery confidence inputs")
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if rec and digest != rec["artifacts"][rel]:
        raise ValueError(f"{path} changed while reading")
    return data, digest, rec


def publish(out, step, artifacts, record):
    _provenance.publish(out, f"recovery-confidence-{step}", artifacts, record)


def _check_rule_source(path, fields, rec):
    if rec.get("producer") == "recovery-confidence-prepare-native" and "rule_source" not in fields:
        raise ValueError(f"{path}: rerun prepare_native to record the native rule_source before fit or evaluation")


def read_tables(paths, *, check_rule_source=False):
    return _provenance.read_tables(paths, snapshot_fn=snapshot, kind="candidate table",
                                   check=_check_rule_source if check_rule_source else None)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for cmd in ("fit", "score", "evaluate"):
        args = sub.add_parser(cmd)
        args.add_argument("--table", required=True, action="append", type=Path,
                          help="fixed candidate TSV; repeat for separately prepared cohorts at the same rank")
        args.add_argument("--out", required=True, type=Path, help="dedicated output directory")
        if cmd != "fit":
            args.add_argument("--model", required=True, type=Path, help="sealed fit directory")
        if cmd == "evaluate":
            args.add_argument("--external-truth-dataset", action="append", default=[], metavar="DATASET",
                              help="prespecified external truth cohort for cross-cohort evaluation (repeatable)")
            args.add_argument("--bootstrap", default=1000, type=int)
            args.add_argument("--seed", default=104729, type=int)
    plot = sub.add_parser("plot", help="render an independent calibration table")
    plot.add_argument("--evaluation", required=True, type=Path)
    plot.add_argument("--out", required=True, type=Path)
    plot.add_argument("--nature-style", required=True, type=Path, help="path to nature_style.py")
    args = parser.parse_args(argv)
    if args.command == "plot":
        from .draw_calibration import publish_plot
        return publish_plot(args.evaluation, args.out, args.nature_style)

    headers, rows, inputs = read_tables(args.table, check_rule_source=args.command != "score")
    model = None
    provenance = dict(model=MODEL, version=VERSION, scoring_version=VERSION, numpy_version=np.__version__, input_tables=inputs)
    if len(inputs) == 1:
        provenance["table_sha256"] = inputs[0]["sha256"]
    if args.command != "fit":
        blob, model_sha, rec = snapshot(args.model / "model.json", required_seal=True)
        model = json.loads(blob)
        if (rec.get("producer") != "recovery-confidence-fit" or rec.get("model_sha256") != model_sha
                or model.get("model") != MODEL or model.get("version") not in {1, VERSION}
                or rec.get("version") != model["version"]):
            raise ValueError("unsupported model or inconsistent model provenance")
        if not set(model["features"]).issubset(headers):
            raise ValueError("input is missing evidence columns required by the fitted model")
        provenance["model_sha256"] = model_sha
        provenance["version"] = model["version"]

    groups = validate(headers, rows, model)
    if args.command == "fit":
        model = fit(headers, rows, groups)
        blob = json_bytes(model)
        provenance["model_sha256"] = hashlib.sha256(blob).hexdigest()
        artifacts = {"model.json": blob}
    elif args.command == "score":
        taxa = [r for r in rows if r["kind"] == "taxon"]
        for row, prob in zip(taxa, probability(taxa, model) if taxa else []):
            row["recovery_probability"] = float(prob)
        artifacts = {"scores.tsv": tsv([*headers, "recovery_probability"], rows)}
    else:
        comps, curve, decision = evaluate(rows, model, args.bootstrap, args.seed, args.external_truth_dataset)
        artifacts = {"comparisons.tsv": tsv(SUMMARY, comps), "calibration.tsv": tsv(CALIBRATION, curve)}
        provenance.update(bootstrap=args.bootstrap, seed=args.seed, figure2_decision=decision,
                          external_truth_datasets=sorted(set(args.external_truth_dataset)))

    weights = json.dumps([model["weights"], model["calibration_weights"]], separators=(",", ":"), allow_nan=False)
    provenance["weights_sha256"] = hashlib.sha256(weights.encode()).hexdigest()
    publish(args.out, args.command, artifacts, provenance)
