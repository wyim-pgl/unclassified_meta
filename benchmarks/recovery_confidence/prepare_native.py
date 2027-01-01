"""Freeze new per-sample recovery candidates from a sealed taxa table and its matched unclassified-read merge."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import sys
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from itertools import dropwhile
from pathlib import Path
from typing import NamedTuple

import pandas as pd

from unclassified_meta import manifest, panel
from unclassified_meta.io_utils import preflight
from unclassified_meta.robustness import taxa_assignment_support
from unclassified_meta.taxa import DECIMALS, TAXA_CLASS_ARTIFACT

from . import publish, snapshot, tsv
from .model import DESIGN, MISSING, validate

TABLES = ("counts.tsv", "unique_counts.tsv", "features.tsv")
SAMPLE_FIELDS = ("dataset", "split", "unit_id", "sample_id", "source_genomes")
COLUMNS = (*DESIGN, "count", "baseline_count", "unique_fraction", "bootstrap_cv", "assignment_confidence", "rule_source")


def read_tsv(data, path, required=(), *, rule_comments=False):
    lines = io.StringIO(data.decode("utf-8-sig"), newline="")
    if rule_comments:
        lines = dropwhile(lambda line: line.startswith("#"), lines)
    reader = csv.DictReader(lines, delimiter="\t")
    fields = reader.fieldnames or []
    if not fields or "" in fields or len(set(fields)) != len(fields) or set(required) - set(fields):
        raise ValueError(f"{path}: invalid header; required columns {', '.join(required)}")
    rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"{path}: malformed TSV row")
    return fields, rows


def index_rows(rows, *keys):
    indexed = {}
    for row in rows:
        values = tuple(row[k] for k in keys)
        key = values[0] if len(values) == 1 else values
        if any(not value.strip() for value in values) or key in indexed:
            raise ValueError(f"blank or duplicate key {key} for {keys}")
        indexed[key] = row
    return indexed


def generation(folder, files, step):
    """Bind the seal digest and each consumed byte string to a single verified generation."""
    path = folder / manifest.NAME
    raw = path.read_bytes()
    rec = manifest.verify(folder, required=files, what=step)
    if json.loads(raw) != rec or rec.get("step") != step:
        raise ValueError(f"{folder}: expected a consistent {step} generation")
    tables = {}
    for name in files:
        data = (folder / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != rec["artifacts"][name]:
            raise ValueError(f"{folder / name} changed after verification")
        tables[name] = data
    return rec, hashlib.sha256(raw).hexdigest(), tables


def number(value, name):
    try:
        result = Decimal(value)
    except (ValueError, InvalidOperation):
        raise ValueError(f"{name}: expected a finite nonnegative number, got {value!r}") from None
    if not result.is_finite() or result < 0:
        raise ValueError(f"{name}: expected a finite nonnegative number, got {value!r}")
    return result


class NativeTables(NamedTuple):
    samples: list
    counts: dict
    unique: dict
    features: dict


def native_rows(folder, blobs, merged):
    counts_header, counts_rows = read_tsv(blobs["counts.tsv"], folder / "counts.tsv", ["feature_id"])
    unique_header, unique_rows = read_tsv(blobs["unique_counts.tsv"], folder / "unique_counts.tsv", ["feature_id"])
    samples = [name for name in counts_header if name != "feature_id"]
    if not samples or set(unique_header) != set(counts_header):
        raise ValueError(f"{folder}: sample IDs of counts and unique counts differ")
    required = ["feature_id", "identity_class", "rank", "namespace", "accession"]
    if merged:
        required.append("source")
    _, feature_rows = read_tsv(blobs["features.tsv"], folder / "features.tsv", required)
    counts, unique, features = (index_rows(rows, "feature_id") for rows in (counts_rows, unique_rows, feature_rows))
    if counts.keys() != unique.keys() or counts.keys() != features.keys():
        raise ValueError(f"{folder}: feature IDs differ among counts, unique counts and features")
    return NativeTables(samples, counts, unique, features)


def taxon_row(row, rank, namespace, merged):
    if merged and row["source"] == "panel":
        return False  # A panel-only feature has not been projected into this rank and namespace.
    if ((merged and row["source"] != "background") or row["rank"] != rank or row["namespace"] != namespace
            or row["identity_class"] != "taxon" or not row["accession"]
            or row["feature_id"] != f"{namespace}|{row['accession']}|{rank}"):
        raise ValueError(f"{row['feature_id']}: invalid rank-projected feature for {namespace} at {rank}")
    return True


def legacy_classes_match(rec, base, merged):
    """Use the parent seals of this merge to check both class digests written by the older bootstrap."""
    inputs = rec.get("inputs_sha256", {})
    taxa_sha = base["artifacts"].get(TAXA_CLASS_ARTIFACT)
    panel_sha = inputs.get("panel_equivalence_classes.tsv")
    if not taxa_sha or inputs.get("taxa_equivalence_classes.tsv") != taxa_sha or not panel_sha:
        return False
    # A legacy producer accepted --panel-quant overrides. Check the seal at the location it
    # actually used, which also binds the EM/ledger policy used to interpret these classes.
    panel_dir = rec.get("panel_quant")
    if not panel_dir:
        return False
    path = Path(panel_dir) / "provenance.json"
    if not path.is_file():
        return False
    raw = path.read_bytes()
    return (hashlib.sha256(raw).hexdigest() == merged.get("panel_provenance_sha256")
            and json.loads(raw)["artifacts"].get(panel.CLASS_ARTIFACTS[0]) == panel_sha)


def native_evidence(folder, base, merged_rec, merged_sha, samples, feature_ids):
    fn = "em_bootstrap_abundance.tsv"
    support = "assignment_support.tsv"
    rec, digest, blobs = generation(folder, [fn, support], "taxa-uncertainty")
    inputs = rec.get("inputs_sha256", {})
    if (rec.get("merged") is not True or rec.get("reads_scope") != "unclassified"
            or rec.get("rank") != merged_rec["taxa_rank"] or rec.get("namespace") != merged_rec["taxa_namespace"]
            or set(rec.get("samples", [])) != set(samples)
            or any(inputs.get(f) != merged_rec["artifacts"][f] for f in ("counts.tsv", "features.tsv"))):
        raise ValueError(f"{folder}: bootstrap evidence does not match the merged generation")
    if "merged_manifest_sha256" in rec:
        matched = rec["merged_manifest_sha256"] == merged_sha
    else:
        matched = legacy_classes_match(rec, base, merged_rec)
    if not matched:
        raise ValueError(f"{folder}: bootstrap origin does not match the merge; rerun taxa-uncertainty on this merge")

    _, records = read_tsv(blobs[support], folder / support, ["feature_id", "assignment_confidence"], rule_comments=True)
    confidence = {fid: row["assignment_confidence"] for fid, row in index_rows(records, "feature_id").items()}
    if confidence.keys() != feature_ids.keys() or set(confidence.values()) - {"low", "moderate", "high"}:
        raise ValueError(f"{folder}: incomplete or invalid native assignment confidence")
    _, rows = read_tsv(blobs[fn], folder / fn, ["sample", "feature_id", "boot_cv"])
    indexed = index_rows(rows, "sample", "feature_id")
    allowed_samples = set(samples)
    if (len(indexed) != len(samples) * len(feature_ids)
            or any(s not in allowed_samples or fid not in feature_ids for s, fid in indexed)):
        raise ValueError(f"{folder}: bootstrap rows do not cover the same samples and features")
    result = {}
    for key, row in indexed.items():
        raw = row["boot_cv"]
        if raw not in MISSING:
            value = float(number(raw, "boot_cv"))
            if not math.isfinite(value):
                raise ValueError("boot_cv must be finite")
            result[key] = value
    return result, confidence, digest


def count_only_support(joint, cohorts):
    """Run da-robustness's native rule on each complete cohort, including samples below the candidate threshold."""
    if not joint.features:
        return {}
    primary, unique = (pd.DataFrame.from_dict(table, orient="index")[joint.samples].apply(pd.to_numeric)
                       for table in (joint.counts, joint.unique))
    features = pd.DataFrame(joint.features.values())
    result = {}
    for group, samples in cohorts.items():
        support = taxa_assignment_support(primary, unique, features, samples)
        result[group] = dict(zip(support["feature_id"], support["assignment_confidence"]))
    return result


def prepare(args):
    sources = [args.baseline, args.merged, args.design, args.truth, args.uncertainty]
    preflight("prepare-native", sources, owned_dirs=[args.out])
    minimum = number(args.min_count, "min-count")
    if minimum <= 0:
        raise ValueError("min-count must be positive")
    base, base_sha, base_data = generation(args.baseline, TABLES, "taxa-table")
    merged, merged_sha, merged_data = generation(args.merged, TABLES, "taxa-table --merge-panel")
    rank, namespace = base.get("rank"), base.get("namespace")
    if (not rank or not namespace or merged.get("reads_scope") != "unclassified"
            or merged.get("taxa_manifest_sha256") != base_sha or merged.get("taxa_rank") != rank
            or merged.get("taxa_namespace") != namespace):
        raise ValueError("the merge must record this baseline manifest, rank, namespace and unclassified reads_scope")

    background = native_rows(args.baseline, base_data, False)
    joint = native_rows(args.merged, merged_data, True)
    samples = background.samples
    if set(samples) != set(joint.samples) or not background.counts.keys() <= joint.counts.keys():
        raise ValueError("the baseline and merged tables must share samples and retain all baseline features")
    for row in background.features.values():
        taxon_row(row, rank, namespace, False)
    is_taxon = {fid: taxon_row(row, rank, namespace, True) for fid, row in joint.features.items()}
    if not all(is_taxon[fid] for fid in background.counts):
        raise ValueError("the merge changed a baseline taxon into an unprojected feature")

    design_data, design_sha, _ = snapshot(args.design)
    _, design_rows = read_tsv(design_data, args.design, SAMPLE_FIELDS)
    design = index_rows(design_rows, "sample_id")
    if set(design) != set(samples):
        raise ValueError("sample design must cover exactly the native table samples")
    roles = {row["split"] for row in design.values()}
    if len(roles) > 1 and roles.intersection({"train", "dev"}):
        raise ValueError("one pooled native generation cannot span fitting splits; prepare train and dev separately from held-out data")
    truth = {}
    truth_sha = None
    if args.truth:
        truth_data, truth_sha, _ = snapshot(args.truth)
        _, truth_rows = read_tsv(truth_data, args.truth, ["sample_id", "candidate_id", "truth"])
        truth = index_rows(truth_rows, "sample_id", "candidate_id")
        for (sample, _), row in truth.items():
            if row.get("reference_status", "") in MISSING:
                row["reference_status"] = "unknown"
            if (sample not in design or row["truth"] not in ({"0", "1"} | MISSING)
                    or row["reference_status"] not in {"in_reference", "held_out", "unknown"}):
                raise ValueError(f"{args.truth}: invalid truth or reference status for {sample}")
    cohorts = defaultdict(list)
    for sample in samples:
        cohorts[(design[sample]["dataset"], design[sample]["split"])].append(sample)
    if args.uncertainty:
        if len(cohorts) != 1:
            raise ValueError("native assignment support pools all samples; prepare one dataset and split per uncertainty cohort")
        cvs, recorded, cv_sha = native_evidence(args.uncertainty, base, merged, merged_sha, samples, joint.counts)
        confidence = {next(iter(cohorts)): recorded}
        rule_source = "taxa_uncertainty_assignment_support"
    else:
        cvs, cv_sha = {}, None
        confidence = count_only_support(joint, cohorts)
        rule_source = "taxa_table_no_bootstrap"
    rows, matched = [], 0
    rounding_unit = Decimal(1).scaleb(-DECIMALS)
    for sample in samples:
        context = {k: design[sample][k] for k in SAMPLE_FIELDS}
        context.update(rank=rank, reference_status="unknown", truth="", rule_source=rule_source)
        size_before = len(rows)
        for fid, counts in joint.counts.items():
            count = number(counts[sample], "count")
            unique = number(joint.unique[fid][sample], "unique_reads")
            before = number(background.counts[fid][sample], "baseline count") if fid in background.counts else Decimal(0)
            base_unique = number(background.unique[fid][sample], "baseline unique_reads") if fid in background.unique else Decimal(0)
            # Native merges may sum several expected counts rounded to DECIMALS places.
            collapsed = joint.features[fid].get("collapsed_panel_features", "")
            terms = (len(collapsed.split(";")) if collapsed else 1) + int(fid in background.counts)
            rounding = terms * rounding_unit + Decimal("1e-9") * (1 + count)
            if (before > count or base_unique > unique or base_unique > before + 10 * rounding_unit
                    or unique > count + rounding
                    or unique != unique.to_integral_value() or base_unique != base_unique.to_integral_value()):
                raise ValueError(f"{sample}/{fid}: inconsistent merged counts or unique-read evidence")
            if not before < minimum <= count:
                continue
            cv = cvs.get((sample, fid))
            fraction = float(unique / count)
            taxon = is_taxon[fid]
            conf = confidence[(context["dataset"], context["split"])][fid] if taxon else ""
            row = dict(context, candidate_id=fid, count=counts[sample], baseline_count=str(before),
                       kind="taxon" if taxon else "sequence_only", unique_reads=str(int(unique)),
                       unique_fraction=str(fraction) if unique <= count else "", bootstrap_cv="" if cv is None else str(cv),
                       assignment_confidence=conf, rule_call=str(int(conf in {"moderate", "high"})) if taxon else "")
            label = truth.get((sample, fid))
            if label is not None:
                matched += 1
                row.update(truth=label["truth"], reference_status=label["reference_status"])
            rows.append(row)
        if len(rows) == size_before:
            rows.append(dict(context, candidate_id="", kind="empty", rule_call="", unique_reads=""))
    validate(COLUMNS, rows)
    record = dict(baseline_manifest_sha256=base_sha, merged_manifest_sha256=merged_sha, design_sha256=design_sha,
                  truth_sha256=truth_sha, uncertainty_manifest_sha256=cv_sha, rank=rank, namespace=namespace,
                  baseline_artifacts={f: base["artifacts"][f] for f in TABLES},
                  merged_artifacts={f: merged["artifacts"][f] for f in TABLES},
                  unique_fraction_rounding="missing when exact unique reads exceed the rounded expected count",
                  min_count=str(minimum), count_scope="baseline < min_count <= merged, per sample and feature ID",
                  rule="moderate or high assignment confidence per feature in its dataset and split",
                  rule_source=rule_source, truth_rows_matched=matched,
                  truth_rows_unused=len(truth) - matched)
    publish(args.out, "prepare-native", {"candidates.tsv": tsv(COLUMNS, rows)}, record)


def add_arguments(parser):
    for name in ("baseline", "merged", "design", "out"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--truth", type=Path, help="independent labels keyed by sample_id and candidate_id")
    parser.add_argument("--uncertainty", type=Path, help="sealed taxa-uncertainty output for the exact merge")
    parser.add_argument("--min-count", default="1", help="minimum reported expected read count (default 1)")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    prepare(parser.parse_args(argv))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))
