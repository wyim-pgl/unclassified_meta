"""Summarize verified species-rank posthoc EM runs for the cross-domain figure."""
from __future__ import annotations

import argparse
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd

from benchmarks import _provenance
from unclassified_meta import manifest


def summarize(root: Path, cohort: str) -> dict:
    def read(folder, name, record, index=None):
        data = manifest.sealed_bytes(folder, name, record)
        return pd.read_csv(BytesIO(data), sep="\t", dtype=str, keep_default_na=False, index_col=index)

    run = manifest.verify(root)
    audit = manifest.verify(root, name="reproducibility_audit.manifest.json")
    checks = read(root, "reproducibility_audit.tsv", audit)
    if (audit.get("passed") is not True or "PASS" not in set(checks.status)
            or not checks.status.isin(["PASS", "INFO"]).all()):
        raise ValueError(f"{root}: reproducibility audit did not pass")

    bg, panel = root / "04_taxa_S_em", root / "04_quant_em"
    merged = bg / "merged"
    rec = manifest.verify(merged)
    if (rec["taxa_rank"], rec["reads_scope"], rec["taxa_assignment"], rec["merge_mode"]) != (
            "S", "unclassified", "em", "posthoc"):
        raise ValueError(f"{root}: expected a species-level posthoc EM merge on unclassified reads")
    before = manifest.verify(bg)
    quant = manifest.verify(panel, name="provenance.json")
    if (manifest.sha256(bg / manifest.NAME) != rec["taxa_manifest_sha256"]
            or manifest.sha256(panel / "provenance.json") != rec["panel_provenance_sha256"]):
        raise ValueError(f"{root}: counts and merge are from different generations")

    ledger = read(merged, "reconciliation.tsv", rec, "sample")
    samples = ledger.index
    if (ledger.empty or not samples.is_unique or not ledger.status.eq("ok").all()
            or ledger.difference.astype(float).ne(0).any()):
        raise ValueError(f"{root}: unreconciled read counts")

    def totals(frame):
        values = frame[samples].astype(float)
        if not frame.index.is_unique or not np.isfinite(values).all().all() or (values < 0).any().any():
            raise ValueError(f"{root}: invalid feature counts")
        return values.sum(axis=1)

    plan = read(merged, "collapsed.tsv", rec, "feature_id")
    unique = read(panel, "unique_counts.tsv", quant, "feature_id")
    if set(unique.index) != set(plan.index):
        raise ValueError(f"{root}: panel feature IDs differ")
    counts = totals(plan)
    named = plan.status.eq("collapsed")
    if not plan.status.isin(["collapsed", "above_rank", "no_taxid", "dropped_lineage", "not_in_taxonomy"]).all():
        raise ValueError(f"{root}: unknown collapse status")
    if not plan["into"].ne("").equals(named):
        raise ValueError(f"{root}: inconsistent species destinations")
    baseline = totals(read(bg, "counts.tsv", before, "feature_id"))
    after = totals(read(merged, "counts.tsv", rec, "feature_id"))
    # A species must cross the pooled one-fragment reporting cutoff via a panel destination.
    dest = plan.loc[named, "into"].unique()
    gained = after.loc[dest].ge(1) & baseline.reindex(dest, fill_value=0).lt(1)
    supported = totals(unique).reindex(plan.index)[named].groupby(plan.loc[named, "into"]).sum()

    total = ledger.total_input_reads.astype(int).sum()
    unclassified = ledger.classifier_unclassified_side.astype(int).sum()
    recovered = ledger.panel_features.astype(float).sum()
    if (not 0 <= recovered <= unclassified <= total or total <= 0
            or not np.allclose(plan[samples].astype(float).sum(), ledger.panel_features.astype(float),
                               rtol=0, atol=1e-6 * len(plan))):
        raise ValueError(f"{root}: inconsistent panel fragment totals")
    return dict(domain=run["domain"], cohort=cohort, n_samples=len(samples),
                total_fragments=int(total), unclassified_fragments=int(unclassified),
                panel_fragments=round(recovered, 6),
                species_fragments=round(counts[named].sum(), 6),
                above_rank_fragments=round(counts[plan.status.eq("above_rank")].sum(), 6),
                unnamed_fragments=round(counts[plan.status.eq("no_taxid")].sum(), 6),
                excluded_fragments=round(counts[plan.status.isin(["dropped_lineage", "not_in_taxonomy"])].sum(), 6),
                baseline_assigned_pct=round(100 * (total - unclassified) / total, 4),
                added_assigned_pct=round(100 * recovered / total, 4),
                n_recovered_taxa=int(gained.sum()), n_unique_supported_taxa=int((gained & supported.ge(1)).sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", nargs=2, metavar=("LABEL", "RUN"), action="append", required=True)
    parser.add_argument("-o", "--outdir", required=True, type=Path)
    args = parser.parse_args()
    if len({Path(root).resolve() for _, root in args.cohort}) != len(args.cohort):
        parser.error("duplicate run")
    rows = [summarize(Path(root), label) for label, root in args.cohort]
    if len({row["cohort"] for row in rows}) != len(rows):
        parser.error("duplicate cohort")
    _provenance.publish(args.outdir, "cross_domain_recovery",
                        {"cross_domain_recovery.tsv": _provenance.tsv(rows[0], rows)}, {})
