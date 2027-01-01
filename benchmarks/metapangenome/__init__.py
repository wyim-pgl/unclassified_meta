"""Metapangenome benchmark separating species abundance shifts from intra-species gene-content changes (#68)."""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable, Mapping, Sequence

from benchmarks import _provenance
from benchmarks._provenance import PROVENANCE, tsv
from unclassified_meta import em, manifest
from unclassified_meta.io_utils import preflight

ALLOWED_ARTIFACTS = frozenset({
    "gene_clusters.tsv",
    "pangenome.fa",
    "reference_genes.tsv",
    "reference_genes.fa",
    "discovery_contigs.tsv",
    "discovery_contigs.fa",
    "eval_strains.fa",
    "sample_truth.tsv",
    "gene_truth.tsv",
    "dna_equivalence_baseline.tsv",
    "dna_equivalence_augmented.tsv",
    "rna_equivalence_baseline.tsv",
    "rna_equivalence_augmented.tsv",
    "regime_comparison.tsv",
    "fdr_power_summary.tsv",
    "rna_copy_adjustment.tsv",
    "case_summary.tsv",
    "metapangenome_decomposition.png",
    "metapangenome_decomposition.pdf",
})


def tsv_bytes(headers: Sequence[str], rows: Iterable[Mapping[str, object]]) -> bytes:
    """Serialize tabular records to deterministic UTF-8 TSV bytes (missing columns are empty, extra keys dropped)."""
    return tsv(headers, ({k: row.get(k, "") for k in headers} for row in rows))


def fasta_bytes(records: Iterable[tuple[str, str]], width: int = 80) -> bytes:
    """Serialize (record_id, sequence) pairs to deterministic FASTA bytes."""
    lines: list[str] = []
    for name, seq in records:
        clean = seq.strip().upper()
        lines.append(f">{name}")
        for idx in range(0, len(clean), width):
            lines.append(clean[idx:idx + width])
    return ("\n".join(lines) + ("\n" if lines else "")).encode("utf-8")


def snapshot_input(
    path: str | Path,
    *,
    required_seal: bool = False,
    what: str = "metapangenome inputs",
) -> tuple[bytes, str, dict]:
    """Verify upstream manifest/provenance when generated or required, then read and verify bytes."""
    return _provenance.snapshot(
        path, what=what, required_seal=required_seal,
        changed_error=lambda p: manifest.ManifestError(f"{p} changed while reading after provenance verification"),
    )


def publish_provenance(
    out_dir: str | Path,
    step: str,
    artifacts: Mapping[str, bytes],
    record: Mapping[str, object],
    inputs: Sequence[str | Path] = (),
) -> dict:
    """Atomically write artifacts, remove stale previous outputs via manifest.remove_stale, and seal provenance.json."""
    out = Path(out_dir)
    producer = f"metapangenome-{step}"
    preflight(producer, inputs, owned_dirs=(out,))
    return _provenance.publish(out, producer, dict(artifacts), dict(record), allowed_names=ALLOWED_ARTIFACTS,
                               ignore={".unclassified_meta.lock"})


def main(argv: Sequence[str] | None = None) -> dict:
    """CLI entrypoint for `python -m benchmarks.metapangenome {augment,simulate,evaluate}`."""
    parser = argparse.ArgumentParser(
        prog="python -m benchmarks.metapangenome",
        description=__doc__,
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_aug = sub.add_parser(
        "augment",
        help="build a sealed augmented metapangenome catalog from reference genes and discovery contigs",
    )
    p_aug.add_argument("--reference-fasta", type=Path, help="reference gene FASTA")
    p_aug.add_argument("--reference-metadata", type=Path, help="reference gene metadata TSV")
    p_aug.add_argument("--discovery-fasta", type=Path, help="discovery unclassified contig gene FASTA")
    p_aug.add_argument("--discovery-metadata", type=Path, help="discovery unclassified contig gene metadata TSV")
    p_aug.add_argument(
        "--synthetic-inputs",
        type=Path,
        default=None,
        help="optional folder where synthetic discovery reference/contig inputs are generated before augmentation",
    )
    p_aug.add_argument("--shared-identity", type=float, default=0.95)
    p_aug.add_argument("--cluster-identity", type=float, default=0.95)
    p_aug.add_argument("--seed", type=int, default=20261208)
    p_aug.add_argument("--out", type=Path, required=True, help="dedicated output directory")

    p_sim = sub.add_parser(
        "simulate",
        help="simulate held-out multi-sample reads across the 3 Issue #68 regimes (+ optional paired RNA)",
    )
    p_sim.add_argument("--pangenome", type=Path, required=True, help="sealed augment output directory")
    p_sim.add_argument("--replicates", type=int, default=12)
    p_sim.add_argument("--samples-per-group", type=int, default=5)
    p_sim.add_argument("--reads-per-sample", type=int, default=5000)
    p_sim.add_argument("--rna-reads-per-sample", type=int, default=5000)
    p_sim.add_argument("--read-len", type=int, default=100)
    p_sim.add_argument("--no-rna", action="store_true", help="omit paired RNA transcription layer")
    p_sim.add_argument("--seed", type=int, default=20261209)
    p_sim.add_argument("--out", type=Path, required=True, help="dedicated output directory")

    p_eval = sub.add_parser(
        "evaluate",
        help="evaluate Reference Baseline vs Augmented Metapangenome x {lca, em_expected, em_mi}",
    )
    p_eval.add_argument("--pangenome", type=Path, required=True, help="sealed augment output directory")
    p_eval.add_argument("--sim", type=Path, required=True, help="sealed simulate output directory")
    p_eval.add_argument(
        "--external-profiles",
        action="append",
        default=[],
        type=Path,
        help="external MIDAS v3 / StrainPGC profile TSV on matching estimands (repeatable)",
    )
    p_eval.add_argument("--imputations", type=int, default=16)
    p_eval.add_argument("--alpha", type=float, default=0.05)
    p_eval.add_argument("--p-adjust", default="BH")
    p_eval.add_argument("--target-power", type=float, default=0.80)
    p_eval.add_argument("--seed", type=int, default=20261210)
    p_eval.add_argument("--out", type=Path, required=True, help="dedicated output directory")
    em.add_engine_argument(p_eval)

    args = parser.parse_args(argv)

    if args.command == "augment":
        from .pangenome import augment_pangenome, load_discovery_inputs, load_reference_inputs
        from .simulate import build_synthetic_discovery_cohort

        if args.synthetic_inputs is not None:
            return build_synthetic_discovery_cohort(
                args.synthetic_inputs,
                args.out,
                shared_identity=args.shared_identity,
                cluster_identity=args.cluster_identity,
                seed=args.seed,
            )
        missing = [
            flag for flag, val in (
                ("--reference-fasta", args.reference_fasta),
                ("--reference-metadata", args.reference_metadata),
                ("--discovery-fasta", args.discovery_fasta),
                ("--discovery-metadata", args.discovery_metadata),
            )
            if val is None
        ]
        if missing:
            raise ValueError(f"augment requires {', '.join(missing)} (or --synthetic-inputs)")
        ref_genes, ref_in = load_reference_inputs(args.reference_fasta, args.reference_metadata)
        disc_contigs, disc_in = load_discovery_inputs(args.discovery_fasta, args.discovery_metadata)
        return augment_pangenome(
            ref_genes,
            disc_contigs,
            args.out,
            shared_identity=args.shared_identity,
            cluster_identity=args.cluster_identity,
            input_records=ref_in + disc_in,
            input_paths=(
                args.reference_fasta,
                args.reference_metadata,
                args.discovery_fasta,
                args.discovery_metadata,
            ),
        )

    if args.command == "simulate":
        from .simulate import simulate_regimes

        return simulate_regimes(
            pangenome_dir=args.pangenome,
            out_dir=args.out,
            n_replicates=args.replicates,
            samples_per_group=args.samples_per_group,
            reads_per_sample=args.reads_per_sample,
            rna_reads_per_sample=args.rna_reads_per_sample,
            read_len=args.read_len,
            include_rna=not args.no_rna,
            seed=args.seed,
        )

    from .evaluate import evaluate_regimes

    if args.engine is not None:
        with em.use_engine(args.engine):
            return evaluate_regimes(
                pangenome_dir=args.pangenome,
                sim_dir=args.sim,
                out_dir=args.out,
                external_profile_paths=args.external_profiles,
                n_imputations=args.imputations,
                alpha=args.alpha,
                p_adjust_method=args.p_adjust,
                target_power=args.target_power,
                seed=args.seed,
            )
    return evaluate_regimes(
        pangenome_dir=args.pangenome,
        sim_dir=args.sim,
        out_dir=args.out,
        external_profile_paths=args.external_profiles,
        n_imputations=args.imputations,
        alpha=args.alpha,
        p_adjust_method=args.p_adjust,
        target_power=args.target_power,
        seed=args.seed,
    )
