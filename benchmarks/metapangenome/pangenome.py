"""Augmented metapangenome catalog construction and provenance-guarded species attribution."""
from __future__ import annotations

import csv
import io
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np

from unclassified_meta import manifest
from unclassified_meta.io_utils import read_fasta

from . import PROVENANCE, fasta_bytes, publish_provenance, snapshot_input, tsv_bytes

GENE_CLUSTER_COLUMNS = (
    "cluster_id",
    "source_type",
    "assigned_species",
    "attribution_evidence",
    "length_bp",
    "shared_across_species",
    "discovery_samples",
    "source_genomes",
)

VALID_ROLES = frozenset({"core", "accessory"})
VALID_SOURCE_TYPES = frozenset({
    "reference_core",
    "reference_accessory",
    "unclassified_contig_augmented",
})


@dataclass(frozen=True)
class ReferenceGene:
    gene_id: str
    species: str
    role: str  # "core" or "accessory"
    source_genome: str
    sequence: str


@dataclass(frozen=True)
class DiscoveryGene:
    gene_id: str
    sequence: str


@dataclass(frozen=True)
class DiscoveryContig:
    contig_id: str
    discovery_sample: str
    source_genome: str
    genes: tuple[DiscoveryGene, ...]
    synteny_species: tuple[str, ...] = ()


@dataclass(frozen=True)
class GeneCluster:
    cluster_id: str
    source_type: str
    assigned_species: str
    attribution_evidence: str
    length_bp: int
    shared_across_species: bool
    discovery_samples: tuple[str, ...]
    source_genomes: tuple[str, ...]
    sequence: str


@dataclass(frozen=True)
class PangenomeCatalog:
    clusters: tuple[GeneCluster, ...]
    discovery_samples: frozenset[str]
    discovery_source_genomes: frozenset[str]
    all_source_genomes: frozenset[str]
    shared_identity: float
    cluster_identity: float
    provenance: dict


def sequence_identity(seq_a: str, seq_b: str) -> float:
    """Global nucleotide sequence identity in [0, 1] over max(len(seq_a), len(seq_b))."""
    a = seq_a.strip().upper().encode("ascii")
    b = seq_b.strip().upper().encode("ascii")
    la, lb = len(a), len(b)
    if la == 0 or lb == 0:
        return 0.0
    denom = float(max(la, lb))
    arr_a = np.frombuffer(a, dtype=np.uint8)
    arr_b = np.frombuffer(b, dtype=np.uint8)
    if la == lb:
        return float(np.count_nonzero(arr_a == arr_b)) / denom
    # Best ungapped frame alignment across length difference + small shift window
    if la > lb:
        arr_a, arr_b = arr_b, arr_a
        la, lb = lb, la
    best = 0
    max_shift = min(lb - la, 32)
    for shift in range(max_shift + 1):
        matches = int(np.count_nonzero(arr_a == arr_b[shift:shift + la]))
        if matches > best:
            best = matches
    return float(best) / denom


def _split_pipe(raw: str) -> tuple[str, ...]:
    if not raw or not raw.strip():
        return ()
    return tuple(sorted({part.strip() for part in raw.split("|") if part.strip()}))


def load_reference_inputs(fasta_path: str | Path, metadata_path: str | Path) -> tuple[list[ReferenceGene], list[dict]]:
    """Load reference gene sequences and metadata TSV, returning (ReferenceGene list, input provenance records)."""
    fa_path, meta_path = Path(fasta_path), Path(metadata_path)
    _, fa_sha, _ = snapshot_input(fa_path)
    meta_bytes, meta_sha, _ = snapshot_input(meta_path)
    seqs = {gid: seq.upper() for gid, seq in read_fasta(fa_path)}
    reader = csv.DictReader(io.StringIO(meta_bytes.decode("utf-8"), newline=""), delimiter="\t")
    required = {"gene_id", "species", "role", "source_genome"}
    if not reader.fieldnames or not required.issubset(reader.fieldnames):
        raise ValueError(f"{meta_path}: reference metadata requires columns {sorted(required)}")
    genes: list[ReferenceGene] = []
    for row in reader:
        gid = row["gene_id"].strip()
        if gid not in seqs:
            raise ValueError(f"{meta_path}: gene_id {gid!r} missing from {fa_path}")
        role = row["role"].strip()
        if role not in VALID_ROLES:
            raise ValueError(f"{meta_path}: invalid role {role!r} for {gid!r}; expected core or accessory")
        genes.append(ReferenceGene(
            gene_id=gid,
            species=row["species"].strip(),
            role=role,
            source_genome=row["source_genome"].strip(),
            sequence=seqs[gid],
        ))
    if not genes:
        raise ValueError(f"{meta_path}: reference gene list is empty")
    inputs = [
        {"path": str(fa_path), "sha256": fa_sha, "kind": "reference_fasta"},
        {"path": str(meta_path), "sha256": meta_sha, "kind": "reference_metadata"},
    ]
    return genes, inputs


def load_discovery_inputs(fasta_path: str | Path, metadata_path: str | Path) -> tuple[list[DiscoveryContig], list[dict]]:
    """Load discovery unclassified contig ORFs/genes from FASTA + TSV metadata."""
    fa_path, meta_path = Path(fasta_path), Path(metadata_path)
    _, fa_sha, _ = snapshot_input(fa_path)
    meta_bytes, meta_sha, _ = snapshot_input(meta_path)
    seqs = {gid: seq.upper() for gid, seq in read_fasta(fa_path)}
    reader = csv.DictReader(io.StringIO(meta_bytes.decode("utf-8"), newline=""), delimiter="\t")
    required = {"contig_id", "gene_id", "discovery_sample", "source_genome"}
    if not reader.fieldnames or not required.issubset(reader.fieldnames):
        raise ValueError(f"{meta_path}: discovery metadata requires columns {sorted(required)}")
    grouped: dict[str, dict] = {}
    for row in reader:
        cid = row["contig_id"].strip()
        gid = row["gene_id"].strip()
        if gid not in seqs:
            raise ValueError(f"{meta_path}: gene_id {gid!r} missing from {fa_path}")
        sample = row["discovery_sample"].strip()
        genome = row["source_genome"].strip()
        if not sample or not genome:
            raise ValueError(f"{meta_path}: discovery_sample and source_genome must be non-empty for {gid!r}")
        synteny = _split_pipe(row.get("synteny_species", ""))
        entry = grouped.setdefault(cid, {
            "discovery_sample": sample,
            "source_genome": genome,
            "synteny_species": set(synteny),
            "genes": [],
        })
        if entry["discovery_sample"] != sample or entry["source_genome"] != genome:
            raise ValueError(f"{meta_path}: contig {cid!r} has inconsistent discovery_sample or source_genome rows")
        entry["synteny_species"].update(synteny)
        entry["genes"].append(DiscoveryGene(gene_id=gid, sequence=seqs[gid]))
    contigs = [
        DiscoveryContig(
            contig_id=cid,
            discovery_sample=info["discovery_sample"],
            source_genome=info["source_genome"],
            genes=tuple(info["genes"]),
            synteny_species=tuple(sorted(info["synteny_species"])),
        )
        for cid, info in grouped.items()
    ]
    inputs = [
        {"path": str(fa_path), "sha256": fa_sha, "kind": "discovery_fasta"},
        {"path": str(meta_path), "sha256": meta_sha, "kind": "discovery_metadata"},
    ]
    return contigs, inputs


def augment_pangenome(
    reference_genes: Sequence[ReferenceGene],
    discovery_contigs: Sequence[DiscoveryContig],
    out_dir: str | Path,
    *,
    shared_identity: float = 0.95,
    cluster_identity: float = 0.95,
    input_records: Sequence[dict] = (),
    input_paths: Sequence[str | Path] = (),
) -> dict:
    """Build and seal an augmented metapangenome catalog from reference genes and discovery contigs.

    Invariants:
    - Indistinguishable homologous gene clusters matching >= 2 distinct species at >= shared_identity
      (or linked on a contig to one species while matching another species' gene >= shared_identity,
      or linked to >= 2 species across discovery contigs) are NEVER forced onto a single species;
      they receive assigned_species='species_unresolved' and attribution_evidence='shared_homolog_unresolved'.
    - All discovery_samples and source_genomes are recorded per cluster and in provenance.json so
      downstream evaluation refuses any sample or genome overlap.
    """
    if not (0.5 <= shared_identity <= 1.0) or not (0.5 <= cluster_identity <= 1.0):
        raise ValueError("shared_identity and cluster_identity must lie in [0.5, 1.0]")
    if not reference_genes:
        raise ValueError("reference_genes must not be empty")

    seen_ids: set[str] = set()
    ref_list: list[ReferenceGene] = []
    for rg in reference_genes:
        if rg.role not in VALID_ROLES:
            raise ValueError(f"invalid reference gene role {rg.role!r} on {rg.gene_id!r}")
        if not rg.species or rg.species == "species_unresolved" or not rg.source_genome:
            raise ValueError(f"reference gene {rg.gene_id!r} requires concrete species and source_genome")
        if rg.gene_id in seen_ids:
            raise ValueError(f"duplicate reference gene_id {rg.gene_id!r}")
        seen_ids.add(rg.gene_id)
        ref_list.append(ReferenceGene(
            gene_id=rg.gene_id,
            species=rg.species,
            role=rg.role,
            source_genome=rg.source_genome,
            sequence=rg.sequence.strip().upper(),
        ))

    # Track cross-species homology (>= shared_identity) among reference accessory genes too
    ref_shared_species: dict[str, set[str]] = {rg.gene_id: {rg.species} for rg in ref_list}
    for i, a in enumerate(ref_list):
        for b in ref_list[i + 1:]:
            if a.species != b.species and sequence_identity(a.sequence, b.sequence) >= shared_identity:
                ref_shared_species[a.gene_id].add(b.species)
                ref_shared_species[b.gene_id].add(a.species)

    all_discovery_samples: set[str] = set()
    all_discovery_genomes: set[str] = set()

    # Step 1: inspect each discovery contig for core linkage and candidate novel genes
    candidate_entries: list[dict] = []
    for contig in discovery_contigs:
        if not contig.discovery_sample or not contig.source_genome:
            raise ValueError(f"contig {contig.contig_id!r} requires non-empty discovery_sample and source_genome")
        all_discovery_samples.add(contig.discovery_sample)
        for sg in _split_pipe(contig.source_genome):
            all_discovery_genomes.add(sg)

        # Core-gene matches on this contig determine core_linkage species
        # A core anchor uniquely informs a species when a gene matches that species' core >= shared_identity;
        # collect every species whose core gene matches each anchor, preferring uniquely matching core anchors
        unique_core_species: set[str] = set()
        ambiguous_core_species: set[str] = set()
        per_gene_ref_matches: list[list[ReferenceGene]] = []

        for dg in contig.genes:
            seq = dg.sequence.strip().upper()
            matches = [rg for rg in ref_list if sequence_identity(seq, rg.sequence) >= shared_identity]
            per_gene_ref_matches.append(matches)
            core_matches = [(sequence_identity(seq, rg.sequence), rg) for rg in matches if rg.role == "core"]
            if core_matches:
                best_core_id = max(score for score, _ in core_matches)
                # Full-length core gene distinguishes vertical species lineage when >1% closer than sister core;
                # ties within 1% nucleotide identity remain multi-species ambiguous.
                top_core_sp = {rg.species for score, rg in core_matches if score >= best_core_id - 0.01}
                if len(top_core_sp) == 1:
                    unique_core_species.update(top_core_sp)
                else:
                    ambiguous_core_species.update(top_core_sp)

        if unique_core_species and not ambiguous_core_species:
            if len(unique_core_species) == 1:
                contig_anchor_species = unique_core_species
                contig_evidence_kind = "core_linkage"
            else:
                contig_anchor_species = unique_core_species
                contig_evidence_kind = "shared_homolog_unresolved"
        elif unique_core_species or ambiguous_core_species:
            contig_anchor_species = unique_core_species | ambiguous_core_species
            contig_evidence_kind = "shared_homolog_unresolved"
        elif contig.synteny_species:
            contig_anchor_species = set(contig.synteny_species)
            contig_evidence_kind = "contig_synteny" if len(contig_anchor_species) == 1 else "shared_homolog_unresolved"
        else:
            contig_anchor_species = set()
            contig_evidence_kind = "unlinked_unresolved"

        for dg, ref_matches in zip(contig.genes, per_gene_ref_matches):
            seq = dg.sequence.strip().upper()
            # Check whether this gene is already represented by a reference gene of the contig's own species
            same_sp_clusters = [
                rg for rg in ref_list
                if contig_anchor_species
                and len(contig_anchor_species) == 1
                and rg.species in contig_anchor_species
                and sequence_identity(seq, rg.sequence) >= cluster_identity
            ]
            # If this gene is a core anchor already in the host species' reference, skip duplicating it
            if same_sp_clusters and any(rg.role == "core" for rg in same_sp_clusters):
                continue

            ref_homolog_species = {rg.species for rg in ref_matches}
            associated_species = set(contig_anchor_species) | ref_homolog_species

            # Record cross-species homology on any matched reference accessory genes
            for rg in ref_matches:
                if rg.role == "accessory":
                    ref_shared_species[rg.gene_id].update(associated_species)

            # Skip pure redetection of an existing single-species reference accessory gene with no cross-species match
            if same_sp_clusters and len(associated_species) <= 1:
                continue

            candidate_entries.append({
                "gene_id": dg.gene_id,
                "sequence": seq,
                "discovery_sample": contig.discovery_sample,
                "source_genomes": set(_split_pipe(contig.source_genome)),
                "anchor_species": set(contig_anchor_species),
                "ref_homolog_species": ref_homolog_species,
                "evidence_kind": contig_evidence_kind,
            })

    # Step 2: greedy clustering of novel discovery genes at >= cluster_identity
    aug_clusters_raw: list[dict] = []
    for entry in candidate_entries:
        placed = False
        for cl in aug_clusters_raw:
            if sequence_identity(entry["sequence"], cl["sequence"]) >= cluster_identity:
                cl["discovery_samples"].add(entry["discovery_sample"])
                cl["source_genomes"].update(entry["source_genomes"])
                cl["anchor_species"].update(entry["anchor_species"])
                cl["ref_homolog_species"].update(entry["ref_homolog_species"])
                cl["evidence_kinds"].add(entry["evidence_kind"])
                placed = True
                break
        if not placed:
            aug_clusters_raw.append({
                "sequence": entry["sequence"],
                "discovery_samples": {entry["discovery_sample"]},
                "source_genomes": set(entry["source_genomes"]),
                "anchor_species": set(entry["anchor_species"]),
                "ref_homolog_species": set(entry["ref_homolog_species"]),
                "evidence_kinds": {entry["evidence_kind"]},
            })

    # Cross-check pairwise homology (>= shared_identity) across augmented clusters so close cross-species homologs
    # that stayed just below cluster_identity (or if cluster_identity > shared_identity) still share species sets
    for i, a in enumerate(aug_clusters_raw):
        for b in aug_clusters_raw[i + 1:]:
            if sequence_identity(a["sequence"], b["sequence"]) >= shared_identity:
                union_sp = (
                    a["anchor_species"]
                    | a["ref_homolog_species"]
                    | b["anchor_species"]
                    | b["ref_homolog_species"]
                )
                a["ref_homolog_species"].update(union_sp)
                b["ref_homolog_species"].update(union_sp)

    clusters: list[GeneCluster] = []
    for rg in ref_list:
        source_type = "reference_core" if rg.role == "core" else "reference_accessory"
        is_shared = rg.role == "accessory" and len(ref_shared_species[rg.gene_id]) >= 2
        clusters.append(GeneCluster(
            cluster_id=rg.gene_id,
            source_type=source_type,
            assigned_species=rg.species,
            attribution_evidence="reference_genome",
            length_bp=len(rg.sequence),
            shared_across_species=is_shared,
            discovery_samples=(),
            source_genomes=_split_pipe(rg.source_genome),
            sequence=rg.sequence,
        ))

    for idx, cl in enumerate(aug_clusters_raw, start=1):
        cid = f"aug_cluster_{idx:04d}"
        while cid in seen_ids:
            idx += 1
            cid = f"aug_cluster_{idx:04d}"
        seen_ids.add(cid)
        all_sp = cl["anchor_species"] | cl["ref_homolog_species"]
        if len(all_sp) >= 2:
            assigned_species = "species_unresolved"
            evidence = "shared_homolog_unresolved"
            is_shared = True
        elif len(all_sp) == 1:
            if "shared_homolog_unresolved" in cl["evidence_kinds"]:
                assigned_species = "species_unresolved"
                evidence = "shared_homolog_unresolved"
                is_shared = True
            else:
                assigned_species = next(iter(all_sp))
                evidence = "core_linkage" if "core_linkage" in cl["evidence_kinds"] else "contig_synteny"
                is_shared = False
        else:
            assigned_species = "species_unresolved"
            evidence = "unlinked_unresolved"
            is_shared = False

        clusters.append(GeneCluster(
            cluster_id=cid,
            source_type="unclassified_contig_augmented",
            assigned_species=assigned_species,
            attribution_evidence=evidence,
            length_bp=len(cl["sequence"]),
            shared_across_species=is_shared,
            discovery_samples=tuple(sorted(cl["discovery_samples"])),
            source_genomes=tuple(sorted(cl["source_genomes"])),
            sequence=cl["sequence"],
        ))

    tsv_rows = [
        {
            "cluster_id": c.cluster_id,
            "source_type": c.source_type,
            "assigned_species": c.assigned_species,
            "attribution_evidence": c.attribution_evidence,
            "length_bp": c.length_bp,
            "shared_across_species": "true" if c.shared_across_species else "false",
            "discovery_samples": "|".join(c.discovery_samples),
            "source_genomes": "|".join(c.source_genomes),
        }
        for c in clusters
    ]
    fa_records = [(c.cluster_id, c.sequence) for c in clusters]
    all_source_genomes = sorted(
        {g for c in clusters for g in c.source_genomes} | all_discovery_genomes
    )
    record = {
        "schema_version": 1,
        "shared_identity": float(shared_identity),
        "cluster_identity": float(cluster_identity),
        "n_reference_clusters": sum(1 for c in clusters if c.source_type != "unclassified_contig_augmented"),
        "n_augmented_clusters": sum(1 for c in clusters if c.source_type == "unclassified_contig_augmented"),
        "n_unresolved_clusters": sum(1 for c in clusters if c.assigned_species == "species_unresolved"),
        "discovery_samples": sorted(all_discovery_samples),
        "discovery_source_genomes": sorted(all_discovery_genomes),
        "catalog_source_genomes": all_source_genomes,
        "inputs": list(input_records),
    }
    return publish_provenance(
        out_dir,
        "augment",
        {
            "gene_clusters.tsv": tsv_bytes(GENE_CLUSTER_COLUMNS, tsv_rows),
            "pangenome.fa": fasta_bytes(fa_records),
        },
        record,
        inputs=input_paths,
    )


def load_pangenome(pangenome_dir: str | Path) -> PangenomeCatalog:
    """Verify sealed provenance.json and load a PangenomeCatalog."""
    folder = Path(pangenome_dir)
    rec = manifest.verify(
        folder,
        PROVENANCE,
        required=("gene_clusters.tsv", "pangenome.fa"),
        what="augmented metapangenome catalog",
    )
    if rec.get("producer") != "metapangenome-augment":
        raise ValueError(f"{folder}: expected producer 'metapangenome-augment', got {rec.get('producer')!r}")
    tsv_data, _, _ = snapshot_input(folder / "gene_clusters.tsv", required_seal=True)
    _, _, _ = snapshot_input(folder / "pangenome.fa", required_seal=True)
    seqs = {cid: seq.upper() for cid, seq in read_fasta(folder / "pangenome.fa")}

    reader = csv.DictReader(io.StringIO(tsv_data.decode("utf-8"), newline=""), delimiter="\t")
    clusters: list[GeneCluster] = []
    disc_samples: set[str] = set(rec.get("discovery_samples", ()))
    disc_genomes: set[str] = set(rec.get("discovery_source_genomes", ()))
    all_genomes: set[str] = set(rec.get("catalog_source_genomes", ()))

    for row in reader:
        cid = row["cluster_id"]
        if cid not in seqs:
            raise ValueError(f"{folder}: cluster {cid!r} missing from pangenome.fa")
        ds = _split_pipe(row.get("discovery_samples", ""))
        sg = _split_pipe(row.get("source_genomes", ""))
        disc_samples.update(ds)
        if row["source_type"] == "unclassified_contig_augmented":
            disc_genomes.update(sg)
        all_genomes.update(sg)
        clusters.append(GeneCluster(
            cluster_id=cid,
            source_type=row["source_type"],
            assigned_species=row["assigned_species"],
            attribution_evidence=row["attribution_evidence"],
            length_bp=int(row["length_bp"]),
            shared_across_species=row.get("shared_across_species", "false").lower() == "true",
            discovery_samples=ds,
            source_genomes=sg,
            sequence=seqs[cid],
        ))

    return PangenomeCatalog(
        clusters=tuple(clusters),
        discovery_samples=frozenset(disc_samples),
        discovery_source_genomes=frozenset(disc_genomes),
        all_source_genomes=frozenset(all_genomes),
        shared_identity=float(rec.get("shared_identity", 0.95)),
        cluster_identity=float(rec.get("cluster_identity", 0.95)),
        provenance=rec,
    )
