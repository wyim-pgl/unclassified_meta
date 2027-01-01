"""Controlled multi-regime metapangenome & paired-RNA read simulator with strict train/eval genome isolation."""
from __future__ import annotations

import csv
import io
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np

from unclassified_meta import manifest

from . import PROVENANCE, fasta_bytes, publish_provenance, snapshot_input, tsv_bytes
from .pangenome import (
    DiscoveryContig,
    DiscoveryGene,
    GeneCluster,
    PangenomeCatalog,
    ReferenceGene,
    augment_pangenome,
    load_pangenome,
    sequence_identity,
)

REGIME_1 = "regime_1_accessory_shift_fixed_species"
REGIME_2 = "regime_2_species_shift_fixed_strains"
REGIME_3 = "regime_3_absent_sister_species"
REGIMES = (REGIME_1, REGIME_2, REGIME_3)

SAMPLE_TRUTH_COLUMNS = (
    "regime",
    "replicate",
    "sample_id",
    "condition",
    "species",
    "true_cellular_load",
    "true_rel_abundance",
    "true_species_da",
    "true_species_lfc",
    "source_genomes",
)

GENE_TRUTH_COLUMNS = (
    "regime",
    "cluster_id",
    "species",
    "source_type",
    "true_carriage_control",
    "true_carriage_treated",
    "true_carriage_da",
    "true_carriage_lfc",
    "true_rna_lfc",
    "true_rna_de",
)

EQUIV_COLUMNS = (
    "regime",
    "replicate",
    "sample_id",
    "condition",
    "candidates",
    "reads",
)

_BASES = np.array(list("ACGT"))
_ALT_BASE = {"A": "G", "C": "T", "G": "A", "T": "C"}


def _random_dna(rng: np.random.Generator, length: int) -> str:
    return "".join(_BASES[rng.integers(0, 4, size=length)])


def _mutate_positions(seq: str, positions: Sequence[int]) -> str:
    chars = list(seq)
    for pos in positions:
        chars[pos] = _ALT_BASE[chars[pos]]
    return "".join(chars)


def check_train_eval_independence(
    catalog: PangenomeCatalog,
    eval_samples: Iterable[str] | set[str],
    eval_source_genomes: Iterable[str] | set[str],
) -> None:
    """Refuse any overlap between discovery/catalog samples or source genomes and evaluation cohorts."""
    es = {s.strip() for s in eval_samples if s and s.strip()}
    eg = {g.strip() for g in eval_source_genomes if g and g.strip()}

    overlap_samples = sorted(es & set(catalog.discovery_samples))
    if overlap_samples:
        raise ValueError(
            f"evaluation sample overlap with discovery_samples is forbidden: {', '.join(overlap_samples[:5])}"
        )

    forbidden_genomes = set(catalog.discovery_source_genomes) | set(catalog.all_source_genomes)
    overlap_genomes = sorted(eg & forbidden_genomes)
    if overlap_genomes:
        raise ValueError(
            f"evaluation source genome overlap with discovery/catalog source_genomes is forbidden: "
            f"{', '.join(overlap_genomes[:5])}"
        )


from typing import Iterable  # noqa: E402


def build_synthetic_discovery_cohort(
    inputs_dir: str | Path,
    augmented_out_dir: str | Path,
    *,
    gene_length: int = 600,
    shared_identity: float = 0.95,
    cluster_identity: float = 0.95,
    seed: int = 20261208,
) -> dict:
    """Create sealed reference + discovery contig FASTA/TSV inputs and build the augmented metapangenome.

    Generates:
    - species_X (focal): 3 core genes, 3 reference accessory genes, 3 novel discovery-augmented shifting
      accessory genes, 2 ultra-homologous (99.7%) constant-carriage paralog pairs, and 1 cross-species
      mobile element M_XY (98.0% identical to Y_mobile_1 on species_Y -> labeled species_unresolved).
    - species_Y (sister species): 3 core genes at 97.0% identity to species_X core genes (conserved
      domains + variable loops) and Y_mobile_1.
    - species_B1..B4 (4 background species): 3 core genes + homologous constant-carriage accessory pairs.
    """
    if gene_length < 300:
        raise ValueError("gene_length must be >= 300 bp")
    in_dir = Path(inputs_dir)
    aug_dir = Path(augmented_out_dir)
    in_res, aug_res = in_dir.resolve(), aug_dir.resolve()
    if in_res == aug_res or in_res in aug_res.parents or aug_res in in_res.parents:
        raise ValueError(
            f"--synthetic-inputs ({in_dir}) and --out ({aug_dir}) must be disjoint directories"
        )
    rng = np.random.default_rng(seed)

    ref_genes: list[ReferenceGene] = []
    disc_contigs: list[DiscoveryContig] = []

    # 1. Focal species_X and sister species_Y core genes (97.0% identity: 18 SNPs in two variable loops)
    n_core_mm = max(1, int(round(gene_length * 0.03)))  # 18 mismatches / 600 bp = 97.0% identity
    loop1 = np.linspace(int(gene_length * 0.35), int(gene_length * 0.44), n_core_mm // 2, dtype=int)
    loop2 = np.linspace(int(gene_length * 0.85), int(gene_length * 0.94), n_core_mm - len(loop1), dtype=int)
    sister_mm_positions = [int(p) for p in np.concatenate([loop1, loop2])]

    x_core_seqs: list[str] = []
    for k in range(1, 4):
        seq_x = _random_dna(rng, gene_length)
        seq_y = _mutate_positions(seq_x, sister_mm_positions)
        x_core_seqs.append(seq_x)
        ref_genes.append(ReferenceGene(
            gene_id=f"X_core_{k}",
            species="species_X",
            role="core",
            source_genome="ref_X_asm1",
            sequence=seq_x,
        ))
        ref_genes.append(ReferenceGene(
            gene_id=f"Y_core_{k}",
            species="species_Y",
            role="core",
            source_genome="ref_Y_asm1",
            sequence=seq_y,
        ))

    # Reference accessory genes on species_X (carried by reference-like strain 0)
    for k in range(1, 5):
        ref_genes.append(ReferenceGene(
            gene_id=f"X_ref_acc_{k}",
            species="species_X",
            role="accessory",
            source_genome="ref_X_asm1",
            sequence=_random_dna(rng, gene_length),
        ))

    # Shared mobile element in species_Y's reference (98.0% identical to X's discovery mobile allele)
    mobile_base = _random_dna(rng, gene_length)
    n_mob_mm = max(1, int(round(gene_length * 0.02)))  # 12 mismatches / 600 bp = 98.0% identity
    mob_positions = [int(p) for p in np.linspace(25, gene_length - 25, n_mob_mm, dtype=int)]
    mobile_x_seq = _mutate_positions(mobile_base, mob_positions)
    ref_genes.append(ReferenceGene(
        gene_id="Y_mobile_1",
        species="species_Y",
        role="accessory",
        source_genome="ref_Y_asm1",
        sequence=mobile_base,
    ))

    # Discovery contigs for species_X from independent discovery samples & isolates
    # Contig 1: core_linkage anchor (X_core_1) + 2 novel X accessory genes + shared mobile element M_XY
    novel_x_1 = _random_dna(rng, gene_length)
    novel_x_2 = _random_dna(rng, gene_length)
    novel_x_3 = _random_dna(rng, gene_length)
    novel_x_4 = _random_dna(rng, gene_length)
    disc_contigs.append(DiscoveryContig(
        contig_id="disc_ctg_X1",
        discovery_sample="disc_sample_01",
        source_genome="disc_X_isolate_A",
        genes=(
            DiscoveryGene("disc_X1_anchor", x_core_seqs[0]),
            DiscoveryGene("disc_X1_nov1", novel_x_1),
            DiscoveryGene("disc_X1_nov2", novel_x_2),
            DiscoveryGene("disc_X1_shared_mob", mobile_x_seq),
        ),
    ))
    # Contig 2: contig_synteny attribution for novel shifting accessory genes 3 & 4 + homologous null paralog
    def _make_paralog_pair() -> tuple[str, str]:
        p_a = _random_dna(rng, gene_length)
        tail_mm = list(range(gene_length - 38, gene_length - 2))  # 36 mismatches -> 564/600 = 94.0% overall id
        p_b = _mutate_positions(p_a, tail_mm)
        return p_a, p_b

    x_par1_a, x_par1_b = _make_paralog_pair()
    ref_genes.append(ReferenceGene(
        gene_id="X_stable_par1A",
        species="species_X",
        role="accessory",
        source_genome="ref_X_asm1",
        sequence=x_par1_a,
    ))
    disc_contigs.append(DiscoveryContig(
        contig_id="disc_ctg_X2",
        discovery_sample="disc_sample_02",
        source_genome="disc_X_isolate_B",
        synteny_species=("species_X",),
        genes=(
            DiscoveryGene("disc_X2_nov3", novel_x_3),
            DiscoveryGene("disc_X2_nov4", novel_x_4),
            DiscoveryGene("disc_X2_par1B", x_par1_b),
        ),
    ))

    # 2. Four background community species (species_B1..B4)
    for b_idx in range(1, 5):
        sp = f"species_B{b_idx}"
        ref_genome = f"ref_B{b_idx}_asm1"
        b_cores: list[str] = []
        for k in range(1, 4):
            c_seq = _random_dna(rng, gene_length)
            b_cores.append(c_seq)
            ref_genes.append(ReferenceGene(
                gene_id=f"B{b_idx}_core_{k}",
                species=sp,
                role="core",
                source_genome=ref_genome,
                sequence=c_seq,
            ))
        par_a, par_b = _make_paralog_pair()
        ref_genes.append(ReferenceGene(
            gene_id=f"B{b_idx}_stable_parA",
            species=sp,
            role="accessory",
            source_genome=ref_genome,
            sequence=par_a,
        ))
        disc_contigs.append(DiscoveryContig(
            contig_id=f"disc_ctg_B{b_idx}",
            discovery_sample=f"disc_sample_0{(b_idx % 2) + 1}",
            source_genome=f"disc_B{b_idx}_isolate_A",
            genes=(
                DiscoveryGene(f"disc_B{b_idx}_anchor", b_cores[0]),
                DiscoveryGene(f"disc_B{b_idx}_parB", par_b),
            ),
        ))

    # Seal raw discovery inputs so CLI `augment` can also consume them directly
    ref_meta_rows = [
        {
            "gene_id": g.gene_id,
            "species": g.species,
            "role": g.role,
            "source_genome": g.source_genome,
        }
        for g in ref_genes
    ]
    disc_meta_rows = []
    disc_fa_records = []
    for ctg in disc_contigs:
        for dg in ctg.genes:
            disc_fa_records.append((dg.gene_id, dg.sequence))
            disc_meta_rows.append({
                "contig_id": ctg.contig_id,
                "gene_id": dg.gene_id,
                "discovery_sample": ctg.discovery_sample,
                "source_genome": ctg.source_genome,
                "synteny_species": "|".join(ctg.synteny_species),
            })

    publish_provenance(
        in_dir,
        "inputs",
        {
            "reference_genes.tsv": tsv_bytes(("gene_id", "species", "role", "source_genome"), ref_meta_rows),
            "reference_genes.fa": fasta_bytes([(g.gene_id, g.sequence) for g in ref_genes]),
            "discovery_contigs.tsv": tsv_bytes(
                ("contig_id", "gene_id", "discovery_sample", "source_genome", "synteny_species"),
                disc_meta_rows,
            ),
            "discovery_contigs.fa": fasta_bytes(disc_fa_records),
        },
        {"seed": int(seed), "gene_length": int(gene_length)},
    )

    from .pangenome import load_discovery_inputs, load_reference_inputs

    loaded_ref, ref_in = load_reference_inputs(in_dir / "reference_genes.fa", in_dir / "reference_genes.tsv")
    loaded_disc, disc_in = load_discovery_inputs(in_dir / "discovery_contigs.fa", in_dir / "discovery_contigs.tsv")
    return augment_pangenome(
        loaded_ref,
        loaded_disc,
        augmented_out_dir,
        shared_identity=shared_identity,
        cluster_identity=cluster_identity,
        input_records=ref_in + disc_in,
        input_paths=(
            in_dir / "reference_genes.fa",
            in_dir / "reference_genes.tsv",
            in_dir / "discovery_contigs.fa",
            in_dir / "discovery_contigs.tsv",
        ),
    )


class _NucleotideReadMapper:
    """Exact short-read nucleotide mapper using pigeonhole 14-mer seeds + full base-by-base identity."""

    def __init__(self, clusters: Sequence[GeneCluster], read_len: int = 100, min_identity: float = 0.94):
        self.clusters = tuple(clusters)
        self.read_len = int(read_len)
        self.min_identity = float(min_identity)
        self.seed_k = 14
        # 7 disjoint 14-mers across 100 bp -> guaranteed hit for <= 6 mismatches (94% identity)
        n_seeds = max(1, self.read_len // self.seed_k)
        self.offsets = tuple(int(i * self.seed_k) for i in range(n_seeds))
        self.seq_bytes = [np.frombuffer(c.sequence.encode("ascii"), dtype=np.uint8) for c in self.clusters]
        self.index: dict[str, list[tuple[int, int]]] = {}
        for c_idx, c in enumerate(self.clusters):
            seq = c.sequence
            limit = len(seq) - self.seed_k + 1
            for pos in range(max(0, limit)):
                kmer = seq[pos:pos + self.seed_k]
                self.index.setdefault(kmer, []).append((c_idx, pos))

    def map_read(self, read_seq: str) -> tuple[str, ...]:
        rlen = len(read_seq)
        cand_starts: set[tuple[int, int]] = set()
        for off in self.offsets:
            if off + self.seed_k > rlen:
                continue
            kmer = read_seq[off:off + self.seed_k]
            for c_idx, pos in self.index.get(kmer, ()):
                start = pos - off
                if 0 <= start <= len(self.seq_bytes[c_idx]) - rlen:
                    cand_starts.add((c_idx, start))
        if not cand_starts:
            return ()
        r_arr = np.frombuffer(read_seq.encode("ascii"), dtype=np.uint8)
        best_id = self.min_identity - 1e-12
        best_by_cluster: dict[str, float] = {}
        for c_idx, start in cand_starts:
            target_slice = self.seq_bytes[c_idx][start:start + rlen]
            ident = float(np.count_nonzero(r_arr == target_slice)) / float(rlen)
            if ident >= self.min_identity:
                cid = self.clusters[c_idx].cluster_id
                if ident > best_by_cluster.get(cid, -1.0):
                    best_by_cluster[cid] = ident
                if ident > best_id:
                    best_id = ident
        if not best_by_cluster:
            return ()
        return tuple(sorted(cid for cid, ident in best_by_cluster.items() if ident >= best_id - 1e-12))


@dataclass(frozen=True)
class _TemplateProfile:
    cluster: GeneCluster
    eval_gene_id: str
    eval_genome_id: str
    eval_sequence: str
    baseline_window_classes: tuple[tuple[str, ...], ...]
    augmented_window_classes: tuple[tuple[str, ...], ...]


def _classify_catalog_roles(catalog: PangenomeCatalog) -> dict:
    """Partition catalog clusters into focal species X, sister species Y, background species, and paralogs."""
    species_set = sorted({
        c.assigned_species for c in catalog.clusters if c.assigned_species != "species_unresolved"
    })
    if len(species_set) < 2:
        raise ValueError("metapangenome simulation requires at least 2 concrete species in the catalog")

    focal = "species_X" if "species_X" in species_set else max(
        species_set,
        key=lambda sp: sum(
            1 for c in catalog.clusters
            if c.assigned_species == sp and c.source_type == "unclassified_contig_augmented"
        ),
    )
    if "species_Y" in species_set and focal != "species_Y":
        sister = "species_Y"
    else:
        focal_cores = [c for c in catalog.clusters if c.assigned_species == focal and c.source_type == "reference_core"]
        other_sp = [sp for sp in species_set if sp != focal]
        sister = max(
            other_sp,
            key=lambda sp: max(
                (
                    sequence_identity(fc.sequence, oc.sequence)
                    for fc in focal_cores
                    for oc in catalog.clusters
                    if oc.assigned_species == sp and oc.source_type == "reference_core"
                ),
                default=0.0,
            ),
        )
    backgrounds = [sp for sp in species_set if sp not in {focal, sister}]

    # Detect within-species homologous accessory paralogs (50%+ shared 100-bp prefix)
    paralog_ids: set[str] = set()
    acc_clusters = [
        c for c in catalog.clusters
        if c.source_type != "reference_core" and c.assigned_species != "species_unresolved"
    ]
    for i, a in enumerate(acc_clusters):
        for b in acc_clusters[i + 1:]:
            if a.assigned_species == b.assigned_species:
                prefix = min(200, len(a.sequence), len(b.sequence))
                if prefix >= 100 and sequence_identity(a.sequence[:prefix], b.sequence[:prefix]) >= 0.95:
                    paralog_ids.add(a.cluster_id)
                    paralog_ids.add(b.cluster_id)

    focal_ref_shift = [
        c for c in catalog.clusters
        if c.assigned_species == focal
        and c.source_type == "reference_accessory"
        and c.cluster_id not in paralog_ids
    ]
    focal_aug_shift = [
        c for c in catalog.clusters
        if c.assigned_species == focal
        and c.source_type == "unclassified_contig_augmented"
        and c.cluster_id not in paralog_ids
    ]
    unresolved = [c for c in catalog.clusters if c.assigned_species == "species_unresolved"]

    return {
        "focal": focal,
        "sister": sister,
        "backgrounds": backgrounds,
        "all_species": [focal, sister, *backgrounds],
        "paralog_ids": paralog_ids,
        "focal_ref_shift": focal_ref_shift,
        "focal_aug_shift": focal_aug_shift,
        "unresolved": unresolved,
    }


def _aggregate_drawn_windows(
    rng: np.random.Generator,
    templates: Sequence[_TemplateProfile],
    weights: np.ndarray,
    total_reads: int,
) -> tuple[dict[tuple[str, ...], int], dict[tuple[str, ...], int]]:
    """Sample exact read positions across held-out strain templates ONCE and project onto Baseline & Augmented."""
    base_counts: dict[tuple[str, ...], int] = {}
    aug_counts: dict[tuple[str, ...], int] = {}
    if total_reads <= 0 or weights.sum() <= 0:
        return base_counts, aug_counts

    probs = weights / weights.sum()
    reads_per_template = rng.multinomial(int(total_reads), probs)
    for tmpl, n_reads in zip(templates, reads_per_template):
        if n_reads <= 0:
            continue
        n_win = len(tmpl.augmented_window_classes)
        win_draws = rng.multinomial(int(n_reads), np.full(n_win, 1.0 / n_win))
        for w_idx in np.flatnonzero(win_draws):
            cnt = int(win_draws[w_idx])
            b_cls = tmpl.baseline_window_classes[w_idx]
            a_cls = tmpl.augmented_window_classes[w_idx]
            base_counts[b_cls] = base_counts.get(b_cls, 0) + cnt
            aug_counts[a_cls] = aug_counts.get(a_cls, 0) + cnt
    return base_counts, aug_counts


def simulate_regimes(
    pangenome_dir: str | Path,
    out_dir: str | Path,
    *,
    n_replicates: int = 12,
    samples_per_group: int = 5,
    reads_per_sample: int = 5000,
    rna_reads_per_sample: int = 5000,
    read_len: int = 100,
    include_rna: bool = True,
    seed: int = 20261209,
) -> dict:
    """Simulate held-out evaluation cohorts across the 3 Issue #68 regimes (+ optional paired RNA).

    Every sample's simulated short reads are drawn ONCE from independent held-out evaluation strain
    sequences (eval_strains.fa) and mapped identically against both Reference Baseline and Augmented
    Metapangenome sequences.
    """
    if n_replicates < 1 or samples_per_group < 2 or reads_per_sample < 200:
        raise ValueError("n_replicates >= 1, samples_per_group >= 2, and reads_per_sample >= 200 are required")

    pg_dir = Path(pangenome_dir)
    catalog = load_pangenome(pg_dir)
    _, pg_tsv_sha, _ = snapshot_input(pg_dir / "gene_clusters.tsv", required_seal=True)
    _, pg_fa_sha, _ = snapshot_input(pg_dir / "pangenome.fa", required_seal=True)

    roles = _classify_catalog_roles(catalog)
    focal = roles["focal"]
    sister = roles["sister"]
    backgrounds = roles["backgrounds"]
    all_species = roles["all_species"]
    paralog_ids = roles["paralog_ids"]
    focal_ref_shift_ids = {c.cluster_id for c in roles["focal_ref_shift"]}
    focal_aug_shift_ids = {c.cluster_id for c in roles["focal_aug_shift"]}

    # Build Reference Baseline vs Augmented Metapangenome exact nucleotide mappers
    baseline_clusters = [c for c in catalog.clusters if c.source_type != "unclassified_contig_augmented"]
    base_mapper = _NucleotideReadMapper(baseline_clusters, read_len=read_len, min_identity=0.94)
    aug_mapper = _NucleotideReadMapper(catalog.clusters, read_len=read_len, min_identity=0.94)

    # Create disjoint held-out evaluation strain sequences (~99.83% identity via interior strain SNP)
    # Place strain SNP at center (len // 2) so conserved sister-core/paralog ties stay symmetric
    templates: list[_TemplateProfile] = []
    eval_fasta_records: list[tuple[str, str]] = []
    species_eval_genomes: dict[str, set[str]] = {sp: set() for sp in all_species}

    for cl in catalog.clusters:
        # Sister species Y is absent in Regime 3 (and 0 in Regimes 1-2 so Y never generates reads;
        # we still define Y's held-out strain record cleanly for completeness)
        host_sp = focal if cl.assigned_species == "species_unresolved" else cl.assigned_species
        strain_tag = "strain1" if cl.cluster_id in focal_aug_shift_ids else "strain0"
        eval_genome = f"eval_{host_sp}_{strain_tag}"
        species_eval_genomes[host_sp].add(eval_genome)

        mid = len(cl.sequence) // 2
        eval_seq = _mutate_positions(cl.sequence, (mid,))
        eval_gid = f"{eval_genome}__{cl.cluster_id}"
        eval_fasta_records.append((eval_gid, eval_seq))

        n_win = max(1, len(eval_seq) - read_len + 1)
        b_wins = tuple(base_mapper.map_read(eval_seq[w:w + read_len]) for w in range(n_win))
        a_wins = tuple(aug_mapper.map_read(eval_seq[w:w + read_len]) for w in range(n_win))
        templates.append(_TemplateProfile(
            cluster=cl,
            eval_gene_id=eval_gid,
            eval_genome_id=eval_genome,
            eval_sequence=eval_seq,
            baseline_window_classes=b_wins,
            augmented_window_classes=a_wins,
        ))

    # Pre- define sample IDs and verify strict non-overlap with discovery/catalog samples & genomes
    planned_samples: set[str] = set()
    for regime in REGIMES:
        short = regime.split("_")[1]
        for rep in range(n_replicates):
            for cond in ("control", "treated"):
                for idx in range(samples_per_group):
                    planned_samples.add(f"eval_reg{short}_r{rep:02d}_{cond}_{idx:02d}")
    planned_genomes = {g for gs in species_eval_genomes.values() for g in gs}
    check_train_eval_independence(catalog, planned_samples, planned_genomes)

    # Background loads (constant absolute cellular loads across conditions in all 3 regimes)
    bg_loads = {
        sp: float(val)
        for sp, val in zip(backgrounds, np.linspace(26.0, 18.0, max(1, len(backgrounds))))
    }

    # Define regime-level cellular loads and per-cluster true carriage + RNA transcriptional fold changes
    def _regime_spec(regime: str) -> tuple[dict[str, dict[str, float]], dict[str, tuple[float, float, float]]]:
        if regime == REGIME_1:
            # Species X constant cellular abundance; accessory strain ratio shifts 10% -> 80%
            loads = {
                "control": {focal: 24.0, sister: 0.0, **bg_loads},
                "treated": {focal: 24.0, sister: 0.0, **bg_loads},
            }
        elif regime == REGIME_2:
            # Species X cellular load increases 2.5x (12.0 -> 30.0); intra-species strain ratio fixed 50% -> 50%
            loads = {
                "control": {focal: 12.0, sister: 0.0, **bg_loads},
                "treated": {focal: 30.0, sister: 0.0, **bg_loads},
            }
        elif regime == REGIME_3:
            # Sister species Y completely absent (0.0); focal X present and carries shifting shared mobile homolog
            loads = {
                "control": {focal: 26.0, sister: 0.0, **bg_loads},
                "treated": {focal: 26.0, sister: 0.0, **bg_loads},
            }
        else:
            raise ValueError(f"unknown regime {regime!r}")

        # Per-cluster (carriage_control, carriage_treated, true_rna_lfc_log2)
        gene_spec: dict[str, tuple[float, float, float]] = {}
        aug_shift_sorted = sorted(focal_aug_shift_ids)
        ref_shift_sorted = sorted(focal_ref_shift_ids)
        first_bg_paralog = next(
            (
                c.cluster_id for c in catalog.clusters
                if backgrounds and c.assigned_species == backgrounds[0] and c.source_type == "reference_accessory"
            ),
            None,
        )

        for cl in catalog.clusters:
            cid = cl.cluster_id
            if cl.source_type == "reference_core":
                gene_spec[cid] = (1.0, 1.0, 0.0)
            elif cl.assigned_species == "species_unresolved":
                if regime == REGIME_3:
                    gene_spec[cid] = (0.15, 0.75, 0.0)
                else:
                    gene_spec[cid] = (0.30, 0.30, 0.0)
            elif cid in focal_aug_shift_ids:
                if regime == REGIME_1:
                    # First novel shifting gene is constitutively expressed (0.0 RNA LFC despite +3.0 DNA copy gain!);
                    # remaining novel shifting genes are transcriptionally induced (~5.3x = +2.4 log2 per DNA copy)
                    rna_lfc = 0.0 if cid == aug_shift_sorted[0] else 2.4
                    gene_spec[cid] = (0.10, 0.85, rna_lfc)
                else:
                    gene_spec[cid] = (0.50, 0.50, 0.0)
            elif cid in focal_ref_shift_ids:
                if regime == REGIME_1:
                    rna_lfc = 2.4 if (ref_shift_sorted and cid == ref_shift_sorted[0]) else 0.0
                    gene_spec[cid] = (0.90, 0.15, rna_lfc)
                else:
                    gene_spec[cid] = (0.50, 0.50, 0.0)
            elif cid in paralog_ids or cl.assigned_species in backgrounds:
                rna_lfc = 2.4 if (regime == REGIME_1 and cid == first_bg_paralog) else 0.0
                gene_spec[cid] = (0.50, 0.50, rna_lfc)
            else:
                gene_spec[cid] = (0.50, 0.50, 0.0)
        return loads, gene_spec

    rng = np.random.default_rng(seed)
    sample_truth_rows: list[dict] = []
    gene_truth_rows: list[dict] = []
    dna_base_rows: list[dict] = []
    dna_aug_rows: list[dict] = []
    rna_base_rows: list[dict] = []
    rna_aug_rows: list[dict] = []

    for regime in REGIMES:
        short = regime.split("_")[1]
        loads_by_cond, gene_spec = _regime_spec(regime)

        # Record gene-level ground truth for this regime
        for cl in catalog.clusters:
            c_ctrl, c_trt, rna_lfc = gene_spec[cl.cluster_id]
            host_sp = cl.assigned_species
            is_testable_acc = (
                cl.source_type != "reference_core"
                and host_sp not in {"species_unresolved", sister}
            )
            c_da = 1 if (is_testable_acc and abs(c_trt - c_ctrl) > 1e-9) else 0
            c_lfc = float(np.log2(c_trt / c_ctrl)) if (c_ctrl > 0 and c_trt > 0) else 0.0
            gene_truth_rows.append({
                "regime": regime,
                "cluster_id": cl.cluster_id,
                "species": host_sp,
                "source_type": cl.source_type,
                "true_carriage_control": f"{c_ctrl:.6f}",
                "true_carriage_treated": f"{c_trt:.6f}",
                "true_carriage_da": c_da,
                "true_carriage_lfc": f"{c_lfc:.6f}",
                "true_rna_lfc": f"{rna_lfc:.6f}",
                "true_rna_de": 1 if abs(rna_lfc) > 1e-9 else 0,
            })

        # Compute true species log2 fold-change relative to constant background loads
        for rep in range(n_replicates):
            for cond in ("control", "treated"):
                nom_loads = loads_by_cond[cond]
                for idx in range(samples_per_group):
                    sample_id = f"eval_reg{short}_r{rep:02d}_{cond}_{idx:02d}"
                    # Sample-specific biological dispersion on positive species loads (0 stays exact 0!)
                    sample_loads: dict[str, float] = {}
                    for sp in all_species:
                        base_load = nom_loads[sp]
                        if base_load <= 0.0:
                            sample_loads[sp] = 0.0
                        else:
                            sample_loads[sp] = float(base_load * np.exp(rng.normal(0.0, 0.06)))
                    tot_load = sum(sample_loads.values())
                    for sp in all_species:
                        c0 = loads_by_cond["control"][sp]
                        c1 = loads_by_cond["treated"][sp]
                        sp_da = 1 if (c0 > 0 and c1 > 0 and abs(c1 - c0) > 1e-9) else 0
                        sp_lfc = float(np.log2(c1 / c0)) if (c0 > 0 and c1 > 0) else 0.0
                        active_genomes = "|".join(sorted(species_eval_genomes[sp])) if sample_loads[sp] > 0 else ""
                        sample_truth_rows.append({
                            "regime": regime,
                            "replicate": rep,
                            "sample_id": sample_id,
                            "condition": cond,
                            "species": sp,
                            "true_cellular_load": f"{sample_loads[sp]:.6f}",
                            "true_rel_abundance": f"{(sample_loads[sp] / tot_load if tot_load > 0 else 0.0):.6f}",
                            "true_species_da": sp_da,
                            "true_species_lfc": f"{sp_lfc:.6f}",
                            "source_genomes": active_genomes,
                        })

                    # Build DNA & paired RNA template read weights for this sample
                    dna_weights = np.zeros(len(templates), dtype=float)
                    rna_weights = np.zeros(len(templates), dtype=float)
                    for t_idx, tmpl in enumerate(templates):
                        cl = tmpl.cluster
                        host_sp = focal if cl.assigned_species == "species_unresolved" else cl.assigned_species
                        sp_load = sample_loads[host_sp]
                        if sp_load <= 0.0:
                            continue
                        c_ctrl, c_trt, rna_lfc = gene_spec[cl.cluster_id]
                        carriage = c_ctrl if cond == "control" else c_trt
                        if cl.source_type != "reference_core" and carriage > 0:
                            carriage = float(carriage * np.exp(rng.normal(0.0, 0.04)))
                        dna_mass = sp_load * carriage * float(cl.length_bp)
                        dna_weights[t_idx] = dna_mass
                        if include_rna:
                            tx_rate = (2.0 ** rna_lfc) if cond == "treated" else 1.0
                            tx_rate *= float(np.exp(rng.normal(0.0, 0.05)))
                            rna_weights[t_idx] = dna_mass * tx_rate

                    b_dna, a_dna = _aggregate_drawn_windows(rng, templates, dna_weights, reads_per_sample)
                    for cls, cnt in sorted(b_dna.items()):
                        dna_base_rows.append({
                            "regime": regime,
                            "replicate": rep,
                            "sample_id": sample_id,
                            "condition": cond,
                            "candidates": "|".join(cls) if cls else "#unmapped",
                            "reads": cnt,
                        })
                    for cls, cnt in sorted(a_dna.items()):
                        dna_aug_rows.append({
                            "regime": regime,
                            "replicate": rep,
                            "sample_id": sample_id,
                            "condition": cond,
                            "candidates": "|".join(cls) if cls else "#unmapped",
                            "reads": cnt,
                        })

                    if include_rna:
                        b_rna, a_rna = _aggregate_drawn_windows(rng, templates, rna_weights, rna_reads_per_sample)
                        for cls, cnt in sorted(b_rna.items()):
                            rna_base_rows.append({
                                "regime": regime,
                                "replicate": rep,
                                "sample_id": sample_id,
                                "condition": cond,
                                "candidates": "|".join(cls) if cls else "#unmapped",
                                "reads": cnt,
                            })
                        for cls, cnt in sorted(a_rna.items()):
                            rna_aug_rows.append({
                                "regime": regime,
                                "replicate": rep,
                                "sample_id": sample_id,
                                "condition": cond,
                                "candidates": "|".join(cls) if cls else "#unmapped",
                                "reads": cnt,
                            })

    artifacts: dict[str, bytes] = {
        "eval_strains.fa": fasta_bytes(eval_fasta_records),
        "sample_truth.tsv": tsv_bytes(SAMPLE_TRUTH_COLUMNS, sample_truth_rows),
        "gene_truth.tsv": tsv_bytes(GENE_TRUTH_COLUMNS, gene_truth_rows),
        "dna_equivalence_baseline.tsv": tsv_bytes(EQUIV_COLUMNS, dna_base_rows),
        "dna_equivalence_augmented.tsv": tsv_bytes(EQUIV_COLUMNS, dna_aug_rows),
    }
    if include_rna:
        artifacts["rna_equivalence_baseline.tsv"] = tsv_bytes(EQUIV_COLUMNS, rna_base_rows)
        artifacts["rna_equivalence_augmented.tsv"] = tsv_bytes(EQUIV_COLUMNS, rna_aug_rows)

    record = {
        "schema_version": 1,
        "pangenome_dir": str(pg_dir),
        "pangenome_gene_clusters_sha256": pg_tsv_sha,
        "pangenome_fasta_sha256": pg_fa_sha,
        "regimes": list(REGIMES),
        "n_replicates": int(n_replicates),
        "samples_per_group": int(samples_per_group),
        "reads_per_sample": int(reads_per_sample),
        "rna_reads_per_sample": int(rna_reads_per_sample) if include_rna else 0,
        "read_len": int(read_len),
        "include_rna": bool(include_rna),
        "seed": int(seed),
        "focal_species": focal,
        "absent_sister_species": sister,
        "eval_samples": sorted(planned_samples),
        "eval_source_genomes": sorted(planned_genomes),
    }
    return publish_provenance(
        out_dir,
        "simulate",
        artifacts,
        record,
        inputs=(pg_dir / "gene_clusters.tsv", pg_dir / "pangenome.fa"),
    )
