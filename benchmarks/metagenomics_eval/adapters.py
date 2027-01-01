"""Standardized output parsers and ground-truth alignment adapters.

Converts outputs from:
  - Kraken2 (`--report` and optional per-read `--output`)
  - Bracken (per-sample `.bracken` and `combine_bracken_outputs.py` merged tables)
  - Centrifuger (`--per-read` LCA, `even-split`, and `centrifuger-quant` formats 0 & 3)
  - EasyMetagenome (`KneadData` QC tables/logs, `Kraken2+Bracken`, `MetaPhlAn 4` single/merged profiles, `MEGAHIT` contigs)
  - `unclassified_meta` (`taxa-table`, `panel-quant`, `taxa-table --merge-panel`, and `full-pipeline` directories)

into a uniform `MethodProfile` aligned to ground truth.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from collections.abc import Set
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd

from unclassified_meta import extract, manifest, panel, taxa
from unclassified_meta.io_utils import normalise_read_id, open_text

RANK_TO_MPA_PREFIX = {
    "D": "k__",
    "K": "k__",
    "P": "p__",
    "C": "c__",
    "O": "o__",
    "F": "f__",
    "G": "g__",
    "S": "s__",
}
PANEL_CLASSIFIERS = frozenset({"kraken2", "centrifuger"})
UNRESOLVED_CLASSES = frozenset({"unmatched", "like", "protein_like"})
RANK_RESOLVED_CLASSES = frozenset({"", "taxon", "same", "reference"})
MPA_RANK_ORDER = ("k__", "p__", "c__", "o__", "f__", "g__", "s__", "t__")
RANK_FULL_NAMES = {
    "D": {"superkingdom", "domain", "d"},
    "K": {"kingdom", "k"},
    "P": {"phylum", "p"},
    "C": {"class", "c"},
    "O": {"order", "o"},
    "F": {"family", "f"},
    "G": {"genus", "g"},
    "S": {"species", "s"},
}


@dataclass
class TruthContext:
    """Ground-truth reference metadata used to align method features cleanly."""

    truth_df: pd.DataFrame
    samples: list[str]
    microbial_taxids: set[str]
    taxon_names: dict[str, str]
    name_to_taxid: dict[str, str]
    ref_acc_to_taxid: dict[str, str] = field(default_factory=dict)
    truth_microbial_seqs: dict[str, str] = field(default_factory=dict)
    truth_decoy_seqs: dict[str, str] = field(default_factory=dict)
    decoy_taxids: set[str] = field(default_factory=lambda: {"33092", "9606"})
    decoy_totals: dict[str, float] = field(default_factory=dict)
    manifest: dict[str, Any] = field(default_factory=dict)


ProportionScale = Literal["total_input", "microbial_composition"]


@dataclass
class MethodProfile:
    """Standardized taxon/feature x sample representation for benchmark scoring."""

    method: str
    rank: str
    samples: list[str]
    counts: pd.DataFrame | None
    proportions: pd.DataFrame
    feature_meta: pd.DataFrame
    qc_stats: pd.DataFrame | None = None
    assembly_stats: pd.DataFrame | None = None
    resources: dict[str, Any] = field(default_factory=dict)
    # One entry per input fragment, including fragments with no call at this rank.
    read_assignments: dict[str, dict[str, Set[str]]] | None = None
    sample_totals: dict[str, float] | None = None
    proportion_scale: ProportionScale | None = None

    def __post_init__(self) -> None:
        if self.proportion_scale is None:
            self.proportion_scale = "total_input" if self.counts is not None else "microbial_composition"
        elif self.proportion_scale not in ("total_input", "microbial_composition"):
            raise ValueError(
                f"{self.method}: proportion_scale must be 'total_input' or 'microbial_composition', "
                f"got {self.proportion_scale!r}"
            )


def _read_fasta_dict(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur: str | None = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def load_truth_context(
    truth_path: str | Path,
    *,
    ref_taxid_map: str | Path | None = None,
    truth_microbial_fa: str | Path | None = None,
    truth_decoys_fa: str | Path | None = None,
    mock_manifest: str | Path | None = None,
) -> TruthContext:
    """Load `truth.tsv` and optional companion reference maps from a mock benchmark directory."""
    tp = Path(truth_path)
    df = pd.read_csv(tp, sep="\t", dtype={"sample": str, "taxon_id": str, "sister_taxid": str})
    df["sister_taxid"] = df["sister_taxid"].fillna("")
    dup = df.duplicated(["sample", "taxon_id"], keep=False)
    if dup.any():
        pairs = sorted(set(zip(df.loc[dup, "sample"], df.loc[dup, "taxon_id"])))
        raise ValueError(f"{tp}: duplicate (sample, taxon_id) truth rows: {pairs[:5]}")
    base = tp.parent

    if ref_taxid_map is None and (base / "db_split" / "ref_taxid_map.tsv").exists():
        ref_taxid_map = base / "db_split" / "ref_taxid_map.tsv"
    if truth_microbial_fa is None and (base / "truth_genomes" / "truth_microbial.fa").exists():
        truth_microbial_fa = base / "truth_genomes" / "truth_microbial.fa"
    if truth_decoys_fa is None and (base / "truth_genomes" / "truth_decoys.fa").exists():
        truth_decoys_fa = base / "truth_genomes" / "truth_decoys.fa"
    if mock_manifest is None and (base / "truth_genomes" / "mock_manifest.json").exists():
        mock_manifest = base / "truth_genomes" / "mock_manifest.json"

    taxon_names = dict(zip(df["taxon_id"], df["taxon_name"]))
    name_to_taxid = {str(n).strip().lower(): str(t) for t, n in taxon_names.items()}
    ref_acc_to_taxid: dict[str, str] = {}

    if ref_taxid_map is not None and Path(ref_taxid_map).exists():
        rm = pd.read_csv(ref_taxid_map, sep="\t", dtype=str, keep_default_na=False)
        for r in rm.itertuples(index=False):
            if getattr(r, "ref_accession", ""):
                ref_acc_to_taxid[r.ref_accession] = r.taxon_id

    microbial_seqs: dict[str, str] = {}
    if truth_microbial_fa is not None and Path(truth_microbial_fa).exists():
        for hdr_id, seq in _read_fasta_dict(Path(truth_microbial_fa)).items():
            tid = hdr_id.removeprefix("truth_")
            microbial_seqs[tid] = seq

    decoy_seqs: dict[str, str] = {}
    if truth_decoys_fa is not None and Path(truth_decoys_fa).exists():
        for hdr_id, seq in _read_fasta_dict(Path(truth_decoys_fa)).items():
            decoy_seqs[hdr_id.removeprefix("decoy_")] = seq

    mf_data: dict[str, Any] = {}
    if mock_manifest is not None and Path(mock_manifest).exists():
        mf_data = json.loads(Path(mock_manifest).read_text())

    samples = list(dict.fromkeys(df["sample"].tolist()))
    decoy_totals: dict[str, float] = {}
    auto_decoys_tsv = base / "truth_decoys.tsv"
    if auto_decoys_tsv.is_file():
        ddf = pd.read_csv(auto_decoys_tsv, sep="\t")
        for s in samples:
            if s in ddf.columns:
                decoy_totals[s] = float(pd.to_numeric(ddf[s], errors="coerce").fillna(0.0).sum())

    return TruthContext(
        truth_df=df,
        samples=samples,
        microbial_taxids=set(taxon_names),
        taxon_names=taxon_names,
        name_to_taxid=name_to_taxid,
        ref_acc_to_taxid=ref_acc_to_taxid,
        truth_microbial_seqs=microbial_seqs,
        truth_decoy_seqs=decoy_seqs,
        decoy_totals=decoy_totals,
        manifest=mf_data,
    )


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _build_kmer_set(seq: str, k: int = 21) -> set[str]:
    s = seq.upper()
    rc = _revcomp(s)
    out = set()
    for strand in (s, rc):
        for i in range(0, len(strand) - k + 1):
            km = strand[i:i + k]
            if "N" not in km:
                out.add(km)
    return out


def _align_seqs_to_truth(
    query_seqs: list[str],
    truth_ctx: TruthContext,
    k: int = 21,
    min_containment: float = 0.25,
) -> tuple[str | None, str]:
    """Map de novo sequences (e.g. unmatched panel contigs) to truth genomes via k-mer containment."""
    if not query_seqs or (not truth_ctx.truth_microbial_seqs and not truth_ctx.truth_decoy_seqs):
        return None, "unmapped_fp"

    q_kmers: set[str] = set()
    for seq in query_seqs:
        s = seq.upper()
        for i in range(0, len(s) - k + 1):
            km = s[i:i + k]
            if "N" not in km:
                q_kmers.add(km)
    if not q_kmers:
        return None, "unmapped_fp"

    best_key: str | None = None
    best_rule = "unmapped_fp"
    best_score = 0.0

    for tid, ref_seq in truth_ctx.truth_microbial_seqs.items():
        r_kmers = _build_kmer_set(ref_seq, k=k)
        frac = len(q_kmers & r_kmers) / len(q_kmers)
        if frac > best_score:
            best_score = frac
            best_key = tid
            db_status = ""
            rows = truth_ctx.truth_df[truth_ctx.truth_df["taxon_id"] == tid]
            if not rows.empty:
                db_status = str(rows.iloc[0]["db_status"])
            if db_status == "held_out":
                best_rule = "sequence_alignment_held_out"
            elif db_status.startswith("viral"):
                best_rule = "sequence_alignment_viral"
            else:
                best_rule = "sequence_alignment_microbial"
        elif frac == best_score:
            best_key = None

    for did, ref_seq in truth_ctx.truth_decoy_seqs.items():
        r_kmers = _build_kmer_set(ref_seq, k=k)
        frac = len(q_kmers & r_kmers) / len(q_kmers)
        if frac > best_score:
            best_score = frac
            best_key = f"decoy:{did}"
            best_rule = "sequence_alignment_decoy"
        elif frac == best_score:
            best_key = None

    if best_score >= min_containment and best_key is not None:
        return best_key, best_rule
    return None, "unmapped_fp"


def _normalize_proportions(
    counts: pd.DataFrame,
    sample_totals: dict[str, float] | None = None,
) -> pd.DataFrame:
    if counts.empty:
        return counts.copy()
    sums = counts.sum(axis=0).astype(float)
    props = counts.astype(float).copy()
    for col in props.columns:
        tot = float(sums[col])
        if sample_totals and col in sample_totals and pd.notna(sample_totals[col]) and float(sample_totals[col]) > 0:
            tot = max(tot, float(sample_totals[col]))
        props[col] = props[col] / tot if tot > 0 else 0.0
    return props


def _scale_proportions(props: pd.DataFrame) -> pd.DataFrame:
    """Preserve unassigned residual when proportions sum to <= 1; scale 0..100 percentages by 1/100."""
    if props.empty:
        return props.copy()
    out = props.astype(float).copy()
    for col in out.columns:
        tot = float(out[col].sum())
        if tot <= 1.0 + 1e-6:
            continue
        if tot <= 100.0 + 1e-4:
            out[col] = out[col] / 100.0
        else:
            out[col] = out[col] / tot
    return out


def _align_and_aggregate(
    raw_counts: pd.DataFrame | None,
    raw_props: pd.DataFrame | None,
    raw_meta: pd.DataFrame,
    samples: list[str],
    truth_ctx: TruthContext | None,
    contig_seqs_by_feature: dict[str, list[str]] | None = None,
    *,
    preserve_panel_evidence: bool = False,
    sample_totals: dict[str, float] | None = None,
) -> tuple[pd.DataFrame | None, pd.DataFrame, pd.DataFrame]:
    """Map raw features to canonical truth keys and aggregate duplicate mappings."""
    if raw_meta.empty:
        empty_df = pd.DataFrame(0.0, index=pd.Index([], name="feature_key"), columns=samples)
        meta_cols = ["feature_key", "raw_feature_ids", "taxon_id", "label", "rank", "source", "identity_class", "match_rule"]
        return (empty_df.copy() if raw_counts is not None else None), empty_df, pd.DataFrame(columns=meta_cols)

    sequence_assessed = bool(contig_seqs_by_feature and truth_ctx and truth_ctx.truth_microbial_seqs)
    records = []
    for row in raw_meta.itertuples(index=False):
        fid = str(row.raw_feature_id)
        tid = str(getattr(row, "taxon_id", "") or getattr(row, "taxid", "") or "").strip().removeprefix("taxid:")
        label = str(getattr(row, "label", "") or fid)
        rank = str(getattr(row, "rank", "") or "")
        source = str(getattr(row, "source", "") or "")
        icls = str(getattr(row, "identity_class", "") or "").strip()
        acc = str(getattr(row, "ref_accession", "") or "").strip()

        is_unresolved_panel = (icls in UNRESOLVED_CLASSES) or (
            icls not in RANK_RESOLVED_CLASSES
            and not (preserve_panel_evidence and source == "panel" and icls in PANEL_CLASSIFIERS)
        )

        sequence_truth_key = ""
        if is_unresolved_panel:
            key, rule = f"unresolved:{fid}", "unresolved_at_rank"
            if truth_ctx is not None and contig_seqs_by_feature and fid in contig_seqs_by_feature:
                origin, _ = _align_seqs_to_truth(contig_seqs_by_feature[fid], truth_ctx)
                sequence_truth_key = origin or ""
        else:
            key = tid or fid
            rule = "raw_taxid" if tid else "raw_feature"
            if truth_ctx is not None:
                if tid:
                    if tid in truth_ctx.decoy_taxids:
                        key, rule = f"decoy:taxid_{tid}", "decoy_taxid"
                    else:
                        rule = "exact_taxid" if tid in truth_ctx.microbial_taxids else "unmatched_taxid"
                elif acc and acc in truth_ctx.ref_acc_to_taxid:
                    key, rule = truth_ctx.ref_acc_to_taxid[acc], "ref_accession_match"
                elif label.strip().lower() in truth_ctx.name_to_taxid:
                    key, rule = truth_ctx.name_to_taxid[label.strip().lower()], "taxon_name_match"
            if preserve_panel_evidence and source == "panel" and icls in PANEL_CLASSIFIERS:
                key = f"panel:{fid}"

        records.append({
            "feature_key": key,
            "raw_feature_id": fid,
            "taxon_id": tid,
            "label": label,
            "rank": rank,
            "source": source,
            "identity_class": icls,
            "match_rule": rule,
            "sequence_truth_key": sequence_truth_key,
        })

    map_df = pd.DataFrame(records)
    key_of = dict(zip(map_df["raw_feature_id"], map_df["feature_key"]))

    agg_counts: pd.DataFrame | None = None
    if raw_counts is not None:
        tmp = raw_counts.reindex(columns=samples, fill_value=0.0).copy()
        tmp["_key"] = [key_of[f] for f in tmp.index]
        agg_counts = tmp.groupby("_key", sort=False).sum()
        agg_counts.index.name = "feature_key"
        # Drop pure-zero competitor rows (e.g. unused |reference competitors in panel-build)
        nonzero = agg_counts.abs().sum(axis=1) > 0
        agg_counts = agg_counts.loc[nonzero]

    if raw_props is not None:
        tmp_p = raw_props.reindex(columns=samples, fill_value=0.0).copy()
        tmp_p["_key"] = [key_of[f] for f in tmp_p.index]
        agg_props = tmp_p.groupby("_key", sort=False).sum()
        agg_props.index.name = "feature_key"
        nonzero_p = agg_props.abs().sum(axis=1) > 0
        if agg_counts is not None:
            keep_idx = agg_counts.index.union(agg_props.index[nonzero_p], sort=False)
            agg_counts = agg_counts.reindex(keep_idx, fill_value=0.0)
            agg_props = _scale_proportions(agg_props.reindex(keep_idx, fill_value=0.0))
        else:
            agg_props = _scale_proportions(agg_props.loc[nonzero_p])
    else:
        assert agg_counts is not None
        agg_props = _normalize_proportions(agg_counts, sample_totals=sample_totals)

    keep_keys = set(agg_props.index)
    meta_rows = []
    for k, grp in map_df[map_df["feature_key"].isin(keep_keys)].groupby("feature_key", sort=False):
        meta_rows.append({
            "feature_key": k,
            "raw_feature_ids": ";".join(grp["raw_feature_id"].tolist()),
            "taxon_id": next((x for x in grp["taxon_id"] if x), ""),
            "label": grp["label"].iloc[0],
            "rank": grp["rank"].iloc[0],
            "source": ";".join(dict.fromkeys(grp["source"].tolist())),
            "identity_class": ";".join(dict.fromkeys(grp["identity_class"].tolist())),
            "match_rule": ";".join(dict.fromkeys(grp["match_rule"].tolist())),
            "sequence_truth_key": grp["sequence_truth_key"].iloc[0],
        })
    meta_out = pd.DataFrame(meta_rows)
    if not sequence_assessed and "sequence_truth_key" in meta_out:
        meta_out = meta_out.drop(columns="sequence_truth_key")
    if not meta_out.empty:
        meta_out = meta_out.set_index("feature_key").loc[list(agg_props.index)].reset_index()
    return agg_counts, agg_props, meta_out


# ------------------------------------------------------------------ Kraken2 & Bracken


def parse_kraken2_reports(
    reports: dict[str, str | Path],
    rank: str = "S",
    drop_lineage: tuple[str, ...] = (),
    *,
    per_read_outputs: dict[str, str | Path] | None = None,
    truth_ctx: TruthContext | None = None,
    method_name: str = "kraken2",
) -> MethodProfile:
    """Parse Kraken2 `.kreport` files using `unclassified_meta.taxa.parse_report`."""
    samples = list(reports)
    parsed = {
        s: taxa.parse_report(Path(p), rank=rank, drop=drop_lineage, report_format="kraken2")
        for s, p in reports.items()
    }
    all_tids = sorted({t for rep in parsed.values() for t in rep.counts})
    names = {}
    for rep in parsed.values():
        names.update(rep.names)

    raw_counts = pd.DataFrame(
        {s: [float(parsed[s].counts.get(t, 0)) for t in all_tids] for s in samples},
        index=all_tids,
    )
    raw_meta = pd.DataFrame([
        {
            "raw_feature_id": t,
            "taxon_id": t,
            "label": names.get(t, t),
            "rank": rank,
            "source": "kraken2",
            "identity_class": "taxon",
            "ref_accession": "",
        }
        for t in all_tids
    ])
    qc_df = pd.DataFrame([{"sample": s, **parsed[s].ledger} for s in samples])

    read_assigns: dict[str, dict[str, Set[str]]] | None = None
    if per_read_outputs:
        read_assigns = {}
        for s, p in per_read_outputs.items():
            # A read can hit below or above the scored rank in the Kraken output.
            # Project descendants via the same report tree used for the count table.
            projected = {}
            lineage = []
            dropped = {value.lower() for value in drop_lineage}
            for _, _, _, _, tid, depth, name in taxa._rows(reports[s]):
                del lineage[depth:]
                at_rank = tid if tid in parsed[s].counts else (lineage[-1] if lineage else None)
                if tid.lower() in dropped or name.lower() in dropped:
                    at_rank = None
                lineage.append(at_rank)
                projected[tid] = at_rank

            assigns: dict[str, Set[str]] = {}
            no_call: frozenset[str] = frozenset()
            with open_text(p) as fh:
                for line in fh:
                    if not line.strip():
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 3 or f[0] not in ("U", "C"):
                        raise ValueError(f"{p}: malformed Kraken2 per-read row")
                    rid = normalise_read_id(f[1])
                    if rid in assigns:
                        raise ValueError(f"{p}: duplicate fragment {rid}")
                    assigns[rid] = no_call
                    if f[0] == "C":
                        raw = f[2].strip()
                        named = re.search(r"\(taxid (\d+)\)$", raw)
                        tid = named.group(1) if named else raw
                        if tid not in projected:
                            raise ValueError(f"{p}: taxon {tid} is missing from the report for {s}")
                        if projected[tid] is not None:
                            assigns[rid] = {projected[tid]}
            if len(assigns) != parsed[s].ledger["input_fragments"]:
                raise ValueError(f"{p}: fragment total does not match the report for {s}")
            read_assigns[s] = assigns

    sample_totals = {
        s: float(parsed[s].ledger["input_fragments"])
        for s in samples
        if parsed[s].ledger.get("input_fragments", 0) > 0
    } or None
    counts, props, meta = _align_and_aggregate(
        raw_counts, None, raw_meta, samples, truth_ctx, sample_totals=sample_totals,
    )
    return MethodProfile(
        method=method_name,
        rank=rank,
        samples=samples,
        counts=counts,
        proportions=props,
        feature_meta=meta,
        qc_stats=qc_df,
        read_assignments=read_assigns,
        sample_totals=sample_totals,
    )


def parse_bracken(
    inputs: dict[str, str | Path] | str | Path,
    rank: str = "S",
    *,
    drop_taxids: tuple[str, ...] = (),
    truth_ctx: TruthContext | None = None,
    method_name: str = "bracken",
) -> MethodProfile:
    """Parse per-sample `.bracken` files or a `combine_bracken_outputs.py` merged TSV."""
    drop_set = set(drop_taxids)
    counts_by_sample: dict[str, dict[str, float]] = {}
    names: dict[str, str] = {}

    if isinstance(inputs, (str, Path)):
        p = Path(inputs)
        df = pd.read_csv(p, sep="\t", dtype={"taxonomy_id": str})
        if "taxonomy_lvl" in df.columns:
            df = df[df["taxonomy_lvl"].astype(str).str.upper() == rank.upper()]
        num_cols = [c for c in df.columns if c.endswith("_num")]
        if not num_cols:
            raise ValueError(f"{p}: expected *_num columns from combine_bracken_outputs.py")
        samples = [c[:-4] for c in num_cols]
        for s, col in zip(samples, num_cols):
            counts_by_sample[s] = {}
            for tid, name, count in df[["taxonomy_id", "name", col]].itertuples(index=False, name=None):
                tid = str(tid).strip()
                if tid in drop_set:
                    continue
                names[tid] = str(name)
                counts_by_sample[s][tid] = float(count)
    else:
        samples = list(inputs)
        for s, path in inputs.items():
            df = pd.read_csv(path, sep="\t", dtype={"taxonomy_id": str})
            if "taxonomy_lvl" in df.columns:
                df = df[df["taxonomy_lvl"].astype(str).str.upper() == rank.upper()]
            counts_by_sample[s] = {}
            for r in df.itertuples(index=False):
                tid = str(r.taxonomy_id).strip()
                if tid in drop_set:
                    continue
                names[tid] = str(r.name)
                counts_by_sample[s][tid] = float(r.new_est_reads)

    all_tids = sorted({t for d in counts_by_sample.values() for t in d})
    raw_counts = pd.DataFrame(
        {s: [counts_by_sample[s].get(t, 0.0) for t in all_tids] for s in samples},
        index=all_tids,
    )
    raw_meta = pd.DataFrame([
        {
            "raw_feature_id": t,
            "taxon_id": t,
            "label": names.get(t, t),
            "rank": rank,
            "source": "bracken",
            "identity_class": "taxon",
            "ref_accession": "",
        }
        for t in all_tids
    ])
    counts, props, meta = _align_and_aggregate(raw_counts, None, raw_meta, samples, truth_ctx)
    return MethodProfile(
        method=method_name,
        rank=rank,
        samples=samples,
        counts=counts,
        proportions=props,
        feature_meta=meta,
    )


# ------------------------------------------------------------------ Centrifuger (LCA, Even-Split, Quant)


def parse_centrifuger_per_read(
    per_read_files: dict[str, str | Path],
    nodes: str | Path,
    names: str | Path,
    rank: str = "S",
    drop_lineage: tuple[str, ...] = (),
    *,
    mode: str = "lca",
    min_score: int = 0,
    min_hitlen: int = 0,
    truth_ctx: TruthContext | None = None,
    method_name: str | None = None,
) -> MethodProfile:
    """Parse Centrifuger/Centrifuge per-read files using either 'lca' or 'even_split' assignment."""
    if mode not in ("lca", "even_split"):
        raise ValueError(f"mode must be 'lca' or 'even_split', got {mode!r}")
    tax = taxa.Taxonomy(nodes)
    target_ranks = taxa.RANK_NAMES[rank]
    wanted_drop = {d.strip().lower() for d in drop_lineage if d.strip()}
    _, by_name = taxa.scan_names(names, want_names=wanted_drop) if wanted_drop else ({}, {})
    drop_ids = set().union(*by_name.values()) if by_name else set()
    drop_ids |= {d for d in wanted_drop if d in tax.parent}

    def resolve(tid: str) -> tuple[str, str | None]:
        path = tax.path(tid)
        if not path:
            return "unknown", None
        if drop_ids.intersection(path):
            return "dropped", None
        at = next((t for t in path if tax.rank.get(t) in target_ranks), None)
        return ("kept", at) if at else ("unresolved", None)

    samples = list(per_read_files)
    counts_by_sample: dict[str, dict[str, float]] = {s: defaultdict(float) for s in samples}
    qc_rows = []
    read_assigns: dict[str, dict[str, Set[str]]] = {}

    for s, p in per_read_files.items():
        assigns: dict[str, Set[str]] = {}
        no_call: frozenset[str] = frozenset()
        n_total = n_uncl = n_below = n_drop = n_unres = 0
        for rid, status, taxids in extract.centrifuge_reads(p, min_score, min_hitlen):
            n_total += 1
            assigns[rid] = no_call
            if status == 0:
                n_uncl += 1
                continue
            if status == 1:
                n_below += 1
                continue

            if mode == "lca":
                tid = taxids[0] if len(taxids) == 1 else tax.lca(taxids)
                outcome, at = resolve(tid) if tid is not None else ("unknown", None)
                if outcome == "kept" and at is not None:
                    counts_by_sample[s][at] += 1.0
                    assigns[rid] = {at}
                elif outcome == "dropped":
                    n_drop += 1
                else:
                    n_unres += 1
            else:
                tokens = list(dict.fromkeys(resolve(t) for t in taxids))
                w = 1.0 / len(tokens)
                kept_tids: set[str] = set()
                for outcome, at in tokens:
                    if outcome == "kept" and at is not None:
                        counts_by_sample[s][at] += w
                        kept_tids.add(at)
                    elif outcome == "dropped":
                        n_drop += w  # type: ignore[assignment]
                    else:
                        n_unres += w  # type: ignore[assignment]
                if kept_tids:
                    assigns[rid] = kept_tids

        read_assigns[s] = assigns
        qc_rows.append({
            "sample": s,
            "input_fragments": n_total,
            "unclassified": n_uncl,
            "below_threshold": n_below,
            "dropped_lineages": round(n_drop, 4),
            "kept_at_rank": round(sum(counts_by_sample[s].values()), 4),
            "unresolved_above_rank": round(n_unres, 4),
        })

    all_tids = sorted({t for d in counts_by_sample.values() for t in d})
    id_names, _ = taxa.scan_names(names, want_ids=set(all_tids)) if all_tids else ({}, {})
    raw_counts = pd.DataFrame(
        {s: [counts_by_sample[s].get(t, 0.0) for t in all_tids] for s in samples},
        index=all_tids,
    )
    raw_meta = pd.DataFrame([
        {
            "raw_feature_id": t,
            "taxon_id": t,
            "label": id_names.get(t, t),
            "rank": rank,
            "source": f"centrifuger_{mode}",
            "identity_class": "taxon",
            "ref_accession": "",
        }
        for t in all_tids
    ])
    sample_totals = {
        r["sample"]: float(r["input_fragments"])
        for r in qc_rows
        if r["input_fragments"] > 0
    } or None
    counts, props, meta = _align_and_aggregate(
        raw_counts, None, raw_meta, samples, truth_ctx, sample_totals=sample_totals,
    )
    return MethodProfile(
        method=method_name or f"centrifuger_{mode}",
        rank=rank,
        samples=samples,
        counts=counts,
        proportions=props,
        feature_meta=meta,
        qc_stats=pd.DataFrame(qc_rows),
        read_assignments=read_assigns,
        sample_totals=sample_totals,
    )


def parse_centrifuger_quant(
    quant_files: dict[str, str | Path],
    rank: str = "S",
    *,
    output_format: int = 0,
    drop_lineage: tuple[str, ...] = (),
    truth_ctx: TruthContext | None = None,
    method_name: str = "centrifuger_quant",
) -> MethodProfile:
    """Parse `centrifuger-quant` default (format 0) or `--output-format 3` reports."""
    samples = list(quant_files)
    if output_format == 3:
        parsed = {
            s: taxa.parse_report(Path(p), rank=rank, drop=drop_lineage, report_format="centrifuger-quant")
            for s, p in quant_files.items()
        }
        all_tids = sorted({t for rep in parsed.values() for t in rep.counts})
        names: dict[str, str] = {}
        for rep in parsed.values():
            names.update(rep.names)
        raw_counts = pd.DataFrame(
            {s: [float(parsed[s].counts.get(t, 0)) for t in all_tids] for s in samples},
            index=all_tids,
        )
        raw_meta = pd.DataFrame([
            {
                "raw_feature_id": t,
                "taxon_id": t,
                "label": names.get(t, t),
                "rank": rank,
                "source": "centrifuger_quant_fmt3",
                "identity_class": "taxon",
                "ref_accession": "",
            }
            for t in all_tids
        ])
        sample_totals = {
            s: float(parsed[s].ledger["input_fragments"])
            for s in samples
            if parsed[s].ledger.get("unclassified", 0) > 0 and parsed[s].ledger.get("input_fragments", 0) > 0
        } or None
        counts, props, meta = _align_and_aggregate(
            raw_counts, None, raw_meta, samples, truth_ctx, sample_totals=sample_totals,
        )
        return MethodProfile(method=method_name, rank=rank, samples=samples, counts=counts,
                             proportions=props, feature_meta=meta,
                             qc_stats=pd.DataFrame([{"sample": s, **parsed[s].ledger} for s in samples]),
                             sample_totals=sample_totals)

    want_ranks = RANK_FULL_NAMES[rank]
    drop_low = {d.strip().lower() for d in drop_lineage if d.strip()}
    counts_by_s: dict[str, dict[str, float]] = {}
    names = {}
    for s, p in quant_files.items():
        df = pd.read_csv(p, sep="\t", dtype={"taxID": str})
        counts_by_s[s] = {}
        for r in df.itertuples(index=False):
            if str(r.taxRank).strip().lower() not in want_ranks:
                continue
            tid = str(r.taxID).strip()
            nm = str(r.name).strip()
            if tid.lower() in drop_low or nm.lower() in drop_low:
                continue
            names[tid] = nm
            counts_by_s[s][tid] = counts_by_s[s].get(tid, 0.0) + float(r.numReads)

    all_tids = sorted({t for d in counts_by_s.values() for t in d})
    raw_counts = pd.DataFrame(
        {s: [counts_by_s[s].get(t, 0.0) for t in all_tids] for s in samples},
        index=all_tids,
    )
    raw_meta = pd.DataFrame([
        {
            "raw_feature_id": t,
            "taxon_id": t,
            "label": names.get(t, t),
            "rank": rank,
            "source": "centrifuger_quant_fmt0",
            "identity_class": "taxon",
            "ref_accession": "",
        }
        for t in all_tids
    ])
    counts, props, meta = _align_and_aggregate(raw_counts, None, raw_meta, samples, truth_ctx)
    return MethodProfile(method=method_name, rank=rank, samples=samples, counts=counts,
                         proportions=props, feature_meta=meta)


# ------------------------------------------------------------------ EasyMetagenome (MetaPhlAn 4, KneadData, MEGAHIT)


def _mpa_matches_rank(clade_name: str, rank: str) -> tuple[bool, str]:
    """True if clade_name ends exactly at the requested MetaPhlAn rank (no deeper child markers)."""
    prefix = RANK_TO_MPA_PREFIX[rank]
    parts = clade_name.split("|")
    last = parts[-1].strip()
    if not last.startswith(prefix):
        return False, ""
    label = last[len(prefix):].replace("_", " ").strip()
    return True, label


def parse_metaphlan4(
    input_path: dict[str, str | Path] | str | Path,
    rank: str = "S",
    *,
    total_reads: dict[str, int] | None = None,
    truth_ctx: TruthContext | None = None,
    method_name: str = "metaphlan4",
) -> MethodProfile:
    """Parse MetaPhlAn 4 single-sample profiles or `merge_metaphlan_tables.py` tables."""
    props_by_s: dict[str, dict[str, float]] = {}
    est_reads_by_s: dict[str, dict[str, float]] = {}
    has_est_reads = False
    unclassified_pct: dict[str, float] = {}
    taxid_of: dict[str, str] = {}
    label_of: dict[str, str] = {}

    def _read_lines(path: Path) -> tuple[list[str], list[list[str]]]:
        header: list[str] | None = None
        rows: list[list[str]] = []
        with open(path) as fh:
            for raw in fh:
                line = raw.rstrip("\n")
                if not line.strip():
                    continue
                if line.startswith("#"):
                    stripped = line.lstrip("#").strip()
                    if stripped.startswith("clade_name"):
                        header = stripped.split("\t")
                    continue
                cols = line.split("\t")
                if header is None and cols[0].strip() == "clade_name":
                    header = [c.strip() for c in cols]
                    continue
                rows.append(cols)
        if header is None:
            raise ValueError(f"{path}: missing MetaPhlAn clade_name header")
        return header, rows

    if isinstance(input_path, (str, Path)):
        p = Path(input_path)
        header, rows = _read_lines(p)
        tax_col_idx = next((i for i, h in enumerate(header) if h in ("NCBI_tax_id", "clade_taxid")), None)
        start_col = 2 if tax_col_idx == 1 else 1
        samples = [h.strip() for h in header[start_col:]]
        for s in samples:
            props_by_s[s] = {}
        for cols in rows:
            clade = cols[0].strip()
            if clade.upper() == "UNCLASSIFIED":
                for i, s in enumerate(samples):
                    unclassified_pct[s] = float(cols[start_col + i])
                continue
            ok, label = _mpa_matches_rank(clade, rank)
            if not ok:
                continue
            tid = ""
            if tax_col_idx is not None and tax_col_idx < len(cols):
                # Only the clade's own (last) taxid; an empty one ('2|1239|||') falls back to the label.
                tid = cols[tax_col_idx].split("|")[-1].strip()
            fkey = tid or label
            taxid_of[fkey] = tid
            label_of[fkey] = label
            for i, s in enumerate(samples):
                val = float(cols[start_col + i]) / 100.0
                props_by_s[s][fkey] = props_by_s[s].get(fkey, 0.0) + val
    else:
        samples = list(input_path)
        for s, path in input_path.items():
            header, rows = _read_lines(Path(path))
            idx_tax = next((i for i, h in enumerate(header) if h in ("NCBI_tax_id", "clade_taxid")), None)
            idx_rel = next((i for i, h in enumerate(header) if h == "relative_abundance"), None)
            if idx_rel is None:
                idx_rel = 2 if idx_tax == 1 else 1
            idx_reads = next(
                (i for i, h in enumerate(header) if h == "estimated_number_of_reads_from_the_clade"),
                None,
            )
            props_by_s[s] = {}
            if idx_reads is not None:
                has_est_reads = True
                est_reads_by_s[s] = {}
            for cols in rows:
                clade = cols[0].strip()
                if clade.upper() == "UNCLASSIFIED":
                    val_str = cols[idx_rel] if idx_rel < len(cols) else cols[-1]
                    unclassified_pct[s] = float(val_str)
                    continue
                ok, label = _mpa_matches_rank(clade, rank)
                if not ok:
                    continue
                tid = ""
                if idx_tax is not None and idx_tax < len(cols):
                    # Only the clade's own (last) taxid; an empty one ('2|1239|||') falls back to the label.
                    tid = cols[idx_tax].split("|")[-1].strip()
                fkey = tid or label
                taxid_of[fkey] = tid
                label_of[fkey] = label
                props_by_s[s][fkey] = props_by_s[s].get(fkey, 0.0) + float(cols[idx_rel]) / 100.0
                if idx_reads is not None and idx_reads < len(cols):
                    est_reads_by_s[s][fkey] = est_reads_by_s[s].get(fkey, 0.0) + float(cols[idx_reads])

    all_keys = sorted(label_of)
    raw_props = pd.DataFrame(
        {s: [props_by_s[s].get(k, 0.0) for k in all_keys] for s in samples},
        index=all_keys,
    )
    raw_counts: pd.DataFrame | None = None
    if has_est_reads and len(est_reads_by_s) == len(samples):
        raw_counts = pd.DataFrame(
            {s: [est_reads_by_s[s].get(k, 0.0) for k in all_keys] for s in samples},
            index=all_keys,
        )
    elif total_reads is not None:
        raw_counts = pd.DataFrame(index=all_keys)
        for s in samples:
            uncl = unclassified_pct.get(s, 0.0) / 100.0
            assigned_tot = max(0.0, 1.0 - uncl) * float(total_reads[s])
            col_props = raw_props[s]
            norm = col_props.sum()
            raw_counts[s] = (col_props / norm * assigned_tot) if norm > 0 else 0.0

    raw_meta = pd.DataFrame([
        {
            "raw_feature_id": k,
            "taxon_id": taxid_of[k],
            "label": label_of[k],
            "rank": rank,
            "source": "metaphlan4",
            "identity_class": "taxon",
            "ref_accession": "",
        }
        for k in all_keys
    ])
    qc_df = pd.DataFrame([
        {"sample": s, "unclassified_pct": unclassified_pct.get(s, 0.0)}
        for s in samples
    ])
    sample_totals = (
        {s: float(total_reads[s]) for s in samples if s in total_reads and float(total_reads[s]) > 0}
        if total_reads is not None
        else None
    ) or None
    counts, props, meta = _align_and_aggregate(
        raw_counts, raw_props, raw_meta, samples, truth_ctx, sample_totals=sample_totals,
    )
    proportion_scale: ProportionScale = "total_input" if counts is not None else "microbial_composition"
    return MethodProfile(
        method=method_name,
        rank=rank,
        samples=samples,
        counts=counts,
        proportions=props,
        feature_meta=meta,
        qc_stats=qc_df,
        sample_totals=sample_totals,
        proportion_scale=proportion_scale,
    )


def parse_kneaddata_qc(input_path: str | Path | dict[str, str | Path]) -> pd.DataFrame:
    """Parse `kneaddata_read_count_table.tsv` or per-sample KneadData logs into standardized QC metrics."""
    rows = []
    if isinstance(input_path, (str, Path)):
        df = pd.read_csv(input_path, sep="\t")
        cols = {c.lower(): c for c in df.columns}
        sample_col = cols.get("sample", df.columns[0])
        raw_col = cols.get("raw pair1") or cols.get("raw single")
        trim_col = cols.get("trimmed pair1") or cols.get("trimmed single")
        decontam_cols = [c for c in df.columns if c.lower().startswith("decontaminated ") and
                         (c.lower().endswith(" pair1") or c.lower().endswith(" single"))]
        final_col = cols.get("final pair1") or cols.get("final single") or (decontam_cols[-1] if decontam_cols else None)
        if not raw_col or not final_col:
            raise ValueError(f"{input_path}: unrecognized KneadData read count table columns: {list(df.columns)}")
        for r in df.itertuples(index=False):
            row_dict = dict(zip(df.columns, r))
            raw_n = float(row_dict[raw_col])
            trim_n = float(row_dict[trim_col]) if trim_col else raw_n
            clean_n = float(row_dict[final_col])
            host_rem = max(0.0, trim_n - clean_n)
            rows.append({
                "sample": str(row_dict[sample_col]),
                "raw_reads": int(round(raw_n)),
                "trimmed_reads": int(round(trim_n)),
                "clean_reads": int(round(clean_n)),
                "host_removed_reads": int(round(host_rem)),
                "host_removed_pct": round(100.0 * host_rem / trim_n, 4) if trim_n else 0.0,
                "clean_pct": round(100.0 * clean_n / raw_n, 4) if raw_n else 0.0,
            })
        return pd.DataFrame(rows)

    for sample, log_path in input_path.items():
        text = Path(log_path).read_text()
        raw_m = re.findall(r"READ COUNT:\s*raw (?:pair1|single)\s*:\s*([0-9.]+)", text)
        trim_m = re.findall(r"READ COUNT:\s*trimmed (?:pair1|single)\s*:\s*([0-9.]+)", text)
        final_m = re.findall(r"READ COUNT:\s*(?:final|decontaminated [^:]+) (?:pair1|single)\s*:\s*([0-9.]+)", text)
        raw_n = float(raw_m[-1]) if raw_m else 0.0
        trim_n = float(trim_m[-1]) if trim_m else raw_n
        clean_n = float(final_m[-1]) if final_m else 0.0
        host_rem = max(0.0, trim_n - clean_n)
        rows.append({
            "sample": sample,
            "raw_reads": int(round(raw_n)),
            "trimmed_reads": int(round(trim_n)),
            "clean_reads": int(round(clean_n)),
            "host_removed_reads": int(round(host_rem)),
            "host_removed_pct": round(100.0 * host_rem / trim_n, 4) if trim_n else 0.0,
            "clean_pct": round(100.0 * clean_n / raw_n, 4) if raw_n else 0.0,
        })
    return pd.DataFrame(rows)


def parse_megahit_stats(contigs_input: str | Path | dict[str, str | Path], min_len: int = 300) -> pd.DataFrame:
    """Compute contig assembly summary statistics from MEGAHIT `final.contigs.fa`."""
    entries = {"pooled": Path(contigs_input)} if isinstance(contigs_input, (str, Path)) else {
        k: Path(v) for k, v in contigs_input.items()
    }
    rows = []
    for label, fa in entries.items():
        seqs = list(_read_fasta_dict(fa).values())
        lengths = sorted([len(s) for s in seqs], reverse=True)
        lengths_ge = [x for x in lengths if x >= min_len]
        tot_bp = sum(lengths_ge)
        gc_bp = sum(s.upper().count("G") + s.upper().count("C") for s in seqs if len(s) >= min_len)
        n50 = l50 = 0
        acc = 0
        for idx, length in enumerate(lengths_ge, 1):
            acc += length
            if acc >= tot_bp / 2.0:
                n50, l50 = length, idx
                break
        rows.append({
            "assembly": label,
            "n_contigs_raw": len(lengths),
            "n_contigs_ge_min": len(lengths_ge),
            "min_len": min_len,
            "total_bp": tot_bp,
            "n50": n50,
            "l50": l50,
            "max_len": lengths_ge[0] if lengths_ge else 0,
            "gc_pct": round(100.0 * gc_bp / tot_bp, 2) if tot_bp else 0.0,
        })
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ unclassified_meta adapter


def _resolve_merged_parent_ledger(table_dir: Path, root: Path, rank: str) -> Path | None:
    """Return verified parent `ledger.tsv` ONLY when `table_dir` is a sealed `taxa-table --merge-panel` output."""
    if not (table_dir / manifest.NAME).is_file():
        return None
    rec = manifest.verify(table_dir, required=("counts.tsv", "features.tsv"), what="unclassified_meta outputs")
    if rec.get("step") != "taxa-table --merge-panel":
        return None
    want_sha = rec.get("taxa_manifest_sha256")
    rec_taxa_dir = rec.get("taxa_dir")
    sha_mismatch = False

    if rec_taxa_dir:
        cand = Path(rec_taxa_dir)
        if cand.is_dir() and (cand / manifest.NAME).is_file():
            if want_sha and manifest.sha256(cand / manifest.NAME) != want_sha:
                sha_mismatch = True
            elif (cand / "ledger.tsv").is_file():
                manifest.verify(cand, required=("ledger.tsv",), what="unclassified_meta ledger")
                return cand / "ledger.tsv"
            else:
                return None

    if want_sha:
        for cand in dict.fromkeys((table_dir.parent, root / f"04_taxa_{rank}_em")):
            if cand.is_dir() and (cand / manifest.NAME).is_file() and manifest.sha256(cand / manifest.NAME) == want_sha:
                if (cand / "ledger.tsv").is_file():
                    manifest.verify(cand, required=("ledger.tsv",), what="unclassified_meta ledger")
                    return cand / "ledger.tsv"
                return None

    if sha_mismatch:
        raise manifest.ManifestError(
            f"{rec_taxa_dir}: {manifest.NAME} checksum does not match taxa_manifest_sha256 in {table_dir / manifest.NAME}"
        )
    return None


def _verify_generated_dir(
    folder: Path | None,
    *,
    required: tuple[str, ...] = (),
    what: str = "files",
) -> None:
    if folder is None or not folder.is_dir() or not manifest.is_generated(folder):
        return
    name = "provenance.json" if (folder / "provenance.json").exists() else manifest.NAME
    manifest.verify(folder, name=name, required=required, what=what)


def parse_unclassified_meta(
    path: str | Path,
    *,
    rank: str = "S",
    panel_dir: str | Path | None = None,
    run_dir: str | Path | None = None,
    preprocess_dir: str | Path | None = None,
    truth_ctx: TruthContext | None = None,
    method_name: str = "unclassified_meta",
    verify_manifests: bool = True,
    preserve_panel_evidence: bool = False,
) -> MethodProfile:
    """Parse `unclassified_meta` outputs (`full-pipeline`, `taxa-table --merge-panel`, `taxa-table`, or `panel-quant`)."""
    root = Path(path)
    table_dir = root
    if (root / f"04_taxa_{rank}_em" / "merged" / "counts.tsv").exists():
        table_dir = root / f"04_taxa_{rank}_em" / "merged"
        panel_dir = panel_dir or (root / "04_panel")
        run_dir = run_dir or (root / "03_run")
        preprocess_dir = preprocess_dir or (root / "01_preprocess")
    elif (root / "merged" / "counts.tsv").exists():
        table_dir = root / "merged"

    counts_path = table_dir / "counts.tsv"
    feats_path = table_dir / "features.tsv"
    if not counts_path.exists() or not feats_path.exists():
        raise FileNotFoundError(f"{table_dir}: missing counts.tsv or features.tsv")

    if verify_manifests:
        if (table_dir / "provenance.json").exists():
            panel.verify_quant(table_dir)
        else:
            manifest.verify(table_dir, required=("counts.tsv", "features.tsv"), what="unclassified_meta outputs")
        _verify_generated_dir(Path(panel_dir) if panel_dir is not None else None, what="panel outputs")
        _verify_generated_dir(root / "04_ptx", required=("panel_taxonomy.tsv",), what="panel taxonomy")
        _verify_generated_dir(root / "04_panel_taxonomy", required=("panel_taxonomy.tsv",), what="panel taxonomy")
        _verify_generated_dir(Path(preprocess_dir) if preprocess_dir is not None else None, what="preprocess outputs")
        _verify_generated_dir(Path(run_dir) if run_dir is not None else None, what="run outputs")
        if table_dir != root / f"04_taxa_{rank}_em":
            _verify_generated_dir(root / f"04_taxa_{rank}_em", what="taxa-table outputs")

    counts_df = pd.read_csv(counts_path, sep="\t", dtype={"feature_id": str}).set_index("feature_id")
    feats_df = pd.read_csv(feats_path, sep="\t", dtype=str, keep_default_na=False)
    samples = list(counts_df.columns)

    # Load contig sequences for unmatched features when a panel directory is available
    contig_seqs_by_feature: dict[str, list[str]] = defaultdict(list)
    if panel_dir is not None and (Path(panel_dir) / "panel.fa").exists() and (Path(panel_dir) / "seq2feature.tsv").exists():
        pdir = Path(panel_dir)
        pfa = _read_fasta_dict(pdir / "panel.fa")
        s2f = pd.read_csv(pdir / "seq2feature.tsv", sep="\t", dtype=str, keep_default_na=False)
        for r in s2f.itertuples(index=False):
            if r.kind == "target" and r.sequence in pfa:
                contig_seqs_by_feature[r.feature_or_decoy].append(pfa[r.sequence])

    meta_rows = []
    for r in feats_df.itertuples(index=False):
        icls = str(getattr(r, "identity_class", "") or "").strip()
        acc = str(getattr(r, "accession", "") or "").strip()
        src = getattr(r, "source", "panel" if icls != "taxon" else "background")
        raw_tid = str(getattr(r, "taxon_id", "") or getattr(r, "taxid", "") or "").strip().removeprefix("taxid:")
        tid = (
            acc if (icls == "taxon" and acc)
            else (acc.removeprefix("taxid:") if acc.startswith("taxid:") else raw_tid)
        )
        ref_acc = acc if icls in ("same", "like", "reference") else ""
        meta_rows.append({
            "raw_feature_id": r.feature_id,
            "taxon_id": tid,
            "label": getattr(r, "label", r.feature_id),
            "rank": getattr(r, "rank", "") or ("" if preserve_panel_evidence else rank),
            "source": src,
            "identity_class": icls,
            "ref_accession": ref_acc,
        })
    raw_meta = pd.DataFrame(meta_rows)

    qc_df: pd.DataFrame | None = None
    if (table_dir / "reconciliation.tsv").exists():
        if verify_manifests:
            manifest.verify_consumed([table_dir / "reconciliation.tsv"], what="unclassified_meta reconciliation")
        qc_df = pd.read_csv(table_dir / "reconciliation.tsv", sep="\t")
    elif (table_dir / "ledger.tsv").exists():
        if verify_manifests:
            manifest.verify_consumed([table_dir / "ledger.tsv"], what="unclassified_meta ledger")
        qc_df = pd.read_csv(table_dir / "ledger.tsv", sep="\t")
    if preprocess_dir is not None and (Path(preprocess_dir) / "preprocess_summary.tsv").exists():
        if verify_manifests:
            manifest.verify_consumed([Path(preprocess_dir) / "preprocess_summary.tsv"], what="preprocess summary")
        pre_df = pd.read_csv(Path(preprocess_dir) / "preprocess_summary.tsv", sep="\t")
        qc_df = pre_df if qc_df is None else qc_df.merge(pre_df, on="sample", how="left", suffixes=("", "_preprocess"))

    asm_df: pd.DataFrame | None = None
    if run_dir is not None and (Path(run_dir) / "contigs" / "contigs.fa").exists():
        asm_df = parse_megahit_stats(Path(run_dir) / "contigs" / "contigs.fa")

    allow_input = True
    if (table_dir / "provenance.json").exists():
        allow_input = json.loads((table_dir / "provenance.json").read_text()).get("reads_scope") == "all"

    def _row_input_total(row: pd.Series, *, allow_inp: bool) -> float | None:
        cols = ["total_input_reads", "reconstructed_total", "clean_reads"]
        if row.get("reads_scope") == "all":
            cols.append("panel_input_fragments")
        quant_only = row.get("report_kind") == "centrifuger-quant" and not (pd.to_numeric(row.get("unclassified"), errors="coerce") > 0)
        if allow_inp and not quant_only:
            cols.extend(["input_fragments", "total_reads"])
        for col in cols:
            val = pd.to_numeric(row.get(col), errors="coerce")
            if pd.notna(val) and 0 < float(val) < float("inf"):
                return float(val)
        if pd.to_numeric(row.get("classifier_unclassified_side"), errors="coerce") > 0:
            parts = pd.to_numeric(row.reindex([
                "classified_kept_at_rank", "classified_dropped_lineages",
                "classified_unresolved_above_rank", "classified_rounding_residual",
                "classifier_unclassified_side",
            ]), errors="coerce")
            if parts.notna().all() and float(parts.sum()) > 0:
                return float(parts.sum())
        return None

    um_totals: dict[str, float] = {}
    if qc_df is not None and not qc_df.empty and "sample" in qc_df.columns:
        for _, row in qc_df.iterrows():
            s = str(row["sample"])
            if s in samples and s not in um_totals:
                val = _row_input_total(row, allow_inp=allow_input)
                if val is not None:
                    um_totals[s] = val
    extra_summary_files: list[Path] = []
    if allow_input and len(um_totals) < len(samples):
        linked_ledger = _resolve_merged_parent_ledger(table_dir, root, rank)
        if linked_ledger is not None:
            extra_summary_files.append(linked_ledger)
    if run_dir is not None:
        extra_summary_files.append(Path(run_dir) / "tables" / "input_summary.tsv")
    for sfile in dict.fromkeys(extra_summary_files):
        if len(um_totals) == len(samples):
            break
        if sfile.is_file():
            if verify_manifests:
                manifest.verify_consumed([sfile], what="unclassified_meta input summary")
            for _, row in pd.read_csv(sfile, sep="\t", dtype={"sample": str}).iterrows():
                s = str(row.get("sample", ""))
                if s in samples and s not in um_totals:
                    val = _row_input_total(row, allow_inp=True)
                    if val is not None:
                        um_totals[s] = val
    sample_totals = um_totals or None

    counts, props, meta = _align_and_aggregate(
        counts_df.astype(float),
        None,
        raw_meta,
        samples,
        truth_ctx,
        contig_seqs_by_feature=contig_seqs_by_feature,
        preserve_panel_evidence=preserve_panel_evidence,
        sample_totals=sample_totals,
    )
    return MethodProfile(
        method=method_name,
        rank=rank,
        samples=samples,
        counts=counts,
        proportions=props,
        feature_meta=meta,
        qc_stats=qc_df,
        assembly_stats=asm_df,
        sample_totals=sample_totals,
    )
