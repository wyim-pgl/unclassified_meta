#!/usr/bin/env python3
"""Decompose ZymoBIOMICS D6300/D6310 (PRJEB29504) species recovery for iMeta Figure 2 & Figure 3.

Separates known kit taxa across identical cleaned FASTQ inputs into:
  - baseline_detected: detected by the baseline classifier (e.g., Kraken2 Standard-8 or Centrifuger)
  - db_expansion_only: missed at baseline, recovered solely by reclassifying with an expanded DB (no assembly)
  - assembly_recovered: missed by both baseline and expanded-DB reclassification, recovered via assembly + panel
  - still_missed: absent above `--min-count` at all stages

Also extracts out-of-kit candidates (including `sequence_only` / unresolved panel contigs with coverage evidence),
optional external quantifier profiles (Bracken, `centrifuger-quant`), optional theoretical composition error
(distinguishing read-share vs genome-share targets), and `reconciliation.tsv` checks.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import json
import logging
from pathlib import Path
import re
import sys
from typing import Any

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC_DIR = REPO_ROOT / "src"
for p in (REPO_ROOT, SRC_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from benchmarks.metagenomics_eval import adapters  # noqa: E402
from unclassified_meta import manifest, taxa  # noqa: E402
from unclassified_meta.io_utils import staged  # noqa: E402

log = logging.getLogger("unclassified_meta")

DEFAULT_MEMBERSHIP = Path(__file__).resolve().parent / "zymo_reference_membership.tsv"
BUILTIN_FALLBACK_SOURCE = "builtin_10_species_fallback (zymo_reference_membership.tsv missing)"

CANONICAL_ZYMO_SPECIES = (
    "Bacillus subtilis",
    "Limosilactobacillus fermentum",
    "Listeria monocytogenes",
    "Staphylococcus aureus",
    "Enterococcus faecalis",
    "Escherichia coli",
    "Salmonella enterica",
    "Pseudomonas aeruginosa",
    "Saccharomyces cerevisiae",
    "Cryptococcus neoformans",
)

SPECIES_SYNONYMS = {
    "lactobacillus fermentum": "Limosilactobacillus fermentum",
    "cryptococcus neoformans x deneoformans": "Cryptococcus neoformans",
    "cryptococcus deneoformans": "Cryptococcus neoformans",
    "cryptococcus neoformans var. neoformans": "Cryptococcus neoformans",
    "cryptococcus neoformans var. grubii": "Cryptococcus neoformans",
    "bacillus subtilis subsp. subtilis": "Bacillus subtilis",
    "bacillus subtilis subsp. spizizenii": "Bacillus subtilis",
    "bacillus subtilis subsp. inaquosorum": "Bacillus subtilis",
    "salmonella enterica subsp. enterica": "Salmonella enterica",
    "staphylococcus aureus subsp. aureus": "Staphylococcus aureus",
}

ZYMO_TAXID_TO_SPECIES = {
    "1423": "Bacillus subtilis",
    "1613": "Limosilactobacillus fermentum",
    "1639": "Listeria monocytogenes",
    "1280": "Staphylococcus aureus",
    "1351": "Enterococcus faecalis",
    "562": "Escherichia coli",
    "28901": "Salmonella enterica",
    "287": "Pseudomonas aeruginosa",
    "4932": "Saccharomyces cerevisiae",
    "5207": "Cryptococcus neoformans",
}

# NCBI species parents of the named reference strains available without a local taxdump.
REFERENCE_STRAIN_SPECIES_IDS = {
    "559292": "4932",  # Saccharomyces cerevisiae S288C
    "511145": "562",   # Escherichia coli str. K-12 substr. MG1655
}

REFERENCE_SUFFIX_RE = re.compile(
    r"^(?:strain|str\.|substr\.|isolate|subsp\.|var\.|serovar|chromosome|chromosomal|"
    r"complete genome|genome assembly|scaffold|contig|[a-z0-9_.-]*\d[a-z0-9_.-]*)(?:\s|,|$)",
    re.IGNORECASE,
)

# Strain designations that carry no digit ("EGD-e", "IFO 3956") or contain a colon ("O157:H7").
# A plain capitalized word is not one: it may start another taxon name ("... Saccharomyces paradoxus").
STRAIN_DESIGNATION_RE = re.compile(r"^(?![A-Z][a-z]+(?:\s|,|$))[A-Z][A-Za-z0-9_.:/-]*(?:\s|,|$)")

# panel.py labels below-threshold and protein-only bins "<title>-like"; they are not the titled species.
LIKE_LABEL_RE = re.compile(r"(?i)-like\b")

NON_KIT_TAXIDS = frozenset({"12450"})  # Saccharomyces cerevisiae killer virus M1

NON_TARGET_ORIGIN_RE = re.compile(
    r"(?i)(?:^|[^a-z])(?:plasmid|satellite|viroid|transposon|retrotransposon)s?\b"
    r"|\b\w*(?:virus|viruses|phage|phages|viridae|virales|viricota|viria|virinae)\b"
)



def normalize_species_label(text: str) -> str:
    """Normalize a taxon label for canonical Zymo 10-species matching."""
    cleaned = re.sub(r"\s+", " ", str(text or "").strip())
    if cleaned.lower().startswith("s__"):
        cleaned = cleaned[3:].replace("_", " ").strip()
    cleaned = re.sub(r"\s+\[c\d+(?:_\d+)?\]$", "", cleaned)
    if NON_TARGET_ORIGIN_RE.search(cleaned):
        return cleaned
    low = cleaned.lower()
    if low in SPECIES_SYNONYMS:
        return SPECIES_SYNONYMS[low]
    return cleaned


def _match_kit_species(
    label: str,
    taxid: str,
    kit_norm_map: dict[str, str],
    lineage: str = "",
    taxonomy: taxa.Taxonomy | None = None,
) -> str | None:
    tid = str(taxid or "").strip().removeprefix("taxid:")
    if tid in NON_KIT_TAXIDS or NON_TARGET_ORIGIN_RE.search(str(label or "")):
        return None
    species_id = REFERENCE_STRAIN_SPECIES_IDS.get(tid, tid)
    if taxonomy is not None and tid in taxonomy.parent:
        species_id = next((t for t in taxonomy.path(tid) if taxonomy.rank[t] == "species"), "")
        return kit_norm_map.get(ZYMO_TAXID_TO_SPECIES.get(species_id, "").lower())
    if species_id in ZYMO_TAXID_TO_SPECIES:
        return kit_norm_map.get(ZYMO_TAXID_TO_SPECIES[species_id].lower())
    if NON_TARGET_ORIGIN_RE.search(str(lineage or "")):
        return None

    for token in re.split(r"[;|]", lineage):
        ancestor = normalize_species_label(token).lower()
        if ancestor in kit_norm_map:
            return kit_norm_map[ancestor]
    if tid:
        return None  # Unmapped ID with no supporting species ancestor.
    cleaned = normalize_species_label(label)
    if LIKE_LABEL_RE.search(cleaned):
        return None
    norm = cleaned.lower()
    if norm in kit_norm_map:
        return kit_norm_map[norm]
    words = cleaned.split()
    for end in range(len(words) - 1, 1, -1):
        prefix = " ".join(words[:end]).lower()
        name = SPECIES_SYNONYMS.get(prefix, prefix).lower()
        suffix = " ".join(words[end:])
        if name in kit_norm_map and (REFERENCE_SUFFIX_RE.match(suffix) or STRAIN_DESIGNATION_RE.match(suffix)):
            return kit_norm_map[name]
    return None


def _load_membership_with_source(path: str | Path | None = None) -> tuple[pd.DataFrame, str]:
    """Load `zymo_reference_membership.tsv` and record provenance source."""
    if path is not None:
        p = Path(path)
        if not p.is_file():
            raise FileNotFoundError(f"Zymo membership TSV not found: {p}")
        df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        if "kit_species_label_normalized" not in df.columns:
            raise ValueError(f"{p}: missing 'kit_species_label_normalized' column")
        return df, str(p)
    if DEFAULT_MEMBERSHIP.is_file():
        df = pd.read_csv(DEFAULT_MEMBERSHIP, sep="\t", dtype=str, keep_default_na=False)
        if "kit_species_label_normalized" not in df.columns:
            raise ValueError(f"{DEFAULT_MEMBERSHIP}: missing 'kit_species_label_normalized' column")
        return df, str(DEFAULT_MEMBERSHIP)
    log.warning(
        "Default Zymo membership TSV %s is missing; falling back to built-in 10-species list",
        DEFAULT_MEMBERSHIP,
    )
    return pd.DataFrame({
        "kit_species_label_normalized": list(CANONICAL_ZYMO_SPECIES),
    }), BUILTIN_FALLBACK_SOURCE


def load_membership(path: str | Path | None = None) -> pd.DataFrame:
    """Load `zymo_reference_membership.tsv` or return the canonical 10-species frame."""
    df, _ = _load_membership_with_source(path)
    return df


def _sample_id_from_report_path(fp: Path, *, rank: str = "S") -> str:
    name = fp.name
    for comp in (".gz", ".bz2"):
        if name.endswith(comp):
            name = name[: -len(comp)]
            break
    suffixes = (
        ".quant.kreport",
        ".quant.report",
        ".quant.tsv",
        ".kraken2.report",
        ".kraken2.kreport",
        ".report.tsv",
        ".report.txt",
        ".kreport.tsv",
        ".kreport.txt",
        f".{rank}.bracken",
        ".S.bracken",
        ".G.bracken",
        ".bracken",
        ".kreport",
        ".report",
        ".kraken2",
        ".tsv",
        ".txt",
    )
    for suf in suffixes:
        if name.endswith(suf):
            name = name[: -len(suf)]
            break
    if not name:
        raise ValueError(f"{fp}: cannot derive sample ID from filename {fp.name!r}")
    return name


def _parse_sample_mapping(
    specs: list[str] | str | Path,
    expected_fmt: str,
    *,
    rank: str = "S",
) -> dict[str, Path] | Path:
    if isinstance(specs, (str, Path)):
        p = Path(specs)
        if expected_fmt == "unclassified_meta" or p.is_file():
            return p
        if p.is_dir():
            suffix_map = {
                "kraken2": (
                    "*.kreport", "*.report", "*.kreport.gz", "*.report.gz",
                    "*.kraken2.report", "*.kraken2", "*.txt", "*.txt.gz", "*.tsv", "*.tsv.gz",
                ),
                "bracken": (
                    f"*.{rank}.bracken", "*.S.bracken", "*.bracken",
                    f"*.{rank}.bracken.gz", "*.S.bracken.gz", "*.bracken.gz",
                ),
                "centrifuger_quant": ("*.quant.tsv", "*.quant.tsv.gz", "*.tsv", "*.tsv.gz"),
                "centrifuger_quant_fmt3": (
                    "*.quant.kreport", "*.kreport", "*.report",
                    "*.quant.kreport.gz", "*.kreport.gz", "*.report.gz",
                    "*.tsv", "*.tsv.gz",
                ),
            }
            for pat in suffix_map.get(expected_fmt, ("*.tsv",)):
                files = sorted(f for f in p.glob(pat) if f.is_file())
                if files:
                    out: dict[str, Path] = {}
                    for fp in files:
                        name = _sample_id_from_report_path(fp, rank=rank)
                        if name in out:
                            raise ValueError(f"duplicate sample {name!r} in {p}: {out[name].name} and {fp.name}")
                        out[name] = fp
                    return out
        raise FileNotFoundError(f"{p}: cannot resolve {expected_fmt} inputs")

    out = {}
    for item in specs:
        if "=" in item:
            s, fp_str = item.split("=", 1)
            name = s.strip()
            fp = Path(fp_str.strip())
        else:
            fp = Path(item)
            name = _sample_id_from_report_path(fp, rank=rank)
        if name in out:
            raise ValueError(f"duplicate sample {name!r}: {out[name]} and {fp}")
        out[name] = fp
    return out


def _load_profile(
    input_spec: str | Path | dict[str, str | Path] | list[str],
    fmt: str,
    *,
    rank: str = "S",
    method_name: str,
    sample_names: list[str] | None = None,
    verify_manifests: bool = True,
) -> adapters.MethodProfile:
    if fmt == "unclassified_meta":
        path = Path(input_spec[0]) if isinstance(input_spec, list) else Path(input_spec)
        return adapters.parse_unclassified_meta(
            path, rank=rank, method_name=method_name, verify_manifests=verify_manifests, preserve_panel_evidence=True,
        )

    parsed = _parse_sample_mapping(input_spec, fmt, rank=rank) if not isinstance(input_spec, dict) else {
        k: Path(v) for k, v in input_spec.items()
    }
    if isinstance(parsed, Path):
        if fmt == "bracken":
            cols = set(pd.read_csv(parsed, sep="\t", nrows=0).columns)
            if any(c.endswith("_num") for c in cols):
                return adapters.parse_bracken(parsed, rank=rank, method_name=method_name)
            if not sample_names or len(sample_names) != 1:
                raise ValueError(
                    f"{method_name}: passing a single-sample Bracken file {parsed} requires --samples with 1 sample name"
                )
            parsed = {sample_names[0]: parsed}
        else:
            if not sample_names or len(sample_names) != 1:
                raise ValueError(f"{method_name}: passing a single file {parsed} requires --samples with 1 sample name")
            parsed = {sample_names[0]: parsed}

    if fmt == "kraken2":
        return adapters.parse_kraken2_reports(parsed, rank=rank, method_name=method_name)
    if fmt == "bracken":
        return adapters.parse_bracken(parsed, rank=rank, method_name=method_name)
    if fmt == "centrifuger_quant":
        return adapters.parse_centrifuger_quant(parsed, rank=rank, output_format=0, method_name=method_name)
    if fmt == "centrifuger_quant_fmt3":
        return adapters.parse_centrifuger_quant(parsed, rank=rank, output_format=3, method_name=method_name)
    raise ValueError(f"Unsupported format {fmt!r}")


def _resolve_table_dir(root: Path, rank: str) -> tuple[Path, Path | None]:
    table_dir = root
    panel_tax = None
    if (root / f"04_taxa_{rank}_em" / "merged" / "counts.tsv").exists():
        table_dir = root / f"04_taxa_{rank}_em" / "merged"
        for ptx_sub in ("04_ptx", "04_panel_taxonomy"):
            cand = root / ptx_sub / "panel_taxonomy.tsv"
            if cand.is_file():
                panel_tax = cand
                break
    elif (root / "merged" / "counts.tsv").exists():
        table_dir = root / "merged"
    return table_dir, panel_tax


def _collect_lineages(
    input_spec: str | Path | dict[str, str | Path] | list[str],
    fmt: str,
    rank: str,
    samples: list[str],
) -> dict[str, str]:
    lineages: dict[str, str] = {}
    if fmt == "unclassified_meta":
        root = Path(input_spec[0]) if isinstance(input_spec, list) else Path(input_spec)
        table_dir, _ = _resolve_table_dir(root, rank)
        feats_path = table_dir / "features.tsv"
        if feats_path.is_file():
            feats = pd.read_csv(feats_path, sep="\t", dtype=str, keep_default_na=False)
            if "lineage" in feats.columns:
                for r in feats.itertuples(index=False):
                    lin = str(getattr(r, "lineage", "") or "").strip()
                    if not lin:
                        continue
                    fid = str(getattr(r, "feature_id", ""))
                    if fid:
                        lineages[fid] = lin
                    icls = str(getattr(r, "identity_class", ""))
                    acc = str(getattr(r, "accession", ""))
                    tid = acc if icls == "taxon" else (acc.removeprefix("taxid:") if acc.startswith("taxid:") else "")
                    if tid and tid not in lineages:
                        lineages[tid] = lin
    elif fmt in ("kraken2", "centrifuger_quant_fmt3"):
        parsed = _parse_sample_mapping(input_spec, fmt, rank=rank) if not isinstance(input_spec, dict) else {
            k: Path(v) for k, v in input_spec.items()
        }
        if isinstance(parsed, Path):
            parsed = {samples[0]: parsed} if samples else {}
        rep_fmt = "kraken2" if fmt == "kraken2" else "centrifuger-quant"
        for fp in parsed.values():
            rep = taxa.parse_report(Path(fp), rank=rank, report_format=rep_fmt)
            lineages.update(rep.lineages)
    return lineages


def _reported_input(row: pd.Series, *, allow_input_fragments: bool) -> float | None:
    # A centrifuger-quant report sums only classified reads. Its ledger can be used for
    # the input total only if it explicitly includes unclassified fragments.
    columns = ["total_input_reads", "reconstructed_total"]
    if row.get("reads_scope") == "all":
        columns.append("panel_input_fragments")
    quant_only = row.get("report_kind") == "centrifuger-quant" and not (row.get("unclassified", 0) > 0)
    if allow_input_fragments and not quant_only:
        columns.append("input_fragments")
    for col in columns:
        val = pd.to_numeric(row.get(col), errors="coerce")
        if pd.notna(val) and 0 <= val < float("inf"):
            return float(val)

    # In merged ledgers a zero classifier_unclassified_side can also mean that the
    # input classifier omitted unclassified fragments entirely.
    if row.get("classifier_unclassified_side", 0) > 0:
        cols = ["classified_kept_at_rank", "classified_dropped_lineages", "classified_unresolved_above_rank",
                "classified_rounding_residual", "classifier_unclassified_side"]
        vals = pd.to_numeric(row.reindex(cols), errors="coerce")
        if vals.notna().all():
            return float(vals.sum())
    return None


def _extract_input_totals(
    profile: adapters.MethodProfile,
    input_spec: str | Path | dict[str, str | Path] | list[str],
    fmt: str,
    rank: str,
    verify_manifests: bool,
) -> dict[str, float | None]:
    totals: dict[str, float | None] = {s: None for s in profile.samples}
    qc = profile.qc_stats
    allow_input = True
    ledgers = []
    if fmt == "unclassified_meta":
        root = Path(input_spec[0]) if isinstance(input_spec, list) else Path(input_spec)
        table_dir, _ = _resolve_table_dir(root, rank)
        provenance = table_dir / "provenance.json"
        if provenance.is_file():  # standalone panel-quant, already verified by its adapter
            allow_input = json.loads(provenance.read_text()).get("reads_scope") == "all"
        if allow_input:
            ledgers = [root / f"04_taxa_{rank}_em" / "ledger.tsv", root / "ledger.tsv", table_dir / "ledger.tsv"]

    if qc is not None and not qc.empty and "sample" in qc.columns:
        for _, row in qc.iterrows():
            sample = str(row["sample"])
            if sample in totals:
                totals[sample] = _reported_input(row, allow_input_fragments=allow_input)

    for ledger in dict.fromkeys(ledgers):
        if not any(v is None for v in totals.values()):
            break
        if ledger.is_file():
            if verify_manifests:
                manifest.verify_file(ledger, what="Zymo input ledger")
            for _, row in pd.read_csv(ledger, sep="\t", dtype={"sample": str}).iterrows():
                sample = row["sample"]
                if sample in totals and totals[sample] is None:
                    totals[sample] = _reported_input(row, allow_input_fragments=True)
    return totals


def _load_stage_data(
    input_spec: str | Path | dict[str, str | Path] | list[str],
    fmt: str,
    *,
    rank: str,
    method_name: str,
    sample_names: list[str] | None,
    verify_manifests: bool,
) -> tuple[adapters.MethodProfile, dict[str, str], dict[str, float | None]]:
    prof = _load_profile(
        input_spec, fmt, rank=rank, method_name=method_name,
        sample_names=sample_names, verify_manifests=verify_manifests,
    )
    lineages = _collect_lineages(input_spec, fmt, rank, prof.samples)
    totals = _extract_input_totals(prof, input_spec, fmt, rank, verify_manifests)
    return prof, lineages, totals


def _unresolved_category(identity_class: str, taxid: str, rank: str, taxonomy: taxa.Taxonomy | None,
                         *, classifier_rank: str | None = None, lineage: str = "", kit_match: str | None = None) -> str | None:
    if identity_class in adapters.UNRESOLVED_CLASSES:
        return "sequence_only_unresolved"
    target = taxa.RANK_NAMES.get(rank, {rank.lower()})
    if taxonomy is not None and taxid in taxonomy.parent:
        return None if any(taxonomy.rank[node] in target for node in taxonomy.path(taxid)) else "unresolved_at_rank"
    if classifier_rank is not None and kit_match is None:
        if classifier_rank.upper() == rank or classifier_rank.lower() in target:
            return None
        prefix = adapters.RANK_TO_MPA_PREFIX.get(rank, "")
        if prefix and any(t.startswith(prefix) and t[len(prefix):].strip()
                          for t in (part.strip() for part in re.split(r"[;|]", lineage))):
            return None
        return "unresolved_at_rank"
    return None


def _profile_species_lookup(
    profile: adapters.MethodProfile,
    kit_norm_map: dict[str, str],
    *,
    lineages: dict[str, str],
    input_totals: dict[str, float],
    taxonomy: taxa.Taxonomy | None,
) -> tuple[dict[str, dict[str, float]], list[dict[str, Any]]]:
    """Aggregate kit counts and retain positive extra features at the same input denominator."""
    counts_mat = profile.counts
    if counts_mat is None:
        raise ValueError(f"{profile.method}: Zymo recovery scoring requires fragment counts")
    meta_by_key = (
        profile.feature_meta.drop_duplicates("feature_key").set_index("feature_key").to_dict("index")
        if not profile.feature_meta.empty
        else {}
    )
    kit_counts: dict[str, dict[str, float]] = {s: defaultdict(float) for s in input_totals}
    extras: list[dict[str, Any]] = []

    for fkey in counts_mat.index:
        fmeta = meta_by_key.get(fkey, {})
        icls = str(fmeta.get("identity_class", ""))
        label = str(fmeta.get("label", fkey))
        source = str(fmeta.get("source", ""))
        tid = str(fmeta.get("taxon_id", ""))
        raw_ids = str(fmeta.get("raw_feature_ids", fkey))
        classifier_panel = source == "panel" and icls in adapters.PANEL_CLASSIFIERS
        lin = next((lineages[f] for f in raw_ids.split(";") if f in lineages), "")
        if not lin and not classifier_panel:
            lin = lineages.get(str(fkey), "") or lineages.get(tid, "")
        kit_match = _match_kit_species(label, tid, kit_norm_map, lin, taxonomy)
        classifier_rank = str(fmeta.get("rank", "")) if classifier_panel else None
        unresolved = _unresolved_category(icls, tid, profile.rank, taxonomy, classifier_rank=classifier_rank,
                                          lineage=lin, kit_match=kit_match)
        if unresolved:
            kit_match = None
        for s, total in input_totals.items():
            cnt = float(counts_mat.at[fkey, s])
            if kit_match is not None:
                kit_counts[s][kit_match] += cnt
            elif cnt > 0:
                extras.append({
                    "stage": profile.method,
                    "sample": s,
                    "feature_id": raw_ids,
                    "taxon_id": tid,
                    "label": label,
                    "source": source,
                    "identity_class": icls,
                    "candidate_category": unresolved or "non_kit_taxon",
                    "count": cnt,
                    "share_of_total": _input_share(cnt, total),
                })
    return kit_counts, extras


def _input_share(count: float, total: float) -> float:
    return count / total if total > 0 else float("nan")


def _load_assembly_extras(
    assembly_dir: Path,
    rank: str,
    samples: list[str],
    kit_norm_map: dict[str, str],
    taxonomy: taxa.Taxonomy | None,
    *,
    verify_manifests: bool = True,
) -> tuple[dict[str, dict[str, float] | None], dict[str, str], dict[str, tuple[int, float]]]:
    """Load unique_counts.tsv, panel_taxonomy summary, and reconciliation status if available."""
    table_dir, ptx_path = _resolve_table_dir(assembly_dir, rank)
    uniq_path = table_dir / "unique_counts.tsv"
    recon_path = table_dir / "reconciliation.tsv"
    if verify_manifests:
        for ptx_dir in (assembly_dir / "04_ptx", assembly_dir / "04_panel_taxonomy"):
            if ptx_dir.is_dir() and manifest.is_generated(ptx_dir):
                manifest.verify(ptx_dir, required=("panel_taxonomy.tsv",), what="panel taxonomy")
        manifest.verify_consumed(
            [
                table_dir / "features.tsv",
                uniq_path if uniq_path.is_file() else None,
                recon_path if recon_path.is_file() else None,
                ptx_path if (ptx_path is not None and ptx_path.is_file()) else None,
            ],
            what="Zymo assembly extras",
        )
    feats = pd.read_csv(table_dir / "features.tsv", sep="\t", dtype=str, keep_default_na=False)
    uniq_by_sample: dict[str, dict[str, float] | None] = {s: None for s in samples}
    if uniq_path.is_file():
        udf = pd.read_csv(uniq_path, sep="\t", dtype={"feature_id": str}).set_index("feature_id")
        for s in samples:
            if s in udf.columns:
                uniq_by_sample[s] = defaultdict(float)
        lab_map = dict(zip(feats["feature_id"], feats.get("label", feats["feature_id"])))
        icls_map = dict(zip(feats["feature_id"], feats.get("identity_class", "")))
        acc_map = dict(zip(feats["feature_id"], feats.get("accession", "")))
        lin_map = dict(zip(feats["feature_id"], feats.get("lineage", "")))
        for fid in udf.index:
            icls = icls_map.get(fid, "")
            acc = acc_map.get(fid, "")
            tid = acc if icls == "taxon" else (acc.removeprefix("taxid:") if acc.startswith("taxid:") else "")
            if _unresolved_category(icls, tid, rank, taxonomy):
                continue
            kit = _match_kit_species(
                lab_map.get(fid, fid), tid, kit_norm_map, lin_map.get(fid, ""), taxonomy,
            )
            if kit is None:
                continue
            for s in samples:
                s_map = uniq_by_sample[s]
                if s_map is not None:
                    s_map[kit] += float(udf.at[fid, s])

    recon_status = {s: "not_assessed" for s in samples}
    if recon_path.is_file():
        rdf = pd.read_csv(recon_path, sep="\t", dtype=str, keep_default_na=False)
        if {"sample", "status"} <= set(rdf.columns):
            for r in rdf.itertuples(index=False):
                if str(r.sample) in recon_status:
                    recon_status[str(r.sample)] = str(r.status)

    ptx_info: dict[str, tuple[int, float]] = {}
    if ptx_path is not None and ptx_path.is_file():
        ptx = pd.read_csv(ptx_path, sep="\t", dtype=str, keep_default_na=False)
        for fid, grp in ptx.groupby("feature_id", sort=False):
            covs = pd.to_numeric(grp.get("mean_hit_cover", pd.Series(dtype=float)), errors="coerce").dropna()
            ptx_info[str(fid)] = (len(grp), float(covs.max()) if len(covs) else float("nan"))

    return uniq_by_sample, recon_status, ptx_info


def _load_expected_table(path: str | Path | None) -> pd.DataFrame | None:
    if path is None:
        return None
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    sp_col = next((c for c in ("kit_species_label_normalized", "species", "taxon", "taxon_name") if c in df.columns), None)
    if sp_col is None:
        raise ValueError(f"{path}: expected composition TSV needs a 'species' or 'taxon' column")
    if not {"sample", "mixture"} & set(df.columns):
        raise ValueError(
            f"{path}: expected composition TSV needs a 'sample' or 'mixture' column to assign rows to samples"
        )
    df = df.copy()
    df["kit_species"] = df[sp_col].map(normalize_species_label)
    return df


def _match_expected_row(
    exp_df: pd.DataFrame,
    kit_species: str,
    sample: str,
    mix_label: str,
) -> pd.Series | None:
    """Return the unique expected-composition row for `(sample, mixture, kit_species)`, or None."""
    sub = exp_df[exp_df["kit_species"] == kit_species]
    if sub.empty:
        return None
    if "sample" in sub.columns:
        s_vals = sub["sample"].astype(str).str.strip()
        sample_hits = sub[s_vals == sample]
        if len(sample_hits) == 1:
            return sample_hits.iloc[0]
        if len(sample_hits) > 1:
            return None
        sub = sub[s_vals == ""]
        if sub.empty:
            return None
    # Without a sample match, only a non-blank mixture key assigns a row; a blank key matches nothing.
    if "mixture" not in sub.columns or not mix_label.strip():
        return None
    m_vals = sub["mixture"].astype(str).str.strip().str.casefold()
    sub = sub[m_vals == mix_label.strip().casefold()]
    return sub.iloc[0] if len(sub) == 1 else None


def _validate_stage_samples(
    samples: list[str] | None,
    base_prof: adapters.MethodProfile,
    exp_prof: adapters.MethodProfile | None,
    asm_prof: adapters.MethodProfile,
    ext_profiles: list[tuple[str, adapters.MethodProfile]],
) -> list[str]:
    stages: list[tuple[str, adapters.MethodProfile]] = [("baseline", base_prof)]
    if exp_prof is not None:
        stages.append(("expanded_db", exp_prof))
    stages.append(("assembly", asm_prof))
    for nm, pr in ext_profiles:
        stages.append((f"external '{nm}'", pr))

    for st_name, pr in stages:
        if not pr.samples:
            raise ValueError(f"{st_name} contains no samples")

    if samples is not None:
        use_samples = list(dict.fromkeys(samples))
        if not use_samples:
            raise ValueError("Requested sample list is empty")
        for st_name, pr in stages:
            missing = [s for s in use_samples if s not in pr.samples]
            if missing:
                raise ValueError(
                    f"{st_name} is missing requested sample(s): {', '.join(missing)} (found: {pr.samples})"
                )
        return use_samples

    base_set = set(base_prof.samples)
    asm_set = set(asm_prof.samples)
    if base_set != asm_set:
        only_b = sorted(base_set - asm_set)
        only_a = sorted(asm_set - base_set)
        raise ValueError(
            "Sample mismatch across stages: baseline and assembly must share the same sample set "
            f"(only in baseline: {', '.join(only_b) or '-'}; only in assembly: {', '.join(only_a) or '-'})"
        )
    if exp_prof is not None and set(exp_prof.samples) != base_set:
        only_b = sorted(base_set - set(exp_prof.samples))
        only_e = sorted(set(exp_prof.samples) - base_set)
        raise ValueError(
            "Sample mismatch across stages: expanded_db does not match baseline/assembly samples "
            f"(missing from expanded_db: {', '.join(only_b) or '-'}; extra in expanded_db: {', '.join(only_e) or '-'})"
        )
    for nm, pr in ext_profiles:
        missing = [s for s in base_prof.samples if s not in pr.samples]
        if missing:
            raise ValueError(
                f"Sample mismatch across stages: external '{nm}' is missing sample(s): {', '.join(missing)}"
            )
    return list(base_prof.samples)


def _resolve_stage_totals(
    use_samples: list[str],
    stage_entries: list[tuple[adapters.MethodProfile, dict[str, float | None]]],
) -> dict[str, float]:
    """Stages share cleaned input fragments. Validate each reported total before using it."""
    shared: dict[str, float] = {}
    for s in use_samples:
        reported = [(prof.method, totals[s]) for prof, totals in stage_entries if totals.get(s) is not None]
        total = reported[0][1] if reported else float("nan")
        if any(abs(value - total) > 1e-4 for _, value in reported):
            details = ", ".join(f"{method}={value:g}" for method, value in reported)
            raise ValueError(f"Conflicting input totals for sample {s}: {details}")
        for prof, _ in stage_entries:
            if prof.counts is not None and prof.counts[s].sum() > total + 1e-4:
                raise ValueError(f"{prof.method}: assigned fragments exceed the input total {total:g} for sample {s}")
        shared[s] = total
    return shared


def decompose_zymo(
    *,
    baseline: str | Path | dict[str, str | Path] | list[str],
    assembly: str | Path,
    outdir: str | Path,
    expanded_db: str | Path | dict[str, str | Path] | list[str] | None = None,
    baseline_format: str = "unclassified_meta",
    expanded_format: str = "unclassified_meta",
    assembly_format: str = "unclassified_meta",
    external: list[tuple[str, str, str | Path | dict[str, str | Path]]] | None = None,
    membership_tsv: str | Path | None = None,
    nodes: str | Path | None = None,
    expected_tsv: str | Path | None = None,
    samples: list[str] | None = None,
    mixture_types: dict[str, str] | None = None,
    rank: str = "S",
    min_count: float = 1.0,
    verify_manifests: bool = True,
) -> dict[str, Any]:
    """Run 4-way Zymo recovery decomposition and seal outputs under `outdir`."""
    mem_df, membership_source = _load_membership_with_source(membership_tsv)
    taxonomy = taxa.Taxonomy(nodes) if nodes is not None else None
    kit_species = list(mem_df["kit_species_label_normalized"])
    kit_norm_map = {normalize_species_label(sp).lower(): sp for sp in kit_species}

    base_prof, base_lin, base_own_tot = _load_stage_data(
        baseline, baseline_format, rank=rank, method_name="baseline",
        sample_names=samples, verify_manifests=verify_manifests,
    )
    asm_prof, asm_lin, asm_own_tot = _load_stage_data(
        assembly, assembly_format, rank=rank, method_name="assembly",
        sample_names=samples, verify_manifests=verify_manifests,
    )

    exp_prof = None
    exp_lin: dict[str, str] = {}
    exp_own_tot: dict[str, float | None] = {}
    if expanded_db is not None:
        exp_prof, exp_lin, exp_own_tot = _load_stage_data(
            expanded_db, expanded_format, rank=rank, method_name="expanded_db",
            sample_names=samples, verify_manifests=verify_manifests,
        )

    ext_stages: list[tuple[str, adapters.MethodProfile, dict[str, str], dict[str, float | None]]] = []
    for ext_name, ext_fmt, ext_in in (external or []):
        ep, el, et = _load_stage_data(
            ext_in, ext_fmt, rank=rank, method_name=ext_name,
            sample_names=samples, verify_manifests=verify_manifests,
        )
        ext_stages.append((ext_name, ep, el, et))

    use_samples = _validate_stage_samples(
        samples, base_prof, exp_prof, asm_prof, [(nm, ep) for nm, ep, _, _ in ext_stages],
    )

    stage_entries: list[tuple[adapters.MethodProfile, dict[str, float | None]]] = [
        (base_prof, base_own_tot),
        (asm_prof, asm_own_tot),
    ]
    if exp_prof is not None:
        stage_entries.append((exp_prof, exp_own_tot))
    for _, ep, _, et in ext_stages:
        stage_entries.append((ep, et))
    input_totals = _resolve_stage_totals(use_samples, stage_entries)
    b_cnt, b_ext = _profile_species_lookup(
        base_prof, kit_norm_map, lineages=base_lin, input_totals=input_totals, taxonomy=taxonomy,
    )
    a_cnt, a_ext = _profile_species_lookup(
        asm_prof, kit_norm_map, lineages=asm_lin, input_totals=input_totals, taxonomy=taxonomy,
    )
    e_cnt: dict[str, dict[str, float]] = {}
    e_ext: list[dict[str, Any]] = []
    if exp_prof is not None:
        e_cnt, e_ext = _profile_species_lookup(
            exp_prof, kit_norm_map, lineages=exp_lin, input_totals=input_totals, taxonomy=taxonomy,
        )

    ext_lookups = [
        (nm, _profile_species_lookup(ep, kit_norm_map, lineages=el, input_totals=input_totals, taxonomy=taxonomy))
        for nm, ep, el, _ in ext_stages
    ]

    # Count only kit and non-kit fragments resolved at the requested rank.
    assigned_at_rank = {}
    for name, (kit, extras) in [("baseline", (b_cnt, b_ext)), ("expanded_db", (e_cnt, e_ext)),
                                ("assembly", (a_cnt, a_ext)), *((f"ext_{nm}", data) for nm, data in ext_lookups)]:
        resolved = {sample: sum(counts.values()) for sample, counts in kit.items()}
        for candidate in extras:
            if candidate["candidate_category"] == "non_kit_taxon":
                resolved[candidate["sample"]] += candidate["count"]
        assigned_at_rank[name] = resolved

    uniq_cnt: dict[str, dict[str, float] | None] = {s: None for s in use_samples}
    recon_status = {s: "not_assessed" for s in use_samples}
    if assembly_format == "unclassified_meta" and not isinstance(assembly, list):
        asm_path = Path(assembly)
        if asm_path.is_dir():
            uniq_cnt, recon_status, _ = _load_assembly_extras(
                asm_path, rank, use_samples, kit_norm_map, taxonomy, verify_manifests=verify_manifests,
            )

    exp_df = _load_expected_table(expected_tsv)
    mem_lookup = mem_df.set_index("kit_species_label_normalized").to_dict("index")

    species_rows = []
    summary_rows = []
    unmatched_expected: list[str] = []
    for s in use_samples:
        mix_label = (mixture_types or {}).get(s, "")
        total = input_totals[s]
        n_base = n_exp_only = n_asm_rec = n_missed = 0
        l1_read_base = l1_read_exp = l1_read_asm = 0.0
        has_exp_read = has_exp_row = False
        b_sample = b_cnt.get(s)
        a_sample = a_cnt.get(s)
        e_sample = e_cnt.get(s) if exp_prof is not None else None
        if b_sample is None or a_sample is None or (exp_prof is not None and e_sample is None):
            raise ValueError(f"Sample {s!r} missing from loaded stage count tables")
        u_sample = uniq_cnt.get(s)

        for sp in kit_species:
            bc = float(b_sample.get(sp, 0.0))
            bs = _input_share(bc, total)
            ec = float(e_sample.get(sp, 0.0)) if e_sample is not None else float("nan")
            es = _input_share(ec, total)
            ac = float(a_sample.get(sp, 0.0))
            ash = _input_share(ac, total)
            uc = float(u_sample.get(sp, 0.0)) if u_sample is not None else float("nan")

            b_det = bc >= min_count
            e_det = (ec >= min_count) if exp_prof is not None else False
            a_det = ac >= min_count

            if b_det:
                stage = "baseline_detected"
                n_base += 1
            elif e_det:
                stage = "db_expansion_only"
                n_exp_only += 1
            elif a_det:
                stage = "assembly_recovered"
                n_asm_rec += 1
            else:
                stage = "still_missed"
                n_missed += 1

            row: dict[str, Any] = {
                "sample": s,
                "mixture": mix_label,
                "kit_species": sp,
                "baseline_detected": b_det,
                "expanded_db_detected": e_det if exp_prof is not None else pd.NA,
                "assembly_detected": a_det,
                "recovery_stage": stage,
                "baseline_count": round(bc, 6),
                "baseline_share": round(bs, 6),
                "expanded_db_count": round(ec, 6) if exp_prof is not None else float("nan"),
                "expanded_db_share": round(es, 6) if exp_prof is not None else float("nan"),
                "assembly_merged_count": round(ac, 6),
                "assembly_merged_share": round(ash, 6),
                "assembly_unique_count": round(uc, 6) if u_sample is not None else float("nan"),
                "added_reads_vs_baseline": round(ac - bc, 6),
                "added_reads_vs_expanded": round(ac - ec, 6) if exp_prof is not None else float("nan"),
            }
            for col, val in mem_lookup.get(sp, {}).items():
                row[f"ref_{col}"] = val
            for nm, (xc, _) in ext_lookups:
                count = float(xc[s].get(sp, 0.0))
                row[f"ext_{nm}_count"] = round(count, 6)
                row[f"ext_{nm}_share"] = round(_input_share(count, total), 6)

            if exp_df is not None:
                if "expected_read_prop" in exp_df.columns:
                    row["expected_read_prop"] = float("nan")
                if "expected_genome_prop" in exp_df.columns:
                    row["expected_genome_prop"] = float("nan")
                r0 = _match_expected_row(exp_df, sp, s, mix_label)
                if r0 is not None:
                    has_exp_row = True
                    if "expected_read_prop" in exp_df.columns and str(r0["expected_read_prop"]).strip():
                        erp = float(r0["expected_read_prop"])
                        row["expected_read_prop"] = erp
                        has_exp_read = True
                        l1_read_base += abs(bs - erp)
                        l1_read_asm += abs(ash - erp)
                        if exp_prof is not None:
                            l1_read_exp += abs(es - erp)
                    if "expected_genome_prop" in exp_df.columns and str(r0["expected_genome_prop"]).strip():
                        row["expected_genome_prop"] = float(r0["expected_genome_prop"])

            species_rows.append(row)

        if exp_df is not None and not has_exp_row:
            unmatched_expected.append(s)
        asm_extras_s = [r for r in a_ext if r["sample"] == s]
        non_kit_counts = defaultdict(float)
        for row in asm_extras_s:
            if row["candidate_category"] == "non_kit_taxon":
                non_kit_counts[row["taxon_id"] or row["feature_id"]] += row["count"]
        n_non_kit = sum(count >= min_count for count in non_kit_counts.values())
        n_seq_only = sum(1 for r in asm_extras_s if r["candidate_category"] == "sequence_only_unresolved")
        remainders = {}
        for name, resolved in assigned_at_rank.items():
            remainder = float("nan")
            if s in resolved and pd.notna(total):
                remainder = max(0.0, total - resolved[s])
            remainders[f"{name}_unassigned_at_rank_fragments"] = round(remainder, 6)
        summary_rows.append({
            "sample": s,
            "mixture": mix_label,
            "n_kit_species": len(kit_species),
            "n_baseline_detected": n_base,
            "n_db_expansion_recovered": n_exp_only,
            "n_assembly_recovered": n_asm_rec,
            "n_still_missed": n_missed,
            "n_extra_non_kit_taxa": n_non_kit,
            "n_sequence_only_unresolved": n_seq_only,
            "reconciliation_status": recon_status.get(s, "not_assessed"),
            "baseline_input_fragments": round(total, 6),
            "expanded_db_input_fragments": round(total, 6) if exp_prof is not None else float("nan"),
            "assembly_input_fragments": round(total, 6),
            **{f"ext_{nm}_input_fragments": round(total, 6) for nm, _, _, _ in ext_stages},
            "read_prop_l1_baseline": round(l1_read_base, 6) if has_exp_read else float("nan"),
            "read_prop_l1_expanded_db": round(l1_read_exp, 6) if (has_exp_read and exp_prof is not None) else float("nan"),
            "read_prop_l1_assembly": round(l1_read_asm, 6) if has_exp_read else float("nan"),
            **remainders,
            "membership_source": membership_source,
        })

    species_df = pd.DataFrame(species_rows)
    extra_rows = [*b_ext, *e_ext, *a_ext]
    for _, (_, xext) in ext_lookups:
        extra_rows.extend(xext)
    extra_cols = ["stage", "sample", "feature_id", "taxon_id", "label", "source",
                  "identity_class", "candidate_category", "count", "share_of_total"]
    extra_df = pd.DataFrame(extra_rows, columns=extra_cols)
    if not extra_df.empty:
        extra_df = extra_df[extra_df["sample"].isin(use_samples)].reset_index(drop=True)
    summary_df = pd.DataFrame(summary_rows)

    md_lines = [
        "# ZymoBIOMICS Recovery Decomposition (Figure 2 / Figure 3)",
        "",
        f"- Samples scored: {', '.join(use_samples)}",
        f"- Detection threshold (`--min-count`): {min_count}",
        f"- Membership source: `{membership_source}`",
        "- Shares use total input fragments. An unknown or zero denominator leaves shares and their errors unassessed (NA).",
        "- A native panel classifier taxID needs a matching taxonomy path, stated rank, ranked lineage or kit mapping. "
        "A feature without that evidence is reported as `unresolved_at_rank`.",
        "- Unassigned-at-rank fragments equal the input total minus all counts reported at the scored rank. "
        "The remainder includes sequence-only panel counts and can also include unclassified, filtered and above-rank fragments.",
        "- Interpretation caveat: comparing Kraken2 Standard-8 against Centrifuger core_nt changes both database and "
        "classifier; DB-expansion vs assembly recovery must be isolated under the same expanded reference.",
    ]
    if membership_source == BUILTIN_FALLBACK_SOURCE:
        md_lines.append(
            "- Warning: default `zymo_reference_membership.tsv` was missing; built-in 10-species fallback was used."
        )
    if unmatched_expected:
        log.warning(
            "No expected composition row matched sample(s) %s by sample or mixture key; their errors stay unassessed",
            ", ".join(unmatched_expected),
        )
        md_lines.append(
            f"- Warning: No expected composition row matched: {', '.join(unmatched_expected)}. "
            "Expected proportions and their errors are unassessed (NA) for these samples."
        )
    md_lines.extend([
        "",
        "## Per-Sample Recovery Summary",
        "",
    ])
    if not summary_df.empty:
        md_lines.append("| " + " | ".join(summary_df.columns) + " |")
        md_lines.append("| " + " | ".join("---" for _ in summary_df.columns) + " |")
        for _, r in summary_df.iterrows():
            vals = ["NA" if pd.isna(v) else str(v) for v in r]
            md_lines.append("| " + " | ".join(vals) + " |")
    md_text = "\n".join(md_lines) + "\n"

    out_path = Path(outdir).resolve()
    previous = manifest.previous_artifacts(out_path)
    manifest.begin(out_path, "zymo-decomposition")
    sp_tsv = out_path / "zymo_species_decomposition.tsv"
    ex_tsv = out_path / "zymo_extra_candidates.tsv"
    sm_tsv = out_path / "zymo_summary.tsv"
    rp_md = out_path / "zymo_report.md"

    with staged(sp_tsv) as tmp:
        species_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(ex_tsv) as tmp:
        extra_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(sm_tsv) as tmp:
        summary_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(rp_md) as tmp:
        tmp.write_text(md_text)

    sealed_files = [sp_tsv.name, ex_tsv.name, sm_tsv.name, rp_md.name]
    manifest.remove_stale(out_path, previous, sealed_files, allowed_names=set(sealed_files))
    manifest.seal(
        out_path,
        sealed_files,
        {
            "step": "zymo-decomposition",
            "taxonomy_nodes_sha256": manifest.sha256(nodes) if nodes is not None else None,
            "samples": use_samples,
            "rank": rank,
            "min_count": min_count,
            "membership_source": membership_source,
        },
    )
    return {
        "outdir": str(out_path),
        "species_tsv": str(sp_tsv),
        "extra_tsv": str(ex_tsv),
        "summary_tsv": str(sm_tsv),
        "report_md": str(rp_md),
        "membership_source": membership_source,
        "species": species_df,
        "extra": extra_df,
        "summary": summary_df,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline", nargs="+", required=True, help="Baseline path or sample=path pairs")
    ap.add_argument("--baseline-format", default="unclassified_meta",
                    choices=["unclassified_meta", "kraken2", "bracken", "centrifuger_quant", "centrifuger_quant_fmt3"])
    ap.add_argument("--expanded-db", nargs="+", default=None,
                    help="Optional expanded-DB reclassification path or sample=path pairs (no assembly)")
    ap.add_argument("--expanded-format", default="unclassified_meta",
                    choices=["unclassified_meta", "kraken2", "bracken", "centrifuger_quant", "centrifuger_quant_fmt3"])
    ap.add_argument("--assembly", nargs="+", required=True, help="unclassified_meta assembly+merged output path")
    ap.add_argument("--assembly-format", default="unclassified_meta",
                    choices=["unclassified_meta", "kraken2", "bracken", "centrifuger_quant", "centrifuger_quant_fmt3"])
    ap.add_argument("--external", action="append", default=[],
                    help="Optional extra profile as name=format:path (repeatable)")
    ap.add_argument("--nodes", help="Optional index taxonomy nodes.dmp for mapping strain IDs to kit species")
    ap.add_argument("--membership", default=None, help="Zymo species DB membership TSV")
    ap.add_argument("--expected-tsv", default=None, help="Optional expected read/genome proportions TSV")
    ap.add_argument("--samples", default=None, help="Optional comma-separated sample IDs (for single-file inputs)")
    ap.add_argument("--mixtures", default=None, help="Optional sample=even|log mapping")
    ap.add_argument("--rank", default="S")
    ap.add_argument("--min-count", type=float, default=1.0)
    ap.add_argument("--no-verify-manifests", action="store_true")
    ap.add_argument("-o", "--outdir", required=True)
    args = ap.parse_args(argv)

    def _unwrap(vals):
        return vals[0] if len(vals) == 1 else vals

    ext_list = []
    for spec in args.external:
        nm, rest = spec.split("=", 1)
        fmt, path = rest.split(":", 1)
        ext_list.append((nm.strip(), fmt.strip(), path.strip()))

    sample_list = [x.strip() for x in args.samples.split(",") if x.strip()] if args.samples else None
    mix_map = {}
    if args.mixtures:
        for item in args.mixtures.split(","):
            if "=" in item:
                k, v = item.split("=", 1)
                mix_map[k.strip()] = v.strip()

    res = decompose_zymo(
        baseline=_unwrap(args.baseline),
        assembly=_unwrap(args.assembly),
        outdir=args.outdir,
        expanded_db=_unwrap(args.expanded_db) if args.expanded_db else None,
        baseline_format=args.baseline_format,
        expanded_format=args.expanded_format,
        assembly_format=args.assembly_format,
        external=ext_list,
        membership_tsv=args.membership,
        nodes=args.nodes,
        expected_tsv=args.expected_tsv,
        samples=sample_list,
        mixture_types=mix_map or None,
        rank=args.rank,
        min_count=args.min_count,
        verify_manifests=not args.no_verify_manifests,
    )
    print(Path(res["report_md"]).read_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
