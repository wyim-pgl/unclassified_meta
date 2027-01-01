#!/usr/bin/env python3
"""Pre-ML unhit contig/ORF census, panel vs background split/chimera audit, and Barnard-Rubin MI dof audit.

Implements:
  - `unhit-census` (Issue #32 Step 1): gatekeeper census of unhit contigs, read shares, 6-frame candidate ORFs,
    and data-driven go/no-go decision (`ml_layer_gate`) across sealed `unclassified-meta run` directories.
  - `panel-split-audit` (Issue #5 2d): audits sealed `taxa-table --merge-panel` + `panel-build` outputs for
    dual/split organism rows and `--min-cover` chimera sensitivity.
  - `mi-dof-audit` (Issue #5 3c): audits sealed `da --imputations` folders to separate small complete-data
    residual `dof` from high assignment-uncertainty `FMI` in Barnard-Rubin adjusted `df`.
"""
from __future__ import annotations

import argparse
from difflib import SequenceMatcher
import math
import os
import re
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from unclassified_meta import da, em, io_utils, manifest, panel, panel_taxonomy, taxa  # noqa: E402
from unclassified_meta.io_utils import preflight, read_fasta, refuse_overlap, staged  # noqa: E402

STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
_COMP_TABLE = str.maketrans({
    "A": "T", "T": "A", "C": "G", "G": "C",
    "U": "A", "N": "N",
})
_EMPTY_HIT_TOKENS = frozenset({"", "-", "na", "nan", "none"})

UNHIT_CENSUS_ALLOWED = frozenset({"unhit_contig_census.tsv", "unhit_contigs_detail.tsv"})
PANEL_SPLIT_ALLOWED = frozenset({
    "panel_split_candidates.tsv",
    "large_collapse_audit.tsv",
    "cover_sensitivity_grid.tsv",
})
MI_DOF_ALLOWED = frozenset({"mi_dof_audit.tsv", "mi_dof_summary.tsv"})
_IMP_RESULT_RE = re.compile(r"^imputations/ancombc2_results_(\d{3,})\.tsv$")

_HIGH_LEVEL_CLADES = frozenset({
    "root", "cellular organisms", "viruses", "bacteria", "archaea", "eukaryota", "unclassified",
})
_GENERIC_FIRST_TOKENS = frozenset({
    "unmatched", "unclassified", "uncultured", "candidatus", "synthetic", "vector",
    "virus", "viruses", "phage", "bacterium", "bacteria", "sp", "species", "strain",
})


def _collect_dir_files(folder: Path) -> list[Path]:
    """All files inside `folder` (following links) plus the folder's manifest files, for overlap checks."""
    out: list[Path] = []
    for root, _, files in os.walk(folder, followlinks=True):
        for fname in files:
            out.append(Path(root) / fname)
    return out


def _refuse_dir_overlap(outdir: Path, input_dirs: list[Path], input_files: list[Path], command: str) -> None:
    """Verify `outdir` neither overlaps nor nests with any input directory or input file."""
    out_real = Path(os.path.realpath(outdir))
    for in_dir in input_dirs:
        in_real = Path(os.path.realpath(in_dir))
        if out_real == in_real or in_real in out_real.parents or out_real in in_real.parents:
            raise ValueError(
                f"{command}: output folder {outdir} overlaps input directory {in_dir}; "
                "write audit outputs to a separate directory"
            )
    preflight(command, input_files, owned_dirs=[outdir])


def _write_sealed_tsvs(
    outdir: Path,
    step: str,
    tables: list[tuple[str, pd.DataFrame, list[str]]],
    allowed_names: frozenset[str],
    record: dict,
    input_files: list[Path],
) -> dict[str, Path]:
    """Atomically write comment-headed TSVs, remove stale artifacts, and seal `MANIFEST.json` last."""
    out_names = [name for name, _, _ in tables]
    planned_paths = [outdir / name for name in (*out_names, manifest.NAME, manifest.MARKER)]
    refuse_overlap(planned_paths, input_files, step)

    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, step)
    written_paths: dict[str, Path] = {}
    for name, df, headers in tables:
        dst = outdir / name
        with staged(dst) as tmp:
            with open(tmp, "w", encoding="utf-8") as fh:
                for h in headers:
                    fh.write("# " + " ".join(h.split()) + "\n")
                df.to_csv(fh, sep="\t", index=False, na_rep="NA")
        written_paths[name] = dst

    manifest.remove_stale(outdir, previous, out_names, allowed_names=allowed_names)
    manifest.seal(outdir, out_names, {"step": step, **record})
    return written_paths


def _revcomp(seq: str) -> str:
    """Upper-case DNA reverse complement (U -> T; non-ACGT bases -> N)."""
    norm = "".join(ch if ch in "ACGT" else ("T" if ch == "U" else "N") for ch in seq.upper())
    return norm.translate(_COMP_TABLE)[::-1]


def _normalize_dna(seq: str) -> str:
    return "".join(ch if ch in "ACGT" else ("T" if ch == "U" else "N") for ch in seq.upper())


def count_6frame_orfs(seq: str, min_aa: int = 60, mode: str = "stop_to_stop") -> tuple[int, int, int]:
    """Scan all 6 reading frames of `seq`.

    Returns `(n_orfs_ge_min_aa, max_orf_aa, n_atg_orfs_ge_min_aa)`:
      - `stop_to_stop`: maximal stop-free reading segments (including contig-edge partial ends) >= `min_aa`.
      - `atg_to_stop`: leftmost `ATG` to next in-frame stop codon (or 3' end) within each stop-free segment >= `min_aa`.
    """
    if min_aa < 1:
        raise ValueError(f"--min-orf-aa must be >= 1, got {min_aa}")
    if mode not in ("stop_to_stop", "atg_to_stop"):
        raise ValueError(f"unknown ORF mode {mode!r}; expected 'stop_to_stop' or 'atg_to_stop'")

    fwd = _normalize_dna(seq)
    rev = fwd.translate(_COMP_TABLE)[::-1]

    n_stop_orfs = 0
    max_stop_aa = 0
    n_atg_orfs = 0
    max_atg_aa = 0

    for strand_seq in (fwd, rev):
        slen = len(strand_seq)
        for frame in (0, 1, 2):
            seg_len = 0
            first_atg_offset: int | None = None
            for pos in range(frame, slen - 2, 3):
                codon = strand_seq[pos : pos + 3]
                if codon in STOP_CODONS:
                    if seg_len > max_stop_aa:
                        max_stop_aa = seg_len
                    if seg_len >= min_aa:
                        n_stop_orfs += 1
                    if first_atg_offset is not None:
                        atg_len = seg_len - first_atg_offset
                        if atg_len > max_atg_aa:
                            max_atg_aa = atg_len
                        if atg_len >= min_aa:
                            n_atg_orfs += 1
                    seg_len = 0
                    first_atg_offset = None
                else:
                    if codon == "ATG" and first_atg_offset is None:
                        first_atg_offset = seg_len
                    seg_len += 1
            # Trailing 3' segment reaching contig boundary
            if seg_len > 0:
                if seg_len > max_stop_aa:
                    max_stop_aa = seg_len
                if seg_len >= min_aa:
                    n_stop_orfs += 1
                if first_atg_offset is not None:
                    atg_len = seg_len - first_atg_offset
                    if atg_len > max_atg_aa:
                        max_atg_aa = atg_len
                    if atg_len >= min_aa:
                        n_atg_orfs += 1

    if mode == "atg_to_stop":
        return n_atg_orfs, max_atg_aa, n_atg_orfs
    return n_stop_orfs, max_stop_aa, n_atg_orfs


def _compute_n50(lengths: list[int]) -> int:
    """Standard N50 over positive contig lengths (0 when empty)."""
    if not lengths:
        return 0
    ordered = sorted((int(x) for x in lengths if int(x) > 0), reverse=True)
    if not ordered:
        return 0
    half = 0.5 * sum(ordered)
    seen = 0
    for length in ordered:
        seen += length
        if seen >= half:
            return length
    return ordered[-1]


def _length_band(length: int) -> str:
    if length < 500:
        return "<500"
    if length < 1000:
        return "500-999"
    if length < 3000:
        return "1000-2999"
    return ">=3000"


def _parse_run_specs(specs: list[str]) -> list[tuple[str, Path]]:
    if not specs:
        raise ValueError("at least one --run LABEL=RUN_DIR is required")
    parsed: list[tuple[str, Path]] = []
    seen_labels: set[str] = set()
    for raw in specs:
        label, sep, path_str = str(raw).partition("=")
        label = label.strip()
        path_str = path_str.strip()
        if not sep or not label or not path_str:
            raise ValueError(f"--run must have format LABEL=RUN_DIR, got {raw!r}")
        if label in seen_labels:
            raise ValueError(f"duplicate --run label {label!r}")
        seen_labels.add(label)
        parsed.append((label, Path(path_str).resolve()))
    return parsed


def run_unhit_census(
    runs: list[tuple[str, str | Path]],
    outdir: str | Path,
    *,
    min_orf_aa: int = 60,
    min_unhit_read_pct: float = 2.0,
    min_unhit_contigs: int = 25,
    orf_mode: str = "stop_to_stop",
) -> tuple[Path, Path]:
    """Audit unhit contig scale, read shares, 6-frame candidate ORFs, and ML gate across sealed `run` folders."""
    if not runs:
        raise ValueError("runs must not be empty")
    if min_orf_aa < 1:
        raise ValueError("--min-orf-aa must be >= 1")
    if min_unhit_read_pct < 0 or not np.isfinite(min_unhit_read_pct):
        raise ValueError("--min-unhit-read-pct must be a finite number >= 0")
    if min_unhit_contigs < 0:
        raise ValueError("--min-unhit-contigs must be >= 0")

    out_path = Path(outdir).resolve()
    norm_runs = [(str(lbl).strip(), Path(rdir).resolve()) for lbl, rdir in runs]
    if len({lbl for lbl, _ in norm_runs}) != len(norm_runs):
        raise ValueError("duplicate run labels in run_unhit_census")

    required_run = (
        "contigs/contigs.fa",
        "tables/contig_category.tsv",
        "tables/contig_counts.tsv",
        "tables/input_summary.tsv",
    )

    run_records: dict[str, dict] = {}
    all_input_files: list[Path] = []
    all_input_dirs: list[Path] = []
    for label, rdir in norm_runs:
        rec = manifest.verify(rdir, required=required_run, what=f"run outputs ({label})")
        run_records[label] = rec
        all_input_dirs.append(rdir)
        all_input_files.extend(_collect_dir_files(rdir))

    _refuse_dir_overlap(out_path, all_input_dirs, all_input_files, "unhit-census")

    census_rows: list[dict] = []
    detail_rows: list[dict] = []

    for label, rdir in norm_runs:
        seqs = dict(read_fasta(rdir / "contigs" / "contigs.fa"))
        cat_df = pd.read_csv(
            rdir / "tables" / "contig_category.tsv",
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        cnt_df = pd.read_csv(
            rdir / "tables" / "contig_counts.tsv",
            sep="\t",
            dtype={"contig": str},
            keep_default_na=False,
        )
        in_df = pd.read_csv(
            rdir / "tables" / "input_summary.tsv",
            sep="\t",
            dtype={"sample": str},
            keep_default_na=False,
        )

        missing_cat_cols = {"contig", "length", "category", "best_hit"} - set(cat_df.columns)
        if missing_cat_cols:
            raise ValueError(f"{rdir / 'tables/contig_category.tsv'}: missing columns {sorted(missing_cat_cols)}")
        if "contig" not in cnt_df.columns:
            raise ValueError(f"{rdir / 'tables/contig_counts.tsv'}: missing 'contig' column")
        if not {"sample", "unclassified_reads"} <= set(in_df.columns):
            raise ValueError(f"{rdir / 'tables/input_summary.tsv'}: needs 'sample' and 'unclassified_reads'")

        cat_contigs = list(cat_df["contig"])
        if set(cat_contigs) != set(seqs) or len(cat_contigs) != len(seqs):
            raise ValueError(f"{rdir}: contigs in contig_category.tsv do not match contigs/contigs.fa")
        if list(cnt_df["contig"]) != cat_contigs:
            cnt_df = cnt_df.set_index("contig").reindex(cat_contigs).reset_index()
            if cnt_df.isna().to_numpy().any():
                raise ValueError(f"{rdir}: contigs in contig_counts.tsv do not match contig_category.tsv")

        sample_cols = [c for c in cnt_df.columns if c != "contig"]
        cnt_mat = cnt_df[sample_cols].apply(pd.to_numeric, errors="raise").to_numpy(dtype=np.int64)
        per_contig_reads = cnt_mat.sum(axis=1) if cnt_mat.size else np.zeros(len(cat_df), dtype=np.int64)
        per_contig_present = (cnt_mat > 0).sum(axis=1) if cnt_mat.size else np.zeros(len(cat_df), dtype=np.int64)

        lengths = [len(seqs[cid]) for cid in cat_contigs]
        total_contigs = len(cat_contigs)
        total_assembled_bp = int(sum(lengths))
        total_readback_fragments = int(per_contig_reads.sum())
        total_unclassified_reads = int(pd.to_numeric(in_df["unclassified_reads"], errors="raise").sum())
        has_reads_used = (
            "reads_used" in in_df.columns
            and len(in_df) > 0
            and (in_df["reads_used"].astype(str).str.strip() != "").all()
        )
        total_pool_reads_used = (
            int(pd.to_numeric(in_df["reads_used"], errors="raise").sum())
            if has_reads_used
            else total_unclassified_reads
        )
        total_input_reads = (
            int(pd.to_numeric(in_df["total_reads"], errors="raise").sum())
            if "total_reads" in in_df.columns
            else total_unclassified_reads
        )

        unhit_lengths: list[int] = []
        band_counts = {"<500": 0, "500-999": 0, "1000-2999": 0, ">=3000": 0}
        unhit_fragments = 0
        unhit_orfs_total = 0
        unhit_atg_orfs_total = 0

        for idx, row in enumerate(cat_df.itertuples(index=False)):
            cid = str(row.contig)
            cat_val = str(row.category).strip()
            hit_val = str(row.best_hit).strip().lower()
            is_unhit = (cat_val == "unclassified") and (hit_val in _EMPTY_HIT_TOKENS)
            if not is_unhit:
                continue
            seq = seqs[cid]
            clen = len(seq)
            band = _length_band(clen)
            band_counts[band] += 1
            unhit_lengths.append(clen)

            frag_cnt = int(per_contig_reads[idx])
            n_pres = int(per_contig_present[idx])
            unhit_fragments += frag_cnt

            n_orfs, max_aa, n_atg = count_6frame_orfs(seq, min_aa=min_orf_aa, mode=orf_mode)
            unhit_orfs_total += n_orfs
            unhit_atg_orfs_total += n_atg

            norm_seq = _normalize_dna(seq)
            gc_count = norm_seq.count("G") + norm_seq.count("C")
            acgt_count = sum(norm_seq.count(b) for b in "ACGT")
            gc_pct = round(100.0 * gc_count / acgt_count, 2) if acgt_count else 0.0
            circ_bp = int(float(getattr(row, "circular_overlap_bp", 0) or 0))
            rel_note = str(getattr(row, "reliability_note", "") or "")

            detail_rows.append({
                "run_label": label,
                "contig": cid,
                "length": clen,
                "length_band": band,
                "readback_fragments": frag_cnt,
                "n_samples_present": n_pres,
                "orfs_ge_min_aa": n_orfs,
                "atg_orfs_ge_min_aa": n_atg,
                "max_orf_aa": max_aa,
                "gc_pct": gc_pct,
                "circular_overlap_bp": circ_bp,
                "reliability_note": rel_note,
            })

        unhit_contigs = len(unhit_lengths)
        unhit_bp = int(sum(unhit_lengths))
        unhit_n50 = _compute_n50(unhit_lengths)
        share_assembled_pct = (
            100.0 * unhit_fragments / total_readback_fragments if total_readback_fragments > 0 else 0.0
        )
        # `contig_counts.tsv` aligns the `reads_used` pool (which may be subsampled, e.g. 1M/sample in RNA);
        # divide by `total_pool_reads_used` so subsampling never deflates the unclassified-pool share or gate!
        share_unclassified_pct = (
            100.0 * unhit_fragments / total_pool_reads_used if total_pool_reads_used > 0 else 0.0
        )

        meets_pct = share_unclassified_pct >= min_unhit_read_pct
        meets_cnt = unhit_contigs >= min_unhit_contigs
        gate = "proceed_to_ml_evidence_eval" if (meets_pct or meets_cnt) else "stop_small_unhit_pool"
        if meets_pct and meets_cnt:
            gate_reason = "meets_read_pct_and_contig_thresholds"
        elif meets_pct:
            gate_reason = "meets_read_pct_threshold"
        elif meets_cnt:
            gate_reason = "meets_contig_threshold"
        else:
            gate_reason = "below_read_pct_and_contig_thresholds"

        census_rows.append({
            "run_label": label,
            "run_dir": str(rdir),
            "n_samples": len(in_df),
            "total_input_reads": total_input_reads,
            "total_unclassified_reads": total_unclassified_reads,
            "total_pool_reads_used": total_pool_reads_used,
            "total_contigs": total_contigs,
            "total_assembled_bp": total_assembled_bp,
            "total_readback_fragments": total_readback_fragments,
            "unhit_contigs": unhit_contigs,
            "unhit_bp": unhit_bp,
            "unhit_n50": unhit_n50,
            "unhit_lt_500": band_counts["<500"],
            "unhit_500_999": band_counts["500-999"],
            "unhit_1000_2999": band_counts["1000-2999"],
            "unhit_ge_3000": band_counts[">=3000"],
            "unhit_readback_fragments": unhit_fragments,
            "unhit_share_of_assembled_pct": round(share_assembled_pct, 6),
            "unhit_share_of_unclassified_pct": round(share_unclassified_pct, 6),
            "min_orf_aa": min_orf_aa,
            "orf_mode": orf_mode,
            "unhit_orfs_ge_min_aa": unhit_orfs_total,
            "unhit_atg_orfs_ge_min_aa": unhit_atg_orfs_total,
            "min_unhit_read_pct": min_unhit_read_pct,
            "min_unhit_contigs": min_unhit_contigs,
            "ml_layer_gate": gate,
            "gate_reason": gate_reason,
        })

    # Re-verify input seals so concurrent changes during reading are caught
    for label, rdir in norm_runs:
        if manifest.verify(rdir, required=required_run, what=f"run outputs ({label})")["artifacts"] != run_records[label]["artifacts"]:
            raise manifest.ManifestError(f"{rdir} changed while unhit-census was reading it; run again")

    census_df = pd.DataFrame(census_rows)
    detail_cols = [
        "run_label", "contig", "length", "length_band", "readback_fragments", "n_samples_present",
        "orfs_ge_min_aa", "atg_orfs_ge_min_aa", "max_orf_aa", "gc_pct", "circular_overlap_bp", "reliability_note",
    ]
    detail_df = pd.DataFrame(detail_rows, columns=detail_cols)

    written = _write_sealed_tsvs(
        out_path,
        "unhit-census",
        [
            (
                "unhit_contig_census.tsv",
                census_df,
                [
                    "Issue #32 Step 1 gatekeeper census of unhit contigs (category == unclassified, empty best_hit) "
                    "and 6-frame candidate ORFs across sealed unclassified-meta run directories.",
                    f"Gate rule: proceed_to_ml_evidence_eval when unhit_share_of_unclassified_pct >= {min_unhit_read_pct} "
                    f"or unhit_contigs >= {min_unhit_contigs}; else stop_small_unhit_pool.",
                ],
            ),
            (
                "unhit_contigs_detail.tsv",
                detail_df,
                [
                    f"Per-contig detail for unhit contigs across {len(norm_runs)} run(s); "
                    f"6-frame ORF mode={orf_mode}, min_orf_aa={min_orf_aa}.",
                ],
            ),
        ],
        UNHIT_CENSUS_ALLOWED,
        {
            "runs": {lbl: str(rdir) for lbl, rdir in norm_runs},
            "run_manifest_sha256": {lbl: manifest.sha256(rdir / manifest.NAME) for lbl, rdir in norm_runs},
            "min_orf_aa": min_orf_aa,
            "orf_mode": orf_mode,
            "min_unhit_read_pct": min_unhit_read_pct,
            "min_unhit_contigs": min_unhit_contigs,
        },
        all_input_files,
    )
    return written["unhit_contig_census.tsv"], written["unhit_contigs_detail.tsv"]


def _to_bool_strict(val) -> bool:
    return str(val).strip().lower() in ("true", "1", "yes")


def _normalize_organism_stem(label: str) -> str:
    """Strip panel-build annotations (`[c98_001]`, `(protein only)`, `(reference genome)`, `-like`) to canonical stem."""
    s = str(label or "").strip()
    if not s:
        return ""
    s = re.sub(r"\s*\[[A-Za-z0-9_.\-]+\]\s*$", "", s)
    for pat in (
        r"\s*\(protein only\)\s*$",
        r"\s*\(reference genome\)\s*$",
        r"\s*\((?:Kraken2|Centrifuger) contig assignment\)\s*$",
    ):
        s = re.sub(pat, "", s, flags=re.IGNORECASE)
    s = re.sub(r"(?:[\-\s]+like)\s*$", "", s, flags=re.IGNORECASE)
    s = re.sub(r"[\-_]+", " ", s)
    s = re.sub(r"\s+", " ", s).strip().lower()
    return s


def _parse_cover_grid(grid: str | list[float] | tuple[float, ...]) -> list[float]:
    if isinstance(grid, str):
        parts = [p.strip() for p in grid.split(",") if p.strip()]
    else:
        parts = [str(p).strip() for p in grid if str(p).strip()]
    if not parts:
        raise ValueError("--cover-grid must contain at least one value in [0, 1]")
    vals: list[float] = []
    for p in parts:
        v = float(p)
        if not (0.0 <= v <= 1.0):
            raise ValueError(f"--cover-grid value must lie in [0, 1], got {v}")
        vals.append(round(v, 6))
    return sorted(set(vals))


def _match_panel_to_background(
    panel_stems: list[str],
    panel_taxid: str,
    bg_stem: str,
    bg_taxid: str,
    bg_lineage: str,
    tax: taxa.Taxonomy | None,
) -> str | None:
    """Return match_kind when an uncollapsed panel feature corresponds to a background taxon row, else None."""
    if not bg_stem:
        return None
    for pst in panel_stems:
        if not pst or pst.startswith("unmatched sequence"):
            continue
        if pst == bg_stem:
            return "exact_stem"
    if panel_taxid and bg_taxid:
        if panel_taxid == bg_taxid or (tax is not None and panel_taxid in tax.path(bg_taxid)):
            return "above_rank_ancestor"
    for pst in panel_stems:
        if not pst or pst.startswith("unmatched sequence"):
            continue
        short_len = min(len(pst), len(bg_stem))
        if short_len >= 5 and (pst.startswith(bg_stem + " ") or bg_stem.startswith(pst + " ")):
            return "prefix_stem"
        if short_len >= 6 and SequenceMatcher(None, pst, bg_stem).ratio() >= 0.85:
            return "near_identical_stem"

    lineage_parts = [
        _normalize_organism_stem(x)
        for x in str(bg_lineage or "").split(";")
        if str(x).strip()
    ]
    # Immediate parent clade (e.g. genus of a species row), excluding top-level superkingdoms like "viruses"
    parent_clade = lineage_parts[-2] if len(lineage_parts) >= 2 else ""
    if parent_clade and len(parent_clade) >= 5 and parent_clade not in _HIGH_LEVEL_CLADES:
        for pst in panel_stems:
            if not pst or pst.startswith("unmatched sequence"):
                continue
            first_tok = pst.split(" ", 1)[0]
            if first_tok not in _GENERIC_FIRST_TOKENS and (pst == parent_clade or pst.startswith(parent_clade + " ")):
                return "same_genus_lineage"
    return None


def run_panel_split_audit(
    merged_taxa_dir: str | Path,
    panel_dir: str | Path,
    outdir: str | Path,
    *,
    panel_classified: str | Path | None = None,
    nodes: str | Path | None = None,
    names: str | Path | None = None,
    cover_grid: str | tuple[float, ...] | list[float] = (0.0, 0.25, 0.50, 0.75),
    large_length_bp: int = 3000,
    min_score: int = 0,
    min_hitlen: int = 0,
    min_support: float = 0.8,
    min_classified: float = 0.5,
) -> dict[str, Path]:
    """Audit background vs panel split rows and `--min-cover` chimera sensitivity (Issue #5 2d)."""
    if large_length_bp < 1:
        raise ValueError("--large-length-bp must be >= 1")
    merged_path = Path(merged_taxa_dir).resolve()
    p_path = Path(panel_dir).resolve()
    out_path = Path(outdir).resolve()

    if panel_classified is not None and (nodes is None or names is None):
        raise ValueError("--panel-classified requires both --nodes and --names")
    if (nodes is None) != (names is None):
        raise ValueError("--nodes and --names must be provided together")
    with_cover_grid = panel_classified is not None
    grid_vals = _parse_cover_grid(cover_grid) if with_cover_grid else []

    rec_merged = manifest.verify(
        merged_path,
        required=("counts.tsv", "features.tsv", "collapsed.tsv", "reconciliation.tsv"),
        what="merged taxa-table outputs",
    )
    prov_panel = panel.verify_panel(p_path)

    all_input_dirs = [merged_path, p_path]
    all_input_files = _collect_dir_files(merged_path) + _collect_dir_files(p_path)
    ext_shas: dict[str, str] = {}
    cfr_path = Path(panel_classified).resolve() if panel_classified is not None else None
    nodes_path = Path(nodes).resolve() if nodes is not None else None
    names_path = Path(names).resolve() if names is not None else None
    ext_pairs = [
        (tag, fp)
        for tag, fp in (("panel_classified", cfr_path), ("nodes", nodes_path), ("names", names_path))
        if fp is not None
    ]
    if ext_pairs:
        for tag, fp in ext_pairs:
            if not fp.is_file():
                raise FileNotFoundError(f"missing {tag} file: {fp}")
            ext_shas[tag] = manifest.sha256(fp)
            all_input_files.append(fp)
        manifest.verify_consumed([fp for _, fp in ext_pairs], what="panel-split-audit inputs")

    _refuse_dir_overlap(out_path, all_input_dirs, all_input_files, "panel-split-audit")

    # 1. Verify reconciliation.tsv (`status == "ok"` across all samples)
    recon_df = pd.read_csv(merged_path / "reconciliation.tsv", sep="\t", dtype=str, keep_default_na=False)
    if recon_df.empty or not {"sample", "status"} <= set(recon_df.columns):
        raise ValueError(f"{merged_path / 'reconciliation.tsv'}: missing sample/status rows")
    bad_recon = recon_df[recon_df["status"] != "ok"]
    if not bad_recon.empty:
        details = ", ".join(f"{r.sample}={r.status}" for r in bad_recon.itertuples(index=False))
        raise ValueError(f"{merged_path / 'reconciliation.tsv'}: reconciliation status != 'ok' ({details})")

    # 2. Load merged & panel tables
    counts_df = pd.read_csv(merged_path / "counts.tsv", sep="\t", dtype={"feature_id": str}).set_index("feature_id")
    sample_cols = list(counts_df.columns)
    counts_num = counts_df.apply(pd.to_numeric, errors="raise")
    m_feats = pd.read_csv(merged_path / "features.tsv", sep="\t", dtype=str, keep_default_na=False)
    collapsed_df = pd.read_csv(merged_path / "collapsed.tsv", sep="\t", dtype=str, keep_default_na=False)
    p_feats = pd.read_csv(p_path / "features.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    s2f_df = pd.read_csv(p_path / "seq2feature.tsv", sep="\t", dtype=str, keep_default_na=False)

    unknown_collapsed = sorted(set(collapsed_df["feature_id"]) - set(p_feats.index))
    if unknown_collapsed:
        raise ValueError(
            f"{merged_path / 'collapsed.tsv'} lists feature(s) absent from {p_path / 'features.tsv'}: "
            f"{', '.join(unknown_collapsed[:3])}"
        )

    seq_lens = {sid: len(seq) for sid, seq in read_fasta(p_path / "panel.fa")}
    contig_bp_by_feat: dict[str, int] = {}
    target_bp_by_feat: dict[str, int] = {}
    for row in s2f_df.itertuples(index=False):
        if str(row.kind) != "target":
            continue
        fid = str(row.feature_or_decoy)
        slen = seq_lens.get(str(row.sequence), 0)
        target_bp_by_feat[fid] = target_bp_by_feat.get(fid, 0) + slen
        if str(row.source) == "contig":
            contig_bp_by_feat[fid] = contig_bp_by_feat.get(fid, 0) + slen

    def assembled_bp_of(fid: str) -> int:
        cbp = contig_bp_by_feat.get(fid, 0)
        return cbp if cbp > 0 else target_bp_by_feat.get(fid, 0)

    # 3. Identify potential split / dual organism representations
    tax_obj = taxa.Taxonomy(nodes_path) if nodes_path is not None else None
    collapsed_by_fid = collapsed_df.set_index("feature_id")
    bg_rows = m_feats[m_feats["source"] == "background"].copy()
    uncollapsed_panel_rows = m_feats[m_feats["source"] == "panel"].copy()

    split_rows: list[dict] = []
    for prow in uncollapsed_panel_rows.itertuples(index=False):
        pfid = str(prow.feature_id)
        p_id_cls = str(getattr(prow, "identity_class", ""))
        if p_id_cls == "unmatched":
            continue
        c_status = str(collapsed_by_fid.loc[pfid, "status"]) if pfid in collapsed_by_fid.index else "no_taxid"
        if c_status in ("collapsed", "dropped_lineage"):
            continue
        p_taxid = str(collapsed_by_fid.loc[pfid, "taxid"]) if pfid in collapsed_by_fid.index else ""
        p_label = str(prow.label)
        p_title = str(p_feats.loc[pfid, "best_hit_title"]) if (
            pfid in p_feats.index and "best_hit_title" in p_feats.columns
        ) else ""
        stems = [_normalize_organism_stem(p_label)]
        org_title = panel.organism_of(p_title)
        if org_title:
            stems.append(_normalize_organism_stem(org_title))
        stems = [s for s in dict.fromkeys(stems) if s]

        p_vec = counts_num.loc[pfid, sample_cols].to_numpy(dtype=float)
        p_tot = float(p_vec.sum())
        p_pres = int((p_vec > 0).sum())

        for brow in bg_rows.itertuples(index=False):
            bfid = str(brow.feature_id)
            b_label = str(brow.label)
            b_taxid = str(getattr(brow, "accession", ""))
            b_lineage = str(getattr(brow, "lineage", ""))
            mk = _match_panel_to_background(
                stems, p_taxid, _normalize_organism_stem(b_label), b_taxid, b_lineage, tax_obj
            )
            if mk is None:
                continue
            b_vec = counts_num.loc[bfid, sample_cols].to_numpy(dtype=float)
            b_tot = float(b_vec.sum())
            b_pres = int((b_vec > 0).sum())
            both_pres = int(((p_vec > 0) & (b_vec > 0)).sum())
            comb_tot = p_tot + b_tot
            if len(sample_cols) >= 2 and float(np.std(p_vec)) > 0.0 and float(np.std(b_vec)) > 0.0:
                pearson_r = round(float(np.corrcoef(p_vec, b_vec)[0, 1]), 6)
            else:
                pearson_r = np.nan

            split_rows.append({
                "panel_feature_id": pfid,
                "panel_label": p_label,
                "panel_identity_class": p_id_cls,
                "collapse_status": c_status,
                "panel_taxid": p_taxid,
                "background_feature_id": bfid,
                "background_label": b_label,
                "background_taxid": b_taxid,
                "match_kind": mk,
                "panel_total_reads": round(p_tot, 6),
                "background_total_reads": round(b_tot, 6),
                "combined_total_reads": round(comb_tot, 6),
                "panel_share_of_pair": round(p_tot / comb_tot, 6) if comb_tot > 0 else 0.0,
                "n_samples_panel_present": p_pres,
                "n_samples_background_present": b_pres,
                "n_samples_both_present": both_pres,
                "pearson_r": pearson_r,
            })

    split_cols = [
        "panel_feature_id", "panel_label", "panel_identity_class", "collapse_status", "panel_taxid",
        "background_feature_id", "background_label", "background_taxid", "match_kind",
        "panel_total_reads", "background_total_reads", "combined_total_reads", "panel_share_of_pair",
        "n_samples_panel_present", "n_samples_background_present", "n_samples_both_present", "pearson_r",
    ]
    split_df = pd.DataFrame(split_rows, columns=split_cols)

    # 4. Optional `--min-cover` sensitivity grid in a private temporary directory
    grid_rows: list[dict] = []
    cover_summary_by_fid: dict[str, dict] = {}
    if with_cover_grid:
        assert cfr_path is not None and nodes_path is not None and names_path is not None
        ptx_by_cov: dict[float, pd.DataFrame] = {}
        with tempfile.TemporaryDirectory(prefix="um_panel_split_audit_") as tmp_root:
            for idx, cov in enumerate(grid_vals):
                sub_out = Path(tmp_root) / f"ptx_cov_{idx:03d}"
                ptx_tsv = panel_taxonomy.build(
                    p_path,
                    cfr_path,
                    nodes_path,
                    names_path,
                    sub_out,
                    min_score=min_score,
                    min_hitlen=min_hitlen,
                    min_support=min_support,
                    min_classified=min_classified,
                    min_cover=cov,
                )
                ptx_by_cov[cov] = pd.read_csv(ptx_tsv, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")

        base_cov = grid_vals[0]
        base_ptx = ptx_by_cov[base_cov]
        for crow in collapsed_df.itertuples(index=False):
            fid = str(crow.feature_id)
            pf_row = p_feats.loc[fid]
            p_lbl = str(pf_row["label"])
            asm_bp = assembled_bp_of(fid)
            tot_len = int(float(pf_row["total_length"] or 0))
            mixed_id = _to_bool_strict(pf_row.get("mixed_identity", "false"))
            b_status = str(crow.status)
            b_taxid = str(crow.taxid)
            b_into = str(crow.into)

            ref_grid_status = str(base_ptx.loc[fid, "status"]) if fid in base_ptx.index else "unclassified"
            ref_grid_taxid = str(base_ptx.loc[fid, "taxid"]) if fid in base_ptx.index else ""
            anchor_taxid = b_taxid or ref_grid_taxid
            was_assigned = (b_status == "collapsed") or (ref_grid_status == "assigned" and bool(ref_grid_taxid))

            first_change_cov: float | None = None
            base_mean_cover: float = float("nan")
            if fid in base_ptx.index and str(base_ptx.loc[fid, "mean_hit_cover"]).strip() != "":
                base_mean_cover = float(base_ptx.loc[fid, "mean_hit_cover"])

            for cov in grid_vals:
                gdf = ptx_by_cov[cov]
                grow = gdf.loc[fid]
                g_taxid = str(grow["taxid"])
                g_name = str(grow["name"])
                g_rank = str(grow["rank"])
                g_status = str(grow["status"])
                g_sup = float(grow["support"]) if str(grow["support"]).strip() != "" else np.nan
                g_cfrac = float(grow["classified_fraction"]) if str(grow["classified_fraction"]).strip() != "" else np.nan
                g_mhc = float(grow["mean_hit_cover"]) if str(grow["mean_hit_cover"]).strip() != "" else np.nan

                dropped = bool(was_assigned and g_status in ("unclassified", "insufficient"))
                changed_tid = bool(was_assigned and g_status == "assigned" and anchor_taxid and g_taxid != anchor_taxid)
                changed = bool(dropped or changed_tid)
                chim_suspect = bool(changed and cov > base_cov)
                if changed and first_change_cov is None:
                    first_change_cov = cov

                grid_rows.append({
                    "feature_id": fid,
                    "panel_label": p_lbl,
                    "assembled_length_bp": asm_bp,
                    "total_length": tot_len,
                    "mixed_identity": mixed_id,
                    "baseline_collapse_status": b_status,
                    "baseline_taxid": b_taxid,
                    "baseline_into": b_into,
                    "min_cover": cov,
                    "grid_taxid": g_taxid,
                    "grid_name": g_name,
                    "grid_rank": g_rank,
                    "grid_status": g_status,
                    "support": g_sup,
                    "classified_fraction": g_cfrac,
                    "mean_hit_cover": g_mhc,
                    "dropped_from_collapsed": dropped,
                    "changed_taxid": changed_tid,
                    "assignment_changed": changed,
                    "chimera_suspect": chim_suspect,
                })

            cover_summary_by_fid[fid] = {
                "mean_hit_cover": base_mean_cover,
                "cover_sensitive": first_change_cov is not None,
                "first_drop_or_change_cover": first_change_cov if first_change_cov is not None else np.nan,
            }

    # 5. Build large_collapse_audit.tsv (`status == "collapsed"` with large length >= large_length_bp or mixed_identity)
    collapsed_sample_cols = [c for c in sample_cols if c in collapsed_df.columns]
    large_rows: list[dict] = []
    for crow in collapsed_df.itertuples(index=False):
        if str(crow.status) != "collapsed":
            continue
        fid = str(crow.feature_id)
        pf_row = p_feats.loc[fid]
        asm_bp = assembled_bp_of(fid)
        tot_len = int(float(pf_row["total_length"] or 0))
        mixed_id = _to_bool_strict(pf_row.get("mixed_identity", "false"))
        flag_len = (asm_bp >= large_length_bp) or (tot_len >= large_length_bp)
        flag_mix = mixed_id
        if not (flag_len or flag_mix):
            continue

        row_dict = crow._asdict()
        p_reads = sum(float(row_dict[s]) for s in collapsed_sample_cols) if collapsed_sample_cols else 0.0
        cov_info = cover_summary_by_fid.get(fid, {})
        flags = []
        if flag_len:
            flags.append("LARGE_LENGTH")
        if flag_mix:
            flags.append("MIXED_IDENTITY")
        if cov_info.get("cover_sensitive") is True:
            flags.append("COVER_SENSITIVE_CHIMERA_SUSPECT")

        w_id_str = str(pf_row.get("weighted_identity", "")).strip()
        large_rows.append({
            "feature_id": fid,
            "panel_label": str(pf_row["label"]),
            "identity_class": str(pf_row["identity_class"]),
            "n_contigs": int(float(pf_row.get("n_contigs", 0) or 0)),
            "assembled_length_bp": asm_bp,
            "total_length": tot_len,
            "weighted_identity": float(w_id_str) if w_id_str else np.nan,
            "mixed_identity": mixed_id,
            "collapsed_taxid": str(crow.taxid),
            "collapsed_rank_taxid": str(crow.rank_taxid),
            "collapsed_into": str(crow.into),
            "collapsed_target_label": str(getattr(crow, "label", "")),
            "panel_total_reads": round(p_reads, 6),
            "flag_large_length": flag_len,
            "flag_mixed_identity": flag_mix,
            "mean_hit_cover": cov_info.get("mean_hit_cover", np.nan),
            "cover_sensitive": cov_info.get("cover_sensitive", "not_assessed"),
            "first_drop_or_change_cover": cov_info.get("first_drop_or_change_cover", np.nan),
            "audit_flags": ";".join(flags),
        })

    large_cols = [
        "feature_id", "panel_label", "identity_class", "n_contigs", "assembled_length_bp", "total_length",
        "weighted_identity", "mixed_identity", "collapsed_taxid", "collapsed_rank_taxid", "collapsed_into",
        "collapsed_target_label", "panel_total_reads", "flag_large_length", "flag_mixed_identity",
        "mean_hit_cover", "cover_sensitive", "first_drop_or_change_cover", "audit_flags",
    ]
    large_df = pd.DataFrame(large_rows, columns=large_cols)

    # Re-verify inputs did not mutate underneath us
    if manifest.verify(merged_path, required=("counts.tsv", "features.tsv", "collapsed.tsv", "reconciliation.tsv"))["artifacts"] != rec_merged["artifacts"]:
        raise manifest.ManifestError(f"{merged_path} changed while panel-split-audit was reading it; run again")
    if panel.verify_panel(p_path)["panel_id"] != prov_panel["panel_id"]:
        raise manifest.ManifestError(f"{p_path} changed while panel-split-audit was reading it; run again")
    for tag, fp in ext_pairs:
        if manifest.sha256(fp) != ext_shas[tag]:
            raise manifest.ManifestError(f"{fp} changed while panel-split-audit was running; run again")

    tables_to_write: list[tuple[str, pd.DataFrame, list[str]]] = [
        (
            "panel_split_candidates.tsv",
            split_df,
            [
                "Issue #5 2d audit of potential dual/split organism representations between uncollapsed panel rows "
                "and background taxon rows in taxa-table --merge-panel.",
            ],
        ),
        (
            "large_collapse_audit.tsv",
            large_df,
            [
                f"Collapsed panel features flagged for large assembled length (>= {large_length_bp} bp) "
                "or mixed_identity == True.",
            ],
        ),
    ]
    if with_cover_grid:
        grid_cols = [
            "feature_id", "panel_label", "assembled_length_bp", "total_length", "mixed_identity",
            "baseline_collapse_status", "baseline_taxid", "baseline_into", "min_cover",
            "grid_taxid", "grid_name", "grid_rank", "grid_status", "support", "classified_fraction",
            "mean_hit_cover", "dropped_from_collapsed", "changed_taxid", "assignment_changed", "chimera_suspect",
        ]
        tables_to_write.append((
            "cover_sensitivity_grid.tsv",
            pd.DataFrame(grid_rows, columns=grid_cols),
            [
                f"panel-taxonomy --min-cover sensitivity grid ({','.join(map(str, grid_vals))}) "
                "evaluated in a private temporary folder to pinpoint chimeric contigs anchored by short local hits.",
            ],
        ))

    record = {
        "merged_taxa_dir": str(merged_path),
        "merged_manifest_sha256": manifest.sha256(merged_path / manifest.NAME),
        "panel_dir": str(p_path),
        "panel_id": prov_panel["panel_id"],
        "large_length_bp": large_length_bp,
        "reconciled_samples": len(recon_df),
        **(
            {"nodes_sha256": ext_shas["nodes"], "names_sha256": ext_shas["names"]}
            if "nodes" in ext_shas
            else {}
        ),
        **(
            {
                "cover_grid": grid_vals,
                "panel_classified": str(cfr_path),
                "panel_classified_sha256": ext_shas["panel_classified"],
            }
            if with_cover_grid
            else {}
        ),
    }
    return _write_sealed_tsvs(
        out_path,
        "panel-split-audit",
        tables_to_write,
        PANEL_SPLIT_ALLOWED,
        record,
        all_input_files,
    )


def _close_or_both_inf(a: float, b: float, tol: float = 1e-5) -> tuple[bool, float]:
    """Compare two floats allowing both +inf or both NaN; return `(ok, abs_or_rel_err)`."""
    if math.isnan(a) and math.isnan(b):
        return True, 0.0
    if math.isinf(a) and math.isinf(b) and (a > 0) == (b > 0):
        return True, 0.0
    if not (math.isfinite(a) and math.isfinite(b)):
        return False, math.inf
    diff = abs(a - b)
    scale = max(1.0, abs(b))
    return diff <= tol * scale, diff / scale


def run_mi_dof_audit(
    da_dir: str | Path,
    outdir: str | Path,
    *,
    low_fmi_threshold: float = 0.15,
    high_fmi_threshold: float = 0.50,
    small_df_threshold: float = 15.0,
    allow_disagreement: bool = False,
) -> tuple[Path, Path]:
    """Audit ANCOM-BC2 complete-data residual `dof` vs Barnard-Rubin `FMI` & `df` (Issue #5 3c)."""
    if not (0.0 <= low_fmi_threshold <= high_fmi_threshold <= 1.0):
        raise ValueError("require 0 <= --low-fmi-threshold <= --high-fmi-threshold <= 1")
    if small_df_threshold <= 0 or not math.isfinite(small_df_threshold):
        raise ValueError("--small-df-threshold must be finite and > 0")

    da_path = Path(da_dir).resolve()
    out_path = Path(outdir).resolve()

    rec_da = manifest.verify(
        da_path,
        required=("ancombc2_results.tsv", "mi_results.tsv"),
        what="da --imputations outputs",
    )
    imp_entries: list[tuple[int, str]] = []
    for rel_name in rec_da.get("artifacts", {}):
        m_match = _IMP_RESULT_RE.match(rel_name)
        if m_match:
            imp_entries.append((int(m_match.group(1)), rel_name))
    imp_entries.sort()
    m_imp = len(imp_entries)
    if m_imp < 2:
        raise ValueError(f"{da_path}: expected >= 2 sealed imputations/ancombc2_results_NNN.tsv tables, found {m_imp}")
    if [idx for idx, _ in imp_entries] != list(range(1, m_imp + 1)):
        raise ValueError(f"{da_path}: imputation result numbering is not contiguous 1..{m_imp}")

    all_input_files = _collect_dir_files(da_path)
    _refuse_dir_overlap(out_path, [da_path], all_input_files, "mi-dof-audit")

    mi_df = da.read_results(da_path / "mi_results.tsv")
    mi_df["feature_id"] = mi_df["feature_id"].astype(str)
    imp_frames = []
    for _, rel_name in imp_entries:
        fr = da.read_results(da_path / rel_name)
        fr["feature_id"] = fr["feature_id"].astype(str)
        imp_frames.append(fr)

    base = imp_frames[0]
    terms = [c[4:] for c in base.columns if c.startswith("lfc_") and c != "lfc_(Intercept)"]
    if not terms:
        raise ValueError(f"{da_path}: no non-intercept lfc_<term> columns in imputation fits")

    ids = list(mi_df["feature_id"])
    rs = [r.drop_duplicates("feature_id").set_index("feature_id").reindex(ids) for r in imp_frames]
    mi_idx = mi_df.set_index("feature_id")

    audit_rows: list[dict] = []
    summary_rows: list[dict] = []
    disagreements: list[str] = []

    for term in terms:
        req_mi_cols = {
            f"lfc_{term}", f"se_{term}", f"df_{term}", f"fmi_{term}",
            f"p_{term}", f"q_{term}", f"status_{term}", f"n_fits_{term}", f"n_untestable_{term}",
        }
        missing_mi = sorted(req_mi_cols - set(mi_df.columns))
        if missing_mi:
            raise ValueError(f"{da_path / 'mi_results.tsv'}: missing columns {', '.join(missing_mi)}")

        est_mat = np.column_stack([r[f"lfc_{term}"].to_numpy(dtype=float) for r in rs])
        se_mat = np.column_stack([r[f"se_{term}"].to_numpy(dtype=float) for r in rs])
        estimated = np.isfinite(est_mat) & np.isfinite(se_mat) & (se_mat > 0)
        has_p = f"p_{term}" in base.columns
        has_w = f"W_{term}" in base.columns
        pf_mat = np.column_stack([r[f"p_{term}"].to_numpy(dtype=float) for r in rs]) if has_p else np.full_like(est_mat, np.nan)
        wf_mat = np.column_stack([r[f"W_{term}"].to_numpy(dtype=float) for r in rs]) if has_w else np.full_like(est_mat, np.nan)

        untestable = np.zeros_like(estimated)
        fin = estimated.copy()
        if has_p:
            untestable = estimated & np.isfinite(pf_mat) & da._untestable(pf_mat, wf_mat, est_mat, se_mat)
            fin &= np.isfinite(pf_mat) & ~untestable

        explicit_dof_col = next(
            (c for c in (f"dof_{term}", f"df_{term}", "dof") if all(c in r.columns for r in rs)),
            None,
        )
        explicit_dof_mat = (
            np.column_stack([r[explicit_dof_col].to_numpy(dtype=float) for r in rs])
            if explicit_dof_col is not None
            else None
        )

        term_rows: list[dict] = []
        for i, fid in enumerate(ids):
            mi_row = mi_idx.loc[fid]
            label = str(mi_row["label"]) if "label" in mi_idx.columns and pd.notna(mi_row["label"]) else fid
            id_cls = (
                str(mi_row["identity_class"])
                if "identity_class" in mi_idx.columns and pd.notna(mi_row["identity_class"])
                else ""
            )

            n_fits_i = int(fin[i].sum())
            n_est_i = int(estimated[i].sum())
            n_unt_i = int(untestable[i].sum())
            if n_fits_i == m_imp:
                status_i = "pooled"
            elif n_est_i == 0:
                status_i = "not_estimated"
            elif n_unt_i > 0 and n_unt_i == n_est_i:
                status_i = "untestable"
            elif n_unt_i > 0:
                status_i = "partly_untestable"
            else:
                status_i = "incomplete"

            mi_status = str(mi_row[f"status_{term}"])
            mi_n_fits = int(mi_row[f"n_fits_{term}"])
            mi_n_unt = int(mi_row[f"n_untestable_{term}"])
            mi_lfc = float(mi_row[f"lfc_{term}"])
            mi_se = float(mi_row[f"se_{term}"])
            mi_df_val = float(mi_row[f"df_{term}"])
            mi_fmi = float(mi_row[f"fmi_{term}"])
            mi_p = float(mi_row[f"p_{term}"])
            mi_q = float(mi_row[f"q_{term}"])

            if status_i == "pooled":
                dofs_j: list[float] = []
                dof_source = "normal_fallback_inf"
                if explicit_dof_mat is not None:
                    dofs_j = [float(explicit_dof_mat[i, j]) for j in range(m_imp) if fin[i, j] and not math.isnan(explicit_dof_mat[i, j])]
                    if dofs_j:
                        dof_source = "explicit_column"
                if not dofs_j and has_p:
                    for j in range(m_imp):
                        if not fin[i, j]:
                            continue
                        w_j = float(wf_mat[i, j]) if math.isfinite(wf_mat[i, j]) else float(est_mat[i, j] / se_mat[i, j])
                        d_val = em.df_from_p(w_j, float(pf_mat[i, j]))
                        if not math.isnan(d_val):
                            dofs_j.append(float(d_val))
                    if dofs_j:
                        dof_source = "derived_from_W_and_p"

                if dofs_j:
                    nu_med = float(np.median(dofs_j))
                    nu_mean = math.inf if any(math.isinf(x) for x in dofs_j) else float(np.mean(dofs_j))
                    nu_min = float(min(dofs_j))
                    nu_max = float(max(dofs_j))
                else:
                    nu_med = nu_mean = nu_min = nu_max = math.inf

                e_vec = est_mat[i]
                s_vec = se_mat[i]
                qbar = float(np.mean(e_vec))
                u_var = float(np.mean(s_vec ** 2))
                b_var = float(np.var(e_vec, ddof=1)) if m_imp > 1 else 0.0
                if b_var <= 1e-12 * u_var:
                    b_var = 0.0
                b_scaled = (1.0 + 1.0 / m_imp) * b_var
                t_var = u_var + b_scaled
                se_pool = math.sqrt(t_var)
                r_inc = (b_scaled / u_var) if u_var > 0 else (math.inf if b_scaled > 0 else 0.0)
                lam = (b_scaled / t_var) if t_var > 0 else 0.0
                nu_m = ((m_imp - 1) / (lam ** 2)) if lam > 0 else math.inf

                if math.isinf(nu_med):
                    nu_cap = math.inf
                    nu_obs = math.inf
                    df_br = nu_m
                else:
                    nu_cap = nu_med * (nu_med + 1.0) / (nu_med + 3.0)
                    nu_obs = nu_cap * (1.0 - lam)
                    df_br = (
                        (1.0 / (1.0 / nu_m + 1.0 / nu_obs) if math.isfinite(nu_m) else nu_obs)
                        if nu_obs > 0
                        else 0.0
                    )
                z_stat = (qbar / se_pool) if t_var > 0 else (math.inf if qbar else float("nan"))
                p_pool = em.two_sided_p(z_stat, df_br) if (not math.isnan(z_stat) and df_br > 1e-8) else 1.0

                is_small_n = math.isfinite(nu_cap) and (nu_cap < small_df_threshold)
                if is_small_n and lam >= high_fmi_threshold:
                    cause = "both_small_n_and_high_fmi"
                elif (not is_small_n) and lam >= high_fmi_threshold:
                    cause = "high_assignment_uncertainty_fmi"
                elif is_small_n and lam < low_fmi_threshold:
                    cause = "small_complete_data_dof"
                elif is_small_n:
                    cause = "small_complete_data_dof" if nu_obs <= nu_m else "both_small_n_and_high_fmi"
                else:
                    cause = (
                        "high_assignment_uncertainty_fmi"
                        if (math.isfinite(df_br) and df_br < small_df_threshold)
                        else "well_powered"
                    )

                checks = [
                    _close_or_both_inf(qbar, mi_lfc),
                    _close_or_both_inf(se_pool, mi_se),
                    _close_or_both_inf(df_br, mi_df_val),
                    _close_or_both_inf(lam, mi_fmi),
                    _close_or_both_inf(p_pool, mi_p),
                ]
                meta_ok = (status_i == mi_status) and (n_fits_i == mi_n_fits) and (n_unt_i == mi_n_unt)
                agrees = bool(meta_ok and all(ok for ok, _ in checks))
                max_err = max((err for _, err in checks), default=0.0) if meta_ok else math.inf
            else:
                dof_source = "not_pooled"
                nu_med = nu_mean = nu_min = nu_max = np.nan
                qbar = se_pool = u_var = b_var = t_var = r_inc = lam = np.nan
                nu_m = nu_cap = nu_obs = df_br = np.nan
                p_pool = 1.0
                cause = f"not_pooled:{status_i}"
                meta_ok = (
                    status_i == mi_status
                    and n_fits_i == mi_n_fits
                    and n_unt_i == mi_n_unt
                    and math.isnan(mi_lfc)
                    and math.isnan(mi_df_val)
                )
                p_ok, p_err = _close_or_both_inf(p_pool, mi_p)
                agrees = bool(meta_ok and p_ok)
                max_err = p_err if meta_ok else math.inf

            if not agrees:
                disagreements.append(f"{fid} ({term}): recomputed status={status_i}, df={df_br}, fmi={lam}, p={p_pool} "
                                     f"vs mi_results status={mi_status}, df={mi_df_val}, fmi={mi_fmi}, p={mi_p}")

            row_dict = {
                "feature_id": fid,
                "label": label,
                "identity_class": id_cls,
                "term": term,
                "status": status_i,
                "m_imputations": m_imp,
                "n_fits": n_fits_i,
                "n_untestable": n_unt_i,
                "dof_source": dof_source,
                "nu_com_median": nu_med,
                "nu_com_mean": nu_mean,
                "nu_com_min": nu_min,
                "nu_com_max": nu_max,
                "lfc_pooled": qbar,
                "se_pooled": se_pool,
                "within_var_u": u_var,
                "between_var_b": b_var,
                "total_var_t": t_var,
                "rel_var_increase_r": r_inc,
                "fmi": lam,
                "nu_m_infinite_sample": nu_m,
                "nu_obs_ceiling_zero_fmi": nu_cap,
                "nu_obs_hat": nu_obs,
                "df_barnard_rubin": df_br,
                "p_pooled": p_pool,
                "q_pooled": mi_q,
                "mi_df_recorded": mi_df_val,
                "mi_fmi_recorded": mi_fmi,
                "mi_p_recorded": mi_p,
                "max_rel_diff_vs_mi": max_err,
                "agrees_with_mi_results": agrees,
                "small_df_cause": cause,
            }
            audit_rows.append(row_dict)
            term_rows.append(row_dict)

        tdf = pd.DataFrame(term_rows)
        pooled_sub = tdf[tdf["status"] == "pooled"]
        fin_nu = [float(x) for x in pooled_sub["nu_com_median"] if math.isfinite(float(x))] if not pooled_sub.empty else []
        fin_fmi = [float(x) for x in pooled_sub["fmi"] if math.isfinite(float(x))] if not pooled_sub.empty else []
        fin_df = [float(x) for x in pooled_sub["df_barnard_rubin"] if math.isfinite(float(x))] if not pooled_sub.empty else []

        summary_rows.append({
            "term": term,
            "m_imputations": m_imp,
            "n_features_total": len(tdf),
            "n_pooled": int((tdf["status"] == "pooled").sum()),
            "n_untestable": int((tdf["status"] == "untestable").sum()),
            "n_partly_untestable": int((tdf["status"] == "partly_untestable").sum()),
            "n_not_estimated": int((tdf["status"] == "not_estimated").sum()),
            "n_incomplete": int((tdf["status"] == "incomplete").sum()),
            "n_small_complete_data_dof": int((tdf["small_df_cause"] == "small_complete_data_dof").sum()),
            "n_high_assignment_uncertainty_fmi": int((tdf["small_df_cause"] == "high_assignment_uncertainty_fmi").sum()),
            "n_both_small_n_and_high_fmi": int((tdf["small_df_cause"] == "both_small_n_and_high_fmi").sum()),
            "n_well_powered": int((tdf["small_df_cause"] == "well_powered").sum()),
            "median_nu_com": float(np.median(fin_nu)) if fin_nu else np.nan,
            "median_fmi": float(np.median(fin_fmi)) if fin_fmi else np.nan,
            "max_fmi": float(max(fin_fmi)) if fin_fmi else np.nan,
            "median_df_barnard_rubin": float(np.median(fin_df)) if fin_df else np.nan,
            "min_df_barnard_rubin": float(min(fin_df)) if fin_df else np.nan,
            "all_agree_with_mi_results": bool(tdf["agrees_with_mi_results"].all()) if not tdf.empty else True,
        })

    if disagreements and not allow_disagreement:
        raise ValueError(
            f"{da_path / 'mi_results.tsv'} disagrees with recomputed Rubin/Barnard-Rubin pooling on "
            f"{len(disagreements)} feature-term(s): {disagreements[0]}"
        )

    if manifest.verify(da_path, required=("ancombc2_results.tsv", "mi_results.tsv"))["artifacts"] != rec_da["artifacts"]:
        raise manifest.ManifestError(f"{da_path} changed while mi-dof-audit was reading it; run again")

    audit_df = pd.DataFrame(audit_rows)
    summary_df = pd.DataFrame(summary_rows)
    written = _write_sealed_tsvs(
        out_path,
        "mi-dof-audit",
        [
            (
                "mi_dof_audit.tsv",
                audit_df,
                [
                    "Issue #5 3c Barnard-Rubin MI degrees-of-freedom audit decomposing complete-data ANCOM-BC2 "
                    "residual dof (nu_com) vs between-imputation assignment uncertainty (FMI).",
                    "Zero-FMI ceiling: nu_obs(0) = nu_com * (nu_com + 1) / (nu_com + 3) (mice barnard.rubin rule).",
                ],
            ),
            (
                "mi_dof_summary.tsv",
                summary_df,
                [
                    f"Per-term summary of MI pooling statuses and small-df causes across {m_imp} imputations.",
                ],
            ),
        ],
        MI_DOF_ALLOWED,
        {
            "da_dir": str(da_path),
            "da_manifest_sha256": manifest.sha256(da_path / manifest.NAME),
            "m_imputations": m_imp,
            "low_fmi_threshold": low_fmi_threshold,
            "high_fmi_threshold": high_fmi_threshold,
            "small_df_threshold": small_df_threshold,
        },
        all_input_files,
    )
    return written["mi_dof_audit.tsv"], written["mi_dof_summary.tsv"]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Audit unhit contig/ORF pools (#32 Step 1), panel vs background split/chimera rows (#5 2d), "
                    "and Barnard-Rubin MI complete-data dof vs FMI (#5 3c).",
    )
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_cen = sub.add_parser("unhit-census", help="Gatekeeper census of unhit contigs and 6-frame candidate ORFs (#32)")
    p_cen.add_argument("--run", action="append", required=True, metavar="LABEL=RUN_DIR",
                       help="sealed unclassified-meta run folder as LABEL=PATH (repeatable)")
    p_cen.add_argument("--min-orf-aa", type=int, default=60, help="minimum candidate ORF length in aa (default: 60)")
    p_cen.add_argument("--orf-mode", choices=("stop_to_stop", "atg_to_stop"), default="stop_to_stop",
                       help="6-frame ORF definition (default: stop_to_stop)")
    p_cen.add_argument("--min-unhit-read-pct", type=float, default=2.0,
                       help="unhit share of unclassified reads (%%) threshold for ML gate (default: 2.0)")
    p_cen.add_argument("--min-unhit-contigs", type=int, default=25,
                       help="unhit contig count threshold for ML gate (default: 25)")
    p_cen.add_argument("-o", "--outdir", required=True, help="output directory")

    p_spl = sub.add_parser("panel-split-audit", help="Audit panel vs background split rows and --min-cover sensitivity (#5 2d)")
    p_spl.add_argument("--merged-taxa", required=True, help="sealed taxa-table --merge-panel directory")
    p_spl.add_argument("--panel", required=True, help="sealed panel-build directory")
    p_spl.add_argument("--panel-classified", help="optional Centrifuger per-sequence output for panel_targets.fa")
    p_spl.add_argument("--nodes", help="optional taxonomy nodes.dmp (required with --panel-classified)")
    p_spl.add_argument("--names", help="optional taxonomy names.dmp (required with --panel-classified)")
    p_spl.add_argument("--cover-grid", default="0.0,0.25,0.50,0.75",
                       help="comma-separated --min-cover values (default: 0.0,0.25,0.50,0.75)")
    p_spl.add_argument("--large-length-bp", type=int, default=3000,
                       help="assembled length threshold (bp) for large_collapse_audit.tsv (default: 3000)")
    p_spl.add_argument("--min-score", type=int, default=0, help="panel-taxonomy --min-score (default: 0)")
    p_spl.add_argument("--min-hitlen", type=int, default=0, help="panel-taxonomy --min-hitlen (default: 0)")
    p_spl.add_argument("--min-support", type=float, default=0.8, help="panel-taxonomy --min-support (default: 0.8)")
    p_spl.add_argument("--min-classified", type=float, default=0.5,
                       help="panel-taxonomy --min-classified (default: 0.5)")
    p_spl.add_argument("-o", "--outdir", required=True, help="output directory")

    p_mi = sub.add_parser("mi-dof-audit", help="Audit ANCOM-BC2 complete-data dof vs Barnard-Rubin FMI & df (#5 3c)")
    p_mi.add_argument("--da-dir", required=True, help="sealed unclassified-meta da --imputations directory")
    p_mi.add_argument("--low-fmi-threshold", type=float, default=0.15,
                      help="upper FMI cutoff for pure small_complete_data_dof diagnosis (default: 0.15)")
    p_mi.add_argument("--high-fmi-threshold", type=float, default=0.50,
                      help="lower FMI cutoff for high_assignment_uncertainty_fmi diagnosis (default: 0.50)")
    p_mi.add_argument("--small-df-threshold", type=float, default=15.0,
                      help="small-sample observed-dof ceiling threshold (default: 15.0)")
    p_mi.add_argument("--allow-disagreement", action="store_true",
                      help="write audit tables instead of raising when mi_results.tsv disagrees with per-fit pooling")
    p_mi.add_argument("-o", "--outdir", required=True, help="output directory")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.subcommand == "unhit-census":
        runs = _parse_run_specs(args.run)
        c_tsv, d_tsv = run_unhit_census(
            runs,
            args.outdir,
            min_orf_aa=args.min_orf_aa,
            min_unhit_read_pct=args.min_unhit_read_pct,
            min_unhit_contigs=args.min_unhit_contigs,
            orf_mode=args.orf_mode,
        )
        print(f"unhit-census: {c_tsv}, {d_tsv}")
        return 0
    if args.subcommand == "panel-split-audit":
        written = run_panel_split_audit(
            args.merged_taxa,
            args.panel,
            args.outdir,
            panel_classified=args.panel_classified,
            nodes=args.nodes,
            names=args.names,
            cover_grid=args.cover_grid,
            large_length_bp=args.large_length_bp,
            min_score=args.min_score,
            min_hitlen=args.min_hitlen,
            min_support=args.min_support,
            min_classified=args.min_classified,
        )
        print("panel-split-audit: " + ", ".join(str(p) for p in written.values()))
        return 0
    if args.subcommand == "mi-dof-audit":
        a_tsv, s_tsv = run_mi_dof_audit(
            args.da_dir,
            args.outdir,
            low_fmi_threshold=args.low_fmi_threshold,
            high_fmi_threshold=args.high_fmi_threshold,
            small_df_threshold=args.small_df_threshold,
            allow_disagreement=args.allow_disagreement,
        )
        print(f"mi-dof-audit: {a_tsv}, {s_tsv}")
        return 0
    raise ValueError(f"unhandled subcommand: {args.subcommand}")


if __name__ == "__main__":
    raise SystemExit(main())
