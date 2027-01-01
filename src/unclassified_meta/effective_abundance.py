"""Effective observable length reparameterization (`unclassified-meta effective-abundance`).

Reparameterizes read/fragment counts c_{i,s} from a sealed `taxa-table`, `taxa-table/merged`, or `panel-quant`
folder by each feature's effective observable length

    L_tilde_i = max(L_i - l_frag + 1.0, 1.0)    for l_frag > 0
    L_tilde_i = max(L_i, 1.0)                   for l_frag == 0 (raw-length mode, no boundary subtraction)

into RPK (10^3 * c_{i,s} / L_tilde_i) and relative cellular/genomic abundance
pi_hat_{i,s} = (c_{i,s} / L_tilde_i) / sum_k (c_{k,s} / L_tilde_k), without ever modifying count inputs for
differential abundance (`counts.tsv`, `features.tsv`, or `imputations/`).
"""
from __future__ import annotations

import argparse
import functools
import io
import logging
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from . import manifest, taxa
from .io_utils import open_text, preflight, refuse_overlap, staged

log = logging.getLogger("unclassified_meta")

STEP = "effective-abundance"
TAXID_AGG_MODES = ("mean", "median", "max", "sum")
ALLOWED_OUTPUTS = frozenset({
    "effective_lengths.tsv",
    "rpk_matrix.tsv",
    "effective_abundance.tsv",
    "effective_abundance_uncertainty.tsv",
})
LENGTH_COLUMNS = (
    "feature_id",
    "label",
    "identity_class",
    "length_source",
    "reference_length_bp",
    "panel_assembled_bp",
    "raw_length_bp",
    "fragment_length_bp",
    "effective_length_bp",
)
UNCERTAINTY_COLUMNS = (
    "feature_id",
    "sample",
    "point_effective_abundance",
    "imp_mean",
    "imp_sd",
    "imp_q025",
    "imp_q975",
    "n_imputations",
)
_IMP_COUNTS_RE = re.compile(r"imputations/counts_\d{3,}\.tsv")


def add_arguments(ap: argparse.ArgumentParser) -> None:
    """Register CLI arguments for `effective-abundance`."""
    ap.add_argument("--table", required=True, metavar="DIR",
                    help="sealed taxa-table, taxa-table/merged, or panel-quant folder")
    ap.add_argument("--size-table", default=None, metavar="FILE",
                    help="2-column TSV of taxid/seqid/accession and genome/sequence length in bp")
    ap.add_argument("--seqid2taxid", default=None, metavar="FILE",
                    help="optional TSV mapping seqid to taxid (sums replicons within GCF_/GCA_ assemblies or optional "
                         "3rd assembly column, then aggregates across genomes per --taxid-agg)")
    ap.add_argument("--nodes", default=None, metavar="FILE",
                    help="optional NCBI taxonomy nodes.dmp for descendant length roll-up (e.g. Genus rank)")
    ap.add_argument("--taxid-agg", choices=TAXID_AGG_MODES, default="mean",
                    help="aggregation across duplicate taxid genome sizes or descendant taxa (default: mean)")
    ap.add_argument("--panel", default=None, metavar="DIR",
                    help="optional sealed panel-build or panel-quant folder for collapsed panel feature lengths")
    ap.add_argument("--fragment-length", type=float, default=250.0, metavar="FLOAT",
                    help="mean library fragment length in bp (default: 250.0; 0 disables boundary subtraction)")
    ap.add_argument("--allow-fallback-median", action="store_true",
                    help="impute unresolved feature lengths with the median raw length of resolved features")
    ap.add_argument("-o", "--outdir", default="effective_abundance", metavar="DIR",
                    help="output folder (default: effective_abundance)")


_sealed_bytes = functools.partial(manifest.sealed_bytes, rerun="rerun the producing step")


def _read_counts(data: bytes, what: str) -> pd.DataFrame:
    df = pd.read_csv(io.BytesIO(data), sep="\t", dtype=str, keep_default_na=False)
    if "feature_id" not in df.columns:
        raise ValueError(f"{what}: missing 'feature_id' column")
    if df["feature_id"].duplicated().any():
        dup = df["feature_id"][df["feature_id"].duplicated()].iloc[0]
        raise ValueError(f"{what}: duplicate feature_id {dup!r}")
    df = df.set_index("feature_id")
    if df.empty or df.shape[1] == 0:
        raise ValueError(f"{what}: count table must contain at least one feature and one sample")
    try:
        num = df.apply(pd.to_numeric).astype(float)
    except ValueError as e:
        raise ValueError(f"{what}: non-numeric count value ({e})") from None
    arr = num.to_numpy(dtype=float)
    if not np.isfinite(arr).all() or (arr < 0).any():
        raise ValueError(f"{what}: counts must be finite and non-negative")
    return num


def _parse_positive_float(raw: object) -> float | None:
    s = str(raw).strip() if raw is not None else ""
    if not s or s.lower() in ("nan", "na", "none"):
        return None
    val = float(s)
    if not math.isfinite(val) or val <= 0:
        return None
    return val


def _aggregate_lengths(values: list[float], mode: str) -> float:
    if len(values) == 1:
        return float(values[0])
    if mode == "mean":
        return float(np.mean(values))
    if mode == "median":
        return float(np.median(values))
    if mode == "max":
        return float(np.max(values))
    if mode == "sum":
        return float(np.sum(values))
    raise ValueError(f"unsupported --taxid-agg {mode!r}")


_ASSEMBLY_ACC_RE = re.compile(r"(GC[AF]_\d+(?:\.\d+)?)")


def _parse_seqid2taxid(path: Path) -> dict[str, tuple[str, str | None]]:
    """Return `{seqid: (taxid, assembly_id_or_None)}` from a 2- or 3-column `seqid2taxid` table."""
    mapping: dict[str, tuple[str, str | None]] = {}
    seen_row = False
    header_col0 = {"seqid", "seq_id", "sequence", "accession", "id"}
    header_col1 = {"taxid", "tax_id", "taxon_id"}
    with open_text(path) as fh:
        for lineno, line in enumerate(fh, 1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t") if "\t" in line else stripped.split()
            if len(parts) < 2:
                raise ValueError(f"{path}: line {lineno}: expected 2 columns (seqid, taxid)")
            seqid, taxid = parts[0].strip(), parts[1].strip()
            if not seen_row and (seqid.lower() in header_col0 or taxid.lower() in header_col1):
                seen_row = True
                continue
            seen_row = True
            if not seqid or not taxid:
                raise ValueError(f"{path}: line {lineno}: empty seqid or taxid")
            asm_col = parts[2].strip() if len(parts) >= 3 and parts[2].strip() else None
            if asm_col is None:
                m_asm = _ASSEMBLY_ACC_RE.search(seqid)
                asm_col = m_asm.group(1) if m_asm is not None else None
            if seqid in mapping and mapping[seqid][0] != taxid:
                raise ValueError(
                    f"{path}: line {lineno}: seqid {seqid!r} maps to both {mapping[seqid][0]!r} and {taxid!r}"
                )
            mapping[seqid] = (taxid, asm_col)
    if not mapping:
        raise ValueError(f"{path}: seqid2taxid mapping contains no rows")
    return mapping


_SIZE_HEADER_KEYS = frozenset({
    "taxid", "tax_id", "taxon_id", "seqid", "seq_id", "sequence",
    "accession", "id", "feature_id", "genome", "target",
})
_SIZE_HEADER_VALS = frozenset({
    "length", "length_bp", "size", "size_bp", "bp", "total_length", "genome_size", "len",
})


def _load_reference_sizes(
    size_path: Path | None,
    seqid2taxid_path: Path | None,
    nodes_path: Path | None,
    taxid_agg: str,
) -> tuple[dict[str, float], dict[str, float], dict[str, float]]:
    """Return `(direct_size_by_taxid, descendant_rollup_by_taxid, size_by_seqid)`."""
    if size_path is None:
        return {}, {}, {}
    raw_rows: list[tuple[str, float]] = []
    seen_row = False
    with open_text(size_path) as fh:
        for lineno, line in enumerate(fh, 1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                raise ValueError(f"{size_path}: line {lineno}: expected 2 tab-separated columns")
            key, val_s = parts[0].strip(), parts[1].strip()
            try:
                val = float(val_s)
            except ValueError:
                is_header = (key.lower() in _SIZE_HEADER_KEYS) or (val_s.lower() in _SIZE_HEADER_VALS)
                if not seen_row and is_header:
                    seen_row = True
                    continue
                raise ValueError(f"{size_path}: line {lineno}: invalid length {val_s!r}") from None
            seen_row = True
            if not key or not math.isfinite(val) or val <= 0:
                raise ValueError(f"{size_path}: line {lineno}: length must be positive and key non-empty")
            raw_rows.append((key, val))
    if not raw_rows:
        raise ValueError(f"{size_path}: size table contains no data rows")

    by_seq_key: dict[str, list[float]] = defaultdict(list)
    for key, val in raw_rows:
        by_seq_key[key].append(val)
    seq_sizes = {k: _aggregate_lengths(vals, taxid_agg) for k, vals in by_seq_key.items()}

    direct: dict[str, float] = {}
    if seqid2taxid_path is not None:
        s2t = _parse_seqid2taxid(seqid2taxid_path)
        by_tax_asm: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
        by_tax_plain: dict[str, list[float]] = defaultdict(list)
        matched = 0
        for seqid, val in raw_rows:
            entry = s2t.get(seqid)
            if entry is not None:
                tid, asm_id = entry
                if asm_id is not None:
                    by_tax_asm[tid][asm_id] += val
                else:
                    by_tax_plain[tid].append(val)
                matched += 1
        if matched == 0:
            raise ValueError(f"{size_path}: no sequence ID matched {seqid2taxid_path}")
        all_tids = sorted(set(by_tax_asm) | set(by_tax_plain))
        for tid in all_tids:
            genome_vals = [float(v) for _asm, v in sorted(by_tax_asm[tid].items())] + by_tax_plain[tid]
            direct[tid] = _aggregate_lengths(genome_vals, taxid_agg)
    else:
        direct = dict(seq_sizes)

    rollup: dict[str, float] = {}
    if nodes_path is not None:
        tax = taxa.Taxonomy(nodes_path)
        desc: dict[str, list[float]] = defaultdict(list)
        for tid in sorted(direct):
            val = direct[tid]
            for anc in tax.path(tid)[1:]:
                desc[anc].append(val)
        rollup = {anc: _aggregate_lengths(vals, taxid_agg) for anc, vals in desc.items() if anc not in direct}
    return direct, rollup, seq_sizes


def _fasta_lengths_from_bytes(data: bytes) -> dict[str, int]:
    """Return `{seq_id: length_bp}` from sealed FASTA bytes."""
    lengths: dict[str, int] = {}
    cur_id: str | None = None
    cur_len = 0
    for raw_line in data.decode("utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                lengths[cur_id] = cur_len
            cur_id = line[1:].split()[0]
            cur_len = 0
        elif cur_id is not None:
            cur_len += len(line)
    if cur_id is not None:
        lengths[cur_id] = cur_len
    return lengths


def _load_panel_features(panel_dir: Path) -> tuple[dict[str, dict], dict]:
    """Verify `--panel` via `provenance.json` and return `({feature_id: row_dict}, provenance_record)`.

    When `panel.fa` and `seq2feature.tsv` are present in the sealed panel (written by `panel-build`), a `"same"`
    feature with `reference_included=True` has `total_length = contig_bp + ref_seq_bp`; its non-double-counted
    biological length is `dedup_length = max(ref_seq_bp, contig_bp)`.
    """
    rec_panel = manifest.verify(panel_dir, name="provenance.json", required=("features.tsv",), what="panel tables")
    pf_df = pd.read_csv(
        io.BytesIO(_sealed_bytes(panel_dir, "features.tsv", rec_panel)),
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    missing_cols = {"feature_id", "identity_class", "total_length"} - set(pf_df.columns)
    if missing_cols:
        raise ValueError(
            f"{panel_dir / 'features.tsv'}: missing required columns: {', '.join(sorted(missing_cols))}"
        )
    if pf_df["feature_id"].duplicated().any():
        raise ValueError(f"{panel_dir / 'features.tsv'}: duplicate feature_id entries")

    contig_bp_by_fid: dict[str, float] = defaultdict(float)
    ref_bp_by_fid: dict[str, float] = defaultdict(float)
    arts = rec_panel.get("artifacts") or {}
    if "seq2feature.tsv" in arts and "panel.fa" in arts:
        seq_lens = _fasta_lengths_from_bytes(_sealed_bytes(panel_dir, "panel.fa", rec_panel))
        s2f_df = pd.read_csv(
            io.BytesIO(_sealed_bytes(panel_dir, "seq2feature.tsv", rec_panel)),
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        if {"sequence", "feature_or_decoy", "kind", "source"} <= set(s2f_df.columns):
            for sr in s2f_df.itertuples(index=False):
                if str(sr.kind).strip() != "target":
                    continue
                slen = float(seq_lens.get(str(sr.sequence).strip(), 0))
                if slen <= 0:
                    continue
                fid_k = str(sr.feature_or_decoy).strip()
                src_k = str(sr.source).strip()
                if src_k == "contig":
                    contig_bp_by_fid[fid_k] += slen
                elif src_k in ("reference", "extra"):
                    ref_bp_by_fid[fid_k] += slen

    out: dict[str, dict] = {}
    for r in pf_df.to_dict(orient="records"):
        fid = r["feature_id"]
        tlen = _parse_positive_float(r.get("total_length"))
        if tlen is None:
            raise ValueError(
                f"{panel_dir / 'features.tsv'}: feature {fid!r} has non-positive total_length "
                f"{r.get('total_length')!r}"
            )
        icls = str(r.get("identity_class", "")).strip()
        acc = str(r.get("accession", "")).strip()
        ref_inc = str(r.get("reference_included", "")).strip().lower() in ("true", "1", "yes")
        c_bp = contig_bp_by_fid.get(fid, 0.0)
        r_bp = ref_bp_by_fid.get(fid, 0.0)
        if icls == "same" and ref_inc:
            if r_bp > 0.0:
                dedup_len: float | None = float(r_bp)
            else:
                dedup_len = None
        else:
            dedup_len = tlen
        out[fid] = {
            "identity_class": icls,
            "accession": acc,
            "total_length": tlen,
            "dedup_length": dedup_len,
            "contig_bp": c_bp,
            "ref_bp": r_bp,
            "has_seq_breakdown": bool(c_bp > 0.0 and r_bp > 0.0),
            "reference_included": ref_inc,
        }
    return out, rec_panel


def _verify_panel_matches_table(
    table_dir: Path,
    rec_table: dict,
    table_seal_name: str,
    feats_df: pd.DataFrame,
    panel_dir: Path,
    rec_panel: dict,
    panel_feats: dict[str, dict],
) -> None:
    """Ensure `--panel` belongs to the exact panel generation that produced `--table`."""
    panel_sub = rec_panel.get("panel") if isinstance(rec_panel.get("panel"), dict) else {}
    given_is_quant = bool(panel_sub) and "panel_id" not in rec_panel
    given_panel_id = rec_panel.get("panel_id") or panel_sub.get("panel_id")
    given_panel_arts = (panel_sub.get("artifacts") if given_is_quant else rec_panel.get("artifacts")) or {}

    want_ids: list[tuple[str, str]] = []
    want_panel_arts: dict[str, str] = {}

    tbl_panel = rec_table.get("panel") if isinstance(rec_table.get("panel"), dict) else {}
    if rec_table.get("panel_id"):
        want_ids.append((str(table_dir), str(rec_table["panel_id"])))
    if tbl_panel.get("panel_id"):
        want_ids.append((str(table_dir), str(tbl_panel["panel_id"])))
    if isinstance(tbl_panel.get("artifacts"), dict):
        for k, v in tbl_panel["artifacts"].items():
            want_panel_arts[str(k)] = str(v)

    pq_dir_str = rec_table.get("panel_quant_dir")
    pq_prov_sha = rec_table.get("panel_provenance_sha256")
    if pq_dir_str:
        pq_dir = Path(pq_dir_str)
        pq_prov = pq_dir / "provenance.json"
        if pq_prov_sha:
            if not pq_prov.is_file() or manifest.sha256(pq_prov) != pq_prov_sha:
                raise ValueError(
                    f"{table_dir} records upstream panel-quant provenance {pq_prov} "
                    f"(sha256 {str(pq_prov_sha)[:12]}...), which is missing or changed"
                )
        if pq_prov.is_file():
            pq_rec = manifest.verify(pq_dir, name="provenance.json", what="panel-quant provenance")
            pq_panel = pq_rec.get("panel") if isinstance(pq_rec.get("panel"), dict) else {}
            if pq_rec.get("panel_id"):
                want_ids.append((str(pq_dir), str(pq_rec["panel_id"])))
            if pq_panel.get("panel_id"):
                want_ids.append((str(pq_dir), str(pq_panel["panel_id"])))
            if isinstance(pq_panel.get("artifacts"), dict):
                for k, v in pq_panel["artifacts"].items():
                    want_panel_arts.setdefault(str(k), str(v))
            if given_is_quant and panel_dir.resolve() != pq_dir.resolve():
                raise ValueError(
                    f"--panel {panel_dir} does not match panel_quant_dir {pq_dir} recorded by {table_dir}"
                )

    ptax_str = rec_table.get("panel_taxonomy")
    ptax_sha = rec_table.get("panel_taxonomy_sha256")
    if ptax_str:
        ptax_path = Path(ptax_str)
        if ptax_path.is_file() and manifest.is_generated(ptax_path.parent):
            ptax_rec = manifest.verify_file(ptax_path, what="panel taxonomy")
            if ptax_sha and manifest.sha256(ptax_path) != ptax_sha:
                raise ValueError(f"panel_taxonomy {ptax_path} recorded by {table_dir} changed since merge")
            if ptax_rec.get("panel_id"):
                want_ids.append((str(ptax_path), str(ptax_rec["panel_id"])))

    for src_desc, want_id in want_ids:
        if not given_panel_id or str(given_panel_id) != want_id:
            raise ValueError(
                f"--panel {panel_dir} (panel_id={given_panel_id!r}) does not match panel_id={want_id!r} "
                f"recorded in {src_desc}"
            )

    for art_key in ("features.tsv", "panel.fa", "seq2feature.tsv"):
        if art_key in want_panel_arts and art_key in given_panel_arts:
            if str(given_panel_arts[art_key]) != str(want_panel_arts[art_key]):
                raise ValueError(
                    f"--panel {panel_dir} artifact {art_key!r} sha256 does not match the panel generation "
                    f"that produced {table_dir}"
                )

    if rec_table.get("step") == "panel-quant" or table_seal_name == "provenance.json":
        if set(feats_df["feature_id"]) != set(panel_feats):
            raise ValueError(
                f"--panel {panel_dir / 'features.tsv'} feature_ids do not match panel-quant table {table_dir}"
            )

    for r in feats_df.to_dict(orient="records"):
        icls = str(r.get("identity_class", "")).strip()
        fid = r["feature_id"]
        if icls != "taxon" and fid in panel_feats:
            pf = panel_feats[fid]
            if icls and pf["identity_class"] != icls:
                raise ValueError(
                    f"--panel {panel_dir} disagrees with {table_dir} on identity_class of {fid!r} "
                    f"({pf['identity_class']!r} vs {icls!r})"
                )
            row_tlen = _parse_positive_float(r.get("total_length"))
            if row_tlen is not None and abs(row_tlen - float(pf["total_length"])) > 1e-6:
                raise ValueError(
                    f"--panel {panel_dir} disagrees with {table_dir} on total_length of {fid!r} "
                    f"({pf['total_length']} vs {row_tlen})"
                )


def _collect_collapsed_map(feats_df: pd.DataFrame, collapsed_df: pd.DataFrame | None) -> dict[str, list[str]]:
    """Map each merged taxon `feature_id` -> sorted list of panel `feature_id`s collapsed into it."""
    by_into: dict[str, set[str]] = defaultdict(set)
    if collapsed_df is not None:
        if not {"feature_id", "into", "status"} <= set(collapsed_df.columns):
            raise ValueError("collapsed.tsv must contain columns 'feature_id', 'into', and 'status'")
        for r in collapsed_df.to_dict(orient="records"):
            if str(r.get("status", "")).strip() == "collapsed":
                into = str(r.get("into", "")).strip()
                pfid = str(r.get("feature_id", "")).strip()
                if into and pfid:
                    by_into[into].add(pfid)
    if "collapsed_panel_features" in feats_df.columns:
        for fid, raw in zip(feats_df["feature_id"], feats_df["collapsed_panel_features"]):
            for pfid in str(raw or "").split(";"):
                pfid = pfid.strip()
                if pfid:
                    by_into[fid].add(pfid)
    return {into: sorted(pfids) for into, pfids in by_into.items()}


def _compute_effective_lengths(raw_lengths: np.ndarray, fragment_length: float) -> np.ndarray:
    if fragment_length == 0.0:
        return np.maximum(raw_lengths, 1.0)
    return np.maximum(raw_lengths - fragment_length + 1.0, 1.0)


def _resolve_imputation_rels(table_dir: Path, rec_table: dict) -> list[str]:
    """List sealed `imputations/counts_NNN.tsv` artifacts in `rec_table` and verify contiguity."""
    arts = rec_table.get("artifacts") or {}
    if "imputations" in rec_table:
        n_imp = int(rec_table.get("imputations") or 0)
        rels = [f"imputations/counts_{m + 1:03d}.tsv" for m in range(n_imp)]
        missing = [r for r in rels if r not in arts]
        if missing:
            raise manifest.ManifestError(
                f"{table_dir}: manifest records {n_imp} imputations, missing {', '.join(missing[:3])}"
            )
        return rels
    return sorted(rel for rel in arts if _IMP_COUNTS_RE.fullmatch(rel))


def _build_uncertainty_table(
    feature_ids: list[str],
    samples: list[str],
    point_abundance: np.ndarray,
    draw_matrices: list[np.ndarray],
    eff_lengths: np.ndarray,
) -> pd.DataFrame:
    """Propagate M imputation count draws through `eff_lengths` and summarize mean, SD, and 95% interval."""
    pi_draws = np.stack([_compute_rpk_and_abundance(d, eff_lengths)[1] for d in draw_matrices], axis=0)
    n_imp = pi_draws.shape[0]
    imp_mean = pi_draws.mean(axis=0)
    imp_sd = pi_draws.std(axis=0, ddof=1 if n_imp > 1 else 0)
    imp_q025, imp_q975 = np.quantile(pi_draws, [0.025, 0.975], axis=0)
    nf, ns = len(feature_ids), len(samples)
    return pd.DataFrame({
        "feature_id": np.repeat(feature_ids, ns),
        "sample": np.tile(samples, nf),
        "point_effective_abundance": point_abundance.ravel(),
        "imp_mean": imp_mean.ravel(),
        "imp_sd": imp_sd.ravel(),
        "imp_q025": imp_q025.ravel(),
        "imp_q975": imp_q975.ravel(),
        "n_imputations": np.full(nf * ns, n_imp, dtype=np.int64),
    })[list(UNCERTAINTY_COLUMNS)]


def _compute_rpk_and_abundance(counts: np.ndarray, eff_lengths: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    valid_len = np.isfinite(eff_lengths) & (eff_lengths > 0.0)
    rates = np.full_like(counts, np.nan, dtype=float)
    if valid_len.any():
        rates[valid_len, :] = counts[valid_len, :] / eff_lengths[valid_len, None]
    rpk = 1e3 * rates
    tainted_samples = (~valid_len[:, None] & (counts > 0.0)).any(axis=0)
    ok_samples = ~tainted_samples
    denom = np.where(tainted_samples, np.nan, np.nansum(rates, axis=0))
    abundance = np.full_like(rates, np.nan, dtype=float)
    if valid_len.any() and ok_samples.any():
        abundance[np.ix_(valid_len, ok_samples)] = 0.0
        pos_denom = ok_samples & (denom > 0.0)
        if pos_denom.any():
            abundance[np.ix_(valid_len, pos_denom)] = (
                rates[np.ix_(valid_len, pos_denom)] / denom[None, pos_denom]
            )
    return rpk, abundance


def run_effective_abundance(
    table_dir: str | Path,
    outdir: str | Path,
    size_table: str | Path | None = None,
    seqid2taxid: str | Path | None = None,
    nodes: str | Path | None = None,
    taxid_agg: str = "mean",
    panel: str | Path | None = None,
    fragment_length: float = 250.0,
    allow_fallback_median: bool = False,
) -> Path:
    """Compute effective observable lengths, RPK, and cellular/genomic relative abundance."""
    fragment_length = float(fragment_length)
    if not math.isfinite(fragment_length) or fragment_length < 0.0:
        raise ValueError(f"--fragment-length must be a finite number >= 0 (got {fragment_length!r})")
    if taxid_agg not in TAXID_AGG_MODES:
        raise ValueError(f"--taxid-agg must be one of {', '.join(TAXID_AGG_MODES)} (got {taxid_agg!r})")

    table_dir = Path(table_dir)
    if table_dir.is_file():
        raise ValueError(f"--table expects a sealed table folder, got file {table_dir} (pass {table_dir.parent})")
    if not table_dir.is_dir():
        raise FileNotFoundError(f"--table folder not found: {table_dir}")
    outdir = Path(outdir)
    counts_path = table_dir / "counts.tsv"
    rec_table = manifest.verify_file(counts_path, what="count tables")
    table_seal_name = "provenance.json" if (table_dir / "provenance.json").exists() else manifest.NAME
    if "features.tsv" not in (rec_table.get("artifacts") or {}):
        raise manifest.ManifestError(f"{table_dir / table_seal_name} does not cover features.tsv")

    size_path = Path(size_table) if size_table is not None else None
    seq2tax_path = Path(seqid2taxid) if seqid2taxid is not None else None
    nodes_path = Path(nodes) if nodes is not None else None
    panel_dir = Path(panel) if panel is not None else None
    if seq2tax_path is not None and size_path is None:
        raise ValueError("--seqid2taxid requires --size-table")
    if nodes_path is not None and size_path is None:
        raise ValueError("--nodes requires --size-table")
    for label, fp in (("size table", size_path), ("seqid2taxid", seq2tax_path), ("nodes.dmp", nodes_path)):
        if fp is not None and not fp.is_file():
            raise FileNotFoundError(f"{label} not found: {fp}")
    manifest.verify_consumed([size_path, seq2tax_path, nodes_path], what="effective-abundance inputs")

    panel_feats: dict[str, dict] = {}
    rec_panel: dict | None = None
    if panel_dir is not None:
        panel_feats, rec_panel = _load_panel_features(panel_dir)

    imp_rels = _resolve_imputation_rels(table_dir, rec_table)

    all_inputs: list[Path] = [
        table_dir,
        counts_path,
        table_dir / "features.tsv",
        table_dir / table_seal_name,
        *(table_dir / rel for rel in imp_rels),
    ]
    if "collapsed.tsv" in (rec_table.get("artifacts") or {}):
        all_inputs.append(table_dir / "collapsed.tsv")
    if panel_dir is not None and rec_panel is not None:
        all_inputs.append(panel_dir)
        all_inputs.append(panel_dir / "provenance.json")
        for rel in rec_panel.get("artifacts") or {}:
            all_inputs.append(panel_dir / rel)
    for fp in (size_path, seq2tax_path, nodes_path):
        if fp is not None:
            all_inputs.append(fp)

    planned_outputs = [outdir / n for n in (*sorted(ALLOWED_OUTPUTS), manifest.NAME, manifest.MARKER)]
    preflight(STEP, all_inputs, owned_dirs=[outdir])
    refuse_overlap(planned_outputs, all_inputs, STEP)

    counts_df = _read_counts(_sealed_bytes(table_dir, "counts.tsv", rec_table), str(counts_path))
    draw_matrices: list[np.ndarray] = []
    for rel in imp_rels:
        d_df = taxa.read_draw(io.BytesIO(_sealed_bytes(table_dir, rel, rec_table)))
        if list(d_df.index) != list(counts_df.index) or list(d_df.columns) != list(counts_df.columns):
            raise ValueError(f"{table_dir / rel}: rows or samples differ from counts.tsv")
        draw_matrices.append(d_df.to_numpy(dtype=float))
    feats_df = pd.read_csv(
        io.BytesIO(_sealed_bytes(table_dir, "features.tsv", rec_table)),
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    if "feature_id" not in feats_df.columns:
        raise ValueError(f"{table_dir / 'features.tsv'}: missing 'feature_id' column")
    if feats_df["feature_id"].duplicated().any():
        raise ValueError(f"{table_dir / 'features.tsv'}: duplicate feature_id entries")
    if set(feats_df["feature_id"]) != set(counts_df.index):
        raise ValueError(f"{table_dir}: features.tsv and counts.tsv do not describe the same feature_ids")
    feats_df = feats_df.set_index("feature_id").loc[counts_df.index].reset_index()
    if panel_dir is not None and rec_panel is not None:
        _verify_panel_matches_table(
            table_dir, rec_table, table_seal_name, feats_df, panel_dir, rec_panel, panel_feats
        )

    collapsed_df: pd.DataFrame | None = None
    if "collapsed.tsv" in (rec_table.get("artifacts") or {}):
        collapsed_df = pd.read_csv(
            io.BytesIO(_sealed_bytes(table_dir, "collapsed.tsv", rec_table)),
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
    collapsed_map = _collect_collapsed_map(feats_df, collapsed_df)

    direct_sizes, rollup_sizes, seq_sizes = _load_reference_sizes(size_path, seq2tax_path, nodes_path, taxid_agg)

    def _lookup_ref_length(key: str) -> float | None:
        if not key:
            return None
        if key in direct_sizes:
            return direct_sizes[key]
        if key in seq_sizes:
            return seq_sizes[key]
        return None

    rows: list[dict] = []
    unresolved_indices: list[int] = []
    for idx, r in enumerate(feats_df.to_dict(orient="records")):
        fid = r["feature_id"]
        label = r.get("label", "")
        icls = r.get("identity_class", "")
        acc = str(r.get("accession", "")).strip()
        ref_inc = str(r.get("reference_included", "")).strip().lower() in ("true", "1", "yes")
        tlen = _parse_positive_float(r.get("total_length"))
        pf_entry = panel_feats.get(fid) if icls != "taxon" else None
        if pf_entry is not None:
            ref_inc = ref_inc or bool(pf_entry["reference_included"])

        if icls != "taxon":
            if icls == "same" and ref_inc:
                pf_ref = float(pf_entry["ref_bp"]) if (pf_entry is not None and pf_entry["ref_bp"] > 0.0) else None
                known_ref = (
                    pf_ref
                    if pf_ref is not None
                    else (_lookup_ref_length(acc) if _lookup_ref_length(acc) is not None else _lookup_ref_length(fid))
                )
                if known_ref is not None:
                    asm_bp = (
                        float(pf_entry["contig_bp"])
                        if (pf_entry is not None and pf_ref is not None)
                        else max(float(tlen if tlen is not None else known_ref) - float(known_ref), 0.0)
                    )
                    rows.append({
                        "feature_id": fid,
                        "label": label,
                        "identity_class": icls,
                        "length_source": "panel_feature",
                        "reference_length_bp": float(known_ref),
                        "panel_assembled_bp": asm_bp,
                        "raw_length_bp": float(known_ref),
                    })
                else:
                    rows.append({
                        "feature_id": fid,
                        "label": label,
                        "identity_class": icls,
                        "length_source": "unassessed_undecomposable",
                        "reference_length_bp": float("nan"),
                        "panel_assembled_bp": float("nan"),
                        "raw_length_bp": float("nan"),
                    })
                continue

            if tlen is None and pf_entry is not None and pf_entry["dedup_length"] is not None:
                tlen = float(pf_entry["dedup_length"])
            if tlen is not None:
                rows.append({
                    "feature_id": fid,
                    "label": label,
                    "identity_class": icls,
                    "length_source": "panel_feature",
                    "reference_length_bp": 0.0,
                    "panel_assembled_bp": tlen,
                    "raw_length_bp": tlen,
                })
                continue

        tax_key = acc if acc else (fid.split("|")[1] if "|" in fid else fid)
        ref_bp = (
            direct_sizes.get(tax_key)
            if tax_key in direct_sizes
            else (direct_sizes.get(fid) if fid in direct_sizes else rollup_sizes.get(tax_key))
        )

        panel_bp = 0.0
        undecomposable = False
        cfids = collapsed_map.get(fid, [])
        if cfids and panel_dir is None and ref_bp is not None:
            only_same_or_ref = all(
                ("|" in cf and cf.rsplit("|", 1)[-1] in ("same", "reference")) for cf in cfids
            )
            if not only_same_or_ref:
                undecomposable = True
        elif cfids and panel_dir is not None:
            missing_pf = [cf for cf in cfids if cf not in panel_feats]
            if missing_pf:
                raise ValueError(
                    f"--panel {panel_dir / 'features.tsv'} is missing collapsed panel feature(s) for {fid}: "
                    f"{', '.join(missing_pf[:5])}"
                )
            novel_bp = sum(
                panel_feats[cf]["total_length"]
                for cf in cfids
                if panel_feats[cf]["identity_class"] not in ("same", "reference")
            )
            if ref_bp is not None:
                # Reference length is already in ref_bp; exclude `same` and `reference` to avoid double-counting.
                panel_bp = float(novel_bp)
            else:
                panel_ref_bp = max(
                    (panel_feats[cf]["total_length"] for cf in cfids if panel_feats[cf]["identity_class"] == "reference"),
                    default=0.0,
                )
                same_ref_vals: list[float] = []
                same_contig_only = 0.0
                for cf in cfids:
                    pf_c = panel_feats[cf]
                    if pf_c["identity_class"] != "same":
                        continue
                    if pf_c["reference_included"]:
                        dlen = pf_c["dedup_length"]
                        if dlen is None:
                            dlen = _lookup_ref_length(pf_c["accession"]) or _lookup_ref_length(cf)
                        if dlen is None:
                            undecomposable = True
                            break
                        same_ref_vals.append(float(dlen))
                    else:
                        same_contig_only += float(pf_c["total_length"])
                if not undecomposable:
                    same_ref_bp = _aggregate_lengths(same_ref_vals, taxid_agg) if same_ref_vals else 0.0
                    same_bp = max(same_ref_bp, same_contig_only)
                    panel_bp = float(max(novel_bp, panel_ref_bp, same_bp))

        if undecomposable:
            rows.append({
                "feature_id": fid,
                "label": label,
                "identity_class": icls,
                "length_source": "unassessed_undecomposable",
                "reference_length_bp": float("nan"),
                "panel_assembled_bp": float("nan"),
                "raw_length_bp": float("nan"),
            })
        elif ref_bp is not None:
            raw_bp = max(ref_bp, panel_bp)
            src = "collapsed_ref_and_panel" if panel_bp > 0.0 else "reference_size_table"
            rows.append({
                "feature_id": fid,
                "label": label,
                "identity_class": icls,
                "length_source": src,
                "reference_length_bp": ref_bp,
                "panel_assembled_bp": panel_bp,
                "raw_length_bp": raw_bp,
            })
        elif panel_bp > 0.0:
            rows.append({
                "feature_id": fid,
                "label": label,
                "identity_class": icls,
                "length_source": "collapsed_panel_only",
                "reference_length_bp": 0.0,
                "panel_assembled_bp": panel_bp,
                "raw_length_bp": panel_bp,
            })
        else:
            unresolved_indices.append(idx)
            rows.append({
                "feature_id": fid,
                "label": label,
                "identity_class": icls,
                "length_source": "fallback_median",
                "reference_length_bp": 0.0,
                "panel_assembled_bp": 0.0,
                "raw_length_bp": float("nan"),
            })

    if unresolved_indices:
        unresolved_fids = [rows[i]["feature_id"] for i in unresolved_indices]
        if not allow_fallback_median:
            raise ValueError(
                f"unresolved length for {len(unresolved_fids)} feature(s): {', '.join(unresolved_fids[:5])}; "
                "pass --size-table (with --nodes for higher ranks), --panel for collapsed features, "
                "or --allow-fallback-median"
            )
        unresolved_set = set(unresolved_indices)
        resolved_raw = [
            rows[i]["raw_length_bp"]
            for i in range(len(rows))
            if i not in unresolved_set and math.isfinite(rows[i]["raw_length_bp"])
        ]
        if not resolved_raw:
            raise ValueError(
                "cannot compute --allow-fallback-median: zero features have a resolved reference or panel length"
            )
        med_bp = float(np.median(resolved_raw))
        for i in unresolved_indices:
            rows[i]["raw_length_bp"] = med_bp

    len_df = pd.DataFrame(rows)
    raw_arr = len_df["raw_length_bp"].to_numpy(dtype=float)
    eff_arr = _compute_effective_lengths(raw_arr, fragment_length)
    len_df["fragment_length_bp"] = fragment_length
    len_df["effective_length_bp"] = eff_arr
    len_df = len_df[list(LENGTH_COLUMNS)]

    rpk_arr, ab_arr = _compute_rpk_and_abundance(counts_df.to_numpy(dtype=float), eff_arr)
    rpk_df = pd.DataFrame(rpk_arr, index=counts_df.index, columns=counts_df.columns)
    rpk_df.index.name = "feature_id"
    ab_df = pd.DataFrame(ab_arr, index=counts_df.index, columns=counts_df.columns)
    ab_df.index.name = "feature_id"

    unc_df: pd.DataFrame | None = None
    if draw_matrices:
        unc_df = _build_uncertainty_table(
            list(counts_df.index),
            list(counts_df.columns),
            ab_arr,
            draw_matrices,
            eff_arr,
        )

    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, STEP)
    with staged(outdir / "effective_lengths.tsv") as tmp:
        len_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(outdir / "rpk_matrix.tsv") as tmp:
        rpk_df.to_csv(tmp, sep="\t", na_rep="NA")
    with staged(outdir / "effective_abundance.tsv") as tmp:
        ab_df.to_csv(tmp, sep="\t", na_rep="NA")

    written = ["effective_lengths.tsv", "rpk_matrix.tsv", "effective_abundance.tsv"]
    if unc_df is not None:
        with staged(outdir / "effective_abundance_uncertainty.tsv") as tmp:
            unc_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
        written.append("effective_abundance_uncertainty.tsv")

    inputs_sha256: dict[str, str] = {
        "counts.tsv": rec_table["artifacts"]["counts.tsv"],
        "features.tsv": rec_table["artifacts"]["features.tsv"],
        f"table/{table_seal_name}": manifest.sha256(table_dir / table_seal_name),
    }
    if "collapsed.tsv" in (rec_table.get("artifacts") or {}):
        inputs_sha256["collapsed.tsv"] = rec_table["artifacts"]["collapsed.tsv"]
    for rel in imp_rels:
        inputs_sha256[rel] = rec_table["artifacts"][rel]
    if panel_dir is not None and rec_panel is not None:
        inputs_sha256["panel/provenance.json"] = manifest.sha256(panel_dir / "provenance.json")
        inputs_sha256["panel/features.tsv"] = rec_panel["artifacts"]["features.tsv"]
    if size_path is not None:
        inputs_sha256["size_table"] = manifest.sha256(size_path)
    if seq2tax_path is not None:
        inputs_sha256["seqid2taxid"] = manifest.sha256(seq2tax_path)
    if nodes_path is not None:
        inputs_sha256["nodes"] = manifest.sha256(nodes_path)

    manifest.remove_stale(outdir, previous, written, allowed_names=ALLOWED_OUTPUTS)
    manifest.seal(outdir, written, {
        "step": STEP,
        "table_dir": str(table_dir.resolve()),
        "table_step": rec_table.get("step"),
        "fragment_length_bp": fragment_length,
        "taxid_agg": taxid_agg,
        "allow_fallback_median": bool(allow_fallback_median),
        "n_features": len(counts_df.index),
        "n_samples": len(counts_df.columns),
        "imputations": len(draw_matrices),
        "length_source_counts": dict(Counter(len_df["length_source"])),
        "inputs_sha256": inputs_sha256,
    })
    return outdir / "effective_abundance.tsv"


def main(args: argparse.Namespace) -> int:
    """CLI entry helper forwarding parsed `args` to `run_effective_abundance`."""
    run_effective_abundance(
        args.table,
        args.outdir,
        size_table=args.size_table,
        seqid2taxid=args.seqid2taxid,
        nodes=args.nodes,
        taxid_agg=args.taxid_agg,
        panel=args.panel,
        fragment_length=args.fragment_length,
        allow_fallback_median=args.allow_fallback_median,
    )
    return 0
