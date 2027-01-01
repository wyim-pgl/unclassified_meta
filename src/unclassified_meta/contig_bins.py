"""Unsupervised multi-evidence contig binning (`contig-bin`) and sealed bin loader (`panel-build --contig-bins`).

Bins unanchored contigs using three strictly unsupervised, label-blind lines of evidence:
1. Sequence composition: 136-dimensional canonical reverse-complement-collapsed tetranucleotide frequency (TNF)
   cosine similarity + GC fraction compatibility.
2. Multi-sample coverage proportionality: `log1p(RPK)` Pearson correlation and cosine similarity across samples,
   guarded against small-N false positives (`N >= min_samples_coabundance` and sufficient read support).
3. Optional paired-end mate-pair bridges (`--bam` SAM/BAM): high-MAPQ read pairs bridging distinct contig ends.

Strict anti-circularity invariant: sample metadata and group/condition labels are never accepted or inspected.
"""
from __future__ import annotations

import argparse
import heapq
import io
import logging
import math
import os
import re
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from collections.abc import Sequence
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__, manifest
from .io_utils import make_staging_dir, normalise_read_id, open_text, read_fasta, refuse_overlap, remove_staging_dir
from .panel import organism_of, slug
from .runner import StepError, require

log = logging.getLogger("unclassified_meta")

OUTPUT_TABLES = ("contig_bins.tsv", "bin_summary.tsv", "split_diagnosis.tsv")
CONTIG_BINS_COLUMNS = [
    "contig",
    "bin_id",
    "category",
    "length",
    "gc",
    "total_reads",
    "n_contigs_in_bin",
    "bin_total_length",
    "mean_tnf_sim",
    "mean_cov_corr",
    "mate_links",
]
BIN_SUMMARY_COLUMNS = [
    "bin_id",
    "n_contigs",
    "total_length",
    "gc_mean",
    "gc_span",
    "min_pair_tnf_sim",
    "min_pair_cov_corr",
    "total_mate_links",
    "members",
]
SPLIT_DIAGNOSIS_COLUMNS = [
    "split_group",
    "contig_a",
    "contig_b",
    "category_a",
    "category_b",
    "default_bin_a",
    "default_bin_b",
    "best_hit_a",
    "best_hit_b",
    "method_a",
    "method_b",
    "gc_diff",
    "tnf_sim",
    "cov_corr",
    "cov_cosine",
    "mate_links",
    "split_kind",
]

_BASE_LUT = np.full(256, -1, dtype=np.int16)
for _idx, _ch in enumerate("ACGT"):
    _BASE_LUT[ord(_ch)] = _idx
    _BASE_LUT[ord(_ch.lower())] = _idx


def _build_canonical_4mer_lut() -> np.ndarray:
    comp = {0: 3, 1: 2, 2: 1, 3: 0}
    mapping: dict[int, int] = {}
    lut = np.zeros(256, dtype=np.int16)
    for code in range(256):
        b0, b1, b2, b3 = (code >> 6) & 3, (code >> 4) & 3, (code >> 2) & 3, code & 3
        rc = (comp[b3] << 6) | (comp[b2] << 4) | (comp[b1] << 2) | comp[b0]
        canon = code if code <= rc else rc
        if canon not in mapping:
            mapping[canon] = len(mapping)
        lut[code] = mapping[canon]
    return lut


_CANONICAL_4MER_LUT = _build_canonical_4mer_lut()  # 256 -> 0..135


def _composition_features(seq: str, pseudocount: float = 1.0) -> tuple[float, np.ndarray]:
    """Return `(gc_fraction, l2_normed_136dim_tnf)` ignoring non-ACGT bases."""
    arr = _BASE_LUT[np.frombuffer(seq.encode("ascii", errors="ignore"), dtype=np.uint8)]
    valid_bases = arr[arr >= 0]
    if valid_bases.size == 0:
        vec = np.full(136, pseudocount, dtype=np.float64)
        return float("nan"), vec / math.sqrt(float(np.dot(vec, vec)))
    gc = float(np.count_nonzero((valid_bases == 1) | (valid_bases == 2))) / float(valid_bases.size)
    if arr.size >= 4:
        b0, b1, b2, b3 = arr[:-3], arr[1:-2], arr[2:-1], arr[3:]
        ok = (b0 >= 0) & (b1 >= 0) & (b2 >= 0) & (b3 >= 0)
        codes = (b0[ok] << 6) | (b1[ok] << 4) | (b2[ok] << 2) | b3[ok]
        counts = np.bincount(_CANONICAL_4MER_LUT[codes], minlength=136).astype(np.float64)
    else:
        counts = np.zeros(136, dtype=np.float64)
    vec = counts + pseudocount
    return gc, vec / math.sqrt(float(np.dot(vec, vec)))


def _clean_hit(val: object) -> str:
    if not isinstance(val, str):
        return ""
    s = val.strip()
    return "" if s in ("", "nan", "-", "unmatched") else s


class _PairMetrics:
    """Compact O(N) feature representation providing on-demand pairwise TNF/coverage metrics and GC-windowed tiling."""

    __slots__ = ("gcs", "tnf_vecs", "total_reads", "nonzero_samples", "unit_x", "z", "valid_corr", "n_samples", "_cache")

    def __init__(self, gcs: np.ndarray, tnf_vecs: np.ndarray, counts_mat: np.ndarray, lengths: np.ndarray) -> None:
        self.gcs = gcs
        self.tnf_vecs = tnf_vecs
        self.total_reads = counts_mat.sum(axis=1)
        self.nonzero_samples = np.count_nonzero(counts_mat > 0, axis=1)
        kb = np.maximum(lengths.astype(np.float64), 1.0) / 1000.0
        x = np.log1p(counts_mat / kb[:, None])
        _n_contigs, n_samples = x.shape
        self.n_samples = n_samples

        norms = np.linalg.norm(x, axis=1)
        safe_norms = np.where(norms > 0, norms, 1.0)
        self.unit_x = np.ascontiguousarray(np.where((norms > 0)[:, None], x / safe_norms[:, None], 0.0))

        if n_samples < 2:
            self.valid_corr = np.zeros(len(gcs), dtype=bool)
            self.z = np.zeros((len(gcs), 1), dtype=np.float64)
        else:
            centered = x - x.mean(axis=1, keepdims=True)
            cnorms = np.linalg.norm(centered, axis=1)
            valid = cnorms > 1e-12
            safe_cnorms = np.where(valid, cnorms, 1.0)
            self.valid_corr = valid
            self.z = np.ascontiguousarray(np.where(valid[:, None], centered / safe_cnorms[:, None], 0.0))
        self._cache: dict[tuple[int, int], tuple[float, float, float]] = {}

    def pair_values(self, a: int, b: int) -> tuple[float, float, float]:
        """Return `(tnf_sim, cov_corr, cov_cos)` for pair `(a, b)`, caching evaluated pairs."""
        pk = (a, b) if a < b else (b, a)
        hit = self._cache.get(pk)
        if hit is not None:
            return hit
        t_raw = float(np.dot(self.tnf_vecs[a], self.tnf_vecs[b]))
        tsim = -1.0 if t_raw < -1.0 else (1.0 if t_raw > 1.0 else t_raw)
        c_raw = float(np.dot(self.unit_x[a], self.unit_x[b]))
        ccos = -1.0 if c_raw < -1.0 else (1.0 if c_raw > 1.0 else c_raw)
        if not (self.valid_corr[a] and self.valid_corr[b]):
            ccorr = float("nan")
        else:
            r_raw = float(np.dot(self.z[a], self.z[b]))
            ccorr = -1.0 if r_raw < -1.0 else (1.0 if r_raw > 1.0 else r_raw)
        res = (tsim, ccorr, ccos)
        if len(self._cache) < 250_000:
            self._cache[pk] = res
        return res

    def tnf_sim(self, a: int, b: int) -> float:
        return self.pair_values(a, b)[0]

    def cov_corr(self, a: int, b: int) -> float:
        return self.pair_values(a, b)[1]

    def cov_cos(self, a: int, b: int) -> float:
        return self.pair_values(a, b)[2]


def _candidate_evidence_pairs(
    subset_idx: list[int],
    metrics: _PairMetrics,
    mate_counts: dict[tuple[int, int], int],
    *,
    coab_active: bool,
    max_gc_diff: float,
    min_tnf_sim: float,
    min_cov_corr: float,
    min_cov_cosine: float,
    min_total_reads: float,
    min_mate_links: int,
    require_one_in: set[int] | None = None,
    block_size: int = 512,
    tile_size: int = 2048,
) -> list[tuple[int, int]]:
    """Generate an exact superset of pairs `(a, b)` (`a < b`) in `subset_idx` that can pass `_pair_edge_evidence`
    using GC-sorted sliding-window BLAS tiles (`<= 512 x 2048` = 8 MB peak tile) plus sparse `mate_counts`."""
    if len(subset_idx) < 2:
        return []
    if require_one_in is not None and not require_one_in:
        return []
    gcs = metrics.gcs
    subset_set = set(subset_idx)
    cand_set: set[tuple[int, int]] = set()
    gc_tol = max_gc_diff + 1e-12
    eps = 1e-11

    for (u, v), mlinks in mate_counts.items():
        if mlinks < min_mate_links:
            continue
        if u not in subset_set or v not in subset_set:
            continue
        if require_one_in is not None and (u not in require_one_in and v not in require_one_in):
            continue
        a, b = (u, v) if u < v else (v, u)
        if not (np.isnan(gcs[a]) or np.isnan(gcs[b])) and abs(float(gcs[a] - gcs[b])) <= gc_tol:
            cand_set.add((a, b))

    if coab_active:
        sub_arr = np.asarray(subset_idx, dtype=np.int64)
        ok_mask = (
            ~np.isnan(gcs[sub_arr])
            & (metrics.total_reads[sub_arr] >= min_total_reads)
            & (metrics.nonzero_samples[sub_arr] >= 2)
            & metrics.valid_corr[sub_arr]
        )
        coab_arr = sub_arr[ok_mask]
        if coab_arr.size >= 2:
            # Sort deterministically by `(gc, contig_idx)`
            order = coab_arr[np.lexsort((coab_arr, gcs[coab_arr]))]
            anc_ord: np.ndarray | None = None
            if require_one_in is not None:
                anc_ord = np.fromiter((int(x) in require_one_in for x in order), dtype=bool, count=order.size)
                if not anc_ord.any():
                    return sorted(cand_set)
            gc_ord = gcs[order]
            z_ord = np.ascontiguousarray(metrics.z[order])
            ux_ord = np.ascontiguousarray(metrics.unit_x[order])
            tnf_ord = np.ascontiguousarray(metrics.tnf_vecs[order])
            m = order.size
            corr_first = metrics.n_samples <= 136

            for b0 in range(0, m, block_size):
                b1 = min(b0 + block_size, m)
                hi = int(np.searchsorted(gc_ord, gc_ord[b1 - 1] + gc_tol, side="right"))
                if hi <= b0 + 1:
                    continue
                anc_blk = anc_ord[b0:b1] if anc_ord is not None else None
                anc_blk_any = bool(anc_blk.any()) if anc_blk is not None else True
                gc_blk = gc_ord[b0:b1, None]
                for t0 in range(b0, hi, tile_size):
                    t1 = min(t0 + tile_size, hi)
                    if anc_ord is not None and not anc_blk_any and not bool(anc_ord[t0:t1].any()):
                        continue
                    all_gc_ok = anc_ord is None and t0 >= b1 and (gc_ord[t1 - 1] - gc_ord[b0] <= gc_tol)
                    if all_gc_ok:
                        if corr_first:
                            corr_tile = z_ord[b0:b1] @ z_ord[t0:t1].T
                            rr, cc = np.nonzero(corr_tile >= (min_cov_corr - eps))
                            if rr.size == 0:
                                continue
                            gr = b0 + rr
                            gc_col = t0 + cc
                            cos_vals = np.einsum("ij,ij->i", ux_ord[gr], ux_ord[gc_col])
                            keep = cos_vals >= (min_cov_cosine - eps)
                            if not keep.any():
                                continue
                            gr, gc_col = gr[keep], gc_col[keep]
                            tnf_vals = np.einsum("ij,ij->i", tnf_ord[gr], tnf_ord[gc_col])
                            keep2 = tnf_vals >= (min_tnf_sim - eps)
                            if not keep2.any():
                                continue
                            gr, gc_col = gr[keep2], gc_col[keep2]
                        else:
                            tnf_tile = tnf_ord[b0:b1] @ tnf_ord[t0:t1].T
                            rr, cc = np.nonzero(tnf_tile >= (min_tnf_sim - eps))
                            if rr.size == 0:
                                continue
                            gr = b0 + rr
                            gc_col = t0 + cc
                            corr_vals = np.einsum("ij,ij->i", z_ord[gr], z_ord[gc_col])
                            keep = corr_vals >= (min_cov_corr - eps)
                            if not keep.any():
                                continue
                            gr, gc_col = gr[keep], gc_col[keep]
                            cos_vals = np.einsum("ij,ij->i", ux_ord[gr], ux_ord[gc_col])
                            keep2 = cos_vals >= (min_cov_cosine - eps)
                            if not keep2.any():
                                continue
                            gr, gc_col = gr[keep2], gc_col[keep2]
                        for u_i, v_i in zip(order[gr].tolist(), order[gc_col].tolist()):
                            cand_set.add((u_i, v_i) if u_i < v_i else (v_i, u_i))
                        continue
                    mask = np.abs(gc_blk - gc_ord[None, t0:t1]) <= gc_tol
                    if anc_ord is not None and anc_blk is not None:
                        mask &= anc_blk[:, None] | anc_ord[None, t0:t1]
                    if t0 < b1:
                        r_pos = np.arange(b0, b1)[:, None]
                        c_pos = np.arange(t0, t1)[None, :]
                        mask &= r_pos < c_pos
                    if not mask.any():
                        continue
                    if corr_first:
                        corr_tile = z_ord[b0:b1] @ z_ord[t0:t1].T
                        mask &= corr_tile >= (min_cov_corr - eps)
                        if not mask.any():
                            continue
                        rr, cc = np.nonzero(mask)
                        gr = b0 + rr
                        gc_col = t0 + cc
                        cos_vals = np.einsum("ij,ij->i", ux_ord[gr], ux_ord[gc_col])
                        keep = cos_vals >= (min_cov_cosine - eps)
                        if not keep.any():
                            continue
                        gr, gc_col = gr[keep], gc_col[keep]
                        tnf_vals = np.einsum("ij,ij->i", tnf_ord[gr], tnf_ord[gc_col])
                        keep2 = tnf_vals >= (min_tnf_sim - eps)
                        if not keep2.any():
                            continue
                        gr, gc_col = gr[keep2], gc_col[keep2]
                    else:
                        tnf_tile = tnf_ord[b0:b1] @ tnf_ord[t0:t1].T
                        mask &= tnf_tile >= (min_tnf_sim - eps)
                        if not mask.any():
                            continue
                        rr, cc = np.nonzero(mask)
                        gr = b0 + rr
                        gc_col = t0 + cc
                        corr_vals = np.einsum("ij,ij->i", z_ord[gr], z_ord[gc_col])
                        keep = corr_vals >= (min_cov_corr - eps)
                        if not keep.any():
                            continue
                        gr, gc_col = gr[keep], gc_col[keep]
                        cos_vals = np.einsum("ij,ij->i", ux_ord[gr], ux_ord[gc_col])
                        keep2 = cos_vals >= (min_cov_cosine - eps)
                        if not keep2.any():
                            continue
                        gr, gc_col = gr[keep2], gc_col[keep2]
                    for u_i, v_i in zip(order[gr].tolist(), order[gc_col].tolist()):
                        cand_set.add((u_i, v_i) if u_i < v_i else (v_i, u_i))

    return sorted(cand_set)


def _pair_edge_evidence(
    a: int,
    b: int,
    metrics: _PairMetrics,
    mate_counts: dict[tuple[int, int], int],
    *,
    coab_active: bool,
    max_gc_diff: float,
    min_tnf_sim: float,
    min_tnf_sim_mate: float,
    min_cov_corr: float,
    min_cov_cosine: float,
    min_total_reads: float,
    min_mate_links: int,
) -> tuple[bool, bool, bool, int, float]:
    """Evaluate pairwise GC/TNF + co-abundance/mate compatibility; returns `(ok, mate_ok, cov_ok, mlinks, tsim)`."""
    gcs = metrics.gcs
    if np.isnan(gcs[a]) or np.isnan(gcs[b]):
        return False, False, False, 0, 0.0
    if abs(float(gcs[a] - gcs[b])) > max_gc_diff + 1e-12:
        return False, False, False, 0, 0.0
    pk = (a, b) if a < b else (b, a)
    mlinks = mate_counts.get(pk, 0)
    mate_ok = mlinks >= min_mate_links
    tsim, ccorr, ccos = metrics.pair_values(a, b)
    cov_ok = (
        coab_active
        and bool(metrics.total_reads[a] >= min_total_reads and metrics.nonzero_samples[a] >= 2)
        and bool(metrics.total_reads[b] >= min_total_reads and metrics.nonzero_samples[b] >= 2)
        and not np.isnan(ccorr)
        and ccorr >= min_cov_corr
        and ccos >= min_cov_cosine
    )
    if not (mate_ok or cov_ok):
        return False, False, False, mlinks, 0.0
    req_tnf = min_tnf_sim_mate if mate_ok else min_tnf_sim
    if tsim < req_tnf:
        return False, False, False, mlinks, tsim
    return True, mate_ok, cov_ok, mlinks, tsim


def _complete_linkage_bins(
    eligible_idx: list[int],
    names: list[str],
    lengths: np.ndarray,
    metrics: _PairMetrics,
    nt_hits: list[str],
    mate_counts: dict[tuple[int, int], int],
    *,
    n_samples: int,
    max_gc_diff: float,
    min_tnf_sim: float,
    min_tnf_sim_mate: float,
    min_cov_corr: float,
    min_cov_cosine: float,
    min_samples_coabundance: int,
    min_total_reads: float,
    min_mate_links: int,
) -> list[list[int]]:
    """Agglomerative complete-linkage clustering on conservative multi-evidence edges."""
    if len(eligible_idx) < 2:
        return []

    gcs = metrics.gcs
    total_reads = metrics.total_reads
    nonzero_samples = metrics.nonzero_samples
    coab_active = n_samples >= min_samples_coabundance
    adj: dict[int, set[int]] = defaultdict(set)
    mate_adj: dict[int, set[int]] = defaultdict(set)
    edge_score: dict[tuple[int, int], float] = {}

    def pair_key(a: int, b: int) -> tuple[int, int]:
        return (a, b) if a < b else (b, a)

    def has_read_support(i: int) -> bool:
        return bool(total_reads[i] >= min_total_reads and nonzero_samples[i] >= 2)

    cand_pairs = _candidate_evidence_pairs(
        eligible_idx,
        metrics,
        mate_counts,
        coab_active=coab_active,
        max_gc_diff=max_gc_diff,
        min_tnf_sim=min_tnf_sim,
        min_cov_corr=min_cov_corr,
        min_cov_cosine=min_cov_cosine,
        min_total_reads=min_total_reads,
        min_mate_links=min_mate_links,
    )
    for a, b in cand_pairs:
        if nt_hits[a] and nt_hits[b] and nt_hits[a] != nt_hits[b]:
            continue
        ok, mate_ok, cov_ok, mlinks, tsim = _pair_edge_evidence(
            a,
            b,
            metrics,
            mate_counts,
            coab_active=coab_active,
            max_gc_diff=max_gc_diff,
            min_tnf_sim=min_tnf_sim,
            min_tnf_sim_mate=min_tnf_sim_mate,
            min_cov_corr=min_cov_corr,
            min_cov_cosine=min_cov_cosine,
            min_total_reads=min_total_reads,
            min_mate_links=min_mate_links,
        )
        if not ok:
            continue
        pk = pair_key(a, b)
        adj[a].add(b)
        adj[b].add(a)
        if mate_ok:
            mate_adj[a].add(b)
            mate_adj[b].add(a)
        ccorr = metrics.cov_corr(a, b)
        r_val = ccorr if not np.isnan(ccorr) else 0.0
        score = (0.5 * tsim + 0.5 * max(0.0, r_val)) if cov_ok else tsim
        score += min(mlinks, 20) * 0.05
        edge_score[pk] = score

    visited: set[int] = set()
    components: list[list[int]] = []
    for node in eligible_idx:
        if node in visited or node not in adj:
            continue
        comp, stack = [], [node]
        visited.add(node)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        if len(comp) >= 2:
            components.append(sorted(comp))

    # Complete linkage keeps, per pair of adjacent clusters, the totals over all member pairs. The
    # merged cluster's totals are the sums (and AND/OR flags) of its parts (Lance-Williams style),
    # so a merge costs O(neighbours) instead of rescanning every member pair of every cluster (#128).
    # Stats: [direct, mate_bridge, nobridge_ok, n_pairs, sum_tnf, n_cov, sum_corr, sum_cos, sum_score];
    # None marks a hard failure (NT conflict, GC, TNF floor, coverage check), which no merge can undo.
    tnf_pair_floor = min(min_tnf_sim, min_tnf_sim_mate)
    read_support = [False] * len(gcs)
    for i in eligible_idx:
        read_support[i] = coab_active and has_read_support(i)

    def pair_stats(c1: list[int], c2: list[int]) -> list | None:
        direct = bridge = False
        nobridge_ok = True
        n = n_cov = 0
        s_tnf = s_corr = s_cos = s_score = 0.0
        for u in c1:
            for v in c2:
                if nt_hits[u] and nt_hits[v] and nt_hits[u] != nt_hits[v]:
                    return None
                if abs(float(gcs[u] - gcs[v])) > max_gc_diff + 1e-12:
                    return None
                tsim, ccorr, ccos = metrics.pair_values(u, v)
                if tsim < tnf_pair_floor:
                    return None
                pk = pair_key(u, v)
                if read_support[u] and read_support[v]:
                    if np.isnan(ccorr) or ccorr < min_cov_corr or ccos < min_cov_cosine:
                        return None
                    n_cov += 1
                    s_corr += ccorr
                    s_cos += ccos
                elif mate_counts.get(pk, 0) < min_mate_links:
                    nobridge_ok = False  # fatal only while the clusters lack a mate bridge
                direct = direct or v in adj[u]
                bridge = bridge or v in mate_adj[u]
                n += 1
                s_tnf += tsim
                s_score += edge_score.get(pk, tsim)
        return [direct, bridge, nobridge_ok, n, s_tnf, n_cov, s_corr, s_cos, s_score]

    def combine(s1: list | None, s2: list | None) -> list | None:
        if s1 is None or s2 is None:
            return None
        return [s1[0] or s2[0], s1[1] or s2[1], s1[2] and s2[2]] + [x + y for x, y in zip(s1[3:], s2[3:])]

    def linkage_score(st: list | None) -> float | None:
        """Score of a compatible cluster pair (mean pair score), or None when they may not merge."""
        if st is None or not st[0]:
            return None
        direct, bridge, nobridge_ok, n, s_tnf, n_cov, s_corr, s_cos, s_score = st
        if s_tnf / n < (min_tnf_sim_mate if bridge else min_tnf_sim):
            return None
        if not bridge and (not nobridge_ok or not n_cov or s_corr / n_cov < min_cov_corr or s_cos / n_cov < min_cov_cosine):
            return None
        return s_score / n

    bins: list[list[int]] = []
    for comp in components:
        members: dict[int, list[int]] = {u: [u] for u in comp}  # cluster id = its smallest contig
        version = dict.fromkeys(comp, 0)
        nbrs: dict[int, set[int]] = {u: set(adj[u]) for u in comp}
        stats: dict[tuple[int, int], list | None] = {}
        heap: list[tuple[float, int, int, int, int]] = []

        def push(a: int, b: int) -> None:
            sc = linkage_score(stats[(a, b)])
            if sc is not None:
                # Same order as the former full scan: highest rounded score, then smallest cluster ids.
                heapq.heappush(heap, (-round(sc, 12), a, b, version[a], version[b]))

        for u in comp:
            for v in adj[u]:
                if u < v:
                    stats[(u, v)] = pair_stats([u], [v])
                    push(u, v)
        while heap:
            _neg, a, b, va, vb = heapq.heappop(heap)
            if a not in members or b not in members or version[a] != va or version[b] != vb:
                continue  # stale entry: a cluster merged since it was pushed
            del stats[(a, b)]
            nbrs[a].discard(b)
            nbrs[b].discard(a)
            new_stats = {}
            for k in nbrs[a] | nbrs[b]:
                ka, kb = pair_key(a, k), pair_key(b, k)
                sa = stats.pop(ka) if k in nbrs[a] else pair_stats(members[a], members[k])
                if sa is None:
                    sb = stats.pop(kb, None)
                else:
                    sb = stats.pop(kb) if k in nbrs[b] else pair_stats(members[b], members[k])
                new_stats[ka] = combine(sa, sb)
                nbrs[k].discard(b)
                nbrs[k].add(a)
            nbrs[a] |= nbrs.pop(b)
            members[a] = sorted(members[a] + members.pop(b))
            version[a] += 1
            stats.update(new_stats)
            for ka in new_stats:
                push(*ka)
        for a in sorted(members):
            if len(members[a]) >= 2:
                bins.append(members[a])

    bins.sort(key=lambda cl: (-int(lengths[cl].sum()), names[cl[0]]))
    return bins


_CIGAR_REF_RE = re.compile(r"(\d+)([MDN=X])")


def _cigar_ref_span(cigar: str, seq: str) -> int:
    if cigar and cigar != "*":
        span = sum(int(n) for n, _op in _CIGAR_REF_RE.findall(cigar))
        if span > 0:
            return span
    return len(seq) if seq and seq != "*" else 1


def _iter_alignment_lines(path: Path):
    if str(path).lower().endswith(".bam"):
        require("samtools")
        with tempfile.TemporaryFile(mode="w+t", encoding="utf-8", errors="replace") as err_fh:
            proc = subprocess.Popen(
                ["samtools", "view", str(path)],
                stdout=subprocess.PIPE,
                stderr=err_fh,
                text=True,
            )
            assert proc.stdout is not None
            eof_reached = False
            try:
                for line in proc.stdout:
                    yield line
                eof_reached = True
            finally:
                proc.stdout.close()
                if not eof_reached and proc.poll() is None:
                    proc.terminate()
                rc = proc.wait()
                err_fh.seek(0)
                stderr_text = err_fh.read().strip()
            if len(stderr_text) > 16384:
                stderr_text = f"{stderr_text[:4096]}\n...\n{stderr_text[-8192:]}"
            if eof_reached and rc != 0:
                raise StepError(f"samtools view failed on {path} (exit {rc}): {stderr_text}")
    else:
        with open_text(path) as fh:
            for line in fh:
                if not line.startswith("@"):
                    yield line


def _extract_mate_bridges(
    bam_paths: Sequence[Path],
    name_to_idx: dict[str, int],
    lengths: np.ndarray,
    *,
    min_mapq: int,
    max_end_dist: int,
) -> dict[tuple[int, int], int]:
    """Count high-MAPQ paired-end bridges linking terminal regions of distinct contigs across SAM/BAM files."""
    counts: Counter[tuple[int, int]] = Counter()
    for path in bam_paths:
        pending: dict[str, tuple[int, int]] = {}
        paired: set[str] = set()
        for raw in _iter_alignment_lines(path):
            if not raw or raw[0] == "@":
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if len(fields) < 11:
                continue
            flag = int(fields[1])
            # Must be paired (0x1) and primary mapped with mapped mate (no 0x4, 0x8, 0x100, 0x200, 0x400, 0x800)
            if not (flag & 0x1) or (flag & 0xF0C):
                continue
            rname = fields[2]
            rnext = fields[6]
            if rnext == "=" or rnext == rname:
                continue
            cidx = name_to_idx.get(rname)
            if cidx is None:
                continue
            if int(fields[4]) < min_mapq:
                continue
            pos0 = max(0, int(fields[3]) - 1)
            span = _cigar_ref_span(fields[5], fields[9])
            clen = int(lengths[cidx])
            dist_to_end = min(pos0, max(0, clen - (pos0 + span)))
            if dist_to_end > max_end_dist:
                continue
            qname = normalise_read_id(fields[0])
            if not qname or qname in paired:
                continue
            mate_slot = 1 if (flag & 0x40) else (2 if (flag & 0x80) else 0)
            prev = pending.get(qname)
            if prev is None:
                pending[qname] = (mate_slot, cidx)
            else:
                prev_slot, prev_cidx = prev
                if mate_slot != 0 and prev_slot == mate_slot:
                    continue
                del pending[qname]
                paired.add(qname)
                if prev_cidx != cidx:
                    pk = (prev_cidx, cidx) if prev_cidx < cidx else (cidx, prev_cidx)
                    counts[pk] += 1
    return dict(counts)


def _diagnose_splits(
    cat_df: pd.DataFrame,
    names: list[str],
    lengths: np.ndarray,
    metrics: _PairMetrics,
    mate_counts: dict[tuple[int, int], int],
    *,
    n_samples: int,
    min_bin_contig_len: int,
    max_gc_diff: float,
    min_tnf_sim: float,
    min_tnf_sim_mate: float,
    min_cov_corr: float,
    min_cov_cosine: float,
    min_samples_coabundance: int,
    min_total_reads: float,
    min_mate_links: int,
) -> pd.DataFrame:
    """Scan all contigs to flag:
    1. single organisms split across distinct default `panel-build` rows (`multi_reference_hit`, `anchored_vs_unmatched`),
    2. distinct organisms lumped into one default `panel-build` row (`lumped_incompatible`: same row despite
       incompatible GC and tetranucleotide composition).
    """
    gcs = metrics.gcs
    categories = [c if isinstance(c, str) else "" for c in cat_df["category"].tolist()]
    hits = [_clean_hit(h) for h in cat_df["best_hit"].tolist()]
    methods = [m.strip() if isinstance(m, str) and m.strip() else "-" for m in cat_df["method"].tolist()]
    titles = [t if isinstance(t, str) else "" for t in cat_df["best_hit_title"].tolist()]
    buckets: list[tuple[str, str, bool]] = []
    for cname, hit, method, title in zip(names, hits, methods, titles):
        if not hit:
            buckets.append((f"unmatched|{cname}", "unmatched", False))
        elif method == "diamond_blastx":
            org = organism_of(title)
            lbl = f"protein_like|org:{slug(org)}" if org else f"protein_like|{hit}"
            buckets.append((lbl, lbl, True))
        elif method in ("kraken2", "centrifuger"):
            lbl = f"{method}|taxid:{hit}"
            buckets.append((lbl, lbl, True))
        else:
            lbl = f"nt|{hit}"
            buckets.append((lbl, lbl, True))
    cand_idx = [i for i in range(len(names)) if int(lengths[i]) >= min_bin_contig_len and not np.isnan(gcs[i])]
    anchored_set = {i for i in cand_idx if buckets[i][2]}
    coab_active = n_samples >= min_samples_coabundance

    raw_pairs: list[tuple[int, int]] = []
    cand_pairs = _candidate_evidence_pairs(
        cand_idx,
        metrics,
        mate_counts,
        coab_active=coab_active,
        max_gc_diff=max_gc_diff,
        min_tnf_sim=min_tnf_sim,
        min_cov_corr=min_cov_corr,
        min_cov_cosine=min_cov_cosine,
        min_total_reads=min_total_reads,
        min_mate_links=min_mate_links,
        require_one_in=anchored_set,
    )
    for a, b in cand_pairs:
        key_a, _lbl_a, has_a = buckets[a]
        key_b, _lbl_b, has_b = buckets[b]
        if not (has_a or has_b) or key_a == key_b:
            continue
        ok, *_ = _pair_edge_evidence(
            a,
            b,
            metrics,
            mate_counts,
            coab_active=coab_active,
            max_gc_diff=max_gc_diff,
            min_tnf_sim=min_tnf_sim,
            min_tnf_sim_mate=min_tnf_sim_mate,
            min_cov_corr=min_cov_corr,
            min_cov_cosine=min_cov_cosine,
            min_total_reads=min_total_reads,
            min_mate_links=min_mate_links,
        )
        if ok:
            raw_pairs.append((a, b))

    by_bucket: dict[str, list[int]] = defaultdict(list)
    for i in cand_idx:
        key_i, _lbl_i, has_i = buckets[i]
        if has_i:
            by_bucket[key_i].append(i)

    lumped_pairs: list[tuple[int, int]] = []
    gc_tol = max_gc_diff + 1e-12
    for grp in by_bucket.values():
        if len(grp) < 2:
            continue
        grp_arr = np.asarray(grp, dtype=np.int64)
        gc_grp = gcs[grp_arr]
        tnf_grp = np.ascontiguousarray(metrics.tnf_vecs[grp_arr])
        gsize = grp_arr.size
        for b0 in range(0, gsize, 512):
            b1 = min(b0 + 512, gsize)
            for t0 in range(b0, gsize, 2048):
                t1 = min(t0 + 2048, gsize)
                mask = np.abs(gc_grp[b0:b1, None] - gc_grp[None, t0:t1]) > gc_tol
                if t0 < b1:
                    mask &= np.arange(b0, b1)[:, None] < np.arange(t0, t1)[None, :]
                if not mask.any():
                    continue
                tnf_tile = tnf_grp[b0:b1] @ tnf_grp[t0:t1].T
                mask &= tnf_tile < (min_tnf_sim_mate + 1e-11)
                if not mask.any():
                    continue
                rr, cc = np.nonzero(mask)
                for u_i, v_i in zip(grp_arr[b0 + rr].tolist(), grp_arr[t0 + cc].tolist()):
                    a, b = (u_i, v_i) if u_i < v_i else (v_i, u_i)
                    if abs(float(gcs[a] - gcs[b])) > gc_tol and metrics.tnf_sim(a, b) < min_tnf_sim_mate:
                        lumped_pairs.append((a, b))
    lumped_pairs.sort()

    if not raw_pairs and not lumped_pairs:
        return pd.DataFrame([], columns=SPLIT_DIAGNOSIS_COLUMNS)

    def _component_gids(pairs: list[tuple[int, int]], prefix: str) -> tuple[dict[int, str], dict[int, int]]:
        par: dict[int, int] = {}

        def _find(x: int) -> int:
            par.setdefault(x, x)
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for u, v in pairs:
            par[_find(u)] = _find(v)
        c_nodes: dict[int, list[int]] = defaultdict(list)
        for node in sorted(par):
            c_nodes[_find(node)].append(node)
        roots = sorted(c_nodes, key=lambda r: (-int(lengths[c_nodes[r]].sum()), names[c_nodes[r][0]]))
        return ({r: f"{prefix}_{k:04d}" for k, r in enumerate(roots, 1)}, {node: _find(node) for node in par})

    split_gids, split_root = _component_gids(raw_pairs, "split") if raw_pairs else ({}, {})
    lump_gids, lump_root = _component_gids(lumped_pairs, "lump") if lumped_pairs else ({}, {})

    rows = []
    for a, b in raw_pairs:
        _ka, lbl_a, has_a = buckets[a]
        _kb, lbl_b, has_b = buckets[b]
        kind = "multi_reference_hit" if (has_a and has_b) else "anchored_vs_unmatched"
        tsim, ccorr, ccos = metrics.pair_values(a, b)
        rows.append(
            {
                "split_group": split_gids[split_root[a]],
                "contig_a": names[a],
                "contig_b": names[b],
                "category_a": categories[a],
                "category_b": categories[b],
                "default_bin_a": lbl_a,
                "default_bin_b": lbl_b,
                "best_hit_a": hits[a],
                "best_hit_b": hits[b],
                "method_a": methods[a],
                "method_b": methods[b],
                "gc_diff": _fmt_num(abs(float(gcs[a] - gcs[b])), 4),
                "tnf_sim": _fmt_num(tsim, 4),
                "cov_corr": _fmt_num(ccorr, 4),
                "cov_cosine": _fmt_num(ccos, 4),
                "mate_links": int(mate_counts.get((a, b), 0)),
                "split_kind": kind,
            }
        )
    for a, b in lumped_pairs:
        _ka, lbl_a, _ha = buckets[a]
        _kb, lbl_b, _hb = buckets[b]
        tsim, ccorr, ccos = metrics.pair_values(a, b)
        rows.append(
            {
                "split_group": lump_gids[lump_root[a]],
                "contig_a": names[a],
                "contig_b": names[b],
                "category_a": categories[a],
                "category_b": categories[b],
                "default_bin_a": lbl_a,
                "default_bin_b": lbl_b,
                "best_hit_a": hits[a],
                "best_hit_b": hits[b],
                "method_a": methods[a],
                "method_b": methods[b],
                "gc_diff": _fmt_num(abs(float(gcs[a] - gcs[b])), 4),
                "tnf_sim": _fmt_num(tsim, 4),
                "cov_corr": _fmt_num(ccorr, 4),
                "cov_cosine": _fmt_num(ccos, 4),
                "mate_links": int(mate_counts.get((a, b), 0)),
                "split_kind": "lumped_incompatible",
            }
        )
    rows.sort(key=lambda r: (r["split_group"], r["contig_a"], r["contig_b"]))
    return pd.DataFrame(rows, columns=SPLIT_DIAGNOSIS_COLUMNS)


def _fmt_num(val: float, digits: int = 4) -> float | str:
    if val is None or np.isnan(val):
        return ""
    return round(float(val), digits)


def _fmt_reads(val: float) -> int | float:
    iv = round(float(val))
    return int(iv) if abs(float(val) - iv) < 1e-9 else round(float(val), 2)


def add_arguments(ap: argparse.ArgumentParser) -> None:
    """Register CLI arguments for `unclassified-meta contig-bin` (strictly unsupervised: no metadata/group)."""
    ap.add_argument("--run", required=True, help="output folder of a finished `unclassified-meta run`")
    ap.add_argument("-o", "--outdir", default="contig_bins", help="output folder (default: contig_bins)")
    ap.add_argument(
        "--bam",
        action="append",
        default=[],
        metavar="FILE",
        help="paired-end alignment SAM/BAM to the run's contigs for cross-contig mate-pair bridges (repeatable)",
    )
    ap.add_argument(
        "--min-bin-contig-len",
        type=int,
        default=500,
        help="minimum contig length in bp eligible for multi-evidence binning (default: 500)",
    )
    ap.add_argument(
        "--include-protein-like",
        action="store_true",
        help="also allow DIAMOND blastx (`protein_like`) contigs into multi-evidence binning (off by default)",
    )
    ap.add_argument("--max-gc-diff", type=float, default=0.05, help="maximum pairwise |GC_u - GC_v| (default: 0.05)")
    ap.add_argument(
        "--min-tnf-sim",
        type=float,
        default=0.92,
        help="minimum canonical tetranucleotide cosine similarity without mate bridges (default: 0.92)",
    )
    ap.add_argument(
        "--min-tnf-sim-mate",
        type=float,
        default=0.85,
        help="minimum canonical tetranucleotide cosine similarity when bridged by >= --min-mate-links pairs (default: 0.85)",
    )
    ap.add_argument(
        "--min-cov-corr",
        type=float,
        default=0.90,
        help="minimum log1p(RPK) Pearson correlation across samples (default: 0.90)",
    )
    ap.add_argument(
        "--min-cov-cosine",
        type=float,
        default=0.92,
        help="minimum log1p(RPK) cosine similarity across samples (default: 0.92)",
    )
    ap.add_argument(
        "--min-samples-coabundance",
        type=int,
        default=6,
        help="minimum number of samples required before co-abundance edges are active (default: 6)",
    )
    ap.add_argument(
        "--min-total-reads",
        type=float,
        default=20.0,
        help="minimum total read-back fragments across >= 2 non-zero samples for co-abundance edges (default: 20)",
    )
    ap.add_argument(
        "--min-mate-links",
        type=int,
        default=3,
        help="minimum paired-end mate bridges linking two contig ends (default: 3)",
    )
    ap.add_argument("--min-mapq", type=int, default=10, help="minimum alignment MAPQ for mate bridges (default: 10)")
    ap.add_argument(
        "--max-end-dist",
        type=int,
        default=1000,
        help="maximum distance in bp from a contig end for cross-contig mate bridges (default: 1000)",
    )


def run_contig_bin(
    run_dir: str | Path,
    outdir: str | Path,
    bam: Sequence[str | Path] | str | Path | None = None,
    *,
    min_bin_contig_len: int = 500,
    include_protein_like: bool = False,
    max_gc_diff: float = 0.05,
    min_tnf_sim: float = 0.92,
    min_tnf_sim_mate: float = 0.85,
    min_cov_corr: float = 0.90,
    min_cov_cosine: float = 0.92,
    min_samples_coabundance: int = 6,
    min_total_reads: float = 20.0,
    min_mate_links: int = 3,
    min_mapq: int = 10,
    max_end_dist: int = 1000,
) -> Path:
    """Build unsupervised multi-evidence contig bins from a sealed `run` directory and seal `MANIFEST.json`."""
    if min_bin_contig_len < 1:
        raise ValueError("--min-bin-contig-len must be at least 1")
    if not 0.0 <= max_gc_diff <= 1.0:
        raise ValueError("--max-gc-diff must lie in [0, 1]")
    for flag, val in (
        ("--min-tnf-sim", min_tnf_sim),
        ("--min-tnf-sim-mate", min_tnf_sim_mate),
        ("--min-cov-corr", min_cov_corr),
        ("--min-cov-cosine", min_cov_cosine),
    ):
        if not -1.0 <= val <= 1.0:
            raise ValueError(f"{flag} must lie in [-1, 1]")
    if min_samples_coabundance < 2:
        raise ValueError("--min-samples-coabundance must be at least 2")
    if min_total_reads < 0:
        raise ValueError("--min-total-reads must be non-negative")
    if min_mate_links < 1:
        raise ValueError("--min-mate-links must be at least 1")
    if min_mapq < 0 or max_end_dist < 1:
        raise ValueError("--min-mapq must be >= 0 and --max-end-dist must be >= 1")

    run_dir, outdir = Path(run_dir), Path(outdir)
    rec_run = manifest.verify(
        run_dir,
        required=("contigs/contigs.fa", "tables/contig_category.tsv", "tables/contig_counts.tsv"),
        what="run outputs",
    )
    cfa = run_dir / "contigs" / "contigs.fa"
    ctab = run_dir / "tables" / "contig_category.tsv"
    cc = run_dir / "tables" / "contig_counts.tsv"

    if bam is None:
        bam_paths: list[Path] = []
    elif isinstance(bam, (str, Path)):
        bam_paths = [Path(bam)]
    else:
        bam_paths = [Path(p) for p in bam if p]
    for bp in bam_paths:
        if not bp.is_file():
            raise FileNotFoundError(f"--bam alignment file not found: {bp}")
    manifest.verify_consumed(bam_paths, what="contig alignment inputs")
    refuse_overlap(
        [outdir / n for n in OUTPUT_TABLES + (manifest.NAME,)],
        [cfa, ctab, cc, *bam_paths],
        "contig-bin",
    )

    cat_df = pd.read_csv(
        ctab,
        sep="\t",
        dtype={"contig": str, "category": str, "layer": str, "method": str, "best_hit": str, "best_hit_title": str},
    )
    names = list(cat_df["contig"])
    name_to_idx = {n: i for i, n in enumerate(names)}
    if len(name_to_idx) != len(names):
        raise ValueError(f"{ctab}: duplicate contig identifiers")

    seqs = dict(read_fasta(cfa))
    missing_seqs = [n for n in names if n not in seqs]
    if missing_seqs:
        raise ValueError(f"{len(missing_seqs)} contigs in {ctab} are missing from {cfa}: {', '.join(missing_seqs[:5])}")

    counts_df = pd.read_csv(cc, sep="\t", dtype={"contig": str}).set_index("contig")
    missing_counts = [n for n in names if n not in counts_df.index]
    if missing_counts:
        raise ValueError(
            f"{len(missing_counts)} contigs in {ctab} are missing from {cc}: {', '.join(missing_counts[:5])}"
        )
    sample_cols = list(counts_df.columns)
    counts_mat = counts_df.loc[names, sample_cols].to_numpy(dtype=np.float64)
    n_samples = len(sample_cols)

    raw_len_col = cat_df["length"].tolist()
    lengths = np.array(
        [int(lv) if pd.notna(lv) else len(seqs[nm]) for nm, lv in zip(names, raw_len_col)],
        dtype=np.int64,
    )
    n_contigs = len(names)
    gcs = np.empty(n_contigs, dtype=np.float64)
    tnf_vecs = np.empty((n_contigs, 136), dtype=np.float64)
    for i, n in enumerate(names):
        gcs[i], tnf_vecs[i] = _composition_features(seqs[n])
    del seqs
    metrics = _PairMetrics(gcs, tnf_vecs, counts_mat, lengths)
    total_reads = metrics.total_reads

    mate_counts = (
        _extract_mate_bridges(bam_paths, name_to_idx, lengths, min_mapq=min_mapq, max_end_dist=max_end_dist)
        if bam_paths
        else {}
    )

    cat_col = [c if isinstance(c, str) else "" for c in cat_df["category"].tolist()]
    hit_col = [_clean_hit(h) for h in cat_df["best_hit"].tolist()]
    meth_col = [m.strip() if isinstance(m, str) else "-" for m in cat_df["method"].tolist()]

    nt_hits: list[str] = []
    eligible_idx: list[int] = []
    for i in range(n_contigs):
        hit = hit_col[i]
        method = meth_col[i]
        cat_s = cat_col[i].strip()
        nt_hits.append(hit if (hit and method != "diamond_blastx") else "")
        if int(lengths[i]) >= min_bin_contig_len:
            if (not hit or cat_s in ("unclassified", "unmatched")) or (
                include_protein_like and method == "diamond_blastx"
            ):
                eligible_idx.append(i)

    bins = _complete_linkage_bins(
        eligible_idx,
        names,
        lengths,
        metrics,
        nt_hits,
        mate_counts,
        n_samples=n_samples,
        max_gc_diff=max_gc_diff,
        min_tnf_sim=min_tnf_sim,
        min_tnf_sim_mate=min_tnf_sim_mate,
        min_cov_corr=min_cov_corr,
        min_cov_cosine=min_cov_cosine,
        min_samples_coabundance=min_samples_coabundance,
        min_total_reads=min_total_reads,
        min_mate_links=min_mate_links,
    )

    idx_to_bin: dict[int, tuple[str, list[int]]] = {}
    summary_rows = []
    for k, members in enumerate(bins, 1):
        bid = f"bin_{k:04d}"
        for m in members:
            idx_to_bin[m] = (bid, members)
        pair_tnfs = [metrics.tnf_sim(u, v) for u, v in combinations(members, 2)]
        pair_corrs = []
        for u, v in combinations(members, 2):
            ccorr = metrics.cov_corr(u, v)
            if not np.isnan(ccorr):
                pair_corrs.append(ccorr)
        pair_mates = sum(mate_counts.get((u, v) if u < v else (v, u), 0) for u, v in combinations(members, 2))
        member_gcs = gcs[members]
        summary_rows.append(
            {
                "bin_id": bid,
                "n_contigs": len(members),
                "total_length": int(lengths[members].sum()),
                "gc_mean": _fmt_num(float(np.nanmean(member_gcs)), 4),
                "gc_span": _fmt_num(float(np.nanmax(member_gcs) - np.nanmin(member_gcs)), 4),
                "min_pair_tnf_sim": _fmt_num(min(pair_tnfs), 4),
                "min_pair_cov_corr": _fmt_num(min(pair_corrs), 4) if len(pair_corrs) == len(pair_tnfs) else "",
                "total_mate_links": int(pair_mates),
                "members": ",".join(names[m] for m in members),
            }
        )

    col_bin_id = [""] * n_contigs
    col_n_in_bin = [0] * n_contigs
    col_bin_len = [0] * n_contigs
    col_mean_tnf: list[float | str] = [""] * n_contigs
    col_mean_corr: list[float | str] = [""] * n_contigs
    col_mates = [0] * n_contigs
    for i, (bid, members) in idx_to_bin.items():
        others = [m for m in members if m != i]
        m_tnf = float(np.mean([metrics.tnf_sim(i, m) for m in others]))
        corrs = []
        for m in others:
            ccorr = metrics.cov_corr(i, m)
            if not np.isnan(ccorr):
                corrs.append(ccorr)
        m_corr = float(np.mean(corrs)) if corrs else float("nan")
        col_bin_id[i] = bid
        col_n_in_bin[i] = len(members)
        col_bin_len[i] = int(lengths[members].sum())
        col_mean_tnf[i] = _fmt_num(m_tnf, 4)
        col_mean_corr[i] = _fmt_num(m_corr, 4)
        col_mates[i] = int(sum(mate_counts.get((i, m) if i < m else (m, i), 0) for m in others))

    cb_df = pd.DataFrame({
        "contig": names,
        "bin_id": col_bin_id,
        "category": cat_col,
        "length": lengths.tolist(),
        "gc": [_fmt_num(float(g), 4) for g in gcs],
        "total_reads": [_fmt_reads(float(tr)) for tr in total_reads],
        "n_contigs_in_bin": col_n_in_bin,
        "bin_total_length": col_bin_len,
        "mean_tnf_sim": col_mean_tnf,
        "mean_cov_corr": col_mean_corr,
        "mate_links": col_mates,
    }, columns=CONTIG_BINS_COLUMNS)

    split_df = _diagnose_splits(
        cat_df,
        names,
        lengths,
        metrics,
        mate_counts,
        n_samples=n_samples,
        min_bin_contig_len=min_bin_contig_len,
        max_gc_diff=max_gc_diff,
        min_tnf_sim=min_tnf_sim,
        min_tnf_sim_mate=min_tnf_sim_mate,
        min_cov_corr=min_cov_corr,
        min_cov_cosine=min_cov_cosine,
        min_samples_coabundance=min_samples_coabundance,
        min_total_reads=min_total_reads,
        min_mate_links=min_mate_links,
    )
    bs_df = pd.DataFrame(summary_rows, columns=BIN_SUMMARY_COLUMNS)

    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "contig-bin")
    stage = make_staging_dir(outdir, "contig-bin")
    try:
        cb_df.to_csv(stage / "contig_bins.tsv", sep="\t", index=False)
        bs_df.to_csv(stage / "bin_summary.tsv", sep="\t", index=False)
        split_df.to_csv(stage / "split_diagnosis.tsv", sep="\t", index=False)
        for name in OUTPUT_TABLES:
            os.replace(stage / name, outdir / name)
    finally:
        remove_staging_dir(stage)

    manifest.remove_stale(outdir, previous, OUTPUT_TABLES, allowed_names=set(OUTPUT_TABLES))
    inputs_rec = {
        "contig_category.tsv": {"path": str(ctab.resolve()), "sha256": manifest.sha256(ctab)},
        "contigs.fa": {"path": str(cfa.resolve()), "sha256": manifest.sha256(cfa)},
        "contig_counts.tsv": {"path": str(cc.resolve()), "sha256": manifest.sha256(cc)},
    }
    for bi, bp in enumerate(bam_paths):
        inputs_rec[f"bam:{bi}:{bp.name}"] = {"path": str(bp.resolve()), "sha256": manifest.sha256(bp)}
    record = {
        "step": "contig-bin",
        "unclassified_meta_version": __version__,
        "created": time.strftime("%Y-%m-%d %H:%M:%S"),
        "run": {"path": str(run_dir.resolve()), "manifest_sealed": rec_run.get("sealed")},
        "parameters": {
            "min_bin_contig_len": min_bin_contig_len,
            "include_protein_like": include_protein_like,
            "max_gc_diff": max_gc_diff,
            "min_tnf_sim": min_tnf_sim,
            "min_tnf_sim_mate": min_tnf_sim_mate,
            "min_cov_corr": min_cov_corr,
            "min_cov_cosine": min_cov_cosine,
            "min_samples_coabundance": min_samples_coabundance,
            "min_total_reads": min_total_reads,
            "min_mate_links": min_mate_links,
            "min_mapq": min_mapq,
            "max_end_dist": max_end_dist,
            "n_samples": n_samples,
            "coabundance_active": n_samples >= min_samples_coabundance,
        },
        "inputs": inputs_rec,
        "n_contigs": n_contigs,
        "n_eligible_contigs": len(eligible_idx),
        "n_bins": len(bins),
        "n_split_pairs": int(len(split_df)),
    }
    manifest.seal(outdir, OUTPUT_TABLES, record)
    log.info(
        "contig-bin: %d bins across %d/%d eligible contigs (%d samples) -> %s",
        len(bins),
        sum(len(b) for b in bins),
        len(eligible_idx),
        n_samples,
        outdir,
    )
    return outdir / "contig_bins.tsv"


def read_contig_bins(path: str | Path) -> tuple[dict[str, str], dict]:
    """Load `{contig: bin_id}` (for binned contigs) and the verified manifest record from `contig_bins.tsv`."""
    tsv = Path(path)
    if tsv.is_dir():
        tsv = tsv / "contig_bins.tsv"
    rec = manifest.verify_file(tsv, what="contig bins")
    lines = [line for line in open_text(tsv) if not line.startswith("#")]
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, keep_default_na=False)
    need = {"contig", "bin_id"}
    if not need <= set(df.columns):
        miss = ", ".join(sorted(need - set(df.columns)))
        raise ValueError(f"{tsv}: not a contig_bins.tsv (missing {miss})")
    out: dict[str, str] = {}
    seen: set[str] = set()
    for r in df.itertuples(index=False):
        c = str(r.contig).strip()
        b = str(r.bin_id).strip()
        if not c:
            continue
        if c in seen:
            raise ValueError(f"{tsv}: duplicate contig {c!r}")
        seen.add(c)
        if b:
            out[c] = b
    return out, rec
