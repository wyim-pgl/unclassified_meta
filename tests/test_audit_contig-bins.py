"""#128: complete-linkage contig binning must stay identical to the former full-rescan version and be fast."""
from __future__ import annotations

import time
from collections import defaultdict

import numpy as np
import pytest

from unclassified_meta import contig_bins as cb


# Verbatim copy of `_complete_linkage_bins` at 971c240 (cubic full rescan), kept as the reference.
def _old_complete_linkage_bins(
    eligible_idx: list[int],
    names: list[str],
    lengths: np.ndarray,
    metrics: cb._PairMetrics,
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

    cand_pairs = cb._candidate_evidence_pairs(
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
        ok, mate_ok, cov_ok, mlinks, tsim = cb._pair_edge_evidence(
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

    tnf_pair_floor = min(min_tnf_sim, min_tnf_sim_mate)

    def clusters_compatible(c1: tuple[int, ...], c2: tuple[int, ...]) -> tuple[bool, float]:
        has_direct_edge = any(v in adj[u] for u in c1 for v in c2)
        if not has_direct_edge:
            return False, -1.0
        has_mate_bridge = any(v in mate_adj[u] for u in c1 for v in c2)
        tnfs: list[float] = []
        corrs: list[float] = []
        cosines: list[float] = []
        scores: list[float] = []
        for u in c1:
            for v in c2:
                if nt_hits[u] and nt_hits[v] and nt_hits[u] != nt_hits[v]:
                    return False, -1.0
                if abs(float(gcs[u] - gcs[v])) > max_gc_diff + 1e-12:
                    return False, -1.0
                tsim, ccorr, ccos = metrics.pair_values(u, v)
                if tsim < tnf_pair_floor:
                    return False, -1.0
                tnfs.append(tsim)
                pk = pair_key(u, v)
                pair_has_mate = mate_counts.get(pk, 0) >= min_mate_links
                if not has_mate_bridge and not pair_has_mate:
                    if not (coab_active and has_read_support(u) and has_read_support(v)):
                        return False, -1.0
                    if np.isnan(ccorr) or ccorr < min_cov_corr:
                        return False, -1.0
                    if ccos < min_cov_cosine:
                        return False, -1.0
                    corrs.append(ccorr)
                    cosines.append(ccos)
                elif coab_active and has_read_support(u) and has_read_support(v):
                    if np.isnan(ccorr) or ccorr < min_cov_corr:
                        return False, -1.0
                    if ccos < min_cov_cosine:
                        return False, -1.0
                    corrs.append(ccorr)
                    cosines.append(ccos)
                scores.append(edge_score.get(pk, tsim))
        req_mean_tnf = min_tnf_sim_mate if has_mate_bridge else min_tnf_sim
        if float(np.mean(tnfs)) < req_mean_tnf:
            return False, -1.0
        if not has_mate_bridge:
            if not corrs or float(np.mean(corrs)) < min_cov_corr or float(np.mean(cosines)) < min_cov_cosine:
                return False, -1.0
        return True, float(np.mean(scores))

    bins: list[list[int]] = []
    for comp in components:
        clusters_t: list[tuple[int, ...]] = [(i,) for i in comp]
        compat_cache: dict[tuple[tuple[int, ...], tuple[int, ...]], tuple[bool, float]] = {}
        while len(clusters_t) > 1:
            node_to_ci = {u: ci for ci, cl in enumerate(clusters_t) for u in cl}
            best_pair = None
            best_key = None
            for ci, c1 in enumerate(clusters_t):
                nb_cis = sorted({node_to_ci[nb] for u in c1 for nb in adj[u] if node_to_ci[nb] > ci})
                for cj in nb_cis:
                    c2 = clusters_t[cj]
                    ckey = (c1, c2)
                    cached = compat_cache.get(ckey)
                    if cached is None:
                        cached = clusters_compatible(c1, c2)
                        compat_cache[ckey] = cached
                    ok, sc = cached
                    if not ok:
                        continue
                    cand_key = (round(sc, 12), -min(c1[0], c2[0]))
                    if best_key is None or cand_key > best_key:
                        best_key = cand_key
                        best_pair = (ci, cj)
            if best_pair is None:
                break
            i, j = best_pair
            clusters_t[i] = tuple(sorted(clusters_t[i] + clusters_t[j]))
            del clusters_t[j]
        for cl in clusters_t:
            if len(cl) >= 2:
                bins.append(list(cl))

    bins.sort(key=lambda cl: (-int(lengths[cl].sum()), names[cl[0]]))
    return bins


KW = dict(
    n_samples=10,
    max_gc_diff=0.05,
    min_tnf_sim=0.92,
    min_tnf_sim_mate=0.85,
    min_cov_corr=0.9,
    min_cov_cosine=0.92,
    min_samples_coabundance=6,
    min_total_reads=20,
    min_mate_links=3,
)


def _random_case(seed: int, n: int):
    """Several noisy 'genomes' so edges, mate bridges, NT conflicts and failed merges all occur."""
    rng = np.random.default_rng(seed)
    n_groups = int(rng.integers(1, 5))
    group = rng.integers(0, n_groups, n)
    base_t = rng.random((n_groups, 136))
    base_c = rng.random((n_groups, 10)) * 100 + 10
    tnf = base_t[group] + rng.normal(0, rng.uniform(0.01, 0.12), (n, 136))
    tnf /= np.linalg.norm(tnf, axis=1)[:, None]
    counts = base_c[group] * rng.uniform(0.6, 1.4, (n, 10))
    counts[rng.random(n) < 0.15] = 0.0  # some contigs lack read support
    lengths = rng.integers(1000, 5000, n)
    gcs = 0.4 + 0.05 * group + rng.normal(0, 0.02, n)
    nt_hits = [("taxA" if r < 0.1 else "taxB" if r < 0.2 else "") for r in rng.random(n)]
    mate_counts = {}
    for _ in range(n):
        a, b = sorted(rng.choice(n, 2, replace=False).tolist())
        mate_counts[(a, b)] = int(rng.integers(0, 8))
    metrics = cb._PairMetrics(gcs, tnf, counts, lengths)
    names = [f"c{i:04d}" for i in range(n)]
    return list(range(n)), names, lengths, metrics, nt_hits, mate_counts


@pytest.mark.parametrize("seed", range(40))
def test_bins_identical_to_full_rescan_reference(seed):
    n = 10 + 3 * seed
    args = _random_case(seed, n)
    new = cb._complete_linkage_bins(*args, **KW)
    args2 = _random_case(seed, n)  # fresh metrics cache
    old = _old_complete_linkage_bins(*args2, **KW)
    assert new == old


def test_400_near_identical_contigs_bin_quickly():
    # Audit benchmark: the full-rescan version took ~64 s here.
    n = 400
    rng = np.random.default_rng(0)
    base_t = rng.random(136)
    base_c = rng.random(10) * 100 + 10
    tnf = base_t + rng.normal(0, 0.002, (n, 136))
    tnf /= np.linalg.norm(tnf, axis=1)[:, None]
    counts = base_c * rng.uniform(0.95, 1.05, (n, 10))
    lengths = np.full(n, 2000)
    gcs = 0.5 + rng.normal(0, 0.001, n)
    metrics = cb._PairMetrics(gcs, tnf, counts, lengths)
    t0 = time.perf_counter()
    bins = cb._complete_linkage_bins(list(range(n)), [f"c{i}" for i in range(n)], lengths, metrics, [""] * n, {}, **KW)
    elapsed = time.perf_counter() - t0
    assert sum(len(b) for b in bins) == n
    assert elapsed < 20.0, elapsed  # generous for loaded CI hosts; the old code needs ~60 s
