"""Cross-sample contamination floor (`unclassified-meta bleed-floor`): how many reads of a taxon a library can hold
only because reads of other libraries on the same lane leaked into it (index hopping, carry-over).

Libraries sequenced together exchange a small share of their reads. A taxon with millions of reads in some
libraries then shows tens to thousands of reads in libraries where it is absent. ANCOM-BC2's structural-zero rule
(count != 0 is present) sees those reads as presence. This module estimates the leak per library and reports, next
to the counts, which nonzero counts are no larger than leakage could explain. It is evidence only: no count is
changed, nothing is removed, and the ANCOM-BC2 input and its structural-zero call stay exactly as they are.

Model (per library s on lane L, taxon t; all sums over libraries of the metadata):

  pooled_other[s,t] = sum of count[.,t] over the OTHER libraries of lane L
  leak[s,t]         ~ Poisson(rate[s] x pooled_other[s,t])     reads of t in s that came from the other libraries

  For a taxon absent from s every read of it in s is leak; for a taxon truly present the count is far larger.

Rate counts. The rate is estimated from whole reads: the unique counts when the count table's folder seals a
unique_counts.tsv (taxa-table --assign em), otherwise the counts with values below 1 set to 0 (a fraction of an EM
read is not an observed read and must not pull the rate towards zero). pooled_other of the rate is taken from the
same rate counts. The floor is applied to the counts of --counts as written.

Markers (per lane). The --markers taxa with the most rate-count reads on the lane, each with at least
--min-marker-reads of them on the lane. In library s a marker is exposed when its rate pooled_other[s,t] is at least
--min-marker-reads, so that a leak at a rate of 1 / --min-marker-reads or more is expected to leave >= 1 read.

Rate (per library). r[s,t] = (rate_count[s,t] + 0.5) / pooled_other[s,t] over the exposed markers, ZEROS INCLUDED
(an exposed marker with no read is evidence of a low rate, and leaving it out would let truly present markers set
the rate). The library's rate is the --quantile (default 0.10, numpy's linear interpolation) of these values; the
median is reported next to it. The +0.5 keeps a zero from claiming a rate of exactly 0: when the true rate is far
below 1 / pooled_other the estimate is about 0.5 / pooled_other, an upper bound, which raises the floor of that
library slightly. Assumptions: (1) at least a share --quantile of the exposed markers is absent from the library;
(2) the leak rate is the same for every taxon of a library (no taxon-specific carry-over). When (1) fails the
quantile is a rate of real reads; a quantile above --max-rate (default 0.05, far above reported index-hopping
rates) is taken as such and the library is left unassessed. A library with fewer than --min-markers exposed
markers is unassessed too. An unassessed library has no rate: its nonzero counts are flagged no_rate.

  --absent-markers TSV (columns feature_id, sample): pairs known to be absent. A library with such pairs gets
  rate = sum(rate_count) / sum(pooled_other) over its pairs (the Poisson maximum-likelihood rate; zero counts
  count), method absent_markers; the others keep the marker estimate. Pairs with pooled_other 0 carry no
  information and are left out with a warning.

Floor (per cell), with lambda = rate[s] x pooled_other[s,t] the expected leak:

  floor[s,t] = max(k x lambda, Poisson upper quantile of lambda at --poisson-level)   (k = --k 3, level 0.999)
             = 0 when pooled_other[s,t] == 0 (nothing on the lane can leak into s, e.g. a library alone on its lane)
  tail_p[s,t] = P(X >= count | X ~ Poisson(lambda)), counts rounded up to whole reads (1 for a zero count)

  The Poisson quantile matters when lambda is small: at lambda 0.3 a leak leaves 1-2 reads in 3.6 % of libraries,
  while k x lambda is 0.9; the quantile (3 at level 0.999) keeps such reads below the floor.

  flag: zero (count == 0), below_bleed_floor (0 < count <= floor), above_bleed_floor (count > floor),
        no_rate (count > 0, pooled_other > 0 and the library has no rate)

Outputs (sealed with MANIFEST.json, written last):

  bleed_rates.tsv     sample, lane, method (marker_quantile | absent_markers | unassessed), rate, quantile,
                      n_markers (values the rate rests on), n_zero_markers (of them with rate count 0),
                      median_rate (median of the marker values, also for absent_markers), rate_counts
                      (unique_counts | counts)
  bleed_markers.tsv   sample, feature_id, label, count, rate_count, pooled_other (of the rate counts),
                      implied_rate ((rate_count + 0.5) / pooled_other), used (exposed)
  bleed_flags.tsv     feature_id, label, sample, level, lane, count, pooled_other, expected_leak, floor, tail_p, flag
  bleed_by_group.tsv  per feature x level: n_samples, n_nonzero, n_above_floor, n_no_rate,
                      structural_zero_ancombc2_rule (n_nonzero == 0), structural_zero_bleed_aware (no sample of the
                      level is above its floor; empty when a sample without a rate leaves it open), bleed_only_zero
                      (bleed-aware zero although ANCOM-BC2's rule sees presence). The reverse cannot happen: a level
                      that is all zero has no sample above the floor either.
"""
from __future__ import annotations

import hashlib
import io
import json
import logging
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd

from . import manifest
from .io_utils import staged

log = logging.getLogger("unclassified_meta")
OUTPUTS = ("bleed_rates.tsv", "bleed_markers.tsv", "bleed_flags.tsv", "bleed_by_group.tsv")
FLAGS = ("zero", "below_bleed_floor", "above_bleed_floor", "no_rate")
PSEUDO = 0.5                   # added to a marker's rate count, so that an exposed zero is a small rate, not 0


def check_options(n_markers: int = 50, min_marker_reads: float = 100_000, quantile: float = 0.10, k: float = 3.0,
                  min_markers: int = 3, level: float = 0.999, max_rate: float = 0.05) -> None:
    """ValueError naming the option when a bleed-floor option is out of range."""
    checks = ((n_markers > 0, f"--markers {n_markers}: must be at least 1"),
              (min_markers >= 1, f"--min-markers {min_markers}: must be at least 1"),
              (min_marker_reads >= 0, f"--min-marker-reads {min_marker_reads:g}: must not be negative"),
              (0 < quantile < 1, f"--quantile {quantile:g}: must lie strictly between 0 and 1"),
              (k > 0, f"--k {k:g}: must be positive"),
              (0 < level < 1, f"--poisson-level {level:g}: must lie strictly between 0 and 1"),
              (max_rate > 0, f"--max-rate {max_rate:g}: must be positive"))
    for ok, msg in checks:
        if not ok:
            raise ValueError(msg)


# ---------------------------------------------------------------- Poisson tail and quantile (no scipy)

def _gammp(a: float, x: float) -> float:
    """Regularized lower incomplete gamma P(a, x), a > 0, x >= 0 (series / Lentz continued fraction)."""
    if x <= 0:
        return 0.0
    lead = -x + a * math.log(x) - math.lgamma(a)
    if x < a + 1:
        ap, term = a, 1.0 / a
        total = term
        for _ in range(100_000):
            ap += 1
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        return min(1.0, total * math.exp(lead))
    tiny = 1e-300
    b = x + 1 - a
    c, d = 1 / tiny, 1 / b
    h = d
    for i in range(1, 100_000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1 / (d if abs(d) > tiny else tiny)
        c = b + an / c
        c = c if abs(c) > tiny else tiny
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return max(0.0, 1.0 - math.exp(lead) * h)


def poisson_sf(count: float, lam: float) -> float:
    """P(X >= count) for X ~ Poisson(lam); a fractional count is rounded up to whole reads."""
    if math.isnan(lam) or math.isnan(count):
        return float("nan")
    c = math.ceil(count - 1e-9)
    if c <= 0:
        return 1.0
    if lam <= 0:
        return 0.0
    return _gammp(c, lam)                    # P(X >= c) = P(c, lam)


def poisson_quantile(level: float, lam: np.ndarray) -> np.ndarray:
    """Smallest x with P(X <= x) >= level, X ~ Poisson(lam), elementwise (lam >= 0, finite). Exact by summing the
    probabilities for lam <= 10000; Cornish-Fisher above (only reached when k x lambda does not decide the floor)."""
    lam = np.asarray(lam, dtype=float)
    out = np.zeros(lam.shape)
    big = lam > 10_000
    if big.any():
        z = NormalDist().inv_cdf(level)
        lb = lam[big]
        out[big] = np.ceil(lb + z * np.sqrt(lb) + (z * z - 1) / 6 - 0.5)
    small = (lam > 0) & ~big
    if small.any():
        ls = lam[small]
        q = np.full(ls.shape, np.nan)
        cdf = np.zeros(ls.shape)
        log_l = np.log(ls)
        x_max = int(ls.max() + 15 * math.sqrt(ls.max()) + 50)
        for x in range(x_max + 1):
            cdf += np.exp(-ls + x * log_l - math.lgamma(x + 1))
            hit = np.isnan(q) & (cdf >= level - 1e-12)
            q[hit] = x
            if not np.isnan(q).any():
                break
        q[np.isnan(q)] = x_max
        out[small] = q
    return out


# ---------------------------------------------------------------- inputs

def _sealed_bytes(path: Path, rec: dict) -> bytes:
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != rec["artifacts"][path.name]:
        raise manifest.ManifestError(f"{path} changed after it was sealed; run the step that makes it again")
    return data


def _numeric(data: bytes, what: str) -> pd.DataFrame:
    df = pd.read_csv(io.BytesIO(data), sep="\t", dtype=str, keep_default_na=False)
    if "feature_id" not in df.columns:
        raise ValueError(f"{what}: no feature_id column")
    df = df.set_index("feature_id")
    try:
        df = df.apply(pd.to_numeric).astype(float)
    except ValueError as e:
        raise ValueError(f"{what}: a count is not a number ({e})") from None
    if (df.to_numpy() < 0).any():
        raise ValueError(f"{what}: negative counts")
    return df


def load_counts(counts: str | Path) -> dict:
    """A sealed count table (taxa-table MANIFEST.json or panel-quant provenance.json), its labels and, when the same
    seal covers a unique_counts.tsv next to a counts.tsv (taxa-table --assign em), the unique counts."""
    counts = Path(counts)
    rec = manifest.verify_file(counts, what="count tables")
    df = _numeric(_sealed_bytes(counts, rec), str(counts))
    unique = None
    if counts.name == "counts.tsv" and "unique_counts.tsv" in rec["artifacts"]:
        upath = counts.parent / "unique_counts.tsv"
        unique = _numeric(_sealed_bytes(upath, rec), str(upath))
        if list(unique.index) != list(df.index) or list(unique.columns) != list(df.columns):
            raise ValueError(f"{counts.parent}: unique_counts.tsv and counts.tsv differ in rows or samples")
    labels = {}
    feats = counts.parent / "features.tsv"
    if "features.tsv" in rec["artifacts"]:
        f = pd.read_csv(io.BytesIO(_sealed_bytes(feats, rec)), sep="\t", dtype=str, keep_default_na=False)
        if "label" in f.columns:
            labels = dict(zip(f["feature_id"], f["label"]))
    out = {"counts": df, "unique": unique, "labels": labels, "sha256": rec["artifacts"][counts.name]}
    if unique is not None:
        out["unique_sha256"] = rec["artifacts"]["unique_counts.tsv"]
    return out


def read_metadata(metadata: str | Path, group: str, lane: str | None, have: list) -> pd.DataFrame:
    """sample, level (empty when the sample has no group value) and lane, in metadata order."""
    meta = pd.read_csv(metadata, sep="\t", dtype=str, keep_default_na=False)
    for col in ("sample", group) + ((lane,) if lane else ()):
        if col not in meta.columns:
            raise ValueError(f"{metadata} has no column {col!r}")
    if meta["sample"].duplicated().any():
        raise ValueError(f"{metadata}: duplicate sample names")
    missing = [s for s in meta["sample"] if s not in have]
    if missing:
        raise ValueError(f"samples in the metadata without counts: {', '.join(missing[:5])}")
    extra = [s for s in have if s not in set(meta["sample"])]
    if extra:
        log.warning("bleed-floor: samples with counts but not in the metadata were left out (their reads are not "
                    "counted as a leak source): %s", ", ".join(extra))
    out = pd.DataFrame({"sample": meta["sample"], "level": meta[group].str.strip().replace("NA", ""),
                        "lane": meta[lane].str.strip() if lane else "all"})
    if lane and (out["lane"].isin(["", "NA"])).any():
        raise ValueError(f"{metadata}: samples without a value in the lane column {lane!r}: "
                         f"{', '.join(out.loc[out['lane'].isin(['', 'NA']), 'sample'][:5])}")
    if out.empty:
        raise ValueError(f"{metadata}: no samples")
    return out.reset_index(drop=True)


def read_absent(path: str | Path, features: list, samples: list) -> list:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for col in ("feature_id", "sample"):
        if col not in df.columns:
            raise ValueError(f"--absent-markers {path} has no column {col!r}")
    bad = [f for f in df["feature_id"] if f not in set(features)]
    if bad:
        raise ValueError(f"--absent-markers: features not in the count table: {', '.join(bad[:5])}")
    bad = [s for s in df["sample"] if s not in set(samples)]
    if bad:
        raise ValueError(f"--absent-markers: samples not in the metadata: {', '.join(bad[:5])}")
    return list(dict.fromkeys(zip(df["feature_id"], df["sample"])))


# ---------------------------------------------------------------- estimate

def pooled_other(x: np.ndarray, lanes: np.ndarray) -> np.ndarray:
    """features x samples: sum of each feature over the other samples of the same lane."""
    out = np.empty_like(x, dtype=float)
    for ln in np.unique(lanes):
        idx = lanes == ln
        out[:, idx] = x[:, idx].sum(axis=1, keepdims=True) - x[:, idx]
    return out


def lane_markers(rx: np.ndarray, lanes: np.ndarray, n_markers: int, min_marker_reads: float) -> dict:
    """lane -> marker row indices: the n_markers rows with the most rate-count reads on that lane (at least
    min_marker_reads of them)."""
    out = {}
    for ln in np.unique(lanes):
        total = rx[:, lanes == ln].sum(axis=1)
        order = [int(i) for i in np.argsort(-total, kind="stable") if total[i] >= min_marker_reads and total[i] > 0]
        out[ln] = order[:n_markers]
    return out


def estimate(counts: pd.DataFrame, meta: pd.DataFrame, n_markers: int = 50, min_marker_reads: float = 100_000,
             quantile: float = 0.10, min_markers: int = 3, absent: list | None = None,
             unique: pd.DataFrame | None = None, max_rate: float = 0.05) -> dict:
    """Rates per sample, the marker table and the pooled_other matrix (features x samples of `meta`)."""
    check_options(n_markers=n_markers, min_marker_reads=min_marker_reads, quantile=quantile,
                  min_markers=min_markers, max_rate=max_rate)
    samples = list(meta["sample"])
    feats = list(counts.index)
    x = counts[samples].to_numpy(dtype=float)
    lanes = meta["lane"].to_numpy()
    po = pooled_other(x, lanes)
    if unique is not None:
        rx, rate_counts = unique.loc[feats, samples].to_numpy(dtype=float), "unique_counts"
    else:
        rx, rate_counts = np.where(x >= 1, x, 0.0), "counts"
    rpo = pooled_other(rx, lanes)
    markers_of = lane_markers(rx, lanes, n_markers, min_marker_reads)
    for ln, m in markers_of.items():
        if len(m) < min_markers:
            log.warning("bleed-floor: lane %s has %d taxa with >= %g reads (--min-marker-reads); markers are too "
                        "few for a rate (--min-markers %d)", ln, len(m), min_marker_reads, min_markers)
    by_sample_absent = {}
    for f, s in absent or []:
        by_sample_absent.setdefault(s, []).append(feats.index(f))

    mrows, rates = [], []
    for j, s in enumerate(samples):
        idx = markers_of[lanes[j]]
        exposed = np.array([rpo[i, j] > 0 and rpo[i, j] >= min_marker_reads for i in idx], dtype=bool)
        r = np.array([(rx[i, j] + PSEUDO) / rpo[i, j] if rpo[i, j] > 0 else np.nan for i in idx])
        for i, rv, u in zip(idx, r, exposed):
            mrows.append({"sample": s, "feature_id": feats[i], "count": x[i, j], "rate_count": rx[i, j],
                          "pooled_other": rpo[i, j], "implied_rate": rv, "used": bool(u)})
        used_r = r[exposed]
        n_used = int(exposed.sum())
        n_zero = int(sum(rx[i, j] == 0 for i, u in zip(idx, exposed) if u))
        row = {"sample": s, "lane": lanes[j], "method": "unassessed", "rate": np.nan, "quantile": quantile,
               "n_markers": n_used, "n_zero_markers": n_zero,
               "median_rate": float(np.median(used_r)) if n_used else np.nan, "rate_counts": rate_counts}
        pairs = by_sample_absent.get(s, [])
        dead = [feats[i] for i in pairs if rpo[i, j] <= 0]
        if dead:
            log.warning("bleed-floor: %s: known-absent pair(s) without reads of the taxon in the other libraries of "
                        "its lane (pooled_other 0) carry no rate information and were left out: %s",
                        s, ", ".join(dead[:10]))
        pairs = [i for i in pairs if rpo[i, j] > 0]
        if pairs:
            row.update(method="absent_markers", rate=float(rx[pairs, j].sum() / rpo[pairs, j].sum()),
                       quantile=np.nan, n_markers=len(pairs), n_zero_markers=int((rx[pairs, j] == 0).sum()))
        elif n_used >= min_markers:
            q = float(np.quantile(used_r, quantile))
            if q > max_rate:
                log.warning("bleed-floor: %s: the marker quantile %.3g is above --max-rate %g, a rate of real reads "
                            "(markers present in the library), not of leakage: unassessed, its nonzero counts are "
                            "flagged no_rate; give --absent-markers for it", s, q, max_rate)
            else:
                row.update(method="marker_quantile", rate=q)
        else:
            log.warning("bleed-floor: %s has %d exposed marker(s) (< --min-markers %d): unassessed, its nonzero "
                        "counts are flagged no_rate", s, n_used, min_markers)
        rates.append(row)
    markers = pd.DataFrame(mrows, columns=["sample", "feature_id", "count", "rate_count", "pooled_other",
                                           "implied_rate", "used"])
    return {"rates": pd.DataFrame(rates), "markers": markers, "pooled_other": po, "x": x, "rate_counts": rate_counts}


def floors(rate: np.ndarray, po: np.ndarray, k: float = 3.0, level: float = 0.999) -> tuple[np.ndarray, np.ndarray]:
    """features x samples expected leak lambda and floor = max(k x lambda, Poisson level-quantile of lambda);
    both 0 where pooled_other is 0, NaN where the sample has no rate (and pooled_other > 0)."""
    lam = rate[None, :] * po
    lam = np.where(po == 0, 0.0, lam)
    floor = k * lam
    ok = np.isfinite(lam) & (lam > 0)
    # the quantile can exceed k x lambda only where P(X >= floor(k lambda) + 1) > 1 - level; a Chernoff bound
    # exp(-l) (e l / m)^m on that tail rules most cells out without computing the quantile
    m = np.floor(np.where(ok, floor, 0)) + 1
    with np.errstate(divide="ignore", invalid="ignore"):
        log_bound = np.where(ok & (m > lam), -lam + m * (1 + np.log(np.where(ok, lam, 1)) - np.log(m)), 0.0)
    need = ok & (log_bound > math.log(1 - level))
    if need.any():
        floor[need] = np.maximum(floor[need], poisson_quantile(level, lam[need]))
    return lam, floor


def flags(est: dict, counts: pd.DataFrame, meta: pd.DataFrame, k: float = 3.0, level: float = 0.999) -> pd.DataFrame:
    """The long table feature x sample with expected leak, floor, Poisson tail probability and flag."""
    feats = list(counts.index)
    samples = list(meta["sample"])
    x, po = est["x"], est["pooled_other"]
    rate = est["rates"]["rate"].to_numpy(dtype=float)
    lam, floor = floors(rate, po, k, level)
    flag = np.where(x == 0, "zero", np.where(np.isnan(floor), "no_rate",
                                             np.where(x <= floor, "below_bleed_floor", "above_bleed_floor")))
    tail = np.where(x == 0, 1.0, np.nan)
    for i, j in zip(*np.nonzero((x != 0) & np.isfinite(lam))):
        tail[i, j] = poisson_sf(x[i, j], lam[i, j])
    nf, ns = len(feats), len(samples)
    return pd.DataFrame({"feature_id": np.repeat(feats, ns), "sample": np.tile(samples, nf),
                         "level": np.tile(meta["level"].to_numpy(), nf), "lane": np.tile(meta["lane"].to_numpy(), nf),
                         "count": x.ravel(), "pooled_other": po.ravel(), "expected_leak": lam.ravel(),
                         "floor": floor.ravel(), "tail_p": tail.ravel(), "flag": flag.ravel()})


def by_group(flag_table: pd.DataFrame) -> pd.DataFrame:
    """Per feature and level: nonzero and above-floor sample counts and the two structural-zero views."""
    t = flag_table[flag_table["level"] != ""]
    g = t.assign(nonzero=t["flag"] != "zero", above=t["flag"] == "above_bleed_floor",
                 no_rate=t["flag"] == "no_rate").groupby(["feature_id", "level"], sort=False)
    out = g.agg(n_samples=("sample", "size"), n_nonzero=("nonzero", "sum"), n_above_floor=("above", "sum"),
                n_no_rate=("no_rate", "sum")).reset_index()
    out["structural_zero_ancombc2_rule"] = out["n_nonzero"] == 0
    aware = pd.Series(out["n_above_floor"] == 0, dtype="boolean")
    aware[(out["n_above_floor"] == 0) & (out["n_no_rate"] > 0)] = pd.NA
    out["structural_zero_bleed_aware"] = aware
    out["bleed_only_zero"] = aware & ~out["structural_zero_ancombc2_rule"]
    return out


def run(counts: str | Path, metadata: str | Path, group: str, outdir: str | Path, lane: str | None = None,
        n_markers: int = 50, min_marker_reads: float = 100_000, quantile: float = 0.10, k: float = 3.0,
        min_markers: int = 3, absent_markers: str | Path | None = None, level: float = 0.999,
        max_rate: float = 0.05) -> Path:
    """Read and verify the sealed counts, write the four tables and seal the output folder."""
    check_options(n_markers, min_marker_reads, quantile, k, min_markers, level, max_rate)
    tab = load_counts(counts)
    meta = read_metadata(metadata, group, lane, list(tab["counts"].columns))
    absent = read_absent(absent_markers, list(tab["counts"].index), list(meta["sample"])) if absent_markers else []
    est = estimate(tab["counts"], meta, n_markers, min_marker_reads, quantile, min_markers, absent, tab["unique"],
                   max_rate)
    ft = flags(est, tab["counts"], meta, k, level)
    labels = tab["labels"]
    ft.insert(1, "label", ft["feature_id"].map(labels).fillna(""))
    markers = est["markers"]
    markers.insert(2, "label", markers["feature_id"].map(labels).fillna(""))
    grp = by_group(ft)
    grp.insert(1, "label", grp["feature_id"].map(labels).fillna(""))

    outdir = Path(outdir)
    manifest.begin(outdir, "bleed-floor")
    note = (f"# bleed floor (cross-sample contamination) of {Path(counts).name}; lane = "
            f"{'metadata column ' + repr(lane) if lane else 'one lane for every sample'}; rate counts: "
            f"{est['rate_counts']}; markers per lane: top {n_markers} taxa with >= {min_marker_reads:g} reads, exposed "
            f"in a sample when its pooled_other >= {min_marker_reads:g}; rate = quantile {quantile:g} of "
            f"(count + 0.5) / pooled_other over exposed markers, zeros included (unassessed above {max_rate:g} or "
            f"with < {min_markers} exposed markers; or known-absent pairs); floor = max({k:g} x lambda, Poisson "
            f"{level:g} quantile of lambda), lambda = rate x pooled_other, 0 where pooled_other is 0; tail_p = "
            "P(X >= count | lambda); evidence only: no count is changed and ANCOM-BC2's structural-zero rule "
            "(count != 0) is not altered\n")
    for name, df in zip(OUTPUTS, (est["rates"], markers, ft, grp)):
        with staged(outdir / name) as tmp:
            with open(tmp, "w") as fo:
                fo.write(note)
                df.to_csv(fo, sep="\t", index=False)
    rec = {"step": "bleed-floor", "counts": str(Path(counts).resolve()), "group": group, "lane": lane,
           "markers": n_markers, "min_marker_reads": min_marker_reads, "quantile": quantile, "k": k,
           "min_markers": min_markers, "poisson_level": level, "max_rate": max_rate,
           "rate_counts": est["rate_counts"], "estimator": "quantile of (count + 0.5) / pooled_other over exposed "
                                                           "markers, zeros included",
           "absent_markers": str(Path(absent_markers).resolve()) if absent_markers else None,
           "inputs_sha256": {"counts": tab["sha256"], "metadata": manifest.sha256(metadata),
                             **({"unique_counts": tab["unique_sha256"]} if tab["unique"] is not None else {}),
                             **({"absent_markers": manifest.sha256(absent_markers)} if absent_markers else {})}}
    manifest.seal(outdir, list(OUTPUTS), rec)
    n_below = int((ft["flag"] == "below_bleed_floor").sum())
    log.info("bleed-floor: %d samples, %d cells below the floor, %d feature x level bleed-only zeros -> %s",
             len(meta), n_below, int(grp["bleed_only_zero"].fillna(False).sum()), outdir)
    return outdir / "bleed_by_group.tsv"


def load(bleed_dir: str | Path) -> dict:
    """A sealed bleed-floor folder: its record, the flag table and the sha256 of the exact manifest bytes the flags
    were verified against (for detection --bleed-floor). The manifest is read once; every file it lists is checked
    against that record and the flag table is parsed from the same bytes that were hashed."""
    bleed_dir = Path(bleed_dir)
    mf = bleed_dir / manifest.NAME
    if not mf.exists():
        raise manifest.ManifestError(f"{mf} not found (no manifest): the bleed-floor tables in {bleed_dir} are not a "
                                     "complete, published generation; run bleed-floor again")
    raw = mf.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    try:
        rec = json.loads(raw)
    except ValueError as e:
        raise manifest.ManifestError(f"{mf} is not a readable manifest ({e}); run bleed-floor again") from None
    arts = rec.get("artifacts") or {}
    missing = [f for f in OUTPUTS if f not in arts]
    if missing:
        raise manifest.ManifestError(f"{mf} does not cover {', '.join(missing)}; run bleed-floor again")
    if rec.get("step") != "bleed-floor":
        raise ValueError(f"--bleed-floor {bleed_dir}: not a bleed-floor folder (its manifest records step "
                         f"{rec.get('step')!r})")
    changed = sorted(f for f, h in arts.items() if f != "bleed_flags.tsv" and (
        not (bleed_dir / f).exists() or manifest.sha256(bleed_dir / f) != h))
    if changed:
        raise manifest.ManifestError(f"the bleed-floor tables in {bleed_dir} changed after they were sealed "
                                     f"({', '.join(changed[:5])}); run bleed-floor again")
    data = _sealed_bytes(bleed_dir / "bleed_flags.tsv", rec)
    skip = 0
    for line in data.decode().splitlines():
        if not line.startswith("#"):
            break
        skip += 1
    nan = ["", "nan", "NaN"]
    ft = pd.read_csv(io.BytesIO(data), sep="\t", skiprows=skip, dtype={"feature_id": str, "sample": str,
                                                                        "label": str, "level": str, "lane": str},
                     keep_default_na=False, na_values={"floor": nan, "expected_leak": nan, "tail_p": nan}, quoting=3)
    return {"rec": rec, "flags": ft, "manifest_sha256": digest}
