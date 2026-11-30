"""Cross-sample contamination floor (`unclassified-meta bleed-floor`): how many reads of a taxon a library can hold
only because reads of other libraries on the same lane leaked into it (index hopping, carry-over).

Libraries sequenced together exchange a small share of their reads. A taxon with millions of reads in some
libraries then shows tens to thousands of reads in libraries where it is absent. ANCOM-BC2's structural-zero rule
(count != 0 is present) sees those reads as presence. This module estimates the leak per library and reports, next
to the counts, which nonzero counts are no larger than leakage could explain. It is evidence only: no count is
changed, nothing is removed, and the ANCOM-BC2 input and its structural-zero call stay exactly as they are.

Estimator (per library s on lane L, taxon t; all sums over libraries of the metadata):

  pooled_other[s,t] = sum of count[.,t] over the OTHER libraries of lane L
  r[s,t]            = count[s,t] / pooled_other[s,t]            implied leak rate

  For a taxon absent from s, every read of it in s came from the other libraries, so r[s,t] is the leak rate
  (plus counting noise). For a taxon truly present in s, r[s,t] is far larger. Markers are the --markers taxa with
  the largest pooled count over all libraries whose pooled count is at least --min-marker-reads (so that one read
  is a small rate, 1 / pooled_other). The library's rate is the --quantile (default 0.10, numpy's linear
  interpolation) of r[s,t] over the markers with count[s,t] > 0 (a zero says only that the expected leak was below
  one read, so it is left out; --min-markers such values are needed, otherwise the library has no rate).
  The median of the same values is reported next to it.

  The low quantile approximates the leak rate only when at least a share --quantile of the markers is absent from
  the library. When (nearly) every marker is truly present, the quantile is a rate of real reads and overstates the
  leak, which makes the floor too high; check `n_markers` and `bleed_markers.tsv`, and give --absent-markers when
  taxa are known to be absent. Counting noise in absent markers biases the quantile slightly low.

  --absent-markers TSV (columns feature_id, sample): pairs known to be absent. A library with such pairs gets
  rate = sum(count) / sum(pooled_other) over its pairs (the Poisson maximum-likelihood rate; zero counts count),
  method absent_markers; the others keep the marker estimate.

  floor[s,t] = k * rate[s] * pooled_other[s,t]                   (k = --k, default 3)

  flag: zero (count == 0), below_bleed_floor (0 < count <= floor), above_bleed_floor (count > floor),
        no_rate (count > 0 and the library has no rate)

Outputs (sealed with MANIFEST.json, written last):

  bleed_rates.tsv     sample, lane, method (marker_quantile | absent_markers | none), rate, quantile, n_markers
                      (values the rate rests on), median_rate (median of the marker rates, also for absent_markers)
  bleed_markers.tsv   sample, feature_id, label, count, pooled_other, implied_rate, used (count > 0)
  bleed_flags.tsv     feature_id, label, sample, level, lane, count, pooled_other, floor, flag
  bleed_by_group.tsv  per feature x level: n_samples, n_nonzero, n_above_floor, n_no_rate,
                      structural_zero_ancombc2_rule (n_nonzero == 0), structural_zero_bleed_aware (no sample of the
                      level is above its floor; empty when a sample without a rate leaves it open), bleed_only_zero
                      (bleed-aware zero although ANCOM-BC2's rule sees presence). The reverse cannot happen: a level
                      that is all zero has no sample above the floor either.
"""
from __future__ import annotations

import hashlib
import io
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from . import manifest
from .io_utils import staged

log = logging.getLogger("unclassified_meta")
OUTPUTS = ("bleed_rates.tsv", "bleed_markers.tsv", "bleed_flags.tsv", "bleed_by_group.tsv")
FLAGS = ("zero", "below_bleed_floor", "above_bleed_floor", "no_rate")


def _sealed_bytes(path: Path, rec: dict) -> bytes:
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != rec["artifacts"][path.name]:
        raise manifest.ManifestError(f"{path} changed after it was sealed; run the step that makes it again")
    return data


def load_counts(counts: str | Path) -> dict:
    """A sealed count table (taxa-table MANIFEST.json or panel-quant provenance.json) and its labels."""
    counts = Path(counts)
    rec = manifest.verify_file(counts, what="count tables")
    data = _sealed_bytes(counts, rec)
    df = pd.read_csv(io.BytesIO(data), sep="\t", dtype=str, keep_default_na=False)
    if "feature_id" not in df.columns:
        raise ValueError(f"{counts}: no feature_id column")
    df = df.set_index("feature_id")
    try:
        df = df.apply(pd.to_numeric).astype(float)
    except ValueError as e:
        raise ValueError(f"{counts}: a count is not a number ({e})") from None
    if (df.to_numpy() < 0).any():
        raise ValueError(f"{counts}: negative counts")
    labels = {}
    feats = counts.parent / "features.tsv"
    if "features.tsv" in rec["artifacts"]:
        f = pd.read_csv(io.BytesIO(_sealed_bytes(feats, rec)), sep="\t", dtype=str, keep_default_na=False)
        if "label" in f.columns:
            labels = dict(zip(f["feature_id"], f["label"]))
    return {"counts": df, "labels": labels, "sha256": rec["artifacts"][counts.name]}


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


def pooled_other(x: np.ndarray, lanes: np.ndarray) -> np.ndarray:
    """features x samples: sum of each feature over the other samples of the same lane."""
    out = np.empty_like(x)
    for ln in np.unique(lanes):
        idx = lanes == ln
        out[:, idx] = x[:, idx].sum(axis=1, keepdims=True) - x[:, idx]
    return out


def estimate(counts: pd.DataFrame, meta: pd.DataFrame, n_markers: int = 50, min_marker_reads: float = 100_000,
             quantile: float = 0.10, min_markers: int = 3, absent: list | None = None) -> dict:
    """Rates per sample, the marker table and the pooled_other matrix (features x samples of `meta`)."""
    if not 0 <= quantile <= 1:
        raise ValueError(f"--quantile {quantile}: must lie in [0, 1]")
    samples = list(meta["sample"])
    feats = list(counts.index)
    x = counts[samples].to_numpy(dtype=float)
    lanes = meta["lane"].to_numpy()
    po = pooled_other(x, lanes)
    total = x.sum(axis=1)
    order = [i for i in np.argsort(-total, kind="stable") if total[i] >= min_marker_reads][:n_markers]
    if len(order) < min_markers:
        log.warning("bleed-floor: only %d taxa have >= %g reads in total (--min-marker-reads); markers are too few "
                    "for a rate (--min-markers %d)", len(order), min_marker_reads, min_markers)
    mrows, rates = [], []
    by_sample_absent = {}
    for f, s in absent or []:
        by_sample_absent.setdefault(s, []).append(feats.index(f))
    for j, s in enumerate(samples):
        idx = [i for i in order if po[i, j] > 0]
        r = np.array([x[i, j] / po[i, j] for i in idx])
        used = np.array([x[i, j] > 0 for i in idx], dtype=bool)
        for i, rv, u in zip(idx, r, used):
            mrows.append({"sample": s, "feature_id": feats[i], "count": x[i, j], "pooled_other": po[i, j],
                          "implied_rate": rv, "used": bool(u)})
        median = float(np.median(r[used])) if used.any() else np.nan
        row = {"sample": s, "lane": lanes[j], "method": "none", "rate": np.nan, "quantile": quantile,
               "n_markers": int(used.sum()), "median_rate": median}
        pairs = [i for i in by_sample_absent.get(s, []) if po[i, j] > 0]
        if pairs:
            row.update(method="absent_markers", rate=float(x[pairs, j].sum() / po[pairs, j].sum()),
                       quantile=np.nan, n_markers=len(pairs))
        elif used.sum() >= min_markers:
            row.update(method="marker_quantile", rate=float(np.quantile(r[used], quantile)))
        else:
            log.warning("bleed-floor: %s has %d marker(s) with reads (< --min-markers %d): no rate, its nonzero "
                        "counts are flagged no_rate", s, int(used.sum()), min_markers)
        rates.append(row)
    markers = pd.DataFrame(mrows, columns=["sample", "feature_id", "count", "pooled_other", "implied_rate", "used"])
    return {"rates": pd.DataFrame(rates), "markers": markers, "pooled_other": po, "x": x}


def flags(est: dict, counts: pd.DataFrame, meta: pd.DataFrame, k: float = 3.0) -> pd.DataFrame:
    """The long table feature x sample with floor and flag."""
    feats = list(counts.index)
    samples = list(meta["sample"])
    x, po = est["x"], est["pooled_other"]
    rate = est["rates"]["rate"].to_numpy(dtype=float)
    floor = k * rate[None, :] * po
    flag = np.where(x == 0, "zero", np.where(np.isnan(floor), "no_rate",
                                             np.where(x <= floor, "below_bleed_floor", "above_bleed_floor")))
    nf, ns = len(feats), len(samples)
    return pd.DataFrame({"feature_id": np.repeat(feats, ns), "sample": np.tile(samples, nf),
                         "level": np.tile(meta["level"].to_numpy(), nf), "lane": np.tile(meta["lane"].to_numpy(), nf),
                         "count": x.ravel(), "pooled_other": po.ravel(), "floor": floor.ravel(),
                         "flag": flag.ravel()})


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
        min_markers: int = 3, absent_markers: str | Path | None = None) -> Path:
    """Read and verify the sealed counts, write the four tables and seal the output folder."""
    if k <= 0:
        raise ValueError(f"--k {k}: must be positive")
    tab = load_counts(counts)
    meta = read_metadata(metadata, group, lane, list(tab["counts"].columns))
    absent = read_absent(absent_markers, list(tab["counts"].index), list(meta["sample"])) if absent_markers else []
    est = estimate(tab["counts"], meta, n_markers, min_marker_reads, quantile, min_markers, absent)
    ft = flags(est, tab["counts"], meta, k)
    labels = tab["labels"]
    ft.insert(1, "label", ft["feature_id"].map(labels).fillna(""))
    markers = est["markers"]
    markers.insert(2, "label", markers["feature_id"].map(labels).fillna(""))
    grp = by_group(ft)
    grp.insert(1, "label", grp["feature_id"].map(labels).fillna(""))

    outdir = Path(outdir)
    manifest.begin(outdir, "bleed-floor")
    note = (f"# bleed floor (cross-sample contamination) of {Path(counts).name}; lane = "
            f"{'metadata column ' + repr(lane) if lane else 'one lane for every sample'}; markers: top {n_markers} "
            f"taxa with >= {min_marker_reads:g} reads; rate = quantile {quantile:g} of count / pooled_other over "
            f"markers with reads (or known-absent pairs); floor = {k:g} x rate x pooled_other; evidence only: no "
            "count is changed and ANCOM-BC2's structural-zero rule (count != 0) is not altered\n")
    for name, df in zip(OUTPUTS, (est["rates"], markers, ft, grp)):
        with staged(outdir / name) as tmp:
            with open(tmp, "w") as fo:
                fo.write(note)
                df.to_csv(fo, sep="\t", index=False)
    rec = {"step": "bleed-floor", "counts": str(Path(counts).resolve()), "group": group, "lane": lane,
           "markers": n_markers, "min_marker_reads": min_marker_reads, "quantile": quantile, "k": k,
           "min_markers": min_markers, "absent_markers": str(Path(absent_markers).resolve()) if absent_markers else None,
           "inputs_sha256": {"counts": tab["sha256"], "metadata": manifest.sha256(metadata),
                             **({"absent_markers": manifest.sha256(absent_markers)} if absent_markers else {})}}
    manifest.seal(outdir, list(OUTPUTS), rec)
    n_below = int((ft["flag"] == "below_bleed_floor").sum())
    log.info("bleed-floor: %d samples, %d cells below the floor, %d feature x level bleed-only zeros -> %s",
             len(meta), n_below, int(grp["bleed_only_zero"].fillna(False).sum()), outdir)
    return outdir / "bleed_by_group.tsv"


def load(bleed_dir: str | Path) -> dict:
    """A sealed bleed-floor folder: its record and the flag table (for detection --bleed-floor)."""
    bleed_dir = Path(bleed_dir)
    rec = manifest.verify(bleed_dir, required=OUTPUTS, what="bleed-floor tables")
    if rec.get("step") != "bleed-floor":
        raise ValueError(f"--bleed-floor {bleed_dir}: not a bleed-floor folder (its manifest records step "
                         f"{rec.get('step')!r})")
    data = _sealed_bytes(bleed_dir / "bleed_flags.tsv", rec)
    skip = 0
    for line in data.decode().splitlines():
        if not line.startswith("#"):
            break
        skip += 1
    ft = pd.read_csv(io.BytesIO(data), sep="\t", skiprows=skip, dtype={"feature_id": str, "sample": str,
                                                                        "label": str, "level": str, "lane": str},
                     keep_default_na=False, na_values={"floor": ["", "nan", "NaN"]}, quoting=3)
    return {"rec": rec, "flags": ft}
