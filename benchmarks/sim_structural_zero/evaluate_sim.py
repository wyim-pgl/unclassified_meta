"""Aggregate simulation results and compute benchmark metrics separately for:
  1) DA calls among structural-zero features and count leakage into truly absent groups
  2) Unchanged-sister false signal rate (unchanged_raw_fpr, unchanged_bh_fpr, sister_direction_error)
  3) True-change power, bias, RMSE, 95% CI coverage (centered & raw), FMI, and Barnard-Rubin df.
"""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
import sys

import numpy as np
import pandas as pd

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from unclassified_meta import da, em, manifest  # noqa: E402
from unclassified_meta.io_utils import staged  # noqa: E402

Z_975 = 1.959963984540054


def wilson_ci(k: int, n: int, z: float = Z_975) -> tuple[float, float]:
    """95% Wilson binomial confidence interval for k / n."""
    if n <= 0:
        return float("nan"), float("nan")
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n) / denom
    return max(0.0, center - half), min(1.0, center + half)


def t_critical(df: float, alpha: float = 0.05) -> float:
    """Two-sided Student t critical value matching em.two_sided_p (no scipy required)."""
    if df is None or (isinstance(df, float) and math.isnan(df)):
        return float("nan")
    df = float(df)
    if math.isinf(df):
        return Z_975
    if df <= 1e-8:
        return float("nan")
    lo, hi = 0.0, 4.0
    while em.two_sided_p(hi, df) > alpha and hi < 1e9:
        hi *= 2.0
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        if em.two_sided_p(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _bool_series(s: pd.Series) -> pd.Series:
    text = s.astype("string").str.strip().str.upper()
    return text.map({"TRUE": True, "1": True, "1.0": True, "YES": True,
                     "FALSE": False, "0": False, "0.0": False, "NO": False}).astype("boolean")


def _read_sz_table(path: Path) -> pd.DataFrame:
    """Read structural_zeros.tsv or mi_structural_zeros.tsv, skipping leading '#' comment lines."""
    df = da.read_results(path)
    if "feature_id" in df.columns:
        df["feature_id"] = df["feature_id"].astype(str)
    return df


def _mi_absent_fraction(row: pd.Series, wanted: set[str]) -> float:
    """Fraction of assessed fits with every truly absent group observed at zero."""
    total = row.get("n_fits", np.nan)
    absent = row.get("n_fits_absent", np.nan)
    if not wanted or pd.isna(total) or pd.isna(absent) or total <= 0 or not 0 <= absent <= total:
        return np.nan
    if absent == 0:
        return 0.0
    groups = row.get("absent_in_groups")
    if pd.isna(groups):
        return np.nan

    # da.combine_structural_zeros emits a single group set, or sets with multiplicities.
    parts = str(groups).split(";")
    accounted = matching = 0
    for part in parts:
        match = re.fullmatch(r"([^();]+?)(?: \((\d+)\))?", part.strip())
        if not match or (len(parts) > 1 and match[2] is None):
            return np.nan
        levels = {v.strip() for v in match[1].split(",")}
        if not levels <= {"control", "treated"}:
            return np.nan
        count = int(match[2]) if match[2] else int(absent)
        accounted += count
        if wanted <= levels:
            matching += count
    return matching / total if accounted == absent else np.nan


def _structural_evidence(truth: pd.DataFrame, path: Path | None, *, mi: bool = False) -> pd.DataFrame:
    """Read observed zero diagnostics, preserving unassessed features and groups."""
    out = pd.DataFrame(index=truth.index)
    out["table_nonzero_in_absent"] = pd.Series(pd.NA, index=truth.index, dtype="boolean")
    out["flagged_struc_zero"] = pd.Series(pd.NA, index=truth.index, dtype="boolean")
    out["sz_frac_fits_absent"] = np.nan
    if path is None or not path.exists():
        return out
    sz = _read_sz_table(path).set_index("feature_id").reindex(truth["feature_id"])
    sz.index = truth.index
    if mi:
        for col in ("n_fits", "n_fits_absent"):
            if col in sz:
                sz[col] = pd.to_numeric(sz[col], errors="coerce")
        if "n_fits_flagged_by_ancombc2" in sz and "n_fits" in sz:
            flags = pd.to_numeric(sz["n_fits_flagged_by_ancombc2"], errors="coerce").astype("Float64")
            total = pd.to_numeric(sz["n_fits"], errors="coerce")
            out["flagged_struc_zero"] = (flags > 0).where((total > 0) & flags.between(0, total))
        for i, row in sz.iterrows():
            wanted = {level for level in ("control", "treated") if truth.at[i, f"absent_{level}"]}
            fraction = _mi_absent_fraction(row, wanted)
            if pd.notna(fraction):
                out.at[i, "sz_frac_fits_absent"] = fraction
                out.at[i, "table_nonzero_in_absent"] = fraction < 1.0
    else:
        if "flagged_by_ancombc2" in sz:
            out["flagged_struc_zero"] = _bool_series(sz["flagged_by_ancombc2"])
        leakage = pd.Series(False, index=truth.index, dtype="boolean")
        for level in ("control", "treated"):
            col = f"present_samples (group = {level})"
            present = pd.to_numeric(sz.reindex(columns=[col])[col], errors="coerce").astype("Float64")
            leakage |= truth[f"absent_{level}"] & (present > 0)
        out["table_nonzero_in_absent"] = leakage.where(truth["is_true_zero"])
    return out


def _extract_ancombc2_method(
    truth: pd.DataFrame,
    res_path: Path,
    sz_path: Path | None,
    method: str,
    term: str = "grouptreated",
) -> pd.DataFrame:
    df = truth.copy()
    df["method"] = method
    res = da.read_results(res_path)
    merged = truth[["feature_id"]].merge(res, how="left", on="feature_id", validate="1:1")

    for col in ("lfc", "se", "p", "q", "df", "fmi", "n_fits"):
        k = f"{col}_{term}"
        df[col] = pd.to_numeric(merged[k], errors="coerce") if k in merged.columns else np.nan
    for col in ("diff", "diff_robust"):
        k = f"{col}_{term}"
        df[col] = _bool_series(merged.reindex(columns=[k])[k])

    df["called"] = df["q"].notna() & (df["q"] < 0.05)
    df["robust_called"] = df["diff_robust"] & df["called"]
    df["raw_p_lt05"] = df["p"].notna() & (df["p"] < 0.05)
    df["unique_zero_in_group"] = pd.Series(pd.NA, index=df.index, dtype="boolean")
    evidence = _structural_evidence(truth, sz_path, mi=method.startswith("em_mi"))
    df[evidence.columns] = evidence

    crit = (
        np.array([t_critical(d) for d in df["df"]], dtype=float)
        if method.startswith("em_mi")
        else np.full(len(df), Z_975, dtype=float)
    )
    df["halfwidth"] = crit * df["se"]
    return df


def _extract_robustness_methods(
    truth: pd.DataFrame,
    rob_dir: Path,
    primary_sz_path: Path | None,
    term: str = "grouptreated",
) -> list[pd.DataFrame]:
    summ = da.read_results(rob_dir / "robustness_summary.tsv")
    summ = summ[summ["term"].astype(str) == term]
    concord = da.read_results(rob_dir / "cross_method_concordance.tsv")
    concord = concord[concord["term"].astype(str) == term]
    prim_path = rob_dir / "fits" / "ancombc2__primary" / "results.tsv"
    if prim_path.exists():
        prim_anc = da.read_results(prim_path)
        prim_anc = prim_anc[prim_anc["term"].astype(str) == term]
    else:
        prim_anc = pd.DataFrame(columns=["feature_id", "term", "effect", "se", "p", "q"])

    m_s = truth[["feature_id"]].merge(summ, how="left", on="feature_id", validate="1:1")
    m_c = truth[["feature_id"]].merge(concord, how="left", on="feature_id", validate="1:1")
    m_a = truth[["feature_id"]].merge(prim_anc, how="left", on="feature_id", validate="1:1")

    evidence = _structural_evidence(truth, primary_sz_path)
    uz_flag = _bool_series(m_s.reindex(columns=["unique_zero_in_group"])["unique_zero_in_group"])
    n_sig = pd.to_numeric(m_c.get("n_methods_significant"), errors="coerce").fillna(0)
    agree = m_c.get("concordance", pd.Series("none", index=truth.index)).astype(str)
    concordant = (n_sig >= 2) & (~agree.eq("conflicting_direction"))
    conclusion = m_s.get("conclusion", pd.Series("not_significant", index=truth.index)).astype(str)

    out_frames = []
    for method_name, called_series in (
        ("robustness_guarded", conclusion.eq("high_confidence")),
        ("robustness_concordant_unguarded", concordant),
    ):
        df = truth.copy()
        df["method"] = method_name
        df["lfc"] = pd.to_numeric(m_a.get("effect"), errors="coerce")
        df["se"] = pd.to_numeric(m_a.get("se"), errors="coerce")
        df["p"] = pd.to_numeric(m_a.get("p"), errors="coerce")
        df["q"] = pd.to_numeric(m_a.get("q"), errors="coerce")
        df["df"] = np.inf
        df["fmi"] = np.nan
        df["n_fits"] = np.nan
        df["diff"] = called_series
        df["diff_robust"] = called_series
        df["called"] = called_series
        df["robust_called"] = called_series
        df["raw_p_lt05"] = df["p"].notna() & (df["p"] < 0.05)
        df["unique_zero_in_group"] = uz_flag
        df[evidence.columns] = evidence
        df["halfwidth"] = Z_975 * df["se"]
        df["rob_n_methods_sig"] = n_sig
        df["rob_concordant_sig"] = concordant
        df["rob_conclusion"] = conclusion
        out_frames.append(df)
    return out_frames


def _finalize_metrics(df: pd.DataFrame, dataset_name: str, ambig_label: str) -> pd.DataFrame:
    df = df.copy()
    df["dataset"] = dataset_name
    df["ambig_label"] = ambig_label
    true_null_present = (df["true_lfc"] == 0.0) & (~df["is_true_zero"])
    vals = df.loc[true_null_present & df["lfc"].notna(), "lfc"]
    offset = float(vals.median()) if len(vals) else 0.0
    df["offset"] = offset
    df["lfc_centered"] = df["lfc"] - offset
    finite_truth = ~df["is_true_zero"] & df["true_lfc"].notna()
    df["error"] = np.where(finite_truth, df["lfc_centered"] - df["true_lfc"], np.nan)
    lfc_num = pd.to_numeric(df["lfc"], errors="coerce")
    se_num = pd.to_numeric(df["se"], errors="coerce")
    hw_num = pd.to_numeric(df["halfwidth"], errors="coerce")
    finite_est = np.isfinite(lfc_num) & np.isfinite(se_num) & (se_num > 0) & np.isfinite(hw_num)
    df["estimable"] = np.where(finite_truth, finite_est.astype(float), np.nan)
    valid_ci = finite_est & np.isfinite(pd.to_numeric(df["lfc_centered"], errors="coerce")) & finite_truth
    df["covered_centered"] = np.where(valid_ci, (df["lfc_centered"] - df["true_lfc"]).abs() <= df["halfwidth"], np.nan)
    df["covered_raw"] = np.where(valid_ci, (df["lfc"] - df["true_lfc"]).abs() <= df["halfwidth"], np.nan)
    df["ci_width"] = np.where(valid_ci, 2.0 * df["halfwidth"], np.nan)
    # Sister-direction signed error on unchanged sisters of changed species
    sdir = np.sign(df["changed_sister_lfc"])
    df["sister_dir_error"] = np.where(
        df["is_unchanged_sister"] & df["changed_sister_lfc"].notna() & df["lfc_centered"].notna(),
        sdir * df["lfc_centered"],
        np.nan,
    )
    return df


def _verify_da_folder(da_dir: Path, candidate_files: list[Path], what: str) -> None:
    if not da_dir.is_dir() or not manifest.is_generated(da_dir):
        return
    rels = [p.relative_to(da_dir).as_posix() for p in candidate_files if p.exists()]
    manifest.verify(da_dir, required=rels, what=what)


def extract_dataset(folder: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Extract primary method rows and optional sensitivity rows for one completed dataset folder."""
    run_meta = json.loads((folder / "run.json").read_text())
    if run_meta.get("status") != "ok":
        return pd.DataFrame(), pd.DataFrame()
    truth = pd.read_csv(folder / "truth.tsv", sep="\t")
    ambig = run_meta.get("ambig_prob")
    ambig_label = "gradient" if ambig is None else f"{float(ambig):.2f}"

    methods = set(run_meta["methods"]) if "methods" in run_meta else None
    if methods is not None and "em_mi" in methods:
        methods.add("em_expected")  # the DA producer writes both fits

    frames = []
    mapping = [
        ("lca", folder / "da_lca/ancombc2_results.tsv", folder / "da_lca/structural_zeros.tsv"),
        ("even_split", folder / "da_even_split/ancombc2_results.tsv", folder / "da_even_split/structural_zeros.tsv"),
        ("bracken_style", folder / "da_bracken_style/ancombc2_results.tsv", folder / "da_bracken_style/structural_zeros.tsv"),
        ("em_expected", folder / "da_em/ancombc2_results.tsv", folder / "da_em/structural_zeros.tsv"),
        ("em_mi", folder / "da_em/mi_results.tsv", folder / "da_em/mi_structural_zeros.tsv"),
    ]
    for method, rpath, szpath in mapping:
        if methods is None or method in methods:
            _verify_da_folder(
                rpath.parent,
                [rpath, *([szpath] if szpath is not None else [])],
                f"{method} DA outputs",
            )
            if rpath.exists():
                frames.append(_finalize_metrics(_extract_ancombc2_method(truth, rpath, szpath, method), folder.name, ambig_label))

    rob_dir = folder / "da_robustness"
    if methods is None or "robustness_guarded" in methods:
        sz_path = rob_dir / "fits/ancombc2__primary/structural_zeros.tsv"
        _verify_da_folder(
            rob_dir,
            [
                rob_dir / "robustness_summary.tsv",
                rob_dir / "cross_method_concordance.tsv",
                rob_dir / "fits/ancombc2__primary/results.tsv",
                sz_path,
            ],
            "da-robustness outputs",
        )
        if (rob_dir / "robustness_summary.tsv").exists():
            for rdf in _extract_robustness_methods(truth, rob_dir, sz_path):
                frames.append(_finalize_metrics(rdf, folder.name, ambig_label))

    sens_frames = []
    # Include primary em_mi as a sensitivity point too if present
    if (methods is None or "em_mi" in methods) and (folder / "da_em/mi_results.tsv").exists():
        base_mi = _finalize_metrics(
            _extract_ancombc2_method(truth, folder / "da_em/mi_results.tsv", folder / "da_em/mi_structural_zeros.tsv", "em_mi"),
            folder.name, ambig_label,
        )
        base_mi["mi_m"] = int(run_meta.get("imputations", 10))
        base_mi["mi_prior"] = float(run_meta.get("prior", 0.5))
        sens_frames.append(base_mi)
    for sens_rec in run_meta.get("sensitivity", []):
        tag = sens_rec["tag"]
        da_sub = folder / "sensitivity" / tag / "da_em"
        _verify_da_folder(
            da_sub,
            [da_sub / "mi_results.tsv", da_sub / "mi_structural_zeros.tsv"],
            f"sensitivity {tag} DA outputs",
        )
        if (da_sub / "mi_results.tsv").exists():
            sdf = _finalize_metrics(
                _extract_ancombc2_method(truth, da_sub / "mi_results.tsv", da_sub / "mi_structural_zeros.tsv", "em_mi"),
                folder.name, ambig_label,
            )
            sdf["mi_m"] = int(sens_rec["imputations"])
            sdf["mi_prior"] = float(sens_rec["prior"])
            sens_frames.append(sdf)

    primary_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    sens_df = pd.concat(sens_frames, ignore_index=True) if sens_frames else pd.DataFrame()
    return primary_df, sens_df


def dataset_level_metrics(df: pd.DataFrame) -> pd.DataFrame:
    """Compute per-dataset metrics for each (dataset, regime, depth, ambig_label, method)."""
    rows = []
    group_cols = ["dataset", "regime", "depth", "ambig_label", "method"]
    for keys, x in df.groupby(group_cols, sort=False):
        ds, reg, depth, amb_lab, method = keys
        is_sz = x["is_true_zero"].astype(bool)
        is_chg = x["is_changed"].astype(bool)
        is_usis = x["is_unchanged_sister"].astype(bool)
        is_usis_chg = is_usis & x["shares_with_changed"].astype(bool)
        is_usis_sz = is_usis & x["shares_with_true_zero"].astype(bool)
        is_uniq_null = (~is_sz) & (~is_chg) & (~is_usis)
        is_null_present = (~is_sz) & (~is_chg)
        absent_both = x["absent_control"] & x["absent_treated"]
        is_false_any = absent_both | is_null_present

        called = x["called"].astype(bool)
        robust_called = x["robust_called"].astype("boolean")
        raw_sig = x["raw_p_lt05"].astype(bool)
        n_total_called = int(called.sum())

        def _mean(mask: pd.Series, col: str) -> float:
            sub = x.loc[mask, col].dropna()
            return float(sub.mean()) if len(sub) else float("nan")

        def _rate(mask: pd.Series, indicator: pd.Series) -> float:
            observed = indicator[mask].dropna()
            return float(observed.mean()) if len(observed) else float("nan")

        n_sz = int(is_sz.sum())
        sz_calls = int((called & is_sz).sum())
        null_calls = int((called & is_null_present).sum())
        false_calls = int((called & is_false_any).sum())
        sz_share = (sz_calls / n_total_called if n_total_called else 0.0) if n_sz else np.nan
        chg_err = x.loc[is_chg, "error"].dropna()
        chg_df = x.loc[is_chg, "df"].dropna()
        all_fmi = x["fmi"].dropna()

        rows.append({
            "dataset": ds,
            "regime": reg,
            "depth": int(depth),
            "ambig_label": amb_lab,
            "method": method,
            "n_species": len(x),
            "n_sz": n_sz,
            "n_changed": int(is_chg.sum()),
            "n_unchanged_sister": int(is_usis.sum()),
            "n_null_present": int(is_null_present.sum()),
            "total_called": n_total_called,
            # Question 1: True-zero false discovery & zero-breaking
            "sz_call_rate": _rate(is_sz, called),
            "sz_false_call_rate": _rate(is_sz, called),  # historical column name
            "n_sz_table_assessed": int(x.loc[is_sz, "table_nonzero_in_absent"].notna().sum()),
            "n_sz_flags_assessed": int(x.loc[is_sz, "flagged_struc_zero"].notna().sum()),
            "sz_any_call": int(sz_calls > 0) if n_sz > 0 else np.nan,
            "sz_share_of_calls": sz_share,
            "sz_fdr": sz_share,  # historical label; not ordinary DA FDR
            "sz_nonzero_table_rate": _rate(is_sz, x["table_nonzero_in_absent"]),
            "sz_flagged_rate": _rate(is_sz, x["flagged_struc_zero"]),
            "sz_unique_zero_demoted_rate": _rate(is_sz & x["unique_zero_in_group"].notna(),
                                                x["unique_zero_in_group"] & ~called),
            # Question 2: Unchanged-sister & global-null false signals
            "unchanged_sister_raw_fpr": _rate(is_usis, raw_sig),
            "unchanged_sister_bh_fpr": _rate(is_usis, called),
            "unchanged_sister_of_changed_fpr": _rate(is_usis_chg, called),
            "unchanged_sister_of_sz_fpr": _rate(is_usis_sz, called),
            "unchanged_unique_fpr": _rate(is_uniq_null, called),
            "present_null_raw_fpr": _rate(is_null_present, raw_sig),
            "present_null_bh_fpr": _rate(is_null_present, called),
            "global_null_raw_fpr": _rate(is_false_any, raw_sig) if reg == "global_null" else float("nan"),
            "global_null_fpr": _rate(is_false_any, called) if reg == "global_null" else float("nan"),
            "present_null_fdr": (null_calls / n_total_called) if n_total_called > 0 else 0.0,
            "alt_fdr": (false_calls / n_total_called) if n_total_called > 0 else 0.0,
            "any_null_call": int(false_calls > 0),
            "sister_direction_error": _mean(is_usis_chg, "sister_dir_error"),
            "unchanged_cov_centered": _mean(is_null_present, "covered_centered"),
            "unchanged_cov_raw": _mean(is_null_present, "covered_raw"),
            # Question 3: True-change power, bias, RMSE, coverage, FMI, df
            "power": _rate(is_chg, called),
            "robust_power": _rate(is_chg, robust_called),
            "power_ambig": _rate(is_chg & (x["prob_ambig"] > 0), called),
            "power_unique": _rate(is_chg & (x["prob_ambig"] == 0), called),
            "changed_bias": _mean(is_chg, "error"),
            "changed_mse": float((chg_err ** 2).mean()) if len(chg_err) else float("nan"),
            "changed_estimable_rate": _rate(is_chg, x["estimable"]),
            "finite_estimable_rate": _rate(~is_sz, x["estimable"]),
            "changed_cov_centered": _mean(is_chg, "covered_centered"),
            "changed_cov_raw": _mean(is_chg, "covered_raw"),
            "changed_ci_width": _mean(is_chg, "ci_width"),
            "changed_fmi": _mean(is_chg, "fmi"),
            "changed_df_median": float(chg_df.median()) if len(chg_df) else float("nan"),
            "all_fmi_mean": float(all_fmi.mean()) if len(all_fmi) else float("nan"),
        })
    return pd.DataFrame(rows)


def summarize_datasets(ds_df: pd.DataFrame, extra_keys: list[str] | None = None) -> pd.DataFrame:
    """Aggregate dataset-level metrics with Monte Carlo SE and Wilson intervals."""
    keys = ["regime", "depth", "ambig_label", *(extra_keys or []), "method"]
    rows = []
    metric_cols = [
        "sz_call_rate", "sz_false_call_rate", "sz_share_of_calls", "sz_fdr", "sz_nonzero_table_rate", "sz_flagged_rate", "sz_unique_zero_demoted_rate",
        "unchanged_sister_raw_fpr", "unchanged_sister_bh_fpr", "unchanged_sister_of_changed_fpr",
        "unchanged_sister_of_sz_fpr", "unchanged_unique_fpr", "present_null_raw_fpr", "present_null_bh_fpr",
        "global_null_raw_fpr", "global_null_fpr",
        "present_null_fdr", "alt_fdr", "sister_direction_error", "unchanged_cov_centered", "unchanged_cov_raw",
        "power", "robust_power", "power_ambig", "power_unique", "changed_bias",
        "changed_estimable_rate", "finite_estimable_rate", "changed_cov_centered",
        "changed_cov_raw", "changed_ci_width", "changed_fmi", "changed_df_median", "all_fmi_mean",
    ]
    for grp_vals, g in ds_df.groupby(keys, sort=False):
        row = dict(zip(keys, grp_vals))
        row["datasets"] = len(g)
        for col in metric_cols:
            vals = g[col].dropna()
            row[col] = float(vals.mean()) if len(vals) else float("nan")
            row[f"{col}_mcse"] = float(vals.sem()) if len(vals) > 1 else float("nan")
        mse_vals = g["changed_mse"].dropna()
        row["changed_rmse"] = float(math.sqrt(mse_vals.mean())) if len(mse_vals) else float("nan")

        sz_any = g["sz_any_call"].dropna()
        if len(sz_any):
            k_sz, n_sz = int(sz_any.sum()), int(len(sz_any))
            lo, hi = wilson_ci(k_sz, n_sz)
            row["sz_any_dataset_rate"] = k_sz / n_sz
            row["sz_any_wilson_lo"] = lo
            row["sz_any_wilson_hi"] = hi
        else:
            row["sz_any_dataset_rate"] = float("nan")
            row["sz_any_wilson_lo"] = float("nan")
            row["sz_any_wilson_hi"] = float("nan")

        k_any, n_any = int(g["any_null_call"].sum()), int(len(g))
        lo_a, hi_a = wilson_ci(k_any, n_any)
        row["any_null_dataset_rate"] = k_any / n_any
        row["any_null_wilson_lo"] = lo_a
        row["any_null_wilson_hi"] = hi_a
        rows.append(row)
    return pd.DataFrame(rows)


def summarize_by_ambiguity(per_species: pd.DataFrame) -> pd.DataFrame:
    """Stratified metrics across ambiguity level and equivalence-class topology (crossing_quartet vs laminar_pair)."""
    rows = []
    keys = ["dataset", "regime", "depth", "component_ambig", "class_type", "method"]
    for kvals, g in per_species.groupby(keys, sort=False):
        ds, reg, depth, camb, ctype, method = kvals
        is_sz = g["is_true_zero"].astype(bool)
        is_chg = g["is_changed"].astype(bool)
        is_usis = g["is_unchanged_sister"].astype(bool)
        called = g["called"].astype(bool)
        zero_leak = g.loc[is_sz, "table_nonzero_in_absent"].dropna()
        zero_guard = g.loc[is_sz, "unique_zero_in_group"].dropna()
        demoted = zero_guard & ~called.loc[zero_guard.index]
        rows.append({
            "dataset": ds,
            "regime": reg,
            "depth": int(depth),
            "component_ambig": float(camb),
            "class_type": ctype,
            "method": method,
            "sz_call_rate": float(called[is_sz].mean()) if is_sz.any() else np.nan,
            "sz_false_call_rate": float(called[is_sz].mean()) if is_sz.any() else np.nan,
            "sz_nonzero_table_rate": float(zero_leak.mean()) if len(zero_leak) else np.nan,
            "sz_unique_zero_demoted_rate": float(demoted.mean()) if len(demoted) else np.nan,
            "unchanged_sister_bh_fpr": float(called[is_usis].mean()) if is_usis.any() else np.nan,
            "power": float(called[is_chg].mean()) if is_chg.any() else np.nan,
            "changed_estimable_rate": float(g.loc[is_chg, "estimable"].dropna().mean()) if (is_chg & g["estimable"].notna()).any() else np.nan,
            "changed_cov_centered": float(g.loc[is_chg, "covered_centered"].dropna().mean()) if (is_chg & g["covered_centered"].notna()).any() else np.nan,
        })
    ds_amb = pd.DataFrame(rows)
    if ds_amb.empty:
        return ds_amb
    out_rows = []
    agg_keys = ["regime", "depth", "component_ambig", "class_type", "method"]
    for kvals, g in ds_amb.groupby(agg_keys, sort=False):
        r = dict(zip(agg_keys, kvals))
        r["datasets"] = len(g)
        for col in (
            "sz_call_rate", "sz_false_call_rate", "sz_nonzero_table_rate", "sz_unique_zero_demoted_rate",
            "unchanged_sister_bh_fpr", "power", "changed_estimable_rate", "changed_cov_centered",
        ):
            v = g[col].dropna()
            r[col] = float(v.mean()) if len(v) else np.nan
            r[f"{col}_mcse"] = float(v.sem()) if len(v) > 1 else np.nan
        out_rows.append(r)
    return pd.DataFrame(out_rows)


def evaluate_directory(sim_dir: Path, outdir: Path | None = None) -> dict[str, pd.DataFrame]:
    """Scan `<sim_dir>/runs/*` and write evaluation TSVs into `outdir` (default `sim_dir/eval`)."""
    runs_dir = sim_dir / "runs"
    if not runs_dir.is_dir():
        raise FileNotFoundError(f"No runs/ directory found in {sim_dir}")
    outdir = outdir or (sim_dir / "eval")
    outdir.mkdir(parents=True, exist_ok=True)

    prim_parts, sens_parts = [], []
    for folder in sorted(p for p in runs_dir.iterdir() if p.is_dir() and (p / "run.json").exists()):
        p_df, s_df = extract_dataset(folder)
        if not p_df.empty:
            prim_parts.append(p_df)
        if not s_df.empty:
            sens_parts.append(s_df)

    if not prim_parts:
        raise ValueError(f"No completed datasets found under {runs_dir}")

    per_species = pd.concat(prim_parts, ignore_index=True)
    ds_metrics = dataset_level_metrics(per_species)
    summary = summarize_datasets(ds_metrics)
    by_ambig = summarize_by_ambiguity(per_species)

    allowed_names = {
        "per_species_results.tsv",
        "per_dataset_metrics.tsv",
        "summary_by_regime.tsv",
        "summary_by_ambiguity.tsv",
        "sensitivity_summary.tsv",
    }
    had_sens_file = (outdir / "sensitivity_summary.tsv").is_file()
    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "evaluate-sim")
    written_names = [
        "per_species_results.tsv",
        "per_dataset_metrics.tsv",
        "summary_by_regime.tsv",
        "summary_by_ambiguity.tsv",
    ]
    with staged(outdir / "per_species_results.tsv") as tmp:
        per_species.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(outdir / "per_dataset_metrics.tsv") as tmp:
        ds_metrics.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(outdir / "summary_by_regime.tsv") as tmp:
        summary.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(outdir / "summary_by_ambiguity.tsv") as tmp:
        by_ambig.to_csv(tmp, sep="\t", index=False, na_rep="NA")

    outputs = {
        "per_species": per_species,
        "per_dataset": ds_metrics,
        "summary_by_regime": summary,
        "summary_by_ambiguity": by_ambig,
    }

    if sens_parts:
        sens_all = pd.concat(sens_parts, ignore_index=True)
        sens_ds_rows = []
        for (m_val, p_val), sub in sens_all.groupby(["mi_m", "mi_prior"]):
            d = dataset_level_metrics(sub)
            d["mi_m"] = int(m_val)
            d["mi_prior"] = float(p_val)
            sens_ds_rows.append(d)
        sens_ds = pd.concat(sens_ds_rows, ignore_index=True)
        sens_summary = summarize_datasets(sens_ds, extra_keys=["mi_m", "mi_prior"])
        with staged(outdir / "sensitivity_summary.tsv") as tmp:
            sens_summary.to_csv(tmp, sep="\t", index=False, na_rep="NA")
        written_names.append("sensitivity_summary.tsv")
        outputs["sensitivity_summary"] = sens_summary
    elif had_sens_file or "sensitivity_summary.tsv" in previous:
        # Re-evaluating in place must not serve sensitivity rows from an older run.
        with staged(outdir / "sensitivity_summary.tsv") as tmp:
            pd.DataFrame(columns=["mi_m", "mi_prior", *summary.columns]).to_csv(
                tmp, sep="\t", index=False)
        written_names.append("sensitivity_summary.tsv")

    manifest.remove_stale(outdir, previous, written_names, allowed_names=allowed_names)
    manifest.seal(outdir, written_names, {"step": "evaluate-sim"})

    return outputs


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Evaluate structural-zero & low-depth simulation runs.")
    p.add_argument("sim_dir", type=Path, help="Simulation output directory containing runs/")
    p.add_argument("-o", "--outdir", type=Path, default=None, help="Output folder for TSVs (default: <sim_dir>/eval)")
    args = p.parse_args(argv)
    out = evaluate_directory(args.sim_dir, args.outdir)
    summ = out["summary_by_regime"]
    cols = [
        "regime", "depth", "ambig_label", "method", "datasets",
        "sz_false_call_rate", "sz_nonzero_table_rate",
        "unchanged_sister_bh_fpr", "power", "changed_cov_centered", "changed_rmse",
    ]
    print(summ[cols].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
