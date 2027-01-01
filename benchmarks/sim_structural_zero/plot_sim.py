"""Generate summary figures for the structural-zero and low-depth simulation suite.

Figures produced in `<eval_dir>/figures/` (both PNG 300 dpi and PDF):
  1. fig1_sz_leakage_vs_ambiguity.(png|pdf): DA call rate on true zeros and zero-breaking rate across
     sister ambiguity levels (0.10-0.70) and class topologies (crossing quartet vs laminar pair).
  2. fig2_fdr_fpr_vs_power_depth.(png|pdf): True-change power, unchanged-sister false signal rate,
     and FDR vs Power trade-off across depths (5k, 20k, 200k) and ambiguity levels.
  3. fig3_ci_coverage_and_bias.(png|pdf): 95% CI coverage calibration (centered & raw), changed-taxon
     RMSE, and sister-direction error across methods and regimes.
  4. fig4_mi_sensitivity.(png|pdf): Sensitivity sweep over M (imputations) and Dirichlet prior (when present).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

METHOD_META = {
    "lca": ("LCA", "#56B4E9", "o", "-"),
    "even_split": ("Even split", "#E69F00", "s", "-"),
    "bracken_style": ("Bracken-style", "#CC79A7", "^", "-"),
    "em_expected": ("EM expected", "#D55E00", "D", "-"),
    "em_mi": ("EM + MI", "#0072B2", "v", "-"),
    "robustness_concordant_unguarded": ("Concordant (unguarded)", "#7F7F7F", "x", "--"),
    "robustness_guarded": ("Robustness guarded", "#009E73", "P", "-"),
}


def _ordered_methods(present: list[str]) -> list[str]:
    order = [m for m in METHOD_META if m in present]
    extra = [m for m in present if m not in METHOD_META]
    return order + sorted(extra)


def _label(m: str) -> str:
    return METHOD_META[m][0] if m in METHOD_META else m


def _style(m: str) -> tuple[str, str, str]:
    if m in METHOD_META:
        _, col, mk, ls = METHOD_META[m]
        return col, mk, ls
    return "#333333", "o", "-"


def _save(fig: plt.Figure, outdir: Path, stem: str) -> list[Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in ("png", "pdf"):
        p = outdir / f"{stem}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight")
        paths.append(p)
    plt.close(fig)
    return paths


def _clean_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.4)


def plot_sz_leakage(by_ambig: pd.DataFrame, outdir: Path) -> list[Path]:
    sub = by_ambig[by_ambig["regime"] == "sz_leakage"]
    if sub.empty:
        return []
    depths = sorted(sub["depth"].unique())
    depth = depths[0]
    sub = sub[sub["depth"] == depth]
    topologies = [t for t in ("crossing_quartet", "laminar_pair") if t in sub["class_type"].unique()]
    if not topologies:
        return []

    methods = _ordered_methods(list(sub["method"].unique()))
    fig, axes = plt.subplots(
        2, len(topologies), figsize=(5.2 * len(topologies), 6.8), sharex=True, squeeze=False,
    )
    for c_idx, topo in enumerate(topologies):
        tsub = sub[sub["class_type"] == topo]
        ax_call = axes[0, c_idx]
        ax_leak = axes[1, c_idx]
        for m in methods:
            msub = tsub[tsub["method"] == m].sort_values("component_ambig")
            if msub.empty:
                continue
            col, mk, ls = _style(m)
            x = msub["component_ambig"].to_numpy(dtype=float) * 100.0
            y1 = msub["sz_false_call_rate"].to_numpy(dtype=float) * 100.0
            e1 = msub["sz_false_call_rate_mcse"].to_numpy(dtype=float) * 100.0
            y2 = msub["sz_nonzero_table_rate"].to_numpy(dtype=float) * 100.0
            ax_call.plot(x, y1, label=_label(m), color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5)
            known = np.isfinite(e1)
            if known.any():
                ax_call.errorbar(x[known], y1[known], yerr=e1[known], color=col, fmt="none", capsize=2)
            ax_leak.plot(x, y2, label=_label(m), color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5)
        ax_call.set_title(f"{topo.replace('_', ' ').title()} (depth {depth:,})", fontsize=10, fontweight="bold")
        ax_call.set_ylabel("DA call rate on true zeros (%)")
        ax_call.set_ylim(-3, 105)
        ax_leak.set_ylabel("Zero-breaking rate in absent group (%)")
        ax_leak.set_xlabel("Sister ambiguous-read probability (%)")
        ax_leak.set_ylim(-3, 105)
        _clean_ax(ax_call)
        _clean_ax(ax_leak)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.03), ncol=min(4, len(labels)), frameon=False, fontsize=8.5)
    fig.suptitle("Regime 1 (sz_leakage): Structural-Zero Leakage and DA Calls", y=1.08, fontsize=11, fontweight="bold")
    fig.tight_layout()
    return _save(fig, outdir, "fig1_sz_leakage_vs_ambiguity")


def plot_fdr_vs_power(summary: pd.DataFrame, outdir: Path) -> list[Path]:
    sub = summary[summary["regime"].isin(["low_depth", "sz_leakage"])]
    if sub.empty:
        return []
    low = summary[summary["regime"] == "low_depth"].copy()
    target = low if not low.empty else sub.copy()
    methods = _ordered_methods(list(target["method"].unique()))
    depths = sorted(target["depth"].unique())
    ambs = sorted(target["ambig_label"].unique())

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    # Panel A: Power across depth (averaged over ambiguity levels)
    ax = axes[0]
    for m in methods:
        msub = target[target["method"] == m].groupby("depth", as_index=False)[["power", "power_mcse"]].mean().sort_values("depth")
        if msub.empty:
            continue
        col, mk, ls = _style(m)
        x = np.arange(len(depths))
        y = [float(msub.loc[msub["depth"] == d, "power"].iloc[0]) * 100.0 if d in set(msub["depth"]) else np.nan for d in depths]
        ax.plot(x, y, label=_label(m), color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5)
    ax.set_xticks(range(len(depths)), [f"{d:,}" for d in depths])
    ax.set_xlabel("Sequencing depth (reads / sample)")
    ax.set_ylabel("True-change power (%)")
    ax.set_title("A. Power vs Sequencing Depth", fontweight="bold", fontsize=10)
    ax.set_ylim(-3, 105)
    _clean_ax(ax)

    # Panel B: Unchanged-sister BH FPR across ambiguity or depth
    ax = axes[1]
    if len(ambs) > 1:
        x_vals = ambs
        xlabel = "Ambiguity probability"
        grp_col = "ambig_label"
    else:
        x_vals = [f"{d:,}" for d in depths]
        xlabel = "Sequencing depth (reads / sample)"
        grp_col = "depth"
    for m in methods:
        col, mk, ls = _style(m)
        if grp_col == "ambig_label":
            msub = target[target["method"] == m].groupby("ambig_label", as_index=False)["unchanged_sister_bh_fpr"].mean()
            y = [float(msub.loc[msub["ambig_label"] == a, "unchanged_sister_bh_fpr"].iloc[0]) * 100.0 if a in set(msub["ambig_label"]) else np.nan for a in ambs]
        else:
            msub = target[target["method"] == m].groupby("depth", as_index=False)["unchanged_sister_bh_fpr"].mean()
            y = [float(msub.loc[msub["depth"] == d, "unchanged_sister_bh_fpr"].iloc[0]) * 100.0 if d in set(msub["depth"]) else np.nan for d in depths]
        ax.plot(range(len(x_vals)), y, label=_label(m), color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5)
    ax.axhline(5.0, color="#666666", linestyle=":", linewidth=1.1, label="5% reference")
    ax.set_xticks(range(len(x_vals)), x_vals)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Unchanged-sister false signal rate (%)")
    ax.set_title("B. Unchanged-Sister False Signal Rate", fontweight="bold", fontsize=10)
    _clean_ax(ax)

    # Panel C: Trade-off Alt FDR vs Power across all points
    ax = axes[2]
    for m in methods:
        msub = sub[sub["method"] == m]
        if msub.empty:
            continue
        col, mk, _ = _style(m)
        ax.scatter(
            msub["alt_fdr"].to_numpy(dtype=float) * 100.0,
            msub["power"].to_numpy(dtype=float) * 100.0,
            label=_label(m), color=col, marker=mk, s=55, alpha=0.88,
        )
    ax.axvline(5.0, color="#666666", linestyle=":", linewidth=1.1)
    ax.set_xlabel("Empirical alternative FDR (%)")
    ax.set_ylabel("True-change power (%)")
    ax.set_title("C. Empirical FDR vs Power Trade-off", fontweight="bold", fontsize=10)
    ax.set_ylim(-3, 105)
    _clean_ax(ax)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.07), ncol=min(4, len(labels)), frameon=False, fontsize=8.5)
    fig.tight_layout()
    return _save(fig, outdir, "fig2_fdr_fpr_vs_power_depth")


def plot_coverage_and_bias(summary: pd.DataFrame, outdir: Path) -> list[Path]:
    cov_methods = [m for m in _ordered_methods(list(summary["method"].unique()))
                   if m not in ("robustness_concordant_unguarded",)]
    sub = summary[summary["method"].isin(cov_methods)].copy()
    if sub.empty:
        return []
    agg = sub.groupby(["regime", "method"], as_index=False)[[
        "changed_cov_centered", "changed_cov_raw", "unchanged_cov_centered",
        "changed_rmse", "sister_direction_error",
    ]].mean()

    regimes = [r for r in ("sz_leakage", "low_depth", "global_null") if r in agg["regime"].unique()]
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    # Panel A: 95% CI coverage on changed taxa (centered vs raw)
    ax = axes[0]
    alt_regs = [r for r in regimes if r != "global_null"]
    if alt_regs:
        alt_agg = agg[agg["regime"].isin(alt_regs)].groupby("method", as_index=False)[["changed_cov_centered", "changed_cov_raw"]].mean()
        ms = [m for m in cov_methods if m in set(alt_agg["method"])]
        x = np.arange(len(ms))
        w = 0.36
        yc = [float(alt_agg.loc[alt_agg["method"] == m, "changed_cov_centered"].iloc[0]) * 100.0 for m in ms]
        yr = [float(alt_agg.loc[alt_agg["method"] == m, "changed_cov_raw"].iloc[0]) * 100.0 for m in ms]
        cols = [_style(m)[0] for m in ms]
        ax.bar(x - w / 2, yc, width=w, color=cols, alpha=0.9, label="Centered")
        ax.bar(x + w / 2, yr, width=w, color=cols, alpha=0.45, hatch="//", edgecolor="#222222", label="Raw")
        ax.axhline(95.0, color="#222222", linestyle="--", linewidth=1.2, label="Nominal 95%")
        ax.set_xticks(x, [_label(m) for m in ms], rotation=28, ha="right", fontsize=8)
        ax.set_ylim(0, 118)
        ax.legend(loc="upper center", ncol=3, frameon=False, fontsize=7.8)
    ax.set_ylabel("95% CI coverage (%)")
    ax.set_title("A. Changed-Taxon 95% CI Coverage", fontweight="bold", fontsize=10)
    _clean_ax(ax)

    # Panel B: Changed-taxon RMSE
    ax = axes[1]
    if alt_regs:
        rmse_agg = agg[agg["regime"].isin(alt_regs)].groupby("method", as_index=False)["changed_rmse"].mean()
        ms = [m for m in cov_methods if m in set(rmse_agg["method"])]
        x = np.arange(len(ms))
        y = [float(rmse_agg.loc[rmse_agg["method"] == m, "changed_rmse"].iloc[0]) for m in ms]
        cols = [_style(m)[0] for m in ms]
        ax.bar(x, y, color=cols, alpha=0.9)
        ax.set_xticks(x, [_label(m) for m in ms], rotation=28, ha="right", fontsize=8)
    ax.set_ylabel("Centered LFC RMSE (natural log)")
    ax.set_title("B. Changed-Taxon LFC RMSE", fontweight="bold", fontsize=10)
    _clean_ax(ax)

    # Panel C: Sister-direction signed error on unchanged sisters
    ax = axes[2]
    if alt_regs:
        sd_agg = agg[agg["regime"].isin(alt_regs)].groupby("method", as_index=False)["sister_direction_error"].mean()
        ms = [m for m in cov_methods if m in set(sd_agg["method"])]
        x = np.arange(len(ms))
        y = [float(sd_agg.loc[sd_agg["method"] == m, "sister_direction_error"].iloc[0]) for m in ms]
        cols = [_style(m)[0] for m in ms]
        ax.bar(x, y, color=cols, alpha=0.9)
        ax.axhline(0.0, color="#222222", linewidth=1.0)
        ax.set_xticks(x, [_label(m) for m in ms], rotation=28, ha="right", fontsize=8)
    ax.set_ylabel("Sister-direction error (natural log)")
    ax.set_title("C. Unchanged-Sister Pull Toward Changing Sister", fontweight="bold", fontsize=10)
    _clean_ax(ax)

    fig.tight_layout()
    return _save(fig, outdir, "fig3_ci_coverage_and_bias")


def plot_sensitivity(sens_df: pd.DataFrame, outdir: Path) -> list[Path]:
    if sens_df.empty:
        return []
    ms = sorted(sens_df["mi_m"].unique())
    priors = sorted(sens_df["mi_prior"].unique())
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
    metrics = [
        ("sz_false_call_rate", "DA call rate on true zeros (%)", 100.0),
        ("power", "True-change power (%)", 100.0),
        ("changed_cov_centered", "95% CI coverage, centered (%)", 100.0),
    ]
    palette = ["#D55E00", "#0072B2", "#009E73", "#CC79A7"]
    for ax, (col, ylabel, scale) in zip(axes, metrics):
        for i, pval in enumerate(priors):
            psub = sens_df[sens_df["mi_prior"] == pval].groupby("mi_m", as_index=False)[col].mean().sort_values("mi_m")
            if psub.empty:
                continue
            ax.plot(psub["mi_m"], psub[col] * scale, marker="o", color=palette[i % len(palette)],
                    linewidth=1.8, label=f"prior={pval:g}")
        ax.set_xticks(ms)
        ax.set_xlabel("Imputations (M)")
        ax.set_ylabel(ylabel)
        _clean_ax(ax)
    axes[0].set_title("A. True-Zero Leakage vs M & Prior", fontweight="bold", fontsize=10)
    axes[1].set_title("B. Power vs M & Prior", fontweight="bold", fontsize=10)
    axes[2].set_title("C. CI Coverage vs M & Prior", fontweight="bold", fontsize=10)
    axes[2].axhline(95.0, color="#222222", linestyle="--", linewidth=1.1)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.07), ncol=len(labels), frameon=False, fontsize=9)
    fig.tight_layout()
    return _save(fig, outdir, "fig4_mi_sensitivity")


def generate_plots(eval_dir: Path, fig_dir: Path | None = None) -> list[Path]:
    fig_dir = fig_dir or (eval_dir / "figures")
    summary = pd.read_csv(eval_dir / "summary_by_regime.tsv", sep="\t")
    by_ambig = pd.read_csv(eval_dir / "summary_by_ambiguity.tsv", sep="\t")
    created: list[Path] = []
    created += plot_sz_leakage(by_ambig, fig_dir)
    created += plot_fdr_vs_power(summary, fig_dir)
    created += plot_coverage_and_bias(summary, fig_dir)
    sens_path = eval_dir / "sensitivity_summary.tsv"
    if sens_path.exists():
        created += plot_sensitivity(pd.read_csv(sens_path, sep="\t"), fig_dir)
    return created


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Plot simulation evaluation figures.")
    p.add_argument("eval_dir", type=Path, help="Evaluation folder containing summary_*.tsv")
    p.add_argument("-o", "--outdir", type=Path, default=None)
    args = p.parse_args(argv)
    paths = generate_plots(args.eval_dir, args.outdir)
    for path in paths:
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
