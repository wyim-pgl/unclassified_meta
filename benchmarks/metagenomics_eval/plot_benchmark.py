"""Publication-grade benchmark visualizations using Matplotlib (Okabe-Ito palette)."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Colorblind-safe Okabe-Ito palette (no red/green pair as sole contrast)
OKABE_ITO = [
    "#0072B2",  # blue
    "#E69F00",  # orange
    "#56B4E9",  # sky blue
    "#CC79A7",  # reddish purple
    "#009E73",  # bluish green
    "#D55E00",  # vermilion
    "#F0E442",  # yellow
    "#333333",  # dark grey
]

DB_STATUS_COLORS = {
    "in_db": "#0072B2",
    "viral_known": "#56B4E9",
    "held_out": "#E69F00",
    "viral_nt_divergent": "#CC79A7",
    "viral_protein_only": "#009E73",
    "viral_novel": "#D55E00",
    "unresolved": "#888888",
    "decoy": "#BBBBBB",
    "false_positive": "#777777",
}

DB_STATUS_MARKERS = {
    "in_db": "o",
    "viral_known": "s",
    "held_out": "^",
    "viral_nt_divergent": "D",
    "viral_protein_only": "P",
    "viral_novel": "*",
    "unresolved": "v",
    "decoy": "+",
    "false_positive": "X",
}


def _apply_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def _save_fig(fig: plt.Figure, out_stem: Path) -> list[Path]:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    png = out_stem.with_suffix(".png")
    pdf = out_stem.with_suffix(".pdf")
    fig.savefig(png, dpi=300, bbox_inches="tight", metadata={"Software": None})
    fig.savefig(pdf, bbox_inches="tight", metadata={"Creator": None, "Producer": None})
    plt.close(fig)
    return [png, pdf]


def _metric_bars(ax, positions, values, width, label, color):
    ax.bar(positions, values, width=width, label=label, color=color, edgecolor="black", linewidth=0.5)
    for pos in positions[values.isna()]:
        ax.annotate("NA", (pos, 0), xytext=(0, 2), textcoords="offset points",
                    ha="center", va="bottom", fontsize=6, rotation=90)


def plot_detection_and_error(summary_df: pd.DataFrame, outdir: Path) -> list[Path]:
    """Three-panel bar comparison: (A) Recall/F1, (B) Quantification error, (C) Held-out & Decoy error."""
    _apply_style()
    methods = list(summary_df["method"])
    x = np.arange(len(methods))
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))

    # Panel A: Overall F1, Held-out Recall, Divergent Viral Recall
    ax = axes[0]
    w = 0.25
    metrics_a = [
        ("f1", "Overall F1", OKABE_ITO[0]),
        ("held_out_recall", "Held-out recall", OKABE_ITO[1]),
        ("viral_divergent_recall", "Novel/div viral recall", OKABE_ITO[4]),
    ]
    for idx, (col, label, color) in enumerate(metrics_a):
        vals = pd.to_numeric(summary_df.get(col, pd.Series(np.nan, index=summary_df.index)), errors="coerce")
        _metric_bars(ax, x + (idx - 1) * w, vals, w, label, color)
    ax.set_ylim(0, 1.20)
    ax.set_xticks(x)
    ax.set_xticklabels(methods, rotation=28, ha="right")
    ax.set_ylabel("Score")
    ax.set_title("A. Detection & Novel/Held-out Recovery")
    ax.legend(frameon=False, loc="upper left", ncol=1)

    # Panel B: Quantification Error (Total-input vs Within-microbial composition & Count Bray-Curtis)
    ax = axes[1]
    metrics_b = [
        ("prop_l1", "L1 (total-input prop)", OKABE_ITO[2]),
        ("prop_bray_curtis", "Bray-Curtis (prop)", OKABE_ITO[5]),
        ("composition_l1", "L1 (composition)", OKABE_ITO[4]),
        ("count_bray_curtis", "Bray-Curtis (count)", OKABE_ITO[3]),
    ]
    w_b = 0.19
    w2 = 0.34
    b_max = 0.0
    for idx, (col, label, color) in enumerate(metrics_b):
        vals = pd.to_numeric(summary_df.get(col, pd.Series(np.nan, index=summary_df.index)), errors="coerce")
        if vals.notna().any():
            b_max = max(b_max, float(vals.dropna().max()))
        _metric_bars(ax, x + (idx - 1.5) * w_b, vals, w_b, label, color)
    ax.set_ylim(0, max(0.6, b_max * 1.25))
    ax.set_xticks(x)
    ax.set_xticklabels(methods, rotation=28, ha="right")
    ax.set_ylabel("Error / Dissimilarity (lower is better)")
    ax.set_title("B. Quantification Error")
    ax.legend(frameon=False, loc="upper right", fontsize=7)

    # Panel C: Held-out sister spillover & Read-level Decoy FPR
    ax = axes[2]
    metrics_c = [
        ("held_out_sister_spillover", "Held-out sister spillover", OKABE_ITO[1]),
        ("decoy_fpr_readlevel", "Decoy read FPR", OKABE_ITO[7]),
    ]
    c_max = 0.0
    for idx, (col, label, color) in enumerate(metrics_c):
        vals = pd.to_numeric(summary_df.get(col, pd.Series(np.nan, index=summary_df.index)), errors="coerce")
        if vals.notna().any():
            c_max = max(c_max, float(vals.dropna().max()))
        _metric_bars(ax, x + (idx - 0.5) * w2, vals, w2, label, color)
    ax.set_ylim(0, max(0.25, c_max * 1.28))
    ax.set_xticks(x)
    ax.set_xticklabels(methods, rotation=28, ha="right")
    ax.set_ylabel("Error / Spillover Rate (lower is better)")
    ax.set_title("C. Held-out Spillover & Decoy FP")
    ax.legend(frameon=False, loc="upper left")

    fig.tight_layout()
    return _save_fig(fig, outdir / "benchmark_detection_and_error")


def plot_abundance_scatter(per_taxon_df: pd.DataFrame, outdir: Path) -> list[Path]:
    """Predicted vs truth proportion scatter across methods colored by taxon DB status."""
    _apply_style()
    methods = list(dict.fromkeys(per_taxon_df["method"].tolist()))
    n_m = len(methods)
    ncols = min(3, max(1, n_m))
    nrows = int(np.ceil(n_m / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 3.8 * nrows), squeeze=False)

    if per_taxon_df.empty:
        raw_max = 0.02
    else:
        tp_vals = pd.to_numeric(per_taxon_df["true_prop"], errors="coerce").dropna()
        pp_vals = pd.to_numeric(per_taxon_df["pred_prop"], errors="coerce").dropna()
        raw_max = max(
            0.0,
            float(tp_vals.max()) if not tp_vals.empty else 0.0,
            float(pp_vals.max()) if not pp_vals.empty else 0.0,
        )
        if {"true_composition_prop", "pred_composition_prop"} <= set(per_taxon_df.columns):
            for m in methods:
                sub_m = per_taxon_df[per_taxon_df["method"] == m]
                if not pd.to_numeric(sub_m["pred_prop"], errors="coerce").notna().any():
                    tc_vals = pd.to_numeric(sub_m["true_composition_prop"], errors="coerce").dropna()
                    pc_vals = pd.to_numeric(sub_m["pred_composition_prop"], errors="coerce").dropna()
                    comp_max = max(
                        float(tc_vals.max()) if not tc_vals.empty else 0.0,
                        float(pc_vals.max()) if not pc_vals.empty else 0.0,
                    )
                    raw_max = max(raw_max, min(1.0, comp_max))
    lim = max(0.02, raw_max * 1.05)
    diag_max = min(1.0, lim)

    for idx, method in enumerate(methods):
        ax = axes[idx // ncols][idx % ncols]
        sub = per_taxon_df[per_taxon_df["method"] == method]
        sub_pp = pd.to_numeric(sub["pred_prop"], errors="coerce")
        use_comp = (
            not sub_pp.notna().any()
            and {"true_composition_prop", "pred_composition_prop"} <= set(sub.columns)
            and pd.to_numeric(sub["pred_composition_prop"], errors="coerce").notna().any()
        )
        x_col = "true_composition_prop" if use_comp else "true_prop"
        y_col = "pred_composition_prop" if use_comp else "pred_prop"
        for status, grp in sub.groupby("db_status"):
            ax.scatter(
                grp[x_col],
                grp[y_col],
                c=DB_STATUS_COLORS.get(status, "#999999"),
                marker=DB_STATUS_MARKERS.get(status, "o"),
                s=36,
                alpha=0.82,
                edgecolors="black",
                linewidths=0.4,
                label=status,
            )
        ax.plot([0, diag_max], [0, diag_max], linestyle="--", color="#555555", linewidth=0.9)
        ax.set_xlim(-0.005, lim)
        ax.set_ylim(-0.005, lim)
        ax.set_xlabel("True microbial composition" if use_comp else "True read proportion")
        ax.set_ylabel("Predicted microbial composition" if use_comp else "Predicted read proportion")
        ax.set_title(f"{method} (composition)" if use_comp else method)
        if idx == 0:
            ax.legend(frameon=False, fontsize=7, loc="upper left")

    for j in range(n_m, nrows * ncols):
        axes[j // ncols][j % ncols].axis("off")

    fig.tight_layout()
    return _save_fig(fig, outdir / "benchmark_abundance_scatter")


def plot_resources(summary_df: pd.DataFrame, outdir: Path) -> list[Path]:
    """Bar charts of Wall time (s) and Peak RSS (MB) across methods."""
    _apply_style()
    sub = summary_df.copy()
    sub["wall_s"] = pd.to_numeric(sub.get("wall_s"), errors="coerce")
    sub["peak_rss_mb"] = pd.to_numeric(sub.get("peak_rss_mb"), errors="coerce")
    sub = sub[sub["wall_s"].notna() | sub["peak_rss_mb"].notna()]
    if sub.empty:
        return []

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
    x = np.arange(len(sub))
    labels = list(sub["method"])

    axes[0].bar(x, sub["wall_s"].fillna(0.0), color=OKABE_ITO[0], edgecolor="black", linewidth=0.5)
    for xi, val in zip(x, sub["wall_s"]):
        if pd.isna(val):
            axes[0].text(xi, 0.0, "NA", ha="center", va="bottom", fontsize=7, color="#555555")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, rotation=28, ha="right")
    axes[0].set_ylabel("Wall-clock time (s)")
    axes[0].set_title("A. Execution Time")

    axes[1].bar(x, sub["peak_rss_mb"].fillna(0.0), color=OKABE_ITO[3], edgecolor="black", linewidth=0.5)
    for xi, val in zip(x, sub["peak_rss_mb"]):
        if pd.isna(val):
            axes[1].text(xi, 4.0, "NA\n(in-proc)", ha="center", va="bottom", fontsize=7, color="#555555")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, rotation=28, ha="right")
    axes[1].set_ylabel("Peak RSS (MB)")
    axes[1].set_title("B. Peak Memory")

    fig.tight_layout()
    return _save_fig(fig, outdir / "benchmark_resources")


def generate_all_plots(results_dir: str | Path) -> list[Path]:
    rd = Path(results_dir)
    summary_df = pd.read_csv(rd / "benchmark_summary.tsv", sep="\t")
    per_taxon_df = pd.read_csv(rd / "benchmark_per_taxon.tsv", sep="\t")
    fig_dir = rd / "figures"
    written = []
    written += plot_detection_and_error(summary_df, fig_dir)
    written += plot_abundance_scatter(per_taxon_df, fig_dir)
    written += plot_resources(summary_df, fig_dir)
    return written


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", required=True, help="Directory with benchmark_summary.tsv and benchmark_per_taxon.tsv")
    args = ap.parse_args(argv)
    paths = generate_all_plots(args.results_dir)
    for p in paths:
        print(f"wrote {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
