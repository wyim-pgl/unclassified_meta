"""Redraw the workflow diagram or run overview with the installed unclassified-meta package."""
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
import pandas as pd

from unclassified_meta import manifest
from unclassified_meta.plots import save_formats


def _bars(ax, title, labels, values, color, *, integer=False):
    y = range(len(labels))
    ax.barh(y, values, height=0.58, color=color)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlim(left=0, right=max(values) * 1.08 or 1)
    ax.set_title(title, loc="left", fontsize=9, fontweight="bold", pad=10)
    ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4, integer=integer))
    ax.xaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:,.0f}" if integer else "{x:.3g}"))


def _dag(nodes, dest):
    fig = Figure(figsize=(7.2, 1.55))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-.55, 5.55), ylim=(-1, 1))
    ax.set_axis_off()
    boxes = {}
    for node in nodes.itertuples():
        xy = (node.column, node.row)
        color = "#777777" if node.detail == "Skipped" else ("#00856F" if node.row < 0 else "#3C5488")
        box = Rectangle((xy[0] - .418, xy[1] - .265), .836, .53,
                        facecolor="white", edgecolor=color, linewidth=.9,
                        linestyle="--" if node.detail == "Skipped" else "-")
        ax.add_patch(box)
        ax.text(xy[0], xy[1] + .083, node.label, ha="center", va="center", weight="bold")
        ax.text(xy[0], xy[1] - .10, node.detail, ha="center", va="center", fontsize=6.5)
        for parent in node.parents.split():
            start, source = boxes[parent]
            ax.annotate("", xy=xy, xytext=start, arrowprops=dict(
                arrowstyle="-|>", patchA=source, patchB=box, shrinkA=1, shrinkB=1.5,
                color="#465260", linewidth=.9, mutation_scale=8))
        boxes[node.id] = (xy, box)
    return [p.name for p in save_formats(fig, dest / "dag")]


def render(inputs: Path, dest: Path) -> list[str]:
    """Use the sealed inputs only. Never reprocess FASTQ files or read older stages."""
    with mpl.rc_context({"font.size": 7, "font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.linewidth": 0.5, "axes.grid": False, "pdf.fonttype": 42,
                         "svg.fonttype": "none"}):
        if "nodes.tsv" in manifest.verify(inputs)["artifacts"]:
            return _dag(pd.read_csv(inputs / "nodes.tsv", sep="\t", keep_default_na=False), dest)
        manifest.verify(inputs, required=["steps.tsv", "reads.tsv"])
        steps = pd.read_csv(inputs / "steps.tsv", sep="\t")
        reads = pd.read_csv(inputs / "reads.tsv", sep="\t")
        stages = steps.groupby("stage", sort=False)
        seconds = stages["elapsed_seconds"].sum()
        skipped = stages["status"].first().eq("skipped")
        labels = [name.replace("_", ". ").title() + (" (skipped)" if skip else "")
                  for name, skip in zip(seconds.index, skipped)]
        scale, unit = (3600, "hours") if seconds.max() >= 3600 else (
            (60, "minutes") if seconds.max() >= 60 else (1, "seconds"))
        fig = Figure(figsize=(7.2 if not reads.empty else 4.3, 2.25), layout="constrained")
        axes = fig.subplots(1, 1 if reads.empty else 2, squeeze=False)[0]
        _bars(axes[0], f"Elapsed time ({unit})", labels, seconds / scale, "#3C5488")
        if not reads.empty:
            counts = reads.groupby("metric", sort=False)["count"].sum()
            _bars(axes[1], "Reads or read pairs", counts.index, counts, "#00A087", integer=True)
        return [p.name for p in save_formats(fig, dest / "overview")]


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    # A redraw must not invalidate the pipeline's original checksums.
    target = here / "redrawn"
    from unclassified_meta.io_utils import folder_lock, preflight

    preflight("redraw", [here / "input"], owned_dirs=[target])
    with folder_lock(target, "redraw"):
        manifest.begin(target, here.name.replace("_", " "))
        manifest.seal(target, render(here / "input", target), {"step": here.name.replace("_", " ")})
