"""Rebuild the two read summaries from the aggregate counts in each figure folder."""
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, PathPatch, Rectangle
from matplotlib.path import Path

import slide_style as ss

NAVY, TEAL, CYAN, SALMON, LAVENDER = (ss.NPG[k] for k in ("navy", "green", "cyan", "salmon", "lavender"))


def read_categories(folder, title):
    ss.apply_style()
    counts = pd.read_csv(folder / "input/counts.tsv", sep="\t", index_col=0)
    colors = dict(zip(["Classified", "Viral", "Host", "Protein", "rRNA", "Unclassified contig", "Not assembled"],
                      [ss.GREY, NAVY, TEAL, SALMON, CYAN, LAVENDER, ss.LIGHT]))
    assert set(counts.columns) == set(colors) and (counts >= 0).all().all()
    fig, axes = plt.subplots(2, 1, figsize=(8.3, 4.6), sharex=True)
    fig.subplots_adjust(top=.82, bottom=.13, left=.11, right=.98, hspace=.58)
    fig.text(.04, .95, title, fontsize=13, weight="bold")
    handles = [Patch(color=c, label=k) for k, c in colors.items()]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.03, .93), ncol=len(colors),
               fontsize=8, handlelength=1, handletextpad=.4, columnspacing=1.1, frameon=False)
    for ax, part, caption in zip(axes, (counts.drop(columns="Classified"), counts),
                                 ("A    Among unclassified fragments", "B    Among all input fragments")):
        percentages = part.div(part.sum(axis=1), axis=0)*100
        sns.barplot(x=np.full(len(part), 100), y=part.index, ax=ax, color=ss.LIGHT, width=.65, errorbar=None)
        left = np.zeros(len(counts))
        for k, color in colors.items():
            if k in part:
                ax.barh(np.arange(len(part)), percentages[k], left=left, height=.65, color=color)
                left += percentages[k].to_numpy()
        assert np.allclose(left, 100)
        ax.set(xlim=(0,100), ylabel="", xlabel="")
        ax.set_title(caption, fontsize=10, loc="left")
        ax.tick_params(labelsize=9)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    axes[-1].set_xlabel("Share of fragments (%)", fontsize=9)
    ss.save(fig, folder / "draw.py", folder.name)


def sankey(folder, title):
    counts = pd.read_csv(folder / "input/counts.tsv", sep="\t", index_col=0).Fragments
    assert (counts >= 0).all() and sum(counts.iloc[4:]) == counts.Viral
    total = sum(counts.iloc[:4])
    remaining = total - counts.Classified
    fig, ax = ss.slide(title + " by assignment")
    ax.text(8, 125, "One paired fragment counts once. Band width is proportional to fragment count.", fontsize=9)
    for x, label in zip([8, 64, 127, 188], ["Input", "Read classifier", "Contig category", "Closest viral reference"]):
        ss.text(ax, x, 112, label, "head", bold=True)
    scale = 72 / total

    def node(x, center, label, n, color):
        h = scale * n
        ax.add_patch(Rectangle((x, center - h/2), 1.8, max(h, .2), color=color, lw=0))
        ss.text(ax, x+3, center+2.7, label, "head", bold=True)
        ss.text(ax, x+3, center-2.7, f"{n:,}", "head")
        return x, center + h/2

    def flow(start, end, n, offset, color):
        x, y = start
        x += 1.8
        y -= scale*offset
        x1, y1 = end
        h = scale*n
        m = (x+x1)/2
        path = Path([(x,y),(m,y),(m,y1),(x1,y1),(x1,y1-h),(m,y1-h),(m,y-h),(x,y-h),(x,y)],
                    [1,4,4,4,2,4,4,4,79])
        ax.add_patch(PathPatch(path, facecolor=color, lw=0, alpha=.24, zorder=0))

    source = node(8, 58, "All fragments", total, ss.GREY)
    accepted = node(64, 98, "Classified", counts.Classified, ss.GREY)
    unc = node(64, 49, "Unclassified", remaining, CYAN)
    flow(source, accepted, counts.Classified, 0, ss.GREY)
    flow(source, unc, remaining, counts.Classified, CYAN)
    offset = 0
    for k, center, color in zip(counts.index[1:4], [71, 22, 9], [NAVY, TEAL, ss.GREY]):
        dest = node(127, center, k, counts[k], color)
        flow(unc, dest, counts[k], offset, color)
        offset += counts[k]
        if k == "Viral":
            viral = dest
    assert offset == remaining
    offset = 0
    for k, center, color in zip(counts.index[4:], [72, 23, 9], [NAVY, LAVENDER, ss.GREY]):
        if counts[k]:
            dest = node(188, center, k, counts[k], color)
            flow(viral, dest, counts[k], offset, color)
            offset += counts[k]
    ss.save(fig, folder / "draw.py", folder.name)
