"""Slide 15: bleed-floor. Reads of a taxon that a library can hold only because the other libraries of its lane
leaked into it: leak rate per library, expected leak and floor per cell, flag per cell and per group."""
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
counts = pd.read_csv(HERE / "input" / "counts.tsv", sep="\t").set_index("feature_id")
labels = counts.pop("label")
meta = pd.read_csv(HERE / "input" / "metadata.tsv", sep="\t")
opt = pd.read_csv(HERE / "input" / "options.tsv", sep="\t").set_index("option")["value"]
PSEUDO = 0.5                                             # bleed.PSEUDO
samples, feats = list(meta["sample"]), list(counts.index)
x = counts[samples].to_numpy(float)
lanes = meta["lane"].to_numpy()


# ---------------------------------------------------------------- the algorithm of bleed.py on the toy table
def pooled_other(a):
    out = np.empty_like(a)
    for ln in np.unique(lanes):
        i = lanes == ln
        out[:, i] = a[:, i].sum(axis=1, keepdims=True) - a[:, i]
    return out


def poisson_quantile(level, lam):
    """Smallest n with P(X <= n) >= level."""
    n, cdf = 0, math.exp(-lam)
    while cdf < level - 1e-12:
        n += 1
        cdf += math.exp(-lam + n * math.log(lam) - math.lgamma(n + 1))
    return n


po = pooled_other(x)
rx = np.where(x >= 1, x, 0.0)                            # rate counts: no unique_counts.tsv here
rpo = pooled_other(rx)
marker = rx.sum(axis=1) >= opt["min_marker_reads"]       # one lane; at most --markers of them
exposed = marker[:, None] & (rpo >= opt["min_marker_reads"])
implied = np.where(exposed, (rx + PSEUDO) / rpo, np.nan)
rate = np.full(len(samples), np.nan)
for j in range(len(samples)):
    r = implied[exposed[:, j], j]
    if len(r) >= opt["min_markers"]:
        q = float(np.quantile(r, opt["quantile"]))
        if q <= opt["max_rate"]:
            rate[j] = q
lam = np.where(po == 0, 0.0, rate[None, :] * po)
pq = np.vectorize(lambda v: poisson_quantile(opt["poisson_level"], v) if v > 0 else 0)(lam)
floor = np.maximum(opt["k"] * lam, pq)
by_quantile = pq > opt["k"] * lam
flag = np.where(x == 0, "zero", np.where(np.isnan(floor), "no_rate", np.where(x <= floor, "below", "above")))
level = dict(zip(meta["sample"], meta["condition"]))
groups = list(dict.fromkeys(meta["condition"]))
by_group = []
for i, f in enumerate(feats):
    for g in groups:
        j = [k for k, s in enumerate(samples) if level[s] == g]
        nonzero, above = int((x[i, j] != 0).sum()), int((flag[i, j] == "above").sum())
        by_group.append((labels[f], g, nonzero, above, nonzero == 0, above == 0, above == 0 and nonzero > 0))


# ---------------------------------------------------------------- drawing helpers
def num(v, small=1):
    if isinstance(v, str):
        return v
    if np.isnan(v):
        return "–"
    return f"{v:,.0f}" if abs(v) >= 100 or float(v).is_integer() else f"{v:,.{small}f}"


def sig3(v):
    return f"{v:,.0f}" if v >= 100 or float(v).is_integer() else f"{v:.1f}" if v >= 10 else f"{v:.2f}"


def table(ax, x0, top, header, rows, widths, aligns, rh=4.4):
    """Thin-rule table: top rule, rule under the header, bottom rule. Returns the y of the bottom rule."""
    w = sum(widths)
    for k, line in enumerate([header] + rows):
        cx = x0
        for cell, cw, al in zip(line, widths, aligns):
            ss.text(ax, cx + (cw - 1.0 if al == "right" else 1.0), top - rh * (k + 0.5), cell, "small", ha=al)
            cx += cw
    for yy in (top, top - rh, top - rh * (len(rows) + 1)):
        ss.line(ax, (x0, yy), (x0 + w, yy), lw=0.5)
    return top - rh * (len(rows) + 1)


def matrix(ax, x0, top, values, fmt=num, first="taxon", extra=None):
    rows = [[labels[f]] + [fmt(v) for v in values[i]] for i, f in enumerate(feats)] + (extra or [])
    return table(ax, x0, top, [first] + samples, rows, [20] + [14] * 4, ["left"] + ["right"] * 4)


fig, ax = ss.slide("Reads leaked from other libraries: the bleed floor",
                   "bleed-floor estimates how many reads of a taxon a library can hold through index hopping or "
                   "carry-over on its lane. It changes no count.")
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
C1, C2, C3, TOP = 8.0, 92.0, 176.0, 117.0

# a: counts and pooled_other
ss.panel(ax, C1, TOP, "a")
ss.text(ax, C1 + 5, TOP, "Counts on one lane (H healthy, D diseased)", "body")
ss.data(ax, C1, TOP - 13.5, 26, 7, "counts.tsv")
ss.text(ax, C1 + 29, TOP - 10, "sealed table of taxa-table or panel-quant", "small")
ss.text(ax, C1 + 29, TOP - 13.5, "--lane: lane column (default: one lane)", "small")
b1 = matrix(ax, C1, TOP - 18, x)
ss.arrow(ax, (C1 + 10, b1 - 1.5), (C1 + 10, b1 - 9.5))
ss.text(ax, C1 + 13, b1 - 4, "pooled_other[s,t] = reads of taxon t in the", "small")
ss.text(ax, C1 + 13, b1 - 7.5, "other libraries of the lane of s", "small")
b2 = matrix(ax, C1, b1 - 11, po)
ss.text(ax, C1, b2 - 6, "Model and markers", "body")
for k, s in enumerate(["reads of t in s that leaked ~ Poisson(rate[s] × pooled_other[s,t])",
                       "absent taxon: every read is leak; present taxon: far more reads",
                       f"markers: top --markers {opt['markers']:.0f} taxa of the lane, each with at least",
                       f"--min-marker-reads {opt['min_marker_reads']:,.0f} reads on it; all three taxa here",
                       f"exposed in s: pooled_other ≥ {opt['min_marker_reads']:,.0f}, so a leak leaves a read",
                       "--absent-markers (known-absent pairs): rate = sum(count) /",
                       "sum(pooled_other) over the pairs of the library",
                       "library without a rate (unassessed): nonzero counts get no_rate",
                       "count 0: flag zero"]):
    ss.text(ax, C1, b2 - 10.5 - 4.0 * k, s, "small")

# b: rate, expected leak, floor
ss.panel(ax, C2, TOP, "b")
ss.text(ax, C2 + 5, TOP, "Leak rate per library, expected leak and floor per cell", "body")
ss.text(ax, C2, TOP - 6.5, "implied rate r = (count + 0.5) / pooled_other of each exposed marker", "small")
ss.text(ax, C2, TOP - 10, "values × 10$^{-4}$; – not exposed (the taxon lives in that library)", "small")
r4 = implied * 1e4
rate_row = [[f"rate[s]"] + [f"{v * 1e4:.2f}" for v in rate]]
t1 = table(ax, C2, TOP - 13, ["taxon"] + samples,
           [[labels[f]] + [num(v, 2) if not np.isnan(v) else "–" for v in r4[i]] for i, f in enumerate(feats)]
           + rate_row, [20] + [14] * 4, ["left"] + ["right"] * 4)
ss.line(ax, (C2, t1 + 4.4), (C2 + 76, t1 + 4.4), lw=0.5)
ss.text(ax, C2, t1 - 3.5, f"rate[s] = --quantile {opt['quantile']:.2f} of r over the exposed markers, zeros included;", "small")
ss.text(ax, C2, t1 - 7, f"needs --min-markers (default 3; {opt['min_markers']:.0f} here) and rate ≤ --max-rate "
        f"{opt['max_rate']:.2f}", "small")
ss.arrow(ax, (C2 + 10, t1 - 9.5), (C2 + 10, t1 - 15.5))
ss.text(ax, C2 + 13, t1 - 12.5, "expected leak  λ[s,t] = rate[s] × pooled_other[s,t]", "small")
t2 = matrix(ax, C2, t1 - 17, lam, fmt=sig3)
ss.arrow(ax, (C2 + 10, t2 - 1.5), (C2 + 10, t2 - 9.5))
ss.text(ax, C2 + 13, t2 - 4, f"floor = max(k × λ, Poisson {opt['poisson_level']} quantile of λ)", "small")
ss.text(ax, C2 + 13, t2 - 7.5, f"--k {opt['k']:.0f}, --poisson-level {opt['poisson_level']}; 0 where pooled_other is 0",
        "small")
t3 = matrix(ax, C2, t2 - 11, floor, fmt=sig3)
where = ", ".join(f"{labels[feats[i]]} in {samples[j]}" for i, j in zip(*np.nonzero(by_quantile)))
ss.text(ax, C2, t3 - 3.5, "The Poisson quantile sets the floor where λ is small:", "small")
ss.text(ax, C2, t3 - 7, where + ".", "small")

# c: flags, plot, groups
ss.panel(ax, C3, TOP, "c")
ss.text(ax, C3 + 5, TOP, "Flag per cell, then per group", "body")
ss.text(ax, C3, TOP - 6.5, "below: 0 < count ≤ floor (below_bleed_floor)", "small")
ss.text(ax, C3, TOP - 10, "above: count > floor (above_bleed_floor)", "small")
f1 = table(ax, C3, TOP - 13, ["taxon"] + samples, [[labels[f]] + list(flag[i]) for i, f in enumerate(feats)],
           [18] + [13] * 4, ["left"] + ["right"] * 4)

pax = ss.inset(fig, C3 + 11, f1 - 30, 34, 26)
grid = np.logspace(-1, 3.2, 400)
pax.plot(grid, opt["k"] * grid, color=ss.GREY, lw=0.6, ls=(0, (3, 2)), label="k × λ")
pax.plot(grid, [max(opt["k"] * g, poisson_quantile(opt["poisson_level"], g)) for g in grid], color=ss.COLOR["ours"],
         lw=0.9, label="floor")
cells = pd.DataFrame({"lam": lam.ravel(), "count": x.ravel(), "flag": flag.ravel()})
sns.scatterplot(data=cells[cells.flag == "above"], x="lam", y="count", ax=pax, s=16, color=ss.INK, edgecolor=ss.INK,
                linewidth=0.6, label="above the floor", zorder=3)
sns.scatterplot(data=cells[cells.flag == "below"], x="lam", y="count", ax=pax, s=16, color="white", edgecolor=ss.INK,
                linewidth=0.6, label="below the floor", zorder=3)
pax.set(xscale="log", yscale="log", xlim=(0.1, 1600), ylim=(1, 5e6), xlabel="expected leak λ (reads)",
        ylabel="count (reads)")
pax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), handlelength=1.6, borderaxespad=0.2, labelspacing=0.4)
sns.despine(ax=pax)

g_top = f1 - 46.5
ss.text(ax, C3, g_top + 3.5, "bleed_by_group.tsv: a group with reads but none above the floor", "small")
rows = [[t, g, str(nz), str(ab), "yes" if only else "no"] for t, g, nz, ab, _, _, only in by_group]
g1 = table(ax, C3, g_top, ["taxon", "group", "nonzero", "above", "bleed_only_zero"], rows,
           [14, 14, 11, 9, 22], ["left", "left", "right", "right", "right"], rh=4.0)
ss.text(ax, C3, g1 - 3.5, "ANCOM-BC2's rule (count != 0) still sees presence there.", "small")
ss.save(fig, __file__)
