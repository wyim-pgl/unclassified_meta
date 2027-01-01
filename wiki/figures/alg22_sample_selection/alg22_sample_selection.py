"""Slide 22: sample selection by predicted new taxa per CPU hour, against the unclassified-read order."""
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
tab = pd.read_csv(HERE / "input" / "samples.tsv", sep="\t")
FEATURES = ["shallow_read_depth", "unclassified_fraction", "duplication_rate", "unique_support_fraction"]
ALPHAS = (0.01, 0.1, 1.0, 10.0, 100.0)
FRACTIONS = (0.2, 0.4, 0.6, 0.8, 1.0)                  # default --budget-fractions
LEARNED, GREY, LIGHT, INK = ss.COLOR["learned"], ss.GREY, ss.LIGHT, ss.INK

# ---- the algorithm on the toy data (follows benchmarks/sample_selection/model.py and evaluation.py) --------


def raw(df):
    m = df[FEATURES].to_numpy(float)
    m[:, 0] = np.log1p(m[:, 0])                         # read depth enters as log1p
    return m


def target(df):
    return np.log1p(df["true_additional_taxa"].to_numpy(float) / df["additional_cpu_hours"].to_numpy(float))


def ridge(x, z, alpha):
    d = np.column_stack((np.ones(len(x)), x))
    pen = np.eye(d.shape[1]) * alpha
    pen[0, 0] = 0.0                                     # the intercept is not penalized
    return np.linalg.solve(d.T @ d + pen, d.T @ z)


train, dev, test = (tab[tab["split"] == s].reset_index(drop=True) for s in ("train", "dev", "test"))
mean, sd = raw(train).mean(axis=0), raw(train).std(axis=0)
x_train, x_dev = (raw(train) - mean) / sd, (raw(dev) - mean) / sd
best = None
dev_mse = {}
for alpha in sorted(ALPHAS, reverse=True):              # ties go to the stronger penalty
    wts = ridge(x_train, target(train), alpha)
    mse = float(np.mean((wts[0] + x_dev @ wts[1:] - target(dev)) ** 2))
    dev_mse[alpha] = mse
    if best is None or mse < best[0] - 1e-12:
        best = (mse, alpha, wts)
_, alpha, w = best
rate = np.maximum(0.0, np.expm1(np.clip(w[0] + (raw(test) - mean) / sd @ w[1:], -20, 20)))

cost = test["additional_cpu_hours"].to_numpy(float)
taxa = test["true_additional_taxa"].to_numpy(float)
sid = list(test["sample_id"])
unc = test["shallow_read_depth"].to_numpy(float) * test["unclassified_fraction"].to_numpy(float)
n = len(test)
order = {"reads": sorted(range(n), key=lambda i: (-unc[i], sid[i])),
         "model": sorted(range(n), key=lambda i: (-rate[i], sid[i]))}
stream = hashlib.sha256(json.dumps(["test", "plant"]).encode()).digest()      # the random stream of `evaluate`
rng = np.random.default_rng(np.random.SeedSequence(104729, spawn_key=tuple(stream)))
random_orders = [rng.permutation(n).tolist() for _ in range(100)]


def select(ordr, budget):
    """Run the queue in order. The first sample that does not fit uses up the rest of the budget and ends the
    queue: the cost of a sample is not known before it is run, so cheaper later samples are not picked instead."""
    tol = 1e-12 * max(1.0, budget)
    used, chosen = 0.0, []
    for i in ordr:
        if used >= budget - tol:
            break
        if used + cost[i] <= budget + tol:
            used += cost[i]
            chosen.append(i)
        else:
            return float(budget), chosen, i
    return used, chosen, None


def best_subset(budget):
    """The hindsight ceiling: the subset with the most new taxa whose observed cost fits (exact 0/1 knapsack;
    eight samples, so every subset is tried)."""
    best = (0.0, 0.0, [])
    for k in range(1, n + 1):
        for sub in combinations(range(n), k):
            c, v = cost[list(sub)].sum(), taxa[list(sub)].sum()
            if c <= budget + 1e-9 and (v > best[0] or (v == best[0] and c < best[1])):
                best = (v, c, list(sub))
    return best


total = float(cost.sum())
budgets = [f * total for f in FRACTIONS]
curve = []
for b in [0.0, *budgets]:
    for pol in ("model", "reads"):
        curve.append({"budget": b, "policy": pol, "taxa": taxa[select(order[pol], b)[1]].sum()})
    curve.append({"budget": b, "policy": "hindsight", "taxa": best_subset(b)[0]})
    curve.append({"budget": b, "policy": "random", "taxa": np.mean([taxa[select(o, b)[1]].sum() for o in random_orders])})
curve = pd.DataFrame(curve)
constrained = curve[(curve.budget > 0) & (curve.budget < total - 1e-9)]
mean_rec = constrained.groupby("policy")["taxa"].mean()
MIN_UNITS = 5                                    # MIN_UNITS_FOR_ADOPTION in evaluation.py
n_units = test["unit_id"].nunique()
adopt = mean_rec["model"] > mean_rec["reads"] and mean_rec["model"] > mean_rec["random"] and n_units >= MIN_UNITS

# ---- drawing ------------------------------------------------------------------------------------------------
fig, ax = ss.slide("Choosing which samples to analyze deeper within a CPU budget",
                   "Benchmark only: a ridge regression predicts new taxa per CPU hour from a shallow first pass. "
                   "Toy numbers, not a performance estimate.")
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})


def table(x0, y0, header, rows, widths, aligns, row_h=4.5, head_h=None):
    """A table with three thin rules; numbers right-aligned. Returns the y of the bottom rule."""
    head_h = head_h or row_h
    w_all = sum(widths)
    ss.line(ax, (x0, y0), (x0 + w_all, y0), lw=0.8)
    ss.line(ax, (x0, y0 - head_h), (x0 + w_all, y0 - head_h))
    for k, row in enumerate([header, *rows]):
        cx = x0
        yy = y0 - head_h / 2 if k == 0 else y0 - head_h - row_h * (k - 0.5)
        for cell, wd, al in zip(row, widths, aligns):
            ss.text(ax, cx + 0.8 if al == "left" else cx + wd - 0.8, yy, cell, "small", ha=al, linespacing=1.15)
            cx += wd
    yb = y0 - head_h - row_h * len(rows)
    ss.line(ax, (x0, yb), (x0 + w_all, yb), lw=0.8)
    return yb


# a: features and training
ss.panel(ax, 8, 118, "a")
ss.text(ax, 13, 118, "Inputs, target and data splits")
ss.text(ax, 8, 111.5, "Model inputs, from the shallow pass of each sample", "small")
ss.text(ax, 10, 107.3, "shallow_read_depth as log(1 + n), unclassified_fraction,", "small")
ss.text(ax, 10, 103.1, "duplication_rate, unique_support_fraction", "small")
ss.text(ax, 10, 98.9, "optional: shallow_assembled_fraction, kmer_diversity", "small")
ss.text(ax, 8, 93, "Target, from the deep pass of the same sample", "small")
ss.text(ax, 10, 88.6, r"$z = \log(1 + \mathrm{new\ taxa}\ /\ \mathrm{CPU\ hours})$", "small")
steps = [(f"train: {len(train)} samples", "ridge regression on z, closed form", True),
         (f"dev: {len(dev)} samples", f"penalty chosen from 0.01 to 100 by dev error: {alpha:g}", True),
         (f"test: {len(test)} samples", "ranked once; deep-pass columns only score the order", False)]
y = 84
for k, (head, sub, learn) in enumerate(steps):
    y -= 14
    ss.box(ax, 8, y, 72, 10.5, head, sub, bold=False, edge=LEARNED if learn else INK, lw=1.2 if learn else ss.LW)
    if k:
        ss.arrow(ax, (44, y + 14), (44, y + 10.5))
ss.text(ax, 8, 35.5, "Colored frame: rows the model learns from.", "small")
ss.text(ax, 8, 29.5, "CPU hours, new taxa and candidate lists of the deep pass", "small")
ss.text(ax, 8, 25.5, "are never model inputs.", "small")
ss.text(ax, 8, 19.5, "Subsamples and replicates of one biological sample share", "small")
ss.text(ax, 8, 15.5, "a unit_id. A unit in two splits, or a test sample seen in", "small")
ss.text(ax, 8, 11.5, "training, stops the run.", "small")

# b: worked example
ss.panel(ax, 86, 118, "b")
ss.text(ax, 91, 118, "Eight held-out samples, two orders")
rank_reads = {i: k + 1 for k, i in enumerate(order["reads"])}
rows = [[sid[i], f"{unc[i] / 1e6:.1f}", f"{test.duplication_rate[i]:.2f}", f"{test.unique_support_fraction[i]:.2f}",
         f"{rate[i]:.2f}", str(k + 1), str(rank_reads[i]), f"{cost[i]:.1f}", f"{taxa[i]:.0f}"]
        for k, i in enumerate(order["model"])]
yb = table(86, 107.5, ["", "unclassified\nreads (M)", "duplicate\nfraction", "unique\nsupport", "predicted\ntaxa per h",
                     "model\norder", "reads\norder", "CPU h", "new\ntaxa"], rows,
           [6, 13.5, 13.5, 10.5, 13.5, 9, 9, 9.5, 7.5], ["left"] + ["right"] * 8, head_h=8)
ss.text(ax, 123.5, yb + 4.5 * len(rows) + 8 + 2.3, "known after the shallow pass", "small", ha="center")
ss.text(ax, 169.5, yb + 4.5 * len(rows) + 8 + 2.3, "deep pass", "small", ha="center")
ss.line(ax, (161, yb + 4.5 * len(rows) + 8 + 0.1), (161, yb), lw=0.4, dashed=True)

b40 = budgets[1]
y = yb - 6
ss.text(ax, 86, y, f"With {b40:.1f} CPU hours ({FRACTIONS[1]:.0%} of the {total:.1f} needed for all eight)", "body")
ss.text(ax, 86, y - 5, "Samples run in queue order. The first that does not fit ends the queue.", "small")
for k, (pol, lab) in enumerate((("reads", "Most unclassified reads first"), ("model", "Highest predicted rate first"))):
    used, chosen, halted = select(order[pol], b40)
    done = cost[chosen].sum()
    tail = f"; {sid[halted]} does not fit" if halted is not None else ""
    yy = y - 11 - 9.5 * k
    ss.swatch(ax, 86, yy, "learned" if pol == "model" else "host")
    ss.text(ax, 91, yy, lab, "small")
    ss.text(ax, 91, yy - 4.2, f"{', '.join(sid[i] for i in chosen)} finish in {done:.1f} h{tail}:  {taxa[chosen].sum():.0f} new taxa", "small")
yy = y - 11 - 9.5 * 2 - 1.5
v40, c40, sub40 = best_subset(b40)
ss.swatch(ax, 86, yy + 1.5, INK)
ss.text(ax, 91, yy + 1.5, "Best subset in hindsight, costs and yields known", "small")
ss.text(ax, 91, yy - 2.7, f"{', '.join(sid[i] for i in sub40)}:  {c40:.1f} h,  {v40:.0f} new taxa", "small")
ss.text(ax, 86, yy - 9, "The read order spends the budget on large samples whose", "small")
ss.text(ax, 86, yy - 13, "reads are mostly duplicates in this toy.", "small")

# c: budget curve
ss.panel(ax, 184, 118, "c")
ss.text(ax, 189, 118, "New taxa for the same CPU time")
axp = ss.inset(fig, 196, 62, 48, 39)
names = {"model": "predicted rate", "reads": "unclassified reads", "random": "random, mean of 100",
         "hindsight": "best subset in hindsight"}
curve["Order"] = curve["policy"].map(names)
sns.lineplot(data=curve, x="budget", y="taxa", hue="Order", style="Order", hue_order=list(names.values()),
             style_order=list(names.values()), palette=[LEARNED, GREY, LIGHT, INK],
             dashes=[(1, 0), (1, 0), (1, 0), (3, 2)], markers=["o", "o", "o", "o"], markersize=3.5, lw=1.0, ax=axp)
axp.set_xlabel("CPU-hour budget")
axp.set_ylabel("New taxa recovered")
axp.set_xlim(0, total * 1.03)
axp.set_ylim(0, taxa.sum() * 1.08)
axp.legend(frameon=False, title=None, loc="lower left", bbox_to_anchor=(-0.24, 1.04), ncol=2, columnspacing=1.0, handlelength=2.0,
           labelspacing=0.25, borderaxespad=0)
ss.text(ax, 184, 50, "Decision written by evaluate", "body")
lines = [f"Mean over the budgets below 100%: model {mean_rec['model']:.1f},",
         f"read order {mean_rec['reads']:.1f}, random {mean_rec['random']:.1f} new taxa.",
         "adopt_for_prioritization needs the model above both",
         "baselines in every held-out domain, true labels in at",
         f"least one, and {MIN_UNITS} or more units in each labeled domain.",
         "Otherwise insufficient_gain_keep_heuristic.",
         f"Toy, {n_units} units: {'adopt_for_prioritization' if adopt else 'insufficient_gain_keep_heuristic'}."]
for k, s in enumerate(lines):
    ss.text(ax, 184, 45 - 4.2 * k - (1.5 if k >= 2 else 0) - (1.5 if k >= 6 else 0), s, "small")
ss.save(fig, __file__)
