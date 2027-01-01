"""Slide 18: da-robustness. Three differential-abundance frameworks on the same design, the concordance class of
each taxon, and the checks reported next to it (leave one unit out, unit sign-flip test, share check)."""
import itertools
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
rd = lambda name: pd.read_csv(HERE / "input" / name, sep="\t")
prim, meth, loo, units, shares = (rd(f"{n}.tsv") for n in ("primary", "methods", "loo", "units", "shares"))
ALPHA, LOO_DIRECTION_MIN = 0.05, 0.9                     # --alpha; robustness.LOO_DIRECTION_MIN
methods = list(meth["method"])
name = dict(zip(meth["method"], meth["name"]))
labels = dict(zip(prim["feature_id"], prim["label"]))
feats = list(labels)


# ---------------------------------------------------------------- robustness.py on the toy tables
def classify_concordance(signs, significant, n_methods):
    if not significant:
        return "none"
    if len({signs[m] for m in significant}) > 1:
        return "conflicting_direction"
    if len(significant) == 1:
        return "single_method"
    if len(significant) >= n_methods:
        return "all_significant_same_direction"
    if 2 * len(significant) > n_methods:
        return "majority_significant_same_direction"
    return "partial_significant_same_direction"


P = prim.set_index(["feature_id", "method"])
conc = {}
for f in feats:
    signs = {m: float(np.sign(P.loc[(f, m), "effect"])) for m in methods}
    sig = {m for m in methods if P.loc[(f, m), "q"] < ALPHA}
    conc[f] = (len(sig), classify_concordance(signs, sig, len(methods)), signs, sig)

loo_rows = []
for f, d in loo.groupby("feature_id", sort=False):
    m = d["method"].iloc[0]
    s0, psig = np.sign(P.loc[(f, m), "effect"]), P.loc[(f, m), "q"] < ALPHA
    same = np.sign(d["effect"]) == s0
    sig = (d["q"] < ALPHA) & same                        # a significant refit counts only with the primary's sign
    drivers = list(d.loc[~sig, "left_out"]) if psig else []
    loo_rows.append((f, d, same.mean(), sig.mean(), drivers,
                     (not drivers) and same.mean() >= LOO_DIRECTION_MIN))

u = units[units["feature_id"] == feats[0]]
diff = (u["log10cpm_level"] - u["log10cpm_ref"]).to_numpy()
patterns = np.array(list(itertools.product((1.0, -1.0), repeat=len(diff))))
obs = abs(diff.mean())
n_extreme = int((np.abs(patterns @ diff) / len(diff) >= obs - 1e-9).sum())
unit_p, unit_p_min = n_extreme / len(patterns), 2 / len(patterns)

share_rows = []
for r in shares.itertuples():
    lfc = math.log2(r.mean_share_level / r.mean_share_ref)
    sig = conc[r.feature_id][3]
    agree = {m: np.sign(P.loc[(r.feature_id, m), "effect"]) == np.sign(lfc) for m in (sig or methods)}
    share_rows.append((r.feature_id, r.mean_share_ref, r.mean_share_level, lfc, all(agree.values()),
                       [name[m] for m, a in agree.items() if not a]))


# ---------------------------------------------------------------- drawing
def table(ax, x0, top, header, rows, widths, aligns, rh=4.4):
    """Thin-rule table: top rule, rule under the header, bottom rule. Returns the y of the bottom rule."""
    for k, line in enumerate([header] + rows):
        cx = x0
        for cell, cw, al in zip(line, widths, aligns):
            ss.text(ax, cx + (cw - 1.0 if al == "right" else 1.0), top - rh * (k + 0.5), cell, "small", ha=al)
            cx += cw
    for yy in (top, top - rh, top - rh * (len(rows) + 1)):
        ss.line(ax, (x0, yy), (x0 + sum(widths), yy), lw=0.5)
    return top - rh * (len(rows) + 1)


def lines(ax, x0, y0, items, dy=3.7):
    for k, s in enumerate(items):
        ss.text(ax, x0, y0 - dy * k, s, "small")
    return y0 - dy * len(items)


fig, ax = ss.slide("Does a differential-abundance call survive other methods and other samples?",
                   "da-robustness refits the same design with three complementary frameworks and reports agreement "
                   "and replicate checks as separate columns.")
A, B, C, TOP = 8.0, 60.0, 171.0, 117.0
AW = 46.0

# a: one design, three frameworks
ss.panel(ax, A, TOP, "a")
ss.text(ax, A + 5, TOP, "One design, three frameworks", "body")
ss.data(ax, A, TOP - 14, AW, 8, "counts.tsv", size="small")
ss.arrow(ax, (A + AW / 2, TOP - 14), (A + AW / 2, TOP - 19))
ss.box(ax, A, TOP - 30, AW, 11, "One prevalence filter", "--prv-cut 0.10; own filters off")
ss.arrow(ax, (A + AW / 2, TOP - 30), (A + AW / 2, TOP - 35))
y = TOP - 35
for r in meth.itertuples():
    y -= 10
    ss.box(ax, A, y, AW, 10, r.name, r.scale)
y -= 10
ss.box(ax, A, y, AW, 10, "MaAsLin 3", "optional: --methods ...,maaslin3", dashed=True)
ss.arrow(ax, (A + AW / 2, y), (A + AW / 2, y - 5))
ss.data(ax, A, y - 13, AW, 8, "cross_method_concordance.tsv", fold=2.0)
lines(ax, A, y - 17.5, ["same samples, --formula, reference", "level and --p-adjust BH for every", "method; effects are on different",
                         "scales: compared by direction and", "rank, never averaged"])

# b: dot matrix
ss.panel(ax, B, TOP, "b")
ss.text(ax, B + 5, TOP, f"Primary fits of five taxa: direction and q < {ALPHA}", "body")
ROW, X0, CW = 7.0, B + 19, 13.0
pax = ss.inset(fig, X0, TOP - 12 - ROW * len(feats), CW * len(methods), ROW * len(feats))
d = prim.assign(x=prim["method"].map(methods.index), y=prim["feature_id"].map(feats.index),
                direction=np.where(prim["effect"] > 0, "higher", "lower"), sig=prim["q"] < ALPHA)
mk = {"higher": "^", "lower": "v"}
sns.scatterplot(data=d[d.sig], x="x", y="y", style="direction", markers=mk, color=ss.INK, edgecolor=ss.INK, s=34,
                linewidth=0.7, ax=pax, legend=False)
sns.scatterplot(data=d[~d.sig], x="x", y="y", style="direction", markers=mk, color="white", edgecolor=ss.INK, s=34,
                linewidth=0.7, ax=pax, legend=False)
pax.set(xlim=(-0.5, len(methods) - 0.5), ylim=(len(feats) - 0.5, -0.5), xlabel="", ylabel="",
        xticks=range(len(methods)), yticks=range(len(feats)))
pax.set_xticklabels([name[m] for m in methods])
pax.set_yticklabels([labels[f] for f in feats])
pax.xaxis.tick_top()
pax.tick_params(length=0, pad=3)
sns.despine(ax=pax, left=True, bottom=True)
h = lambda m, fill: Line2D([], [], marker=m, ls="", color=ss.INK, markerfacecolor=ss.INK if fill else "white",
                           markersize=4.5, markeredgewidth=0.7)
pax.legend([h("^", True), h("v", True), h("^", False), h("v", False)],
           [f"higher in the tested group, q < {ALPHA}", f"lower, q < {ALPHA}", f"higher, q ≥ {ALPHA}",
            f"lower, q ≥ {ALPHA}"], loc="upper left", bbox_to_anchor=(-0.48, -0.02), ncol=2, columnspacing=1.2,
           handletextpad=0.2, labelspacing=0.3)
ss.text(ax, X0 + CW * 3 + 2, TOP - 8.5, "n", "small")
ss.text(ax, X0 + CW * 3 + 6, TOP - 8.5, "concordance", "small")
for i, f in enumerate(feats):
    yy = TOP - 12 - ROW * (i + 0.5)
    ss.text(ax, X0 + CW * 3 + 2, yy, str(conc[f][0]), "small")
    ss.text(ax, X0 + CW * 3 + 6, yy, conc[f][1], "small")
by = lines(ax, B, TOP - 12 - ROW * len(feats) - 14, [
    "n: methods with q < alpha. Class, first match:",
    "none: n = 0.   conflicting_direction: the significant methods differ in sign.",
    "single_method: n = 1.   all_...: every requested method.   majority_...: more than half.",
    "partial_...: two or more but at most half; needs four methods (with MaAsLin 3)."])
lines(ax, B, by - 2.5, [
    'Wording when all three agree: "Robust across three complementary',
    'differential abundance frameworks". The methods share the reads, the samples',
    "and the model, so agreement is not independent validation."])
lines(ax, B, by - 17, [
    "Each method is also refitted on the unique-only table, bootstrap tables (--bootstrap-fits,",
    "default 20), posterior realizations (--realization-fits 10), leave-one-out tables and other",
    "prevalence cuts (--prv-cuts 0.25,0.5). Stability = share of refits with the primary's sign",
    "(direction), or with that sign and q < alpha (significance). p-values are never pooled."])

# c: checks reported next to the class
ss.panel(ax, C, TOP, "c")
ss.text(ax, C + 5, TOP, "Replicate checks, reported separately", "body")
ss.text(ax, C, TOP - 6.5, f"Leave one unit out (--unit plant), {name[loo['method'].iloc[0]]}: sign and q", "small")
rows = []
for f, dd, s_dir, s_sig, drivers, ok in loo_rows:
    rows.append([labels[f]] + [("+" if e > 0 else "−") + f" {q:.3f}" for e, q in zip(dd["effect"], dd["q"])]
                + [f"{s_dir:.2f}", f"{s_sig:.2f}", ",".join(drivers) or "–"])
lo = list(loo["left_out"].unique())
c1 = table(ax, C, TOP - 9.5, ["taxon"] + [f"no {x}" for x in lo] + ["direction", "signif.", "driver"], rows,
           [16, 10, 10, 10, 12, 9, 8], ["left"] + ["right"] * 6)
f0, _, _, _, drv, _ = loo_rows[0]
cy = lines(ax, C, c1 - 3.5, [
    f"{labels[f0]} loses q < {ALPHA} without {drv[0]}: single_sample_driven,",
    f"replicate_consistency false (needs all fits, no driver, direction ≥ {LOO_DIRECTION_MIN})."])
cy = lines(ax, C, cy - 3, [
    f"Unit sign-flip test, {labels[feats[0]]}: per-plant change of log10(CPM + 1)",
    "  " + ", ".join(f"{x:+.1f}" for x in diff) + f"; mean {diff.mean():.2f}",
    f"  2$^{len(diff)}$ = {len(patterns)} sign patterns, {n_extreme} with |mean| at least as large:",
    f"  unit_exact_p = {unit_p:.2f}, the smallest value {len(diff)} paired units allow"])
ss.text(ax, C, cy - 3, "Share check: sign of the effect against the change in share", "small")
rows = [[labels[f], f"{a:.3f}", f"{b:.3f}", f"{l:+.2f}".replace("-", "\u2212"), "yes" if ok else "no"] for f, a, b, l, ok, _ in share_rows]
c2 = table(ax, C, cy - 6, ["taxon", "share ref.", "share tested", "log2 change", "agrees"], rows,
           [19, 14, 16, 16, 10], ["left"] + ["right"] * 4)
bad = next(r for r in share_rows if not r[4])
cy = lines(ax, C, c2 - 3.5, [f"{labels[bad[0]]}: {bad[5][0]} calls it higher, its share fell."])
lines(ax, C, cy - 3, [
    "conclusion (robustness_summary.tsv): high_confidence needs",
    "q < alpha in at least 2 methods with one direction, stable over",
    "bootstrap and realization fits (direction \u2265 0.9, significance",
    "\u2265 0.8), assignment confidence not low, abundance not unstable,",
    "replicate_consistency, unique reads in every tested group and",
    "no structural zero; else exploratory, or not_significant when",
    "no method has q < alpha. Unit test and share check stay outside."])
ss.save(fig, __file__)
