"""Slide 17: da --imputations. ANCOM-BC2 on every imputed table, Rubin's rules with the Barnard-Rubin degrees of
freedom per taxon, BH adjustment, and structural zeros reported next to the test, never pooled."""
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
fits = pd.read_csv(HERE / "input" / "fits.tsv", sep="\t")
sz = pd.read_csv(HERE / "input" / "structural_zeros.tsv", sep="\t", keep_default_na=False)
M = int(fits["imputation"].max())
ALPHA = 0.05
labels = dict(zip(fits["feature_id"], fits["label"]))
feats = list(labels)


# ---------------------------------------------------------------- da.combine_imputations and em.rubin on the toy fits
def p_two_sided(t, df):
    return 2 * stats.norm.sf(abs(t)) if math.isinf(df) else 2 * stats.t.sf(abs(t), df)


def df_from_p(w, p, lo=0.5, hi=1e7):
    """Degrees of freedom of the fit's own t test, recovered from its W and p (em.df_from_p)."""
    if p <= 0 or p >= 1 or w == 0:
        return float("nan")
    if p_two_sided(w, hi) >= p * (1 - 1e-9):
        return float("inf")
    a, b = math.log(lo), math.log(hi)
    for _ in range(100):
        mid = 0.5 * (a + b)
        a, b = (mid, b) if p_two_sided(w, math.exp(mid)) > p else (a, mid)
    return math.exp(0.5 * (a + b))


def pool(f):
    d = fits[fits["feature_id"] == f].set_index("imputation").reindex(range(1, M + 1))
    est, se, w, p = (d[c].to_numpy(float) for c in ("lfc", "se", "W", "p"))
    estimated = np.isfinite(est) & np.isfinite(se) & (se > 0)
    untestable = estimated & (p >= 1) & ~(np.abs(w) <= 1e-12)      # ANCOM-BC2's fill for a test it could not run
    counted = estimated & np.isfinite(p) & ~untestable
    n_est, n_unt = int(estimated.sum()), int(untestable.sum())
    status = ("pooled" if counted.all() else "not_estimated" if n_est == 0 else "untestable" if n_unt == n_est
              else "partly_untestable" if n_unt else "incomplete")
    out = {"feature_id": f, "status": status, "n_fits": int(counted.sum()), "p": 1.0}
    if status != "pooled":
        return out
    dfs = [df_from_p(a, b) for a, b in zip(w, p)]
    nu_com = float(np.median([x for x in dfs if not math.isnan(x)]))
    qbar, wv, b = est.mean(), float((se ** 2).mean()), float(est.var(ddof=1))
    t = wv + (1 + 1 / M) * b
    lam = (1 + 1 / M) * b / t
    nu_m = (M - 1) / lam ** 2 if lam > 0 else math.inf
    nu_obs = (nu_com + 1) / (nu_com + 3) * nu_com * (1 - lam)
    nu = 1 / (1 / nu_m + 1 / nu_obs) if math.isfinite(nu_m) else nu_obs
    out.update(lfc=qbar, se=math.sqrt(t), df=nu, fmi=lam, p=p_two_sided(qbar / math.sqrt(t), nu), W_=wv, B=b, T=t,
               nu_com=nu_com, nu_m=nu_m, nu_obs=nu_obs, t=qbar / math.sqrt(t), dfs=dfs)
    return out


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)[::-1]
    adj = np.empty(len(p))
    adj[o] = np.minimum(1, np.minimum.accumulate(len(p) / np.arange(len(p), 0, -1) * p[o]))
    return adj


res = pd.DataFrame([pool(f) for f in feats])
res["q"] = bh(res["p"])                                   # every taxon stays in the family, p = 1 included
res["diff"] = (res["q"] < ALPHA) & (res["n_fits"] == M)
absent = sz[sz["absent_in_groups"] != ""].groupby("feature_id").agg(
    n_absent=("imputation", "size"), groups=("absent_in_groups", lambda s: ",".join(dict.fromkeys(s))))
n_listed = sz.groupby("feature_id")["imputation"].size()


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


def pv(p):
    return "1" if p >= 1 else f"{p:.3f}" if p >= 0.001 else f"{p:.1e}".replace("e-0", "e-")


fig, ax = ss.slide("Differential abundance over imputed tables: ANCOM-BC2 and Rubin's rules",
                   "da --imputations fits every imputation of the ambiguous reads and pools the fits per taxon, so "
                   "the test carries the read-assignment uncertainty.")
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
A, B, C, TOP = 8.0, 70.0, 158.0, 117.0

# a: flow
ss.panel(ax, A, TOP, "a")
ss.text(ax, A + 5, TOP, "One fit per table", "body")
ss.data(ax, A, TOP - 16, 22, 9, "counts.tsv", "EM expected")
ss.data(ax, A + 24, TOP - 16, 34, 9, "counts_NNN.tsv", "imputations/, M tables")
ss.box(ax, A, TOP - 34, 58, 12, "ANCOM-BC2 on every table", "r/ancombc2.R, same --formula and options")
for x_ in (A + 11, A + 41):
    ss.arrow(ax, (x_, TOP - 16), (x_, TOP - 22))
    ss.arrow(ax, (x_, TOP - 34), (x_, TOP - 40))
ss.data(ax, A, TOP - 49, 22, 9, "ancombc2_", "results.tsv")
ss.data(ax, A + 24, TOP - 49, 34, 9, "ancombc2_results", "_NNN.tsv, one per fit")
ss.text(ax, A, TOP - 52.5, "never pooled", "small")
ss.arrow(ax, (A + 41, TOP - 49), (A + 41, TOP - 55))
ss.box(ax, A + 24, TOP - 64, 34, 9, "Rubin's rules", "per taxon and term")
ss.arrow(ax, (A + 41, TOP - 64), (A + 41, TOP - 70))
ss.box(ax, A + 24, TOP - 79, 34, 9, "--p-adjust BH", "per term; default BH")
ss.arrow(ax, (A + 41, TOP - 79), (A + 41, TOP - 85))
ss.data(ax, A + 24, TOP - 94, 34, 9, "mi_results.tsv")
for k, s_ in enumerate(["LFC: natural-log fold change", "defaults: --prv-cut 0.10, --alpha 0.05;",
                        "structural zeros only with --struc-zero"]):
    ss.text(ax, A, TOP - 99 - 3.7 * k, s_, "small")

# b: worked example
a_ = res.set_index("feature_id").loc[feats[0]]
d = fits[fits["feature_id"] == feats[0]]
ss.panel(ax, B, TOP, "b")
ss.text(ax, B + 5, TOP, f"Pooling one taxon ({labels[feats[0]]}, M = {M})", "body")
rows = [[str(r.imputation), f"{r.lfc:.2f}", f"{r.se:.2f}", f"{r.W:.2f}", pv(r.p), f"{v:.1f}"]
        for (_, r), v in zip(d.iterrows(), a_["dfs"])]
t1 = table(ax, B, TOP - 6, ["fit", "LFC", "SE", "W = LFC / SE", "p", "df of the fit"], rows, [10, 12, 12, 20, 13, 17],
           ["left"] + ["right"] * 5)
ss.text(ax, B, t1 - 3.5, "df of a fit: recovered from its own W and p (ANCOM-BC2 does not write it)", "small")
eq = [(r"pooled LFC  $\bar{Q}$ = mean of LFC", f"{a_['lfc']:.3f}"),
      (r"within  $W$ = mean of SE$^2$", f"{a_['W_']:.3f}"),
      (r"between  $B$ = variance of LFC over the fits", f"{a_['B']:.3f}"),
      (r"total  $T = W + (1 + 1/M)\,B$;  pooled SE = " + "\u221aT", f"{a_['T']:.3f};  {a_['se']:.3f}"),
      (r"$\lambda = (1 + 1/M)\,B\,/\,T$  (column fmi)", f"{a_['fmi']:.3f}"),
      (r"$\nu_{com}$ = median df of the fits", f"{a_['nu_com']:.1f}"),
      (r"$\nu_{m} = (M - 1)\,/\,\lambda^2$", f"{a_['nu_m']:.2f}"),
      (r"$\nu_{obs} = \nu_{com}(\nu_{com} + 1)\,/\,(\nu_{com} + 3) \times (1 - \lambda)$", f"{a_['nu_obs']:.2f}"),
      (r"Barnard-Rubin df  $\nu = 1\,/\,(1/\nu_{m} + 1/\nu_{obs})$", f"{a_['df']:.2f}"),
      ("$t = \\bar{Q}\\,/$ \u221aT,  two-sided p from $t$ with $\\nu$ df", f"{a_['t']:.2f};  p = {pv(a_['p'])}")]
for k, (lhs, val) in enumerate(eq):
    y = t1 - 9.5 - 4.6 * k
    ss.text(ax, B, y, lhs, "small")
    ss.text(ax, B + 83, y, val, "small", ha="right")
ey = t1 - 9.5 - 4.6 * len(eq)
ss.line(ax, (B, ey + 1.2), (B + 84, ey + 1.2), lw=0.5)
ss.text(ax, B, ey - 2.5, f"Each fit alone has p < 0.02; the fits disagree, so the pooled p is {pv(a_['p'])}.", "small")

pax = ss.inset(fig, B + 12, 12, 40, 21)
pts = pd.DataFrame({"x": [f"fit {m}" for m in d["imputation"]] + ["pooled"], "lfc": list(d["lfc"]) + [a_["lfc"]],
                    "se": list(d["se"]) + [a_["se"]], "kind": ["one fit"] * M + ["pooled"]})
pal = {"one fit": ss.COLOR["host"], "pooled": ss.COLOR["ours"]}
for _, r in pts.iterrows():
    pax.errorbar(r["x"], r["lfc"], yerr=r["se"], color=pal[r["kind"]], lw=0.8, capsize=0, zorder=1)
sns.scatterplot(data=pts, x="x", y="lfc", hue="kind", palette=pal, s=22, ax=pax, legend=False, zorder=2)
pax.axhline(0, color=ss.INK, lw=0.5)
pax.set(xlabel="", ylabel="LFC ± SE", xlim=(-0.5, M + 0.5), ylim=(-0.3, 3.2))
sns.despine(ax=pax)
ss.text(ax, B + 56, 26, "The pooled SE exceeds", "small")
ss.text(ax, B + 56, 22.4, "each single SE: it adds", "small")
ss.text(ax, B + 56, 18.8, "the spread between fits.", "small")

# c: all taxa, structural zeros
ss.panel(ax, C, TOP, "c")
ss.text(ax, C + 5, TOP, "All taxa: mi_results.tsv", "body")
f2 = lambda v: "" if pd.isna(v) else f"{v:.2f}"
rows = [[labels[r.feature_id], r.status, f2(r.lfc), f2(r.se), f2(r.df), pv(r.p), pv(r.q)] for r in res.itertuples()]
c1 = table(ax, C, TOP - 6, ["taxon", "status", "LFC", "SE", "df", "p", "q (BH)"], rows, [19, 24, 9, 9, 8, 9.5, 9.5],
           ["left", "left"] + ["right"] * 5)
n_diff = int(res["diff"].sum())
for k, s in enumerate([
        f"pooled: all {M} fits estimated and tested the taxon. Any other status:",
        "p = 1, no pooled LFC, SE or df, and the taxon stays in the BH family.",
        "partly_untestable: a fit wrote p = 1 with W != 0 (no residual df).",
        "incomplete: the taxon is missing from a fit (here a structural zero).",
        f"diff: q < --alpha {ALPHA} and pooled ({n_diff} of {len(res)} taxa here)."]):
    ss.text(ax, C, c1 - 4 - 3.7 * k, s, "small")
sy = c1 - 28
ss.text(ax, C, sy, "With --struc-zero: mi_structural_zeros.tsv", "body")
rows = [[labels[f], str(int(n_listed[f])), str(int(r.n_absent)), f"{r.n_absent / n_listed[f]:.2f}", r.groups,
         "yes" if 0 < r.n_absent < n_listed[f] else "no"] for f, r in absent.iterrows()]
s1 = table(ax, C, sy - 5, ["taxon", "n_fits", "n_fits_absent", "frac", "absent in", "inconsistent"], rows,
           [17, 11, 19, 9, 15, 17], ["left", "right", "right", "right", "right", "right"])
for k, s in enumerate([
        "ANCOM-BC2's own rule in each fit: a group in which every sample",
        "has count exactly 0. The per-fit tables are kept",
        "(imputations/structural_zeros_NNN.tsv) and counted per taxon.",
        "A description of the zero pattern only: the indicators are never",
        "pooled, and no LFC, SE or p is created for such a taxon."]):
    ss.text(ax, C, s1 - 4 - 3.7 * k, s, "small")
ss.save(fig, __file__)
