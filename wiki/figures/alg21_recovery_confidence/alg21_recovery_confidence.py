"""Slide 21: calibrated recovery confidence (ridge logistic + sigmoid recalibration) against the fixed rule."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
tab = pd.read_csv(HERE / "input" / "candidates.tsv", sep="\t")
FEATURES = ["unique_reads", "unique_fraction", "breadth"]        # the evidence columns present in the toy table
LEARNED, GREY, LIGHT = ss.COLOR["learned"], ss.GREY, ss.LIGHT

# ---- the algorithm on the toy data (follows benchmarks/recovery_confidence/model.py and evaluation.py) ------


def sigmoid(v):
    e = np.exp(-np.abs(v))
    return np.where(v >= 0, 1 / (1 + e), e / (1 + e))


def ridge_logit(x, y, prior):
    """Newton steps on logistic loss + unit ridge penalty on the slopes (shrunk toward `prior`), free intercept."""
    d = np.column_stack((np.ones(len(x)), x))
    prior = np.array(prior, float)
    beta = prior.copy()
    pen = np.eye(len(beta))
    pen[0, 0] = 0

    def loss(b):
        return np.logaddexp(0, (1 - 2 * y) * (d @ b)).sum() + 0.5 * np.square(b[1:] - prior[1:]).sum()

    for _ in range(100):
        p = sigmoid(d @ beta)
        grad = d.T @ (p - y) + pen @ (beta - prior)
        if np.max(np.abs(grad)) <= 1e-8 * max(1, len(y)):
            return beta
        step = np.linalg.solve(d.T @ ((p * (1 - p))[:, None] * d) + pen, grad)
        start = loss(beta)
        for h in range(40):
            new = beta - step / 2 ** h
            if loss(new) <= start:
                beta = new
                break
    raise SystemExit("logistic fit did not converge")


def raw(df):
    m = df[FEATURES].to_numpy(float)
    m[:, 0] = np.log1p(m[:, 0])                                  # unique_reads enters as log1p
    return m


def cutoff(scores, y, budget):
    """Lowest observed score whose calls stay within the false-positive allowance; ties stay together."""
    order = np.argsort(-scores, kind="stable")
    s = scores[order]
    fp = np.cumsum(1 - y[order])
    ends = np.r_[s[:-1] != s[1:], True]
    ok = s[ends & (fp <= budget)]
    return float(ok[-1]) if len(ok) else None


def matched_tp(scores, truth, weights, budget):
    """Correct calls when score blocks are taken in order up to `budget` false calls (boundary block shared)."""
    order = np.argsort(-scores, kind="stable")
    s, t, w = scores[order], truth[order], weights[order]
    starts = np.r_[0, 1 + np.flatnonzero(s[1:] != s[:-1])]
    tp, fp = np.add.reduceat(w * t, starts), np.add.reduceat(w * (1 - t), starts)
    cum = fp.cumsum()
    b = np.searchsorted(cum, budget, side="right")
    out = tp[:b].sum()
    if b < len(tp):
        out += tp[b] * (budget - (cum[b - 1] if b else 0)) / fp[b]
    return float(out)


train, dev, test = (tab[tab["split"] == s].reset_index(drop=True) for s in ("train", "dev", "test"))
xt = raw(train)
med = np.nanmedian(xt, axis=0)
mean, sd = xt.mean(axis=0), xt.std(axis=0)
w = ridge_logit((xt - mean) / sd, train["truth"].to_numpy(), np.zeros(len(FEATURES) + 1))


def eta(df):
    return w[0] + np.sum((raw(df) - mean) / sd * w[1:], axis=1)


cal = ridge_logit(eta(dev)[:, None], dev["truth"].to_numpy(), [0.0, 1.0])     # slope shrunk toward one


def prob(df):
    return sigmoid(cal[0] + cal[1] * eta(df))


y_dev = dev["truth"].to_numpy()
dev_fp = int(((dev["rule_call"] == 1) & (dev["truth"] == 0)).sum())
thr = {"model": cutoff(prob(dev), y_dev, dev_fp), "reads": cutoff(dev["unique_reads"].to_numpy(float), y_dev, dev_fp)}

truth = test["truth"].to_numpy()
score = {"rule": test["rule_call"].to_numpy(float), "reads": test["unique_reads"].to_numpy(float), "model": prob(test)}
call = {"rule": score["rule"] >= 1, "reads": score["reads"] >= thr["reads"], "model": score["model"] >= thr["model"]}
locked = {m: (int((c & (truth == 1)).sum()), int((c & (truth == 0)).sum())) for m, c in call.items()}
n_samples = test["sample_id"].nunique()


def matched(wts):
    rule = wts * score["rule"]
    fp = float(np.sum(rule * (1 - truth)))
    return np.array([np.sum(rule * truth), matched_tp(score["reads"], truth, wts, fp),
                     matched_tp(score["model"], truth, wts, fp)]), fp


totals, rule_fp = matched(np.ones(len(test)))
units = sorted(test["unit_id"].unique())
row_unit = test["unit_id"].map({u: i for i, u in enumerate(units)}).to_numpy()
per_unit = np.bincount([units.index(u) for u in test.drop_duplicates("sample_id")["unit_id"]], minlength=len(units))
key = ("toy", "test", "all")                                      # the same random stream as `evaluate`
rng = np.random.default_rng(np.random.SeedSequence(104729, spawn_key=tuple(
    hashlib.sha256(json.dumps(key).encode()).digest())))
draws = np.empty((1000, 3))
for b in range(1000):
    mult = np.bincount(rng.integers(len(units), size=len(units)), minlength=len(units))
    draws[b] = matched(mult[row_unit].astype(float))[0] / (mult @ per_unit)
ci = np.quantile(draws[:, 2] - draws[:, 0], [0.025, 0.975])
ci_reads = np.quantile(draws[:, 2] - draws[:, 1], [0.025, 0.975])

p_test = score["model"]
bins = np.minimum((p_test * 10).astype(int), 9)
curve = pd.DataFrame([{"mean": p_test[bins == i].mean(), "obs": truth[bins == i].mean(), "n": int((bins == i).sum())}
                      for i in np.unique(bins)])
brier = float(np.mean((p_test - truth) ** 2))

# ---- drawing ------------------------------------------------------------------------------------------------
fig, ax = ss.slide("A calibrated confidence score for newly recovered taxa",
                   "Benchmark only: the probability is an added report column, and counts and existing calls stay "
                   "as they are. Toy numbers, not a performance estimate.")


def table(x0, y0, header, rows, widths, aligns, row_h=4.5):
    """A table with three thin rules; numbers right-aligned. Returns the y of the bottom rule."""
    w_all = sum(widths)
    ss.line(ax, (x0, y0), (x0 + w_all, y0), lw=0.8)
    ss.line(ax, (x0, y0 - row_h), (x0 + w_all, y0 - row_h))
    for k, row in enumerate([header, *rows]):
        cx = x0
        for cell, wd, al in zip(row, widths, aligns):
            ss.text(ax, cx + 0.8 if al == "left" else cx + wd - 0.8, y0 - row_h * (k + 0.5), cell, "small", ha=al)
            cx += wd
    yb = y0 - row_h * (len(rows) + 1)
    ss.line(ax, (x0, yb), (x0 + w_all, yb), lw=0.8)
    return yb


plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})

# a: evidence and splits
ss.panel(ax, 8, 118, "a")
ss.text(ax, 13, 118, "Evidence columns and data splits")
ss.text(ax, 8, 111.5, "Model inputs, one row per sample and candidate taxon", "small")
ss.text(ax, 10, 107.3, "unique_reads as log(1 + n), unique_fraction, breadth", "small")
ss.text(ax, 10, 103.1, "optional: bootstrap_cv, identity, score_margin, tail_p", "small")
ss.text(ax, 10, 98.9, "missing: training median; then centered and scaled", "small")
ss.text(ax, 8, 93.5, "Not inputs: truth, rule_call, rank, split, source_genomes,", "small")
ss.text(ax, 8, 89.5, "reference_status", "small")


def n_of(df):
    return f"{df['sample_id'].nunique()} samples, {len(df)} candidates"


steps = [(f"train: {n_of(train)}", "fit ridge logistic regression", LEARNED),
         (f"dev: {n_of(dev)}", "recalibrate; fix thresholds at the rule's false calls", LEARNED),
         (f"test: {n_of(test)}", "simulation, some taxa held out of the reference", "white"),
         ("external: none in the toy", "Zymo even and log, field cohorts", "white")]
y = 87
for k, (head, sub, edge) in enumerate(steps):
    y -= 14
    ss.box(ax, 8, y, 72, 10.5, head, sub, bold=False, edge=LEARNED if edge == LEARNED else ss.INK,
           lw=1.2 if edge == LEARNED else ss.LW)
    if k:
        ss.arrow(ax, (44, y + 14), (44, y + 10.5))
ss.text(ax, 8, 25.5, "Colored frame: rows the model learns from. Test and", "small")
ss.text(ax, 8, 21.5, "external rows are scored once, with weights and thresholds fixed.", "small")
ss.text(ax, 8, 15.5, "A sample, unit or source genome found in two splits stops", "small")
ss.text(ax, 8, 11.5, "the run. Zymo data are accepted only as external.", "small")

# b: worked example
ss.panel(ax, 88, 118, "b")
ss.text(ax, 93, 118, "Scores of test candidates")
ss.text(ax, 88, 111.5, r"$p = \sigma(a + b\,\eta)$,   $\eta = w_0 + w_1 z_{reads} + w_2 z_{fraction} + w_3 z_{breadth}$", "small")
ss.text(ax, 88, 107, f"train: w = {w[0]:.2f}, {w[1]:.2f}, {w[2]:.2f}, {w[3]:.2f}      dev: a = {cal[0]:.2f}, b = {cal[1]:.2f}"
        .replace("-", "−"), "small")
picks = []
view = test.assign(p=p_test)
for rule, tr, hi in ((1, 1, True), (1, 0, False), (1, 0, False), (0, 1, True), (0, 1, True), (0, 0, False), (0, 1, False)):
    cand = view[(view.rule_call == rule) & (view.truth == tr) & ((view.p >= thr["model"]) == hi)
                & ~view.index.isin(picks)]
    if len(cand):
        picks.append(cand.index[0])
rows = [[f"{k + 1}", f"{int(r.unique_reads)}", f"{r.unique_fraction:.2f}", f"{r.breadth:.2f}",
         "yes" if r.rule_call else "no", f"{r.p:.2f}", "present" if r.truth else "absent"]
        for k, r in enumerate(view.loc[picks].itertuples())]
yb = table(88, 102.5, ["", "unique reads", "unique fraction", "breadth", "rule", "p", "truth"], rows,
           [5, 15, 18, 12, 8, 9, 12], ["left", "right", "right", "right", "right", "right", "right"])
ss.text(ax, 88, yb - 4.5, rf"The model reports a candidate when p $\geq$ {thr['model']:.2f}. This threshold gave", "small")
ss.text(ax, 88, yb - 8.5, f"{dev_fp} false calls on dev, the same number as the existing rule.", "small")
y = yb - 15.5
ss.text(ax, 88, y, f"All {len(test)} test candidates, {n_samples} samples", "body")
ss.text(ax, 126, y - 5.2, "fixed thresholds", "small", ha="center")
ss.text(ax, 155.5, y - 5.2, f"at {rule_fp:.0f} false calls", "small", ha="center")
ss.line(ax, (113, y - 7.6), (139, y - 7.6))
ss.line(ax, (145, y - 7.6), (167, y - 7.6))
rows = [[lab, str(locked[m][0]), str(locked[m][1]), f"{totals[i]:.0f}"]
        for i, (m, lab) in enumerate((("rule", "existing rule"), ("reads", "unique-read ranking"), ("model", "model")))]
yb = table(88, y - 7.6, ["method", "correct", "false", "correct"], rows, [27, 12, 12, 30],
           ["left", "right", "right", "right"])
ss.swatch(ax, 99, y - 7.6 - 4.5 * 3.5, "learned")
d = (totals[2] - totals[0]) / n_samples
ss.text(ax, 88, yb - 4.5, f"Model minus rule at equal false calls: {d:+.3f} correct per sample".replace("-", "−"), "small")
ss.text(ax, 88, yb - 8.5, f"(95% interval {ci[0]:.2f} to {ci[1]:.2f}; 1,000 paired bootstrap draws of units).", "small")
ss.text(ax, 88, yb - 12.5, f"Model minus read ranking: interval {ci_reads[0]:.2f} to {ci_reads[1]:.2f}.".replace("-", "−"), "small")

# c: reliability
ss.panel(ax, 176, 118, "c")
ss.text(ax, 181, 118, "Is the probability calibrated?")
axp = ss.inset(fig, 190, 70, 44, 40)
axp.plot([0, 1], [0, 1], color=GREY, lw=0.6, linestyle=(0, (3, 2)))
sns.lineplot(data=curve, x="mean", y="obs", color=LEARNED, marker="o", markersize=4, lw=1.0, ax=axp)
axp.set_xlim(0, 1.02)
axp.set_ylim(0, 1.05)
axp.set_xticks([0, 0.5, 1])
axp.set_yticks([0, 0.5, 1])
axp.set_xlabel("Mean predicted probability")
axp.set_ylabel("Observed fraction present")
ss.text(ax, 176, 57, f"Test candidates in tenths of p; dashed line: perfect. Brier {brier:.2f}.", "small")
ss.text(ax, 176, 50, "Decision on held-out data", "body")
lines = ["eligible_for_figure_review: the interval lies above zero",
         "against both baselines in the test set, its reference-",
         "holdout part and every named external truth cohort,",
         "and the fixed threshold adds correct calls, not false ones.",
         "retain_existing_figure: any of these fails.",
         "pending_independent_evidence: a cohort is missing.",
         "The toy has no external cohort, so it stays pending."]
for k, s in enumerate(lines):
    ss.text(ax, 176, 45 - 4.2 * k + (0 if k < 4 else -1.5 if k < 6 else -3), s, "small")
ss.save(fig, __file__)
