"""Slide 23: sample QC anomaly rank (robust Mahalanobis distance to a reference) against the existing rule."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
tab = pd.read_csv(HERE / "input" / "qc_samples.tsv", sep="\t")
HUBER_CLIP = 3.5
MIN_CONFIRMED = 5                                   # MIN_CONFIRMED_FOR_REVIEW_ADOPTION
SHORT = ["reads", "host", "unique"]
LEARNED, GREY, LIGHT, INK = ss.COLOR["learned"], ss.GREY, ss.LIGHT, ss.INK

# ---- the algorithm on the toy data (follows benchmarks/qc_anomaly/model.py and evaluation.py) --------------


def features(df):
    def logit(p):
        p = np.clip(p, 1e-6, 1 - 1e-6)
        return np.log(p / (1 - p))
    return np.column_stack([np.log1p(df["total_reads"].to_numpy(float)), logit(df["host_fraction"].to_numpy(float)),
                            logit(df["unique_support_fraction"].to_numpy(float))])


def robust_scale(res):
    mad = 1.4826 * np.median(np.abs(res - np.median(res, axis=0)), axis=0)
    return np.where(mad > 1e-6, mad, np.maximum(np.std(res, axis=0), 1e-3))


def ledoit_wolf(z):
    n, p = z.shape
    s = (z.T @ z) / n
    mu = np.trace(s) / p
    target = mu * np.eye(p)
    delta2 = np.sum((s - target) ** 2) / p
    beta2 = min(delta2, max(0.0, (np.sum(np.sum(z * z, axis=1) ** 2) - n * np.sum(s ** 2)) / (n * n * p)))
    k = float(np.clip(beta2 / delta2, 1e-3, 1.0))
    return (1 - k) * s + k * target, k


ref = tab[tab["split"].isin(["train", "reference"]) & (tab["independent_qc_status"] != "confirmed_anomaly")]
ref = ref.reset_index(drop=True)
test = tab[tab["split"].isin(["test", "external"])].reset_index(drop=True)
x = features(ref)
batches = sorted(ref["batch_id"].unique())
row_b = ref["batch_id"].map({b: i for i, b in enumerate(batches)}).to_numpy()
meds = np.array([np.median(x[row_b == i], axis=0) for i in range(len(batches))])
counts = np.array([np.sum(row_b == i) for i in range(len(batches))], float)
mu = np.median(meds, axis=0)                                     # median of the batch medians
within_var = robust_scale(x - meds[row_b]) ** 2
between_raw = np.sum((meds - mu) ** 2, axis=0) / (len(batches) - 1)
kappa = within_var / np.maximum(between_raw, 0.25 * within_var)
offsets = counts[:, None] / (counts[:, None] + kappa[None, :]) * (meds - mu)   # shrunken batch offsets
res = x - (mu + offsets[row_b])
cov_between = np.diag(np.sum(offsets ** 2, axis=0) / (len(batches) - 1))
scale = robust_scale(res)
z = np.clip(res / scale, -HUBER_CLIP, HUBER_CLIP)
z = z - z.mean(axis=0)
cov_z, shrink = ledoit_wolf(z)
cov_within = scale[:, None] * cov_z * scale[None, :]

cov = cov_within + cov_between                                   # the held-out batch is new: no offset, full between-batch variance
sd = np.sqrt(np.diag(cov))
corr = cov / np.outer(sd, sd)
zt = (features(test) - mu) / sd
q = np.linalg.solve(corr, zt.T).T
score = np.sqrt(np.maximum(0.0, np.sum(zt * q, axis=1)))
eff = np.where(zt >= 0, 1.0, -1.0) * np.sqrt(np.maximum(0.0, zt * q))          # signed share of each metric


def attribution(i):
    order = sorted(range(3), key=lambda j: (-abs(eff[i, j]), -abs(zt[i, j]), j))
    keep = [j for j in order if abs(eff[i, j]) >= 1.0][:2] or order[:1]
    return ", ".join(f"{SHORT[j]} {eff[i, j]:+.1f}".replace("-", "−") for j in keep)


test = test.assign(score=score)
rank = test.sort_values(["score", "sample_id"], ascending=[False, True]).index.to_list()
status = test["independent_qc_status"].to_numpy()
conf, norm = status == "confirmed_anomaly", status == "normal"
rule = test["rule_flag"].to_numpy() == 1
k_rule = int(rule.sum())
top = np.zeros(len(test), bool)
top[rank[:k_rule]] = True
found = {"rule": (int((rule & conf).sum()), int((rule & norm).sum())), "model": (int((top & conf).sum()), int((top & norm).sum()))}
n_conf = int(conf.sum())
# detections of the rank when it is allowed the rule's number of false alarms (no ties in the toy)
fa, matched = 0, 0
for i in rank:
    if norm[i]:
        fa += 1
        if fa > found["rule"][1]:
            break
    matched += int(conf[i])
extra = matched - found["rule"][0]
verdict = "ranking_for_human_review_only" if n_conf >= MIN_CONFIRMED and extra > 0 else "do_not_adopt_auto_exclusion"

# ---- drawing ------------------------------------------------------------------------------------------------
fig, ax = ss.slide("Ranking samples for QC review by a multivariate anomaly score",
                   "Benchmark only: the score orders samples for a person to check and never excludes one. "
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


# a: metrics and reference model
ss.panel(ax, 8, 118, "a")
ss.text(ax, 13, 118, "QC metrics and the reference")
ss.text(ax, 8, 111.5, "Model inputs, one row per sample", "small")
ss.text(ax, 10, 107.3, "total_reads as log(1 + n); as logit: host_fraction,", "small")
ss.text(ax, 10, 103.1, "rrna_fraction, unclassified_fraction,", "small")
ss.text(ax, 10, 98.9, "unique_support_fraction; duplication_rate", "small")
ss.text(ax, 8, 93.5, "Not inputs: rule_flag, independent_qc_status", "small")
n_b = len(batches)
ss.box(ax, 8, 76, 70, 11.5, f"train, reference: {len(ref)} clean samples, {n_b} batches",
       "one reference per domain and assay", bold=False, edge=LEARNED, lw=1.2)
ss.arrow(ax, (43, 76), (43, 72.5))
ss.box(ax, 8, 61, 70, 11.5, f"test, external: {len(test)} samples, a new batch",
       "distance to the reference = anomaly score", bold=False)
ss.text(ax, 8, 55, "The reference of a stratum", "small")
ss.text(ax, 10, 50.8, "center: median of the batch medians", "small")
ss.text(ax, 10, 46.6, f"scale: MAD; residuals clipped at {HUBER_CLIP} scales", "small")
ss.text(ax, 10, 42.4, f"covariance: Ledoit-Wolf shrinkage ({shrink:.2f} in the toy)", "small")
ss.text(ax, 10, 38.2, "batch shifts: shrunk offsets and a between-batch", "small")
ss.text(ax, 10, 34.0, "variance, so a new batch is not flagged as a whole", "small")
ss.text(ax, 8, 27.5, "Confirmed anomalies are left out of the reference.", "small")
ss.text(ax, 8, 23.3, "A sample_id, unit_id or batch_id shared by training", "small")
ss.text(ax, 8, 19.1, "and held-out rows stops the run. The truth is the lab's", "small")
ss.text(ax, 8, 14.9, "own QC record, never the alerts of the existing rule.", "small")

# b: worked example
ss.panel(ax, 84, 118, "b")
ss.text(ax, 89, 118, "Eight held-out samples, highest score first")
ss.text(ax, 84, 111.5, r"score$^2 = z^{\mathrm{T}} R^{-1} z$,   $z$ = (value $-$ center) / SD,   $R$ = correlation of the metrics", "small")
rows = []
for i in rank:
    r = test.loc[i]
    rows.append([r.sample_id, f"{r.total_reads / 1e6:.1f}", f"{r.host_fraction:.2f}", f"{r.unique_support_fraction:.2f}",
                 "alert" if r.rule_flag else "", f"{r.score:.2f}", attribution(i),
                 {"confirmed_anomaly": "anomaly", "pending_review": "pending", "normal": "normal"}[r.independent_qc_status]])
yb = table(84, 107, ["", "reads\n(M)", "host\nfraction", "unique\nsupport", "existing\nrule", "anomaly\nscore",
                     "largest deviations (z)", "lab QC\nrecord"], rows, [7, 10, 11, 11, 11, 11, 30, 14],
           ["left", "right", "right", "right", "right", "right", "left", "left"], head_h=8)
ss.line(ax, (84, yb + 4.5 * (len(rows) - k_rule)), (84 + 105, yb + 4.5 * (len(rows) - k_rule)), lw=0.4, dashed=True)
y = yb - 6
ss.text(ax, 84, y, f"Review budget: {k_rule} samples, the number of rule alerts (dashed line)", "body")
rows = [["existing rule", str(found["rule"][0]), str(found["rule"][1]), str(n_conf - found["rule"][0])],
        [f"anomaly score, top {k_rule}", str(found["model"][0]), str(found["model"][1]), str(n_conf - found["model"][0])]]
yb2 = table(84, y - 4.5, ["method", "confirmed\nanomalies found", "false alarms\non normal", "anomalies\nmissed"], rows,
            [36, 24, 22, 20], ["left", "right", "right", "right"], head_h=8)
ss.swatch(ax, 113, yb2 + 2.25, "learned")
ss.text(ax, 84, yb2 - 4.5, "S4 passes every single-metric limit of the rule, but a high host", "small")
ss.text(ax, 84, yb2 - 8.5, "fraction with high unique support is absent from the reference. S3 is", "small")
ss.text(ax, 84, yb2 - 12.5, "the opposite: one metric trips the rule, the combination is ordinary.", "small")
ss.text(ax, 84, yb2 - 16.5, "The pending sample is ranked but not counted as found or false.", "small")

# c: scatter
ss.panel(ax, 194, 118, "c")
ss.text(ax, 199, 118, "Two metrics together")
axp = ss.inset(fig, 206, 66, 40, 40)
both = pd.concat([ref.assign(Set="reference"), test.assign(Set="held-out batch")], ignore_index=True)
sns.scatterplot(data=both, x="host_fraction", y="unique_support_fraction", hue="Set", palette=[GREY, LEARNED],
                hue_order=["reference", "held-out batch"], s=14, linewidth=0, ax=axp)
axp.set_xlabel("Host fraction")
axp.set_ylabel("Unique support fraction")
axp.set_xlim(0.4, 1.0)
axp.set_ylim(0.15, 0.8)
for name, dx, dy in (("S4", 0.015, 0.03), ("S3", -0.075, 0.035), ("S7", -0.03, -0.065)):
    r = test[test.sample_id == name].iloc[0]
    axp.text(r.host_fraction + dx, r.unique_support_fraction + dy, name, fontsize=7)
axp.legend(frameon=False, title=None, loc="lower left", bbox_to_anchor=(-0.3, 1.02), ncol=2, columnspacing=1.0,
           handletextpad=0.2, borderaxespad=0)
ss.text(ax, 194, 52, "Recommendation written by evaluate", "body")
lines = ["ranking_for_human_review_only needs",
         rf"$\geq$ {MIN_CONFIRMED} units with a confirmed anomaly, a",
         "normal unit, and more anomalies found",
         "at the rule's false alarms.",
         "Otherwise do_not_adopt_auto_exclusion.",
         "Automatic exclusion is never an outcome.",
         f"Toy: {n_conf} confirmed, {extra} more found:",
         f"{verdict}."]
for k, s in enumerate(lines):
    ss.text(ax, 194, 47 - 4.2 * k - (1.5 if k >= 5 else 0), s, "small")
ss.save(fig, __file__)
