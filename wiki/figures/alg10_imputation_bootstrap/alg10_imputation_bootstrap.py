"""Slide 10: uncertainty of the assignment - posterior realizations, read bootstrap, confidence classes."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
tab = pd.read_csv(HERE / "input" / "classes.tsv", sep="\t", keep_default_na=False)
feat = pd.read_csv(HERE / "input" / "features.tsv", sep="\t", dtype={"mixed_identity": str})
P = pd.read_csv(HERE / "input" / "parameters.tsv", sep="\t").set_index("name")["value"]
B, R, SEED, INDEX = int(P["bootstraps"]), int(P["realizations"]), int(P["seed"]), int(P["sample_index"])
PRIOR = float(P["prior"])
CUT, HIGH_UF, HIGH_CV, LOW_CV = (float(P[k]) for k in ("unique_fraction_cut", "high_unique_fraction", "high_cv", "low_cv"))
MIN_UNIQUE, MAX_FOLD, MIN_MEAN = int(P["min_unique"]), float(P["max_fold"]), float(P["min_mean_for_cv"])

classes = {tuple(c.split(";")) if c else (): int(n) for c, n in zip(tab["candidates"], tab["fragments"])}
features = list(feat["feature_id"])
total = sum(classes.values())
multi = [k for k in classes if len(k) > 1]
# the toy group is laminar (its shared classes do not overlap), so the closed form of em._Tree applies
assert all(not set(a) & set(b) for a in multi for b in multi if a != b)


# ---------------------------------------------------------------- the algorithm (after em.py, uncertainty.py)
def expected_counts(cls: dict) -> dict:
    """em.expected_counts for disjoint shared classes: a shared class is split by its candidates' own reads
    (evenly when none has a read)."""
    out = {t: 0.0 for t in features}
    for k, n in cls.items():
        if len(k) == 1:
            out[k[0]] += n
    for k, n in cls.items():
        if len(k) > 1:
            own = np.array([cls.get((t,), 0) for t in k], dtype=float)
            share = own / own.sum() if own.sum() > 0 else np.full(len(k), 1 / len(k))
            for t, s in zip(k, share):
                out[t] += n * s
    return out


def realizations(cls: dict, m: int, rng) -> list:
    """em.imputations for this laminar group: Dirichlet shares from the candidates' own reads plus the prior,
    then the shared reads as one multinomial draw of whole reads (em._Tree.flow with draw=True)."""
    out = []
    for _ in range(m):
        d = {k[0]: n for k, n in cls.items() if len(k) == 1}
        for k in (k for k in cls if len(k) > 1):
            below = cls[k] + sum(cls.get((t,), 0) for t in k)
            rng.dirichlet(np.array([PRIOR * len(k) + below]))               # the root node of the tree: one child
            phi = rng.dirichlet(np.array([PRIOR + cls.get((t,), 0) for t in k]))
            for t, x in zip(k, rng.multinomial(cls[k], phi)):
                d[t] = d.get(t, 0) + int(x)
        out.append(d)
    return out


def resample_classes(cls: dict, rng) -> dict:
    """uncertainty.resample_classes: one multinomial over the classes sorted by candidate tuple, unmapped included."""
    keys = sorted(cls)
    n = np.array([cls[k] for k in keys], dtype=np.int64)
    draw = rng.multinomial(int(n.sum()), n / n.sum())
    return {k: int(d) for k, d in zip(keys, draw) if d}


def classify(uf, unique, em_total, cv, identity, mixed):
    """uncertainty.classify."""
    em_driven = uf < CUT
    if em_driven or unique < MIN_UNIQUE or (not np.isnan(cv) and cv > LOW_CV) or em_total > MAX_FOLD * unique:
        return "low"
    if uf >= HIGH_UF and not np.isnan(cv) and cv <= HIGH_CV and identity in ("same", "reference") and not mixed:
        return "high"
    return "moderate"


mapped = {k: n for k, n in classes.items() if k}
point = expected_counts(mapped)
reals = realizations(mapped, R, np.random.default_rng([SEED, 4, INDEX]))
rng = np.random.default_rng([SEED, 3, INDEX])
reps = [resample_classes(classes, rng) for _ in range(B)]
boots = [expected_counts({k: n for k, n in rep.items() if k}) for rep in reps]
bm = np.array([[b[f] for f in features] for b in boots])
rm = np.array([[r.get(f, 0) for f in features] for r in reals])
mean, sd = bm.mean(axis=0), bm.std(axis=0, ddof=1)
lo, hi = np.percentile(bm, [2.5, 97.5], axis=0)
cv = np.where(mean >= MIN_MEAN, sd / np.where(mean > 0, mean, 1), np.nan)
unique = np.array([classes.get((f,), 0) for f in features], dtype=float)
em_v = np.array([point[f] for f in features])
uf = unique / em_v
conf = [classify(uf[i], unique[i], em_v[i], cv[i], feat["identity_class"][i], feat["mixed_identity"][i] == "True")
        for i in range(len(features))]


# ---------------------------------------------------------------- drawing
def table(ax, x, y, header, rows, widths, aligns, row_h=4.3, rule_after=()):
    w = sum(widths)
    xs = np.cumsum([0, *widths])

    def cells(vals, yy):
        for j, v in enumerate(vals):
            if aligns[j] == "r":
                ss.text(ax, x + xs[j + 1] - 1.0, yy, v, "small", ha="right")
            else:
                ss.text(ax, x + xs[j] + 1.0, yy, v, "small")
    ss.line(ax, (x, y), (x + w, y), lw=0.8)
    cells(header, y - row_h / 2 - 0.1)
    ss.line(ax, (x, y - row_h - 0.3), (x + w, y - row_h - 0.3), lw=0.4)
    yy = y - row_h - 0.6
    for i, r in enumerate(rows):
        cells(r, yy - row_h / 2)
        yy -= row_h
        if i in rule_after:
            ss.line(ax, (x, yy), (x + w, yy), lw=0.3, dashed=True)
    ss.line(ax, (x, yy - 0.2), (x + w, yy - 0.2), lw=0.8)
    return yy - 0.2


def para(ax, x, y, lines, dy=3.6):
    for i, s in enumerate(lines):
        ss.text(ax, x, y - dy * i, s, "small")
    return y - dy * len(lines)


def name(k):
    return "; ".join(k) if k else "(none)"


fig, ax = ss.slide("How sure is the assignment: realizations, read bootstrap and a confidence class",
                   "One sample, three targets. The EM count is one estimate; these steps show how far it could move.")

# ---- a
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Realizations: every shared read goes to one target")
keys = sorted(classes)
ya = table(ax, 8, 115, ["candidates", "fragments"], [(name(k), str(classes[k])) for k in keys] +
           [("input fragments", str(total))], [46, 32], ["l", "r"], rule_after=(len(keys) - 1,))
k = multi[0]
own = [classes[(t,)] for t in k]
y = para(ax, 8, ya - 4.5, [
    f"1  Shares of {k[0]} and {k[1]} from their own reads and the prior {PRIOR:g}:",
    f"    Dirichlet({own[0]} + {PRIOR:g}, {own[1]} + {PRIOR:g})",
    f"2  The {classes[k]} shared reads as whole reads: multinomial({classes[k]}, shares)",
])
real_rows = [("EM count", *[f"{point[f]:.2f}" for f in features])]
real_rows += [(f"realization {i + 1}", *[str(int(v)) for v in rm[i]]) for i in range(4)]
real_rows += [(f"mean of {R}", *[f"{v:.2f}" for v in rm.mean(axis=0)]),
              (f"SD of {R}", *[f"{v:.2f}" for v in rm.std(axis=0, ddof=1)])]
yr = table(ax, 8, y - 1.5, ["", *features], real_rows, [33, 15, 15, 15], ["l", "r", "r", "r"], rule_after=(0, 4))
para(ax, 8, yr - 4.5, [
    f"Classes that cross: a Gibbs chain of the same two draws, {int(P['sweeps'])} sweeps.",
    f"em-uncertainty --realizations {R}; panel-quant --imputations M writes",
    "such tables for da --imputations (pooled with Rubin's rules).",
])

# ---- b
ss.panel(ax, 92, 119, "b")
ss.text(ax, 97, 119, "Read bootstrap: draw the sample again, fit again")
y = para(ax, 92, 113.5, [
    f"Each replicate draws all {total} input fragments with replacement: one",
    f"multinomial({total}, class fragments / {total}), unmapped reads included.",
    "The EM is then fitted again on the drawn classes.",
])
nshow = 4
head = ["replicate", *[name(k) for k in keys], *[f"EM {f}" for f in features]]
rows = [(str(i + 1), *[str(reps[i].get(k, 0)) for k in keys], *[f"{boots[i][f]:.1f}" for f in features])
        for i in range(nshow)]
yb = table(ax, 92, y - 1.5, head, rows, [12, 10, 8, 9, 7, 8, 10, 9, 9], ["r"] * len(head))
ss.text(ax, 92, yb - 5.5, f"Summary of {B} replicates (em_bootstrap_abundance.tsv)")
srows = [(f, f"{em_v[i]:.2f}", f"{mean[i]:.2f}", f"{sd[i]:.2f}", f"{lo[i]:.2f}", f"{hi[i]:.2f}", f"{cv[i]:.3f}")
         for i, f in enumerate(features)]
ys = table(ax, 92, yb - 9, ["feature", "em", "boot_mean", "boot_sd", "boot_p2_5", "boot_p97_5", "boot_cv"], srows,
           [9, 11, 14, 12, 13.5, 14.5, 10], ["l"] + ["r"] * 6)
para(ax, 92, ys - 4.5, [
    f"em-uncertainty --bootstraps {B} --seed {SEED} (defaults).",
    f"boot_cv = boot_sd / boot_mean, given when boot_mean is at least {MIN_MEAN:g}.",
    "taxa-uncertainty draws the classifier's classes and its other reads",
    "in the same way; for a merged table of the unclassified reads one",
    "multinomial covers the classifier side and the panel side together.",
    "The replicates describe one library: they are not biological",
    "replicates and add no samples to a test.",
])

# ---- c
ss.panel(ax, 180, 119, "c")
ss.text(ax, 185, 119, "Spread and confidence class")
pax = ss.inset(fig, 195, 80, 48, 32)
long = pd.DataFrame({"target": np.repeat(features, B), "ratio": (bm / em_v).T.ravel()})
np.random.seed(SEED)  # Seaborn uses the global generator for horizontal jitter.
sns.stripplot(data=long, x="target", y="ratio", color=ss.COLOR["ours"], size=1.6, jitter=0.25, ax=pax)
pax.axhline(1, color=ss.INK, lw=0.5, ls=(0, (3, 2)))
pax.set_xlabel("")
pax.set_ylabel("bootstrap count / EM count")
ss.text(ax, 180, 71, "Confidence of each feature (totals over samples)")
crow = [(f, f"{unique[i]:.0f}", f"{uf[i]:.3f}", f"{cv[i]:.3f}", feat["identity_class"][i], conf[i])
        for i, f in enumerate(features)]
yc = table(ax, 180, 67.5, ["feature", "unique", "fraction", "boot_cv", "class", "confidence"], crow,
           [10, 10, 12, 11, 9, 15], ["l", "r", "r", "r", "l", "l"])
para(ax, 180, yc - 4.5, [
    "fraction = unique / EM fragments (unique_fraction).",
    f"low: fraction < {CUT:g} (--unique-fraction-cut; em_driven), or",
    f"  unique < {MIN_UNIQUE}, or boot_cv > {LOW_CV:g}, or EM > {MAX_FOLD:g} \u00d7 unique.",
    f"high: not low, fraction at least {HIGH_UF:g}, boot_cv at most {HIGH_CV:g},",
    "  identity class same or reference, not mixed_identity.",
    "moderate: everything else.",
    "The classes are descriptive labels, not probabilities.",
])
ss.save(fig, __file__)
print(point, reals[:4], reps[:2], conf)
