"""Slide 12: --merge-mode joint-em, one EM over the classifier classes and the projected panel classes."""
import sys
from pathlib import Path

import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
IN = HERE / "input"
RH = 4.7


def read(name):
    return pd.read_csv(IN / name, sep="\t", dtype=str, keep_default_na=False)


def num(v, d=2):
    return f"{round(float(v), d):g}"


def table(ax, x, y, widths, header, rows, aligns, rules=()):
    """Thin-rule table; a cell that starts with ` is set in the fixed-width font. Returns the bottom y."""
    total = sum(widths)
    ss.line(ax, (x, y), (x + total, y))
    for i, row in enumerate([header] + list(rows)):
        yc = y - RH * (i + 0.5)
        cx = x
        for cell, w, al in zip(row, widths, aligns):
            ss.text(ax, cx + 0.8 if al == "left" else cx + w - 0.8, yc, cell.lstrip("`"), "small", ha=al,
                    mono=cell.startswith("`"))
            cx += w
        if i == 0 or i in rules:
            ss.line(ax, (x, y - RH * (i + 1)), (x + total, y - RH * (i + 1)), lw=0.4)
    yb = y - RH * (len(rows) + 1)
    ss.line(ax, (x, yb), (x + total, yb))
    return yb


def em_counts(classes):
    """Maximum-likelihood expected reads per candidate from {candidates: reads} (plain EM, to convergence)."""
    targets = sorted({t for c in classes for t in c})
    theta = {t: 1.0 / len(targets) for t in targets}
    total = sum(classes.values())
    cnt = {}
    for _ in range(100000):
        cnt = dict.fromkeys(targets, 0.0)
        for c, n in classes.items():
            s = sum(theta[t] for t in c)
            for t in c:
                cnt[t] += n * theta[t] / s
        new = {t: cnt[t] / total for t in targets}
        done = max(abs(new[t] - theta[t]) for t in targets) < 1e-14
        theta = new
        if done:
            break
    return {t: round(v, 6) for t, v in cnt.items()}


def braces(key):
    return "{" + ", ".join(key) + "}"


# ---- the example -----------------------------------------------------------------------------------------------
def classes_of(name):
    df = read(name)
    return {tuple(c.split(";")) if c else (): int(n) for c, n in zip(df["candidates"], df["fragments"])}


t_cls = classes_of("classifier_classes.tsv")
p_all = classes_of("panel_classes.tsv")
unmapped = p_all.pop((), 0)
plan = read("collapsed.tsv").set_index("feature_id")


def project(c):
    """A panel candidate in the joint token space (joint_em.panel_token_map / project_panel_candidate)."""
    if c.startswith("decoy_"):
        return "#panel_decoy|" + c
    if c in plan.index and plan.loc[c, "status"] == "collapsed":
        return plan.loc[c, "rank_taxid"]
    return "#panel|" + c


def row_of(tok):
    """Output row of a token; None for a decoy (joint_em.target_feature_id, without the namespace)."""
    if tok.startswith("#panel|"):
        return tok[len("#panel|"):]
    return None if tok.startswith("#") else tok


p_proj = {}
for c, n in p_all.items():
    k = tuple(sorted({project(x) for x in c}))
    p_proj[k] = p_proj.get(k, 0) + n
joint = dict(t_cls)
for k, n in p_proj.items():
    joint[k] = joint.get(k, 0) + n

# posthoc: one fit per side, panel features then moved into their taxon rows
fit_t, fit_p = em_counts(t_cls), em_counts(p_all)
posthoc = dict(fit_t)
for f, v in fit_p.items():
    if f.startswith("decoy_"):
        continue
    r = row_of(project(f))
    posthoc[r] = posthoc.get(r, 0.0) + v
# joint-em: one fit of the summed classes
fit_j = em_counts(joint)
joint_rows = {}
for tok, v in fit_j.items():
    if row_of(tok) is not None:
        joint_rows[row_of(tok)] = joint_rows.get(row_of(tok), 0.0) + v
# collapsed.tsv under joint-em: the panel reads of each feature, every panel class divided at the joint shares
# (taxa.merge_with_panel; in this example every token of a class stands for one feature)
panel_at_joint = {}
for c, n in p_all.items():
    w = {x: fit_j[project(x)] for x in c}
    for x in c:
        if x in plan.index:
            panel_at_joint[x] = panel_at_joint.get(x, 0.0) + n * w[x] / sum(w.values())
rows_out = sorted(posthoc)
n_cls, n_pan = sum(t_cls.values()), sum(p_all.values()) + unmapped
rest = unmapped + sum(n for k, n in p_all.items() if all(c.startswith("decoy_") for c in k))
assert abs(sum(posthoc.values()) - sum(joint_rows.values())) < 1e-4, "both modes place the same reads"
assert abs(sum(joint_rows.values()) + rest - n_cls - n_pan) < 1e-4, "the reads of the sample are all accounted for"

# ---- the slide -------------------------------------------------------------------------------------------------
fig, ax = ss.slide("Joint EM: one fit for the classifier reads and the panel reads of a taxon",
                   "taxa-table --merge-panel --merge-mode joint-em sums the read classes of both sides before the "
                   "EM; the default, posthoc, fits each side and adds the tables.")

# a: the two class tables
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Read classes of one sample", "body")
ss.swatch(ax, 8, 113, "classifier", "classifier side: taxa-table --per-read --assign em")
W = [22, 9, 4, 42]
ya = table(ax, 8, 110, W, ["candidates", "reads", "", "class in the joint fit"],
           [[braces(k), str(n), "", braces(k)] for k, n in t_cls.items()], ["left", "right", "left", "left"])
ss.swatch(ax, 8, ya - 5.5, "panel", "panel side: panel-quant --ambiguous em")
rows_p = [[braces(k), str(n), "`" + braces(tuple(sorted({project(x) for x in k})))] for k, n in p_all.items()]
rows_p = [[a, b, "", c if "#" in c else c.lstrip("`")] for a, b, c in rows_p]
rows_p.append(["unmapped", str(unmapped), "", "not in the fit"])
ya2 = table(ax, 8, ya - 8.5, W, ["candidates", "reads", "", "class in the joint fit"], rows_p,
            ["left", "right", "left", "left"])
coll = [f"{f} → {r.rank_taxid}" for f, r in plan.iterrows() if r.status == "collapsed"]
stay = [f for f, r in plan.iterrows() if r.status != "collapsed"]
for i, s in enumerate([f"--panel-taxonomy placed {' and '.join(coll)}: these features",
                       f"become the taxon. {', '.join(stay)} has no taxID and stays a panel feature.",
                       "A decoy stays a candidate of its own and gets no row.",
                       f"The sample: {n_cls} classified reads + {n_pan} reads counted on the panel."]):
    ss.text(ax, 8, ya2 - 5 - 3.8 * i, s, "small")

# b: the two computations
ss.arrow(ax, (87, 66), (93, 66))
ss.panel(ax, 96, 119, "b")
ss.text(ax, 101, 119, "Two ways to count taxon A", "body")
(ka, kb), kab = [(t,) for t in sorted(fit_t)], tuple(sorted(fit_t))
pa, pb = [f for f in plan.index if plan.loc[f, "status"] == "collapsed"]
th_t = t_cls[ka] / (t_cls[ka] + t_cls[kb])
th_p = p_all[(pa,)] / (p_all[(pa,)] + p_all[(pb,)])
A, B = ka[0], kb[0]
ss.text(ax, 96, 112.5, "posthoc (default): one fit per side, then add", "small")
lines = [f"classifier:  {A} : {B} = {t_cls[ka]} : {t_cls[kb]} on its own reads, so {A} takes {num(th_t)} of {braces(kab)}",
         f"     {A} = {t_cls[ka]} + {t_cls[kab]} × {num(th_t)} = {num(fit_t[A])}",
         f"panel:  {pa} : {pb} = {p_all[(pa,)]} : {p_all[(pb,)]}, so {pa} takes {num(th_p)} of {braces((pa, pb))}",
         f"     {pa} = {p_all[(pa,)]} + {p_all[(pa, pb)]} × {num(th_p)} = {num(fit_p[pa])}",
         f"row {A} = {num(fit_t[A])} + {num(fit_p[pa])} = {num(posthoc[A])}"]
for i, s in enumerate(lines):
    ss.text(ax, 98, 107.5 - 4.4 * i, s, "small")
y0 = 107.5 - 4.4 * len(lines) - 3.5
ss.text(ax, 96, y0, "joint-em: classes with the same candidates are summed, then one fit", "small")
jrows = []
for k in joint:
    shown = braces(k)
    jrows.append([("`" if "#" in shown else "") + shown, str(t_cls.get(k, 0)), str(p_proj.get(k, 0)), str(joint[k])])
yb = table(ax, 98, y0 - 3.5, [40, 13, 10, 10], ["class", "classifier", "panel", "sum"], jrows,
           ["left", "right", "right", "right"])
th_j = joint[ka] / (joint[ka] + joint[kb])
lines = [f"{A} : {B} = {joint[ka]} : {joint[kb]} on all reads, so {A} takes {num(th_j, 3)} of {braces(kab)}",
         f"row {A} = {joint[ka]} + {joint[kab]} × {num(th_j, 3)} = {num(joint_rows[A])}"]
for i, s in enumerate(lines):
    ss.text(ax, 98, yb - 5 - 4.4 * i, s, "small")
for i, s in enumerate(["joint-em needs taxa-table --per-read --assign em and panel-quant",
                       "--ambiguous em on the unclassified reads; otherwise it is refused.",
                       "With --imputations the integer tables are drawn from the joint fit."]):
    ss.text(ax, 96, yb - 17.5 - 3.8 * i, s, "small")

# c: result
ss.arrow(ax, (176, 66), (182, 66))
ss.panel(ax, 185, 119, "c")
ss.text(ax, 190, 119, "Merged counts of the sample", "body")
yc = table(ax, 185, 113, [21, 20, 20], ["row", "posthoc", "joint-em"],
           [[r, num(posthoc[r]), num(joint_rows[r])] for r in rows_out]
           + [["sum", num(sum(posthoc.values())), num(sum(joint_rows.values()))]],
           ["left", "right", "right"], rules=(len(rows_out),))
long = pd.DataFrame([{"row": r, "mode": m, "reads": d[r]} for r in rows_out
                     for m, d in (("posthoc", posthoc), ("joint-em", joint_rows))])
pax = ss.inset(fig, 196, yc - 40, 48, 30)
sns.barplot(data=long, x="row", y="reads", hue="mode", palette=[ss.COLOR["host"], ss.COLOR["ours"]],
            saturation=1, ax=pax, width=0.7)
pax.set_xlabel("")
pax.set_ylabel("Expected reads")
pax.legend(frameon=False, title=None, loc="upper right", handlelength=1, borderaxespad=0)
sns.despine(ax=pax)
for i, s in enumerate([f"{stay[0]} shares no class with the classifier side: same",
                       "count in both modes. The modes differ only where",
                       "shared reads meet candidates seen on both sides."]):
    ss.text(ax, 185, yc - 49 - 3.8 * i, s, "small")
for i, s in enumerate(["The joint fit assumes that a taxon has the same share",
                       "among its classified reads and its panel reads."]):
    ss.text(ax, 185, yc - 63 - 3.8 * i, s, "small")
for i, s in enumerate(["collapsed.tsv then lists the panel reads of each feature",
                       "at the joint shares: " + ", ".join(f"{f} {num(v)}" for f, v in sorted(panel_at_joint.items()))
                       + "."]):
    ss.text(ax, 185, yc - 73.5 - 3.8 * i, s, "small")
ss.save(fig, __file__)
