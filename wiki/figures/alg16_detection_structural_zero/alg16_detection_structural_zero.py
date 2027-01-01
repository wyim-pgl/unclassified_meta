"""Slide 16: detection. The read evidence behind presence and structural zeros of one taxon (LCA, unique reads, EM
expected counts, imputations, bleed floor), per sample and per group, and what the tests downstream do with it."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
ev = pd.read_csv(HERE / "input" / "evidence.tsv", sep="\t")
draws = pd.read_csv(HERE / "input" / "imputations.tsv", sep="\t").set_index("imputation")[list(ev["sample"])]
M = len(draws)
SRC = {"lca": "lca_count", "unique": "unique_count", "em_expected": "em_expected"}

# ---------------------------------------------------------------- detection.py on the toy taxon
ev["imputation_mean"] = draws.mean(axis=0).to_numpy()
ev["imputation_nonzero_frac"] = (draws > 0).mean(axis=0).to_numpy()
e = ev["em_expected"]                                    # the bleed floor here was made from the EM counts.tsv
ev["bleed_flag"] = np.where(e == 0, "zero", np.where(e > ev["bleed_floor"], "above", "below"))
levels = list(dict.fromkeys(ev["condition"]))
grp = {}
for lv in levels:
    part = ev[ev["condition"] == lv]
    g = {"n": len(part)}
    for k, col in SRC.items():
        g[k] = {"present": int((part[col] != 0).sum()), "reads": float(part[col].sum())}
        g[k]["zero"] = g[k]["present"] == 0              # ANCOM-BC2's rule: every sample of the level is 0
    g["above"] = int((part["bleed_flag"] == "above").sum())
    g["bleed_aware"] = g["above"] == 0
    g["bleed_only"] = g["bleed_aware"] and not g["em_expected"]["zero"]
    g["all_zero_frac"] = float((draws[list(part["sample"])] == 0).all(axis=1).mean())
    u, x, l = g["unique"]["reads"], g["em_expected"]["reads"], g["lca"]["reads"]
    g["class"] = ("zero" if u == 0 and x == 0 and l == 0 else "shared only" if u == 0 and x != 0 else
                  "LCA only" if u == 0 else "LCA zero" if l == 0 else "unique")
    grp[lv] = g
inconsistent = any(0 < grp[lv]["all_zero_frac"] < 1 for lv in levels)
TEXT = {"zero": "zero in every source in {}", "shared only": "no unique-read support in {}; EM expected count there "
        "comes only from shared reads", "LCA only": "LCA reads but no unique or EM expected reads in {}",
        "LCA zero": "LCA zero but unique reads present in {}", "unique": "unique-read support in {}"}
n_absent = int(sum((draws[list(ev.loc[ev["condition"] == lv, "sample"])] == 0).all(axis=1) for lv in levels).gt(0).sum())


# ---------------------------------------------------------------- drawing helpers
def n(v, d=2):
    return f"{round(float(v), d):g}"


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


fig, ax = ss.slide("Zeros with EM counts: the evidence behind presence and structural zeros",
                   "detection sets the sources side by side for every taxon. Presence is count != 0 for every "
                   "source; no value is thresholded or changed.")
A, B, TOP = 8.0, 150.0, 117.0

# a: per sample
ss.panel(ax, A, TOP, "a")
ss.text(ax, A + 5, TOP, "One taxon, six samples: detection_by_sample.tsv", "body")
rows = [[r["sample"], r["condition"], n(r.lca_count), n(r.unique_count), n(r.em_expected), n(r.imputation_mean),
         n(r.imputation_nonzero_frac), n(r.bleed_floor), r.bleed_flag] for _, r in ev.iterrows()]
a1 = table(ax, A, TOP - 8, ["sample", "group", "LCA", "unique", "EM expected", "imput. mean", "imput. > 0",
                            "bleed floor", "bleed flag"], rows, [13, 16, 11, 13, 19, 18, 17, 17, 16],
           ["left", "left"] + ["right"] * 7)
for k, s in enumerate([
        "LCA (lca_count, only with --lca): whole reads of a taxa-table --assign lca folder",
        "unique (unique_count): whole reads whose only candidate is this taxon",
        "EM expected (em_expected): expected reads of taxa-table --assign em, fractions as written",
        f"imput. mean, imput. > 0: mean count and share of nonzero counts over the {M} imputations (whole reads)",
        "bleed floor, bleed flag: only with --bleed-floor, for the source the floor was made from (here EM expected)",
        "NA instead of a value: the source did not assess the row, e.g. LCA for a panel-only feature of a merged table"]):
    ss.text(ax, A, a1 - 4 - 3.7 * k, s, "small")

pax = ss.inset(fig, A + 16, 14, 78, 32)
long = ev.melt(id_vars=["sample"], value_vars=list(SRC.values()), var_name="source", value_name="reads")
long["source"] = long["source"].map({"lca_count": "LCA reads", "unique_count": "unique reads",
                                     "em_expected": "EM expected count"})
sns.stripplot(data=long, x="sample", y="reads", hue="source", dodge=True, jitter=False, size=4.2, ax=pax,
              palette={"LCA reads": ss.COLOR["classifier"], "unique reads": ss.COLOR["host"],
                       "EM expected count": ss.COLOR["ours"]})
pax.set_yscale("symlog", linthresh=0.05, linscale=0.5)
pax.set(ylim=(-0.02, 200), yticks=[0, 0.1, 1, 10, 100], yticklabels=["0", "0.1", "1", "10", "100"], xlabel="",
        ylabel="reads of the taxon")
pax.axvline(2.5, color=ss.GREY, lw=0.5, ls=(0, (3, 2)))
pax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), handletextpad=0.2, labelspacing=0.4)
sns.despine(ax=pax)
ss.text(ax, A + 16 + 19.5, 48.5, "healthy", "small", ha="center")
ss.text(ax, A + 16 + 58.5, 48.5, "diseased", "small", ha="center")

# b: per group
ss.panel(ax, B, TOP, "b")
ss.text(ax, B + 5, TOP, "Per group: detection_by_group.tsv", "body")
W = [26, 12, 11, 12, 12, 11, 12]
ss.text(ax, B + W[0] + 17.5, TOP - 6, levels[0], "small", ha="center")
ss.text(ax, B + W[0] + 52.5, TOP - 6, levels[1], "small", ha="center")
head = ["source"] + ["present", "reads", "zero"] * 2
brow = lambda k: [k] + sum(([f"{grp[lv][k]['present']}/{grp[lv]['n']}", n(grp[lv][k]["reads"]),
                             "yes" if grp[lv][k]["zero"] else "no"] for lv in levels), [])
rows = [brow(k) for k in SRC]
rows.append(["bleed-aware"] + sum(([f"{grp[lv]['above']}/{grp[lv]['n']}", "", "yes" if grp[lv]["bleed_aware"] else "no"]
                                   for lv in levels), []))
b1 = table(ax, B, TOP - 8.5, head, rows, W, ["left"] + ["right"] * 6)
notes = ["present: samples with count != 0 (bleed-aware: above the floor).",
         "zero: every sample of the group is 0 (struc_zero_<source>).",
         f"imputation_all_zero_frac: " + ", ".join(f"{lv} {grp[lv]['all_zero_frac']:.2f}" for lv in levels)
         + f"; inconsistent: {'yes' if inconsistent else 'no'}",
         "interpretation: " + TEXT[grp[levels[0]]["class"]].format(levels[0]).split(";")[0] + ";",
         TEXT[grp[levels[0]]["class"]].split("; ")[1] + " |",
         TEXT[grp[levels[1]]["class"]].format(levels[1])]
for k, s in enumerate(notes):
    ss.text(ax, B, b1 - 4 - 3.7 * k, s, "small")

# c: downstream
cy = b1 - 31
ss.panel(ax, B, cy, "c")
ss.text(ax, B + 5, cy, "What the tests do with this taxon", "body")
ss.text(ax, B, cy - 6, "Structural zero = ANCOM-BC2's own rule on the table it is given: a group", "small")
ss.text(ax, B, cy - 9.7, "in which every sample has count exactly 0. EM values stay as written.", "small")
h = grp[levels[0]]
steps = [("da, EM expected table", f"{levels[0]}: {h['em_expected']['present']} of {h['n']} samples nonzero, so no",
          f"structural zero; tested on {n(h['em_expected']['reads'])} shared reads"),
         ("da --imputations --struc-zero", f"{levels[0]} all zero in {n_absent} of {M} fits; listed in",
          "mi_structural_zeros.tsv; p = 1, no pooled LFC"),
         ("da-robustness", f"unique_zero_in_group ({levels[0]}):", "conclusion exploratory at most")]
for k, (name, l1, l2) in enumerate(steps):
    y = cy - 23 - 11.5 * k
    ss.box(ax, B, y, 38, 8, name, bold=False, size="small")
    ss.arrow(ax, (B + 38, y + 4), (B + 42.5, y + 4))
    ss.text(ax, B + 44, y + 5.9, l1, "small")
    ss.text(ax, B + 44, y + 2.2, l2, "small")
ss.save(fig, __file__)
