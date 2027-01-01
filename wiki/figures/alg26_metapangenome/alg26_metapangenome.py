"""Slide 26: species abundance change or gene content change (metapangenome benchmark)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
genes = pd.read_csv(HERE / "input" / "genes.tsv", sep="\t")
catalogs = pd.read_csv(HERE / "input" / "catalogs.tsv", sep="\t")
regimes = pd.read_csv(HERE / "input" / "regimes.tsv", sep="\t")
SAMPLES = ["control", "treated"]


def table(ax, x, y, cols, rows, row_h=5.2, mono=()):
    """Thin-rule table. cols: [(header, width, align)]; returns the y of the bottom rule."""
    w = sum(c[1] for c in cols)
    ss.line(ax, (x, y), (x + w, y))
    ss.line(ax, (x, y - 5.2), (x + w, y - 5.2))
    for r, cells in enumerate([[c[0] for c in cols], *rows]):
        yy = y - 2.6 if r == 0 else y - 5.2 - row_h * (r - 0.5) - 0.4
        cx = x
        for j, (cell, (_, cw, align)) in enumerate(zip(cells, cols)):
            ss.text(ax, cx + (cw - 1.0 if align == "right" else 0), yy, cell, "small", ha=align,
                    mono=(j in mono and r > 0))
            cx += cw
    bottom = y - 5.2 - row_h * len(rows) - 0.8
    ss.line(ax, (x, bottom), (x + w, bottom))
    return bottom


# ---- the benchmark's arithmetic on the toy ---------------------------------------------------------------
core = genes[genes.source_type == "reference_core"]
ref = genes[genes.source_type != "unclassified_contig_augmented"]
core_len, ref_len = core.length_bp.sum(), ref.length_bp.sum()
core_depth = {s: core[f"reads_{s}"].sum() / core_len for s in SAMPLES}            # species estimate, core only
ref_depth = {s: ref[f"reads_{s}"].sum() / ref_len for s in SAMPLES}               # reference_baseline estimate
for s in SAMPLES:
    genes[f"copies_{s}"] = genes[f"reads_{s}"] / genes.length_bp / core_depth[s]  # gene depth / core depth
    # the tested value of _gene_carriage_table_fit, with its 0.5 pseudo-count
    genes[f"log2_{s}"] = (np.log2((genes[f"reads_{s}"] + 0.5) / genes.length_bp)
                          - np.log2((core[f"reads_{s}"].sum() + 0.5) / core_len))
genes["lfc"] = genes.log2_treated - genes.log2_control
lfc = lambda d: float(np.log2(d["treated"] / d["control"]))  # noqa: E731

fig, ax = ss.slide("Did the species change, or the genes it carries?",
                   "Benchmark (benchmarks/metapangenome), not a pipeline command. Gene depth is read against "
                   "the depth of the species' own core genes.")

# ---- a: what is compared ----------------------------------------------------------------------------------
ss.panel(ax, 8, 118, "a")
ss.text(ax, 14, 118, "What the benchmark compares")
b = table(ax, 8, 113, [("catalog", 30, "left"), ("species depth from", 25, "left"), ("genes counted", 21, "left")],
          [[r.catalog, r.species_from, r.genes] for _, r in catalogs.iterrows()])
for i, s in enumerate(["Read assignment, crossed with the catalogs:", "lca, em_expected, em_mi (16 imputations,",
                       "pooled with Rubin's rules)."]):
    ss.text(ax, 8, b - 6 - 4.2 * i, s, "small")
y = b - 27
ss.text(ax, 8, y, "Three simulated regimes (control vs treated)", "small")
ss.line(ax, (8, y - 3), (84, y - 3))
for i, r in regimes.iterrows():
    yy = y - 7.5 - 12 * i
    ss.text(ax, 8, yy, str(r.regime), "small", bold=True)
    words, linebuf, k = r.what_changes.split(), "", 0
    for w in words:                                # wrap at about 52 characters
        if len(linebuf) + len(w) > 50:
            ss.text(ax, 13, yy - 4.0 * k, linebuf, "small")
            linebuf, k = "", k + 1
        linebuf = (linebuf + " " + w).strip()
    ss.text(ax, 13, yy - 4.0 * k, f"{linebuf}; {r.truth}", "small")
ss.line(ax, (8, y - 42), (84, y - 42))
ss.text(ax, 8, y - 46.5, "The example on the right is regime 1.", "small")

# ---- b: worked example ------------------------------------------------------------------------------------
X = 90
ss.panel(ax, X, 118, "b")
ss.text(ax, X + 6, 118, "One species, six genes, two samples (C control, T treated)")
kind = {"reference_core": "core", "reference_accessory": "accessory, reference",
        "unclassified_contig_augmented": "accessory, from contigs"}
rows = [[g.gene, kind[g.source_type], f"{g.length_bp:,}", f"{g.reads_control}", f"{g.reads_treated}",
         f"{g.copies_control:.2f}", f"{g.copies_treated:.2f}", f"{g.lfc:+.2f}".replace("-", "−")]
        for _, g in genes.iterrows()]
cols = [("gene", 8, "left"), ("kind", 31, "left"), ("bp", 10, "right"), ("reads C", 12, "right"),
        ("reads T", 12, "right"), ("copies C", 13, "right"), ("copies T", 13, "right"), ("log$_2$ T/C", 13, "right")]
b = table(ax, X, 113, cols, rows)
W = sum(c[1] for c in cols)
eq = [r"core depth = $\Sigma$ core reads / $\Sigma$ core bp = "
      + f"{core['reads_control'].sum()} / {core_len:,} = {core_depth['control']:.3f} (C), {core_depth['treated']:.3f} (T)",
      r"copies per cell = (reads / bp) / core depth, e.g. n1 in T: "
      + f"({genes.reads_treated.iloc[-1]} / {genes.length_bp.iloc[-1]:,}) / {core_depth['treated']:.3f} = "
      + f"{genes.copies_treated.iloc[-1]:.2f}",
      r"tested value per sample: log$_2$((reads + 0.5) / bp) − log$_2$(($\Sigma$ core reads + 0.5) / $\Sigma$ core bp)"]
for i, s in enumerate(eq):
    ss.text(ax, X, b - 5.5 - 4.8 * i, s, "small")

y2 = b - 25
ss.text(ax, X, y2, "Species depth (reads per bp) by catalog", "small")
rows2 = [["reference_baseline", f"all reference genes, {ref_len:,} bp", f"{ref_depth['control']:.3f}",
          f"{ref_depth['treated']:.3f}", f"{lfc(ref_depth):+.2f}".replace("-", "−")],
         ["core only / augmented", f"core genes, {core_len:,} bp", f"{core_depth['control']:.3f}",
          f"{core_depth['treated']:.3f}", f"{lfc(core_depth):+.2f}".replace("-", "−")]]
b2 = table(ax, X, y2 - 3.5, [("catalog", 35, "left"), ("counted", 39, "left"), ("C", 12, "right"), ("T", 13, "right"),
                             ("log$_2$ T/C", 13, "right")], rows2)
for i, s in enumerate([
        "The whole-reference estimate falls (" + f"{lfc(ref_depth):+.2f}".replace("-", "−")
        + " log$_2$) although the species did not change: the reference",
        "accessory genes lost reads to a block the reference does not hold. The core estimate stays flat,",
        "and n1 is counted only with the augmented catalog.",
        "Test: two-group fit on the per-sample values (5 samples per group by default), BH q ≤ 0.05.",
        "A gene or core with only zeros in one group is a structural zero and gets no estimate."]):
    ss.text(ax, X, b2 - 5.5 - 4.4 * i, s, "small")

# ---- c: plot ----------------------------------------------------------------------------------------------
ss.panel(ax, X + W + 6, 118, "c")
ss.text(ax, X + W + 12, 118, "Copies per cell")
pc = ss.inset(fig, X + W + 13, 62, 246 - (X + W + 13) - 2, 50)
long = genes.melt(id_vars="gene", value_vars=["copies_control", "copies_treated"], var_name="sample", value_name="copies")
long["sample"] = long["sample"].str.replace("copies_", "")
sns.barplot(data=long, y="gene", x="copies", hue="sample", palette={"control": ss.GREY, "treated": ss.LIGHT},
            saturation=1, ax=pc, legend=False)
pc.axvline(1, color=ss.INK, lw=0.5, ls=(0, (3, 2)))
pc.set_ylabel("")
pc.set_xlabel("Gene depth / core depth")
pc.set_xticks([0, 0.5, 1])
pc.tick_params(axis="y", length=0)
ss.swatch(ax, X + W + 13, 46, ss.GREY, "control (C)")
ss.swatch(ax, X + W + 13, 41, ss.LIGHT, "treated (T)")
for i, t in enumerate(["Dashed line: one copy", "per cell, as the core", "genes have."]):
    ss.text(ax, X + W + 13, 33 - 4.0 * i, t, "small")
ss.save(fig, __file__)
