"""Slide 13: effective-abundance, read counts divided by the effective length of each row."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
IN = HERE / "input"
RH = 4.7


def read(name):
    return pd.read_csv(IN / name, sep="\t", dtype=str, keep_default_na=False)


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


# ---- the example -----------------------------------------------------------------------------------------------
feats = read("counts_features.tsv")
sizes = read("size_table.tsv")
s2t = read("seqid2taxid.tsv").set_index("seqid")
panel = read("panel_features.tsv").set_index("feature_id")
opt = read("options.tsv").set_index("option")["value"]
L_FRAG, AGG = float(opt["fragment_length"]), opt["taxid_agg"]

sizes["taxid"] = sizes["seqid"].map(s2t["taxid"])
sizes["assembly"] = sizes["seqid"].map(s2t["assembly"])
sizes["length_bp"] = sizes["length_bp"].astype(float)


def taxon_length(taxid):
    """--seqid2taxid: sequences of one assembly are summed, then the genomes of a taxID are combined by
    --taxid-agg; a sequence without an assembly is a genome of its own (_load_reference_sizes)."""
    sub = sizes[sizes["taxid"] == taxid]
    genomes = [g["length_bp"].tolist() for _, g in sub[sub["assembly"] != ""].groupby("assembly", sort=True)]
    genomes += [[v] for v in sub.loc[sub["assembly"] == "", "length_bp"]]
    totals = [sum(g) for g in genomes]
    value = totals[0] if len(totals) == 1 else float(getattr(np, AGG)(totals))
    shown = [" + ".join(f"{int(v):,}" for v in g) for g in genomes]
    return value, shown[0] if len(shown) == 1 else f"{AGG} of " + " and ".join(shown)


raw, parts, source = [], [], []
for r in feats.itertuples():
    if r.identity_class != "taxon":                             # a panel feature: total_length of the panel
        raw.append(float(panel.loc[r.feature_id, "total_length"]))
        parts.append(f"{int(raw[-1]):,}")
        source.append("panel_feature")
    else:
        value, shown = taxon_length(r.accession)
        raw.append(value)
        parts.append(shown)
        source.append("reference_size_table")
feats["raw"], feats["parts"], feats["source"] = raw, parts, source
feats["c"] = feats["S1"].astype(float)
feats["eff"] = np.maximum(feats["raw"] - L_FRAG + 1.0, 1.0) if L_FRAG else np.maximum(feats["raw"], 1.0)
rate = feats["c"] / feats["eff"]
feats["rpk"] = 1e3 * rate
feats["abund"] = rate / rate.sum()
feats["read_share"] = feats["c"] / feats["c"].sum()

# ---- the slide -------------------------------------------------------------------------------------------------
fig, ax = ss.slide("Effective abundance: read counts divided by the length that can give a read",
                   "effective-abundance reads a sealed count table and writes length-normalized tables next to it; "
                   "the counts used for differential abundance are not changed.")

plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                     "mathtext.bf": "Arial:bold"})

# a: lengths
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Length L of each row", "body")
rows_a, rules = [], []
for src, head in (("reference_size_table", "`--size-table  +  --seqid2taxid"), ("panel_feature", "`--panel  features.tsv")):
    rows_a.append([head, "", ""])
    for r in feats[feats["source"] == src].itertuples():
        rows_a.append([r.label.replace("Panel feature ", ""), r.parts, f"{int(r.raw):,}"])
    rules.append(len(rows_a))
ya = table(ax, 8, 113, [16, 44, 16], ["row", "entries (bp)", "L (bp)"], rows_a, ["left", "right", "right"],
           rules=rules[:-1])
notes = ["Taxon row: the entry of its taxID in --size-table.",
         "  With --seqid2taxid the sequences of one assembly are summed",
         "  (GCF_/GCA_ accession in the ID, or a third column); the",
         f"  genomes of a taxID are combined by --taxid-agg (default {AGG}).",
         "  With --nodes a rank above the entries (a genus) gets the",
         "  --taxid-agg of the taxa below it.",
         "Panel feature: total_length in features.tsv; a feature of class",
         "  same that includes its reference gets the reference length.",
         "A length that the given files cannot settle is NA (length_source",
         "  unassessed_undecomposable); a sample with reads in such a row",
         "  gets NA shares.",
         "No length at all: the command stops. With --allow-fallback-median",
         "  the row gets the median L of the rows that have one."]
for i, s in enumerate(notes):
    ss.text(ax, 8, ya - 5 - 3.8 * i, s, "small")

# b: the computation
ss.arrow(ax, (86, 66), (92, 66))
ss.panel(ax, 95, 119, "b")
ss.text(ax, 100, 119, "From reads to copies", "body")
ss.text(ax, 95, 112, rf"$L_{{\mathrm{{eff}}}} = \max(L - l_{{\mathrm{{frag}}}} + 1,\ 1)$", "body")
ss.text(ax, 141, 112, "positions where a fragment can start", "small")
ss.text(ax, 95, 106, r"$\mathrm{RPK} = 1000 \times c\ /\ L_{\mathrm{eff}}$", "body")
ss.text(ax, 141, 106, "reads per 1,000 bp", "small")
ss.text(ax, 95, 97.5, r"$\hat{\pi}_i = \dfrac{c_i / L_{\mathrm{eff},i}}{\sum_k c_k / L_{\mathrm{eff},k}}$", "body")
ss.text(ax, 141, 97.5, "share of genome copies in the sample", "small")
rows_b = [[r.label, f"{int(r.c):,}", f"{int(r.raw):,}", f"{int(r.eff):,}", f"{r.rpk:.1f}", f"{100 * r.abund:.1f}"]
          for r in feats.itertuples()]
rows_b.append(["sum", f"{int(feats['c'].sum()):,}", "", "", "", f"{100 * feats['abund'].sum():.1f}"])
yb = table(ax, 95, 88, [25, 11, 17, 17, 9, 9], ["row", "reads c", "L (bp)", r"$L_{\mathrm{eff}}$ (bp)", "RPK",
                                                 r"$\hat{\pi}$ (%)"],
           rows_b, ["left", "right", "right", "right", "right", "right"], rules=(len(rows_b) - 1,))
ex = feats.iloc[2]
for i, s in enumerate([f"{ex.label}:  {int(ex.raw):,} − {L_FRAG:g} + 1 = {int(ex.eff):,} bp;   "
                       f"1000 × {int(ex.c)} / {int(ex.eff):,} = {ex.rpk:.1f} RPK",
                       rf"$l_{{\mathrm{{frag}}}}$ is --fragment-length (default 250); 0 uses L itself. A row shorter",
                       r"than the fragment gets $L_{\mathrm{eff}}$ = 1.",
                       "With imputation tables, the same division is done for each of them",
                       "and summarized in effective_abundance_uncertainty.tsv."]):
    ss.text(ax, 95, yb - 5 - 4.0 * i, s, "small")

# c: output
ss.arrow(ax, (185, 66), (191, 66))
ss.panel(ax, 194, 119, "c")
ss.text(ax, 199, 119, "Share of reads and share of copies", "body")
long = pd.concat([pd.DataFrame({"row": feats["label"].str.replace("Panel feature ", ""), "share": 100 * feats["read_share"],
                                "measure": "reads"}),
                  pd.DataFrame({"row": feats["label"].str.replace("Panel feature ", ""), "share": 100 * feats["abund"],
                                "measure": "copies"})])
pax = ss.inset(fig, 205, 72, 40, 34)
sns.barplot(data=long, x="row", y="share", hue="measure", palette=[ss.COLOR["host"], ss.COLOR["ours"]],
            saturation=1, ax=pax, width=0.7)
pax.set_xlabel("")
pax.set_ylabel("Share of the sample (%)")
pax.legend(frameon=False, title=None, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, handlelength=1,
           borderaxespad=0, columnspacing=1.5)
pax.tick_params(axis="x", labelrotation=30)
sns.despine(ax=pax)
ss.text(ax, 194, 55, "written, then sealed", "small")
for i, name in enumerate(["effective_lengths.tsv", "rpk_matrix.tsv", "effective_abundance.tsv"]):
    ss.data(ax, 194, 46 - 7.5 * i, 44, 6, name)
for i, s in enumerate(["counts.tsv, features.tsv and imputations/",
                       "are read and checked against their seal;",
                       "they are never rewritten."]):
    ss.text(ax, 194, 25 - 3.8 * i, s, "small")
ss.save(fig, __file__)
