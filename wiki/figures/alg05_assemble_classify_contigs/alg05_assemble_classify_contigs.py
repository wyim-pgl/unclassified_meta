"""Slide 5: from unclassified reads to contigs, and the fixed-order classification of each contig.

Reads only input/: steps.tsv (the assembly steps), layers.tsv (the layers and the wording of their rules),
thresholds.tsv (the default values drawn), contigs.tsv and hits.tsv (seven toy contigs and their raw hits).
The layer rules are re-implemented here on the toy hits, following classify.Classifier.layer / .run,
classify.parse_blast and classify.Classifier._drop_cellular_homologs.
"""
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
IN = HERE / "input"
th = pd.read_csv(IN / "thresholds.tsv", sep="\t", dtype=str).set_index("key")["value"]
T = {k: float(v) for k, v in th.items() if k not in ("host_preset", "host_name")}
fmt = {**th.to_dict(), "subsample": f"{int(th['subsample']):,}"}
steps = pd.read_csv(IN / "steps.tsv", sep="\t", keep_default_na=False)
layers = pd.read_csv(IN / "layers.tsv", sep="\t", keep_default_na=False)
contigs = pd.read_csv(IN / "contigs.tsv", sep="\t")
hits = pd.read_csv(IN / "hits.tsv", sep="\t")
COLOUR = {"rRNA": ss.COLOR["host"], "host": ss.COLOR["host"], "virus": ss.COLOR["virus"],
          "bacteria": ss.COLOR["bacteria"], "protein": ss.COLOR["plant"], "unclassified": ss.COLOR["unknown"]}


# ---------------------------------------------------------------- the algorithm on the toy data
def test_layer(layer: str, h: pd.DataFrame):
    """One contig's raw hits in one layer -> (category or None, text of the cell)."""
    if h.empty:
        return None, "no hit"
    if layer == "rrna":                                 # HSPs filtered by identity and E-value, then merged cover
        r = h.iloc[0]
        ok = r.identity >= T["rrna_min_identity"] and r.evalue <= T["rrna_evalue"] and r.cover >= T["rrna_min_cover"]
        return ("rRNA" if ok else None), f"{r.identity:.0f} %, cover {r.cover:.2f}"
    if layer == "host":
        r = h.iloc[0]
        return (f"host:{th['host_name']}" if r.cover >= T["host_min_cover"] else None), f"cover {r.cover:.2f}"
    if layer == "virus":
        bn = h[(h.method == "blastn") & (h.evalue <= T["virus_evalue"]) & (h.aln_len >= T["virus_blastn_min_len"])]
        if len(bn):
            return "virus", f"BLASTN, {int(bn.iloc[0].aln_len):,} bp"
        dm = h[(h.method == "diamond_blastx") & (h.evalue <= T["virus_evalue"])]
        if len(dm):                                     # dropped when the plant-protein bit score is not lower
            r = dm.iloc[0]
            plant = r.plant_bitscore if pd.notna(r.plant_bitscore) else None
            keep = plant is None or plant < r.bitscore
            vs = f" vs {plant:.0f}" if plant is not None else ""
            return ("virus" if keep else None), f"blastx, bit score {r.bitscore:.0f}{vs}"
        return None, "no hit"
    if layer == "centrifuger":
        r = h.iloc[0]
        ok = r.score >= T["centrifuger_min_score"] and r.hitlen >= T["centrifuger_min_hitlen"]
        return (r.lineage_category if ok else None), f"hitLength {int(r.hitlen)}"
    if layer == "protein":
        r = h.iloc[0]
        return ("protein" if r.evalue <= T["protein_evalue"] else None), f"E = {r.evalue:.0e}".replace("e-", "e−")
    raise ValueError(layer)


order = [l.layer for l in layers.itertuples() if l.configured == "yes"]
cells, category = {}, {}
for c in contigs.contig:
    for layer in order:                                 # later layers only see contigs still unassigned
        cat, txt = test_layer(layer, hits[(hits.contig == c) & (hits.layer == layer)])
        cells[c, layer] = (txt, cat is not None)
        if cat is not None:
            category[c] = cat
            break
    else:
        category[c] = "unclassified"

# ---------------------------------------------------------------- slide
fig, ax = ss.slide("Assemble the unclassified reads, then give each contig one category",
                   "Stage 3 (run): the contigs go through the evidence layers in a fixed order, and the first "
                   "layer a contig passes decides its category.")

# a: reads to contigs --------------------------------------------------------------------------------
ss.panel(ax, 8, 119.5, "a")
ss.text(ax, 13, 119.5, "From unclassified reads to contigs")
x, gap, by, bh = 8.0, 4.4, 105.5, 10.0
for s in steps.itertuples():
    w = float(s.width)
    if s.kind == "data":
        ss.data(ax, x, by + 0.5, w, bh - 1, s.label)
    else:
        ss.box(ax, x, by, w, bh, s.label, s.sub.format(**fmt), size="body")
        for k, note in enumerate([s.note1, s.note2, s.note3]):
            if note:
                ss.text(ax, x + w / 2, by - 3.6 - 3.5 * k, note.format(**fmt), "small", ha="center")
    if s.step > 1:
        ss.arrow(ax, (x - gap, by + bh / 2), (x, by + bh / 2))
    x += w + gap

# b: the layers and the example ----------------------------------------------------------------------
ss.panel(ax, 8, 87.0, "b")
ss.text(ax, 13, 87.0, "Seven example contigs: each layer only sees the contigs that no earlier layer has taken")

widths = {"contig": 19, "length": 9, "rrna": 25, "organelle": 20, "host": 19, "virus": 36, "centrifuger": 24,
          "kraken2": 20, "markers": 27, "protein": 18, "category": 21}
x0, xs = 8.0, {}
cx = x0
for k, w in widths.items():
    xs[k] = (cx, cx + w)
    cx += w
x1 = cx
top, head_h, row_h = 81.5, 20.5, 5.4
ss.line(ax, (x0, top), (x1, top), lw=0.8)
ss.line(ax, (x0, top - head_h), (x1, top - head_h))
hy = top - 3.4
ss.text(ax, xs["contig"][0] + 1, top - head_h + 2.6, "contig", "small")
ss.text(ax, xs["length"][1] - 1, top - head_h + 2.6, "bp", "small", ha="right")
for l in layers.itertuples():
    lx = xs[l.layer][0] + 1.5
    ss.text(ax, lx, hy, f"{l.order}  {l.title}", "body", bold=True)
    for k, s in enumerate([l.line1, l.line2, l.line3, l.line4]):
        if s:
            ss.text(ax, lx, hy - 4.3 - 3.5 * k, s.format(**fmt), "small")
ss.text(ax, xs["category"][0] + 1.5, hy, "category", "body", bold=True)
ss.text(ax, xs["category"][0] + 1.5, hy - 4.3, "no layer passed:", "small")
ss.text(ax, xs["category"][0] + 1.5, hy - 7.8, "unclassified", "small")

body_top = top - head_h
for i, c in enumerate(contigs.itertuples()):
    yy = body_top - (i + 0.5) * row_h
    ss.text(ax, xs["contig"][0] + 1, yy, c.contig, "small")
    ss.text(ax, xs["length"][1] - 1, yy, f"{c.length:,}", "small", ha="right")
    for layer in order:
        if (c.contig, layer) not in cells:
            continue                                    # not tested: already assigned by an earlier layer
        txt, passed = cells[c.contig, layer]
        t = ss.text(ax, xs[layer][0] + 2.5, yy, txt, "small")
        if passed:
            fig.canvas.draw()
            bb = t.get_window_extent().transformed(ax.transData.inverted())
            ax.add_patch(Rectangle((bb.x0 - 1.0, yy - 1.9), bb.width + 2.0, 3.8, facecolor="none", edgecolor=ss.INK,
                                   linewidth=ss.LW))
    cat = category[c.contig]
    ax.add_patch(Rectangle((xs["category"][0] + 1.5, yy - 1.3), 2.6, 2.6, facecolor=COLOUR[cat.split(":")[0]],
                           edgecolor=ss.INK, linewidth=0.3))
    ss.text(ax, xs["category"][0] + 5.6, yy, cat, "small")
yb = body_top - len(contigs) * row_h
ss.line(ax, (x0, yb), (x1, yb), lw=0.8)
for l in layers.itertuples():
    if l.configured != "yes":
        ss.text(ax, sum(xs[l.layer]) / 2, (body_top + yb) / 2, "no reference given: skipped", "small", ha="center",
                rotation=90)

ss.text(ax, x0, yb - 4.4, "Boxed: the hit that passes its layer.   Value without a box: a hit that fails the rule.   "
        "Empty: not tested, the contig already has a category.", "small")
ss.text(ax, x0, yb - 8.0, "BLASTN task (--blast-task auto): dc-megablast; megablast when the reference is ≥ 2 GB, the contigs are "
        "≥ 150 MB, or the product of the two sizes is large.", "small")
ss.text(ax, x0, yb - 11.6, "Output: tables/contig_category.tsv (category, layer, method, best_hit, identity, cover; "
        "reliability_note marks short<1kb and protein_only contigs).", "small")
ss.text(ax, x0, yb - 15.2, "With ITS or marker genes: marker_cross_check.tsv compares the category of each contig with "
        "its marker hits.", "small")

ss.save(fig, __file__)
