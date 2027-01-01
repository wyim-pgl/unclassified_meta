"""Slide 19: the proposed learned evidence layer for contigs without a hit, and the census that exists today."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
contigs = pd.read_csv(HERE / "input" / "contigs.tsv", sep="\t", keep_default_na=False)
run = pd.read_csv(HERE / "input" / "run.tsv", sep="\t").set_index("key")["value"]
layers = pd.read_csv(HERE / "input" / "proposed_layers.tsv", sep="\t")
LEARNED, GREY, INK = ss.COLOR["learned"], ss.GREY, ss.INK
EMPTY = {"", "-", "na", "nan", "none"}

# ---- the implemented census on the toy data (follows unhit_and_merge_audit.run_unhit_census) ---------------
unhit = (contigs["category"] == "unclassified") & contigs["best_hit"].str.strip().str.lower().isin(EMPTY)
n_unhit = int(unhit.sum())
unhit_reads = int(contigs.loc[unhit, "readback_fragments"].sum())
pool = float(run["total_pool_reads_used"])
share = 100.0 * unhit_reads / pool
MIN_PCT, MIN_N = float(run["min_unhit_read_pct"]), int(run["min_unhit_contigs"])
meets_pct, meets_n = share >= MIN_PCT, n_unhit >= MIN_N
gate = "proceed_to_ml_evidence_eval" if (meets_pct or meets_n) else "stop_small_unhit_pool"
reason = ("meets_read_pct_and_contig_thresholds" if meets_pct and meets_n else "meets_read_pct_threshold" if meets_pct
          else "meets_contig_threshold" if meets_n else "below_read_pct_and_contig_thresholds")

# ---- drawing ------------------------------------------------------------------------------------------------
fig, ax = ss.slide("A learned evidence layer for contigs without a database hit",
                   "Proposed. Today only the census in panel a exists: it measures the no-hit pool and decides "
                   "whether the layer is worth testing. No model runs in the pipeline.")
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})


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


# a: implemented census
ss.panel(ax, 8, 118, "a")
ss.text(ax, 13, 118, "Implemented: how large is the no-hit pool?")
ss.data(ax, 8, 105, 30.5, 8, "contig_category.tsv")
ss.data(ax, 40, 105, 27, 8, "contig_counts.tsv")
ss.data(ax, 68.5, 105, 27.5, 8, "input_summary.tsv")
rows = [[c.contig, f"{c.length:,}", c.category, c.best_hit or "none", f"{c.readback_fragments:,}"]
        for c in contigs.itertuples(index=False)]
yb = table(8, 100, ["contig", "length (bp)", "category", "best hit", "reads mapped back"], rows,
           [12, 17, 19, 14, 24], ["left", "right", "left", "left", "right"])
y = yb - 5
ss.text(ax, 8, y, "No hit: category is unclassified and best hit is empty", "small")
ss.text(ax, 10, y - 4.6, f"contigs without a hit: {n_unhit} of {len(contigs)}", "small")
ss.text(ax, 10, y - 8.8, f"their reads: {unhit_reads} of the {pool:,.0f} unclassified reads used = {share:.1f}%", "small")
ss.text(ax, 10, y - 13.0, rf"open reading frames $\geq$ {int(run['min_orf_aa'])} amino acids are counted in six frames", "small")
ss.box(ax, 8, y - 30, 86, 12, "", bold=False)
ss.text(ax, 10, y - 21.3, rf"Go on when the share is $\geq$ {MIN_PCT:g}% or the no-hit contigs are $\geq$ {MIN_N}.", "small")
ss.text(ax, 10, y - 26.3, f"Toy: {gate} ({reason})", "small")
ss.text(ax, 8, y - 35, "Otherwise stop_small_unhit_pool: the layer is not pursued.", "small")

# b: proposed layer
ss.panel(ax, 100, 118, "b")
ss.text(ax, 105, 118, "Proposed: models trained on sequence")
ss.text(ax, 100, 111.5, "Input: the sequence of a no-hit contig or open reading frame.", "small")
ss.text(ax, 100, 107.3, "Candidates are public models trained on reference sequences;", "small")
ss.text(ax, 100, 103.1, "this project trains none of them.", "small")
y = 101
for k, r in enumerate(layers.itertuples(index=False)):
    yy = y - 11.5 * (k + 1)
    ss.text(ax, 100, yy + 4.2, r.target, "small")
    ss.arrow(ax, (119, yy + 4.2), (124, yy + 4.2))
    ss.box(ax, 124, yy, 46, 8.5, r.question, r.candidate, bold=False, edge=LEARNED, lw=1.2, dashed=True)
yb = y - 11.5 * len(layers)
for k in range(len(layers)):
    ss.line(ax, (170, y - 11.5 * (k + 1) + 4.25), (174, y - 11.5 * (k + 1) + 4.25))
ss.line(ax, (174, y - 11.5 + 4.25), (174, yb - 11))
ss.arrow(ax, (174, yb - 11), (170, yb - 11))
ss.data(ax, 124, yb - 16, 46, 10, "hit_evidence.tsv", "a separate column")
ss.text(ax, 100, yb - 22.5, "provenance.json would record model name, version and the", "small")
ss.text(ax, 100, yb - 26.7, "hash of the weights. Tool names are candidates until version,", "small")
ss.text(ax, 100, yb - 30.9, "license and accuracy are checked.", "small")

# c: constraints and planned test
ss.panel(ax, 180, 118, "c")
ss.text(ax, 185, 118, "Added beside the homology call")
rows = [[c.contig, c.category if not u else "none", c.learned_label_illustrative if u else "not run"]
        for c, u in zip(contigs.itertuples(index=False), unhit) if u or c.contig in ("c1", "c2")]
yb = table(180, 113, ["contig", "homology call", "learned column"], rows, [13, 25, 28], ["left", "left", "left"])
ss.text(ax, 180, yb - 4, "Learned labels here are illustrative, not model output.", "small")
y = yb - 11
ss.text(ax, 180, y, "Fixed constraints", "body")
for k, s in enumerate(["A contig with a hit keeps its call; the layer is not run on it.",
                       "Counts, EM values and existing calls are identical with",
                       "the option on or off (a required test). Default: off.",
                       "A learned score never decides a structural zero."]):
    ss.text(ax, 182, y - 5 - 4.2 * k, s, "small")
y -= 26
ss.text(ax, 180, y, "Planned comparison", "body")
ss.swatch(ax, 182, y - 5.5, "host", "alignment only")
ss.swatch(ax, 212, y - 5.5, "learned", "plus learned layer")
for k, s in enumerate(["Same benchmark, taxa held out of the reference at",
                       "several ranks. Per held-out level: taxa recovered",
                       "and false assignments, with and without the layer.",
                       "The held-out taxa are unseen by the alignment",
                       "databases; the public models may still have seen them."]):
    ss.text(ax, 182, y - 11 - 4.2 * k, s, "small")
ss.save(fig, __file__)
