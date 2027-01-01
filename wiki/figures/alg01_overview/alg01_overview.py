"""Slide 1: the five stages with the sealed folder each command writes, and where the reads of one sample go."""
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
stages = pd.read_csv(HERE / "input" / "stages.tsv", sep="\t", keep_default_na=False)
steps = pd.read_csv(HERE / "input" / "steps.tsv", sep="\t", keep_default_na=False)
part = pd.read_csv(HERE / "input" / "partition.tsv", sep="\t", keep_default_na=False)

fig, ax = ss.slide("From raw reads to differential abundance in five stages",
                   "Every command writes its own folder and seals it last; the next command checks the seal before it "
                   "reads. Folder names are those of full-pipeline, shown for rank S.")


def sheet(x, y, w, h, lines):
    """A file sheet with several left-aligned lines (ss.data centres one or two)."""
    rect = ss.data(ax, x, y, w, h)
    for k, s in enumerate(lines):
        ss.fit(ax, ss.text(ax, x + 1.8, y + h - 3.0 - 3.3 * k, s, "small", mono=True), rect)
    return rect


# ------------------------------------------------------------------ a: stages
X0, GAP, TOP, STACK_H, BOX_GAP = 8.0, 4.0, 119.0, 47.0, 1.0
SHEET_Y, SHEET_H = 48.0, 12.0
ss.panel(ax, 3.2, TOP, "a")
x, entry = X0, {}
for _, st in stages.iterrows():
    w = float(st.width_mm)
    ss.text(ax, x, TOP, f"Stage {st.stage}", "head", bold=True)
    ss.text(ax, x + 14.5, TOP, st.title, "body")
    ss.line(ax, (x, TOP - 3.3), (x + w, TOP - 3.3), lw=1.0)
    ss.text(ax, x, TOP - 6.6, st.command if st.command else "one command per box", "small", mono=bool(st.command))
    mine = steps[steps.stage == st.stage].reset_index(drop=True)
    box_h = (STACK_H - (len(mine) - 1) * BOX_GAP) / len(mine)      # every column fills the same height
    for k, sp in mine.iterrows():
        y = TOP - 9.3 - box_h - k * (box_h + BOX_GAP)
        rect = ss.box(ax, x, y, w, box_h, dashed=bool(sp.optional))
        lines = [s for s in (sp.detail1, sp.detail2, sp.detail3) if s]
        pad = (box_h - 3.3 * (len(lines) + 1)) / 2 + 1.65          # the block of lines is centred in its box
        ss.fit(ax, ss.text(ax, x + 1.6, y + box_h - pad, sp["name"], "small", mono=bool(sp.is_command)), rect)
        if sp.folder:
            ss.fit(ax, ss.text(ax, x + w - 1.6, y + box_h - pad, sp.folder, "small", mono=True, ha="right"), rect)
        for j, s in enumerate(lines):
            ss.fit(ax, ss.text(ax, x + 1.6, y + box_h - pad - 3.3 * (j + 1), s, "small"), rect)
        if k == 0:
            entry[st.stage] = y + box_h / 2
    ss.arrow(ax, (x + w / 2, y), (x + w / 2, SHEET_Y + SHEET_H))
    sheet(x, SHEET_Y, w, SHEET_H, [s for s in (st.sheet1, st.sheet2, st.sheet3) if s])
    if st.stage > 1:                                  # the sealed folder of the stage before feeds this one
        xm = x - GAP / 2
        ss.line(ax, (x - GAP, SHEET_Y + SHEET_H / 2), (xm, SHEET_Y + SHEET_H / 2))
        ss.line(ax, (xm, SHEET_Y + SHEET_H / 2), (xm, entry[st.stage]))
        ss.arrow(ax, (xm, entry[st.stage]), (x, entry[st.stage]), head=4)
    x += w + GAP
ss.line(ax, (8, 43.6), (16, 43.6), dashed=True)
ss.text(ax, 17.5, 43.6, "optional: host organelles with --organelle-index; calibration with classify.min_hitlen: auto, contig-bin with panel.run_contig_bin; "
        "classify-audit and effective-abundance are separate commands.", "small")

# ------------------------------------------------------------------ b: where the reads of one sample go
raw = part[part.bar == "raw"].reset_index(drop=True)
clean = part[part.bar == "clean"].reset_index(drop=True)
n_raw, n_total = int(raw.read_pairs.sum()), int(clean.read_pairs.sum())
assert int(raw.loc[raw.key == "clean", "read_pairs"].iloc[0]) == n_total      # the second bar is the clean segment
BAR_Y, BAR_H = 16.0, 5.0
ss.panel(ax, 3.2, 38.0, "b")
ss.text(ax, 8, 38.0, "Where the read pairs of one sample go (example, RNA mode): every pair is counted once", "body")


def bar(x0, width, rows, total):
    x, edges = x0, {}
    for _, r in rows.iterrows():
        wseg = width * r.read_pairs / total
        ax.add_patch(Rectangle((x, BAR_Y), wseg, BAR_H, facecolor=ss.COLOR.get(r.color, r.color), edgecolor=ss.INK,
                               linewidth=ss.LW))
        ss.text(ax, x + wseg / 2, BAR_Y - 2.6, r.label, "small", ha="center")
        ss.text(ax, x + wseg / 2, BAR_Y - 5.9, f"{r.read_pairs:,}", "small", ha="center")
        edges[r.key] = (x, x + wseg)
        x += wseg
    return edges


def bracket(x_left, x_right, label):
    y = BAR_Y + BAR_H + 2.0
    ss.line(ax, (x_left + 0.4, y), (x_right - 0.4, y))
    for xx in (x_left + 0.4, x_right - 0.4):
        ss.line(ax, (xx, y), (xx, y - 1.2))
    ss.text(ax, (x_left + x_right) / 2, y + 2.4, label, "small", ha="center")


e1 = bar(8.0, 78.0, raw, n_raw)
bracket(e1["fastp"][0], e1["host"][1], f"removed in Stage 1: {n_raw - n_total:,}")
ss.text(ax, 8, BAR_Y + BAR_H + 9.2, f"raw read pairs: {n_raw:,}", "small")
ss.arrow(ax, (87.5, BAR_Y + BAR_H / 2), (98.5, BAR_Y + BAR_H / 2))
e2 = bar(100.0, 146.0, clean, n_total)
n_cls = int(clean.loc[clean.side == "classified", "read_pairs"].sum())
n_unc = n_total - n_cls
bracket(e2["kept"][0], e2["unresolved"][1], f"accepted Centrifuger assignment: {n_cls:,} (taxa-table)")
bracket(e2["features"][0], e2["unmapped"][1], f"not accepted: {n_unc:,} (run, panel-quant)")
ss.text(ax, 100, BAR_Y + BAR_H + 9.2, f"clean read pairs, N_total = {n_total:,}", "small")
ss.text(ax, 246, 4.0, "reconciliation.tsv: " + " + ".join(f"{v:,}" for v in clean.read_pairs) + f" = {n_total:,}",
        "small", ha="right")
ss.save(fig, __file__)
