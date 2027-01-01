"""Slide 24: the optional Rust helpers, how Python finds and calls them, and what happens on failure."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
helpers = pd.read_csv(HERE / "input" / "helpers.tsv", sep="\t")
example = pd.read_csv(HERE / "input" / "find_example.tsv", sep="\t")
outcomes = pd.read_csv(HERE / "input" / "outcomes.tsv", sep="\t")

ORDER = [("native_dir", "$UNCLASSIFIED_META_NATIVE_DIR"), ("target_release", "native/target/release"), ("path", "PATH")]


def find(row, switch="1"):
    """native.find on the toy table: the first location that holds the tool, None when switched off."""
    if switch.strip().lower() in ("0", "false", "no", "off"):
        return None
    return next((name for key, name in ORDER if row[key] == "yes"), None)


def table(ax, x, y, cols, rows, row_h=4.5, mono=()):
    """Thin-rule table. cols: [(header, width, align)]; returns the y of the bottom rule."""
    w = sum(c[1] for c in cols)
    ss.line(ax, (x, y), (x + w, y))
    ss.line(ax, (x, y - 5.2), (x + w, y - 5.2))
    for r, cells in enumerate([[c[0] for c in cols], *rows]):
        yy = y - 2.6 if r == 0 else y - 5.2 - row_h * (r - 0.5) - 0.4
        cx = x
        for j, (cell, (_, cw, align)) in enumerate(zip(cells, cols)):
            ss.text(ax, cx + (cw - 1.5 if align == "right" else 0), yy, cell, "small", ha=align,
                    mono=(j in mono and r > 0))
            cx += cw
    bottom = y - 5.2 - row_h * len(rows) - 0.8
    ss.line(ax, (x, bottom), (x + w, bottom))
    return bottom


fig, ax = ss.slide("Optional Rust helpers and how Python calls them",
                   "Each helper is a separate program run through subprocess. Without it, or with "
                   "UNCLASSIFIED_META_NATIVE=0, the Python code runs.")
ss.swatch(ax, 196, 134, "native", "Rust helper")
ss.swatch(ax, 222, 134, "ours", "Python code")

# ---- a: native.find --------------------------------------------------------------------------------------
ss.panel(ax, 8, 118, "a")
ss.text(ax, 14, 118, "native.find(tool): where a helper is looked for")
bx, bw, bh = 8, 58, 7.5
ys = [103, 91, 79, 67]
labels = ["UNCLASSIFIED_META_NATIVE=0 ?", "1   $UNCLASSIFIED_META_NATIVE_DIR/tool",
          "2   native/target/release/tool", "3   tool on PATH"]
for i, (y, lab) in enumerate(zip(ys, labels)):
    ss.box(ax, bx, y, bw, bh, "", edge=ss.COLOR["ours"])
    ss.fit(ax, ss.text(ax, bx + 2, y + bh / 2, lab, "small"), (bx, y, bw, bh))
    if i:
        ss.arrow(ax, (bx + bw / 2, ys[i - 1]), (bx + bw / 2, y + bh), label=None)
        ss.text(ax, bx + bw / 2 + 2, y + bh + 2.2, "no" if i == 1 else "not there", "small")
    ss.arrow(ax, (bx + bw, y + bh / 2), (bx + bw + 8, y + bh / 2))
    ss.text(ax, bx + bw + 9.5, y + bh / 2, "None" if i == 0 else "path", "small")
ss.arrow(ax, (bx + bw / 2, ys[-1]), (bx + bw / 2, ys[-1] - 4.5))
ss.text(ax, bx + bw / 2 + 2, ys[-1] - 2.4, "not there", "small")
ss.text(ax, bx + bw / 2, ys[-1] - 6.5, "None", "small", ha="center")
ss.text(ax, 8, 53.5, "path: the helper runs.   None: the Python code runs.", "small")

ss.text(ax, 8, 46, "Example: three tools on one machine", "small")
rows = [[r.tool, r.native_dir, r.target_release, r.path, find(r) or "None"] for _, r in example.iterrows()]
short = {"$UNCLASSIFIED_META_NATIVE_DIR": "1", "native/target/release": "2", "PATH": "3", "None": "None"}
rows = [[*r[:4], short[r[4]]] for r in rows]
bottom = table(ax, 8, 42, [("tool", 24, "left"), ("in 1", 11, "left"), ("in 2", 11, "left"), ("in 3", 11, "left"),
                           ("find", 13, "left")], rows, mono=(0,))
off = {find(r, "0") for _, r in example.iterrows()}
ss.text(ax, 8, bottom - 4, f"With UNCLASSIFIED_META_NATIVE=0: {', '.join(str(v) for v in off)} for all.", "small")
ss.text(ax, 8, bottom - 8.2, "um-em not found and --engine native: the command", "small")
ss.text(ax, 8, bottom - 12.4, "stops before any work. It never falls back.", "small")

# ---- b: what each helper replaces ----------------------------------------------------------------------
X = 86
ss.panel(ax, X, 118, "b")
ss.text(ax, X + 6, 118, "What each helper replaces and what goes through the pipes")
cols = [("Rust helper call", 49, "left"), ("Python function it replaces", 51, "left"),
        ("Protocol (input → output)", 60, "left")]
rows = [[r.call, r.replaces, r.protocol] for _, r in helpers.iterrows()]
bottom_b = table(ax, X, 114, cols, rows, row_h=3.75, mono=(0,))
ss.line(ax, (X, 114.6), (X + 49 - 3, 114.6), lw=1.6, color=ss.COLOR["native"])
ss.line(ax, (X + 49, 114.6), (X + 100 - 3, 114.6), lw=1.6, color=ss.COLOR["ours"])
ss.text(ax, X, bottom_b - 4, "um-fragments and um-paf are used whenever they are found, and the result is identical to the "
        "Python code (same values, order and errors).", "small")
ss.text(ax, X, bottom_b - 8.2, "um-fragments: only for an unread Bowtie 2 stream and UTF-8 text. "
        "um-paf returns integers only; Python computes the ratios.", "small")

# ---- c: return signals ------------------------------------------------------------------------------------
ss.panel(ax, X, 60, "c")
ss.text(ax, X + 6, 60, "What the helper returns and what Python does")
rows = [[r.helper, r.signal, r.python] for _, r in outcomes.iterrows()]
prev = None
for r in rows:                                   # name each helper once
    r[0], prev = ("" if r[0] == prev else r[0]), r[0]
table(ax, X, 56, [("helper", 21, "left"), ("signal", 44, "left"), ("Python", 44, "left")], rows, row_h=4.6, mono=(0,))
ss.text(ax, X, 8.5, "defer: um-paf answers only ASCII files with plain integers (sign, digits, 64 bits).", "small")

# ---- d: um-em ---------------------------------------------------------------------------------------------
X2 = 200
ss.panel(ax, X2, 60, "d")
ss.text(ax, X2 + 6, 60, "um-em is an EM engine")
lines = ["Chosen with --engine native;", "the default --engine python", "starts no helper.", "",
         "Counts agree within the stop", "tolerance, not byte for byte.", "",
         "Each manifest records it:", '"engine": "native" and', '"engine_native": {helper, ...}', "",
         "taxa-uncertainty and the", "joint-em merge refuse EM", "tables of the other engine."]
for i, s in enumerate(lines):
    ss.text(ax, X2, 54 - 3.5 * i, s, "small")
ss.save(fig, __file__)
