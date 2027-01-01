"""Shared drawing rules for the algorithm slides of the wiki.

Every slide is one 16:9 figure (254 x 143 mm), drawn in the lab's Nature style (Arial, black text, thin
lines, white background, NPG colours with one fixed meaning each). A slide script reads only its own
`input/` folder and writes `<name>.png`, `<name>.pdf` and `<name>.svg` next to itself.

    import slide_style as ss
    fig, ax = ss.slide("How ambiguous reads are assigned")   # ax: a drawing area in millimetres
    ss.box(ax, 20, 80, 40, 14, "panel-quant", "Bowtie 2, all alignments")
    ss.arrow(ax, (60, 87), (80, 87))
    ss.save(fig, __file__)

Rules a slide must keep:
  - white background, no shaded panels, no gradients, no rounded boxes, no drop shadows, no icons or emoji;
  - text is black Arial, 7 pt or larger; one short title, left aligned; no coloured or bold call-outs;
  - colour marks a category (COLOR below) and nothing else; the same category has the same colour on every slide;
  - numbers shown in a worked example come from `input/` and are computed by the script, never typed in;
  - plots use seaborn with these rcParams (`saturation=1` for bars), no grid, no value label on every bar.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

HERE = Path(__file__).resolve().parent
WIKI = HERE.parent
W_MM, H_MM = 254.0, 142.875
INK, GREY, LIGHT = "#000000", "#4D4D4D", "#CFCFCF"
NPG = dict(red="#E64B35", cyan="#4DBBD5", green="#00A087", navy="#3C5488",
           salmon="#F39B7F", lavender="#8491B4", mint="#91D1C2", darkred="#DC0000",
           brown="#7E6148", beige="#B09C85")


def apply_style():
    if os.environ.get("PGL_WIKI"):
        sys.path.insert(0, str(Path(os.environ["PGL_WIKI"]) / "paper-format/nature-figures"))
        import nature_style
        nature_style.apply()
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "unclassified-meta",
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.linewidth": 0.5, "axes.grid": False, "legend.frameon": False})


# One meaning per colour, on every slide.
COLOR = {
    "ours": NPG["navy"],             # this pipeline's own step or estimate
    "host": GREY,                    # host, rRNA, decoy, reference/baseline
    "unknown": LIGHT,                # unclassified, unmatched, not assessed
    "virus": NPG["red"],
    "bacteria": NPG["green"],
    "fungi": NPG["brown"],
    "plant": NPG["mint"],
    "classifier": NPG["cyan"],       # Centrifuger / Kraken2 side
    "panel": NPG["salmon"],          # assembled-contig panel side
    "learned": NPG["lavender"],      # a learned (ML) model or its score
    "native": NPG["darkred"],        # Rust helper
    "truth": INK,
}

SIZE = {"title": 12, "head": 9, "body": 8, "small": 7}
LW = 0.6
_FITS: list = []                     # (text, rectangle, axes) of labels that must stay inside their shape


def slide(title: str, sub: str | None = None):
    """A blank slide and its millimetre drawing area (x 0-254 left to right, y 0-143 bottom to top)."""
    apply_style()
    plt.rcParams.update({"font.size": SIZE["body"], "axes.labelsize": SIZE["body"], "axes.titlesize": SIZE["body"],
                         "xtick.labelsize": SIZE["small"], "ytick.labelsize": SIZE["small"],
                         "legend.fontsize": SIZE["small"]})
    fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W_MM)
    ax.set_ylim(0, H_MM)
    ax.axis("off")
    ax.text(8, H_MM - 9, title, fontsize=SIZE["title"], fontweight="bold", va="center", ha="left", color=INK)
    if sub:
        ax.text(8, H_MM - 16, sub, fontsize=SIZE["body"], va="center", ha="left", color=INK)
    return fig, ax


def inset(fig, x: float, y: float, w: float, h: float):
    """A normal plotting axes placed in slide millimetres (for seaborn plots inside a slide)."""
    return fig.add_axes([x / W_MM, y / H_MM, w / W_MM, h / H_MM])


def fit(ax, t, rect):
    """Declare that text `t` must stay inside rect = (x, y, w, h); `audit` checks it."""
    _FITS.append((t, rect, ax))
    return t


def text(ax, x, y, s, size="body", bold=False, italic=False, ha="left", va="center", color=INK, mono=False, **kw):
    return ax.text(x, y, s, fontsize=SIZE.get(size, size), fontweight="bold" if bold else "normal",
                   fontstyle="italic" if italic else "normal", ha=ha, va=va, color=color,
                   family="DejaVu Sans Mono" if mono else None, **kw)


def box(ax, x, y, w, h, label="", sub=None, fill="white", edge=INK, lw=LW, bold=True, dashed=False, size="body"):
    """A process: square-cornered rectangle, label on the first line, optional plain second line."""
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge, linewidth=lw,
                           linestyle=(0, (3, 2)) if dashed else "-"))
    if label and sub:
        _FITS.append((text(ax, x + w / 2, y + h / 2 + 2.2, label, size, bold=bold, ha="center"), (x, y, w, h), ax))
        _FITS.append((text(ax, x + w / 2, y + h / 2 - 2.4, sub, "small", ha="center"), (x, y, w, h), ax))
    elif label:
        _FITS.append((text(ax, x + w / 2, y + h / 2, label, size, bold=bold, ha="center"), (x, y, w, h), ax))
    return (x, y, w, h)


def data(ax, x, y, w, h, label="", sub=None, fold=3.0, size="small"):
    """A file or table: a sheet with a folded corner."""
    pts = [(x, y), (x + w, y), (x + w, y + h - fold), (x + w - fold, y + h), (x, y + h)]
    ax.add_patch(Polygon(pts, closed=True, facecolor="white", edgecolor=INK, linewidth=LW))
    ax.plot([x + w - fold, x + w - fold, x + w], [y + h, y + h - fold, y + h - fold], color=INK, lw=LW)
    if label and sub:
        _FITS.append((text(ax, x + w / 2, y + h / 2 + 2.0, label, size, ha="center", mono=True), (x, y, w, h), ax))
        _FITS.append((text(ax, x + w / 2, y + h / 2 - 2.2, sub, "small", ha="center"), (x, y, w, h), ax))
    elif label:
        _FITS.append((text(ax, x + w / 2, y + h / 2, label, size, ha="center", mono=True), (x, y, w, h), ax))
    return (x, y, w, h)


def swatch(ax, x, y, key, label=None, w=3.0, h=3.0):
    """A colour key entry: filled square and its plain label."""
    ax.add_patch(Rectangle((x, y - h / 2), w, h, facecolor=COLOR.get(key, key), edgecolor="none"))
    if label:
        text(ax, x + w + 1.5, y, label, "small")


def arrow(ax, p0, p1, label=None, dashed=False, lw=LW, color=INK, label_dy=2.0, head=6):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=f"-|>,head_length={head / 10},head_width={head / 25}",
                                 mutation_scale=10, linewidth=lw, color=color, shrinkA=0, shrinkB=0,
                                 linestyle=(0, (3, 2)) if dashed else "-"))
    if label:
        text(ax, (p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2 + label_dy, label, "small", ha="center")


def elbow(ax, p0, p1, first="h", **kw):
    """An arrow with one right angle: horizontal then vertical ('h') or vertical then horizontal ('v')."""
    mid = (p1[0], p0[1]) if first == "h" else (p0[0], p1[1])
    ax.plot([p0[0], mid[0]], [p0[1], mid[1]], color=kw.get("color", INK), lw=kw.get("lw", LW),
            linestyle=(0, (3, 2)) if kw.get("dashed") else "-", solid_capstyle="butt")
    arrow(ax, mid, p1, **kw)


def line(ax, p0, p1, dashed=False, lw=LW, color=INK):
    ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=color, lw=lw, linestyle=(0, (3, 2)) if dashed else "-",
            solid_capstyle="butt")


def step(ax, x, y, n):
    """A step number, as plain bold text."""
    text(ax, x, y, str(n), "head", bold=True, ha="center")


def panel(ax, x, y, letter):
    text(ax, x, y, letter, "head", bold=True)


def reads(ax, x, y, n, key, w=9.0, h=1.4, gap=1.0, per_row=1):
    """n short bars standing for reads of one category, stacked downwards from (x, y)."""
    for i in range(n):
        ax.add_patch(Rectangle((x + (i % per_row) * (w + 1), y - (i // per_row) * (h + gap)), w, h,
                               facecolor=COLOR.get(key, key), edgecolor="none"))


def save(fig, script: str | os.PathLike, name: str | None = None):
    """Write <name>.png/.pdf/.svg next to the script."""
    here = Path(script).resolve().parent
    name = name or Path(script).stem
    _save(fig, here, name)
    return here / f"{name}.png"


def audit(fig) -> list[str]:
    """Layout faults of a slide: text that leaves the slide, two texts that overlap, text wider than the box
    or sheet it was drawn in. An empty list means none were found."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    frame = fig.bbox
    faults, items = [], []
    for ax in fig.axes:
        for t in ax.texts:
            if not t.get_text().strip() or not t.get_visible():
                continue
            b = t.get_window_extent(r)
            items.append((t, b))
            if b.x0 < frame.x0 - 1 or b.x1 > frame.x1 + 1 or b.y0 < frame.y0 - 1 or b.y1 > frame.y1 + 1:
                faults.append(f"outside the slide: {t.get_text()!r}")
    for i, (t1, b1) in enumerate(items):
        for t2, b2 in items[i + 1:]:
            w = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
            h = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
            if w > 2 and h > 2:
                faults.append(f"overlap: {t1.get_text()!r} and {t2.get_text()!r}")
    for t, (x, y, w, h), ax in _FITS:
        if t.figure is not fig:
            continue
        b = t.get_window_extent(r)
        p0, p1 = ax.transData.transform((x, y)), ax.transData.transform((x + w, y + h))
        if b.x0 < p0[0] - 1 or b.x1 > p1[0] + 1 or b.y0 < p0[1] - 1 or b.y1 > p1[1] + 1:
            faults.append(f"does not fit its box: {t.get_text()!r}")
    return faults


def _save(fig, here: Path, name: str):
    if name.startswith("alg") and name[3:5].isdigit():
        ax = fig.axes[0]
        text(ax, W_MM - 8, H_MM - 9, name[3:5], "head", bold=True, ha="right", color=GREY)
        line(ax, (8, H_MM - 19.5), (W_MM - 8, H_MM - 19.5), color=LIGHT)
    faults = audit(fig)
    for f in faults:
        print(f"[slide_style] {name}: {f}", file=sys.stderr)
    if faults and os.environ.get("SLIDE_STRICT", "1") != "0":
        raise SystemExit(f"{name}: {len(faults)} layout fault(s); fix them (SLIDE_STRICT=0 only to look at a draft)")
    meta = {"pdf": {"Creator": None, "Producer": None, "CreationDate": None}, "svg": {"Creator": None, "Date": None}, "png": {"Software": None}}
    for ext in ("pdf", "svg", "png"):                # the slide keeps its full 16:9 frame: no tight crop
        fig.savefig(here / f"{name}.{ext}", metadata=meta[ext], dpi=300)
    svg = here / f"{name}.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)
