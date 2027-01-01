"""Slide 4: per-read classification, the two thresholds, and their calibration with reversed control reads.

Reads only input/: per_read.tsv (toy Centrifuger per-read output, 8 reads), control_per_read.tsv (200 toy
control reads), real_per_read.tsv (200 toy real reads for the calibration) and options.tsv (the option values
drawn). The rules are re-implemented here on the toy data, following extract._iter_centrifuge, control._Grid /
control.summarise / control.resolve_auto_thresholds and classify_audit._audit_one_sample.
"""
import sys
from pathlib import Path

import pandas as pd
import seaborn as sns
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
IN = HERE / "input"
opt = pd.read_csv(IN / "options.tsv", sep="\t", dtype=str).set_index("option")["value"]
MIN_SCORE, MIN_HITLEN = int(opt["min_score"]), int(opt["min_hitlen"])
TARGET, TARGET_FDR = float(opt["auto_target_pct"]), float(opt["auto_target_fdr_pct"])
STATUS = {2: ("classified", ss.COLOR["classifier"]), 1: ("low score", ss.GREY), 0: ("unclassified", ss.LIGHT)}


# ---------------------------------------------------------------- the algorithm on the toy data
def is_assignment(row) -> bool:
    return row.seqID != "unclassified" and str(row.taxID) not in ("0", "")


def read_status(lines: pd.DataFrame, min_score: int, min_hitlen: int):
    """Per line: accepted or not; per read: status 2 classified, 1 low score, 0 unclassified."""
    accepted = [is_assignment(r) and r.score >= min_score and r.hitLength >= min_hitlen for r in lines.itertuples()]
    assigned = [is_assignment(r) for r in lines.itertuples()]
    status = {}
    for rid, idx in lines.groupby("readID", sort=False).indices.items():
        status[rid] = 2 if any(accepted[i] for i in idx) else 1 if any(assigned[i] for i in idx) else 0
    return accepted, assigned, status


def classified_pct(reads: pd.DataFrame, min_score: int, min_hitlen: int) -> float:
    """Share of reads that keep at least one assignment at these thresholds (one cell of control._Grid)."""
    hits = reads[[is_assignment(r) for r in reads.itertuples()]]
    kept = hits[(hits["hitLength"] >= min_hitlen) & (hits["score"] >= min_score)]["readID"].nunique()
    return 100 * kept / reads["readID"].nunique()


def control_summary(ctrl: pd.DataFrame, real: pd.DataFrame, scores, hitlens) -> pd.DataFrame:
    """control.summarise with real reads: chance-hit rate C, real share R, beyond chance and FDR upper bound."""
    rows = []
    for h in hitlens:
        for sc in scores:
            c, r = classified_pct(ctrl, sc, h), classified_pct(real, sc, h)
            rows.append({"min_hitlen": h, "min_score": sc, "control_classified_pct": c, "real_classified_pct": r,
                         "real_beyond_chance_pct": 100 * (r - c) / (100 - c) if c < 100 else 0.0,
                         "empirical_fdr_upper_pct": 100 * c / r if r > 0 else (0.0 if c == 0 else 100.0)})
    return pd.DataFrame(rows)


def auto_thresholds(df: pd.DataFrame, with_real: bool = True):
    """control.resolve_auto_thresholds: the cell `--min-hitlen auto` takes from a control summary."""
    if with_real:           # both targets met; most real reads beyond chance, then lowest C, score, hit length
        ok = df[(df["control_classified_pct"] <= TARGET) & (df["real_classified_pct"] > 0)
                & (df["empirical_fdr_upper_pct"] <= TARGET_FDR)].copy()
        ok["neg_beyond"] = -ok["real_beyond_chance_pct"]
        return ok.sort_values(["neg_beyond", "control_classified_pct", "min_score", "min_hitlen"]).iloc[0]
    ok = df[df["control_classified_pct"] <= TARGET]         # control reads only: least strict cell
    return ok.sort_values(["min_score", "min_hitlen"]).iloc[0]


lines = pd.read_csv(IN / "per_read.tsv", sep="\t", dtype={"readID": str, "seqID": str})
accepted, assigned, status = read_status(lines, MIN_SCORE, MIN_HITLEN)
n_total = len(status)
n_cls = sum(v == 2 for v in status.values())
n_low = sum(v == 1 for v in status.values())
n_nohit = sum(v == 0 for v in status.values())

ctrl = pd.read_csv(IN / "control_per_read.tsv", sep="\t", dtype={"readID": str, "seqID": str})
real = pd.read_csv(IN / "real_per_read.tsv", sep="\t", dtype={"readID": str, "seqID": str})
grid = control_summary(ctrl, real, [int(x) for x in opt["min_score_grid"].split(",")],
                       [int(x) for x in opt["min_hitlen_grid"].split(",")])
auto = auto_thresholds(grid)                        # with real reads in the summary
ctrl_only = auto_thresholds(grid, with_real=False)  # what a summary of control reads alone would give
AUTO_HITLEN, AUTO_SCORE = int(auto["min_hitlen"]), int(auto["min_score"])
at_default = grid[(grid["min_hitlen"] == int(ctrl_only["min_hitlen"])) & (grid["min_score"] == AUTO_SCORE)].iloc[0]

# classify-audit --min-hitlen auto on the eight reads
_, _, audit_status = read_status(lines, AUTO_SCORE, AUTO_HITLEN)
a_cls = sum(v == 2 for v in audit_status.values())
a_low = sum(v == 1 for v in audit_status.values())
a_nohit = sum(v == 0 for v in audit_status.values())
chance = auto["control_classified_pct"]
cls_pct = 100 * a_cls / n_total
beyond = max(0.0, 100 * (cls_pct - chance) / (100 - chance))


# ---------------------------------------------------------------- drawing helpers (local)
def table(ax, x, y, cols, rows, row_h=4.3, head_h=5.0):
    """Thin-rule table. cols = [(header, width, align)], y = top rule. Returns (column x ranges, row centres)."""
    w = sum(c[1] for c in cols)
    xs, cx = [], x
    for _, cw, _ in cols:
        xs.append((cx, cx + cw))
        cx += cw

    def put(i, yy, s, **kw):
        a, (x0, x1) = cols[i][2], xs[i]
        px = x0 + 1 if a == "left" else x1 - 1 if a == "right" else (x0 + x1) / 2
        return ss.text(ax, px, yy, s, "small", ha=a, **kw)

    ss.line(ax, (x, y), (x + w, y), lw=0.8)
    for i, c in enumerate(cols):
        put(i, y - head_h / 2, c[0])
    ss.line(ax, (x, y - head_h), (x + w, y - head_h))
    ys = []
    for k, row in enumerate(rows):
        yy = y - head_h - (k + 0.5) * row_h
        ys.append(yy)
        for i, s in enumerate(row):
            if s != "":
                put(i, yy, s)
    yb = y - head_h - len(rows) * row_h
    ss.line(ax, (x, yb), (x + w, yb), lw=0.8)
    return xs, ys, yb


def mark(ax, x, y, colour, s=2.6):
    ax.add_patch(Rectangle((x, y - s / 2), s, s, facecolor=colour, edgecolor=ss.INK, linewidth=0.3))


# ---------------------------------------------------------------- slide
fig, ax = ss.slide("Classify each read, then keep only assignments above two thresholds",
                   "Stage 2: Centrifuger writes one line per assignment. A score and a hit-length threshold sort "
                   "each read into classified, low score or unclassified.")

# a ------------------------------------------------------------------------------------------------
AX = 8.0
ss.panel(ax, AX, 119.5, "a")
ss.text(ax, AX + 5, 119.5, "One line per assignment, one status per read")
ss.box(ax, AX, 108.5, 126, 7.5)
ss.text(ax, AX + 2, 112.25, "classify-reads", "small", bold=True)
ss.text(ax, AX + 24, 112.25, f"centrifuger -x <index> -k {opt['max_assignments']} --hitk-factor {opt['hitk_factor']} "
        f"-t {opt['threads']} -1 R1 -2 R2", "small", mono=True)
ss.text(ax, AX, 103.6, "columns", "small")
ss.text(ax, AX + 12, 103.6, " ".join(lines.columns), "small", mono=True)

cols = [("readID", 10, "left"), ("seqID", 21, "left"), ("taxID", 12, "right"), ("score", 12, "right"),
        ("hitLength", 14, "right"), ("queryLength", 16, "right"), ("line accepted", 18, "center"),
        ("read status", 23, "left")]
rows, first = [], set()
for r, acc, asg in zip(lines.itertuples(), accepted, assigned):
    rows.append([r.readID, r.seqID, str(r.taxID), f"{r.score:,}", str(r.hitLength), str(r.queryLength),
                 "yes" if acc else "no" if asg else "–", ""])
xs, ys, yb = table(ax, AX, 99.8, cols, rows)
for r, yy in zip(lines.itertuples(), ys):
    if r.readID not in first:
        first.add(r.readID)
        name, colour = STATUS[status[r.readID]]
        mark(ax, xs[-1][0] + 1, yy, colour)
        ss.text(ax, xs[-1][0] + 5, yy, name, "small")

ss.text(ax, AX, yb - 4.2, "A line is accepted when seqID is not 'unclassified', taxID is not 0,", "small")
ss.text(ax, AX, yb - 7.9, f"score ≥ --min-score (default {MIN_SCORE}) and hitLength ≥ --min-hitlen "
        f"(default {MIN_HITLEN}).", "small")
y0 = yb - 13.6
for k, (code, what) in enumerate([(2, "at least one accepted line"), (1, "assignments, but none accepted"),
                                  (0, "no assignment")]):
    yy = y0 - 4.0 * k
    mark(ax, AX, yy, STATUS[code][1])
    ss.text(ax, AX + 4, yy, f"{STATUS[code][0]}: {what}", "small")
ss.text(ax, AX + 62, y0, "counted per taxon (taxa-table --per-read)", "small")
ss.arrow(ax, (AX + 53, y0), (AX + 60.5, y0))
ss.line(ax, (AX + 53, y0 - 4.0), (AX + 56, y0 - 4.0))
ss.line(ax, (AX + 53, y0 - 8.0), (AX + 56, y0 - 8.0))
ss.line(ax, (AX + 56, y0 - 4.0), (AX + 56, y0 - 8.0))
ss.arrow(ax, (AX + 56, y0 - 6.0), (AX + 60.5, y0 - 6.0))
ss.text(ax, AX + 62, y0 - 6.0, "extracted in Stage 3 (run, same two thresholds)", "small")

ss.text(ax, AX, 22.8, "classify_summary.tsv", "small", mono=True)
ss.text(ax, AX + 33, 22.8, "of this sample", "small")
table(ax, AX, 20.3, [("total_reads", 22, "right"), ("classified_reads", 25, "right"), ("low_score_reads", 26, "right"),
                     ("no_hit_reads", 24, "right"), ("unclassified_reads", 29, "right")],
      [[str(n_total), str(n_cls), str(n_low), str(n_nohit), str(n_low + n_nohit)]], row_h=4.4, head_h=4.6)

# b ------------------------------------------------------------------------------------------------
BX = 142.0
ss.panel(ax, BX, 119.5, "b")
ss.text(ax, BX + 5, 119.5, "Choosing the thresholds: reversed control reads")
bw, gap = 31.0, 5.5
for k, (label, sub) in enumerate([("control-reads", "AACGT \u2192 TGCAA"), ("Centrifuger", "same index and options"),
                                  ("control-summary", "grid of thresholds")]):
    bx = BX + k * (bw + gap)
    ss.box(ax, bx, 105.5, bw, 10, label, sub, size="small")
    if k:
        ss.arrow(ax, (bx - gap, 110.5), (bx, 110.5))
ss.text(ax, BX, 100.6, "A reversed (not complemented) read keeps its length and base composition", "small")
ss.text(ax, BX, 97.0, "but comes from no genome: every assignment of a control read is a chance hit.", "small")

pa = ss.inset(fig, BX + 13, 75.0, 40, 18.5)
sub = grid[(grid["min_score"] == AUTO_SCORE) & grid["min_hitlen"].between(18, 30)]
curves = sub.melt(id_vars="min_hitlen", value_vars=["control_classified_pct", "empirical_fdr_upper_pct"],
                  var_name="curve", value_name="pct")
CURVE = {"control_classified_pct": ss.COLOR["host"], "empirical_fdr_upper_pct": ss.COLOR["ours"]}
sns.lineplot(data=curves, x="min_hitlen", y="pct", hue="curve", palette=CURVE, marker="o", markersize=3.2, lw=0.8,
             markeredgecolor="none", legend=False, ax=pa)
pa.plot([AUTO_HITLEN], [auto["empirical_fdr_upper_pct"]], marker="o", ms=5.5, mfc="none", mec=ss.INK, mew=0.7,
        ls="none")
pa.axhline(TARGET, color=ss.INK, lw=0.5, ls=(0, (3, 2)))
pa.set_yscale("log")
pa.set_ylim(0.3, 40)
pa.set_yticks([1, 10], ["1", "10"])
pa.set_xlim(17, 31)
pa.set_xticks([18, 22, 26, 30])
pa.set_xlabel("minimum hit length")
pa.set_ylabel("%")

TX = BX + 59
ss.swatch(ax, TX, 92.6, CURVE["control_classified_pct"], "chance-hit rate C: control", w=2.6, h=2.6)
ss.text(ax, TX + 4.1, 89.0, "reads still classified (%)", "small")
ss.swatch(ax, TX, 85.4, CURVE["empirical_fdr_upper_pct"], "FDR upper = 100 \u00d7 C / R,", w=2.6, h=2.6)
ss.text(ax, TX + 4.1, 81.8, "R: real reads classified (%)", "small")
for k, s in enumerate([f"dashed: both targets, {TARGET:g} %",
                       f"hit length {int(ctrl_only['min_hitlen'])}: C {at_default['control_classified_pct']:.1f} %, "
                       f"FDR {at_default['empirical_fdr_upper_pct']:.2f} %",
                       f"hit length {AUTO_HITLEN}: C {auto['control_classified_pct']:.1f} %, "
                       f"FDR {auto['empirical_fdr_upper_pct']:.2f} %",
                       f"circle: --min-hitlen auto = {AUTO_HITLEN}"]):
    ss.text(ax, TX, 78.2 - 3.6 * k, s, "small")

for k, s in enumerate([
        "--min-hitlen auto --control-summary DIR reads control_summary.tsv and takes the cell",
        f"with C \u2264 --auto-target-pct ({TARGET:g}) and FDR upper \u2264 --auto-target-fdr-pct ({TARGET_FDR:g}) that keeps",
        "most real reads beyond chance. Without real reads in the summary: the least strict cell",
        f"with C \u2264 {TARGET:g} % (here {int(ctrl_only['min_hitlen'])}). Accepted by run, extract, taxa-table --per-read,",
        "panel-taxonomy, classify-audit and full-pipeline; classify-reads takes a number only."]):
    ss.text(ax, BX, 60.4 - 3.6 * k, s, "small")

# c ------------------------------------------------------------------------------------------------
ss.panel(ax, BX, 40.3, "c")
ss.text(ax, BX + 5, 40.3, "classify-audit --min-hitlen auto: which share may be cited")
pct = lambda v: f"{100 * v / n_total:.1f}"  # noqa: E731
table(ax, BX, 37.0, [("column (per sample)", 50, "left"), ("reads", 12, "right"), ("%", 13, "right"),
                     ("", 29, "left")],
      [["min_hitlen", str(AUTO_HITLEN), "", "  chosen by auto"],
       ["classified_reads", str(a_cls), pct(a_cls), "  cite"],
       ["below_threshold_reads", str(a_low), pct(a_low), ""],
       ["unfiltered_any_hit_reads", str(a_cls + a_low), pct(a_cls + a_low), "  do not cite"],
       ["control_chance_hit_pct", "", f"{chance:.1f}", ""],
       ["beyond_chance_classified_pct", "", f"{beyond:.1f}", "  cite"]], row_h=3.7, head_h=4.2)
ss.text(ax, BX, 7.6, f"beyond chance = (classified \u2212 chance) / (100 \u2212 chance) = ({cls_pct:.1f} \u2212 {chance:.1f}) / "
        f"(100 \u2212 {chance:.1f}) = {beyond:.1f} %", "small")

ss.save(fig, __file__)
