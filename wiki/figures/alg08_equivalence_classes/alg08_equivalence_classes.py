"""Slide 8: from Bowtie 2 alignments to equivalence classes, and the two policies for shared fragments."""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
DECOY = "decoy_"
MINUS = "−"


# ---------------------------------------------------------------- the algorithm on the toy data
def candidate_set(recs: pd.DataFrame, seq2feature: dict) -> tuple:
    """fragments.best_refs + fragment_class: features/decoys of the alignments at the best AS (single reads)."""
    hit = recs[recs["sequence"] != "*"]
    if hit.empty:
        return ()
    best = hit[hit["AS"] == hit["AS"].max()]
    return tuple(sorted({seq2feature[s] for s in best["sequence"]}))


def outcome_of_class(cls: tuple) -> str:
    """fragments.outcome_of_class."""
    targets = [c for c in cls if not c.startswith(DECOY)]
    decoys = [c for c in cls if c.startswith(DECOY)]
    if not targets and not decoys:
        return "unmapped"
    if targets and decoys:
        return "ambiguous_decoy"
    if targets:
        return targets[0] if len(targets) == 1 else "ambiguous"
    return decoys[0] if len(decoys) == 1 else "decoy_mixed"


def dominated(classes: dict) -> set:
    """em.dominated: targets whose maximum-likelihood share is exactly zero."""
    members: dict = {}
    for k in classes:
        for t in k:
            members.setdefault(t, []).append(frozenset(k))
    out = set()
    for b, ks in members.items():
        cand = frozenset.intersection(*ks) - {b}
        if any(len(members[a]) > len(ks) for a in cand):
            out.add(b)
    return out


def em_counts(classes: dict, tol: float = 1e-4, max_iter: int = 200000) -> dict:
    """Plain EM from the start of em._fit_component (even split among non-dominated candidates), stopped by the
    tangent-plane certificate max_i grad_i - N <= tol (em._gap). The package accelerates the same map (SQUAREM)."""
    targets = sorted({t for k in classes for t in k})
    dom = dominated(classes)
    n_tot = sum(classes.values())
    counts = {t: 0.0 for t in targets}
    for k, n in classes.items():
        live = [t for t in k if t not in dom] if len(k) > 1 else list(k)
        for t in live:
            counts[t] += n / len(live)
    theta = {t: counts[t] / n_tot for t in targets}
    for _ in range(max_iter):
        grad = {t: sum(n / sum(theta[u] for u in k) for k, n in classes.items() if t in k) for t in targets}
        if max(grad.values()) - n_tot <= tol:
            break
        theta = {t: theta[t] * grad[t] / n_tot for t in targets}          # E-step and M-step in one line
    return {t: theta[t] * n_tot for t in targets}


def round_preserving(values: dict, decimals: int = 6) -> dict:
    """em.round_preserving (largest remainder)."""
    scale = 10 ** decimals
    keys = list(values)
    exact = np.array([values[k] * scale for k in keys])
    floor = np.floor(exact)
    short = int(round(exact.sum())) - int(floor.sum())
    floor[np.argsort(-(exact - floor))[:max(short, 0)]] += 1
    return {k: float(f) / scale for k, f in zip(keys, floor)}


aln = pd.read_csv(HERE / "input" / "alignments.tsv", sep="\t")
s2f_tab = pd.read_csv(HERE / "input" / "seq2feature.tsv", sep="\t")
s2f = dict(zip(s2f_tab["sequence"], s2f_tab["feature_or_decoy"]))
features = sorted(s2f_tab.loc[s2f_tab["kind"] == "target", "feature_or_decoy"].unique())
decoys = sorted(s2f_tab.loc[s2f_tab["kind"] == "decoy", "feature_or_decoy"].unique())

frag_rows, classes = [], Counter()
for frag, recs in aln.groupby("fragment", sort=True):
    cls = candidate_set(recs, s2f)
    classes[cls] += 1
    shown = ", ".join(f"{r.sequence}: {str(int(r.AS)).replace('-', MINUS)}" for r in recs.itertuples()
                      if r.sequence != "*") or "no alignment"
    frag_rows.append((frag, shown, "; ".join(cls) if cls else "(none)"))
n_input = sum(classes.values())

# --ambiguous ledger: panel._ledger_policy
led_feat, led = Counter(), Counter()
for cls, n in classes.items():
    o = outcome_of_class(cls)
    (led_feat if o in features else led)[o] += n
# --ambiguous em: panel.quantify
mapped = {c: n for c, n in classes.items() if c}
em = round_preserving(em_counts(mapped), 6)
em_feat = {t: v for t, v in em.items() if not t.startswith(DECOY)}
em_led = {**{t: v for t, v in em.items() if t.startswith(DECOY)}, "unmapped": classes.get((), 0)}


def num(v, em_col=False):
    return f"{v:.3f}" if em_col else f"{int(v)}"


ledger_names = ["ambiguous", "ambiguous_decoy", *decoys, "decoy_mixed", "unmapped"]
out_rows = [(f, num(led_feat.get(f, 0)), num(em_feat.get(f, 0), True)) for f in features]
out_rows.append(("assigned_to_features", num(sum(led_feat.values())), num(sum(em_feat.values()), True)))
out_rows += [(o, num(led.get(o, 0)), num(em_led[o], True) if o in em_led else "0") for o in ledger_names]
tot_led = sum(led_feat.values()) + sum(led.values())
tot_em = sum(em_feat.values()) + sum(em_led.values())
assert tot_led == n_input and abs(tot_em - n_input) < 1e-6
out_rows.append(("input_fragments", num(tot_led), num(tot_em, True)))


# ---------------------------------------------------------------- drawing
def table(ax, x, y, header, rows, widths, aligns, row_h=4.3, rule_after=()):
    """A table with three thin rules; returns the y of the bottom rule."""
    w = sum(widths)
    xs = np.cumsum([0, *widths])

    def cells(vals, yy, bold=False):
        for j, v in enumerate(vals):
            if aligns[j] == "r":
                ss.text(ax, x + xs[j + 1] - 1.0, yy, v, "small", ha="right", bold=bold)
            else:
                ss.text(ax, x + xs[j] + 1.0, yy, v, "small", bold=bold)
    ss.line(ax, (x, y), (x + w, y), lw=0.8)
    cells(header, y - row_h / 2 - 0.1)
    ss.line(ax, (x, y - row_h - 0.3), (x + w, y - row_h - 0.3), lw=0.4)
    yy = y - row_h - 0.6
    for i, r in enumerate(rows):
        cells(r, yy - row_h / 2)
        yy -= row_h
        if i in rule_after:
            ss.line(ax, (x, yy), (x + w, yy), lw=0.3, dashed=True)
    ss.line(ax, (x, yy - 0.2), (x + w, yy - 0.2), lw=0.8)
    return yy - 0.2


fig, ax = ss.slide("panel-quant: one candidate set per fragment, then equivalence classes",
                   "Reads are aligned to targets and decoys together. Fragments with the same best-scoring "
                   "candidates are pooled before they are counted.")

TOP = 103.0
# ---- a
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Best-scoring alignments of each fragment")
ss.data(ax, 8, 107, 18, 8, "reads", size="small")
ss.arrow(ax, (26, 111), (31, 111))
ss.box(ax, 31, 107, 28, 8, "Bowtie 2", "--sensitive -k 10", size="small")
ss.arrow(ax, (66, 111), (59, 111))
ss.data(ax, 66, 107, 25, 8, "panel/index", size="small")
ya = table(ax, 8, TOP, ["fragment", "alignments (sequence: AS)", "candidate set"], frag_rows,
           [12, 33, 38], ["l", "l", "l"])
notes = ["AS: alignment score of Bowtie 2 (0 = exact match).",
         "Only alignments at the best AS of a mate are used; for read",
         "pairs the best alignments of both mates are pooled.",
         "seq2feature.tsv gives the feature or decoy of a sequence:",
         "  " + "; ".join(f"{', '.join(g['sequence'])} → {f}" for f, g in s2f_tab.groupby("feature_or_decoy", sort=False)
                          if not f.startswith(DECOY)),
         "  " + "; ".join(f"{', '.join(g['sequence'])} → {f}" for f, g in s2f_tab.groupby("feature_or_decoy", sort=False)
                          if f.startswith(DECOY)),
         "Two sequences of one feature (f02) give one candidate."]
for i, s in enumerate(notes):
    ss.text(ax, 8, ya - 4.5 - 3.6 * i, s, "small")

# ---- b
ss.panel(ax, 98, 119, "b")
ss.text(ax, 103, 119, "Equivalence classes of the sample")
ss.data(ax, 98, 107, 44, 8, "equivalence_classes.tsv", size="small")
ss.data(ax, 145, 107, 29, 8, "unique_counts.tsv", size="small")
class_rows = [("; ".join(c) if c else "(none)", str(n), outcome_of_class(c)) for c, n in sorted(classes.items())]
yb = table(ax, 98, TOP, ["candidates", "fragments", "outcome"], class_rows, [38, 14, 24], ["l", "r", "l"])
ss.arrow(ax, (92, TOP - 26), (97.5, TOP - 26))
ss.text(ax, 98, yb - 6, "Outcome of a class (fragments.outcome_of_class)")
rules = [("no candidate", "unmapped"), ("one target", "that feature"), ("several targets", "ambiguous"),
         ("targets and decoys", "ambiguous_decoy"), ("one decoy class", "decoy_<class>"),
         ("several decoy classes", "decoy_mixed")]
yr = table(ax, 98, yb - 9.5, ["candidate set", "outcome"], rules, [38, 38], ["l", "l"])
ss.text(ax, 98, yr - 4, "unique_counts.tsv: the classes with one target only.", "small")

# ---- c
ss.panel(ax, 182, 119, "c")
ss.text(ax, 187, 119, "Classes with several candidates")
ss.text(ax, 182, 114.4, "--ambiguous ledger (default): booked in the ledger,", "small")
ss.text(ax, 182, 110.9, "counted for no feature.", "small")
ss.text(ax, 182, 107.4, "--ambiguous em: shared by EM, decoys included.", "small")
n_feat = len(features)
yc = table(ax, 182, TOP, ["counts.tsv, ledger.tsv", "ledger", "em"], out_rows, [36, 13, 15], ["l", "r", "r"],
           rule_after=(n_feat - 1, len(out_rows) - 2))
ss.arrow(ax, (174.5, TOP - 26), (181.5, TOP - 26))
ss.text(ax, 182, yc - 4, "em: expected fragments, written with 6 decimals.", "small")
ss.text(ax, 182, yc - 7.6, "Both columns add up to the input fragments.", "small")

pax = ss.inset(fig, 196, 10, 46, 27)
plot = pd.DataFrame([{"feature": f, "policy": p, "fragments": v}
                     for f in features for p, v in (("ledger", led_feat.get(f, 0)), ("em", em_feat.get(f, 0)))])
sns.barplot(data=plot, x="feature", y="fragments", hue="policy", saturation=1, ax=pax, width=0.7,
            palette={"ledger": ss.COLOR["host"], "em": ss.COLOR["ours"]})
pax.set_xlabel("")
pax.set_ylabel("fragments in counts.tsv")
pax.legend(frameon=False, title=None, loc="upper right", handlelength=1.0, borderaxespad=0)
ss.save(fig, __file__)
