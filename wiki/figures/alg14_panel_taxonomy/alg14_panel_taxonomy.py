"""Slide 14: panel-taxonomy, one taxID per panel feature, and what the merge does with it."""
import sys
from pathlib import Path

import pandas as pd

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
tax = read("taxonomy.tsv").set_index("taxid")
seqs = read("panel_sequences.tsv")
seqs["length"] = seqs["length"].astype(int)
hits = read("classified.tsv")
opt = read("options.tsv").set_index("option")["value"]
MIN_SUPPORT, MIN_CLASSIFIED = float(opt["min_support"]), float(opt["min_classified"])
MIN_COVER, MIN_COVER_ALT, RANK = float(opt["min_cover"]), float(opt["min_cover_alt"]), opt["rank"]
counts = read("counts.tsv")
counts["reads"] = counts["reads"].astype(int)


def path(t):
    out = [t]
    while tax.loc[out[-1], "parent"] != out[-1]:
        out.append(tax.loc[out[-1], "parent"])
    return out


def lca(ts):
    common = set(path(ts[0])).intersection(*[set(path(t)) for t in ts[1:]])
    return next(t for t in path(ts[0]) if t in common)


def sequence_taxa(min_cover):
    """sequence -> its taxon (LCA of the accepted taxIDs) or None, as panel_taxonomy.build does."""
    out = {}
    for s in seqs.itertuples():
        h = hits[(hits["sequence"] == s.sequence) & (hits["taxid"] != "0")]
        kept = [t for t, hl in zip(h["taxid"], h["hitlen"].astype(int))
                if not min_cover or min(1.0, hl / s.length) >= min_cover]
        out[s.sequence] = (kept[0] if len(kept) == 1 else lca(kept)) if kept else None
    return out


def consensus(feature, seq_taxid):
    """(taxID or None, support, classified fraction, support per node) of one feature (panel_taxonomy.consensus)."""
    sub = seqs[seqs["feature_id"] == feature]
    total = sub["length"].sum()
    cl = {s: seq_taxid[s] for s in sub["sequence"] if seq_taxid[s] is not None}
    cl_len = sum(sub.set_index("sequence")["length"][s] for s in cl)
    frac = cl_len / total
    if not cl or frac < MIN_CLASSIFIED:
        return None, 0.0, frac, {}
    support = {}
    for s, t in cl.items():
        for node in path(t):
            support[node] = support.get(node, 0) + int(sub.set_index("sequence")["length"][s])
    ok = [n for n, v in support.items() if v / cl_len >= MIN_SUPPORT]
    best = max(ok, key=lambda n: (len(path(n)), support[n]))
    return best, support[best] / cl_len, frac, {n: v / cl_len for n, v in support.items()}


def at_rank(t):
    return next((x for x in path(t) if tax.loc[x, "rank"] == RANK), None)


features = list(dict.fromkeys(seqs["feature_id"]))
st = sequence_taxa(MIN_COVER)
res = {f: consensus(f, st) for f in features}
st_alt = sequence_taxa(MIN_COVER_ALT)
res_alt = {f: consensus(f, st_alt) for f in features}
status = {f: "assigned" if res[f][0] else ("unclassified" if res[f][2] == 0 else "insufficient") for f in features}
merge = {}
for f in features:
    t = res[f][0]
    merge[f] = ("no_taxid", f) if not t else (("collapsed", at_rank(t)) if at_rank(t) else ("above_rank", f))
base = dict(zip(counts["row"], counts["reads"]))
with_tax = {}
for r, n in base.items():
    row = merge[r][1] if r in merge else r
    with_tax[row] = with_tax.get(row, 0) + n
assert sum(with_tax.values()) == sum(base.values()), "the merge moves reads between rows and loses none"

# ---- the slide -------------------------------------------------------------------------------------------------
fig, ax = ss.slide("One organism, one feature: a taxID for each panel feature",
                   "panel-taxonomy classifies the panel's own sequences with the index used for the reads; "
                   "taxa-table --merge-panel --panel-taxonomy then adds a feature to its taxon's row.")

# a: the sequences
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Classify the sequences of each feature", "body")
for i, (lab, sub) in enumerate([("panel-taxonomy --write-fasta", "target sequences, no decoys"),
                                ("centrifuger -x INDEX -k 5 -u", "the index and -k of the reads"),
                                ("panel-taxonomy --classified", "or all three: --centrifuger-db")]):
    ss.box(ax, 8, 105 - 12.2 * i, 48, 8.6, lab, sub, bold=False, size="small")
    if i:
        ss.arrow(ax, (32, 105 - 12.2 * i + 12.2), (32, 105 - 12.2 * i + 8.6), head=4)
pos = {"F": (72, 111), "G": (72, 104.5), "A": (65, 98), "B": (79, 98), "A1": (65, 91.5)}
for t, (x, y) in pos.items():
    ss.text(ax, x, y, t, "body", ha="center")
    p = tax.loc[t, "parent"]
    if p != t:
        ss.line(ax, (pos[p][0] + (x - pos[p][0]) * 0.25, pos[p][1] - 1.8), (x, y + 1.9), lw=0.5)
for y, lab in ((111, "family"), (104.5, "genus"), (98, "species"), (91.5, "strain")):
    ss.text(ax, 84, y, lab, "small", ha="left")
ss.text(ax, 62, 85.5, "taxonomy of the index", "small")
rows_a, rules = [], []
for f in features:
    for k, s in enumerate(seqs[seqs["feature_id"] == f].itertuples()):
        h = hits[(hits["sequence"] == s.sequence) & (hits["taxid"] != "0")]
        shown = ", ".join(dict.fromkeys(h["taxid"])) if len(h) else "none"
        hl = f"{int(h['hitlen'].astype(int).max()):,}" if len(h) else ""
        rows_a.append([f if k == 0 else "", s.sequence, f"{s.length:,}", shown, hl, st[s.sequence] or "none"])
    rules.append(len(rows_a))
ya = table(ax, 8, 76, [13, 13, 12, 16, 13, 17], ["feature", "sequence", "bp", "taxIDs", "hit bp", "its taxon"],
           rows_a, ["left", "left", "right", "left", "right", "left"], rules=rules[:-1])
for i, s in enumerate(["A sequence with several taxIDs gets their lowest common ancestor.",
                       "A taxID counts from --min-score and --min-hitlen on (default 0;",
                       "--min-hitlen auto takes both from --control-summary).",
                       "--min-cover (default 0, off): it also needs hit bp / sequence bp",
                       "of at least this value."]):
    ss.text(ax, 8, ya - 4.5 - 3.8 * i, s, "small")

# b: the consensus
ss.arrow(ax, (94, 66), (100, 66))
ss.panel(ax, 103, 119, "b")
ss.text(ax, 108, 119, "Decide per feature, by sequence length", "body")
for i, s in enumerate([f"1  classified bp / all bp ≥ --min-classified ({MIN_CLASSIFIED:g}), else no taxID",
                       "2  support of a taxon = bp of the sequences at or below it / classified bp",
                       f"3  the feature gets the deepest taxon with support ≥ --min-support ({MIN_SUPPORT:g})"]):
    ss.text(ax, 103, 113 - 4.3 * i, s, "small")
ex = next(f for f in features if res[f][0] and tax.loc[res[f][0], "rank"] != RANK and at_rank(res[f][0]) is None)
sup = res[ex][3]
order = sorted(sup, key=lambda n: -len(path(n)))
ss.text(ax, 103, 97, f"Support in {ex}", "small")
yb0 = table(ax, 103, 94, [14, 14] + [0], ["taxon", "support", ""],
            [[n, f"{sup[n]:.2f}", ""] for n in order], ["left", "right", "left"])
deep = [n for n in order if sup[n] >= MIN_SUPPORT][0]
for i, s in enumerate([f"{order[0]} and {order[1]} stay below {MIN_SUPPORT:g}.",
                       f"{deep} is the deepest taxon that",
                       f"reaches it: {ex} gets {deep}."]):
    ss.text(ax, 136, 87 - 4.3 * i, s, "small")
rows_b = []
for f in features:
    t, s_, frac, _ = res[f]
    n = seqs.loc[seqs["feature_id"] == f, "length"].sum()
    rows_b.append([f, f"{n:,}", f"{frac:.2f}", t or "none", f"{s_:.2f}" if t else "", "`" + status[f]])
yb = table(ax, 103, yb0 - 6, [12, 11, 15, 11, 13, 22], ["feature", "bp", "classified", "taxID", "support", "status"],
           rows_b, ["left", "right", "right", "left", "right", "left"])
ss.text(ax, 103, yb - 3.5, "panel_taxonomy.tsv", "small", mono=True)
changed = [f for f in features if res_alt[f][0] != res[f][0]]
gone = [s for s in st if st[s] != st_alt[s]]
row = seqs.set_index("sequence").loc[gone[0]]
hl = int(hits.loc[hits["sequence"] == gone[0], "hitlen"].astype(int).max())
f0 = changed[0]
for i, s in enumerate([f"With --min-cover {MIN_COVER_ALT:g}: the hit of {gone[0]} covers {hl:,} of {row.length:,} bp",
                       f"and no longer counts. {f0} is then classified {res_alt[f0][2]:.2f} and gets",
                       f"{res_alt[f0][0]} with support {res_alt[f0][1]:.2f}."]):
    ss.text(ax, 103, yb - 10 - 3.8 * i, s, "small")

# c: the merge
ss.arrow(ax, (189, 66), (195, 66))
ss.panel(ax, 198, 119, "c")
ss.text(ax, 203, 119, "At the merge, --rank S", "body")
yc = table(ax, 198, 113, [11, 10, 27], ["feature", "taxID", "collapsed.tsv status"],
           [[f, res[f][0] or "none", "`" + merge[f][0]] for f in features], ["left", "left", "left"])
ss.text(ax, 198, yc - 6, "Reads of one sample", "small")
rows_out = list(base)
side = dict(zip(counts["row"], counts["side"]))
rows_c = [[r, "", str(base[r]), str(with_tax[r]) if r in with_tax else "–"] for r in rows_out]
rows_c.append(["sum", "", str(sum(base.values())), str(sum(with_tax.values()))])
yc2 = table(ax, 198, yc - 9, [9, 9, 15, 15], ["row", "", "without", "with"], rows_c,
            ["left", "left", "right", "right"], rules=(len(rows_c) - 1,))
for i, r in enumerate(rows_out):
    ss.swatch(ax, 208, yc - 9 - RH * (i + 1.5), side[r])
ss.swatch(ax, 198, yc2 - 4, "classifier", "classifier reads")
ss.swatch(ax, 224, yc2 - 4, "panel", "panel reads")
moved = [f for f in features if merge[f][0] == "collapsed"]
for i, s in enumerate([f"{moved[0]} and row {merge[moved[0]][1]} are one organism:",
                       "without the link it is tested twice.",
                       "Allowed only for a panel counted on",
                       "the unclassified reads, so no read",
                       "is in both parts of the sum."]):
    ss.text(ax, 198, yc2 - 10 - 3.8 * i, s, "small")
ss.save(fig, __file__)
