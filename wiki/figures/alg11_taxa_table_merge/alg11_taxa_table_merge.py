"""Slide 11: taxa-table --per-read (LCA or EM at one rank) and the post-hoc merge with the panel features."""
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


def num(v):
    return f"{float(v):g}"


def table(ax, x, y, widths, header, rows, aligns, rules=()):
    """Thin-rule table; a cell that starts with ` is set in the fixed-width font. Returns the bottom y."""
    total = sum(widths)
    ss.line(ax, (x, y), (x + total, y))
    for i, row in enumerate([header] + list(rows)):
        yc = y - RH * (i + 0.5)
        cx = x
        for cell, w, al in zip(row, widths, aligns):
            mono = cell.startswith("`")
            ss.text(ax, cx + 0.8 if al == "left" else cx + w - 0.8, yc, cell.lstrip("`"), "small", ha=al, mono=mono)
            cx += w
        if i == 0 or i in rules:
            ss.line(ax, (x, y - RH * (i + 1)), (x + total, y - RH * (i + 1)), lw=0.4)
    yb = y - RH * (len(rows) + 1)
    ss.line(ax, (x, yb), (x + total, yb))
    return yb


# ---- the example -----------------------------------------------------------------------------------------------
tax = read("taxonomy.tsv").set_index("taxid")
opt = read("options.tsv").set_index("option")["value"]
RANK, MIN_SCORE, MIN_HITLEN = opt["rank"], int(opt["min_score"]), int(opt["min_hitlen"])
lines = read("per_read.tsv")
panel_reads = read("panel_reads.tsv")
panel_tax = read("panel_taxonomy.tsv").set_index("feature_id")["taxid"]


def path(t):
    out = [t]
    while tax.loc[out[-1], "parent"] != out[-1]:
        out.append(tax.loc[out[-1], "parent"])
    return out


def lca(ts):
    common = set(path(ts[0])).intersection(*[set(path(t)) for t in ts[1:]])
    return next(t for t in path(ts[0]) if t in common)


def at_rank(t):
    return next((x for x in path(t) if tax.loc[x, "rank"] == RANK), None)


def em_counts(classes):
    """Maximum-likelihood expected reads per candidate from {candidates: reads} (plain EM, to convergence)."""
    targets = sorted({t for c in classes for t in c})
    theta = {t: 1.0 / len(targets) for t in targets}
    total = sum(classes.values())
    for _ in range(10000):
        cnt = dict.fromkeys(targets, 0.0)
        for c, n in classes.items():
            s = sum(theta[t] for t in c)
            for t in c:
                cnt[t] += n * theta[t] / s
        new = {t: cnt[t] / total for t in targets}
        done = max(abs(new[t] - theta[t]) for t in targets) < 1e-13
        theta = new
        if done:
            break
    return {t: round(v, 6) for t, v in cnt.items()}, theta


reads, classes = [], {}
led = {m: dict(kept_at_rank=0, unresolved_above_rank=0, dropped_lineages=0, below_threshold=0, unclassified=0)
       for m in ("lca", "em")}
lca_counts = {}
for rid, grp in lines.groupby("read", sort=False):
    hits = grp[grp["taxid"] != "0"]
    ok = hits[(hits["score"].astype(int) >= MIN_SCORE) & (hits["hitlen"].astype(int) >= MIN_HITLEN)]
    acc = list(dict.fromkeys(ok["taxid"]))
    if not acc:
        status = "below_threshold" if len(hits) else "unclassified"
        for m in led:
            led[m][status] += 1
        shown = f"none (score {hits['score'].iloc[0]})" if len(hits) else "none (no hit)"
        reads.append((rid, shown, "`" + status, ""))
        continue
    t = acc[0] if len(acc) == 1 else lca(acc)
    at = at_rank(t)
    if at:
        lca_counts[at] = lca_counts.get(at, 0) + 1
        led["lca"]["kept_at_rank"] += 1
    else:
        led["lca"]["unresolved_above_rank"] += 1
    key = tuple(sorted({at_rank(x) for x in acc}))          # every accepted taxon of the toy lies at or below the rank
    classes[key] = classes.get(key, 0) + 1
    reads.append((rid, ", ".join(acc), at if at else f"{t}: above the rank", "{" + ", ".join(key) + "}"))
em_tab, theta = em_counts(classes)
led["em"]["kept_at_rank"] = sum(em_tab.values())
n_in = len(reads)
for m in led:
    assert abs(sum(led[m].values()) - n_in) < 1e-6, "the ledger must close"
taxa = sorted(set(lca_counts) | set(em_tab))

# panel side: the reads without an accepted assignment, counted on the panel (default --ambiguous ledger)
uncl = [r[0] for r in reads if r[2].startswith("`")]
assert list(panel_reads["read"]) == uncl, "the panel counts exactly the reads the classifier left"
pcount = panel_reads[panel_reads["feature"] != ""].groupby("feature").size().to_dict()
panel_rest = int((panel_reads["feature"] == "").sum())
plan = {}
for f in pcount:
    t = panel_tax.get(f, "")
    plan[f] = at_rank(t) if t else None
merged = {}
for m, tab in (("lca", lca_counts), ("em", em_tab)):
    out = {t: float(tab.get(t, 0)) for t in taxa}
    for f, n in pcount.items():
        out[plan[f] or f] = out.get(plan[f] or f, 0.0) + n
    merged[m] = out
recon = {}
for m in led:
    recon[m] = {"classified_kept_at_rank": led[m]["kept_at_rank"],
                "classified_dropped_lineages": led[m]["dropped_lineages"],
                "classified_unresolved_above_rank": led[m]["unresolved_above_rank"],
                "panel_features": sum(pcount.values()), "panel_rest": panel_rest}
    assert abs(sum(recon[m].values()) - n_in) < 1e-6, "classified side + panel side = all reads"

# ---- the slide -------------------------------------------------------------------------------------------------
fig, ax = ss.slide("One count table from per-read classifier lines and panel features",
                   "taxa-table --per-read counts each read once at one rank, by lowest common ancestor (default) or "
                   "by EM; --merge-panel then adds the panel features.")

# a: input
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Taxonomy of the index and the reads of one sample", "body")
pos = {"F": (22, 112), "G": (22, 105.5), "A": (14, 99), "B": (30, 99), "A1": (14, 92.5)}
for t, (x, y) in pos.items():
    ss.text(ax, x, y, t, "body", ha="center")
    p = tax.loc[t, "parent"]
    if p != t:
        ss.line(ax, (pos[p][0] + (x - pos[p][0]) * 0.25, pos[p][1] - 1.8), (x, y + 1.9), lw=0.5)
for y, lab in ((112, "family"), (105.5, "genus"), (99, f"species: the rows of the table (--rank S)"), (92.5, "strain")):
    ss.text(ax, 37, y, lab, "small")
ss.text(ax, 8, 86.5, f"Accepted line: score ≥ {MIN_SCORE} (--min-score), hit length ≥ {MIN_HITLEN} "
        "(--min-hitlen).", "small")
ya = table(ax, 8, 83, [9, 25, 28, 23], ["read", "accepted taxa", "--assign lca", "--assign em: class"],
           reads, ["left", "left", "left", "left"])
for i, s in enumerate(["lca: the read is counted for the lowest common ancestor of its",
                       "accepted taxa, followed up to the rank; an ancestor above the rank",
                       "leaves the table (unresolved_above_rank).",
                       "em: each taxon is followed up to the rank first; reads with the",
                       "same set of candidates form one class."]):
    ss.text(ax, 8, ya - 4.5 - 3.7 * i, s, "small")

# b: the two tables
ss.arrow(ax, (93.5, 62), (99.5, 62))
ss.panel(ax, 102, 119, "b")
ss.text(ax, 107, 119, "The same reads under the two rules", "body")
rows_b = [["`counts.tsv", "", ""]] + [[t, num(lca_counts.get(t, 0)), num(em_tab.get(t, 0))] for t in taxa]
rows_b += [["`ledger.tsv", "", ""]] + [["`" + k, num(led["lca"][k]), num(led["em"][k])] for k in led["lca"]]
rows_b += [["`input_fragments", str(n_in), str(n_in)]]
yb = table(ax, 102, 113, [40, 12, 12], ["", "lca", "em"], rows_b, ["left", "right", "right"],
           rules=(len(taxa) + 1,))
ss.text(ax, 102, yb - 6, "EM on the classes of this sample", "body")
ss.text(ax, 102, yb - 11, "reads per class:  " + ",   ".join("{" + ", ".join(k) + "}: " + str(n)
                                                              for k, n in sorted(classes.items())), "small")
shared = classes[tuple(taxa)]
ss.text(ax, 102, yb - 16, "maximum-likelihood shares:  " + ",  ".join(
    rf"$\theta_{{{t}}}$ = {theta[t]:.2f}" for t in taxa), "small")
for i, t in enumerate(taxa):
    ss.text(ax, 102, yb - 21 - 4.5 * i, f"{t} = {classes[(t,)]} + {shared} × {theta[t]:.2f} = {num(em_tab[t])} "
            "expected reads", "small")
for i, s in enumerate(["A dropped lineage, a taxon above the rank and a taxID",
                       "missing from the taxonomy are candidates too: a shared",
                       "read is never forced onto a taxon of the table."]):
    ss.text(ax, 102, yb - 32 - 3.7 * i, s, "small")

# c: merge with the panel
ss.arrow(ax, (168, 62), (174, 62))
ss.panel(ax, 177, 119, "c")
ss.text(ax, 182, 119, "--merge-panel with --panel-taxonomy", "body")
rows_p = []
for r in panel_reads.itertuples():
    if not r.feature:
        rows_p.append([r.read, "unmapped", "", "`panel_rest"])
    else:
        t = panel_tax.get(r.feature, "")
        rows_p.append([r.read, r.feature, t or "none", f"added to row {plan[r.feature]}" if plan[r.feature]
                       else "stays its own row"])
ss.text(ax, 177, 114, "panel-quant counted the reads the classifier left:", "small")
yc = table(ax, 177, 111, [9, 16, 13, 31], ["read", "feature", "taxID", "at the merge"], rows_p,
           ["left", "left", "left", "left"])
order = taxa + [f for f in pcount if plan[f] is None]
src = {t: ("classifier",) for t in taxa}
for f in pcount:
    src.setdefault(plan[f] or f, ())
    src[plan[f] or f] = tuple(dict.fromkeys(src[plan[f] or f] + ("panel",)))
ss.text(ax, 177, yc - 5.5, "merged/counts.tsv", "small", mono=True)
yc2 = table(ax, 177, yc - 8.5, [45, 12, 12], ["row", "lca", "em"],
            [[t, num(merged["lca"][t]), num(merged["em"][t])] for t in order],
            ["left", "right", "right"])
for i, t in enumerate(order):
    for j, k in enumerate(src[t]):
        ss.swatch(ax, 190 + 4 * j, yc - 8.5 - RH * (i + 1.5), k)
ss.swatch(ax, 177, yc2 - 4, "classifier", "classifier reads")
ss.swatch(ax, 207, yc2 - 4, "panel", "panel reads")
ss.text(ax, 177, yc2 - 10.5, "merged/reconciliation.tsv", "small", mono=True)
rows_r = [["`" + k, num(recon["lca"][k]), num(recon["em"][k])] for k in recon["lca"]]
rows_r += [["`total_input_reads", str(n_in), str(n_in)]]
yc3 = table(ax, 177, yc2 - 13.5, [51, 9, 9], ["", "lca", "em"], rows_r, ["left", "right", "right"],
            rules=(len(rows_r) - 1,))
for i, s in enumerate(["The two sides hold different reads, so the parts add up",
                       "to the reads of the sample. If they do not, the merge stops."]):
    ss.text(ax, 177, yc3 - 4.5 - 3.7 * i, s, "small")
ss.save(fig, __file__)
