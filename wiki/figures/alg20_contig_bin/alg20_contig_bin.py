"""Slide 20: contig-bin, label-blind grouping of contigs that have no reference (toy example of six contigs)."""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
contigs = pd.read_csv(HERE / "input" / "contigs.tsv", sep="\t", keep_default_na=False)
pairs = pd.read_csv(HERE / "input" / "pairs.tsv", sep="\t")
opt = pd.read_csv(HERE / "input" / "thresholds.tsv", sep="\t").set_index("option")["default"]
MAX_GC, TNF, TNF_MATE = opt["--max-gc-diff"], opt["--min-tnf-sim"], opt["--min-tnf-sim-mate"]
COV_R, COV_COS, MIN_N = opt["--min-cov-corr"], opt["--min-cov-cosine"], int(opt["--min-samples-coabundance"])
MIN_READS, MIN_MATES, MIN_LEN = opt["--min-total-reads"], int(opt["--min-mate-links"]), opt["--min-bin-contig-len"]

# ---- the algorithm on the toy data (follows contig_bins._coverage_matrices, _pair_edge_evidence,
#      _complete_linkage_bins and _diagnose_splits) ----------------------------------------------------------
names = list(contigs["contig"])
idx = {n: i for i, n in enumerate(names)}
samples = [c for c in contigs.columns if c.startswith("s")]
counts = contigs[samples].to_numpy(float)
lengths = contigs["length"].to_numpy(float)
gc = contigs["gc"].to_numpy(float)
hit = list(contigs["best_hit"])
n = len(names)
x = np.log1p(counts / (lengths[:, None] / 1000.0))            # log1p(reads per kb)
unit = x / np.linalg.norm(x, axis=1)[:, None]
cov_cos = unit @ unit.T
cen = x - x.mean(axis=1, keepdims=True)
z = cen / np.linalg.norm(cen, axis=1)[:, None]
cov_r = z @ z.T
total = counts.sum(axis=1)
support = (total >= MIN_READS) & ((counts > 0).sum(axis=1) >= 2)
coab = len(samples) >= MIN_N
tnf = np.eye(n)
mates = np.zeros((n, n), int)
for r in pairs.itertuples(index=False):
    a, b = idx[r.contig_a], idx[r.contig_b]
    tnf[a, b] = tnf[b, a] = r.tnf_sim
    mates[a, b] = mates[b, a] = r.mate_links


def edge(a, b):
    """(ok, mate_ok, cov_ok, reason) for one pair."""
    if abs(gc[a] - gc[b]) > MAX_GC + 1e-12:
        return False, False, False, "no: GC differs"
    mate_ok = mates[a, b] >= MIN_MATES
    cov_ok = bool(coab and support[a] and support[b] and cov_r[a, b] >= COV_R and cov_cos[a, b] >= COV_COS)
    if not (mate_ok or cov_ok):
        return False, False, False, "no: coverage differs"
    if tnf[a, b] < (TNF_MATE if mate_ok else TNF):
        return False, False, False, f"no: TNF < {TNF:.2f}"
    return True, mate_ok, cov_ok, "mates" if mate_ok else "coverage"


eligible = [i for i in range(n) if lengths[i] >= MIN_LEN and (not hit[i] or contigs["category"][i] == "unclassified")]
adj = {i: set() for i in range(n)}
mate_adj = {i: set() for i in range(n)}
score = {}
for a, b in combinations(eligible, 2):
    ok, mate_ok, cov_ok, _ = edge(a, b)
    if ok:
        adj[a].add(b), adj[b].add(a)
        if mate_ok:
            mate_adj[a].add(b), mate_adj[b].add(a)
        s = 0.5 * tnf[a, b] + 0.5 * max(0.0, cov_r[a, b]) if cov_ok else tnf[a, b]
        score[(a, b)] = s + min(mates[a, b], 20) * 0.05


def compatible(c1, c2):
    """Complete linkage: every pair across the two clusters must pass; returns (ok, mean score, mean TNF)."""
    if not any(v in adj[u] for u in c1 for v in c2):
        return False, -1.0, 0.0
    bridge = any(v in mate_adj[u] for u in c1 for v in c2)
    tn, sc = [], []
    for u in c1:
        for v in c2:
            if abs(gc[u] - gc[v]) > MAX_GC + 1e-12 or tnf[u, v] < min(TNF, TNF_MATE):
                return False, -1.0, 0.0
            if mates[u, v] < MIN_MATES or (coab and support[u] and support[v]):
                if not (coab and support[u] and support[v]) and not bridge:
                    return False, -1.0, 0.0
                if coab and support[u] and support[v] and (cov_r[u, v] < COV_R or cov_cos[u, v] < COV_COS):
                    return False, -1.0, 0.0
            tn.append(tnf[u, v])
            sc.append(score.get((min(u, v), max(u, v)), tnf[u, v]))
    if np.mean(tn) < (TNF_MATE if bridge else TNF):
        return False, -1.0, 0.0
    return True, float(np.mean(sc)), float(np.mean(tn))


clusters = [[i] for i in eligible if adj[i]]
merges = []
while len(clusters) > 1:
    best = None
    for i, j in combinations(range(len(clusters)), 2):
        ok, sc, mt = compatible(clusters[i], clusters[j])
        if ok and (best is None or sc > best[0]):
            best = (sc, i, j, mt)
    if best is None:
        break
    sc, i, j, mt = best
    merges.append((clusters[i], clusters[j], sc, mt))
    clusters[i] = sorted(clusters[i] + clusters[j])
    del clusters[j]
bins = sorted([c for c in clusters if len(c) >= 2], key=lambda c: -lengths[c].sum())
bin_of = {m: f"bin_{k:04d}" for k, c in enumerate(bins, 1) for m in c}

# split diagnosis: a pair in two different default panel rows, at least one with a reference, that passes `edge`
splits = [(a, b) for a, b in combinations(range(n), 2) if (hit[a] or hit[b]) and hit[a] != hit[b] and edge(a, b)[0]]

# ---- drawing ------------------------------------------------------------------------------------------------
fig, ax = ss.slide("Grouping the contigs of one unknown organism into a bin",
                   "contig-bin applies fixed thresholds to three signals that do not use sample groups. "
                   "No model is trained. The bins are optional input to panel-build.")
PANEL, GREY, LIGHT = ss.COLOR["panel"], ss.GREY, ss.LIGHT
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})


def table(x0, y0, header, rows, widths, aligns, row_h=4.5):
    """A table with three thin rules; numbers right-aligned. Returns the y of the bottom rule."""
    w_all = sum(widths)
    ss.line(ax, (x0, y0), (x0 + w_all, y0), lw=0.8)
    ss.line(ax, (x0, y0 - row_h), (x0 + w_all, y0 - row_h))
    for k, row in enumerate([header, *rows]):
        cx = x0
        for cell, w, al in zip(row, widths, aligns):
            ss.text(ax, cx + 0.8 if al == "left" else cx + w - 0.8, y0 - row_h * (k + 0.5), cell, "small", ha=al)
            cx += w
    yb = y0 - row_h * (len(rows) + 1)
    ss.line(ax, (x0, yb), (x0 + w_all, yb), lw=0.8)
    return yb


# a: inputs
ss.panel(ax, 8, 118, "a")
ss.text(ax, 13, 118, "Inputs: one finished run, six contigs")
ss.data(ax, 8, 105, 22, 8, "contigs.fa", "GC, 4-mers")
ss.data(ax, 32, 105, 32, 8, "contig_counts.tsv", "reads per sample")
ss.data(ax, 66, 105, 18, 8, "--bam", "optional")
rows = [[c.contig, f"{c.length:,}", f"{c.gc:.2f}", c.best_hit or "none", f"{int(total[i]):,}"]
        for i, c in enumerate(contigs.itertuples(index=False))]
yb = table(8, 100, ["contig", "length (bp)", "GC", "reference hit", "reads"], rows, [13, 17, 11, 21, 14],
           ["left", "right", "right", "left", "right"])
ss.text(ax, 8, yb - 4, f"Contigs of {int(MIN_LEN)} bp or longer without a reference hit can be binned.", "small")
ss.text(ax, 8, yb - 8, "metadata.tsv is not an input: groups cannot shape a bin.", "small")

axp = ss.inset(fig, 20, 13, 60, 36)
long = pd.DataFrame(x, index=names, columns=samples).reset_index(names="contig").melt(
    "contig", var_name="sample", value_name="v")
role = {i: ("bin" if i in bin_of else "hit" if hit[i] else "single") for i in range(n)}
pal = {names[i]: {"bin": PANEL, "hit": GREY, "single": LIGHT}[role[i]] for i in range(n)}
sns.lineplot(data=long, x="sample", y="v", hue="contig", palette=pal, marker="o", markersize=3, lw=0.9,
             legend=False, ax=axp)
axp.set_xlabel("Sample")
axp.set_ylabel("log(1 + reads per kb)")
axp.set_ylim(0, 4.5)
for nme, lab, dy in (("c1", "c1, c2, c3", 0.3), ("c6", "c6", -0.3), ("c5", "c4, c5", 0.0)):
    axp.text(5.15, x[idx[nme], -1] + dy, lab, fontsize=7, va="center")
axp.set_xlim(-0.3, 6.6)

# b: pair evidence
ss.panel(ax, 90, 118, "b")
ss.text(ax, 95, 118, "Evidence for a pair of contigs")
show = [("c1", "c2"), ("c2", "c3"), ("c1", "c3"), ("c4", "c5"), ("c1", "c6"), ("c4", "c6")]
rows = []
for a_, b_ in show:
    a, b = idx[a_], idx[b_]
    ok, mate_ok, cov_ok, why = edge(a, b)
    if ok and (a, b) in splits:
        why = "yes, reported only"
    elif ok:
        why = "yes: " + why
    rows.append([f"{a_}, {b_}", f"{abs(gc[a] - gc[b]):.2f}", f"{tnf[a, b]:.2f}", f"{cov_r[a, b]:.2f}",
                 f"{cov_cos[a, b]:.2f}", str(mates[a, b]), why])
yb = table(90, 113, ["pair", "GC diff.", "TNF", "r", "cos", "mates", "linked"], rows,
           [12, 12, 9, 9, 9, 10, 25], ["left", "right", "right", "right", "right", "right", "left"])
ss.text(ax, 90, yb - 4, "TNF: cosine similarity of the 136 reverse-complement-merged 4-mer", "small")
ss.text(ax, 90, yb - 7.6, "frequencies. r, cos: Pearson and cosine of log(1 + reads per kb).", "small")
y = yb - 14
ss.text(ax, 90, y, "A pair is linked when", "body")
ss.text(ax, 92, y - 5, rf"GC difference $\leq$ {MAX_GC:.2f}, and either", "small")
ss.text(ax, 95, y - 9.4, rf"mates $\geq$ {MIN_MATES} and TNF $\geq$ {TNF_MATE:.2f}, or", "small")
ss.text(ax, 95, y - 13.8, rf"r $\geq$ {COV_R:.2f}, cos $\geq$ {COV_COS:.2f} and TNF $\geq$ {TNF:.2f}", "small")
ss.text(ax, 92, y - 18.6, rf"Coverage counts only with $\geq$ {MIN_N} samples and $\geq$ {int(MIN_READS)} reads.", "small")
y -= 26
ss.text(ax, 90, y, "Clusters grow by complete linkage", "body")
for k, (c1, c2, sc, mt) in enumerate(merges):
    left = " + ".join(names[i] for i in c1)
    right = " + ".join(names[i] for i in c2)
    ss.text(ax, 92, y - 5 - 4.4 * k, f"{k + 1}.  {left}  with  {right}:  mean TNF {mt:.2f}, score {sc:.2f}", "small")
ss.text(ax, 92, y - 5 - 4.4 * len(merges), "Every pair across the two clusters must pass the", "small")
ss.text(ax, 92, y - 9 - 4.4 * len(merges), rf"GC, coverage and TNF $\geq$ {TNF_MATE:.2f} checks; c1 and c3 do.", "small")

# c: result
ss.panel(ax, 180, 118, "c")
ss.text(ax, 185, 118, "Bins, and what is only reported")
pos = {"c1": (192, 105), "c2": (212, 105), "c3": (232, 105), "c4": (192, 89), "c5": (212, 89), "c6": (232, 89)}
half = 4.0
for a, b in combinations(range(n), 2):
    ok, mate_ok, cov_ok, why = edge(a, b)
    if not ok:
        continue
    (xa, ya), (xb, yb2) = pos[names[a]], pos[names[b]]
    ss.line(ax, (xa + half, ya), (xb - half, yb2), dashed=(a, b) in splits)
    ss.text(ax, (xa + xb) / 2, ya + 2.2, "split" if (a, b) in splits else why, "small", ha="center")
for nme, (px, py) in pos.items():
    i = idx[nme]
    ss.box(ax, px - half, py - half / 1.4, 2 * half, 2 * half / 1.4, nme, bold=False, size="small",
           fill={"bin": PANEL, "hit": "white", "single": "white"}[role[i]])
b1 = bins[0]
ss.box(ax, 185, 99, 54, 12.5, dashed=True, fill="none")
ss.text(ax, 241.5, 105.2, bin_of[b1[0]], "small", rotation=90, ha="center")
ss.swatch(ax, 185, 80, "panel", "in a bin")
ss.text(ax, 206, 80, "dashed line: reported pair", "small")

ss.data(ax, 180, 66, 27, 8, "contig_bins.tsv")
ss.data(ax, 209, 66, 27, 8, "bin_summary.tsv")
ss.data(ax, 180, 56, 33, 8, "split_diagnosis.tsv")
ss.text(ax, 215, 60, "pairs that fit but sit", "small")
ss.text(ax, 215, 56.4, "in two panel rows", "small")
n_unm = sum(1 for i in range(n) if not hit[i])
n_after = n_unm - sum(len(b) - 1 for b in bins)
ss.text(ax, 180, 49.5, "Panel rows for contigs without a reference", "body")
ss.text(ax, 182, 45, f"default panel-build: {n_unm}, one per contig", "small")
ss.text(ax, 182, 40.8, f"panel-build --contig-bins: {n_after}", "small")
ss.text(ax, 182, 36.6, f"c1, c2, c3 become denovo|{bin_of[b1[0]]}|unmatched", "small")
ss.text(ax, 180, 30, "What stays apart", "body")
ss.text(ax, 182, 25.5, "c4 and c5 fit, but c5 has a reference hit:", "small")
ss.text(ax, 182, 21.3, "listed as anchored_vs_unmatched, not merged.", "small")
ss.text(ax, 182, 17.1, "c6 follows c1 across samples (r = "
        f"{cov_r[idx['c1'], idx['c6']]:.2f}),", "small")
ss.text(ax, 182, 12.9, f"but its GC differs by {abs(gc[idx['c1']] - gc[idx['c6']]):.2f}: no link.", "small")
ss.text(ax, 182, 8.7, "Different reference hits never merge.", "small")
ss.save(fig, __file__)
