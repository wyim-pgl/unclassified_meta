"""Slide 7: panel-build - contigs of a run become features; host, rRNA and the other contigs become decoys."""
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
INP = HERE / "input"
contigs = pd.read_csv(INP / "contig_category.tsv", sep="\t", keep_default_na=False)
weights = pd.read_csv(INP / "contig_counts.tsv", sep="\t").set_index("contig").sum(axis=1).to_dict()
pairs = pd.read_csv(INP / "unmatched_self.tsv", sep="\t")
par = pd.read_csv(INP / "parameters.tsv", sep="\t").set_index("key")["value"]
decoy_refs = pd.read_csv(INP / "decoy_references.tsv", sep="\t")
CATS = set(par["categories"].split(","))
SAME, CL_ID, CL_COVER = float(par["same_identity"]), float(par["cluster_min_identity"]), float(par["cluster_min_cover"])
NS = {"virus": par["namespace_virus"], "virus_protein": par["namespace_virus_protein"]}
length = dict(zip(contigs["contig"], contigs["length"]))


# ---------------------------------------------------------------- the algorithm (after panel.py)
def clean_title(title: str, acc: str) -> str:
    t = title[len(acc):].strip() if title.startswith(acc) else title
    return t.split(",")[0].strip()


def organism_of(title: str) -> str:
    return title[title.rindex("[") + 1:title.rindex("]")]


picked = contigs[contigs["category"].isin(CATS)]
# panel.cluster_unmatched: BLASTN pairs at >= 90 % identity over >= 50 % of the shorter contig, single linkage
unmatched = sorted(picked.loc[picked["best_hit"] == "", "contig"], key=lambda c: (-length[c], c))
cluster = {c: i + 1 for i, c in enumerate(unmatched)}
for q, s, pid, alen in pairs.itertuples(index=False):
    if q != s and pid >= CL_ID and alen >= CL_COVER * min(length[q], length[s]):
        lo, hi = sorted((cluster[q], cluster[s]))
        cluster = {c: (lo if v == hi else v) for c, v in cluster.items()}

# panel.define_features: one bin per closest reference (or organism of the protein, or cluster)
bins = defaultdict(list)
for r in picked.itertuples(index=False):
    if not r.best_hit:
        key = ("denovo", f"cluster_{cluster[r.contig]:04d}", "unmatched")
    elif r.method == "diamond_blastx":
        key = (NS["virus_protein"], "org:" + organism_of(r.best_hit_title).replace(" ", "_"), "protein_like")
    else:
        key = (NS["virus"], r.best_hit, "nt")
    bins[key].append(r)

features, contig_feature = [], {}
for (ns, acc, kind), members in bins.items():
    wid = None
    if kind == "nt":
        w = np.array([weights[m.contig] for m in members], dtype=float)
        wid = float((np.array([float(m.identity) for m in members]) * w).sum() / w.sum())
        cls = "same" if wid >= SAME else "like"
        name = clean_title(members[0].best_hit_title, acc)
        label = name if cls == "same" else f"{name}-like"
    elif kind == "protein_like":
        cls, label = kind, f"{organism_of(members[0].best_hit_title)}-like (protein only)"
    else:
        cls, label = "unmatched", f"unmatched sequence {acc.replace('_', ' ')}"
    fid = f"{ns}|{acc}|{cls}"
    features.append({"feature_id": fid, "label": label, "namespace": ns, "accession": acc, "identity_class": cls,
                     "contigs": [m.contig for m in members], "weighted_identity": wid,
                     "total_length": sum(int(m.length) for m in members), "title": members[0].best_hit_title})
    for m in members:
        contig_feature[m.contig] = fid
features.sort(key=lambda f: (-f["total_length"], f["feature_id"]))
# reference genomes of the nucleotide bins: inside a 'same' feature, a feature of their own next to a 'like' bin
ref_feature = {}
for f in [f for f in features if f["identity_class"] in ("same", "like")]:
    if f["identity_class"] == "same":
        ref_feature[f["accession"]] = f["feature_id"]
    else:
        fid = f"{f['namespace']}|{f['accession']}|reference"
        ref_feature[f["accession"]] = fid
        features.append({"feature_id": fid, "label": f"{clean_title(f['title'], f['accession'])} (reference genome)",
                         "identity_class": "reference", "contigs": [], "weighted_identity": None})

# panel.fa / seq2feature.tsv, in the order panel-build writes them
seq_rows = []
for r in contigs.itertuples(index=False):
    if r.contig in contig_feature:
        seq_rows.append((f"contig|{r.contig}", contig_feature[r.contig], "target", "contig"))
    else:
        seq_rows.append((f"decoy|other_contigs|{r.contig}", "decoy_other_contigs", "decoy", "decoy"))
seq_rows += [(f"ref|{acc}", fid, "target", "reference") for acc, fid in ref_feature.items()]
for d, s in decoy_refs.itertuples(index=False):
    seq_rows.append((f"decoy|{d[len('decoy_'):]}|{s}", d, "decoy", "decoy"))
n_target = sum(r[2] == "target" for r in seq_rows)
n_decoy = len(seq_rows) - n_target
n_from_contigs = sum(bool(f["contigs"]) for f in features)


# ---------------------------------------------------------------- drawing
def table(ax, x, y, header, rows, widths, aligns, row_h=4.3, rule_after=()):
    w = sum(widths)
    xs = np.cumsum([0, *widths])

    def cells(vals, yy):
        for j, v in enumerate(vals):
            if aligns[j] == "r":
                ss.text(ax, x + xs[j + 1] - 1.0, yy, v, "small", ha="right")
            else:
                ss.text(ax, x + xs[j] + 1.0, yy, v, "small")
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


def para(ax, x, y, lines, dy=3.6):
    for i, s in enumerate(lines):
        ss.text(ax, x, y - dy * i, s, "small")
    return y - dy * len(lines)


fig, ax = ss.slide("panel-build: contigs become features, everything else becomes a decoy",
                   f"Example: {len(contigs)} contigs of a finished run give {n_from_contigs} features from contigs, "
                   f"{len(features) - n_from_contigs} reference-genome feature and three decoy classes.")

# ---- a
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Contigs of the run (contig_category.tsv, contig_counts.tsv)")
rows_a = [(r.contig, r.category, r.method.replace("-", "\u2013") if r.method == "-" else r.method, f"taxID {r.best_hit}" if r.method == "centrifuger" else r.best_hit or "–", f"{float(r.identity):.1f}" if r.identity else "–",
           str(int(weights[r.contig]))) for r in contigs.itertuples(index=False)]
ya = table(ax, 8, 115, ["contig", "category", "method", "closest reference", "identity %", "fragments"], rows_a,
           [10, 18, 23, 23, 13, 13], ["l", "l", "l", "l", "r", "r"])
ss.arrow(ax, (109, 100), (115, 100))

# ---- b
ss.panel(ax, 116, 119, "b")
ss.text(ax, 121, 119, "Features: one bin per closest reference (features.tsv)")
rows_b = [(f["label"], f["feature_id"], ", ".join(f["contigs"]) or "–",
           f"{f['weighted_identity']:.2f}" if f["weighted_identity"] is not None else "–") for f in features]
yb = table(ax, 116, 115, ["label", "feature_id", "contigs", "identity %"], rows_b, [42, 62, 13, 13],
           ["l", "l", "l", "r"])
same = next(f for f in features if f["identity_class"] == "same")
ms = [r for r in contigs.itertuples(index=False) if r.contig in same["contigs"]]
calc = " + ".join(f"{float(m.identity):.1f} × {int(weights[m.contig])}" for m in ms)
tot = sum(int(weights[m.contig]) for m in ms)
ss.text(ax, 116, yb - 4.5, f"Identity of a bin is weighted by fragments: ({calc}) / {tot} = {same['weighted_identity']:.2f}", "small")
ss.text(ax, 116, yb - 8.1, "feature_id = namespace | closest reference, organism or cluster | identity class", "small")

# ---- rules
y0 = ya - 7
ss.text(ax, 8, y0, "How a contig gets its feature")
y = para(ax, 8, y0 - 4.5, [
    f"--categories {par['categories']} selects the contigs (default: virus);",
    "--contigs FILE selects them by name instead.",
    "BLASTN or TBLASTX hit: one bin per closest reference. Weighted",
    f"  nucleotide identity at least --same-identity {SAME:g}: class same,",
    "  label X. Below it: class like, label X-like.",
    "DIAMOND blastx hit only: binned by the organism of the protein,",
    "  class protein_like, label X-like (protein only).",
    f"No hit: BLASTN among these contigs, at least {CL_ID:g} % identity over",
    f"  {100 * CL_COVER:g} % of the shorter one, single linkage; one feature per cluster",
    "  (namespace denovo, class unmatched). --contig-bins uses the bins",
    "  of contig-bin instead.",
    "Reference genome of a nucleotide bin (unless --no-reference-genomes):",
    "  added to a same feature; a feature of its own (class reference)",
    "  next to a like bin, so reads of the real X are not counted as X-like.",
    "--strain-clusters: one feature per strain cluster of a reference;",
    "  parent_feature holds the id of the whole bin.",
])

# ---- c
yc0 = yb - 15
ss.panel(ax, 116, yc0, "c")
ss.text(ax, 121, yc0, "Panel sequences: each is a target or a decoy (panel.fa, seq2feature.tsv)")
yc = table(ax, 116, yc0 - 4, ["sequence", "feature_or_decoy", "kind", "source"], seq_rows, [36, 64, 15, 15],
           ["l", "l", "l", "l"], row_h=4.0)
for i, r in enumerate(seq_rows):
    ss.swatch(ax, 116 + 36 + 64 + 9.5, yc0 - 4 - 4.0 - 0.6 - 4.0 * i - 2.0, "panel" if r[2] == "target" else "host",
              w=2.2, h=2.2)
para(ax, 116, yc - 4.2, [
    f"{n_target} target and {n_decoy} decoy sequences. Decoys: host genome(s), rRNA reference, the run's other contigs",
    "(--no-host-decoy, --no-rrna-decoy, --no-other-contig-decoy); contigs of a loaded host or rRNA are left out.",
    "decoys.tsv lists the decoy classes. provenance.json is written last: panel_id, checksums of inputs and",
    "panel files, parameters, namespaces, tool versions. panel-quant refuses a panel without it.",
])
ss.save(fig, __file__)
for f in features:
    print(f["feature_id"], f["label"], f["contigs"], f["weighted_identity"])
