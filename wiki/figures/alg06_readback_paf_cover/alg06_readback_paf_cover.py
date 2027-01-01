"""Slide 6: query cover and identity of a contig from PAF lines, and fragments counted once per read pair.

Reads only input/: host_cactus.paf (four toy minimap2 lines of one contig), readback.sam (five toy read pairs),
contig_category.tsv and options.tsv. The rules are re-implemented here on the toy data, following
classify.merged_cover / classify.parse_paf_cover_python, fragments.sam_fragments / primary_target /
count_primary and readback.category_counts.
"""
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
import seaborn as sns
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
IN = HERE / "input"
opt = pd.read_csv(IN / "options.tsv", sep="\t", dtype=str).set_index("option")["value"]
MIN_COVER = float(opt["host_min_cover"])


# ---------------------------------------------------------------- the algorithm on the toy data
def merged_blocks(intervals):
    """1-based inclusive intervals -> merged blocks (overlapping or adjacent intervals joined)."""
    blocks = []
    for s, e in sorted((min(a, b), max(a, b)) for a, b in intervals):
        if blocks and s <= blocks[-1][1] + 1:
            blocks[-1][1] = max(blocks[-1][1], e)
        else:
            blocks.append([s, e])
    return blocks


paf = pd.read_csv(IN / "host_cactus.paf", sep="\t", header=None, usecols=[0, 1, 2, 3, 5, 9, 10],
                  names=["query", "qlen", "qstart", "qend", "target", "matches", "block"])
paf["lo"], paf["hi"] = paf["qstart"] + 1, paf["qend"]                # 0-based half-open -> 1-based inclusive
blocks = merged_blocks(zip(paf["lo"], paf["hi"]))
covered = sum(e - s + 1 for s, e in blocks)
qlen = int(paf["qlen"].iloc[0])
cover = covered / qlen
best = paf.loc[paf["matches"].idxmax()]                              # first line with the most matches
identity = round(100 * best.matches / best.block, 2)
cat_of = dict(pd.read_csv(IN / "contig_category.tsv", sep="\t").values)


def primary_target(recs):
    """Mate 1's contig, else mate 2's; unmapped, secondary and supplementary records are skipped."""
    first = second = None
    for flag, ref in recs:
        if flag & 0x904 or ref == "*":
            continue
        if flag & 0x80:
            second = second or ref
        else:
            first = first or ref
    return first or second


sam = pd.read_csv(IN / "readback.sam", sep="\t", header=None, usecols=[0, 1, 2], names=["read", "flag", "rname"])
counts, target_of, n_frag = Counter(), {}, 0
for name, g in sam.groupby("read", sort=False):                      # records of a fragment are adjacent
    n_frag += 1
    t = primary_target(list(zip(g["flag"], g["rname"])))
    target_of[name] = t
    if t is not None:
        counts[t] += 1
n_used = int(opt["reads_used"])
assert n_frag == n_used, "fragments in the SAM stream must equal the reads Bowtie 2 reports"
per_cat = Counter()
for contig, n in counts.items():
    per_cat[cat_of.get(contig, "unclassified")] += n
per_cat["not_assembled"] = n_used - sum(per_cat.values())


# ---------------------------------------------------------------- drawing helper (local)
def table(ax, x, y, cols, rows, row_h=4.2, head_h=4.8):
    """Thin-rule table. cols = [(header, width, align)], y = top rule. Returns (column x ranges, row centres, bottom)."""
    w = sum(c[1] for c in cols)
    xs, cx = [], x
    for _, cw, _ in cols:
        xs.append((cx, cx + cw))
        cx += cw
    ss.line(ax, (x, y), (x + w, y), lw=0.8)
    ss.line(ax, (x, y - head_h), (x + w, y - head_h))
    ys = [y - head_h - (k + 0.5) * row_h for k in range(len(rows))]
    for yy, row in zip([y - head_h / 2, *ys], [[c[0] for c in cols], *rows]):
        for (x0, x1), (_, _, a), s in zip(xs, cols, row):
            if s != "":
                ss.text(ax, x0 + 1 if a == "left" else x1 - 1 if a == "right" else (x0 + x1) / 2, yy, s, "small", ha=a)
    yb = y - head_h - len(rows) * row_h
    ss.line(ax, (x, yb), (x + w, yb), lw=0.8)
    return xs, ys, yb


# ---------------------------------------------------------------- slide
fig, ax = ss.slide("How much of a contig is covered, and how reads are counted on contigs",
                   "Stage 3 (run): the host layer merges the aligned intervals of a contig; the read-back step "
                   "counts each read pair once.")

# a ------------------------------------------------------------------------------------------------
AX = 8.0
ss.panel(ax, AX, 119.5, "a")
ss.text(ax, AX + 5, 119.5, "Host layer: cover and identity of one contig from PAF lines")
ss.text(ax, AX, 113.6, f"minimap2 -x {opt['host_preset']} --secondary=no -c <host.fa> <contigs.fa>", "small", mono=True)
ss.text(ax, AX, 108.8, "PAF columns used: 1 query, 2 query length, 3 start (0-based), 4 end, 6 target,", "small")
ss.text(ax, AX, 105.2, f"10 matches, 11 block length. Example: {paf['query'].iloc[0]}, {qlen:,} bp, four lines.", "small")
rows = [[str(i + 1), f"{r.qstart:,}", f"{r.qend:,}", r.target, str(r.matches), str(r.block),
         f"{r.lo:,}–{r.hi:,}", f"{100 * r.matches / r.block:.2f} %"] for i, r in enumerate(paf.itertuples())]
_, _, yb = table(ax, AX, 101.0, [("line", 8, "left"), ("start", 12, "right"), ("end", 12, "right"),
                                 ("target", 14, "center"), ("matches", 15, "right"), ("block", 12, "right"),
                                 ("interval (1-based)", 26, "right"), ("matches / block", 21, "right")], rows)

pa = ss.inset(fig, AX + 14, 48.5, 102, 26.5)
labels = [f"line {i + 1}" for i in range(len(paf))] + ["merged"]
for i, r in enumerate(paf.itertuples()):
    pa.add_patch(Rectangle((r.lo - 1, i - 0.3), r.hi - r.lo + 1, 0.6, facecolor=ss.COLOR["host"], edgecolor="none"))
for s, e in blocks:
    pa.add_patch(Rectangle((s - 1, len(paf) - 0.3), e - s + 1, 0.6, facecolor=ss.COLOR["ours"], edgecolor="none"))
    pa.text((s - 1 + e) / 2, len(paf) + 0.75, f"{e - s + 1:,} bp", ha="center", va="center", fontsize=ss.SIZE["small"])
pa.set_xlim(0, qlen)
pa.set_ylim(len(paf) + 1.35, -0.6)
pa.set_yticks(range(len(labels)), labels)
pa.set_xticks(range(0, qlen + 1, 400), [f"{v:,}" for v in range(0, qlen + 1, 400)])
pa.tick_params(axis="y", length=0)
pa.spines["left"].set_visible(False)
pa.set_xlabel(f"position on {paf['query'].iloc[0]} (bp)")

lines_a = [
    f"cover = merged length / contig length = ({' + '.join(f'{e - s + 1:,}' for s, e in blocks)}) / {qlen:,} = "
    f"{cover:.2f}    (all lines, whatever the target)",
    f"best hit = the line with the most matches: line {best.name + 1}, {best.target}",
    f"identity = 100 × matches / block of that line = 100 × {best.matches} / {best.block} = {identity:.2f} %",
    f"cover {cover:.2f} ≥ {MIN_COVER:g} (host min_cover): the contig is "
    f"{'host:cactus' if cover >= MIN_COVER else 'passed to the next layer'}",
]
for k, s in enumerate(lines_a):
    ss.text(ax, AX, 33.5 - 4.4 * k, s, "small")

# b ------------------------------------------------------------------------------------------------
BX = 138.0
ss.panel(ax, BX, 119.5, "b")
ss.text(ax, BX + 5, 119.5, "Read-back: each read pair is one fragment, counted once")
ss.text(ax, BX, 113.6, f"bowtie2 {opt['readback_preset']} --no-hd -x contigs -1 R1 -2 R2", "small", mono=True)
ss.text(ax, BX, 108.8, "The SAM records of a pair follow each other; they are grouped by read name.", "small")
rows, seen = [], set()
for r in sam.itertuples():
    skipped = bool(r.flag & 0x904) or r.rname == "*"
    t = target_of[r.read]
    rows.append([r.read, str(r.flag), "2" if r.flag & 0x80 else "1", r.rname, "no" if skipped else "yes",
                 "" if r.read in seen else (t if t else "not counted")])
    seen.add(r.read)
_, _, yb2 = table(ax, BX, 105.0, [("read", 10, "left"), ("flag", 10, "right"), ("mate", 12, "center"),
                                  ("RNAME", 27, "left"), ("aligned", 14, "center"),
                                  ("fragment goes to", 31, "left")], rows, row_h=4.1)
for k, s in enumerate(["Not aligned: the flag has 0x4 (p3 mate 1 only carries its mate's RNAME) or RNAME is *.",
                       "Secondary (0x100) and supplementary (0x800) records are skipped as well.",
                       "The fragment goes to the contig of mate 1; if mate 1 is not aligned, to that of mate 2."]):
    ss.text(ax, BX, yb2 - 4.2 - 3.7 * k, s, "small")

order = [c for c in dict.fromkeys(cat_of.values())] + ["not_assembled"]
bars = pd.DataFrame({"category": order, "fragments": [per_cat[c] for c in order]})
palette = {c: ss.COLOR.get(c.split(":")[0], ss.COLOR["unknown"]) for c in order}
pb = ss.inset(fig, BX + 23, 17.5, 30, 20)
sns.barplot(data=bars, y="category", x="fragments", hue="category", palette=palette, saturation=1, legend=False,
            ax=pb, width=0.6)
pb.set_xlim(0, max(bars["fragments"]) + 0.5)
pb.set_xticks(range(0, max(bars["fragments"]) + 1))
pb.set_ylabel("")
pb.set_xlabel("fragments of this sample")
pb.tick_params(axis="y", length=0)

TX = BX + 59
for k, s in enumerate([
        *[f"{c}: {n}" for c, n in sorted(counts.items())],
        "summed by the category of each",
        "contig (contig_category.tsv)",
        f"not_assembled = {n_used} − {sum(counts.values())} = {per_cat['not_assembled']}",
        f"check: {n_frag} fragments seen =",
        f"{n_used} reads reported by Bowtie 2"]):
    ss.text(ax, TX, 39.5 - 3.9 * k, s, "small")

ss.save(fig, __file__)
