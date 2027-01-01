"""Slide 27: the Zymo mock-community decomposition (benchmarks/metagenomics_eval/zymo_decomposition.py)."""
import re
import sys
from pathlib import Path

import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
labels = pd.read_csv(HERE / "input" / "labels.tsv", sep="\t", dtype=str, keep_default_na=False)
counts = pd.read_csv(HERE / "input" / "counts.tsv", sep="\t")
sample = pd.read_csv(HERE / "input" / "sample.tsv", sep="\t", dtype=str).set_index("key")["value"]
expected = pd.read_csv(HERE / "input" / "expected.tsv", sep="\t", dtype=str, keep_default_na=False)
STAGES = ["baseline", "expanded_db", "assembly"]

# ---- the label rules of zymo_decomposition._match_kit_species (no --nodes, no lineage), on the toy kit -----
KIT = list(counts.kit_species)
SYNONYMS = {"lactobacillus fermentum": "Limosilactobacillus fermentum",
            "bacillus subtilis subsp. subtilis": "Bacillus subtilis"}
TAXID_TO_SPECIES = {"562": "Escherichia coli", "1639": "Listeria monocytogenes",
                    "1613": "Limosilactobacillus fermentum", "1423": "Bacillus subtilis"}
STRAIN_TO_SPECIES_ID = {"559292": "4932", "511145": "562"}
REFERENCE_SUFFIX_RE = re.compile(
    r"^(?:strain|str\.|substr\.|isolate|subsp\.|var\.|serovar|chromosome|chromosomal|"
    r"complete genome|genome assembly|scaffold|contig|[a-z0-9_.-]*\d[a-z0-9_.-]*)(?:\s|,|$)", re.IGNORECASE)
STRAIN_DESIGNATION_RE = re.compile(r"^(?![A-Z][a-z]+(?:\s|,|$))[A-Z][A-Za-z0-9_.:/-]*(?:\s|,|$)")
LIKE_LABEL_RE = re.compile(r"(?i)-like\b")
NON_TARGET_ORIGIN_RE = re.compile(
    r"(?i)(?:^|[^a-z])(?:plasmid|satellite|viroid|transposon|retrotransposon)s?\b"
    r"|\b\w*(?:virus|viruses|phage|phages|viridae|virales|viricota|viria|virinae)\b")


def match(label: str, taxid: str):
    """(kit species or None, the number of the rule on the slide that decided)."""
    kit = {k.lower(): k for k in KIT}
    if NON_TARGET_ORIGIN_RE.search(label):
        return None, "1"
    species_id = STRAIN_TO_SPECIES_ID.get(taxid, taxid)
    if species_id in TAXID_TO_SPECIES:
        return kit.get(TAXID_TO_SPECIES[species_id].lower()), "2"
    if taxid:
        return None, "2"
    if LIKE_LABEL_RE.search(label):
        return None, "3"
    low = label.lower()
    low = SYNONYMS.get(low, low).lower()
    if low in kit:
        return kit[low], "4"
    words = label.split()
    for end in range(len(words) - 1, 1, -1):
        prefix = " ".join(words[:end]).lower()
        name = SYNONYMS.get(prefix, prefix).lower()
        suffix = " ".join(words[end:])
        if name in kit and (REFERENCE_SUFFIX_RE.match(suffix) or STRAIN_DESIGNATION_RE.match(suffix)):
            return kit[name], "4"
    return None, "4"


def table(ax, x, y, cols, rows, row_h=4.6, italic=()):
    """Thin-rule table. cols: [(header, width, align)]; returns the y of the bottom rule."""
    w = sum(c[1] for c in cols)
    ss.line(ax, (x, y), (x + w, y))
    ss.line(ax, (x, y - 5.2), (x + w, y - 5.2))
    for r, cells in enumerate([[c[0] for c in cols], *rows]):
        yy = y - 2.6 if r == 0 else y - 5.2 - row_h * (r - 0.5) - 0.4
        cx = x
        for j, (cell, (_, cw, align)) in enumerate(zip(cells, cols)):
            ss.text(ax, cx + (cw - 1.0 if align == "right" else 0), yy, cell, "small", ha=align,
                    italic=(j in italic and r > 0 and not cell.startswith(("(", "none"))))
            cx += cw
    bottom = y - 5.2 - row_h * len(rows) - 0.8
    ss.line(ax, (x, bottom), (x + w, bottom))
    return bottom


def short(name: str) -> str:
    g, s = name.split()[:2]
    return f"{g[0]}. {s}"


# ---- the decomposition of decompose_zymo on the toy ----------------------------------------------------
total = float(sample["input_fragments"])
min_count = float(sample["min_count"])
mix = sample["mixture"]
exp_rows = expected[(expected["sample"] == sample["sample"])]
if exp_rows.empty:                                   # no row names the sample: blank-sample rows of its mixture
    exp_rows = expected[(expected["sample"] == "") & (expected.mixture.str.casefold() == mix.casefold())]
exp = exp_rows.set_index("species").expected_read_prop.astype(float)
counts["expected"] = counts.kit_species.map(exp)
names = {"baseline": "baseline_detected", "expanded_db": "db_expansion_only", "assembly": "assembly_recovered"}
counts["stage"] = [next((names[s] for s in STAGES if r[s] >= min_count), "still_missed") for _, r in counts.iterrows()]
l1 = {s: float((counts[s] / total - counts.expected).abs().sum()) for s in STAGES}
unassigned = {s: total - counts[s].sum() - float(sample[f"non_kit_{s}"]) for s in STAGES}

fig, ax = ss.slide("Zymo mock community: which step recovers each kit species",
                   "Benchmark script zymo_decomposition.py. All steps start from the same cleaned reads; "
                   "shares use the sample's input fragments. Toy numbers.")

# ---- a: label matching ------------------------------------------------------------------------------------
ss.panel(ax, 8, 118, "a")
ss.text(ax, 14, 118, "Is a reference title a kit species?")
rules = ["1  A virus, phage or plasmid word in the title: no.",
         "2  A taxID decides: strain taxID → species taxID → kit list",
         "    (with --nodes, the path in nodes.dmp). Outside the kit: no.",
         "3  Without a taxID: a title holding \"-like\": no.",
         "4  Kit name or synonym, alone or followed by a strain",
         "    designation (str., subsp., a token with a digit, EGD-e)."]
for i, s in enumerate(rules):
    ss.text(ax, 8, 111 - 4.6 * i, s, "small")
rows = []
for _, r in labels.iterrows():
    hit, why = match("" if r.label.startswith("(") else r.label, r.taxid)
    rows.append([r.label + (f", taxID {r.taxid}" if r.taxid else ""), short(hit) if hit else "none", why])
b = table(ax, 8, 79, [("reference title", 57, "left"), ("kit species", 24, "left"), ("rule", 7, "right")], rows,
          row_h=5.6, italic=(1,))
ss.text(ax, 8, b - 5, "Counts of all titles that match one kit species are summed.", "small")

# ---- b: the decomposition ---------------------------------------------------------------------------------
X = 104
ss.panel(ax, X, 118, "b")
ss.text(ax, X + 6, 118, f"Sample {sample['sample']}, {total:,.0f} input fragments, mixture \"{mix}\"")
cols = [("kit species", 36, "left"), ("baseline", 16, "right"), ("larger DB", 17, "right"), ("assembly", 17, "right"),
        ("expected share", 23, "right"), ("   recovery_stage", 31, "left")]
rows = [[short(r.kit_species), f"{r.baseline:,}", f"{r.expanded_db:,}", f"{r.assembly:,}", f"{r.expected:.2f}",
         "   " + r.stage] for _, r in counts.iterrows()]
b = table(ax, X, 113, cols, rows, italic=(0,))
W = sum(c[1] for c in cols)
extra = [["other species at the rank", *[f"{float(sample[f'non_kit_{s}']):,.0f}" for s in STAGES], "", ""],
         ["unassigned at the rank", *[f"{unassigned[s]:,.0f}" for s in STAGES], "", ""],
         ["read_prop_l1", *[f"{l1[s]:.3f}" for s in STAGES], "", ""]]
for i, cells in enumerate(extra):
    yy = b - 3.2 - 4.6 * i
    cx = X
    for cell, (_, cw, align) in zip(cells, cols):
        ss.text(ax, cx + (cw - 1.0 if align == "right" else 0), yy, cell, "small", ha=align)
        cx += cw
b2 = b - 4.6 * len(extra) - 1.2
ss.line(ax, (X, b2), (X + W, b2))
notes = [f"recovery_stage: the first step with a count of at least --min-count ({min_count:g}); none: still_missed.",
         "unassigned = input − kit species − other species; it holds unclassified reads and the "
         f"{sample['sequence_only_assembly']} reads on contigs with no name.",
         r"read_prop_l1 = $\Sigma$ |count / input − expected share|, e.g. assembly: "
         + " + ".join(f"{abs(r.assembly / total - r.expected):.2f}" for _, r in counts.iterrows())
         + f" = {l1['assembly']:.2f}"]
for i, s in enumerate(notes):
    ss.text(ax, X, b2 - 4 - 4.2 * i, s, "small")

# ---- c: plot ----------------------------------------------------------------------------------------------
ss.panel(ax, X, 54, "c")
ss.text(ax, X + 6, 54, "Share of the input, expected and found")
long = pd.concat([pd.DataFrame({"species": counts.kit_species.map(short), "what": lab, "share": val})
                  for lab, val in [("expected", counts.expected), ("baseline", counts.baseline / total),
                                   ("assembly", counts.assembly / total)]])
pc = ss.inset(fig, X + 10, 15, 74, 32)
sns.barplot(data=long, x="species", y="share", hue="what", saturation=1, ax=pc, legend=False,
            palette={"expected": ss.COLOR["truth"], "baseline": ss.COLOR["classifier"], "assembly": ss.COLOR["ours"]})
pc.set_xlabel("")
pc.set_ylabel("Share of input")
for t in pc.get_xticklabels():
    t.set_fontstyle("italic")
for i, (key, lab) in enumerate([("truth", "expected"), ("classifier", "baseline classifier"),
                                ("ours", "assembly + panel")]):
    ss.swatch(ax, X + 10 + [0, 20, 48][i], 4.5, key, lab)

# ---- d: expected shares -----------------------------------------------------------------------------------
X2 = 196
ss.panel(ax, X2, 54, "d")
ss.text(ax, X2 + 6, 54, "Expected shares by mixture")
wide = expected.pivot(index="species", columns="mixture", values="expected_read_prop").loc[KIT]
b = table(ax, X2, 49, [("species", 26, "left"), ("even", 12, "right"), ("log", 12, "right")],
          [[short(sp), r["even"], r["log"]] for sp, r in wide.iterrows()], row_h=4.2, italic=(0,))
for i, s in enumerate(["--expected-tsv: a row naming the", "sample wins; otherwise --mixtures", "S1=even picks the rows of that", "mixture. No match: NA."]):
    ss.text(ax, X2, b - 4 - 4.0 * i, s, "small")
ss.save(fig, __file__)
