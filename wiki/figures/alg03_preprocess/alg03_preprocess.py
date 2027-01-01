"""Slide 3: Stage 1 (preprocess): fastp, rRNA removal (RNA mode), host and host-organelle removal, and the counts."""
import sys
from pathlib import Path

import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
summ = pd.read_csv(HERE / "input" / "summary.tsv", sep="\t")
pairs = pd.read_csv(HERE / "input" / "pairs.tsv", sep="\t")
domains = pd.read_csv(HERE / "input" / "domains.tsv", sep="\t")

# the column preprocess.py adds: clean_pct = round(100 * clean_reads / raw_reads, 4)
summ["clean_pct"] = (100.0 * summ.clean_reads / summ.raw_reads).round(4)
rna, dna = summ[summ["mode"] == "rna"].iloc[0], summ[summ["mode"] == "dna"].iloc[0]
# samtools view -f 12: the read is unmapped (4) and its mate is unmapped (8)
pairs["kept"] = (pairs.mate1 == "unmapped") & (pairs.mate2 == "unmapped")

fig, ax = ss.slide("Stage 1: remove low-quality, rRNA and host reads (preprocess)",
                   "The reads that are left are the input of Stage 2. Each filter records how many read pairs pass, "
                   "so a later step can account for every read.")


def n(v) -> str:
    return f"{int(v):,}"


def flow_label(x0, x1, y, field, value):
    """Field name above an arrow and its example value below."""
    ss.text(ax, (x0 + x1) / 2, y + 2.3, field, "small", ha="center")
    ss.text(ax, (x0 + x1) / 2, y - 2.5, value, "small", ha="center")


# ------------------------------------------------------------------ a: the filters, with one example sample per mode
ss.panel(ax, 3.2, 120.5, "a")
ss.text(ax, 8, 120.5, "The filters of one run (--mode is rna or dna), with two example samples of "
        f"{n(rna.raw_reads)} raw read pairs", "body")
YR, YD, YM, BH = 106.0, 84.0, 95.0, 10.0           # row centres: RNA, DNA, the shared start; box height
ss.data(ax, 8, YM - 5, 24, 10, "raw FASTQ", "R1, R2 per sample")
ss.arrow(ax, (32, YM), (50, YM))
flow_label(32, 50, YM, "raw_reads", n(rna.raw_reads))
ss.box(ax, 50, YM - BH / 2, 24, BH, "fastp", "adapters, quality")
ss.text(ax, 62, YM - BH / 2 - 2.8, "also poly-G tails,", "small", ha="center")
ss.text(ax, 62, YM - BH / 2 - 6.2, "low-complexity reads", "small", ha="center")
ss.line(ax, (74, YM), (92, YM))
flow_label(74, 92, YM, "after_fastp", n(rna.after_fastp))
ss.line(ax, (92, YD), (92, YR))
ss.arrow(ax, (92, YR), (100, YR), head=4)
ss.arrow(ax, (92, YD), (100, YD), head=4)
ss.text(ax, 100, YR + BH / 2 + 2.4, "--mode rna", "small", mono=True)
ss.text(ax, 100, YD + BH / 2 + 2.4, "--mode dna", "small", mono=True)
# RNA row
ss.box(ax, 100, YR - BH / 2, 26, BH, "BBDuk", "k=31, rRNA FASTA")
ss.arrow(ax, (126, YR), (131, YR), head=4)
ss.box(ax, 131, YR - BH / 2, 28, BH, "SortMeRNA", "keeps non-rRNA reads")
ss.arrow(ax, (159, YR), (177, YR))
flow_label(159, 177, YR, "after_rrna", n(rna.after_rrna))
ss.box(ax, 177, YR - BH / 2, 29, BH, "STAR", "keeps unmapped reads")
# DNA row
ss.box(ax, 100, YD - BH / 2, 30, BH, "Bowtie 2 --local", "host index")
ss.arrow(ax, (130, YD), (135, YD), head=4)
ss.box(ax, 135, YD - BH / 2, 46, BH, "samtools view -f 12 -F 256", "pairs with both mates unmapped")
# the clean reads
XJ, SX, SW, YC = 209.0, 214.0, 32.0, 74.5           # join of the two rows; the last column; bottom of the file sheet
ss.line(ax, (206, YR), (XJ, YR))
ss.line(ax, (181, YD), (XJ, YD))
ss.line(ax, (XJ, YD), (XJ, YR))
ss.arrow(ax, (XJ, YM), (SX, YM), head=4)
ss.box(ax, SX, YM - BH / 2, SW, BH, "Bowtie 2", "host organelles", dashed=True)
ss.text(ax, XJ + 1.5, YR, f"after_host {n(rna.after_host)}", "small")
ss.text(ax, 183, YD - 2.5, f"after_host {n(dna.after_host)}", "small")
ss.arrow(ax, (SX + SW / 2, YM - BH / 2), (SX + SW / 2, YC + 9))
ss.data(ax, SX, YC, SW, 9, "clean_reads/", "*.fastq.gz")
ss.text(ax, 8, 76.3, "rRNA filters run only with --rrna (switches: --skip-bbduk, --skip-sortmerna, --skip-fastp). In DNA mode "
        "there is no rRNA step and after_rrna = after_fastp.", "small")
ss.text(ax, 8, 73.0, "The host reference is an index or a FASTA; from a FASTA the index is built once under work/. "
        "With --domain environment and no --host-index the host step is skipped.", "small")

ss.text(ax, 8, 69.7, "Dashed: optional, with --organelle-index or --organelle-species (here only the DNA run). "
        "Without it clean_reads = after_host.", "small")

# ------------------------------------------------------------------ b: which pairs pass the host filter in DNA mode
ss.panel(ax, 3.2, 64.5, "b")
ss.text(ax, 8, 64.5, "DNA mode: which pairs stay", "body")
BX = [8, 22, 42, 62]
ty, rh = 59.6, 3.9
ss.line(ax, (8, ty + 2.2), (72, ty + 2.2))
for x, s in zip(BX, ["pair", "mate 1", "mate 2", "kept"]):
    ss.text(ax, x, ty, s, "small")
ss.line(ax, (8, ty - 2.2), (72, ty - 2.2))
for i, r in enumerate(pairs.itertuples()):
    y = ty - 2.2 - rh * i - rh / 2
    for x, s in zip(BX, [r.pair, r.mate1, r.mate2, "yes" if r.kept else "no"]):
        ss.text(ax, x, y, s, "small")
yb = ty - 2.2 - rh * len(pairs)
ss.line(ax, (8, yb), (72, yb))
for j, s in enumerate([f"kept: {int(pairs.kept.sum())} of {len(pairs)} pairs",
                       "-f 12: read unmapped and mate unmapped",
                       "-F 256: no secondary alignment lines",
                       "single-end reads: -f 4 instead of -f 12"]):
    ss.text(ax, 8, yb - 3.6 - 3.5 * j, s, "small")

# ------------------------------------------------------------------ c: what the stage writes
CX = 84.0
ss.panel(ax, CX - 4.8, 64.5, "c")
ss.text(ax, CX, 64.5, "What it writes: 01_preprocess/, sealed with MANIFEST.json", "body")
ss.text(ax, CX, 59.6, "clean_reads/<sample>_clean_R1.fastq.gz, _R2", "small", mono=True)
ss.text(ax, CX, 55.6, "samplesheet.clean.tsv", "small", mono=True)
ss.text(ax, CX + 33, 55.6, "sample, r1, r2 (the clean files), classifier none", "small")
ss.text(ax, CX, 51.6, "preprocess_summary.tsv", "small", mono=True)
ss.text(ax, CX + 34.5, 51.6, "one row per sample; the two examples:", "small")
fields = ["sample", "mode", "paired", "raw_reads", "low_complexity_reads", "after_fastp", "after_rrna", "after_host",
          "clean_reads", "clean_pct"]
rc = 3.3                                            # row height of this table
TX = [CX, CX + 46, CX + 68]
ty = 46.6
ss.line(ax, (CX, ty + 2.2), (CX + 70, ty + 2.2))
ss.text(ax, TX[0], ty, "column", "small")
ss.text(ax, TX[1], ty, "RNA run", "small", ha="right")
ss.text(ax, TX[2], ty, "DNA run", "small", ha="right")
ss.line(ax, (CX, ty - 2.2), (CX + 70, ty - 2.2))
for i, f in enumerate(fields):
    y = ty - 2.2 - rc * i - rc / 2
    ss.text(ax, TX[0], y, f, "small", mono=True)
    for x, row in ((TX[1], rna), (TX[2], dna)):
        v = row[f]
        ss.text(ax, x, y, n(v) if f.endswith("reads") or f.startswith("after") else str(v), "small", ha="right")
yb = ty - 2.2 - rc * len(fields)
ss.line(ax, (CX, yb), (CX + 70, yb))
ss.text(ax, CX, yb - 3.0, "clean_pct = 100 × clean_reads / raw_reads. Counts are R1 records", "small")
ss.text(ax, CX, yb - 6.4, "(read pairs); low_complexity_reads is fastp's count of reads.", "small")

# ------------------------------------------------------------------ d: read pairs left after each step, and the default mode
DX = 176.0
ss.panel(ax, DX - 4.8, 64.5, "d")
ss.text(ax, DX, 64.5, "Read pairs left after each step", "body")
steps = [("raw_reads", "raw"), ("after_fastp", "fastp"), ("after_rrna", "rRNA"), ("after_host", "host"),
         ("clean_reads", "organelle")]
long = pd.DataFrame([{"step": lab, "read pairs": int(row[f]), "run": f"{row['mode'].upper()} run"}
                     for row in (rna, dna) for f, lab in steps])
pax = ss.inset(fig, DX + 12, 36.5, 52, 22.5)
sns.lineplot(data=long, x="step", y="read pairs", style="run", color=ss.COLOR["ours"], markers=["o", "s"],
             dashes=[(1, 0), (3, 2)], markersize=4, linewidth=0.9, ax=pax, sort=False)
pax.set_ylim(0, float(long["read pairs"].max()) * 1.08)
pax.set_xlabel("")
pax.set_ylabel("read pairs")
pax.yaxis.set_major_formatter(lambda v, _: f"{int(v):,}")
pax.legend(frameon=False, loc="lower left", handlelength=2.6)

ss.text(ax, DX, 27.2, "Default mode in full-pipeline when mode is not set", "small")
MX = [DX, DX + 26, DX + 46]
ty = 22.6
ss.line(ax, (DX, ty + 2.2), (246, ty + 2.2))
for x, s in zip(MX, ["--domain", "mode", "host index"]):
    ss.text(ax, x, ty, s, "small")
ss.line(ax, (DX, ty - 2.2), (246, ty - 2.2))
rh2 = 3.6
for i, r in enumerate(domains.itertuples()):
    y = ty - 2.2 - rh2 * i - rh2 / 2
    for x, s in zip(MX, [r.domain, r.default_mode, r.host_index]):
        ss.text(ax, x, y, s, "small")
ss.line(ax, (DX, ty - 2.2 - rh2 * len(domains)), (246, ty - 2.2 - rh2 * len(domains)))
ss.save(fig, __file__)
