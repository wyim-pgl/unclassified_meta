"""Summarize species calls and abundance error in a deterministic four-sample mock."""
from pathlib import Path
import sys
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss

here = Path(__file__).resolve().parent
data = pd.read_csv(here / "input/benchmark_summary.tsv", sep="\t").set_index("method")
data = data.loc[["kraken2_baseline", "unclassified_meta_kraken2", "mock_kmer_lca",
                 "mock_kmer_even_split", "mock_kmer_em_only", "unclassified_meta_mock_kmer_em"]]
assert data.n_samples.eq(4).all() and data.tp.eq(6).all() and data.fn.eq(5).all()
assert set(data.sequence_only_truth_taxa.dropna()) == {5}
labels = ["Kraken2", "Kraken2 + panel", "Mock LCA", "Mock equal split", "Mock EM", "Mock EM + panel"]
fig, ax = ss.slide("Recovery and abundance in four synthetic libraries",
                   "Each sample contains 11 known source taxa. Sequence matches outside named species calls are counted separately.")
ss.text(ax, 8, 110, "A    Mean number of source taxa per sample", "head", bold=True)
ss.text(ax, 8, 97, "Named species", "body")
ss.text(ax, 8, 82, "Additional sequence matches", "body")
for i in range(11):
    ss.box(ax, 55+i*15, 92, 13, 10, str(i+1), fill=ss.LIGHT if i < 6 else "white", lw=.4)
    if i >= 6:
        ss.box(ax, 55+i*15, 77, 13, 10, str(i+1), fill=ss.NPG["cyan"], lw=.4)
ss.text(ax, 222, 97, "6 of 11", "head", bold=True)
ss.text(ax, 222, 82, "5 of 11", "head", bold=True)
ss.text(ax, 8, 67, "B    Mean absolute error summed over species (L1)", "head", bold=True)
ss.text(ax, 8, 60, "Shares use all input fragments. Lower values indicate closer agreement with the known proportions.", "body")
ax2 = ss.inset(fig, 55, 12, 181, 43)
sns.barplot(ax=ax2, y=labels, x=data.prop_l1.to_numpy(), hue=labels, legend=False,
            palette=[ss.GREY, ss.NPG["navy"], ss.GREY, ss.GREY, ss.GREY, ss.NPG["navy"]],
            orient="h", errorbar=None, saturation=1, width=.65)
ax2.set(xlim=(0,.54), xlabel="", ylabel="")
ax2.tick_params(labelsize=8)
ss.save(fig, __file__, "benchmark")
