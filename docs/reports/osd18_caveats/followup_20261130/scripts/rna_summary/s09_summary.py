#!/usr/bin/env python3
"""Final summaries: (a) bacterial DA calls across da-robustness runs; (b) read composition per
sample from the centrifuger kreports and per-read RNA genus LCA assignments;
(c) alpha diversity with Pseudomonas removed."""
import os
import numpy as np
import pandas as pd
from s09_composition import write_composition

W = "/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18"
P = f"{W}/phyto_bact"
OUT = os.environ.get("OSD18_SUMMARY_OUT", f"{P}/09_final")
os.makedirs(OUT, exist_ok=True)
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)


def rd(p):
    return pd.read_csv(p, sep="\t", comment="#")


# (a) DA
allrows = []
for run in sorted(os.listdir(f"{P}/06_da")):
    d = f"{P}/06_da/{run}"
    s = rd(f"{d}/robustness_summary.tsv")
    c = rd(f"{d}/cross_method_concordance.tsv")
    s = s[s.term == "conditionmacho"]
    c = c[c.term == "conditionmacho"]
    m = s.merge(c.drop(columns=["label", "n_methods_significant"]), on=["feature_id", "term"], how="left")
    m["run"] = run
    allrows.append(m)
A = pd.concat(allrows, ignore_index=True)
A.to_csv(f"{OUT}/da_condition_all_runs.tsv", sep="\t", index=False)
print(A.groupby(["run", "conclusion"]).size().unstack(fill_value=0))
A["unmet_short"] = (A.unmet_conditions.fillna("")
                    .str.replace(r"\w+ (boot|real)_(direction|significance)_stability not assessed;? ?", "", regex=True)
                    .str.strip("; "))
key = ["DNA_lca_all", "DNA_em_all", "DNA_lca_no_S23"]
core = A[A.run.isin(key) & (A.n_methods_significant == 3) & (A.direction_agreement == True)]
stable = core.groupby("label").filter(lambda g: g.run.nunique() == 3 and g.sign_ancombc2.nunique() == 1)
lca = stable[stable.run == "DNA_lca_all"].copy()
lca["mean_effect_rank"] = lca[["effect_ancombc2", "effect_linda"]].mean(1)
prev = rd(f"{P}/04_community/DNA_lca_bacteria_counts.tsv").set_index("feature_id")
meta = rd(f"{W}/meta_DNA.tsv").set_index("sample")
rel = prev / prev.sum()
lca["mean_rel_H_pct"] = [rel.loc[f, meta.index[meta.condition == "healthy"]].mean() * 100 for f in lca.feature_id]
lca["mean_rel_M_pct"] = [rel.loc[f, meta.index[meta.condition == "macho"]].mean() * 100 for f in lca.feature_id]
cols = ["label", "sign_ancombc2", "effect_ancombc2", "q_ancombc2", "effect_aldex2", "q_aldex2", "effect_linda", "q_linda",
        "replicate_consistency", "assignment_confidence", "abundance_stability", "conclusion", "unmet_short", "mean_rel_H_pct", "mean_rel_M_pct"]
lca = lca.sort_values("mean_rel_H_pct", key=lambda x: -(lca.mean_rel_H_pct + lca.mean_rel_M_pct))
lca[cols].to_csv(f"{OUT}/DNA_bacteria_3methods_stable_across_lca_em_noS23.tsv", sep="\t", index=False)
print("DNA genera: 3/3 methods q<0.05 same direction in lca, em and no_S23:", len(lca),
      " up:", int((lca.sign_ancombc2 > 0).sum()), " down:", int((lca.sign_ancombc2 < 0).sum()),
      " of which replicate_consistency true:", int((lca.replicate_consistency == True).sum()))
print(lca[cols].head(25).round(4).to_string(index=False))
ph = A[A.label.str.contains("Phytoplasma|Acholeplasma", na=False)]
print(ph[["run", "label", "conclusion", "n_methods_significant", "q_ancombc2", "q_aldex2", "q_linda", "sign_ancombc2", "sign_aldex2", "sign_linda", "unmet_short"]].to_string(index=False))
rna3 = A[A.run.str.startswith("RNA") & (A.n_methods_significant >= 1)]
print("RNA rows significant in >=1 method:", len(rna3))

# (b) kreport detail and per-read RNA genus composition
K, RNA_GENUS = write_composition(W, OUT)
print("DNA kreport composition, condition medians")
print(K.loc[K.type == "DNA"].groupby("condition")[["input_fragments", "unclassified_pct", "Viridiplantae_pct",
      "Metazoa_pct", "Bacteria_pct", "Viruses_pct", "pseudomonas_pct_of_bacteria"]].median().round(2).to_string())
print("RNA kreport input and unclassified fraction, condition medians")
print(K.loc[K.type == "RNA"].groupby("condition")[["input_fragments", "unclassified_pct"]].median().round(2).to_string())
print("RNA per-read genus composition, median percent of input fragments")
print(RNA_GENUS.groupby("condition")[["viral_pct_input", "bacterial_pct_input"]].median().round(2).to_string())

# (c) alpha without Pseudomonas, rarefied
rng = np.random.default_rng(1)
ct = rd(f"{P}/04_community/DNA_lca_bacteria_counts.tsv").set_index("feature_id")
ct = ct.drop(index="cfr_core_nt_20251008|286|G")
depth = int(ct.sum().min())
res = []
for s in ct.columns:
    c = ct[s].values
    pool = np.repeat(np.arange(len(c)), c)
    pick = np.bincount(rng.choice(pool, depth, replace=False), minlength=len(c))
    p = c[c > 0] / c.sum()
    res.append(dict(sample=s, condition=meta.loc[s, "condition"], observed_rarefied=int((pick > 0).sum()),
                    shannon=float(-(p * np.log(p)).sum()), nonpseudo_bacterial_reads=int(c.sum())))
R = pd.DataFrame(res)
R.to_csv(f"{OUT}/DNA_alpha_without_pseudomonas.tsv", sep="\t", index=False)
print("rarefy depth", depth)
print(R.groupby("condition")[["observed_rarefied", "shannon", "nonpseudo_bacterial_reads"]].median().to_string())
