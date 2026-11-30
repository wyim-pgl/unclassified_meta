"""Production RNA species EM tables vs the benchmark fits: old table vs baseline (e190ef0), new table vs optimised."""
import glob, pickle, pandas as pd, numpy as np
O = "/data/gpfs/assoc/pgl/develop/unclassified_meta_test"
def rd(p): return pd.read_csv(p, sep="\t", comment="#", index_col=0)
old, new = rd(f"{O}/OSD18/RNA/taxa_S_em/counts.tsv"), rd(f"{O}/OSD18/RNA/taxa_S_em_v2/counts.tsv")
feat = rd(f"{O}/OSD18/RNA/taxa_S_em_v2/features.tsv")
def key(tok):   # benchmark token -> table row
    return f"cfr_nr_20260908|{tok}|S"
worst = {"old": 0, "new": 0}
for f in sorted(glob.glob(f"{O}/em_opt/results/base_RNA_S/*.pkl")):
    name = f.rsplit("/", 1)[1]; s = name[len("RNA_S_"):-4]
    b = pickle.load(open(f, "rb"))["counts"]; o3 = pickle.load(open(f"{O}/em_opt/results/opt3_RNA_S/{name}", "rb"))["counts"]
    for lab, fit, tab in (("old", b, old), ("new", o3, new)):
        x = pd.Series({key(t): v for t, v in fit.items() if not str(t).startswith("#")})
        y = tab[s]
        idx = x.index.union(y[y > 0].index)
        d = (x.reindex(idx).fillna(0) - y.reindex(idx).fillna(0)).abs()
        worst[lab] = max(worst[lab], d.max())
    xb = pd.Series({key(t): v for t, v in b.items() if not str(t).startswith("#")})
    xo = pd.Series({key(t): v for t, v in o3.items() if not str(t).startswith("#")})
    i = xb.index.union(xo.index)
    print(s.split("_")[0], "bench max|opt-base| taxa %.4f" % (xo.reindex(i).fillna(0) - xb.reindex(i).fillna(0)).abs().max(),
          "table max|new-old| %.4f" % (new[s] - old[s].reindex(new.index).fillna(0)).abs().max())
print("max |table - benchmark fit| old vs baseline %.2e, new vs optimised %.2e" % (worst["old"], worst["new"]))
names = ["Tobamovirus cacti", "Citrus yellow vein-associated virus", "Fig umbra-like virus", "Sclerotinia nivalis",
         "Alternaria incomplexa", "Bottle gourd mottle virus", "Watermelon green mottle mosaic virus"]
col = [c for c in feat.columns if "name" in c.lower()][0]
hit = feat[feat[col].isin(names)]
print("EM-only taxa ->", {r[col]: i.split("|")[1] for i, r in hit.iterrows()})
