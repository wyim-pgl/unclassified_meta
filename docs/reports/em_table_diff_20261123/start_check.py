"""Big taxon changes (>0.5 read): old value vs EM starting point, unique reads; ledger rounding; pair split in imputations."""
import csv, glob, pickle, numpy as np, pandas as pd
from unclassified_meta import em
O = "/data/gpfs/assoc/pgl/develop/unclassified_meta_test"
rows = [r for r in csv.DictReader(open(f"{O}/OSD18/szdiag/ident_RNA_S.tsv"), delimiter="\t")
        if abs(float(r["diff"])) > 0.5 and not r["target"].startswith("#")]
uq = pd.read_csv(f"{O}/OSD18/RNA/taxa_S_em_v2/unique_counts.tsv", sep="\t", comment="#", index_col=0)
at_start = unique0 = to_zero = 0
for r in rows:
    f = glob.glob(f"{O}/em_opt/classes/RNA_S_{r['sample']}_*.pkl")[0]
    s = f.rsplit("/", 1)[1][len("RNA_S_"):-4]
    cl = {tuple(k): float(n) for k, n in pickle.load(open(f, "rb"))["classes"].items() if n}
    comp = next(c for c in em._class_components(cl) if any(r["target"] in map(str, k) for k in c))
    c = em._Classes(comp); dom = em.dominated(comp)
    zero = np.array([t in dom for t in c.targets]); live = (~zero[c.tgt]).astype(float)
    size = np.bincount(c.cls, weights=live, minlength=c.K)
    start = c.single.copy() + np.bincount(c.tgt, weights=live * (c.n / np.where(size > 0, size, 1))[c.cls], minlength=c.T)
    i = [str(t) for t in c.targets].index(r["target"])
    u = uq.at[f"cfr_nr_20260908|{r['target']}|S", s] if f"cfr_nr_20260908|{r['target']}|S" in uq.index else 0
    at_start += abs(start[i] - float(r["base"])) < 0.01; unique0 += (u == 0); to_zero += float(r["opt"]) < 0.05
    print(r["sample"], r["target"], "start %.4f old %s new %s unique %d" % (start[i], r["base"], r["opt"], u))
print(f"big taxon cells {len(rows)}: old == start (+-0.01) {at_start}; unique 0: {unique0}; new < 0.05: {to_zero}")
for T in ("RNA", "DNA"):
    for R in ("S", "G"):
        for tag in ("em", "em_v2"):
            led = pd.read_csv(f"{O}/OSD18/{T}/taxa_{R}_{tag}/ledger.tsv", sep="\t", comment="#", index_col=0)
            print(T, R, tag, "rounding_residual max|.|", led["rounding_residual"].abs().max())
imp = [pd.read_csv(p, sep="\t", comment="#", index_col=0) for p in sorted(glob.glob(f"{O}/OSD18/RNA/taxa_S_em_v2/imputations/counts_*.tsv"))]
s36 = [c for c in imp[0].columns if c.startswith("36_")][0]
for a in ("2006109", "2006110"):
    k = f"cfr_nr_20260908|{a}|S"
    print("sample 36", a, "imputations:", [int(t.at[k, s36]) if k in t.index else 0 for t in imp])
