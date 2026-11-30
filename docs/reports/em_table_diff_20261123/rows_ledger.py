import glob, pandas as pd, numpy as np
O = "/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18"
def rd(p): return pd.read_csv(p, sep="\t", comment="#", index_col=0)
for T in ("RNA", "DNA"):
    for R in ("S", "G"):
        res = []
        for tag in ("taxa_%s_em", "taxa_%s_em_v2"):
            d = f"{O}/{T}/{tag % R}"
            cnt = rd(f"{d}/counts.tsv")
            zero_rows = cnt.index[(cnt == 0).all(axis=1)]
            imp_any = pd.Series(False, index=cnt.index)
            for f in sorted(glob.glob(f"{d}/imputations/counts_*.tsv")):
                imp_any |= (rd(f).reindex(cnt.index).fillna(0) > 0).any(axis=1)
            led = rd(f"{d}/ledger.tsv")
            res.append((cnt, zero_rows, imp_any, led))
        (co, zo, io, lo), (cn, zn, inn, ln) = res
        print(f"== {T} {R}: all-zero EM rows old {len(zo)} (drawn in an imputation {io[zo].sum()}), "
              f"new {len(zn)} (drawn {inn[zn].sum()}); rows not in any imputation and all zero: old "
              f"{(~io[zo]).sum()}, new {(~inn[zn]).sum()}")
        if T == "RNA" and R == "S":
            print("   ledger columns:", list(lo.columns))
        num = [c for c in lo.columns if pd.api.types.is_numeric_dtype(lo[c])]
        diff = (ln[num] - lo[num])
        print("   ledger max|new-old| per column:", {c: round(float(diff[c].abs().max()), 4) for c in num if diff[c].abs().max() > 0})
