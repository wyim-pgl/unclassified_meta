"""Old (round-10, 0.5-nat stop) vs new (ace3467, 1e-4-nat dual stop) EM expected-count tables, OSD18."""
import pandas as pd, numpy as np
O = "/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18"
def rd(p): return pd.read_csv(p, sep="\t", comment="#", index_col=0)
for T in ("RNA", "DNA"):
    for R in ("S", "G"):
        old, new = rd(f"{O}/{T}/taxa_{R}_em/counts.tsv"), rd(f"{O}/{T}/taxa_{R}_em_v2/counts.tsv")
        uq = rd(f"{O}/{T}/taxa_{R}_em_v2/unique_counts.tsv")
        assert list(old.columns) == list(new.columns), "sample columns differ"
        idx = old.index.union(new.index)
        o, n = old.reindex(idx).fillna(0), new.reindex(idx).fillna(0)
        u = uq.reindex(idx).fillna(0)
        d = n - o
        ad = d.abs()
        only_old, only_new = old.index.difference(new.index), new.index.difference(old.index)
        print(f"\n== {T} {R}: rows old {len(old)} new {len(new)} | only old {len(only_old)} only new {len(only_new)}")
        for lab, ix, src in (("only old", only_old, o), ("only new", only_new, n)):
            if len(ix):
                m = src.loc[ix]
                print(f"  {lab}: max cell {m.values.max():.3g}, row sums max {m.sum(1).max():.3g}, "
                      f"nonzero cells {(m.values > 0).sum()}, unique reads in those rows {u.loc[ix].values.sum():.0f}")
        # cells present in one table only (row kept in both)
        both = old.index.intersection(new.index)
        zo = ((o.loc[both] == 0) & (n.loc[both] > 0)).values.sum(); zn = ((n.loc[both] == 0) & (o.loc[both] > 0)).values.sum()
        print(f"  cells 0 in old only-positive in new {zo}; positive in old, 0 in new {zn}")
        print(f"  max|diff| {ad.values.max():.3g}; cells >0.01 {(ad.values > 0.01).sum()}, >0.1 {(ad.values > 0.1).sum()}, "
              f">0.5 {(ad.values > 0.5).sum()}, >1 {(ad.values > 1).sum()} of {ad.size}")
        print("  sample total diff (new-old), max |.|: %.3g" % d.sum(0).abs().max())
        # relative size
        big = ad.values > 0.01
        rel = (ad.values[big] / np.maximum(np.maximum(o.values[big], n.values[big]), 1e-12))
        print(f"  of cells >0.01: median relative change {np.median(rel):.3g}, max {rel.max():.3g}; "
              f"share in rows with any unique read {(u.values[big] > 0).mean():.2f}")
        print("  per-sample max|diff|:", " ".join(f"{c.split('_')[0]}:{ad[c].max():.2f}" for c in ad.columns))
        top = ad.stack().sort_values(ascending=False).head(5)
        for (f, s), v in top.items():
            print(f"   {s.split('_')[0]} {f[:60]!r}: old {o.at[f, s]:.3f} new {n.at[f, s]:.3f} unique {u.at[f, s]:.0f}")
