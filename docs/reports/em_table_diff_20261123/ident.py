"""Are the cells that changed between the 0.5-nat (baseline) and 1e-4-nat (optimised) EM fits identified?
For each crossing component holding a target whose expected count changed by > 0.1 read:
  (1) rank of the class x target incidence on the MLE support (rank < support size => flat directions exist,
      and the target is non-identified if it has weight in the null space);
  (2) the optimised EM restarted from K random interior points: spread of each target's count.
usage: ident.py <classes dir> <base results dir> <opt results dir> <K> <sample pkl names...>"""
import pickle, sys
import numpy as np
from unclassified_meta import em

cdir, bdir, odir, K = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rng = np.random.default_rng(7)
print("sample\tcomp_targets\tcomp_classes\tsupport\trank\tnull_dim\ttarget\tbase\topt\tdiff\tnull_weight\t"
      "restart_min\trestart_max\trestart_spread\tll_opt_minus_base_comp")
for name in sys.argv[5:]:
    classes = {tuple(k): float(n) for k, n in pickle.load(open(f"{cdir}/{name}", "rb"))["classes"].items() if n}
    base = pickle.load(open(f"{bdir}/{name}", "rb"))["counts"]
    opt = pickle.load(open(f"{odir}/{name}", "rb"))["counts"]
    for comp in em._class_components(classes):
        if not any(len(k) > 1 for k in comp) or em._Tree(comp).ok:
            continue                                   # closed form: identical in both codes
        c = em._Classes(comp)
        changed = [t for t in c.targets if abs(opt.get(t, 0.0) - base.get(t, 0.0)) > 0.1]
        if not changed:
            continue
        tb = np.array([base.get(t, 0.0) for t in c.targets]) / c.total
        to = np.array([opt.get(t, 0.0) for t in c.targets]) / c.total
        dll = c.loglik(to) - c.loglik(tb)
        # (1) incidence on the support of the optimised fit
        sup = np.where(to * c.total > 1e-3)[0]
        col = {j: i for i, j in enumerate(sup)}
        A = np.zeros((c.K, len(sup)))
        for k, t in zip(c.cls, c.tgt):
            if t in col:
                A[k, col[t]] = 1.0
        A = A[A.any(1)]
        u, s, vt = np.linalg.svd(A, full_matrices=True)
        tol = s.max() * max(A.shape) * np.finfo(float).eps
        rank = int((s > tol).sum())
        null = vt[rank:]                                # rows span the null space
        # (2) random restarts (dominated targets stay at zero, as in production)
        dom = em.dominated(comp)
        live = np.array([t not in dom for t in c.targets])
        runs = []
        for _ in range(K):
            th = np.where(live, rng.dirichlet(np.ones(c.T)), 0.0)
            th = c.estep(th / th.sum()) / c.total       # one EM step puts it on the data's support
            th, it, ok = em._squarem(c, th, em.GAP_TOL, 200000, em.DUAL_TOL)
            assert ok, "restart did not converge"
            runs.append(th * c.total)
        runs = np.array(runs)
        for t in changed:
            i = c.targets.index(t)
            nw = float(np.abs(null[:, col[i]]).max()) if (i in col and len(null)) else 0.0
            print(name.split("_")[2], c.T, c.K, len(sup), rank, len(sup) - rank, t,
                  f"{base.get(t, 0):.4f}", f"{opt.get(t, 0):.4f}", f"{opt.get(t, 0) - base.get(t, 0):+.4f}",
                  f"{nw:.3g}", f"{runs[:, i].min():.4f}", f"{runs[:, i].max():.4f}",
                  f"{runs[:, i].max() - runs[:, i].min():.3g}", f"{dll:+.3g}", sep="\t", flush=True)
