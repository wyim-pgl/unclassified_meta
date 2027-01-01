"""Slide 9: the EM that shares ambiguous reads (em.expected_counts) on six toy classes."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
tab = pd.read_csv(HERE / "input" / "classes.tsv", sep="\t")
par = pd.read_csv(HERE / "input" / "parameters.tsv", sep="\t").set_index("name")["value"]
GAP_TOL, DUAL_TOL, MAX_ITER, DECIMALS = float(par["gap_tol"]), float(par["dual_tol"]), int(par["max_iter"]), int(par["decimals"])
TOL = min(GAP_TOL, DUAL_TOL)

classes = {tuple(c.split(";")): int(n) for c, n in zip(tab["candidates"], tab["reads"])}
targets = sorted({t for k in classes for t in k})
col = {t: i for i, t in enumerate(targets)}
keys = list(classes)
n = np.array([classes[k] for k in keys], dtype=float)
M = np.zeros((len(keys), len(targets)))                 # class x target membership (own reads are classes of one)
for j, k in enumerate(keys):
    M[j, [col[t] for t in k]] = 1
N = n.sum()


# ---------------------------------------------------------------- the algorithm (after em.py)
def dominated(classes: dict) -> set:
    members: dict = {}
    for k in classes:
        for t in k:
            members.setdefault(t, []).append(frozenset(k))
    return {b for b, ks in members.items()
            if any(len(members[a]) > len(ks) for a in frozenset.intersection(*ks) - {b})}


def laminar(classes: dict) -> bool:
    multi = [set(k) for k in classes if len(k) > 1]
    return all(not (a & b) or a <= b or b <= a for a in multi for b in multi)


def loglik(theta):
    return float(n @ np.log(M @ theta))


def grad(theta):
    return M.T @ (n / (M @ theta))


def estep(theta):
    """Expected reads per target: x_i = theta_i * sum over the classes with i of n_j / (share of class j)."""
    return theta * grad(theta)


def bound(theta):
    """em._gap: the log-likelihood is at most this far below its maximum."""
    return float(grad(theta).max() - N)


def dual_bound(theta, tol):
    """em._dual_gap: the smaller of the tangent-plane bound and the Lagrangian-dual bound."""
    g = grad(theta)
    best = float(g.max() - N)
    if best <= tol:
        return best
    w = n / (M @ theta)
    for frac in (0.1, 0.3, 0.6):
        lam = N + frac * tol
        eps = np.where(g > lam, (g - lam) / g, 0.0)
        if not eps.any() or eps.max() >= 1:
            continue
        keep = M @ np.log1p(-eps)
        best = min(best, -float(n @ keep) + float((M.T @ (w * np.exp(keep))).max()) - N)
    return best


def start(classes: dict, dom: set):
    x = np.zeros(len(targets))
    for k, v in classes.items():
        live = [t for t in k if t not in dom] if len(k) > 1 else list(k)
        for t in live:
            x[col[t]] += v / len(live)
    return x / N


def plain_em(theta):
    trace = [(0, theta.copy())]
    while bound(theta) > TOL and len(trace) <= MAX_ITER:
        theta = estep(theta) / N
        trace.append((len(trace), theta.copy()))
    return trace


def squarem(theta):
    """em._squarem (scheme S3) without the Newton polish, which acts only every 128th iteration."""
    support = theta > 0
    steps, trace = 0, [(0, theta.copy())]
    while dual_bound(theta, TOL) > TOL and len(trace) <= MAX_ITER:
        t1 = estep(theta) / N
        t2 = estep(t1) / N
        steps += 2
        r, v = t1 - theta, t2 - 2 * t1 + theta
        nv = float(np.sqrt(v @ v))
        alpha = min(-float(np.sqrt(r @ r)) / nv, -1.0) if nv > 0 else -1.0
        new = t2
        while alpha < -1.0:
            prop = theta - 2 * alpha * r + alpha * alpha * v
            prop = np.where(support, np.maximum(prop, np.maximum(theta * 1e-3, 1e-300)), 0.0)
            prop = estep(prop / prop.sum()) / N
            steps += 1
            if loglik(prop) >= loglik(t2) - 1e-9:
                new = prop
                break
            alpha = (alpha - 1.0) / 2.0
        theta = new
        trace.append((steps, theta.copy()))
    return trace


def round_preserving(values, decimals):
    scale = 10 ** decimals
    exact = np.asarray(values) * scale
    floor = np.floor(exact)
    short = int(round(exact.sum())) - int(floor.sum())
    floor[np.argsort(-(exact - floor))[:max(short, 0)]] += 1
    return floor / scale


dom = dominated(classes)
assert not laminar(classes)
theta0 = start(classes, dom)
em_trace = plain_em(theta0)
sq_trace = squarem(theta0)
final = round_preserving(sq_trace[-1][1] * N, DECIMALS)
assert abs(final.sum() - N) < 1e-9

# ---------------------------------------------------------------- drawing
def table(ax, x, y, header, rows, widths, aligns, row_h=4.3):
    w = sum(widths)
    xs = np.cumsum([0, *widths])

    def cells(vals, yy):
        for j, v in enumerate(vals):
            if aligns[j] == "r":
                ss.text(ax, x + xs[j + 1] - 1.0, yy, v, "small", ha="right")
            else:
                ss.text(ax, x + xs[j] + 1.0, yy, v, "small")
    ss.line(ax, (x, y), (x + w, y), lw=0.8)
    cells(header, y - row_h / 2 - 0.1)
    ss.line(ax, (x, y - row_h - 0.3), (x + w, y - row_h - 0.3), lw=0.4)
    yy = y - row_h - 0.6
    for r in rows:
        cells(r, yy - row_h / 2)
        yy -= row_h
    ss.line(ax, (x, yy - 0.2), (x + w, yy - 0.2), lw=0.8)
    return yy - 0.2


def para(ax, x, y, lines, dy=3.6):
    for i, s in enumerate(lines):
        ss.text(ax, x, y - dy * i, s, "small")
    return y - dy * len(lines)


fig, ax = ss.slide("EM assignment: reads that fit several targets are shared by estimated abundance",
                   "The proportions are learnt mainly from reads that fit one target; "
                   "the fit stops when it is certified to be at the maximum.")

plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                     "mathtext.bf": "Arial:bold"})          # equations in the slide's own typeface
# ---- a
ss.panel(ax, 8, 119, "a")
ss.text(ax, 13, 119, "Equivalence classes of one sample")
ya = table(ax, 8, 115, ["candidates $S_j$", "reads $n_j$"],
           [("; ".join(k), str(v)) for k, v in classes.items()] + [("all", f"N = {N:.0f}")], [40, 26], ["l", "r"])
ss.text(ax, 8, ya - 5, "Log-likelihood of the proportions $\\theta$")
ss.text(ax, 8, ya - 11.5, r"$\ell(\theta)=\sum_j\ n_j\ \log\ \sum_{i\in S_j}\theta_i$"
                          r"$\qquad\theta_i\geq 0,\ \ \sum_i\theta_i=1$", "head")
y = ya - 19
ss.text(ax, 8, y, "Before any iteration")
dom_t = sorted(dom)[0]
partner = [t for k in classes if dom_t in k for t in k if t != dom_t][0]
y = para(ax, 8, y - 4.5, [
    "1  Targets that share no read form separate groups;",
    "    each group is fitted on its own.",
    f"2  {dom_t} occurs only together with {partner}, and {partner} also occurs",
    f"    without {dom_t}: the best share of {dom_t} is exactly 0",
    "    (em.dominated), so it is removed first.",
    "3  A group whose classes are all nested or disjoint",
    "    (laminar) has a closed form: a child's share is the",
    "    reads below it over the reads below its parent.",
    "4  Here {A, B} and {B, C} cross: this group needs EM.",
])

# ---- b
ss.panel(ax, 84, 119, "b")
ss.text(ax, 89, 119, "E-step and M-step on the example")
ss.text(ax, 84, 111.5, "E-step: expected reads")
ss.text(ax, 118, 111.5, r"$x_i=\theta_i\ \sum_{j\ni i}\ n_j\ /\ \sum_{k\in S_j}\theta_k$", "head")
ss.text(ax, 84, 104.5, "M-step: new proportions")
ss.text(ax, 118, 104.5, r"$\theta_i=x_i\ /\ N$", "head")
ss.text(ax, 84, 98, f"Start: every shared class is split evenly among its candidates ({dom_t} left out).", "small")


def row(step, theta):
    b = bound(theta)
    mant, exp = f"{b:.1e}".split("e")
    shown_b = f"{b:.1f}" if b >= 0.1 else f"${mant}\\times10^{{{int(exp)}}}$"
    return (str(step), *[f"{v:.3f}" for v in theta * N], f"{loglik(theta):.4f}".replace("-", "\u2212"), shown_b)


shown = [0, 1, 2, 3, 4]
rows = [row(s, t) for s, t in em_trace if s in shown]
rows.append(("...",) + ("",) * (len(targets) + 2))
rows.append(row(*em_trace[-1]))
yb = table(ax, 84, 93.5, ["EM step", *[f"$x_{{{t}}}$" for t in targets], r"$\ell(\theta)$", "bound"], rows,
           [13, *[12.5] * len(targets), 15, 14], ["r"] * (len(targets) + 3))
x0 = theta0 * N
ab = classes[("A", "B")]
own_a = classes[("A",)] + classes[("A", "D")]
xa1 = em_trace[1][1][col["A"]] * N
ss.text(ax, 84, yb - 4.5, "Step 0 to 1 for A: its own reads, the reads shared with D, and its part of {A, B}", "small")
ss.text(ax, 84, yb - 8.6, f"$x_A = {classes[('A',)]} + {classes[('A', 'D')]} + {ab}\\times"
                          f"{x0[col['A']]:.0f}\\ /\\ ({x0[col['A']]:.0f}+{x0[col['B']]:.0f}) = {xa1:.3f}$", "body")
assert abs(own_a + ab * x0[col["A"]] / (x0[col["A"]] + x0[col["B"]]) - xa1) < 1e-9
y = para(ax, 84, yb - 13.5, [
    "bound = (largest $x_i/\\theta_i$) $-$ $N$. The log-likelihood is concave, so it cannot rise",
    "by more than this from the current point (em._gap).",
])
ss.text(ax, 84, y - 2.5, f"Counts as written (em.round_preserving, {DECIMALS} decimals)")
ss.text(ax, 84, y - 7, ",  ".join(f"{t} {v:.{DECIMALS}f}" for t, v in zip(targets, final)), "small")
ss.text(ax, 84, y - 10.6, f"The largest remainders are rounded up, so the sum stays {final.sum():.{DECIMALS}f}.", "small")

# ---- c
ss.panel(ax, 182, 119, "c")
ss.text(ax, 187, 119, "Stop rule and acceleration")
pax = ss.inset(fig, 197, 76, 46, 36)
curve = pd.DataFrame([{"EM steps": s, "bound": bound(t), "method": m}
                      for m, tr in (("plain EM", em_trace), ("SQUAREM", sq_trace)) for s, t in tr])
sns.lineplot(data=curve, x="EM steps", y="bound", hue="method", style="method", markers=["o", "s"], dashes=False,
             palette={"plain EM": ss.COLOR["host"], "SQUAREM": ss.COLOR["ours"]}, ax=pax, markersize=3.5, lw=0.8,
             markeredgewidth=0)
pax.set_yscale("log")
pax.axhline(TOL, color=ss.INK, lw=0.5, ls=(0, (3, 2)))
pax.set_ylabel("certified bound (nats)")
pax.set_xlabel("EM steps computed")
pax.legend(frameon=False, title=None, loc="upper right", borderaxespad=0)
n_em, n_sq, cyc = em_trace[-1][0], sq_trace[-1][0], len(sq_trace) - 1
y = para(ax, 182, 62, [
    f"Stop when the bound is at most min(gap_tol {GAP_TOL:g},",
    f"dual_tol {DUAL_TOL:g}) = {TOL:g} nats (dashed line). A dual",
    "bound (em._dual_gap) is used when it is smaller.",
    f"Not reached after max_iter {MAX_ITER} iterations:",
    "converged = False and panel-quant stops with an error.",
])
y = para(ax, 182, y - 2.5, [
    "SQUAREM: from two EM steps $\\theta\\to\\theta_1\\to\\theta_2$ take",
    "$r=\\theta_1-\\theta$, $v=\\theta_2-2\\theta_1+\\theta$, $\\alpha=-|r|/|v|$ and",
    "jump to $\\theta-2\\alpha r+\\alpha^2 v$, followed by one EM step.",
    "The jump is kept only if its log-likelihood is not",
    "below that of $\\theta_2$; otherwise $\\alpha$ moves toward $-1$.",
    f"Here: {n_em} plain EM steps, or {n_sq} steps in {cyc} SQUAREM",
    "iterations.",
])
ss.save(fig, __file__)
print("plain", n_em, "squarem cycles", cyc, "steps", n_sq, dict(zip(targets, final)))
