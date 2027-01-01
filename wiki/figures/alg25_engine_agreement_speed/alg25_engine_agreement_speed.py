"""Slide 25: Python EM engine and native (Rust) engine: what agreement means, and measured seconds."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
times = pd.read_csv(HERE / "input" / "timings.tsv", sep="\t")
toy = pd.read_csv(HERE / "input" / "toy_classes.tsv", sep="\t")
agree = pd.read_csv(HERE / "input" / "agreement.tsv", sep="\t", dtype=str).set_index("key")["value"]


def sci(v: float) -> str:
    """A number as mathtext (Arial has no superscript digits)."""
    if v == 0 or 1e-3 <= abs(v) < 1e4:
        return f"{v:g}"
    m, e = f"{v:.1e}".split("e")
    m = m.rstrip("0").rstrip(".")
    return (f"{m}×" if m != "1" else "") + f"10$^{{{int(e)}}}$"


# ---- toy EM (plain EM steps; the code uses SQUAREM with the same stop test) -------------------------------
targets = sorted({t for c in toy.candidates for t in c.split(",")})
member = np.array([[t in c.split(",") for t in targets] for c in toy.candidates], dtype=float)   # class x target
n = toy.reads.to_numpy(float)
N = n.sum()
tol = min(float(agree["gap_tol"]), float(agree["dual_tol"]))


def gap(theta):
    """Tangent-plane bound of em._squarem: max_i grad_i - N >= distance of the log-likelihood to its maximum."""
    return float(np.max(member.T @ (n / (member @ theta))) - N)


theta = (member / member.sum(axis=1, keepdims=True) * n[:, None]).sum(axis=0) / N     # even split start
gaps, counts = [gap(theta)], [theta * N]
while gaps[-1] > 1e-12 and len(gaps) < 2000:
    theta = (member * theta * (n / (member @ theta))[:, None]).sum(axis=0) / N
    gaps.append(gap(theta))
    counts.append(theta * N)
stop = next(i for i, g in enumerate(gaps) if g <= tol)
diff_at_stop = float(np.max(np.abs(counts[stop] - counts[-1])))

# ---- slide ------------------------------------------------------------------------------------------------
fig, ax = ss.slide("Python engine and Rust helpers: agreement and speed",
                   "Timings: one machine (shared workstation, 12 logical cores), synthetic input, single runs. "
                   "Read them as a rough guide.")

ss.panel(ax, 8, 118, "a")
ss.text(ax, 14, 118, "Seconds per call (log scale)")
long = times.melt(id_vars=["label", "helper"], value_vars=["python_s", "native_s"], var_name="engine",
                  value_name="seconds")
long["engine"] = long["engine"].map({"python_s": "Python", "native_s": "Rust"})
pa = ss.inset(fig, 60, 20, 80, 92)
sns.barplot(data=long, y="label", x="seconds", hue="engine", hue_order=["Python", "Rust"],
            palette={"Python": ss.COLOR["ours"], "Rust": ss.COLOR["native"]}, saturation=1, ax=pa, legend=False,
            width=0.72)
pa.set_xscale("log")
pa.set_xlim(0.3, 200)
pa.set_xlabel("Seconds")
pa.set_ylabel("")
pa.tick_params(axis="y", length=0)
for i, r in times.iterrows():                      # only the largest and the smallest ratio are discussed
    ratio = r.python_s / r.native_s
    if ratio in (max(times.python_s / times.native_s), min(times.python_s / times.native_s)):
        pa.text(r.python_s * 1.15, i - 0.18, f"{ratio:.0f}×" if ratio >= 10 else f"{ratio:.1f}×",
                fontsize=ss.SIZE["small"], va="center", ha="left")
bounds = times.groupby("helper", sort=False).size().cumsum().to_numpy()
for b in bounds[:-1]:
    pa.axhline(b - 0.5, color=ss.INK, lw=0.4, ls=(0, (3, 2)))
ss.swatch(ax, 96, 118, "ours", "Python code")
ss.swatch(ax, 122, 118, "native", "Rust helper")
start = 0
for helper, b in zip(times.helper.unique(), bounds):
    frac = 1 - (start + b) / 2 / len(times)
    ss.text(ax, 143, 20 + 92 * frac, helper, "small", mono=True)
    start = b

# ---- b: the tolerance ------------------------------------------------------------------------------------
X = 172
ss.panel(ax, X, 118, "b")
ss.text(ax, X + 6, 118, "um-em: agreement within the stop tolerance")
pb = ss.inset(fig, X + 12, 78, 60, 33)
sns.lineplot(x=np.arange(len(gaps)), y=np.maximum(gaps, 1e-13), color=ss.INK, lw=0.8, ax=pb)
pb.set_yscale("log")
pb.axhline(tol, color=ss.INK, lw=0.5, ls=(0, (3, 2)))
pb.plot([stop], [gaps[stop]], "o", ms=3, color=ss.INK)
pb.set_xlabel("EM iteration (toy)")
pb.set_ylabel("Certified gap (nats)")
pb.set_xlim(0, len(gaps) - 1)
pb.text(len(gaps) - 1, tol * 3, f"stop at {sci(tol)}", fontsize=ss.SIZE["small"], ha="right", va="bottom")

y = 66
rows = [
    "Toy: " + ", ".join(f"{c.replace(',', '')} {r}" for c, r in zip(toy.candidates, toy.reads)) + f" reads (N = {N:g}).",
    "Gap = max$_i$ grad$_i$ − N bounds the distance of the",
    "log-likelihood to its maximum. Both engines stop only",
    f"when it is at most min(gap_tol, dual_tol) = min({agree['gap_tol']}, {sci(float(agree['dual_tol']))}).",
    f"Toy: stop at iteration {stop}; counts are then within",
    f"{sci(float(f'{diff_at_stop:.1e}'))} reads of the maximum-likelihood counts.",
]
for i, s in enumerate(rows):
    ss.text(ax, X, y - 4.2 * i, s, "small")

y = 37
ss.line(ax, (X, y + 3), (246, y + 3))
ss.text(ax, X, y, "Largest count difference between engines", "small")
ss.text(ax, 246, y, "reads", "small", ha="right")
ss.line(ax, (X, y - 3), (246, y - 3))
for i, (lab, key, lim) in enumerate([("default tolerance", "max_diff_default", "test_limit_default"),
                                     ("both run to 10$^{-10}$", "max_diff_tight", "test_limit_tight")]):
    yy = y - 6.5 - 4.4 * i
    ss.text(ax, X, yy, f"{lab} (test limit {sci(float(agree[lim]))})", "small")
    ss.text(ax, 246, yy, sci(float(agree[key])), "small", ha="right")
ss.line(ax, (X, y - 14), (246, y - 14))
for i, s in enumerate(["Random draws: the Rust engine has its own generator, one",
                       "stream per sample × replicate. The same seed gives other",
                       "draws, so bootstrap and realization tables are compared",
                       "as distributions. The thread count changes no number."]):
    ss.text(ax, X, 19 - 4.0 * i, s, "small")
ss.text(ax, 8, 5, "um-fragments and um-paf return the same result as the Python code; um-em agrees within the tolerance (b).", "small")
ss.save(fig, __file__)
