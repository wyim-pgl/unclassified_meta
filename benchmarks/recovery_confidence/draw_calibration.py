"""Render the sealed calibration table; a copy of this script accompanies each figure."""
from __future__ import annotations

import argparse
import csv
import importlib.util
import io
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from benchmarks.recovery_confidence import publish, snapshot


def publish_plot(evaluation, out, style):
    data, digest, rec = snapshot(evaluation / "calibration.tsv", required_seal=True)
    if rec.get("producer") not in {"recovery-confidence-evaluate", "recovery-confidence-plot"}:
        raise ValueError("plot requires a sealed calibration evaluation")
    curves = defaultdict(list)
    for row in csv.DictReader(io.StringIO(data.decode()), delimiter="\t"):
        if row["reference_status"] == "all":
            curves[row["dataset"], row["split"]].append(row)
    if not curves:
        raise ValueError("no independently assessed calibration bins to plot")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import seaborn as sns
    except ImportError as e:
        raise ValueError("plot requires the lab Seaborn and Matplotlib environment") from e
    style_bytes, style_sha, _ = snapshot(style)
    script, _, _ = snapshot(Path(__file__))
    artifacts = {"calibration.tsv": data, "draw_calibration.py": script, "nature_style.py": style_bytes}
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        style_file = tmp / "nature_style.py"
        style_file.write_bytes(style_bytes)
        spec = importlib.util.spec_from_file_location("nature_style", style_file)
        nature = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(nature)
        nature.apply()
        fig, ax = plt.subplots(figsize=nature.size("single", 86))
        try:
            ax.plot([0, 1], [0, 1], color=nature.NEUTRAL, linewidth=.65, linestyle="--")
            for (dataset, split), bins in sorted(curves.items()):
                sns.lineplot(x=[float(b["mean_probability"]) for b in bins],
                             y=[float(b["observed_fraction"]) for b in bins],
                             ax=ax, estimator=None, marker="o", markersize=3, label=f"{dataset} ({split})")
            ax.set(xlim=(-.02, 1.02), ylim=(-.02, 1.02), xlabel="Mean predicted probability",
                   ylabel="Observed fraction present", aspect="equal")
            ax.legend(loc="upper left", bbox_to_anchor=(0, -.18), borderaxespad=0)
            fig.tight_layout()
            nature.save(fig, tmp, "calibration")
            for ext in ("png", "pdf", "svg"):
                name = f"calibration.{ext}"
                artifacts[name] = (tmp / name).read_bytes()
        finally:
            plt.close(fig)
    publish(out, "plot", artifacts, dict(model_sha256=rec["model_sha256"], model=rec["model"],
                                        version=rec["version"], weights_sha256=rec["weights_sha256"], calibration_sha256=digest,
                                        style_sha256=style_sha, seaborn_version=sns.__version__))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent
    publish_plot(folder, args.out, folder / "nature_style.py")
