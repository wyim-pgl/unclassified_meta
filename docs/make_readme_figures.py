"""Rebuild the four example images from the aggregate input tables in wiki/figures."""
from pathlib import Path
import shutil
import subprocess
import sys

docs = Path(__file__).resolve().parent
for prefix in ("example", "cactus_rnaseq"):
    for chart in ("read_categories", "sankey"):
        name = f"{prefix}_{chart}"
        folder = docs.parent / "wiki" / "figures" / name
        subprocess.run([sys.executable, str(folder / "draw.py")], check=True)
        shutil.copyfile(folder / f"{name}.png", docs / "img" / f"{name}.png")
