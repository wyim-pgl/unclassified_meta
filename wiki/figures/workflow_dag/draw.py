"""Redraw the five-stage example using the installed reporting code."""
from pathlib import Path

from unclassified_meta.pipeline_figure import render

here = Path(__file__).resolve().parent
render(here / "input", here)
