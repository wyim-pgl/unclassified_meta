from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from read_figures import read_categories

read_categories(Path(__file__).resolve().parent, "Cactus RNA read pairs")
