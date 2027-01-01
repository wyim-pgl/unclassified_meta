from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from read_figures import sankey

sankey(Path(__file__).resolve().parent, "Cactus RNA read pairs")
