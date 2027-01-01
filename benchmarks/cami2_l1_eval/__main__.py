"""CLI entrypoint for ``python -m benchmarks.cami2_l1_eval``."""
from __future__ import annotations

import sys

from benchmarks.cami2_l1_eval.summarize import main

if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
