"""CLI runner for `python -m benchmarks.metapangenome`."""
from __future__ import annotations

import sys

from unclassified_meta import manifest

from . import main

try:
    main()
except (ValueError, OSError, manifest.ManifestError) as error:
    sys.exit(str(error))
