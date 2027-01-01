"""Shared fixtures."""
import os

import pytest


@pytest.fixture(scope="session")
def rscript():
    """Rscript with ANCOMBC. Skips only when no R is configured; a configured UNCLASSIFIED_META_RSCRIPT that
    cannot load ANCOMBC is a broken environment and fails the test instead of hiding it as a skip."""
    from unclassified_meta import da
    configured = os.environ.get("UNCLASSIFIED_META_RSCRIPT")
    try:
        r = da.find_rscript(None)
    except da.StepError as e:
        if configured:
            pytest.fail(f"UNCLASSIFIED_META_RSCRIPT={configured} is set but unusable: {e}")
        pytest.skip("no Rscript (set UNCLASSIFIED_META_RSCRIPT)")
    if not da.has_ancombc(r):
        if configured:
            pytest.fail(f"UNCLASSIFIED_META_RSCRIPT={configured} is set but library(ANCOMBC) does not load")
        pytest.skip(f"{r} has no ANCOMBC")
    return r


@pytest.fixture(scope="session")
def rscript_three_methods(rscript):
    """The `rscript` fixture's Rscript, which must also load ALDEx2 and MicrobiomeStat (da-robustness). Fails, like
    `rscript`, when UNCLASSIFIED_META_RSCRIPT is set but a package does not load; skips otherwise."""
    import subprocess
    expr = "for (p in c('ALDEx2', 'MicrobiomeStat')) if (!requireNamespace(p, quietly = TRUE)) quit(status = 1)"
    if subprocess.run([rscript, "-e", expr], capture_output=True).returncode != 0:
        msg = f"{rscript} cannot load ALDEx2 or MicrobiomeStat"
        if os.environ.get("UNCLASSIFIED_META_RSCRIPT"):
            pytest.fail(f"UNCLASSIFIED_META_RSCRIPT is set but {msg}")
        pytest.skip(msg)
    return rscript
