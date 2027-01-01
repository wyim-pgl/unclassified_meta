"""Locate the optional native (Rust) helpers built from `native/`.

Every helper is a standalone command line program. A caller asks `find(tool)` and, when it gets a path,
runs that program instead of the equivalent Python code; when it gets None it runs the Python code.
The two must write identical results, so using a helper never changes an output.

`um-em` is the exception and is therefore never picked up on its own: it is the EM engine that `--engine native`
selects explicitly (see `em.py`, "engine"), its numbers agree with the Python engine within the EM tolerance but
are not the same bytes, and every output it makes records it.

Search order: the directory in UNCLASSIFIED_META_NATIVE_DIR, `native/target/release` next to this
checkout, then PATH. UNCLASSIFIED_META_NATIVE=0 turns every helper off.
"""
from __future__ import annotations

import codecs
import os
import shutil
import subprocess
from pathlib import Path

from .io_utils import normalise_read_id
from .runner import StepError

TOOLS = ("um-em", "um-fragments", "um-paf")
ENV_SWITCH = "UNCLASSIFIED_META_NATIVE"
ENV_DIR = "UNCLASSIFIED_META_NATIVE_DIR"


def enabled() -> bool:
    return os.environ.get(ENV_SWITCH, "1").strip().lower() not in ("0", "false", "no", "off")


def find(tool: str) -> Path | None:
    """Path of a built helper, or None when it is switched off or not built."""
    if tool not in TOOLS:
        raise ValueError(f"unknown native helper {tool!r}; known: {', '.join(TOOLS)}")
    if not enabled():
        return None
    candidates = []
    if os.environ.get(ENV_DIR):
        candidates.append(Path(os.environ[ENV_DIR]) / tool)
    candidates.append(Path(__file__).resolve().parents[2] / "native" / "target" / "release" / tool)
    for path in candidates:
        if path.is_file() and os.access(path, os.X_OK):
            return path
    found = shutil.which(tool)
    return Path(found) if found else None


def version(tool: str, path: Path | None = None) -> str | None:
    """`<tool> --version` output for provenance records, or None when the helper is not used. `path`: the
    binary to ask, when the caller has already located it."""
    path = path or find(tool)
    if path is None:
        return None
    done = subprocess.run([str(path), "--version"], capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"{tool} --version failed: {done.stderr.strip()}")
    return done.stdout.strip()


def utf8_strict(stream) -> bool:
    """True when a text stream decodes the way the helpers do (UTF-8, errors are errors)."""
    try:
        return codecs.lookup(stream.encoding).name == "utf-8" and stream.errors == "strict"
    except (AttributeError, LookupError, TypeError):
        return False


def raise_helper_error(exe, returncode: int, stderr: bytes, messages: dict | None = None):
    """Raise for a helper that exited non-zero. Exit 3 is input the Python parser refuses too: the helper
    names the kind and the text, and the exception is the one the Python code raises (`messages` maps a
    kind to the exception class and the function that writes its message). Everything else, and a value
    the helper refuses but Python accepts, is a StepError carrying the helper's stderr."""
    shown = stderr.decode("utf-8", "replace").rstrip("\n")
    last = shown.rsplit("\n", 1)[-1].split("\t")
    if returncode != 3 or len(last) != 3 or last[0] != "UMERR":
        raise StepError(f"{exe} failed (exit {returncode}): {shown}")
    kind, raw = last[1], bytes.fromhex(last[2])
    text = raw.decode("utf-8")              # kind 'decode': the bytes are not UTF-8, as in Python's own reader
    if kind == "int":
        int(text)
    elif kind == "float":
        int(float(text))
    elif kind == "read-id":
        normalise_read_id(text)
    elif messages and kind in messages:
        error, message = messages[kind]
        raise error(message(text))
    raise StepError(f"{exe} refused input that the Python parser accepts ({kind}: {text!r}); "
                    f"rerun with {ENV_SWITCH}=0\n{shown}")
