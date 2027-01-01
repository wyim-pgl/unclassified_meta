"""Slide 2: a producer seals its folder last (marker, staged writes, clean-up, manifest); a consumer checks the seal.

The folder is simulated in memory as {file name: bytes}; the few lines below follow
src/unclassified_meta/manifest.py (begin, remove_stale, seal, verify, verify_file).
"""
import hashlib
import json
import sys
import textwrap
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slide_style as ss  # noqa: E402

HERE = Path(__file__).resolve().parent
files = pd.read_csv(HERE / "input" / "files.tsv", sep="\t", keep_default_na=False)
record = pd.read_csv(HERE / "input" / "record.tsv", sep="\t", keep_default_na=False).set_index("key")["value"]
cases = pd.read_csv(HERE / "input" / "cases.tsv", sep="\t", keep_default_na=False)

NAME, MARKER = "MANIFEST.json", ".unclassified_meta_generation"
FOLDER, WHAT = record["folder"], record["consumer_what"]
STALE_OK = {"unique_counts.tsv"}          # the one name of this example that manifest.STALE_NAME matches


def raw(cell: str) -> bytes:
    return cell.encode().decode("unicode_escape").encode()


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


class ManifestError(ValueError):
    pass


# ------------------------------------------------------------------ the producer side (manifest.py)
def previous_artifacts(folder: dict) -> dict:
    return json.loads(folder[NAME])["artifacts"] if NAME in folder else {}


def begin(folder: dict, producer: str) -> None:
    folder[MARKER] = f"{producer}\n".encode()          # the marker first
    folder.pop(NAME, None)                             # then the old manifest goes: the folder is unsealed


def remove_stale(folder: dict, previous: dict, keep) -> None:
    for rel in sorted(set(previous) - set(keep)):
        if rel in STALE_OK and rel in folder and sha256(folder[rel]) == previous[rel]:
            del folder[rel]


def seal(folder: dict, names, rec: dict) -> None:
    folder[NAME] = json.dumps({**rec, "artifacts": {f: sha256(folder[f]) for f in names}}, indent=2).encode()


# ------------------------------------------------------------------ the consumer side (manifest.py)
def verify(folder: dict, required=(), what: str = "files") -> dict:
    mf = f"{FOLDER}/{NAME}"
    if NAME not in folder:
        raise ManifestError(f"{mf} not found (no manifest): the {what} in {FOLDER} are not a complete, published "
                            "generation (an interrupted step, or made by an older version); run the step that makes "
                            "them again")
    arts = json.loads(folder[NAME]).get("artifacts") or {}
    if not arts:
        raise ManifestError(f"{mf} lists no artifacts: not a seal; run the step again")
    missing = [f for f in required if f not in arts]
    if missing:
        raise ManifestError(f"{mf} does not cover {', '.join(missing)}; run the step again")
    changed = sorted((f if f in folder else f"{f}: missing")       # manifest._changed_label
                     for f, h in arts.items() if f not in folder or sha256(folder[f]) != h)
    if changed:
        raise ManifestError(f"the {what} in {FOLDER} changed after they were sealed by the manifest "
                            f"({', '.join(changed[:5])}); run the step that makes them again")
    return json.loads(folder[NAME])


def verify_file(folder: dict, rel: str, what: str = "files") -> dict:
    rec = verify(folder, what=what)
    if rel not in rec["artifacts"]:
        raise ManifestError(f"{FOLDER}/{rel} is not covered by the manifest {FOLDER}/{NAME}; use the sealed files "
                            f"({', '.join(sorted(rec['artifacts']))})")
    return rec


# ------------------------------------------------------------------ run the example
gen1 = {r.file: raw(r.generation1) for r in files.itertuples() if r.generation1}
gen2 = {r.file: raw(r.generation2) for r in files.itertuples() if r.generation2}
rec_fields = {"step": record["step"], "rank": record["rank"], "sealed": record["sealed"]}

folder = dict(gen1)
begin(folder, record["producer"])
seal(folder, list(gen1), rec_fields)
frames = [("Sealed by an earlier run", dict(folder))]
previous = previous_artifacts(folder)
begin(folder, record["producer"])
frames.append(("After begin()", dict(folder)))
remove_stale(folder, previous, list(gen2))
folder.update(gen2)                                    # each file: a unique .part file, then os.replace
frames.append(("Files written", dict(folder)))
seal(folder, list(gen2), rec_fields)
frames.append(("After seal()", dict(folder)))
sealed = dict(folder)
manifest = json.loads(sealed[NAME])


def readable(state: dict) -> bool:
    try:
        verify(state, what=WHAT)
        return True
    except ManifestError:
        return False


rows = []
for c in cases.itertuples():
    state = dict(sealed)
    rel = c.file
    if c.action == "edit":
        state[rel] = raw(c.new_content)
    elif c.action == "delete":
        del state[rel]
    elif c.action == "unseal":                          # begin() ran, seal() did not
        begin(state, record["producer"])
    elif c.action == "add":
        state[rel] = raw(c.new_content)
    try:
        verify_file(state, rel, WHAT) if c.action == "add" else verify(state, what=WHAT)
        message = "accepted"
    except ManifestError as e:
        message = str(e)
    rows.append({"case": c.case, "sealed": manifest["artifacts"].get(rel, "")[:8] if NAME in state else "",
                 "found": sha256(state[rel])[:8] if rel in state else "", "message": message})

# ------------------------------------------------------------------ draw
fig, ax = ss.slide("An output folder is sealed last and checked before it is read",
                   "The seal is a manifest with the sha256 of every file. A step that stops early leaves no seal, "
                   "and the next step refuses the folder.")

# a: the folder at four moments of the producer
ss.panel(ax, 3.2, 121.5, "a")
ss.text(ax, 8, 121.5, f"Producer (example: {record['producer']} writes {FOLDER}/ again). Before any write, "
        "refuse_overlap() stops the command if an output is also an input file.", "body")
FW, FH, FY = 42.0, 27.5, 85.5
FX = [8 + k * (238 - FW) / 3 for k in range(4)]
ORDER = [MARKER, *files.file, NAME]
NOTES = [("previous_artifacts() reads the old seal:", "{file: sha256}, kept for the clean-up"),
         ("marker written first, old manifest deleted:", "the folder is unsealed from here on"),
         ("stale file deleted only if still the sealed one;", "each new file: .part file, then os.replace"),
         ("manifest written last, as a .part file first:", "step record, time, sha256 of each file")]
CALLS = ["begin()", "remove_stale()", "seal()"]
for k, (title, state) in enumerate(frames):
    x = FX[k]
    ss.text(ax, x, FY + FH + 2.6, title, "small")
    rect = ss.box(ax, x, FY, FW, FH)
    for j, name in enumerate(ORDER):
        y = FY + FH - 3.2 - 4.25 * j
        if name in state:
            ss.fit(ax, ss.text(ax, x + 1.6, y, name, "small"), rect)
            if name == NAME:
                right = f"{len(json.loads(state[name])['artifacts'])} files"
            else:
                right = "" if name == MARKER else sha256(state[name])[:8]
            ss.fit(ax, ss.text(ax, x + FW - 1.6, y, right, "small", ha="right", mono=name not in (NAME, MARKER)), rect)
        else:
            ss.fit(ax, ss.text(ax, x + 1.6, y, name, "small", color=ss.GREY), rect)
            ss.fit(ax, ss.text(ax, x + FW - 1.6, y, "not yet" if name == NAME and k == 2 else "deleted", "small", ha="right",
                               color=ss.GREY), rect)
    ss.text(ax, x, FY - 3.0, "a consumer: " + ("accepts it" if readable(state) else "refuses it"), "small")
    for j, s in enumerate(NOTES[k]):
        ss.text(ax, x, FY - 7.4 - 3.4 * j, s, "small")
    if k < 3:
        ym = FY + FH / 2
        ss.arrow(ax, (x + FW + 1.5, ym), (FX[k + 1] - 1.5, ym))
        ss.text(ax, (x + FW + FX[k + 1]) / 2, ym + 2.6, CALLS[k], "small", ha="center", mono=True)
        if k == 1:
            ss.text(ax, (x + FW + FX[k + 1]) / 2, ym - 2.8, "staged writes", "small", ha="center")

# b: the manifest
ss.panel(ax, 3.2, 64.5, "b")
ss.text(ax, 8, 64.5, f"The seal: {FOLDER}/{NAME}", "body")
lines = ["{", f'  "step": "{manifest["step"]}",', f'  "rank": "{manifest["rank"]}",',
         f'  "sealed": "{manifest["sealed"]}",', '  "artifacts": {']
arts = list(manifest["artifacts"].items())
lines += [f'    "{f}": "{h[:12]}..."' + ("," if i < len(arts) - 1 else "") for i, (f, h) in enumerate(arts)]
lines += ["  }", "}"]
BX, BY, BW, BH = 8.0, 22.5, 70.0, 38.0
rect = ss.data(ax, BX, BY, BW, BH)
for j, s in enumerate(lines):
    ss.fit(ax, ss.text(ax, BX + 2.5, BY + BH - 3.6 - 3.45 * j, s, "small", mono=True), rect)
for j, s in enumerate(["sha256 shown shortened; the file holds all 64 characters.",
                       "panel-build and panel-quant name their seal",
                       "provenance.json; the checks are the same."]):
    ss.text(ax, BX, BY - 4.0 - 3.4 * j, s, "small")

# c: the checks of a consumer
CX = 86.0
ss.panel(ax, CX - 4.8, 64.5, "c")
ss.text(ax, CX, 64.5, "Consumer: verify(folder) checks in this order and raises ManifestError at the first failure", "body")
checks = ["1  the manifest file exists", "2  it is readable JSON", '3  "artifacts" is not empty',
          "4  every file the consumer requires is listed",
          "5  every listed file exists and has the recorded sha256"]
for j, s in enumerate(checks):
    ss.text(ax, CX + (0 if j < 3 else 58), 59.6 - 3.6 * (j if j < 3 else j - 3), s, "small")
ss.text(ax, CX + 58, 52.4, "verify_file(path): the file read must itself be listed", "small")
ss.text(ax, CX, 47.6, "verify_consumed(paths) hashes only the files it will read; a folder with the marker but no manifest "
        "is refused,", "small")
ss.text(ax, CX, 44.2, "and a folder this program did not write (no marker, no manifest) is not checked.", "small")

# d: four things that can happen after the seal
ss.panel(ax, CX - 4.8, 38.6, "d")
ss.text(ax, CX, 38.6, f"Example: what the next step reports for {FOLDER}/ (messages shortened)", "body")
COLS = [("What happened", CX, "left"), ("sealed", CX + 39, "left"), ("found", CX + 54, "left"),
        ("ManifestError", CX + 69, "left")]
TY, RH = 34.2, 6.9
ss.line(ax, (CX, TY + 2.2), (246, TY + 2.2))
for label, x, ha in COLS:
    ss.text(ax, x, TY, label, "small", ha=ha)
ss.line(ax, (CX, TY - 2.2), (246, TY - 2.2))
for i, r in enumerate(rows):
    y = TY - 2.2 - RH * i - RH / 2
    ss.text(ax, CX, y + 1.7, r["case"], "small")
    ss.text(ax, CX + 39, y + 1.7, r["sealed"] or "-", "small", mono=bool(r["sealed"]))
    ss.text(ax, CX + 54, y + 1.7, r["found"] or "-", "small", mono=bool(r["found"]))
    wrapped = textwrap.wrap(r["message"], 72)
    if len(wrapped) > 2:
        wrapped = wrapped[:2]
        wrapped[1] = wrapped[1][:66].rsplit(" ", 1)[0] + " ..."
    for j, s in enumerate(wrapped):
        ss.text(ax, CX + 69, y + 1.7 - 3.3 * j, s, "small")
ss.line(ax, (CX, TY - 2.2 - RH * len(rows)), (246, TY - 2.2 - RH * len(rows)))
ss.save(fig, __file__)
