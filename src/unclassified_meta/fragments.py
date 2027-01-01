"""One fragment-counting policy for Bowtie 2 output, shared by the read-back step and `panel-quant`.

A *fragment* is one read pair (paired-end) or one read (single-end). Bowtie 2 writes all records of a fragment
next to each other, so the SAM stream is grouped by read name without sorting.

Two modes:

primary  (read-back in `run`)   the fragment goes to the sequence of mate 1's primary alignment, or to mate 2's
                                when mate 1 did not align. R1-only and R2-only fragments are both counted.
feature  (`panel-quant`)        with `bowtie2 -k N`, the best-scoring alignments of each mate (all alignments
                                whose score AS equals that mate's best) are looked up in a sequence -> feature
                                map. The fragment counts once for a feature only when all of them fall in
                                that single feature; everything else goes to a ledger outcome (ambiguous,
                                ambiguous_decoy, decoy_*, unmapped). Lower-scoring alignments are ignored: a
                                read that matches its own contig exactly and a divergent reference poorly
                                belongs to the contig.

The counting loops (`count_primary`, `count_classes`, `count_features`) are also in the optional native helper
`um-fragments` (native/um-fragments). `run_bowtie2` marks its output stream, and for a marked stream the helper
reads Bowtie 2's pipe directly and returns only the counts; the Python loops below are the reference and run
whenever the helper is not built, is switched off, or the lines come from anything else.
"""
from __future__ import annotations

import logging
import re
import resource
import shlex
import struct
import subprocess
import tempfile
import time
import weakref
from collections import Counter
from pathlib import Path
from typing import Iterable, Iterator

from . import native
from .runner import StepError, require

log = logging.getLogger("unclassified_meta")

DECOY_PREFIX = "decoy_"          # feature-map values starting with this are decoy classes, not features
UNMAPPED, AMBIGUOUS, AMBIGUOUS_DECOY, DECOY_MIXED = "unmapped", "ambiguous", "ambiguous_decoy", "decoy_mixed"

HELPER = "um-fragments"
_BOWTIE2_PIPES: weakref.WeakSet = weakref.WeakSet()    # untouched Bowtie 2 output streams of run_bowtie2


def _helper_for(lines):
    """The helper, when `lines` is a Bowtie 2 output stream of `run_bowtie2` that nothing has read from."""
    try:
        marked = lines in _BOWTIE2_PIPES
    except TypeError:                       # a list: never a marked stream
        marked = False
    return native.find(HELPER) if marked and native.utf8_strict(lines) else None


def _missing_ref(ref: str) -> str:
    return f"reference sequence {ref!r} is not in the sequence -> feature map"


def _helper_rows(exe, args: list[str], stdin) -> tuple[list[list[str]], int]:
    """Run the helper on a SAM byte stream -> (its count rows, number of fragments)."""
    done = subprocess.run([str(exe), *args], stdin=stdin, capture_output=True)
    if done.returncode != 0:
        native.raise_helper_error(exe, done.returncode, done.stderr, {"missing-ref": (KeyError, _missing_ref)})
    rows = [row.split("\t") for row in done.stdout.decode("utf-8").split("\n")[:-1]]
    return rows[:-1], int(rows[-1][1])


def native_count_primary(exe, stdin) -> tuple[Counter, int]:
    """`count_primary` by the helper; `stdin` is the SAM stream as bytes (a file object or descriptor)."""
    rows, n = _helper_rows(exe, ["sam-primary"], stdin)
    counts: Counter = Counter()
    for count, newline, ref in rows:
        counts[ref + "\n" if newline == "1" else ref] = int(count)
    return counts, n


def native_count_classes(exe, stdin, seq2feature: dict[str, str]) -> tuple[Counter, int] | None:
    """`count_classes` by the helper, or None when the map is not plain text -> text (Python then decides).
    The helper gets the map as `u32 length, sequence name, u32 feature rank` records, the rank being the
    feature's position among the sorted distinct features, and names a class by its ranks."""
    try:
        features = sorted(set(seq2feature.values()))
        if not all(type(feat) is str for feat in features):
            return None
        rank = {feat: i for i, feat in enumerate(features)}
        records = []
        for ref, feat in seq2feature.items():
            name = ref.encode("utf-8", "surrogatepass")     # a name that is not Unicode text matches no record
            records.append(struct.pack(f"<I{len(name)}sI", len(name), name, rank[feat]))
    except (AttributeError, TypeError, struct.error):
        return None
    with tempfile.NamedTemporaryFile(prefix="um-fragments-", suffix=".map") as fh:
        fh.write(b"".join(records))
        fh.flush()
        rows, n = _helper_rows(exe, ["sam-classes", "--map", fh.name], stdin)
    classes: Counter = Counter()
    for count, ranks in rows:
        classes[tuple(features[int(i)] for i in ranks.split(",")) if ranks else ()] = int(count)
    return classes, n


def sam_fragments(lines: Iterable[str], scores: bool = False) -> Iterator[list[tuple]]:
    """Group consecutive SAM records by read name -> [(flag, reference name[, alignment score]), ...] per
    fragment. The alignment score (AS:i tag; None when absent) is parsed only when `scores` is set."""
    name, recs = None, []
    for line in lines:
        if not line or line[0] == "@":
            continue
        f = line.split("\t") if scores else line.split("\t", 3)
        if len(f) < 3:
            continue
        if f[0] != name:
            if name is not None:
                yield recs
            name, recs = f[0], []
        if scores:
            a = None
            for tag in f[11:]:
                if tag.startswith("AS:i:"):
                    a = int(tag[5:])
                    break
            recs.append((int(f[1]), f[2], a))
        else:
            recs.append((int(f[1]), f[2]))
    if name is not None:
        yield recs


def primary_target(recs: list[tuple[int, str]]) -> str | None:
    """Sequence of the fragment under the 'primary' policy (mate 1 first, then mate 2), or None when unaligned."""
    first = second = None
    for flag, ref, *_ in recs:
        if flag & 0x904 or ref == "*":      # unmapped, secondary or supplementary
            continue
        if flag & 0x80:                     # mate 2
            second = second or ref
        else:                               # mate 1 or a single-end read
            first = first or ref
    return first or second


def best_refs(recs: list[tuple]) -> set[str]:
    """Reference names of the best-scoring alignments of each mate (ties at the mate's best AS are all kept)."""
    best: dict[int, int] = {}
    aligned = []
    for flag, ref, *rest in recs:
        if flag & 0x4 or ref == "*":
            continue
        mate = 2 if flag & 0x80 else 1
        score = rest[0] if rest and rest[0] is not None else 0
        aligned.append((mate, ref, score))
        if mate not in best or score > best[mate]:
            best[mate] = score
    return {ref for mate, ref, score in aligned if score == best[mate]}


def feature_outcome(recs: list[tuple], seq2feature: dict[str, str]) -> str:
    """Outcome of one fragment under the 'feature' policy: a feature id or a ledger class."""
    targets, decoys = set(), set()
    for ref in best_refs(recs):
        feat = seq2feature.get(ref)
        if feat is None:
            raise KeyError(f"reference sequence {ref!r} is not in the sequence -> feature map")
        (decoys if feat.startswith(DECOY_PREFIX) else targets).add(feat)
    if not targets and not decoys:
        return UNMAPPED
    if targets and decoys:
        return AMBIGUOUS_DECOY
    if targets:
        return next(iter(targets)) if len(targets) == 1 else AMBIGUOUS
    return next(iter(decoys)) if len(decoys) == 1 else DECOY_MIXED


def fragment_class(recs: list[tuple], seq2feature: dict[str, str]) -> tuple:
    """The features and decoy classes of a fragment's best alignments, sorted (empty: unmapped)."""
    out = set()
    for ref in best_refs(recs):
        feat = seq2feature.get(ref)
        if feat is None:
            raise KeyError(f"reference sequence {ref!r} is not in the sequence -> feature map")
        out.add(feat)
    return tuple(sorted(out))


def count_classes(lines: Iterable[str], seq2feature: dict[str, str]) -> tuple[Counter, int]:
    """(fragments per class of candidate features/decoys, number of fragments seen); class () = unmapped."""
    exe = _helper_for(lines)
    if exe is not None:
        counted = native_count_classes(exe, lines, seq2feature)
        if counted is not None:
            return counted
    classes: Counter = Counter()
    n = 0
    for recs in sam_fragments(lines, scores=True):
        n += 1
        classes[fragment_class(recs, seq2feature)] += 1
    return classes, n


def outcome_of_class(cls: tuple) -> str:
    """The 'feature' policy outcome of a class: identical to feature_outcome() on the fragment it came from."""
    targets = [c for c in cls if not c.startswith(DECOY_PREFIX)]
    decoys = [c for c in cls if c.startswith(DECOY_PREFIX)]
    if not targets and not decoys:
        return UNMAPPED
    if targets and decoys:
        return AMBIGUOUS_DECOY
    if targets:
        return targets[0] if len(targets) == 1 else AMBIGUOUS
    return decoys[0] if len(decoys) == 1 else DECOY_MIXED


def count_primary(lines: Iterable[str]) -> tuple[Counter, int]:
    """(fragments per sequence, number of fragments seen) under the 'primary' policy."""
    exe = _helper_for(lines)
    if exe is not None:
        return native_count_primary(exe, lines)
    counts: Counter = Counter()
    n = 0
    for recs in sam_fragments(lines):
        n += 1
        t = primary_target(recs)
        if t is not None:
            counts[t] += 1
    return counts, n


def count_features(lines: Iterable[str], seq2feature: dict[str, str]) -> tuple[Counter, Counter, int]:
    """(fragments per feature, ledger of the other outcomes, number of fragments seen) under the 'feature' policy."""
    feats: Counter = Counter()
    ledger: Counter = Counter()
    exe = _helper_for(lines)
    counted = native_count_classes(exe, lines, seq2feature) if exe is not None else None
    if counted is not None:                 # the outcome of a class is the outcome of each of its fragments
        for cls, count in counted[0].items():
            o = outcome_of_class(cls)
            (ledger if _is_ledger(o) else feats)[o] += count
        return feats, ledger, counted[1]
    n = 0
    for recs in sam_fragments(lines, scores=True):
        n += 1
        o = feature_outcome(recs, seq2feature)
        if _is_ledger(o):
            ledger[o] += 1
        else:
            feats[o] += 1
    return feats, ledger, n


def _is_ledger(outcome: str) -> bool:
    return outcome in (UNMAPPED, AMBIGUOUS, AMBIGUOUS_DECOY, DECOY_MIXED) or outcome.startswith(DECOY_PREFIX)


def bowtie2_input_reads(logfile: Path) -> int | None:
    """Number of reads/pairs Bowtie 2 says it processed ('N reads; of these:')."""
    m = re.search(r"^(\d+) reads; of these:", Path(logfile).read_text(errors="replace"), re.M)
    return int(m.group(1)) if m else None


def run_bowtie2(prefix: Path, r1: Path, r2: Path | None, logfile: Path, threads: int, options: str,
                consume) -> dict:
    """Run Bowtie 2, hand its SAM stream (text lines) to `consume`, and return {'result', 'wall_s', 'max_rss_gb',
    'input_reads'}. Fails when Bowtie 2 fails or writes no read-count summary; the callers fail when the
    fragments seen differ from Bowtie 2's own count.

    The stream is marked as a Bowtie 2 pipe: `count_primary`, `count_classes` and `count_features` give a
    marked stream to the native helper when it is built, so a `consume` that calls one of them must not read
    from the stream first."""
    require("bowtie2")
    reads = ["-1", str(r1), "-2", str(r2)] if r2 else ["-U", str(r1)]
    cmd = ["bowtie2", "-p", str(threads), *shlex.split(options), "--no-hd", "-x", str(prefix), *reads]
    log.info("RUN %s 2> %s | <count fragments>", " ".join(shlex.quote(c) for c in cmd), logfile)
    t0 = time.time()
    with open(logfile, "w") as err:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err, text=True, bufsize=1 << 20)
        _BOWTIE2_PIPES.add(proc.stdout)
        try:
            result = consume(proc.stdout)
        finally:
            proc.stdout.close()
            rc = proc.wait()
    if rc != 0:
        tail = "\n".join(Path(logfile).read_text(errors="replace").strip().splitlines()[-15:])
        raise StepError(f"bowtie2 failed (exit {rc}); see {logfile}\n{tail}")
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024 / 1024   # GB; maximum over children so far
    n = bowtie2_input_reads(logfile)
    if n is None:                           # without it the callers' fragment-count check cannot run
        raise StepError(f"bowtie2 wrote no 'N reads; of these:' summary to {logfile} (is --quiet among the "
                        f"options {options!r}?); it is needed to check that every fragment was counted")
    return {"result": result, "wall_s": round(time.time() - t0, 1), "max_rss_gb": round(rss, 3), "input_reads": n}
