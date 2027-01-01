"""Extract the reads a classifier left unclassified (Kraken2, Centrifuge, Centrifuger per-read outputs).

The optional score / hit-length thresholds for Centrifuge(r) output (idea contributed by Eli Holschbach): a
classification below the thresholds used for `centrifuger-quant` must not disappear from both the quantified and
the unclassified reads.

`parse_kraken2` and `parse_centrifuge` are also in the optional native helper `um-fragments`
(native/um-fragments): when it is built it reads the classifier output and streams the IDs of the reads to extract
back; the Python loops here are the reference and run whenever the helper is not built or is switched off.
Neither keeps every read ID in Python: a repeated read is found with `io_utils.RepeatedIds` (a Bloom filter and an
exact second pass over the few suspects), and `filter_fastq` checks counts against the classifier output.
"""
from __future__ import annotations

import io
import os
import subprocess
from itertools import islice, takewhile
from operator import itemgetter
from pathlib import Path
from typing import NamedTuple

from . import native
from .fragments import HELPER
from .runner import StepError
from .io_utils import IdChecksum, RepeatedIds, normalise_read_id, open_text, refuse_overlap, staged


class Parsed(NamedTuple):
    """Result of reading one per-read classifier output."""
    unclassified: set | None    # read IDs to extract: no hit at all, or only hits below the thresholds (None
                                # when parsed with ids=False, to count only)
    total: int                  # reads (or read pairs) in the classifier output
    classified: int             # reads with at least one assignment that passes the thresholds
    low_score: int              # reads assigned by the classifier, but only below --min-score / --min-hitlen
    ids_sum: tuple = (0, 0)     # io_utils.IdChecksum of every read ID: the FASTQ must hold exactly these reads


_END_OF_IDS = "\t\n"            # the helper's separator line; a read ID holds no whitespace
_without_newline = itemgetter(slice(None, -1))


def _native_parse(path: str | Path, command: list[str], messages: dict, ids: bool = True) -> Parsed | None:
    """Parse a classifier output with the native helper, or None when the helper is not to be used.

    The helper writes the IDs of the reads to extract in file order, a separator line and
    `total <tab> classified <tab> low-score <tab> sum h <tab> sum h^2` (io_utils.IdChecksum of every read ID)."""
    exe = native.find(HELPER)
    if exe is None:
        return None
    with open_text(path) as fh:         # the same error as the Python parser for a file that cannot be opened
        if not native.utf8_strict(fh):
            return None
    proc = subprocess.Popen([str(exe), *command, "--", str(path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    try:
        with io.TextIOWrapper(proc.stdout, encoding="utf-8", newline="\n") as out:
            lines = takewhile(_END_OF_IDS.__ne__, out)
            if ids:
                unclassified = set(map(_without_newline, lines))
                n = len(unclassified)
            else:
                unclassified, n = None, sum(1 for _ in lines)
            counts = out.readline().split("\t")
        stderr = proc.stderr.read()
        returncode = proc.wait()
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()
        proc.stderr.close()
    if returncode != 0:
        native.raise_helper_error(exe, returncode, stderr, messages)
    try:
        total, classified, low, s1, s2 = map(int, counts)
    except ValueError:
        raise StepError(f"{exe} wrote unexpected output for {path} (counts line {counts!r}); rebuild the helper "
                        f"(native/) or rerun with {native.ENV_SWITCH}=0") from None
    if n != total - classified:
        raise StepError(f"{exe} listed {n} reads to extract from {path}, but its counts say {total} reads, "
                        f"{classified} classified; rebuild the helper or rerun with {native.ENV_SWITCH}=0")
    return Parsed(unclassified, total, classified, low, (s1, s2))


def _fits_helper(*thresholds) -> bool:
    return all(type(t) is int and -2 ** 63 <= t < 2 ** 63 for t in thresholds)


def _kraken2_ids(path: str | Path):
    with open_text(path) as fh:
        for line in fh:
            if line.strip():
                yield normalise_read_id(line.split("\t")[1])


def parse_kraken2(path: str | Path, ids: bool = True) -> Parsed:
    """Kraken2 per-read output: 'C|U <tab> readID <tab> taxID ...'."""
    parsed = _native_parse(path, ["kraken2"], {
        "kraken2-format": (ValueError, lambda line: f"{path}: not Kraken2 per-read output (line: {line[:80]!r}); "
                                                    "pass the --output file, not the --report file"),
        "kraken2-twice": (ValueError, lambda rid: f"{path}: read {rid!r} occurs twice; Kraken2 writes one line per read"),
    }, ids)
    if parsed is not None:
        return parsed
    unclassified, total, classified = set() if ids else None, 0, 0
    seen, ids_sum = RepeatedIds(), IdChecksum()
    with open_text(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.split("\t")
            if len(f) < 3 or f[0] not in ("C", "U"):
                raise ValueError(f"{path}: not Kraken2 per-read output (line: {line[:80]!r}); "
                                 "pass the --output file, not the --report file")
            rid = normalise_read_id(f[1])
            seen.add(rid)
            ids_sum.add(rid)
            total += 1
            if f[0] == "C":
                classified += 1
            elif ids:
                unclassified.add(rid)
    rid = seen.first_repeat(_kraken2_ids(path))
    if rid is not None:
        raise ValueError(f"{path}: read {rid!r} occurs twice; Kraken2 writes one line per read")
    return Parsed(unclassified, total, classified, 0, ids_sum.value)


def _iter_centrifuge(path: str | Path, min_score: int = 0, min_hitlen: int = 0, with_stats: bool = False,
                     *, longest_hit: bool = False):
    need = 6 if (min_score or min_hitlen) else 3
    current, status, taxids, stats = None, 0, [], {}
    seen = RepeatedIds()
    with open_text(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "readID":
                continue
            if len(f) < need:
                raise ValueError(f"{path}: not Centrifuge per-read output with {need} or more columns "
                                 f"(line: {line[:80]!r})")
            rid = normalise_read_id(f[0])
            if rid != current:
                seen.add(rid)
                if current is not None:
                    yield (current, status, taxids, stats) if with_stats else (current, status, taxids)
                current, status, taxids, stats = rid, 0, [], {}
            taxid = f[2].strip()
            if f[1] != "unclassified" and taxid not in ("0", ""):
                has_cols = len(f) >= 6
                if need == 6 and (int(float(f[3])) < min_score or int(float(f[5])) < min_hitlen):
                    status = max(status, 1)
                else:
                    status = 2
                    if taxid not in taxids:
                        taxids.append(taxid)
                    if with_stats and has_cols:
                        sc, hl = int(float(f[3])), int(float(f[5]))
                        prev = stats.get(taxid)
                        if prev is None or (hl > prev[1] if longest_hit else (sc, hl) > prev):
                            stats[taxid] = (sc, hl)
    if current is not None:
        yield (current, status, taxids, stats) if with_stats else (current, status, taxids)
    rid = seen.first_repeat(_centrifuge_block_ids(path))
    if rid is not None:
        raise ValueError(f"{path}: read {rid!r} occurs in separate blocks; the lines of a read must be "
                         "consecutive and each read must occur once (was the file concatenated or sorted?)")


def _centrifuge_block_ids(path: str | Path):
    """The read ID of each block of consecutive lines (second pass of the repeated-read check)."""
    current = None
    with open_text(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f0 = line.rstrip("\n").split("\t", 1)[0]
            if f0 == "readID":
                continue
            rid = normalise_read_id(f0)
            if rid != current:
                current = rid
                yield rid


def centrifuge_reads(path: str | Path, min_score: int = 0, min_hitlen: int = 0):
    """The one place that decides what a Centrifuge / Centrifuger read is. Yields (read ID, status, taxIDs).

    Per-read output (header line optional): readID seqID taxID score 2ndBestScore hitLength queryLength numMatches.
    A read may have several lines (one per reported assignment, `-k` > 1); the tools write them one after the
    other, and consecutive lines with the same read ID are taken as one read. A read ID that reappears after
    other reads (a concatenated or re-sorted file) is an error, whatever its status: otherwise one read could be
    counted as classified from one block and extracted as unclassified from another. That error is raised after
    the last read is yielded (a second pass checks the IDs a Bloom filter flagged), so consume the whole stream.

    A line is an accepted assignment when seqID is not 'unclassified', taxID is not 0, score >= min_score and
    hitLength >= min_hitlen: the rule of `centrifuger-quant --min-score/--min-length`.
    status 2  classified: at least one accepted line; taxIDs = the taxIDs of the accepted lines, in file order
    status 1  low score:  assignments, but none accepted
    status 0  unclassified: no assignment
    `extract` (which reads to write) and `taxa-table --per-read` (which reads to count) both use this function,
    so a read is always on exactly one side.
    """
    yield from _iter_centrifuge(path, min_score, min_hitlen, with_stats=False)


def centrifuge_read_hits(path: str | Path, min_score: int = 0, min_hitlen: int = 0, *, longest_hit: bool = False):
    """Like `centrifuge_reads`, yielding `(read ID, status, taxIDs, stats)` where `stats` maps each accepted
    taxID to its best `(score, hitLength)` when 6+ columns are present (`{}` on 3-column synthetic inputs).
    For contig coverage, longest_hit selects the longest hit meeting both thresholds for that taxID."""
    yield from _iter_centrifuge(path, min_score, min_hitlen, with_stats=True, longest_hit=longest_hit)


def parse_centrifuge(path: str | Path, min_score: int = 0, min_hitlen: int = 0, ids: bool = True) -> Parsed:
    """Reads to extract from Centrifuge / Centrifuger per-read output: those without an accepted assignment
    (see `centrifuge_reads`). Low-score and unclassified reads are both extracted, so no read is lost between
    quantification and this pipeline."""
    if _fits_helper(min_score, min_hitlen):
        need = 6 if (min_score or min_hitlen) else 3
        parsed = _native_parse(path, ["centrifuge", "--min-score", str(min_score), "--min-hitlen", str(min_hitlen)], {
            "centrifuge-columns": (ValueError, lambda line: f"{path}: not Centrifuge per-read output with {need} or "
                                                            f"more columns (line: {line[:80]!r})"),
            "centrifuge-blocks": (ValueError, lambda rid: f"{path}: read {rid!r} occurs in separate blocks; the "
                                  "lines of a read must be consecutive and each read must occur once (was the file "
                                  "concatenated or sorted?)"),
        }, ids)
        if parsed is not None:
            return parsed
    unclassified, total, n_unclassified, low = set() if ids else None, 0, 0, 0
    ids_sum = IdChecksum()
    for rid, status, _ in centrifuge_reads(path, min_score, min_hitlen):     # refuses reopened read IDs
        total += 1
        ids_sum.add(rid)
        if status < 2:
            if ids:
                unclassified.add(rid)
            n_unclassified += 1
            low += status == 1
    return Parsed(unclassified, total, total - n_unclassified, low, ids_sum.value)


def parse_classifier(path: str | Path, classifier: str, min_score: int = 0, min_hitlen: int = 0,
                     ids: bool = True) -> Parsed:
    """Reads to extract and read counts of one classifier output; ids=False only counts (no ID set)."""
    if classifier == "kraken2":
        if min_score or min_hitlen:
            raise ValueError("--min-score / --min-hitlen apply to Centrifuge and Centrifuger per-read output only; "
                             "Kraken2 output has no score or hit-length column (use Kraken2 --confidence when classifying)")
        return parse_kraken2(path, ids)
    if classifier in ("centrifuge", "centrifuger"):
        return parse_centrifuge(path, min_score, min_hitlen, ids)
    raise ValueError(f"unknown classifier {classifier!r}")


def check_output_is_not_an_input(dst: str | Path, inputs) -> None:
    """Refuse an output that is, or links to, one of the inputs (see io_utils.refuse_overlap). Commands also run
    the same check over all outputs and all inputs of all samples before they write anything."""
    refuse_overlap([dst], inputs, "extract")


def _records(path: str | Path):
    """Yield (normalised read ID, the four FASTQ lines) of every record."""
    with open_text(path) as fi:
        while True:
            head = fi.readline()
            if not head:
                return
            seq, plus, qual = fi.readline(), fi.readline(), fi.readline()
            if not qual or not head.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"{path}: truncated or malformed FASTQ record at {head.strip()!r}")
            yield normalise_read_id(head), head + seq + plus + qual


def _check_counts(where: str, n_records: int, total: int | None, keep: set | None, ids_sum: tuple | None,
                  fastq_sum: IdChecksum) -> None:
    """The FASTQ must hold exactly the reads the classifier saw (count and an order-independent checksum of the
    read IDs, so no set of every ID is kept, #125), and every read to extract (`keep`, consumed while writing)
    must have been found."""
    if total is None:
        return
    if n_records != total:
        raise ValueError(f"{where}: {n_records} FASTQ records, but the classifier output has {total} reads; the "
                         "FASTQ must hold exactly the reads the classifier saw (are the reads and the classifier "
                         "output from the same run?)")
    if ids_sum is not None and fastq_sum.value != tuple(ids_sum):
        raise ValueError(f"{where}: the FASTQ read IDs are not the reads of the classifier output (same number, "
                         "but some are missing and others occur twice); are the reads and the classifier output from the same run?")
    if keep:
        example = ", ".join(sorted(islice(keep, 3)))
        raise ValueError(f"{where}: {len(keep)} reads to extract are not in the FASTQ, or one of its reads occurs "
                         f"twice (e.g. {example}); are the reads and the classifier output from the same run?")


def filter_fastq(src: str | Path, dst: str | Path, keep: set[str] | None, total: int | None = None,
                 ids_sum: tuple | None = None) -> int:
    """Copy FASTQ records whose normalised ID is in `keep` (all when keep is None) to `dst`, staged and renamed.
    With `total` (the classifier's read count) and `ids_sum` (Parsed.ids_sum) the FASTQ must hold exactly the
    classifier's reads and every read of `keep` once; `keep` is then consumed (emptied)."""
    dst = Path(dst)
    check_output_is_not_an_input(dst, [src])
    n_rec = n = 0
    fastq_sum = IdChecksum()
    with staged(dst) as tmp, open_text(tmp, "wt") as fo:
        for rid, rec in _records(src):
            n_rec += 1
            if total is not None:
                fastq_sum.add(rid)
            if keep is None or rid in keep:
                fo.write(rec)
                n += 1
                if total is not None:
                    keep.discard(rid)
        _check_counts(str(src), n_rec, total, keep, ids_sum, fastq_sum)
    return n


def filter_fastq_pair(r1: str | Path, r2: str | Path, o1: str | Path, o2: str | Path, keep: set[str] | None,
                      total: int | None = None, ids_sum: tuple | None = None) -> int:
    """Paired version of `filter_fastq`: both files are read in step, and the normalised read IDs (without /1, /2
    and comments) must agree record by record, so the mates written stay pairs. Used with keep=None (all reads)
    for samples without classifier output, so their mates are checked too."""
    o1, o2 = Path(o1), Path(o2)
    for o in (o1, o2):
        check_output_is_not_an_input(o, [r1, r2])
    n_rec = n = 0
    fastq_sum = IdChecksum()
    with staged(o1) as t1, staged(o2) as t2, open_text(t1, "wt") as f1, open_text(t2, "wt") as f2:
        it1, it2 = _records(r1), _records(r2)
        while True:
            a, b = next(it1, None), next(it2, None)
            if a is None and b is None:
                break
            if a is None or b is None:
                raise ValueError(f"{r1} and {r2} hold different numbers of records: the mate files are not in sync")
            n_rec += 1
            if a[0] != b[0]:
                raise ValueError(f"mate files out of sync at record {n_rec}: {a[0]!r} in {Path(r1).name} but {b[0]!r} "
                                 f"in {Path(r2).name}; the two files must list the same reads in the same order")
            if total is not None:
                fastq_sum.add(a[0])
            if keep is None or a[0] in keep:
                f1.write(a[1])
                f2.write(b[1])
                n += 1
                if total is not None:
                    keep.discard(a[0])
        _check_counts(str(r1), n_rec, total, keep, ids_sum, fastq_sum)
    return n


def copy_reads(src: str | Path, dst: str | Path) -> None:
    """All reads of a single-end input (classifier 'none'): a real gzip copy, never a link, staged and renamed."""
    import gzip
    import shutil
    dst = Path(dst)
    check_output_is_not_an_input(dst, [src])
    with staged(dst) as tmp:
        if str(src).endswith(".gz"):
            shutil.copyfile(src, tmp)
        else:
            with open(src, "rb") as fi, gzip.open(tmp, "wb", compresslevel=1) as fo:
                shutil.copyfileobj(fi, fo)
