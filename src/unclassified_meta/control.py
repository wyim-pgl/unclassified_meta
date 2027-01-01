"""Reversed-read negative control for read classifiers (Centrifuge, Centrifuger; Kraken2 in part).

A read whose sequence is reversed (NOT reverse-complemented) keeps its length and base composition but matches
no real genome, so every classification of such a read is a chance hit. Classifying control reads with the same
index and options as the real reads shows which --min-score / --min-hitlen keeps chance hits rare.

  control-reads    writes the control FASTQ files (IDs prefixed CTRL_)
  (the user runs the classifier on them, alone or together with the real reads)
  control-summary  reads the per-read output and reports the chance-hit rate over a grid of thresholds

Origin: the reversed-read control and the score calibration are ideas contributed by Eli Holschbach.
"""
from __future__ import annotations

import argparse
import logging
import random
import shutil
import subprocess
from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import pandas as pd

from . import native
from .config import Sample
from .io_utils import RepeatedIds, normalise_read_id, open_text, refuse_overlap, staged
from .runner import StepError

log = logging.getLogger("unclassified_meta")
PREFIX = "CTRL_"
SCORE_GRID = (0, 16, 25, 36, 49, 64, 81, 100, 150, 200, 300)
HITLEN_GRID = (0,)
HITLEN_AUTO_GRID = (0, 18, 20, 22, 24, 25, 26, 27, 28, 29, 30, 32, 35, 40)
# shortcut: a fixed 64 MiB filter (as classify_audit) gets many false positives above ~200M reads per file, which only
# grows the exact second-pass set; size it by read count if such files become common.
_BLOOM_BYTES = 1 << 26
NATIVE_GRID_FORMAT = "um-fragments control-grid 1"      # first output line of the helper; must match control.rs


def parse_min_hitlen_arg(val: str | int) -> int | str:
    """Argparse type helper accepting 'auto' (case-insensitive) or an integer."""
    if isinstance(val, int) and not isinstance(val, bool):
        return val
    s = str(val).strip()
    if s.lower() == "auto":
        return "auto"
    try:
        return int(s)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"invalid --min-hitlen value {val!r}: expected an integer >= 0 or 'auto'"
        ) from None


def _records(stream):
    while True:
        head = stream.readline()
        if not head:
            return
        seq, plus, qual = stream.readline(), stream.readline(), stream.readline()
        if not qual:
            raise ValueError(f"truncated FASTQ record at {head.strip()!r}")
        yield head.rstrip("\n"), seq.rstrip("\n"), qual.rstrip("\n")


def reverse_fastq(src: str | Path, dst: str | Path, n_reads: int | None, seed: int, prefix: str = PREFIX) -> int:
    """Write reversed copies of `n_reads` reads sampled from `src` (all reads when n_reads is None). The sampler
    is waited for and checked INSIDE the staging context: a failed or truncated sampling raises before the
    rename, so the previous output (if any) stays and no partial file is published."""
    refuse_overlap([dst], [src], "control-reads")
    if n_reads and shutil.which("seqtk") is None:
        raise StepError("seqtk not on PATH (activate the environment), or use --n-reads all")
    n = 0
    with staged(dst) as tmp, open_text(tmp, "wt") as fo:
        if n_reads:
            proc = subprocess.Popen(["seqtk", "sample", "-s", str(seed), str(src), str(n_reads)],
                                    stdout=subprocess.PIPE, text=True)
            stream = proc.stdout
        else:
            proc, stream = None, open_text(src)
        try:
            for head, seq, qual in _records(stream):
                fo.write(f"@{prefix}{head[1:]}\n{seq[::-1]}\n+\n{qual[::-1]}\n")
                n += 1
        finally:
            if proc is None:
                stream.close()
        if proc is not None and proc.wait() != 0:
            raise StepError(f"seqtk sample failed on {src}")
    return n


def make_controls(samples: list[Sample], outdir: str | Path, n_reads: int | None = 100_000, seed: int = 11,
                  prefix: str = PREFIX) -> pd.DataFrame:
    """Control FASTQ(s) per sample in <outdir>/control_reads/ and a sample sheet for the classifier run."""
    outdir = Path(outdir)
    d = outdir / "control_reads"
    # before anything is written: no control file may be (or link to) any sample's input
    fastq_outs: list[Path] = []
    for s in samples:
        fastq_outs += ([d / f"{s.name}_ctrl_R1.fastq.gz", d / f"{s.name}_ctrl_R2.fastq.gz"]
                       if s.paired else [d / f"{s.name}_ctrl.fastq.gz"])
    outs = [outdir / "control_samples.tsv", *fastq_outs]
    refuse_overlap(outs, [f for s in samples for f in (s.r1, s.r2)], "control-reads")
    from . import manifest
    manifest.verify_consumed([f for s in samples for f in (s.r1, s.r2)], "reads")
    prev = manifest.previous_artifacts(d)
    manifest.begin(d, "control-reads")
    rows = []
    for s in samples:
        if s.paired:
            o1, o2 = d / f"{s.name}_ctrl_R1.fastq.gz", d / f"{s.name}_ctrl_R2.fastq.gz"
            n1 = reverse_fastq(s.r1, o1, n_reads, seed, prefix)
            n2 = reverse_fastq(s.r2, o2, n_reads, seed, prefix)     # same seed keeps the mates paired
            if n1 != n2:
                raise ValueError(f"{s.name}: {n1} mate-1 and {n2} mate-2 control reads; are R1/R2 in the same order?")
        else:
            o1, o2 = d / f"{s.name}_ctrl.fastq.gz", None
            n1 = reverse_fastq(s.r1, o1, n_reads, seed, prefix)
        log.info("control reads: %s, %d %s", s.name, n1, "pairs" if s.paired else "reads")
        rows.append({"sample": f"{s.name}_ctrl", "r1": str(o1.resolve()), "r2": str(o2.resolve()) if o2 else ".",
                     "control_reads": n1})
    df = pd.DataFrame(rows)
    with staged(outdir / "control_samples.tsv") as tmp:
        df.to_csv(tmp, sep="\t", index=False)
    keep = [*(o.name for o in fastq_outs), "../control_samples.tsv"]
    prev_fastqs = {k for k in prev if Path(k).name == k and k.endswith(".fastq.gz")}
    manifest.remove_stale(d, prev, keep, allowed_names=prev_fastqs)
    manifest.seal(d, keep, {
        "step": "control-reads",
        "samples": [s.name for s in samples],
        "n_reads": n_reads,
        "seed": seed,
        "prefix": prefix,
    })
    return df


def read_real_reports(reports_tsv: str | Path) -> list[Path]:
    """Read a `sample, report` TSV (with optional `cohort` column) and verify consumed paths."""
    from . import manifest
    sheet = Path(reports_tsv)
    manifest.verify_consumed([sheet], "real report sheet")
    df = pd.read_csv(sheet, sep="\t", dtype=str, keep_default_na=False)
    if "report" not in df.columns:
        raise ValueError(f"{sheet}: expected a 'report' column")
    paths: list[Path] = []
    for raw in df["report"]:
        v = str(raw).strip()
        if not v:
            continue
        p = Path(v)
        paths.append(p if p.is_absolute() else (sheet.parent / p))
    if not paths:
        raise ValueError(f"{sheet}: lists no report files")
    manifest.verify_consumed(paths, "real classifier reports")
    return paths


class _Grid:
    """Counts of reads that stay classified at every (min_hitlen, min_score) cell."""

    def __init__(self, scores, hitlens):
        self.scores, self.hitlens = sorted(set(scores)), sorted(set(hitlens))
        self.cell = [[0] * (len(self.scores) + 1) for _ in self.hitlens]
        self.n = 0          # reads in the file (the depth weight)
        self.sampled = 0    # reads added (the rate denominator); smaller than n only after subsampling

    def add(self, hits: list) -> None:
        """hits = [(score, hitlen), ...] of one read (empty = no assignment)."""
        self.n += 1
        self.sampled += 1
        if not hits:
            return
        # top[k]: best score among hits that pass exactly the first k hit-length cutoffs (one pass over the hits)
        top = [None] * (len(self.hitlens) + 1)
        for s, hl in hits:
            k = bisect_right(self.hitlens, hl)
            if top[k] is None or s > top[k]:
                top[k] = s
        best = None
        for i in range(len(self.hitlens) - 1, -1, -1):      # best at cutoff i = max of top[i+1:]
            t = top[i + 1]
            if t is not None and (best is None or t > best):
                best = t
            if best is not None:
                self.cell[i][bisect_right(self.scores, best)] += 1      # classified for every score <= best

    def classified(self, i: int, j: int) -> int:
        return sum(self.cell[i][j + 1:])

    @classmethod
    def total(cls, grids: list, scores, hitlens) -> "_Grid":
        """The grid of all reads added to `grids`: n counts the reads added (a subsample's, not its file's)."""
        out = cls(scores, hitlens)
        for g in grids:
            out.n += g.sampled
            out.sampled += g.sampled
            for row, add in zip(out.cell, g.cell):
                row[:] = map(sum, zip(row, add))
        return out


class _Seen(RepeatedIds):
    """Read IDs seen in one file, in fixed memory (io_utils.RepeatedIds, shared with extract and classify-audit)."""

    def __init__(self):
        super().__init__(_BLOOM_BYTES)

    def check(self, path, rids) -> None:
        """Second pass: raise when a suspect read ID really occurs twice in `rids` (the file's read IDs again)."""
        rid = self.first_repeat(rids)
        if rid is not None:
            raise ValueError(_blocks_message(path, rid))


def _blocks_message(path, rid: str) -> str:
    return (f"{path}: read {rid} occurs in separated blocks; the per-read "
            "output must keep the lines of a read together and each read once")


def _read_hits(path: str | Path, classifier: str):
    """Yield (read ID, [(score, hitLength), ...]) per read; consecutive lines of one read are grouped."""
    current, hits = None, []
    with open_text(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if classifier == "kraken2":
                if len(f) < 3 or f[0] not in ("C", "U"):
                    raise ValueError(f"{path}: not Kraken2 per-read output (line: {line[:80]!r})")
                yield normalise_read_id(f[1]), ([(0, 0)] if f[0] == "C" else [])
                continue
            if f[0] == "readID":
                continue
            if len(f) < 6:
                raise ValueError(f"{path}: Centrifuge(r) per-read output needs the score and hitLength columns "
                                 f"(line: {line[:80]!r})")
            rid = normalise_read_id(f[0])
            if rid != current:
                if current is not None:
                    yield current, hits
                current, hits = rid, []
            if f[1] != "unclassified" and f[2].strip() not in ("0", ""):
                hits.append((int(float(f[3])), int(float(f[5]))))
    if current is not None:
        yield current, hits


def _file_grids(job: tuple) -> tuple[_Grid, _Grid]:
    """(control grid, real grid) of one per-read file, with the file's duplicate-read check. Reads are control
    reads when `all_control` or their ID starts with `prefix` (None: no control reads, a separate real file).
    With `max_reads`, the real reads added are a seeded uniform subsample and n stays the file's read count."""
    path, classifier, scores, hitlens, prefix, all_control, max_reads, seed = job
    if max_reads is None and classifier != "kraken2":
        native_grids = _native_grids(path, scores, hitlens, prefix, all_control)
        if native_grids is not None:
            return native_grids
    seen = _Seen()      # control and real reads share it: whether a read is a control follows from its ID
    fc, fr = _Grid(scores, hitlens), _Grid(scores, hitlens)
    if max_reads is None:
        for rid, hits in _read_hits(path, classifier):
            seen.add(rid)
            (fc if all_control or (prefix is not None and rid.startswith(prefix)) else fr).add(hits)
    else:
        # Uniform random subsample (reservoir sampling, fixed seed) instead of the head of the file, which can
        # be biased by read order; fr.n stays the file's true read count so the depth weights are not changed.
        rng, sample, total = random.Random(seed), [], 0
        for rid, hits in _read_hits(path, classifier):
            seen.add(rid)
            if total < max_reads:
                sample.append(hits)
            else:
                k = rng.randrange(total + 1)
                if k < max_reads:
                    sample[k] = hits
            total += 1
        for hits in sample:
            fr.add(hits)
        fr.n = total
    seen.check(path, (rid for rid, _ in _read_hits(path, classifier)))
    return fc, fr


def _native_grids(path, scores, hitlens, prefix, all_control) -> tuple[_Grid, _Grid] | None:
    """`_file_grids` of a Centrifuge(r) file by `um-fragments control-grid`, or None when the helper is not used."""
    if not all(-2 ** 63 <= v < 2 ** 63 for v in (*scores, *hitlens)):
        return None
    exe = native.find("um-fragments")
    if exe is None:
        return None
    with open_text(path) as fh:
        if not native.utf8_strict(fh):
            return None
    fc, fr = _Grid(scores, hitlens), _Grid(scores, hitlens)
    cmd = [str(exe), "control-grid", "--scores", ",".join(map(str, fc.scores)),
           "--hitlens", ",".join(map(str, fc.hitlens))]
    cmd += ["--all-control"] if all_control else []
    cmd += ["--prefix", prefix] if prefix is not None else []
    proc = subprocess.run([*cmd, "--", str(path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    rebuild = f"rebuild the helper (native/) or rerun with {native.ENV_SWITCH}=0"
    if proc.returncode == 2:
        raise StepError(f"{exe} has no control-grid command (an older build); {rebuild}\n"
                        f"{proc.stderr.decode('utf-8', 'replace')}")
    if proc.returncode != 0:
        native.raise_helper_error(exe, proc.returncode, proc.stderr, {
            "control-columns": (ValueError, lambda line: f"{path}: Centrifuge(r) per-read output needs the score "
                                                         f"and hitLength columns (line: {line[:80]!r})"),
            "centrifuge-blocks": (ValueError, lambda rid: _blocks_message(path, rid)),
        })
    out = proc.stdout.decode("utf-8").split("\n")
    width = len(fc.scores) + 1
    try:
        if out[0] != NATIVE_GRID_FORMAT or len(out) != 4 or out[3]:
            raise ValueError
        for grid, name, line in ((fc, "control", out[1]), (fr, "real", out[2])):
            f = line.split("\t")
            if f[0] != name or len(f) != 2 + width * len(fc.hitlens):
                raise ValueError
            grid.n = grid.sampled = int(f[1])
            values = list(map(int, f[2:]))
            grid.cell = [values[i * width:(i + 1) * width] for i in range(len(fc.hitlens))]
    except ValueError:
        raise StepError(f"{exe} control-grid wrote unexpected output for {path} (expected {NATIVE_GRID_FORMAT!r} "
                        f"output); {rebuild}") from None
    return fc, fr


def _sample_stem(path: Path, *, is_ctrl: bool) -> str:
    name = path.name
    if name.endswith(".gz"):
        name = name[:-3]
    for ext in (
        ".centrifuger.tsv", ".centrifuge.tsv", ".cfr.tsv",
        ".centrifuger.out", ".centrifuge.out", ".kraken2.out", ".kraken.out",
        ".centrifuger", ".centrifuge", ".kraken2", ".kraken", ".k2", ".cfr", ".tsv", ".out",
    ):
        if name.endswith(ext) and len(name) > len(ext):
            name = name[:-len(ext)]
            break
    if is_ctrl:
        for suf in ("_ctrl", "-ctrl", ".ctrl"):
            if name.endswith(suf) and len(name) > len(suf):
                return name[:-len(suf)]
        for pre in ("ctrl_", "ctrl-", "ctrl."):
            if name.startswith(pre) and len(name) > len(pre):
                return name[len(pre):]
    else:
        for pre in ("real_", "real-", "real."):
            if name.startswith(pre) and len(name) > len(pre):
                return name[len(pre):]
        for suf in ("_real", "-real", ".real"):
            if name.endswith(suf) and len(name) > len(suf):
                return name[:-len(suf)]
    return name


def _to_fraction(val) -> Fraction:
    if isinstance(val, Fraction):
        return val
    return Fraction(str(val).strip())


def verify_control_summary_path(control_summary: str | Path) -> Path:
    """Resolve a control-summary folder or TSV path and verify its manifest seal."""
    from . import manifest
    p = Path(control_summary)
    if p.is_dir():
        tsv = p / "control_summary.tsv"
        if not tsv.is_file():
            raise FileNotFoundError(f"control summary not found: {tsv}")
        manifest.verify(p, required=["control_summary.tsv"], what="control-summary outputs")
        return tsv
    tsv = p
    if not tsv.is_file():
        raise FileNotFoundError(f"control summary not found: {tsv}")
    manifest.verify_consumed([tsv], "control_summary.tsv")
    if manifest.is_generated(tsv.parent):
        manifest.verify(tsv.parent, required=[tsv.name], what="control-summary outputs")
    return tsv


def summarise(per_read: list, outdir: str | Path, classifier: str = "centrifuger", scores=SCORE_GRID,
              hitlens=HITLEN_GRID, target_pct: float = 1.0, prefix: str = PREFIX, all_control: bool = False,
              real_per_read: list | None = None, max_real_reads_per_file: int | None = None,
              target_fdr_pct: float = 1.0, seed: int = 11, threads: int = 1) -> pd.DataFrame:
    """Chance-hit rate of the control reads (and the classified share of real reads, if present) per threshold."""
    if classifier not in ("kraken2", "centrifuge", "centrifuger"):
        raise ValueError(f"unknown classifier {classifier!r}")
    if classifier == "kraken2":
        scores, hitlens = (0,), (0,)        # Kraken2 output has no score or hit length: one cell
    if any(v < 0 for v in (*scores, *hitlens)) or not (0 <= target_pct <= 100) or not (0 <= target_fdr_pct <= 100):
        raise ValueError("thresholds must be 0 or larger and --target-pct / --target-fdr-pct between 0 and 100")
    if max_real_reads_per_file is not None and max_real_reads_per_file < 1:
        raise ValueError("--max-real-reads-per-file must be at least 1")
    from . import manifest
    outdir = Path(outdir)
    ctrl_paths = [Path(p) for p in per_read]
    extra_real = [Path(p) for p in (real_per_read or [])]
    in_paths = ctrl_paths + extra_real
    out_files = [outdir / "control_summary.tsv", outdir / "control_summary.png", outdir / "control_summary.pdf"]
    refuse_overlap(out_files, in_paths, "control-summary")
    manifest.verify_consumed(in_paths, "per-read classifier outputs")

    jobs = [(p, classifier, scores, hitlens, prefix, all_control, None, seed) for p in ctrl_paths]
    jobs += [(p, classifier, scores, hitlens, None, False, max_real_reads_per_file, seed) for p in extra_real]
    if threads > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(max_workers=min(threads, len(jobs))) as pool:
            grids = list(pool.map(_file_grids, jobs))       # map keeps the file order: the output is deterministic
    else:
        grids = [_file_grids(job) for job in jobs]
    per_file_ctrl = [fc for fc, _ in grids[:len(ctrl_paths)]]
    per_file_real = [fr for _, fr in grids[:len(ctrl_paths)]]
    extra_real_grids = [er for _, er in grids[len(ctrl_paths):]]
    ctrl = _Grid.total(per_file_ctrl, scores, hitlens)
    real = _Grid.total([*per_file_real, *extra_real_grids], scores, hitlens)

    if ctrl.n == 0:
        raise ValueError(f"no control reads found (read IDs starting with {prefix!r}). Classify the files made by "
                         "`control-reads`, or pass --all-control when every read in the file is a control read.")

    paired_grids: list[tuple[_Grid, _Grid]] | None = None
    if extra_real_grids and len(per_file_ctrl) == len(extra_real_grids) >= 2 and all(g.n == 0 for g in per_file_real):
        c_stems = [_sample_stem(p, is_ctrl=True) for p in ctrl_paths]
        r_stems = [_sample_stem(p, is_ctrl=False) for p in extra_real]
        # Pair files only by sample stem. Pairing by list order made the rate depend on the input order (#122), so
        # files whose stems do not match one to one use the pooled control rate, which is order independent.
        if len(set(c_stems)) == len(c_stems) and set(c_stems) == set(r_stems):
            r_by_stem = dict(zip(r_stems, extra_real_grids))
            cand_pairs = [(fc, r_by_stem[st]) for fc, st in zip(per_file_ctrl, c_stems)]
            if real.n > 0 and all(fc.n > 0 for fc, fr in cand_pairs if fr.n > 0):
                paired_grids = cand_pairs
        else:
            log.warning("control-summary: control and real file names do not pair one to one by sample (%s vs %s); "
                        "using the pooled control rate", sorted(c_stems), sorted(r_stems))
    elif not extra_real_grids and len(per_file_ctrl) >= 2:
        cand_pairs = list(zip(per_file_ctrl, per_file_real))
        if real.n > 0 and all(fc.n > 0 for fc, fr in cand_pairs if fr.n > 0):
            paired_grids = cand_pairs

    has_unequal_weights = bool(
        paired_grids is not None
        and len({Fraction(fr.n, fc.n) for fc, fr in paired_grids if fr.n > 0}) > 1
    )

    subsampled = any(g.sampled < g.n for g in extra_real_grids)
    real_grids = [g for g in (*per_file_real, *extra_real_grids) if g.n > 0]
    real_total = sum(g.n for g in real_grids)
    target_pct_frac = _to_fraction(target_pct)
    target_fdr_frac = _to_fraction(target_fdr_pct)

    rows = []
    exact_rank_keys: list[tuple] = []
    for i, h in enumerate(ctrl.hitlens):
        for j, sc in enumerate(ctrl.scores):
            if paired_grids is not None:
                c_pct_frac = Fraction(100, sum(fr.n for _, fr in paired_grids)) * sum(
                    Fraction(fr.n * fc.classified(i, j), fc.n)
                    for fc, fr in paired_grids
                    if fr.n > 0
                )
            else:
                c_pct_frac = Fraction(100 * ctrl.classified(i, j), ctrl.n)
            c_float = float(c_pct_frac)
            row: dict = {
                "min_hitlen": h,
                "min_score": sc,
                "control_reads": ctrl.n,
                "control_classified": ctrl.classified(i, j),
                "control_classified_pct": round(c_float, 4),
            }
            if has_unequal_weights:
                row["control_pct_exact"] = f"{c_pct_frac.numerator}/{c_pct_frac.denominator}"
            if real.n:
                if subsampled:      # per-file subsample rates weighted by each file's true read count
                    r_pct_frac = Fraction(100, real_total) * sum(
                        Fraction(g.n * g.classified(i, j), g.sampled) for g in real_grids)
                    row["real_pct_exact"] = f"{r_pct_frac.numerator}/{r_pct_frac.denominator}"
                else:
                    r_pct_frac = Fraction(100 * real.classified(i, j), real.n)
                beyond_frac = (
                    (100 * (r_pct_frac - c_pct_frac) / (100 - c_pct_frac))
                    if c_pct_frac < 100
                    else Fraction(0)
                )
                fdr_upper_frac = (
                    (100 * c_pct_frac / r_pct_frac)
                    if r_pct_frac > 0
                    else (Fraction(0) if c_pct_frac == 0 else Fraction(100))
                )
                pi0_frac = (
                    min(Fraction(1), max(Fraction(0), (100 - r_pct_frac) / (100 - c_pct_frac)))
                    if c_pct_frac < 100
                    else Fraction(1)
                )
                fdr_est_frac = (pi0_frac * fdr_upper_frac) if r_pct_frac > 0 else fdr_upper_frac
                row.update({
                    "real_reads": real.n,
                    "real_classified": real.classified(i, j),
                    "real_classified_pct": round(float(r_pct_frac), 4),
                    # share of real reads classified beyond chance: (R - C) / (1 - C)
                    "real_beyond_chance_pct": round(float(beyond_frac), 4),
                    "empirical_fdr_upper_pct": round(float(fdr_upper_frac), 4),
                    "empirical_fdr_pct": round(float(fdr_est_frac), 4),
                })
                row["meets_target"] = bool(
                    (c_pct_frac <= target_pct_frac)
                    and (r_pct_frac > 0)
                    and (fdr_upper_frac <= target_fdr_frac)
                )
                exact_rank_keys.append((-beyond_frac, c_pct_frac, sc, h))
            else:
                row["meets_target"] = bool(c_pct_frac <= target_pct_frac)
                exact_rank_keys.append((sc, h))
            rows.append(row)
    df = pd.DataFrame(rows)
    df["recommended"] = False
    ok_indices = [idx for idx, r in enumerate(rows) if r["meets_target"]]
    if ok_indices:
        best = min(ok_indices, key=lambda idx: exact_rank_keys[idx])
        df.loc[best, "recommended"] = True
    prev = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "control-summary")
    with staged(outdir / "control_summary.tsv") as tmp:
        df.to_csv(tmp, sep="\t", index=False)
    _plot(df, outdir, target_pct, classifier)
    keep = ["control_summary.tsv", "control_summary.png", "control_summary.pdf"]
    manifest.remove_stale(outdir, prev, keep, allowed_names=set(keep))
    manifest.seal(outdir, keep, {
        "step": "control-summary",
        "classifier": classifier,
        "target_pct": target_pct,
        "target_fdr_pct": target_fdr_pct,
        "control_reads": ctrl.n,
        "real_reads": real.n,
        "real_reads_total": real_total,
        "max_real_reads_per_file": max_real_reads_per_file,
        "seed": seed,
    })
    return df


def _row_control_pct_fraction(row: pd.Series, cols: set[str]) -> Fraction:
    if "control_pct_exact" in cols and pd.notna(row["control_pct_exact"]):
        s = str(row["control_pct_exact"]).strip()
        if s:
            return Fraction(s)
    if {"control_classified", "control_reads"} <= cols and pd.notna(row["control_reads"]):
        n_ctrl = int(row["control_reads"])
        if n_ctrl > 0:
            cand = Fraction(100 * int(row["control_classified"]), n_ctrl)
            if abs(float(cand) - float(row["control_classified_pct"])) <= 1e-3:
                return cand
    return _to_fraction(row["control_classified_pct"])


def _row_real_pct_fraction(row: pd.Series, cols: set[str]) -> Fraction:
    if "real_pct_exact" in cols and pd.notna(row["real_pct_exact"]):
        s = str(row["real_pct_exact"]).strip()
        if s:
            return Fraction(s)
    if {"real_classified", "real_reads"} <= cols and pd.notna(row["real_reads"]):
        n_real = int(row["real_reads"])
        if n_real > 0:
            cand = Fraction(100 * int(row["real_classified"]), n_real)
            if abs(float(cand) - float(row["real_classified_pct"])) <= 1e-3:
                return cand
    return _to_fraction(row["real_classified_pct"])


def resolve_auto_thresholds(
    control_summary: str | Path,
    *,
    target_pct: float = 1.0,
    target_fdr_pct: float = 1.0,
    fixed_min_score: int | None = None,
) -> dict:
    """Resolve optimal (min_hitlen, min_score) from a sealed control-summary folder or control_summary.tsv."""
    if not (0 <= target_pct <= 100) or not (0 <= target_fdr_pct <= 100):
        raise ValueError("target_pct and target_fdr_pct must lie between 0 and 100")
    if fixed_min_score is not None and int(fixed_min_score) < 0:
        raise ValueError("--min-score must be 0 or larger")

    from . import manifest
    tsv = verify_control_summary_path(control_summary)
    sha = manifest.sha256(tsv)
    df = pd.read_csv(tsv, sep="\t")
    required_cols = {"min_hitlen", "min_score", "control_classified_pct"}
    if not required_cols <= set(df.columns) or df.empty:
        raise ValueError(f"{tsv}: expected non-empty table with columns {sorted(required_cols)}")

    work = df.copy().reset_index(drop=True)
    work["min_hitlen"] = work["min_hitlen"].astype(int)
    work["min_score"] = work["min_score"].astype(int)
    work["control_classified_pct"] = work["control_classified_pct"].astype(float)

    if fixed_min_score is not None:
        fsc = int(fixed_min_score)
        work = work[work["min_score"] == fsc].copy().reset_index(drop=True)
        if work.empty:
            avail = sorted(df["min_score"].astype(int).unique().tolist())
            raise ValueError(f"{tsv}: min_score={fsc} is absent from control_summary.tsv grid (available: {avail})")

    cols = set(work.columns)
    target_pct_frac = _to_fraction(target_pct)
    target_fdr_frac = _to_fraction(target_fdr_pct)
    c_fracs = [_row_control_pct_fraction(r, cols) for _, r in work.iterrows()]

    has_real = "real_classified_pct" in cols and bool(work["real_classified_pct"].notna().any())
    if has_real:
        work["real_classified_pct"] = work["real_classified_pct"].astype(float)
        r_fracs = [_row_real_pct_fraction(r, cols) for _, r in work.iterrows()]
        # Decisions use exact values recomputed from the counts / exact fractions; a stored rounded column never
        # wins. Files with exact columns (current format) must agree with that recomputation; old files without
        # them are not checked, so they keep working.
        beyond_fracs: list[Fraction] = []
        fdr_fracs: list[Fraction] = []
        mismatches: list[str] = []
        for idx, (_, r) in enumerate(work.iterrows()):
            cf, rf = c_fracs[idx], r_fracs[idx]
            cand_beyond = (100 * (rf - cf) / (100 - cf)) if cf < 100 else Fraction(0)
            cand_fdr = (100 * cf / rf) if rf > 0 else (Fraction(0) if cf == 0 else Fraction(100))
            beyond_fracs.append(cand_beyond)
            fdr_fracs.append(cand_fdr)
            for col, exact in (("real_beyond_chance_pct", cand_beyond), ("empirical_fdr_upper_pct", cand_fdr)):
                if col in cols and pd.notna(r[col]) and abs(float(exact) - float(r[col])) > 1e-3:
                    mismatches.append(f"{int(r['min_hitlen'])}\t{int(r['min_score'])}\t{col}\t"
                                      f"{float(r[col]):.4f}\t{float(exact):.4f}")
        if mismatches and ({"control_pct_exact", "real_pct_exact"} & cols):
            raise ValueError(f"{tsv}: stored values differ from the exact recomputation by more than 1e-3; the "
                             "table is inconsistent (edited or corrupted). Rerun control-summary.\n"
                             "min_hitlen\tmin_score\tcolumn\tstored\texact\n" + "\n".join(mismatches))

        ok_indices = [
            idx for idx in range(len(work))
            if (c_fracs[idx] <= target_pct_frac)
            and (r_fracs[idx] > 0)
            and (fdr_fracs[idx] <= target_fdr_frac)
        ]
        if not ok_indices:
            min_c = float(min(c_fracs))
            pos_fdrs = [float(fdr_fracs[idx]) for idx in range(len(work)) if r_fracs[idx] > 0]
            min_fdr = min(pos_fdrs) if pos_fdrs else float("inf")
            raise ValueError(
                f"{tsv}: no threshold cell meets target_pct <= {target_pct}% and target_fdr_pct <= {target_fdr_pct}% "
                f"(minimum control_classified_pct={min_c:.4f}%, empirical_fdr_upper_pct={min_fdr:.4f}%)"
            )
        best_idx = min(
            ok_indices,
            key=lambda idx: (
                -beyond_fracs[idx],
                c_fracs[idx],
                int(work.loc[idx, "min_score"]),
                int(work.loc[idx, "min_hitlen"]),
            ),
        )
        winner = work.loc[best_idx]
        beyond_out = round(float(beyond_fracs[best_idx]), 4)
        fdr_out = round(float(fdr_fracs[best_idx]), 4)
        return {
            "min_hitlen": int(winner["min_hitlen"]),
            "min_score": int(winner["min_score"]),
            "control_summary_tsv": str(tsv.resolve()),
            "control_summary_sha256": sha,
            "control_classified_pct": float(winner["control_classified_pct"]),
            "real_classified_pct": float(winner["real_classified_pct"]),
            "real_beyond_chance_pct": beyond_out,
            "empirical_fdr_upper_pct": fdr_out,
            "target_pct": float(target_pct),
            "target_fdr_pct": float(target_fdr_pct),
        }

    ok_indices = [idx for idx in range(len(work)) if c_fracs[idx] <= target_pct_frac]
    if not ok_indices:
        min_c = float(min(c_fracs))
        raise ValueError(
            f"{tsv}: no threshold cell meets target_pct <= {target_pct}% "
            f"(minimum control_classified_pct={min_c:.4f}%)"
        )
    best_idx = min(
        ok_indices,
        key=lambda idx: (int(work.loc[idx, "min_score"]), int(work.loc[idx, "min_hitlen"])),
    )
    winner = work.loc[best_idx]
    return {
        "min_hitlen": int(winner["min_hitlen"]),
        "min_score": int(winner["min_score"]),
        "control_summary_tsv": str(tsv.resolve()),
        "control_summary_sha256": sha,
        "control_classified_pct": float(winner["control_classified_pct"]),
        "real_classified_pct": None,
        "real_beyond_chance_pct": None,
        "empirical_fdr_upper_pct": None,
        "target_pct": float(target_pct),
        "target_fdr_pct": float(target_fdr_pct),
    }


def log_calibration(cal: dict, label: str = "") -> None:
    """Emit a concise INFO log line describing auto-calibrated thresholds."""
    tag = f" [{label}]" if label else ""
    beyond = f"{cal['real_beyond_chance_pct']:.4f}%" if cal["real_beyond_chance_pct"] is not None else "NA"
    fdr = f"{cal['empirical_fdr_upper_pct']:.4f}%" if cal["empirical_fdr_upper_pct"] is not None else "NA"
    log.info(
        "auto-calibrated threshold%s from %s: --min-hitlen %d --min-score %d "
        "(control=%.4f%%, real_beyond_chance=%s, fdr_upper=%s)",
        tag,
        cal["control_summary_tsv"],
        cal["min_hitlen"],
        cal["min_score"],
        cal["control_classified_pct"],
        beyond,
        fdr,
    )


def resolve_cli_thresholds(
    min_hitlen: int | str | None,
    min_score: int | None,
    control_summary: str | Path | None = None,
    *,
    target_pct: float = 1.0,
    target_fdr_pct: float = 1.0,
    default_min_hitlen: int = 0,
    default_min_score: int = 0,
) -> tuple[int, int, dict | None]:
    """Resolve CLI (min_hitlen, min_score) where min_hitlen may be 'auto', an integer, or None."""
    if isinstance(min_hitlen, str) and min_hitlen.strip().lower() == "auto":
        if not control_summary:
            raise ValueError("--min-hitlen auto requires --control-summary DIR_OR_TSV")
        cal = resolve_auto_thresholds(
            control_summary,
            target_pct=target_pct,
            target_fdr_pct=target_fdr_pct,
            fixed_min_score=min_score,
        )
        return cal["min_hitlen"], cal["min_score"], cal
    eff_hitlen = default_min_hitlen if min_hitlen is None else int(min_hitlen)
    eff_score = default_min_score if min_score is None else int(min_score)
    return eff_hitlen, eff_score, None


def _plot(df: pd.DataFrame, outdir: Path, target_pct: float, classifier: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    has_real = "real_classified_pct" in df.columns
    fig, axes = plt.subplots(1, 2 if has_real else 1, figsize=(9 if has_real else 4.8, 3.6), squeeze=False)
    floor = 100 / max(int(df["control_reads"].iloc[0]), 1) / 2          # half a read: what 0 % is drawn as
    for h, g in df.groupby("min_hitlen"):
        g = g.sort_values("min_score")
        axes[0][0].plot(g["min_score"], g["control_classified_pct"].clip(lower=floor), marker="o", ms=3,
                        label=f"min hit length {h}")
        if has_real:
            axes[0][1].plot(g["min_score"], g["real_classified_pct"], marker="o", ms=3, label=f"min hit length {h}")
    axes[0][0].axhline(target_pct, color="grey", ls="--", lw=0.8)
    axes[0][0].set_yscale("log")
    axes[0][0].set_ylabel("control reads classified (%)\n= chance-hit rate")
    axes[0][0].set_title("Reversed control reads", fontsize=9)
    if has_real:
        axes[0][1].set_ylabel("real reads classified (%)")
        axes[0][1].set_title("Real reads", fontsize=9)
    for ax in axes[0]:
        ax.set_xlabel("minimum score" if classifier != "kraken2" else "Kraken2 (no score threshold)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0][0].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        with staged(outdir / f"control_summary.{ext}") as tmp:
            fig.savefig(tmp, dpi=200, format=ext)
    plt.close(fig)
