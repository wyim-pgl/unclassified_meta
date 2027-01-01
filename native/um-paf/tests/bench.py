#!/usr/bin/env python3
"""Time um-paf against the Python parsers on a synthetic PAF and check that both give the same result.

  PYTHONPATH=src UNCLASSIFIED_META_NATIVE_DIR=<dir with um-paf> python native/um-paf/tests/bench.py WORKDIR [LINES]

Writes WORKDIR/bench.paf (LINES alignments, default 1,000,000, `minimap2 -c --cs` style, fixed seed) and prints
the best of three wall-clock times of each implementation, measured end to end from the caller's side
(the native time includes starting the helper and building the Python objects from its table)."""
import random
import subprocess
import sys
import time
from pathlib import Path

from unclassified_meta import classify, native
from unclassified_meta import strains


def synthetic(path: Path, lines: int) -> None:
    rng = random.Random(1)
    with open(path, "w") as out:
        for i in range(lines):
            qlen = rng.randint(500, 20000)
            qs = rng.randint(0, qlen - 200)
            qe = rng.randint(qs + 100, qlen)
            rs = rng.randint(0, 1_000_000)
            parts, span = [], 0
            for _ in range(rng.randint(1, 8)):
                n = rng.randint(5, 400)
                parts.append(f":{n}")
                span += n
                kind = rng.random()
                if kind < 0.6:
                    parts.append("*" + rng.choice("acgt") + rng.choice("acgt"))
                    span += 1
                elif kind < 0.8:
                    parts.append("+" + "".join(rng.choice("acgt") for _ in range(rng.randint(1, 6))))
                else:
                    k = rng.randint(1, 6)
                    parts.append("-" + "".join(rng.choice("acgt") for _ in range(k)))
                    span += k
            block = span + rng.randint(0, 6)
            out.write(f"contig_{i // 3}\t{qlen}\t{qs}\t{qe}\t{rng.choice('+-')}\tref_{rng.randint(0, 50)}\t2000000\t"
                      f"{rs}\t{rs + span}\t{rng.randint(block // 2, block)}\t{block}\t{rng.randint(0, 60)}\t"
                      f"NM:i:{rng.randint(0, 9)}\ttp:A:{'S' if rng.random() < 0.05 else 'P'}\t"
                      f"cs:Z:{''.join(parts)}\n")


def best_of(fn, repeats: int = 3):
    times, value = [], None
    for _ in range(repeats):
        t0 = time.perf_counter()
        value = fn()
        times.append(time.perf_counter() - t0)
    return min(times), value


def python_segments(paf: Path):
    with open(paf) as fh:
        return strains.parse_paf(fh)


def main() -> None:
    work = Path(sys.argv[1])
    lines = int(sys.argv[2]) if len(sys.argv) > 2 else 1_000_000
    if native.find("um-paf") is None:
        sys.exit("um-paf is not built or UNCLASSIFIED_META_NATIVE=0")
    work.mkdir(parents=True, exist_ok=True)
    paf = work / "bench.paf"
    synthetic(paf, lines)
    print(f"{paf}: {lines} lines, {paf.stat().st_size / 1e6:.0f} MB; {native.version('um-paf')}")
    for name, python, helper in (
            ("cover (classify.parse_paf_cover)", classify.parse_paf_cover_python, classify.parse_paf_cover),
            ("segments (strains.read_paf)", python_segments, strains.read_paf)):
        tp, want = best_of(lambda: python(paf))
        tn, got = best_of(lambda: helper(paf))
        same = got == want and repr(got) == repr(want)
        print(f"{name}: python {tp:.2f} s, um-paf {tn:.2f} s, {tp / tn:.1f}x, identical: {same}")
        if not same:
            sys.exit("results differ")
    for mode in ("cover", "segments"):
        t, _ = best_of(lambda: subprocess.run([str(native.find("um-paf")), mode, str(paf)], check=True,
                                               stdout=subprocess.DEVNULL))
        print(f"um-paf {mode} alone (table to /dev/null): {t:.2f} s")


if __name__ == "__main__":
    main()
