#!/usr/bin/env python3
"""Time the Python parsers against `um-fragments` on synthetic input and check that the results are equal.

    PYTHONPATH=src UNCLASSIFIED_META_NATIVE_DIR=<dir with um-fragments> \\
        python native/um-fragments/tests/bench.py WORKDIR [--reads 2000000]

WORKDIR receives the synthetic files (about 1 GB at the default size). The SAM functions are timed through
`fragments.run_bowtie2` with a stand-in `bowtie2` that writes a prepared SAM file, which is the route of
`panel-quant` and the read-back step. Prints one tab-separated row per function.
"""
from __future__ import annotations

import argparse
import os
import random
import stat
import sys
import time
from pathlib import Path

from unclassified_meta import extract, native
from unclassified_meta import fragments as fr

TAIL = "1\t42\t150M\t=\t200\t350\t" + "ACGT" * 37 + "AC\t" + "I" * 150 + "\tXN:i:0\tXM:i:0\tNM:i:0"


def write_inputs(work: Path, reads: int) -> dict[str, str]:
    rng = random.Random(1)
    refs = [f"contig|k141_{i}" for i in range(5000)] + [f"decoy|host:h|chr{i}" for i in range(20)]
    s2f = {r: (f"ns|{i % 600}|like" if r.startswith("contig") else "decoy_host:h") for i, r in enumerate(refs)}
    with open(work / "bench.sam", "w") as sam, open(work / "bench.kraken2", "w") as kraken, \
            open(work / "bench.centrifuge", "w") as cfr:
        cfr.write("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n")
        for i in range(reads):
            name = f"A01234:56:HXXXXXXX:1:{1101 + i % 500}:{rng.randrange(30000)}:{i}"
            if rng.random() < 0.2:
                sam.write(f"{name}\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tYT:Z:UP\n"
                          f"{name}\t141\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tYT:Z:UP\n")
            else:
                for mate_flag in (99, 147):
                    for k in range(rng.choice((1, 1, 1, 2))):
                        sam.write(f"{name}\t{mate_flag | (256 if k else 0)}\t{rng.choice(refs)}\t{TAIL}\t"
                                  f"AS:i:{rng.choice((0, 0, -3, -6))}\tYT:Z:CP\n")
            kraken.write(f"{rng.choice('CCU')}\t{name}\t{rng.randrange(3000)}\t150|150\t0:116 |:| 0:116\n")
            if rng.random() < 0.25:
                cfr.write(f"{name}\tunclassified\t0\t0\t0\t0\t300\t1\n")
            else:
                for _ in range(rng.choice((1, 1, 2))):
                    cfr.write(f"{name}\tNC_{rng.randrange(900)}\t{rng.randrange(1, 3000)}\t{rng.randrange(400)}\t0\t"
                              f"{rng.randrange(15, 151)}\t300\t1\n")
    return s2f


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--reads", type=int, default=2_000_000, help="fragments / reads to simulate")
    args = ap.parse_args()
    if native.find(fr.HELPER) is None:
        print("um-fragments is not built or is switched off", file=sys.stderr)
        return 1
    work = args.workdir
    (work / "bin").mkdir(parents=True, exist_ok=True)
    s2f = write_inputs(work, args.reads)
    fake = work / "bin" / "bowtie2"
    fake.write_text(f"#!/bin/sh\ncat '{work / 'bench.sam'}'\necho '{args.reads} reads; of these:' >&2\n")
    fake.chmod(fake.stat().st_mode | stat.S_IXUSR)
    os.environ["PATH"] = f"{work / 'bin'}{os.pathsep}{os.environ['PATH']}"

    def bowtie2(consume):
        return fr.run_bowtie2(work / "idx", work / "r1.fq", None, work / "bowtie2.log", 1, "", consume)["result"]

    def lines(name: str) -> int:
        with open(work / name, "rb") as fh:
            return sum(chunk.count(b"\n") for chunk in iter(lambda: fh.read(1 << 24), b""))

    jobs = [
        ("count_primary", "bench.sam", lambda: bowtie2(fr.count_primary)),
        ("count_classes", "bench.sam", lambda: bowtie2(lambda fh: fr.count_classes(fh, s2f))),
        ("parse_kraken2", "bench.kraken2", lambda: extract.parse_kraken2(work / "bench.kraken2")),
        ("parse_centrifuge", "bench.centrifuge", lambda: extract.parse_centrifuge(work / "bench.centrifuge")),
        ("parse_centrifuge 150/60", "bench.centrifuge", lambda: extract.parse_centrifuge(work / "bench.centrifuge", 150, 60)),
    ]
    print("function\tlines\tpython_s\thelper_s\tspeedup\tequal")
    ok = True
    for name, source, call in jobs:
        results, seconds = [], []
        for switch in ("0", "1"):
            os.environ[native.ENV_SWITCH] = switch
            t0 = time.perf_counter()
            results.append(call())
            seconds.append(time.perf_counter() - t0)
        equal = results[0] == results[1]
        ok &= equal
        print(f"{name}\t{lines(source)}\t{seconds[0]:.1f}\t{seconds[1]:.1f}\t{seconds[0] / seconds[1]:.1f}\t{equal}",
              flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
