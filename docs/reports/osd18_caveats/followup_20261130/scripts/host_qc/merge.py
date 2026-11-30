import csv
import gzip
import json
import os
import sys
from collections import Counter
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

from unclassified_meta import manifest

CATEGORIES = ["human_only_strict","plant_only_strict","human_plant_shared","host_microbe_shared",
              "equivocal_host","no_host_alignment"]
TIER = ["none", "weak", "plausible", "strict_pair"]


def decision(human, plant, microbe):
    if human >= 2 and plant >= 2:
        return "human_plant_shared"
    if max(human, plant) >= 2 and microbe >= 2:
        return "host_microbe_shared"
    if human == 3:
        return "human_only_strict"
    if plant == 3:
        return "plant_only_strict"
    if max(human, plant) > 0:
        return "equivocal_host"
    return "no_host_alignment"


def main():
    sample, report, ledger_count, tmp, dest = sys.argv[1:]
    dest, tmp, expected = Path(dest), Path(tmp), int(ledger_count)
    with open(report, "rb") as f:
        if f.readline().split(b"\t")[0] != b"readID":
            raise ValueError("Unexpected classifier header")
        classifier_ids = {row.split(b"\t", 1)[0] for row in f}
    if len(classifier_ids) != expected:
        raise ValueError(f"{len(classifier_ids)} classifier IDs versus {expected} ledger pairs")
    counts = Counter()
    support = Counter()
    with ExitStack() as stack:
        inputs = [stack.enter_context((tmp / s).open("rb")) for s in ("human", "plant", "microbe")]
        writer = stack.enter_context(gzip.open(dest / "host_pairs.tsv.gz", "wt", compresslevel=3))
        writer.write("readID\tcategory\texclude\thuman\tplant\tmicrobe\n")
        for rows in zip_longest(*inputs):
            if None in rows:
                raise ValueError("Mapping pair count differs across references")
            entries = [row.rstrip(b"\n").split(b"\t") for row in rows]
            read_id = entries[0][0]
            if any(row[0] != read_id for row in entries):
                raise ValueError("Mapping ID order differs across references")
            classifier_ids.remove(read_id)
            h,p,m = (int(row[1]) for row in entries)
            category = decision(h,p,m)
            counts[category] += 1
            for label,t in zip(("human","plant","microbe"),(h,p,m)):
                support[(label,TIER[t])] += 1
            if category != "no_host_alignment":
                writer.write("\t".join((read_id.decode(), category, str(int(category in CATEGORIES[:2])),
                                       TIER[h], TIER[p], TIER[m])) + "\n")
    if classifier_ids or sum(counts.values()) != expected:
        raise ValueError("Unmatched classifier IDs or input totals")
    excluded = sum(counts[c] for c in CATEGORIES[:2])
    summary = dict(sample=sample, input_pairs=expected, **{c:counts[c] for c in CATEGORIES},
                   excluded_pairs=excluded, retained_pairs=expected-excluded)
    for label in ("human","plant","microbe"):
        for t in TIER:
            summary[f"{label}_{t}"]=support[(label,t)]
    with (dest / "summary.tsv").open("w",newline="") as f:
        table = csv.DictWriter(f, summary.keys(), delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerow(summary)
    manifest.seal(dest,["host_pairs.tsv.gz","summary.tsv","input.sha256","reference_manifests.sha256"],
                  {"step":"OSD18 DNA host-remapping QC", "minimap2":"2.28-r1209 -ax sr --secondary=no",
                   "job_id":os.environ["SLURM_JOB_ID"], "classifier_pairs_verified":expected})


if __name__ == "__main__":
    main()
