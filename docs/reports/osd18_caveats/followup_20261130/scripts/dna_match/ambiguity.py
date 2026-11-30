"""Audit eligible target-supporting fragments from the original Centrifuger report."""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from unclassified_meta.taxa import Taxonomy


TARGETS = {"5579": "Aureobasidium", "5884": "Paramecium"}
FILTERS = [(49, 0), (49, 25), (0, 25)]


def write_tsv(path, rows):
    with path.open("w") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(sample, report, nodes, out):
    tax = Taxonomy(nodes)

    @lru_cache(maxsize=None)
    def target_of(taxid):
        return next((taxon for taxon in tax.path(taxid) if taxon in TARGETS), None)

    counts = Counter()
    fractions = Counter()
    transitions = Counter()

    def record(hits):
        targets = {tag for tag, _, _ in hits if tag is not None}
        if not targets:
            return
        for target in targets:
            status = []
            for cutoff in FILTERS:
                selected = [tag for tag, score, bp in hits if score >= cutoff[0] and bp >= cutoff[1]]
                n = selected.count(target)
                size = len(selected)
                label = "absent" if not n else "target_only" if n == size else "shared"
                status.append(label)
                if n:
                    counts[(target, cutoff, label)] += 1
                    fractions[(target, cutoff, n, size)] += 1
            if any(label != "absent" for label in status):
                transitions[target, *status] += 1

    current = None
    hits = []
    with report.open() as inp:
        header = next(inp).split()
        assert header[:6] == ["readID", "seqID", "taxID", "score", "2ndBestScore", "hitLength"]
        for line in inp:
            rid, seqid, taxid, score, _, bp, *_ = line.rstrip().split("\t")
            if rid != current:
                record(hits)
                current = rid
                hits = []
            if taxid != "0":
                assert seqid != "unclassified"
                hits.append((target_of(taxid), int(score), int(bp)))
    record(hits)
    rows = []
    for target, genus in TARGETS.items():
        for cutoff in FILTERS:
            total = sum(Fraction(n, d) * freq for (t, c, n, d), freq in fractions.items() if t == target and c == cutoff)
            only = counts[target, cutoff, "target_only"]
            shared = counts[target, cutoff, "shared"]
            rows.append(dict(sample=sample, taxid=target, genus=genus, min_score=cutoff[0], min_hitlen=cutoff[1],
                             target_only_fragments=only, shared_with_other_taxa=shared,
                             fragments_with_target=only + shared,
                             equal_split_before_rounding=f"{float(total):.9f}"))
    write_tsv(out / "target_evidence.tsv", rows)
    rows = [dict(sample=sample, taxid=t, genus=TARGETS[t], score49_len0=a, score49_len25=b,
                 score0_len25=c, fragments=n) for (t, a, b, c), n in sorted(transitions.items())]
    write_tsv(out / "target_transitions.tsv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sample")
    for key in ("report", "nodes", "out"):
        p.add_argument(key, type=Path)
    run(**vars(p.parse_args()))
