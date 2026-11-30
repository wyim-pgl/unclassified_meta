"""Reduce adjacent primary SAM records to one per-fragment reference-support tier."""
import re
import sys

cigar_ops = re.compile(rb"(\d+)([MIDNSHP=X])")


def tier(fields, flags):
    if flags & 4:
        return 0
    if fields[9] == b"*" or b"H" in fields[5] or b"N" in fields[5]:
        return 1
    qlen = len(fields[9])
    cigar = cigar_ops.findall(fields[5])
    query_aligned = sum(int(n) for n, op in cigar if op in (b"M",b"I",b"=",b"X"))
    columns = query_aligned + sum(int(n) for n, op in cigar if op == b"D")
    nm = next(int(tag[5:]) for tag in fields[11:] if tag.startswith(b"NM:i:"))
    if 100*query_aligned < 80*qlen or 100*nm > 10*columns:
        return 1
    if (100*query_aligned >= 90*qlen and 100*nm <= 5*columns
            and int(fields[4]) >= 20 and flags & 2):
        return 3
    return 2


def main():
    first = None
    out = sys.stdout.buffer
    for line in sys.stdin.buffer:
        if line.startswith(b"@"):
            continue
        fields = line.rstrip(b"\n").split(b"\t")
        flags = int(fields[1])
        if flags & (256 | 2048):
            continue
        name = fields[0]
        if name.endswith((b"/1", b"/2")):
            name = name[:-2]
        support = tier(fields, flags)
        if first is None:
            if flags & (64|128) != 64:
                raise ValueError("Expected the primary first mate")
            first = (name, support)
        else:
            if flags & (64|128) != 128 or first[0] != name:
                raise ValueError("Mate order or identifier mismatch")
            pair = 3 if first[1] == support == 3 else min(2,max(support,first[1]))
            out.write(name + b"\t" + str(pair).encode() + b"\n")
            first = None
    if first is not None:
        raise ValueError("Missing final mate")


if __name__ == "__main__":
    main()
