"""um-paf (native/um-paf) against the Python PAF parsers it replaces: classify.parse_paf_cover_python and
strains.parse_paf / parse_cs. Both must give the same values, order and errors on the same file.

Tests that run the helper skip when it is not built:
  cargo build --release --locked -p um-paf --manifest-path native/Cargo.toml
(or point UNCLASSIFIED_META_NATIVE_DIR at the folder holding the binary)."""
import random
import re
import stat
import subprocess

import pytest

from unclassified_meta import classify, native
from unclassified_meta import strains as st
from unclassified_meta.runner import StepError


@pytest.fixture
def helper():
    exe = native.find("um-paf")
    if exe is None:
        pytest.skip("um-paf is not built (cargo build --release -p um-paf --manifest-path native/Cargo.toml) "
                    "or UNCLASSIFIED_META_NATIVE=0")
    return exe


def paf_row(q="q1", qlen=1000, qs=0, qe=100, strand="+", t="T1", tlen=5000, ts=0, te=100, matches=90, block=100,
            mapq=60, tags=("tp:A:P",)):
    return "\t".join(map(str, (q, qlen, qs, qe, strand, t, tlen, ts, te, matches, block, mapq, *tags)))


def write(tmp_path, rows, name="x.paf", end="\n"):
    p = tmp_path / name
    p.write_bytes("".join(r + end for r in rows).encode())
    return p


def outcome(fn, *args):
    """What a parser gives: ("ok", value) or ("error", type, message)."""
    try:
        return ("ok", fn(*args))
    except Exception as e:  # noqa: BLE001 - the error itself is the compared result
        return ("error", type(e), str(e))


def python_segments(path):
    with open(path) as fh:
        return st.parse_paf(fh)


def same_cover(path, native_answers=True):
    """Both implementations on one file; returns the common outcome. `native_answers`: the helper produced the
    table itself (False: it must hand the file back to Python)."""
    if path.exists():
        assert (classify.run_um_paf("cover", path) is not None) == native_answers
    want, got = outcome(classify.parse_paf_cover_python, path), outcome(classify.parse_paf_cover, path)
    assert got == want
    if want[0] == "ok":      # dict equality ignores order and 0.0 == 0: compare the text too
        assert repr(got[1]) == repr(want[1])
    return want


def same_segments(path, native_answers=True):
    if native_answers is not None:
        assert (outcome(classify.run_um_paf, "segments", path)[1] is not None) == native_answers
    want, got = outcome(python_segments, path), outcome(st.read_paf, path)
    assert got == want
    if want[0] == "ok":
        assert repr(got[1]) == repr(want[1])
    return want


# ---------------------------------------------------------------- the helper itself

def test_version_names_the_tool(helper):
    assert re.fullmatch(r"um-paf \d+\.\d+\.\d+", native.version("um-paf"))
    done = subprocess.run([str(helper), "--version"], capture_output=True, text=True, check=True)
    assert done.stdout == native.version("um-paf") + "\n"


# ---------------------------------------------------------------- classify.parse_paf_cover

def test_cover_merges_overlapping_alignments_of_one_query(helper, tmp_path):
    p = write(tmp_path, [
        paf_row("q2", 1000, 0, 100, matches=90),
        paf_row("q1", 400, 10, 60, t="T2", matches=45, block=50),
        paf_row("q2", 1000, 50, 250, t="T3", matches=180, block=200),      # overlaps the first
        paf_row("q2", 1000, 250, 300, t="T1", matches=50, block=50),       # adjacent: joins
        paf_row("q2", 1000, 600, 700, strand="-", t="T4", matches=99, block=100),
        paf_row("q2", 1000, 20, 30, t="T5", matches=10, block=10),         # inside another
    ])
    kind, best = same_cover(p)
    assert kind == "ok" and list(best) == ["q2", "q1"]
    assert best["q2"] == {"hit": "T3", "title": "T3", "matches": 180, "identity": 90.0, "qlen": 1000, "cover": 0.4}
    assert best["q1"]["cover"] == 50 / 400


def test_cover_tie_for_best_target_keeps_the_first_and_its_query_length(helper, tmp_path):
    p = write(tmp_path, [
        paf_row("q1", 1000, 0, 100, t="A", matches=90, block=100),
        paf_row("q1", 2000, 200, 300, t="B", matches=90, block=91),        # tie: A stays, with qlen 1000
        paf_row("q1", 3000, 400, 500, t="C", matches=89, block=89),
    ])
    best = same_cover(p)[1]
    assert best["q1"]["hit"] == "A" and best["q1"]["qlen"] == 1000 and best["q1"]["cover"] == 0.3


def test_cover_zero_block_length_and_zero_query_length(helper, tmp_path):
    p = write(tmp_path, [
        paf_row("q1", 1000, 0, 100, matches=5, block=0),
        paf_row("q2", 0, 0, 100, matches=5, block=10),
        paf_row("q3", 0, 0, 0, matches=0, block=0),
    ])
    best = same_cover(p)[1]
    assert best["q1"]["identity"] == 0.0 and best["q2"]["cover"] == 0.0
    assert repr(best["q3"]["identity"]) == "0.0" and repr(best["q3"]["cover"]) == "0.0"


@pytest.mark.parametrize("matches,block", [
    (1, 800), (3, 800), (5, 800), (7, 800),            # 0.125, 0.375, 0.625, 0.875: exact ties, half to even
    (107, 4000), (201, 20000), (57, 20000),            # 2.675, 1.005, 0.285: not exact in binary
    (1, 3), (2, 3), (1, 7), (669, 1000), (1337, 16000), (9, 3200), (27, 3200),
    (99995, 100000), (999949, 1000000), (999951, 1000000), (1, 1), (0, 5), (7, 5),
])
def test_cover_identity_on_a_rounding_boundary(helper, tmp_path, matches, block):
    p = write(tmp_path, [paf_row(matches=matches, block=block)])
    best = same_cover(p)[1]
    assert repr(best["q1"]["identity"]) == repr(round(100 * matches / block, 2))


def test_cover_skips_lines_with_fewer_than_12_fields(helper, tmp_path):
    full = paf_row("q1", 1000, 0, 100, tags=())
    p = write(tmp_path, ["", "q0", "\t".join(full.split("\t")[:11]), full, "# a comment\twith\ttabs",
                         paf_row("q3", 100, 0, 10, tags=("tp:A:P", "cs:Z::10", "extra"))])
    best = same_cover(p)[1]
    assert list(best) == ["q1", "q3"]


def test_cover_of_a_missing_or_empty_file_is_empty(helper, tmp_path):
    assert same_cover(tmp_path / "absent.paf") == ("ok", {})
    assert same_cover(write(tmp_path, [])) == ("ok", {})
    assert same_cover(write(tmp_path, ["only\tthree\tfields"], name="short.paf")) == ("ok", {})


def test_cover_reads_windows_and_old_mac_line_ends_and_a_last_line_without_one(helper, tmp_path):
    rows = [paf_row("q1", 1000, 0, 100), paf_row("q2", 500, 0, 250, matches=200, block=250)]
    for name, end in (("crlf.paf", "\r\n"), ("cr.paf", "\r")):
        assert list(same_cover(write(tmp_path, rows, name=name, end=end))[1]) == ["q1", "q2"]
    p = tmp_path / "noeol.paf"
    p.write_text("\n".join(rows))
    assert same_cover(p)[1]["q2"]["cover"] == 0.5


def test_cover_with_reversed_and_negative_coordinates(helper, tmp_path):
    p = write(tmp_path, [paf_row("q1", 100, 80, 20), paf_row("q1", 100, -5, 30), paf_row("q1", -100, 90, 95)])
    assert same_cover(p)[0] == "ok"


@pytest.mark.parametrize("field,text", [(1, "1_000"), (2, " 5"), (3, "١٢"), (9, "9" * 30), (10, "0x10"),
                                         (1, "1e3"), (10, ""), (0, "naïve")])
def test_cover_hands_unusual_text_back_to_python(helper, tmp_path, field, text):
    """Integer spellings that int() takes or refuses in its own way, and non-ASCII text: Python decides."""
    f = paf_row("q1", 1000, 0, 100).split("\t")
    f[field] = text
    p = tmp_path / "odd.paf"
    p.write_text("\n".join([paf_row("q0", 10, 0, 5), "\t".join(f)]) + "\n", encoding="utf-8")
    same_cover(p, native_answers=False)


def test_cover_randomized_input(helper, tmp_path):
    rng = random.Random(20261208)
    rows = []
    for _ in range(20000):
        qlen = rng.choice([0, 1, 150, 1000, 12345])
        a, b = rng.randint(0, max(qlen, 1)), rng.randint(0, max(qlen, 1))
        block = rng.choice([0, 1, 7, 800, 4000, rng.randint(1, 5000)])
        row = paf_row(f"q{rng.randint(0, 600)}", qlen, a, b, rng.choice("+-"), f"t{rng.randint(0, 9)}",
                      matches=rng.randint(0, block + 2), block=block, mapq=rng.randint(0, 60))
        rows.append("\t".join(row.split("\t")[:rng.randint(1, 11)]) if rng.random() < 0.02 else row)
    kind, best = same_cover(write(tmp_path, rows))
    assert kind == "ok" and len(best) > 500


# ---------------------------------------------------------------- strains.parse_paf / parse_cs

def seg_row(cs, contig="c1", rs=200, re_=300, tp="P", ref="R", strand="+", mapq=60, extra=()):
    tags = ([f"tp:A:{tp}"] if tp else []) + ([f"cs:Z:{cs}"] if cs is not None else []) + list(extra)
    return paf_row(contig, 500, 0, 100, strand, ref, 1000, rs, re_, 99, 100, mapq, tags)


def test_segments_cover_every_cs_operation(helper, tmp_path):
    p = write(tmp_path, [
        seg_row(":50*ac:49"),                                              # match runs and a substitution
        seg_row(":10*ag:5+tt:3-ccc:2", contig="c2", rs=100, re_=124),      # insertion and deletion
        seg_row("=ACGT*tg=acgtn+a-g", contig="c3", rs=0, re_=11),          # long form (--cs=long) match runs
        seg_row("*ac*gt+acgt+t-aa-c", contig="c4", rs=7, re_=12, strand="-"),
        seg_row("", contig="c5", rs=40, re_=40),                           # empty cs: nothing aligned
        seg_row(":100", contig="c6", mapq=0),
    ])
    kind, segs = same_segments(p)
    assert kind == "ok" and [s.contig for s in segs] == ["c1", "c2", "c3", "c4", "c5", "c6"]
    assert segs[0].diffs == [st.Diff(250, "snv", "A", "C")]
    assert segs[1].diffs == [st.Diff(110, "snv", "A", "G"), st.Diff(116, "ins", "", "TT"),
                             st.Diff(119, "del", "CCC", "")]
    assert [d.allele for d in segs[3].diffs] == ["C", "T", "+ACGT", "+T", "-2", "-1"]
    assert segs[4].diffs == [] and segs[5].diffs == [] and type(segs[5].mapq) is int


def test_segments_skip_secondary_alignments_before_looking_at_their_cs(helper, tmp_path):
    p = write(tmp_path, [
        seg_row(":100", tp="S", ref="R2"),
        seg_row(None, tp="S", contig="c2"),                 # secondary without cs: skipped, not an error
        seg_row(":9?", tp="S", contig="c3"),                # secondary with an unreadable cs
        seg_row(":100", tp="I", contig="c4"),               # inversion: kept
        seg_row(":100", tp=None, contig="c5"),              # no tp tag: kept
        seg_row(":100", contig="c6", extra=("tp:A:S",)),    # a later tp tag wins: skipped
        seg_row(":1", contig="c7", extra=("cs:Z::100",)),   # a later cs tag wins
    ])
    segs = same_segments(p)[1]
    assert [s.contig for s in segs] == ["c4", "c5", "c7"]


def test_segments_skip_lines_with_fewer_than_12_fields(helper, tmp_path):
    full = seg_row(":100")
    p = write(tmp_path, ["", "\t".join(full.split("\t")[:11]), "x\ty", full])
    assert len(same_segments(p)[1]) == 1
    # exactly 12 fields has no tags at all: the missing-cs error
    p = write(tmp_path, ["\t".join(full.split("\t")[:12])], name="twelve.paf")
    assert same_segments(p) == ("error", ValueError, "PAF line without a cs tag: align with minimap2 -c --cs")


def test_segments_missing_cs_tag_is_the_same_error(helper, tmp_path):
    p = write(tmp_path, [seg_row(":100"), seg_row(None, contig="c2"), seg_row(":9?", contig="c3")])
    assert same_segments(p) == ("error", ValueError, "PAF line without a cs tag: align with minimap2 -c --cs")


def test_segments_cs_end_that_disagrees_with_the_paf_is_the_same_error(helper, tmp_path):
    p = write(tmp_path, [seg_row(":100"), seg_row(":50-acg:47", contig="c2", ref="R9", re_=301)])
    assert same_segments(p) == ("error", ValueError, "cs string of c2 on R9 ends at 300, PAF says 301")
    p = write(tmp_path, [seg_row(":100", re_="0300")], name="zeros.paf")     # int("0300") == 300: accepted
    assert same_segments(p)[0] == "ok"
    p = write(tmp_path, [seg_row(":99", re_="0300")], name="zeros2.paf")     # the message quotes the column text
    assert same_segments(p) == ("error", ValueError, "cs string of c1 on R ends at 299, PAF says 0300")


@pytest.mark.parametrize("cs", [":10?x", ":", "*a", "*aG:5", "+", "-ACG", "=", "~gt12a", ":5 ", " :5", "x" * 80,
                                ":1" * 40 + "!", ":5~gt120ag:5!", "*agc"])
def test_segments_unreadable_cs_string_is_the_same_error(helper, tmp_path, cs):
    kind, etype, message = same_segments(write(tmp_path, [seg_row(":100"), seg_row(cs, contig="c2")]))
    assert (kind, etype) == ("error", ValueError)
    assert message == f"unreadable cs string (not minimap2 --cs short form): {cs[:60]}"


def test_segments_intron_in_a_cs_string_is_the_same_error(helper, tmp_path):
    p = write(tmp_path, [seg_row(":40~gt120ag:60~ct9ac", rs=0, re_=229)])
    assert same_segments(p) == ("error", ValueError, "spliced alignment in a cs string (~gt120ag); contigs are "
                                                      "aligned with -x asm20")


def test_segments_first_malformed_line_decides_the_error(helper, tmp_path):
    p = write(tmp_path, [seg_row(":99"), seg_row(None, contig="c2")])
    assert same_segments(p)[2] == "cs string of c1 on R ends at 299, PAF says 300"


@pytest.mark.parametrize("field,text", [(7, " 200"), (8, "3_00"), (1, "5e2"), (11, "sixty"), (6, ""),
                                         (0, "cöntig"), (2, "9" * 25)])
def test_segments_hand_unusual_text_back_to_python(helper, tmp_path, field, text):
    f = seg_row(":100").split("\t")
    f[field] = text
    p = tmp_path / "odd.paf"
    p.write_text("\n".join([seg_row(":100", contig="c0"), "\t".join(f)]) + "\n", encoding="utf-8")
    same_segments(p, native_answers=False)


def test_segments_of_a_missing_file_raise_the_python_error(helper, tmp_path):
    kind, etype, _ = same_segments(tmp_path / "absent.paf", native_answers=False)
    assert (kind, etype) == ("error", FileNotFoundError)


def test_segments_read_windows_line_ends(helper, tmp_path):
    p = write(tmp_path, [seg_row(":50*ac:49"), seg_row(":100", contig="c2")], end="\r\n")
    assert [s.contig for s in same_segments(p)[1]] == ["c1", "c2"]


def random_cs(rng):
    """A cs string of every operation and the reference length it spans."""
    parts, span = [], 0
    for _ in range(rng.randint(0, 12)):
        op = rng.choice(":::*+-=")
        n = rng.randint(1, 30)
        bases = "".join(rng.choice("acgtn") for _ in range(n))
        if op == ":":
            parts.append(f":{n}")
            span += n
        elif op == "*":
            parts.append("*" + bases[:2].ljust(2, "a"))
            span += 1
        elif op == "+":
            parts.append("+" + bases)
        elif op == "-":
            parts.append("-" + bases)
            span += n
        else:
            parts.append("=" + bases.upper())
            span += n
    return "".join(parts), span


def test_segments_randomized_input(helper, tmp_path):
    rng = random.Random(8675309)
    rows = []
    for i in range(6000):
        cs, span = random_cs(rng)
        rs = rng.randint(0, 5000)
        row = seg_row(cs, contig=f"c{rng.randint(0, 300)}", rs=rs, re_=rs + span, tp=rng.choice("PPPSI"),
                      ref=f"R{rng.randint(0, 5)}", strand=rng.choice("+-"), mapq=rng.randint(0, 60),
                      extra=rng.choice([(), ("NM:i:3",), ("rl:i:0", "de:f:0.01")]))
        rows.append("\t".join(row.split("\t")[:rng.randint(1, 11)]) if rng.random() < 0.02 else row)
    kind, segs = same_segments(write(tmp_path, rows))
    assert kind == "ok" and len(segs) > 4000 and sum(len(s.diffs) for s in segs) > 10000
    # the same file with one bad line in the middle: both stop at it with one message
    rows.insert(3000, seg_row(":7", contig="bad", rs=10, re_=18))
    assert same_segments(write(tmp_path, rows, name="bad.paf"))[2] == "cs string of bad on R ends at 17, PAF says 18"


# ---------------------------------------------------------------- switching the helper off, and its failures

def fake_helper(tmp_path, monkeypatch, script):
    """A stand-in `um-paf` in its own folder, found through UNCLASSIFIED_META_NATIVE_DIR."""
    d = tmp_path / "bin"
    d.mkdir()
    exe = d / "um-paf"
    exe.write_text("#!/bin/sh\n" + script)
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv(native.ENV_DIR, str(d))
    monkeypatch.delenv(native.ENV_SWITCH, raising=False)


def test_python_parsers_are_used_when_the_helper_is_switched_off(tmp_path, monkeypatch):
    fake_helper(tmp_path, monkeypatch, "echo 'the helper must not run' >&2\nexit 9\n")
    cover = write(tmp_path, [paf_row("q1", 1000, 0, 100), paf_row("q1", 1000, 50, 300, t="T2", matches=240,
                                                                  block=250)])
    segs = write(tmp_path, [seg_row(":50*ac:49")], name="s.paf")
    with pytest.raises(StepError, match="the helper must not run"):      # found and used while switched on
        classify.parse_paf_cover(cover)
    monkeypatch.setenv(native.ENV_SWITCH, "0")
    assert native.find("um-paf") is None and classify.run_um_paf("cover", cover) is None
    assert classify.parse_paf_cover(cover) == classify.parse_paf_cover_python(cover) == {
        "q1": {"hit": "T2", "title": "T2", "matches": 240, "identity": 96.0, "qlen": 1000, "cover": 0.3}}
    assert st.read_paf(segs) == python_segments(segs) and st.read_paf(segs)[0].diffs[0].pos == 250


def test_helper_that_fails_is_an_error_with_its_stderr_not_a_fallback(tmp_path, monkeypatch):
    fake_helper(tmp_path, monkeypatch, "echo 'um-paf: disk on fire' >&2\nexit 1\n")
    cover = write(tmp_path, [paf_row()])
    with pytest.raises(StepError, match=r"um-paf cover .* failed \(exit 1\): um-paf: disk on fire"):
        classify.parse_paf_cover(cover)
    with pytest.raises(StepError, match=r"um-paf segments .* failed \(exit 1\): um-paf: disk on fire"):
        st.read_paf(cover)


def test_helper_output_without_its_closing_line_is_an_error(tmp_path, monkeypatch):
    fake_helper(tmp_path, monkeypatch, "printf 'q1\\tT1\\t90\\t100\\t1000\\t100\\n'\n")
    with pytest.raises(StepError, match="incomplete output"):
        classify.parse_paf_cover(write(tmp_path, [paf_row()]))


def test_helper_closing_line_must_count_the_rows(tmp_path, monkeypatch):
    fake_helper(tmp_path, monkeypatch, "printf 'q1\\tT1\\t90\\t100\\t1000\\t100\\n#um-paf\\tok\\t2\\n'\n")
    with pytest.raises(StepError, match="incomplete output"):
        classify.parse_paf_cover(write(tmp_path, [paf_row()]))


def test_a_path_that_is_not_utf8_is_read_like_any_other(helper, tmp_path):
    import os
    folder = tmp_path / os.fsdecode(b"caf\xe9")
    folder.mkdir()
    cover = write(folder, [paf_row("q1", 1000, 0, 100), paf_row("q1", 1000, 50, 300)])
    segs = write(folder, [seg_row(":50*ac:49")], name="s.paf")
    assert classify.run_um_paf("cover", cover) is not None
    assert classify.parse_paf_cover(cover) == classify.parse_paf_cover_python(cover)
    assert st.read_paf(segs) == python_segments(segs)
