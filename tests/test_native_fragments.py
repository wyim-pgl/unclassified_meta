"""The native helper `um-fragments` against the Python parsers it repeats (fragments.py, extract.py).

Every comparison runs the same input twice, with UNCLASSIFIED_META_NATIVE=0 (Python) and =1 (helper), and
asks for the same value in the same order, or the same exception with the same message. Tests that need the
helper skip when it is not built; the tests with written-out expectations run with whichever is active.
"""
import gzip
import os
import random
import re
import stat
from collections import Counter
from pathlib import Path

import pytest

from unclassified_meta import extract, native
from unclassified_meta import fragments as fr
from unclassified_meta.runner import StepError

S2F = {"contig|a1": "ns|A|like", "contig|a2": "ns|A|like", "ref|B": "ns|B|same", "ref|C": "ns|C|same",
       "decoy|host:h|chr1": "decoy_host:h", "decoy|rrna|r1": "decoy_rrna", "ref|Z\n": "ns|Z|line_end"}
TAIL = "1\t42\t100M\t*\t0\t0\tACGT\tIIII"
FIND = native.find              # the real one; the `found` fixture wraps it


def sam(name, flag, ref, score=None):
    tags = "" if score is None else f"\tNM:i:0\tAS:i:{score}"
    return f"{name}\t{flag}\t{ref}\t{TAIL}{tags}\n"


@pytest.fixture
def helper():
    """Path of the built helper; the test is skipped without it."""
    if not native.enabled():
        pytest.skip(f"native helpers are switched off ({native.ENV_SWITCH}=0)")
    exe = FIND(fr.HELPER)
    if exe is None:
        pytest.skip("um-fragments is not built: cargo build --release -p um-fragments --manifest-path "
                    f"native/Cargo.toml (or set {native.ENV_DIR})")
    return exe


@pytest.fixture
def found(monkeypatch):
    """What `native.find` returned, call by call: shows which implementation ran."""
    seen = []

    def find(tool):
        seen.append(FIND(tool))
        return seen[-1]

    monkeypatch.setattr(native, "find", find)
    return seen


def executable(path: Path, text: str) -> Path:
    path.write_text(text)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


def bowtie2_result(tmp_path, monkeypatch, data: bytes, consume):
    """`run_bowtie2(...)['result']` with a stand-in `bowtie2` that writes `data`: the production route, on
    which the helper reads Bowtie 2's pipe."""
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    (tmp_path / "out.sam").write_bytes(data)
    executable(bindir / "bowtie2", f"#!/bin/sh\ncat '{tmp_path / 'out.sam'}'\necho '1 reads; of these:' >&2\n")
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    return fr.run_bowtie2(tmp_path / "idx", tmp_path / "r1.fq", None, tmp_path / "bowtie2.log", 1, "", consume)["result"]


def outcome(call):
    """What a call gives, in a form that compares order too; an exception becomes (class, message)."""
    def ordered(value):
        if isinstance(value, extract.Parsed):
            return ("Parsed", sorted(value.unclassified), value.total, value.classified, value.low_score,
                    value.ids_sum)
        if isinstance(value, Counter):
            return list(value.items())
        if isinstance(value, tuple):
            return tuple(ordered(v) for v in value)
        return value
    try:
        return ordered(call())
    except Exception as error:      # noqa: BLE001 - the two implementations must fail alike, whatever the class
        return type(error), str(error)


def python_and_helper(monkeypatch, found, call):
    """The outcome of `call` from the Python code and from the helper, checked to have run as such."""
    results = []
    for switch in ("0", "1"):
        del found[:]
        monkeypatch.setenv(native.ENV_SWITCH, switch)
        results.append(outcome(call))
        assert found and all((exe is None) == (switch == "0") for exe in found), (switch, found)
    return results


def sam_outcomes(tmp_path, monkeypatch, found, data, s2f=S2F):
    """{function: (Python outcome, helper outcome)} for the three counting functions on one SAM stream."""
    if isinstance(data, str):
        data = data.encode()
    calls = {"primary": fr.count_primary, "classes": lambda fh: fr.count_classes(fh, s2f),
             "features": lambda fh: fr.count_features(fh, s2f)}
    return {name: python_and_helper(monkeypatch, found, lambda: bowtie2_result(tmp_path, monkeypatch, data, consume))
            for name, consume in calls.items()}


def assert_sam_equal(tmp_path, monkeypatch, found, data, s2f=S2F):
    got = sam_outcomes(tmp_path, monkeypatch, found, data, s2f)
    for name, (python, helper_) in got.items():
        assert python == helper_, name
    return {name: python for name, (python, _) in got.items()}


# ------------------------------------------------------------------ expectations (either implementation)

def test_bowtie2_stream_counts_paired_and_single_fragments(tmp_path, monkeypatch):
    data = ("@HD\tVN:1.0\n"
            + sam("pair", 99, "contig|a1", -2) + sam("pair", 147, "contig|a2", -4)
            + sam("single", 0, "ref|B", 0) + sam("single", 256, "decoy|rrna|r1", -30)
            + sam("mate2", 77, "*") + sam("mate2", 137, "ref|B", -1)
            + sam("tie", 0, "contig|a1", -5) + sam("tie", 256, "ref|B", -5)
            + sam("none", 4, "*")).encode()
    primary = bowtie2_result(tmp_path, monkeypatch, data, fr.count_primary)
    assert primary == (Counter({"contig|a1": 2, "ref|B": 2}), 5) and list(primary[0]) == ["contig|a1", "ref|B"]
    classes = bowtie2_result(tmp_path, monkeypatch, data, lambda fh: fr.count_classes(fh, S2F))
    assert list(classes[0].items()) == [(("ns|A|like",), 1), (("ns|B|same",), 2), (("ns|A|like", "ns|B|same"), 1),
                                        ((), 1)] and classes[1] == 5
    feats, ledger, n = bowtie2_result(tmp_path, monkeypatch, data, lambda fh: fr.count_features(fh, S2F))
    assert (dict(feats), dict(ledger), n) == ({"ns|A|like": 1, "ns|B|same": 2}, {"ambiguous": 1, "unmapped": 1}, 5)


def test_classifier_parsers_give_the_documented_reads(tmp_path):
    k = tmp_path / "k.out"
    k.write_text("C\tr1\t2\t100\t2:66\nU\tr2\t0\t100\t0:66\n\nU\t@r3/1 comment\t0\t100\t0:66\n")
    assert extract.parse_kraken2(k)[:4] == extract.Parsed({"r2", "r3"}, 3, 1, 0)[:4]
    c = tmp_path / "c.out.gz"
    with gzip.open(c, "wt") as fh:
        fh.write("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
                 "a\tunclassified\t0\t0\t0\t0\t100\t1\n"
                 "b\tNC_1\t562\t900\t0\t60\t100\t1\n"
                 "c\tNC_2\t10239\t49\t0\t22\t100\t2\nc\tNC_3\t9606\t30\t0\t20\t100\t2\n"
                 "d\tNC_4\t1\t10.9\t0\t21\t100\t1\n")
    assert extract.parse_centrifuge(c)[:4] == extract.Parsed({"a"}, 4, 3, 0)[:4]
    assert extract.parse_centrifuge(c, 49, 22)[:4] == extract.Parsed({"a", "d"}, 4, 2, 1)[:4]
    assert extract.parse_centrifuge(c, min_hitlen=30)[:4] == extract.Parsed({"a", "c", "d"}, 4, 1, 2)[:4]


# ------------------------------------------------------------------ which implementation runs

def failing_helper(tmp_path, monkeypatch) -> Path:
    """A stand-in `um-fragments` that only fails, placed where `native.find` looks first."""
    exe = executable(tmp_path / "native" / fr.HELPER, "#!/bin/sh\necho 'um-fragments: boom on purpose' >&2\nexit 7\n")
    monkeypatch.setenv(native.ENV_DIR, str(exe.parent))
    return exe


def test_python_code_runs_when_native_helpers_are_switched_off(tmp_path, monkeypatch, found):
    (tmp_path / "native").mkdir()
    failing_helper(tmp_path, monkeypatch)
    monkeypatch.setenv(native.ENV_SWITCH, "0")
    k = tmp_path / "k.out"
    k.write_text("C\tr1\t2\nU\tr2\t0\n")
    c = tmp_path / "c.out"
    c.write_text("a\tNC_1\t562\t50\t0\t30\n")
    assert extract.parse_kraken2(k)[:4] == extract.Parsed({"r2"}, 2, 1, 0)[:4]
    assert extract.parse_centrifuge(c, 10, 10)[:4] == extract.Parsed(set(), 1, 1, 0)[:4]
    data = (sam("f", 0, "ref|B", 0) + sam("g", 4, "*")).encode()
    assert bowtie2_result(tmp_path, monkeypatch, data, fr.count_primary) == (Counter({"ref|B": 1}), 2)
    assert bowtie2_result(tmp_path, monkeypatch, data, lambda fh: fr.count_classes(fh, S2F))[1] == 2
    assert found == [None] * 4                      # asked every time, and never given the failing helper


def test_helper_that_exits_non_zero_raises_with_its_stderr(tmp_path, monkeypatch):
    (tmp_path / "native").mkdir()
    exe = failing_helper(tmp_path, monkeypatch)
    monkeypatch.setenv(native.ENV_SWITCH, "1")
    assert native.find(fr.HELPER) == exe
    k = tmp_path / "k.out"
    k.write_text("C\tr1\t2\n")
    for call in (lambda: extract.parse_kraken2(k), lambda: extract.parse_centrifuge(k),
                 lambda: bowtie2_result(tmp_path, monkeypatch, b"", fr.count_primary),
                 lambda: bowtie2_result(tmp_path, monkeypatch, b"", lambda fh: fr.count_features(fh, S2F))):
        with pytest.raises(StepError, match=r"exit 7\): um-fragments: boom on purpose"):
            call()


def test_lines_that_are_not_a_bowtie2_stream_stay_in_python(tmp_path, monkeypatch, found):
    failing_helper_dir = tmp_path / "native"
    failing_helper_dir.mkdir()
    failing_helper(tmp_path, monkeypatch)
    monkeypatch.setenv(native.ENV_SWITCH, "1")
    lines = [sam("f", 0, "ref|B", 0)]
    assert fr.count_primary(lines) == (Counter({"ref|B": 1}), 1)
    assert fr.count_classes(iter(lines), S2F) == (Counter({("ns|B|same",): 1}), 1)
    assert fr.count_features(lines, S2F)[0] == Counter({"ns|B|same": 1})
    assert found == []


def test_helper_reports_its_version(helper):
    assert re.fullmatch(r"um-fragments \d+\.\d+\.\d+", native.version(fr.HELPER))


# ------------------------------------------------------------------ SAM: helper == Python

def test_sam_counts_match_for_paired_single_and_untagged_records(tmp_path, monkeypatch, found, helper):
    data = ("@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:ref|B\tLN:10\n"
            + sam("p1", 99, "contig|a1", -2) + sam("p1", 147, "contig|a1", -2)
            + sam("p2", 99, "contig|a1", 0) + sam("p2", 355, "ref|B", -12) + sam("p2", 147, "contig|a2", -3)
            + sam("p2", 403, "decoy|host:h|chr1", -3)
            + sam("s1", 0, "ref|B") + sam("s1", 256, "contig|a1", -1)           # no AS tag counts as score 0
            + sam("s2", 16, "decoy|rrna|r1", -6) + sam("s2", 272, "decoy|host:h|chr1", -6)
            + sam("s3", 4, "*") + sam("m2", 77, "*") + sam("m2", 137, "ref|C", -9)
            + sam("sup", 2048, "ref|C", 5) + sam("sup", 0, "ref|B", 5)
            + "@CO\ta header line in the middle\tis skipped\n"
            + sam("s1", 0, "ref|C", 0))                                         # a name seen before is a new fragment
    got = assert_sam_equal(tmp_path, monkeypatch, found, data)
    assert got["primary"][1] == got["classes"][1] == got["features"][2] == 8


def test_sam_counts_match_for_short_lines_and_line_ends(tmp_path, monkeypatch, found, helper):
    cases = [
        "",
        "\n\n",
        "only\ttwo\n" + sam("f", 0, "ref|B", 0) + "f\n\n" + "x\ty\n" + sam("f", 256, "ref|C", 0),
        "f\t0\tref|B\ng\t0\tref|Z\nh\t0\tref|Z",                 # three fields: the reference keeps its line end
        "f\t0\tref|B\t1\r\ng\t0\tref|C\t1\rh\t16\tref|B\t1",     # CR LF, lone CR and no final line end
        "f\t128\t\t1\ng\t0\t\t1\n",                              # empty reference names
        sam("f", " 9_9 ", "ref|B", " -1_0") + sam("g", "+0", "ref|C", "+3"),
        sam("f", str(2 ** 70 + 4), "ref|B", 1) + sam("g", -1, "ref|C", 1) + sam("h", -4096, "ref|C", -(10 ** 30)),
        sam("f", 0, "ref|B", 1).replace("NM:i:0", "AS:i:7") + sam("f", 256, "ref|C", 3),     # the first AS:i wins
        sam("é", 0, "ref|B", 0) + sam(" ", 0, "ref|C", 0),
    ]
    for data in cases:
        assert_sam_equal(tmp_path, monkeypatch, found, data)
    maps = {"": "ns|E|empty", "ref|B": "decoy_x", "ref|C": "decoy_y", "ref|Z\n": "unmapped"}
    for data in cases[3:6]:
        assert_sam_equal(tmp_path, monkeypatch, found, data, maps)


def test_sam_errors_match(tmp_path, monkeypatch, found, helper):
    cases = {
        "f\tx\tref|B\t1\n": ValueError,
        "f\t\tref|B\t1\n": ValueError,
        "f\t1__6\tref|B\t1\n": ValueError,
        "f\t0x10\tref|B\t1\n": ValueError,
        sam("f", 0, "ref|B", "") + sam("g", 0, "ref|C", 1): ValueError,
        sam("f", 0, "ref|B", "1.5"): ValueError,
        sam("f", "bad", "ref|B", "worse"): ValueError,          # the tag is read before the flag
        b"f\t0\tref|B\t1\ng\t0\tref|\xff\t1\n": UnicodeDecodeError,
        b"\xc3": UnicodeDecodeError,
    }
    for data, error in cases.items():
        got = sam_outcomes(tmp_path, monkeypatch, found, data)
        for name, (python, helper_) in got.items():
            if name == "primary" and python[0] is not error:
                assert python == helper_                        # the 'primary' policy does not read AS:i
                continue
            assert python[0] is helper_[0] is error, (data, name)
            if error is not UnicodeDecodeError:                 # the position in the message is the reader's own
                assert python == helper_, (data, name)
    unknown = sam("f", 0, "ref|B", 0) + sam("f", 256, "not_in_map", -5) + sam("g", 0, "not_in_map", 0) + "h\tbad\tx\t1\n"
    got = sam_outcomes(tmp_path, monkeypatch, found, unknown)
    assert got["classes"][0] == got["classes"][1] == (KeyError, repr("reference sequence 'not_in_map' is not in "
                                                                     "the sequence -> feature map"))
    assert got["features"][0] == got["features"][1] and got["primary"][0] == got["primary"][1]
    assert got["primary"][0][0] is ValueError


def test_sam_value_that_only_python_accepts_is_an_error_not_a_different_count(tmp_path, monkeypatch, found, helper):
    data = "f\t٣\tref|B\t1\n"                               # ARABIC-INDIC DIGIT THREE: int() reads 3
    python, helper_ = sam_outcomes(tmp_path, monkeypatch, found, data)["primary"]
    assert python == ([("ref|B", 1)], 1)
    assert helper_[0] is StepError and "refused input that the Python parser accepts" in helper_[1]


def test_sam_counts_match_on_random_records(tmp_path, monkeypatch, found, helper):
    rng = random.Random(20261208)
    refs = [f"contig|{i}" for i in range(40)] + [f"decoy|host:h|chr{i}" for i in range(5)] + ["decoy|rrna|r1"]
    s2f = {r: (f"ns|{i % 9}|like" if r.startswith("contig") else r.split("|")[1].replace("host:h", "decoy_host:h")
               .replace("rrna", "decoy_rrna")) for i, r in enumerate(refs)}
    parts = []
    for i in range(20000):
        name = f"read{i}"
        paired = rng.random() < 0.7
        for mate in ((1, 2) if paired else (0,)):
            if rng.random() < 0.15:
                parts.append(sam(name, (77 if mate == 1 else 141) if paired else 4, "*"))
                continue
            for k in range(rng.choice((1, 1, 1, 2, 3, 5))):
                flag = {0: rng.choice((0, 16)), 1: rng.choice((99, 83, 73)), 2: rng.choice((147, 163, 137))}[mate]
                flag |= 256 if k else 0
                flag |= 2048 if rng.random() < 0.02 else 0
                score = None if rng.random() < 0.1 else rng.choice((0, 0, -1, -1, -6, -12, 3))
                parts.append(sam(name, flag, rng.choice(refs[:8] if rng.random() < 0.8 else refs), score))
        if rng.random() < 0.01:
            parts.append(rng.choice(("@CO\tnote\n", "\n", "short\tline\n", f"{name}\n")))
    data = "".join(parts)
    assert data.count("\n") > 30000
    got = assert_sam_equal(tmp_path, monkeypatch, found, data, s2f)
    assert got["primary"][1] == 20000 and len(got["classes"][0]) > 50
    assert sum(count for _, count in got["classes"][0]) == 20000


def test_feature_map_that_is_not_text_is_left_to_python(tmp_path, monkeypatch, found, helper):
    data = (sam("f", 0, "ref|B", 0) + sam("g", 0, "ref|C", 0)).encode()
    s2f = {"ref|B": 1, "ref|C": 2}
    result = bowtie2_result(tmp_path, monkeypatch, data, lambda fh: fr.count_classes(fh, s2f))
    assert result == (Counter({(1,): 1, (2,): 1}), 2) and found == [helper]


# ------------------------------------------------------------------ classifier output: helper == Python

def assert_parsers_equal(monkeypatch, found, call):
    python, helper_ = python_and_helper(monkeypatch, found, call)
    assert python == helper_
    return python


CENTRIFUGE = ("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
              "a\tunclassified\t0\t0\t0\t0\t100\t1\n"
              "b/1\tNC_1\t562\t900\t0\t60\t100\t1\n"
              "c\tNC_2\t10239\t49\t0\t22\t100\t2\n"
              "c\tNC_3\t9606\t30\t0\t20\t100\t2\n"
              "\n"
              "readID\trepeated header\n"
              "d\tNC_4\t 0 \t500\t0\t50\t100\t1\n"
              "e\tNC_5\t\t500\t0\t50\t100\t1\n"
              "@f extra words\tNC_6\t7\t4.9e1\t0\t2_2.9\t100\t1\n"
              "g\tNC_7\t7\t 100 \t0\t21\t100\t1\n"
              "g\tunclassified\t7\t0\t0\t0\t100\t1\n")
THRESHOLDS = [(0, 0), (49, 22), (50, 0), (0, 23), (100, 30), (-5, 0), (0, -1), (10 ** 9, 10 ** 9)]


def test_kraken2_parser_matches(tmp_path, monkeypatch, found, helper):
    texts = [
        "",
        "\n \n",
        "C\tr1\t2\t100\t2:66\nU\tr2\t0\t100\t0:66\nU\tr3/1\t0\t100\t0:66\nC\t@r4/2 x\t9\n",
        "U\tr1\t\nC\tr2\t9606",                                 # three fields are enough; no final line end
        "C\tr1\t1\r\nU\tr2\t0\rU\tr3\t0\r\n",
        "U\t \t0\nC\tr1\t1\n",                                  # a blank read ID is the empty ID
        "U\té　tail\t0\nC\tx/3\t1\nU\t/1\t0\nU\ty\x1cz\t0\n",
    ]
    for i, text in enumerate(texts):
        for name in (f"k{i}.out", f"k{i}.out.gz"):
            path = tmp_path / name
            with (gzip.open(path, "wb") if name.endswith(".gz") else open(path, "wb")) as fh:
                fh.write(text.encode())
            got = assert_parsers_equal(monkeypatch, found, lambda: extract.parse_kraken2(path))
            assert got[0] == "Parsed"
            assert assert_parsers_equal(monkeypatch, found, lambda: extract.parse_classifier(str(path), "kraken2")) == got


def test_kraken2_parser_errors_match(tmp_path, monkeypatch, found, helper):
    cases = {
        b" 50.00\t10\t10\tU\t0\tunclassified\n": (ValueError, "not Kraken2 per-read output"),
        b"C\tr1\n": (ValueError, r"line: 'C\\tr1\\n'"),
        b"C\tr1\t1\nX\tr2\t1\n": (ValueError, "not Kraken2"),
        b"C\tr1\t1\nc\tr2": (ValueError, r"line: 'c\\tr2'"),
        ("U\t" + "é" * 200 + "\n").encode(): (ValueError, "é" * 78 + "'"),     # 80 characters, not bytes
        b"C\tr1\t1\nU\tr1/2\t0\n": (ValueError, "read 'r1' occurs twice"),
        b"U\t\t0\nU\t  \t0\n": (ValueError, "read '' occurs twice"),
        b"C\t@\t1\n": (ValueError, "no read ID"),
        b"C\t@@ \t1\n": (ValueError, "no read ID"),
        b"C\tr1\t1\nU\tr\xff2\t0\n": (UnicodeDecodeError, "utf-8"),
    }
    for i, (data, (error, message)) in enumerate(cases.items()):
        path = tmp_path / f"bad{i}.out"
        path.write_bytes(data)
        got = python_and_helper(monkeypatch, found, lambda: extract.parse_kraken2(path))
        assert got[0][0] is got[1][0] is error and re.search(message, got[0][1]), (data, got)
        if error is not UnicodeDecodeError:                     # the position in the message is the reader's own
            assert got[0] == got[1], data
    with pytest.raises(ValueError, match="Centrifuge and Centrifuger per-read output only"):
        extract.parse_classifier(path, "kraken2", min_score=10)
    absent = tmp_path / "absent.out"
    got = assert_parsers_equal(monkeypatch, found, lambda: extract.parse_kraken2(absent))
    assert got[0] is FileNotFoundError


def test_centrifuge_parser_matches_with_and_without_thresholds(tmp_path, monkeypatch, found, helper):
    plain = tmp_path / "c.out"
    plain.write_text(CENTRIFUGE)
    packed = tmp_path / "c.out.gz"
    with open(packed, "wb") as fh:                              # two gzip members, as from `cat a.gz b.gz`
        half = CENTRIFUGE.index("d\t")
        fh.write(gzip.compress(CENTRIFUGE[:half].encode()) + gzip.compress(CENTRIFUGE[half:].encode()))
    crlf = tmp_path / "crlf.out"
    crlf.write_bytes(CENTRIFUGE.replace("\n", "\r\n").encode())
    three = tmp_path / "three.out"
    three.write_text("a\tNC_1\t562\nb\tunclassified\t0\nb\tNC_2\t0\nc\tNC_3\t5\textra")
    empty = tmp_path / "empty.out"
    empty.write_text("")
    empty_gz = tmp_path / "empty.out.gz"
    empty_gz.write_bytes(b"")
    header_only = tmp_path / "header.out"
    header_only.write_text(CENTRIFUGE.splitlines()[0] + "\n")
    seen = {}
    for path in (plain, packed, crlf, empty, empty_gz, header_only):
        for min_score, min_hitlen in THRESHOLDS:
            got = assert_parsers_equal(monkeypatch, found, lambda: extract.parse_centrifuge(path, min_score, min_hitlen))
            assert got[0] == "Parsed"
            seen[path.name, min_score, min_hitlen] = got
            via = assert_parsers_equal(
                monkeypatch, found, lambda: extract.parse_classifier(path, "centrifuger", min_score, min_hitlen))
            assert via == got
    assert seen["c.out", 0, 0] == seen["c.out.gz", 0, 0] == seen["crlf.out", 0, 0]
    assert (sorted(seen["c.out", 49, 22][1]), *seen["c.out", 49, 22][2:5]) == (["a", "d", "e", "g"], 7, 3, 1)
    assert (sorted(seen["c.out", 100, 30][1]), *seen["c.out", 100, 30][2:5]) == (["a", "c", "d", "e", "f", "g"], 7, 1, 3)
    assert seen["empty.out.gz", 49, 22] == ("Parsed", [], 0, 0, 0, (0, 0))
    assert assert_parsers_equal(monkeypatch, found, lambda: extract.parse_centrifuge(three))[2:5] == (3, 2, 0)


def test_centrifuge_parser_errors_match(tmp_path, monkeypatch, found, helper):
    cases = {
        ("a\tNC_1\t562\n", 10, 0): (ValueError, "with 6 or more columns"),
        ("a\tNC_1\n", 0, 0): (ValueError, r"with 3 or more columns \(line: 'a\\tNC_1\\n'\)"),
        ("a\tx\t1\nb\tx\t1\na/1\tx\t1\n", 0, 0): (ValueError, "read 'a' occurs in separate blocks"),
        ("a\tx\t1\tnope\t0\t30\n", 1, 0): (ValueError, "could not convert string to float: 'nope'"),
        ("a\tx\t1\tnan\t0\t30\n", 1, 0): (ValueError, "cannot convert float NaN to integer"),
        ("a\tx\t1\t-inf\t0\t30\n", 1, 0): (OverflowError, "cannot convert float infinity to integer"),
        ("a\tx\t1\t1e999\t0\t30\n", 1, 0): (OverflowError, "infinity"),
        ("a\tx\t1\t5_\t0\t30\n", 1, 0): (ValueError, "could not convert"),
        ("a\tx\t1\t50\t0\t\n", 0, 1): (ValueError, "could not convert string to float: ''"),
        ("@\tx\t1\n", 0, 0): (ValueError, "no read ID"),
    }
    for i, ((text, min_score, min_hitlen), (error, message)) in enumerate(cases.items()):
        path = tmp_path / f"bad{i}.out"
        path.write_text(text)
        got = python_and_helper(monkeypatch, found, lambda: extract.parse_centrifuge(path, min_score, min_hitlen))
        assert got[0] == got[1] and got[0][0] is error and re.search(message, got[0][1]), (text, got)
    # numbers are read only as far as the Python code reads them
    lazy = tmp_path / "lazy.out"
    lazy.write_text("a\tx\t1\t0\t0\tbad\nb\tunclassified\t1\tbad\t0\tbad\nc\tx\t0\tbad\t0\tbad\n")
    got = assert_parsers_equal(monkeypatch, found, lambda: extract.parse_centrifuge(lazy, 1, 0))
    assert (sorted(got[1]), *got[2:5]) == (["a", "b", "c"], 3, 0, 1)
    assert assert_parsers_equal(monkeypatch, found, lambda: extract.parse_centrifuge(lazy, 0, 1))[0] is ValueError
    broken = tmp_path / "broken.out.gz"
    broken.write_bytes(gzip.compress(CENTRIFUGE.encode())[:-20])
    python, helper_ = python_and_helper(monkeypatch, found, lambda: extract.parse_centrifuge(broken))
    assert python[0] is EOFError and helper_[0] is StepError and "um-fragments" in helper_[1]


def test_threshold_outside_64_bits_is_left_to_python(tmp_path, monkeypatch, found, helper):
    path = tmp_path / "c.out"
    path.write_text(CENTRIFUGE)
    assert extract.parse_centrifuge(path, 2 ** 70, 0).classified == 0
    assert found == []


def test_classifier_parsers_match_on_random_reads(tmp_path, monkeypatch, found, helper):
    rng = random.Random(8675309)
    kraken, centrifuge = [], []
    for i in range(60000):
        rid = f"M0{rng.randrange(9)}:{i}:{rng.randrange(10 ** 6)}" + rng.choice(("", "", "/1", "/2", " 1:N:0"))
        kraken.append(f"{rng.choice('CCU')}\t{rid}\t{rng.randrange(3000)}\t150|150\t0:116\n")
        if rng.random() < 0.2:
            centrifuge.append(f"{rid}\tunclassified\t0\t0\t0\t0\t150\t1\n")
            continue
        for _ in range(rng.choice((1, 1, 1, 2, 4))):
            score = rng.choice((str(rng.randrange(400)), f"{rng.uniform(0, 400):.2f}", f"{rng.randrange(40)}e1"))
            centrifuge.append(f"{rid}\tNC_{rng.randrange(500)}\t{rng.choice((0, 562, 9606, 10239))}\t{score}\t0\t"
                              f"{rng.randrange(15, 151)}\t150\t1\n")
    k = tmp_path / "k.out.gz"
    with gzip.open(k, "wt", compresslevel=1) as fh:
        fh.writelines(kraken)
    c = tmp_path / "c.out"
    c.write_text("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n" + "".join(centrifuge))
    got = assert_parsers_equal(monkeypatch, found, lambda: extract.parse_kraken2(k))
    assert got[2] == 60000 and 0 < got[3] < 60000
    counts = set()
    for min_score, min_hitlen in ((0, 0), (150, 0), (0, 60), (200, 100)):
        got = assert_parsers_equal(monkeypatch, found, lambda: extract.parse_centrifuge(c, min_score, min_hitlen))
        assert got[2] == 60000 and len(got[1]) == got[2] - got[3]
        counts.add(got[3:5])
    assert len(counts) == 4
