"""Regression tests for #125, #129 (extract/taxa-table/panel), #130, #131 and parts of #139."""
from __future__ import annotations

import argparse
import gzip
import stat
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import classify, extract, manifest, native, panel, pipeline, strains
from unclassified_meta.config import Sample, write_samplesheet
from unclassified_meta.io_utils import normalise_read_id
from unclassified_meta.runner import StepError, Steps


def fastq(path: Path, ids) -> Path:
    path.write_text("".join(f"@{r}\nACGT\n+\nIIII\n" for r in ids))
    return path


# ------------------------------------------------------------------ #125: counts, not every read ID

def test_parsed_holds_no_set_of_every_read(tmp_path):
    k = tmp_path / "k.out"
    k.write_text("C\tr1\t2\nU\tr2\t0\nC\tr3\t2\n")
    parsed = extract.parse_kraken2(k)
    assert "all_ids" not in parsed._fields and isinstance(parsed.ids_sum, tuple)
    assert parsed[:4] == ({"r2"}, 3, 2, 0)


def test_filter_fastq_refuses_a_fastq_with_another_number_of_reads(tmp_path):
    src = fastq(tmp_path / "r.fq", ["a", "b"])
    with pytest.raises(ValueError, match="2 FASTQ records, but the classifier output has 3 reads"):
        extract.filter_fastq(src, tmp_path / "o.fq", {"b"}, 3)


def test_filter_fastq_refuses_a_read_to_extract_that_is_missing_or_twice(tmp_path):
    src = fastq(tmp_path / "r.fq", ["b", "b", "a"])            # 'c' (to extract) is missing, 'b' occurs twice
    with pytest.raises(ValueError, match=r"1 reads to extract are not in the FASTQ.*\(e\.g\. c\)"):
        extract.filter_fastq(src, tmp_path / "o.fq", {"b", "c"}, 3)
    s1, s2 = fastq(tmp_path / "1.fq", ["a", "c"]), fastq(tmp_path / "2.fq", ["a", "c"])
    with pytest.raises(ValueError, match="1 reads to extract are not in the FASTQ"):
        extract.filter_fastq_pair(s1, s2, tmp_path / "o1.fq", tmp_path / "o2.fq", {"b"}, 2)
    assert extract.filter_fastq(fastq(tmp_path / "ok.fq", ["a", "b"]), tmp_path / "ok_o.fq", {"b"}, 2) == 1


def test_same_count_but_other_reads_than_the_classifier_is_refused(tmp_path, monkeypatch):
    k = tmp_path / "k.out"
    k.write_text("C\ta\t1\nC\tb\t1\nU\tc\t0\n")
    src = fastq(tmp_path / "r.fq", ["x", "x", "c"])             # 'a' and 'b' (classified) replaced by 'x' twice
    for switch in ("0", "1"):
        monkeypatch.setenv(native.ENV_SWITCH, switch)
        parsed = extract.parse_kraken2(k)
        with pytest.raises(ValueError, match="not the reads of the classifier output"):
            extract.filter_fastq(src, tmp_path / "o.fq", parsed.unclassified, parsed.total, parsed.ids_sum)
        parsed = extract.parse_kraken2(k)
        ok = fastq(tmp_path / "ok.fq", ["c", "b", "a"])
        assert extract.filter_fastq(ok, tmp_path / "o.fq", parsed.unclassified, parsed.total, parsed.ids_sum) == 1


def test_helper_and_python_give_the_same_id_checksum(tmp_path, monkeypatch):
    if native.find("um-fragments") is None:
        pytest.skip("um-fragments is not built")
    c = tmp_path / "c.out"
    c.write_text("".join(f"{rid}\tx\t1\n" for rid in ["a", "é" * 4000, "r" * 12000, "q/1"]))
    got = []
    for switch in ("0", "1"):
        monkeypatch.setenv(native.ENV_SWITCH, switch)
        got.append(extract.parse_centrifuge(c).ids_sum)
    assert got[0] == got[1] != (0, 0)


# ------------------------------------------------------------------ #129: Bloom filter + exact second pass

def test_repeated_ids_has_no_false_positive_even_when_saturated():
    from unclassified_meta.io_utils import RepeatedIds
    ids = [f"r{i}" for i in range(200)]
    seen = RepeatedIds(1)                       # 8 bits: nearly every ID becomes a suspect
    for rid in ids:
        seen.add(rid)
    assert seen.suspects and seen.first_repeat(ids) is None
    seen = RepeatedIds(1)
    for rid in ids + ["r7"]:
        seen.add(rid)
    assert seen.first_repeat(ids + ["r7"]) == "r7"


def test_python_parsers_still_refuse_repeated_reads(tmp_path, monkeypatch):
    monkeypatch.setenv(native.ENV_SWITCH, "0")
    c = tmp_path / "c.out"
    c.write_text("a\tx\t1\nb\tx\t1\na\tx\t1\n")
    with pytest.raises(ValueError, match="read 'a' occurs in separate blocks"):
        extract.parse_centrifuge(c)
    with pytest.raises(ValueError, match="read 'a' occurs in separate blocks"):
        list(extract.centrifuge_reads(c))
    k = tmp_path / "k.out"
    k.write_text("C\tr1\t1\nU\tr2\t0\nU\tr1/2\t0\n")
    with pytest.raises(ValueError, match="read 'r1' occurs twice"):
        extract.parse_kraken2(k)


def test_counting_only_builds_no_id_set(tmp_path, monkeypatch):
    c = tmp_path / "c.out"
    c.write_text("a\tunclassified\t0\nb\tx\t1\nc\tunclassified\t0\n")
    for switch in ("0", "1"):
        monkeypatch.setenv(native.ENV_SWITCH, switch)
        assert extract.parse_classifier(c, "centrifuger", ids=False)[:4] == (None, 3, 1, 0)


def test_cluster_unmatched_builds_the_name_set_once(tmp_path, monkeypatch):
    fa = tmp_path / "c.fa"
    fa.write_text("".join(f">c{i}\nACGT\n" for i in range(50)))
    built = []

    class CountingSet(set):
        def __init__(self, *a):
            built.append(1)
            super().__init__(*a)

    monkeypatch.setattr(panel, "set", CountingSet, raising=False)
    monkeypatch.setattr(panel, "require", lambda *a: None)
    monkeypatch.setattr(panel, "sh", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("stop")))
    with pytest.raises(RuntimeError, match="stop"):
        panel.cluster_unmatched(fa, ["c1", "c2"], tmp_path, 1)
    assert len(built) == 1


# ------------------------------------------------------------------ #139: native output and read IDs

def fake_helper(tmp_path, monkeypatch, out: str) -> None:
    d = tmp_path / "native"
    d.mkdir()
    exe = d / "um-fragments"
    (tmp_path / "helper.out").write_text(out)
    exe.write_text(f"#!/bin/sh\ncat '{tmp_path / 'helper.out'}'\n")
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv(native.ENV_DIR, str(d))
    monkeypatch.setenv(native.ENV_SWITCH, "1")


def test_native_output_that_does_not_add_up_is_refused(tmp_path, monkeypatch):
    k = tmp_path / "k.out"
    k.write_text("C\tr1\t2\nU\tr2\t0\n")
    fake_helper(tmp_path, monkeypatch, "r2\n\t\n2\t0\t0\t0\t0\n")      # 1 ID listed, counts say 2 to extract
    with pytest.raises(StepError, match="listed 1 reads to extract"):
        extract.parse_kraken2(k)


def test_native_output_of_an_older_helper_is_refused(tmp_path, monkeypatch):
    k = tmp_path / "k.out"
    k.write_text("C\tr1\t2\nU\tr2\t0\n")
    fake_helper(tmp_path, monkeypatch, "r2\n\t\n2\t1\t0\n")     # an older helper: no ID checksum
    with pytest.raises(StepError, match="rebuild the helper"):
        extract.parse_kraken2(k)


def test_read_header_without_an_id_is_a_clear_error():
    with pytest.raises(ValueError, match="no read ID"):
        normalise_read_id("@")
    assert normalise_read_id("") == "" and normalise_read_id("@r1/2 x") == "r1"


def test_protein_fastas_are_joined_whole_from_gzip_and_without_final_newline(tmp_path, monkeypatch):
    def fake_sh(cmd, *a, **kw):
        if cmd[:2] == ["diamond", "makedb"]:
            Path(cmd[cmd.index("-d") + 1] + ".dmnd").write_text("db")
        elif cmd[:2] == ["diamond", "blastx"]:
            Path(cmd[cmd.index("-o") + 1]).write_text("")
    monkeypatch.setattr(classify, "sh", fake_sh)
    monkeypatch.setattr(classify, "require", lambda *a: None)
    plain = tmp_path / "a.faa"
    plain.write_text(">p1 first protein\nMKV")                       # no final newline
    packed = tmp_path / "b.faa.gz"
    with gzip.open(packed, "wt") as fh:
        fh.write(">p2 second protein\nMAA\n")
    q = tmp_path / "q.fa"
    q.write_text(">q\nACGT\n")
    classify.Classifier({}, tmp_path / "w", 1)._diamond(q, [str(plain), str(packed)], "prot", 1e-10)
    assert (tmp_path / "w" / "prot.faa").read_text() == ">p1 first protein\nMKV\n>p2 second protein\nMAA\n"


# ------------------------------------------------------------------ #130: restart after a kill

CFR = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


def test_each_extracted_sample_is_marked_as_soon_as_it_is_done(tmp_path, monkeypatch):
    samples = []
    for name in ("s1", "s2"):
        r = fastq(tmp_path / f"{name}.fq", ["a", "b"])
        c = tmp_path / f"{name}.cfr"
        c.write_text(CFR + "a\tunclassified\t0\t0\t0\t0\t4\t1\nb\tx\t1\t9\t0\t4\t4\t1\n")
        samples.append(Sample(name=name, r1=str(r), classifier_output=str(c), classifier="centrifuger"))
    real = pipeline.extract_sample

    def dies_on_s2(s, *a):
        if s.name == "s2":
            raise KeyboardInterrupt("killed")
        return real(s, *a)
    monkeypatch.setattr(pipeline, "extract_sample", dies_on_s2)
    with pytest.raises(KeyboardInterrupt):
        pipeline.extract_all(samples, tmp_path / "out")
    steps = Steps(tmp_path / "out" / "work")
    assert (steps.dir / "extract_s1").exists() and not (steps.dir / "extract_s2").exists()


def test_unreadable_panel_cache_is_counted_again(tmp_path, monkeypatch):
    p = tmp_path / "panel"
    p.mkdir()
    pd.DataFrame({"feature_id": ["f1"]}).to_csv(p / "features.tsv", sep="\t", index=False)
    monkeypatch.setattr(panel, "verify_panel", lambda _: {"panel_id": "x"})
    monkeypatch.setattr(panel, "load_seq2feature", lambda _: {"seq1": "f1"})
    reads = fastq(tmp_path / "s1.fq", ["a"])
    out = tmp_path / "quant"
    (out / "work").mkdir(parents=True)
    (out / "work" / "s1.json").write_text('{"key": "x", "sample": "s1", "input_fr')     # cut short by a kill
    called = []

    def bowtie2(*a, **k):
        called.append(1)
        raise RuntimeError("recount")
    monkeypatch.setattr(panel, "run_bowtie2", bowtie2)
    with pytest.raises(RuntimeError, match="recount"):
        panel.quantify(p, [Sample(name="s1", r1=str(reads))], out, threads=1)
    assert called


# ------------------------------------------------------------------ #131: strains verifies its reads

def test_strain_evidence_refuses_reads_of_an_unfinished_extract(tmp_path):
    reads = tmp_path / "x" / "unclassified_reads"
    manifest.begin(reads, "extract")                           # started, never sealed
    r1 = fastq(reads / "s1.fastq", ["a"])
    sheet = tmp_path / "sheet.tsv"
    write_samplesheet([Sample(name="s1", r1=str(r1))], sheet)
    ap = argparse.ArgumentParser()
    strains.add_arguments(ap)
    args = ap.parse_args(["--run", str(tmp_path / "run"), "-o", str(tmp_path / "se"), "--samples", str(sheet)])
    with pytest.raises(manifest.ManifestError, match="no manifest"):
        strains.main(args)
    assert not (tmp_path / "se").exists()
