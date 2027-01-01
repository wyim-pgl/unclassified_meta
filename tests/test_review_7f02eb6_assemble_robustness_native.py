"""Regression tests for review 7f02eb6 (assemble, robustness, README, and um-fragments native parity)."""
from __future__ import annotations

import gzip
import math
import os
import random
import re
import shutil
import stat
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import assemble, config, extract, full_pipeline, manifest, native
from unclassified_meta import fragments as fr
from unclassified_meta import robustness as rb
from unclassified_meta.runner import StepError

from test_robustness import FakeR, em_folder, run_fake

ROOT = Path(__file__).resolve().parents[1]
CANONICAL_THREE_PHRASE = "Robust across three complementary differential abundance frameworks"


# ------------------------------------------------------------------ 1. Standards #4: da-robustness cross-method wording & _sealed_sha

def test_robustness_wording_honestly_reports_fewer_than_three_core_frameworks(tmp_path, monkeypatch):
    em = em_folder(tmp_path)

    # 1 framework: LinDA alone
    out_linda, _ = run_fake(
        tmp_path, monkeypatch, FakeR(), out="rob_linda", em=em,
        extra=["--methods", "linda", "--bootstrap-fits", "2", "--realization-fits", "1", "--prv-cuts", ""],
    )
    conc_linda = (out_linda / "cross_method_concordance.tsv").read_text()
    rep_linda = (out_linda / "robustness_report.md").read_text()
    assert CANONICAL_THREE_PHRASE not in conc_linda
    assert CANONICAL_THREE_PHRASE not in rep_linda
    assert "Single differential abundance framework evaluated (LinDA); three-framework concordance not assessed" in conc_linda
    assert "Single differential abundance framework evaluated (LinDA); three-framework concordance not assessed" in rep_linda
    assert "validated by" not in rep_linda.lower()

    # 2 frameworks: ANCOM-BC2 + LinDA
    out_two, _ = run_fake(
        tmp_path, monkeypatch, FakeR(), out="rob_two", em=em,
        extra=["--methods", "ancombc2,linda", "--bootstrap-fits", "2", "--realization-fits", "1", "--prv-cuts", ""],
    )
    conc_two = (out_two / "cross_method_concordance.tsv").read_text()
    rep_two = (out_two / "robustness_report.md").read_text()
    assert CANONICAL_THREE_PHRASE not in conc_two
    assert CANONICAL_THREE_PHRASE not in rep_two
    expected_two = (
        "Concordant across two evaluated differential abundance frameworks (ANCOM-BC2, LinDA); "
        "three-framework concordance requires ANCOM-BC2, ALDEx2 and LinDA"
    )
    assert expected_two in conc_two
    assert expected_two in rep_two

    # Optional MaAsLin 3 alone: must NOT claim three frameworks or "alongside the three core frameworks"
    out_m3, _ = run_fake(
        tmp_path, monkeypatch, FakeR(), out="rob_m3", em=em,
        extra=["--methods", "maaslin3", "--bootstrap-fits", "2", "--realization-fits", "1", "--prv-cuts", ""],
    )
    conc_m3 = (out_m3 / "cross_method_concordance.tsv").read_text()
    rep_m3 = (out_m3 / "robustness_report.md").read_text()
    assert CANONICAL_THREE_PHRASE not in conc_m3
    assert CANONICAL_THREE_PHRASE not in rep_m3
    assert "alongside the three core frameworks" not in conc_m3
    assert "alongside the three core frameworks" not in rep_m3
    assert "Single differential abundance framework evaluated (MaAsLin 3); three-framework concordance not assessed" in conc_m3
    assert "Single differential abundance framework evaluated (MaAsLin 3); three-framework concordance not assessed" in rep_m3

    # 2 core + MaAsLin 3 (3 total, missing ALDEx2): must NOT claim the three core frameworks ran
    out_2m3, _ = run_fake(
        tmp_path, monkeypatch, FakeR(), out="rob_2m3", em=em,
        extra=["--methods", "ancombc2,linda,maaslin3", "--bootstrap-fits", "2", "--realization-fits", "1", "--prv-cuts", ""],
    )
    conc_2m3 = (out_2m3 / "cross_method_concordance.tsv").read_text()
    rep_2m3 = (out_2m3 / "robustness_report.md").read_text()
    assert CANONICAL_THREE_PHRASE not in conc_2m3
    assert CANONICAL_THREE_PHRASE not in rep_2m3
    assert "alongside the three core frameworks" not in conc_2m3
    assert "alongside the three core frameworks" not in rep_2m3
    assert "ANCOM-BC2, LinDA, MaAsLin 3" in conc_2m3

    # All 3 core frameworks requested, but ALDEx2 primary failed -> only 2 primary frameworks actually ran
    out_fail1, _ = run_fake(
        tmp_path, monkeypatch, FakeR(fail={("aldex2", "primary")}), out="rob_fail1", em=em,
        extra=["--methods", "ancombc2,aldex2,linda", "--bootstrap-fits", "1", "--realization-fits", "1", "--prv-cuts", ""],
    )
    assert CANONICAL_THREE_PHRASE not in (out_fail1 / "cross_method_concordance.tsv").read_text()
    assert CANONICAL_THREE_PHRASE not in (out_fail1 / "robustness_report.md").read_text()

    # All 3 core frameworks succeed -> exact canonical phrase preserved
    out_all3, _ = run_fake(
        tmp_path, monkeypatch, FakeR(), out="rob_all3", em=em,
        extra=["--methods", "ancombc2,aldex2,linda", "--bootstrap-fits", "2", "--realization-fits", "1", "--prv-cuts", ""],
    )
    assert CANONICAL_THREE_PHRASE in (out_all3 / "cross_method_concordance.tsv").read_text()
    assert CANONICAL_THREE_PHRASE in (out_all3 / "robustness_report.md").read_text()


def test_sealed_sha_supports_nested_artifact_keys_without_keyerror(tmp_path, monkeypatch):
    # Real nested sealed artifact under imputations/
    taxa_dir = tmp_path / "taxa_em"
    (taxa_dir / "imputations").mkdir(parents=True)
    imp = taxa_dir / "imputations" / "counts_001.tsv"
    imp.write_text("feature_id\ts1\nf1\t5\n")
    manifest.begin(taxa_dir, "taxa-table")
    rec = manifest.seal(taxa_dir, ["imputations/counts_001.tsv"], {"step": "taxa-table"})
    want = rec["artifacts"]["imputations/counts_001.tsv"]
    assert rb._sealed_sha(imp, False, "count tables") == want
    assert rb.subset_sha(imp) == want

    # Fallback lookup when verify_file returns a nested key for a path in a folder with MANIFEST.json
    flat_dir = tmp_path / "flat"
    flat_dir.mkdir()
    f = flat_dir / "counts.tsv"
    f.write_text("feature_id\ts1\nf1\t1\n")
    (flat_dir / manifest.NAME).write_text("{}\n")
    monkeypatch.setattr(manifest, "verify_file", lambda path, what="files": {"artifacts": {"tables/counts.tsv": "deadbeef"}})
    assert rb._sealed_sha(f, False, "count tables") == "deadbeef"


# ------------------------------------------------------------------ 2 & 3. Spec #11 & #12: MEGAHIT preset + min_count & strict int

@pytest.mark.parametrize("preset", ["meta-sensitive", "meta-large"])
def test_megahit_preset_and_min_count_are_mutually_exclusive(tmp_path, preset):
    with pytest.raises(ValueError, match=r"megahit_preset and megahit_min_count are mutually exclusive"):
        assemble.validate_megahit_options(preset=preset, min_count=5)
    with pytest.raises(ValueError, match=r"megahit_preset and megahit_min_count are mutually exclusive"):
        config.load_config(None, {"mode": "dna", "assembler": "megahit", "megahit_preset": preset, "megahit_min_count": 5})
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("sample\tr1\tr2\n")
    fp_cfg = full_pipeline.load_full_config(None, {
        "domain": "environment", "mode": "dna", "outdir": str(tmp_path / "fp"),
        "from_stage": "assemble", "to_stage": "assemble",
        "assemble": {"assembler": "megahit", "megahit_preset": preset, "megahit_min_count": 5},
    })
    with pytest.raises(ValueError, match=r"megahit_preset and megahit_min_count are mutually exclusive"):
        full_pipeline._validate_full_config(fp_cfg, samples_path=sheet)


@pytest.mark.parametrize("bad_min_count", [
    3.9,
    3.0,
    math.inf,
    -math.inf,
    math.nan,
    True,
    False,
    0,
    -2,
    "3.9",
    "3.0",
    ".inf",
    "inf",
    "nan",
    "1e2",
    "-1",
    "0",
    "",
    "   ",
    [3],
])
def test_megahit_min_count_rejects_non_integers_and_non_positive_values(tmp_path, bad_min_count):
    with pytest.raises(ValueError, match=r"megahit_min_count"):
        assemble.validate_megahit_options(min_count=bad_min_count)
    yaml_cfg = tmp_path / "bad_mc.yaml"
    if bad_min_count == math.inf:
        yaml_cfg.write_text("mode: dna\nassembler: megahit\nmegahit_min_count: .inf\n")
        with pytest.raises(ValueError, match=r"megahit_min_count"):
            config.load_config(yaml_cfg)
    elif bad_min_count == 3.9:
        yaml_cfg.write_text("mode: dna\nassembler: megahit\nmegahit_min_count: 3.9\n")
        with pytest.raises(ValueError, match=r"megahit_min_count"):
            config.load_config(yaml_cfg)


def test_megahit_min_count_accepts_positive_integers_and_base10_strings():
    assert assemble.validate_megahit_options(min_count=1) == {"min_count": 1}
    assert assemble.validate_megahit_options(min_count=5) == {"min_count": 5}
    assert assemble.validate_megahit_options(min_count="5") == {"min_count": 5}
    assert assemble.validate_megahit_options(min_count=" +12 ") == {"min_count": 12}


# ------------------------------------------------------------------ 4. Spec #13: Mixed PE+SE PenguiN preserves mate pairing

def test_penguin_mixed_pool_merges_paired_mates_before_coassembly_mocked(tmp_path, monkeypatch):
    calls = []

    def fake_require(name):
        assert name == "penguin"

    def fake_run_timed(cmd, logfile):
        calls.append(cmd)
        subcmd = cmd[1]
        if subcmd == "mergereads":
            out_db = Path(cmd[4])
            out_db.parent.mkdir(parents=True, exist_ok=True)
            out_db.write_text("pe_seq")
            Path(f"{out_db}_h").write_text("pe_hdr")
            return {"max_rss_gb": 1.2, "wall": "0:00:05"}
        if subcmd == "createdb":
            out_db = Path(cmd[3])
            out_db.parent.mkdir(parents=True, exist_ok=True)
            out_db.write_text("se_seq")
            Path(f"{out_db}_h").write_text("se_hdr")
            return {"max_rss_gb": 0.8, "wall": "0:00:03"}
        if subcmd == "concatdbs":
            Path(cmd[4]).write_text("concat")
            return {"max_rss_gb": 0.5, "wall": "0:00:01"}
        if subcmd == "convert2fasta":
            Path(cmd[3]).write_text(">merged_pe\nACGT\n>se\nTGCA\n")
            return {"max_rss_gb": 0.4, "wall": "0:00:01"}
        if subcmd == "guided_nuclassemble":
            opt_idx = next(i for i, tok in enumerate(cmd) if tok.startswith("-"))
            in_files = [Path(x) for x in cmd[2:opt_idx - 2]]
            assert len(in_files) == 1
            assert in_files[0].read_text() == ">merged_pe\nACGT\n>se\nTGCA\n"
            out_fa = Path(cmd[opt_idx - 2])
            out_fa.parent.mkdir(parents=True, exist_ok=True)
            out_fa.write_text(">c1\n" + "ACGT" * 80 + "\n")
            return {"max_rss_gb": 2.5, "wall": "0:01:10"}
        raise AssertionError(f"unexpected penguin subcommand: {cmd}")

    monkeypatch.setattr(assemble, "require", fake_require)
    monkeypatch.setattr(assemble, "run_timed", fake_run_timed)

    r1, r2, rs = tmp_path / "r1.fq", tmp_path / "r2.fq", tmp_path / "rs.fq"
    r1.write_text("@a/1\nAAAA\n+\nIIII\n")
    r2.write_text("@a/2\nTTTT\n+\nIIII\n")
    rs.write_text("@b\nCCCC\n+\nIIII\n")

    fa, res = assemble.assemble("penguin", {"r1": r1, "r2": r2, "s": rs}, tmp_path / "p_mix", 8, 16, min_contig_len=250)
    assert fa.exists()
    subcmds = [c[1] for c in calls]
    assert subcmds[0] == "mergereads"
    assert calls[0][2:4] == [str(r1), str(r2)]
    assert "createdb" in subcmds and "convert2fasta" in subcmds and subcmds[-1] == "guided_nuclassemble"
    assert res["max_rss_gb"] == 2.5
    assert res["wall"] == "0:01:21"
    # Temporary merged FASTA and intermediate DBs are cleaned up
    leftover = [p.name for p in (tmp_path / "p_mix" / "penguin").iterdir()]
    assert leftover == ["contigs.fasta"]


@pytest.mark.skipif(shutil.which("penguin") is None, reason="penguin not on PATH")
def test_penguin_mixed_pool_preserves_short_mate_overlap_on_real_penguin(tmp_path):
    """18-bp mate overlap (< 22-mer / 14-aa k-mer): naive concatenation fails to assemble >= 300 bp,
    whereas mate-preserving mixed PenguiN assembly merges R1+R2 via `penguin mergereads` and co-assembles with SE."""
    rng = random.Random(42)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    orf = "ATG" + "".join(rng.choices(codons, k=119))  # 360 bp coding ORF
    rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    r1, r2, rs = tmp_path / "r1.fq", tmp_path / "r2.fq", tmp_path / "rs.fq"
    r1.write_text(f"@p1/1\n{orf[0:135]}\n+\n{'I' * 135}\n")
    r2.write_text(f"@p1/2\n{rc(orf[117:252])}\n+\n{'I' * 135}\n")  # 18-bp overlap with R1
    rs.write_text(f"@s0\n{orf[200:360]}\n+\n{'I' * 160}\n")       # overlaps R2, bridges to 360 bp only if R1+R2 merge

    fa, _ = assemble.assemble("penguin", {"r1": r1, "r2": r2, "s": rs}, tmp_path / "real_mix", 2, 4, min_contig_len=300)
    text = fa.read_text().strip()
    assert len(text) > 300, "expected >=300 bp co-assembled contig when paired-end mate relationship is preserved"


# ------------------------------------------------------------------ 5. Spec #14: README default DNA assembler consistency

def test_readme_consistently_documents_penguin_as_dna_default_assembler():
    readme = (ROOT / "wiki" / "Reference.md").read_text()
    assert assemble.choose_assembler({"assembler": "auto", "mode": "dna"}) == "penguin"
    # Old contradictory claims that MEGAHIT is the --mode dna default must be gone
    assert "DNA mode uses MEGAHIT by default" not in readme
    assert "MEGAHIT (default for `--mode dna`)" not in readme
    assert "MEGAHIT (`--mode dna`)" not in readme
    assert "RNA: rnaSPAdes / DNA: MEGAHIT" not in readme
    assert "(`--mode dna`,\nassembler MEGAHIT)" not in readme
    # PenguiN must be documented in prose AND in the memory estimation table with MEMORY_MODEL numbers
    assert "RNA: rnaSPAdes / DNA: PenguiN" in readme
    peng_mem = assemble.MEMORY_MODEL["penguin"]
    assert f"{peng_mem['base_gb']:.1f} GB + {peng_mem['per_million_gb']:.1f} GB" in readme or (
        f"{peng_mem['base_gb']:g} GB + {peng_mem['per_million_gb']:g} GB" in readme
    )


# ------------------------------------------------------------------ 6 & 7. Standards #5 & #6: um-fragments corrupt .gz & 0x1e numeric

def _require_helper():
    if not native.enabled():
        pytest.skip(f"native helpers disabled ({native.ENV_SWITCH}=0)")
    exe = native.find(fr.HELPER)
    if exe is None:
        pytest.skip("um-fragments binary is not built")
    return exe


@pytest.mark.parametrize("raw_fn", [
    lambda gz, line: b"\x00",
    lambda gz, line: b"\x00\x00",
    lambda gz, line: b"\x00" + gz(line),
    lambda gz, line: gz(line) + b"\x01",
])
def test_corrupt_gzip_rejected_by_both_python_and_native_helper(tmp_path, monkeypatch, raw_fn):
    _require_helper()
    bad_cfr = tmp_path / "corrupt.cfr.tsv.gz"
    bad_cfr.write_bytes(raw_fn(gzip.compress, b"a\tNC_1\t562\t50\t0\t30\n"))
    bad_k2 = tmp_path / "corrupt.k2.out.gz"
    bad_k2.write_bytes(raw_fn(gzip.compress, b"C\tr1\t562\t100\t562:66\n"))

    monkeypatch.setenv(native.ENV_SWITCH, "0")
    with pytest.raises((gzip.BadGzipFile, EOFError, OSError)):
        extract.parse_centrifuge(bad_cfr)
    with pytest.raises((gzip.BadGzipFile, EOFError, OSError)):
        extract.parse_kraken2(bad_k2)

    monkeypatch.setenv(native.ENV_SWITCH, "1")
    with pytest.raises(StepError, match="um-fragments failed"):
        extract.parse_centrifuge(bad_cfr)
    with pytest.raises(StepError, match="um-fragments failed"):
        extract.parse_kraken2(bad_k2)


def test_valid_zero_padded_multimember_gzip_matches_between_python_and_native(tmp_path, monkeypatch):
    _require_helper()
    good_gz = tmp_path / "padded.cfr.tsv.gz"
    good_gz.write_bytes(
        gzip.compress(b"a\tNC_1\t562\t50\t0\t30\n")
        + b"\x00\x00"
        + gzip.compress(b"b\tunclassified\t0\t0\t0\t0\n")
        + b"\x00\x00\x00"
    )
    monkeypatch.setenv(native.ENV_SWITCH, "0")
    py_res = extract.parse_centrifuge(good_gz, min_score=10, min_hitlen=10)
    monkeypatch.setenv(native.ENV_SWITCH, "1")
    rs_res = extract.parse_centrifuge(good_gz, min_score=10, min_hitlen=10)
    assert py_res == rs_res and py_res[:4] == extract.Parsed({"b"}, 2, 1, 0)[:4]


@pytest.mark.parametrize("sep", ["\x1c", "\x1d", "\x1e", "\x1f"])
def test_ascii_record_separators_in_numeric_fields_raise_identical_valueerror(tmp_path, monkeypatch, sep):
    _require_helper()
    # 1. Centrifuge score and hitLength fields
    for line, ms, mh in (
        (f"r1\tNC_1\t562\t{sep}12\t0\t30\n", 10, 0),
        (f"r1\tNC_1\t562\t12{sep}\t0\t30\n", 10, 0),
        (f"r1\tNC_1\t562\t50\t0\t{sep}30\n", 0, 10),
    ):
        p = tmp_path / "bad_num.cfr.tsv"
        p.write_text(line, encoding="utf-8")
        monkeypatch.setenv(native.ENV_SWITCH, "0")
        with pytest.raises(ValueError) as py_exc:
            extract.parse_centrifuge(p, min_score=ms, min_hitlen=mh)
        monkeypatch.setenv(native.ENV_SWITCH, "1")
        with pytest.raises(ValueError) as rs_exc:
            extract.parse_centrifuge(p, min_score=ms, min_hitlen=mh)
        assert str(py_exc.value) == str(rs_exc.value)

    # 2. SAM flag and AS:i:<score> fields via run_bowtie2
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    bt2 = bindir / "bowtie2"
    sam_file = tmp_path / "bad.sam"
    bt2.write_text(f"#!/bin/sh\ncat '{sam_file}'\necho '1 reads; of these:' >&2\n")
    bt2.chmod(bt2.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    s2f = {"ref|B": "ns|B|same"}

    for sam_text in (
        f"r1\t{sep}0\tref|B\t1\t42\t100M\t*\t0\t0\tACGT\tIIII\tAS:i:0\n",
        f"r1\t0\tref|B\t1\t42\t100M\t*\t0\t0\tACGT\tIIII\tAS:i:{sep}12\n",
    ):
        sam_file.write_text(sam_text, encoding="utf-8")
        monkeypatch.setenv(native.ENV_SWITCH, "0")
        with pytest.raises(ValueError) as py_exc:
            fr.run_bowtie2(tmp_path / "idx", tmp_path / "r1.fq", None, tmp_path / "bt2_py.log", 1, "",
                           lambda fh: fr.count_classes(fh, s2f))
        monkeypatch.setenv(native.ENV_SWITCH, "1")
        with pytest.raises(ValueError) as rs_exc:
            fr.run_bowtie2(tmp_path / "idx", tmp_path / "r1.fq", None, tmp_path / "bt2_rs.log", 1, "",
                           lambda fh: fr.count_classes(fh, s2f))
        assert str(py_exc.value) == str(rs_exc.value)
