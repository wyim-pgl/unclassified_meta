"""Unit tests that need no external tools."""
from collections import Counter
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import assemble, classify, cli, config, extract, readback, summarize
from unclassified_meta.io_utils import normalise_read_id


def test_normalise_read_id_strips_mate_suffix_and_comment():
    assert normalise_read_id("@read1/1 extra") == "read1"
    assert normalise_read_id("read1/2") == "read1"
    assert normalise_read_id("@r/3") == "r/3"


def test_kraken2_parser_counts_classified_and_unclassified(tmp_path):
    f = tmp_path / "k.out"
    f.write_text("C\tr1\t2\t100\t2:66\nU\tr2\t0\t100\t0:66\nU\tr3/1\t0\t100\t0:66\n")
    ids, total, classified, low, _ = extract.parse_kraken2(f)
    assert ids == {"r2", "r3"} and total == 3 and classified == 1


def test_kraken2_parser_rejects_report_file(tmp_path):
    f = tmp_path / "k.report"
    f.write_text(" 50.00\t10\t10\tU\t0\tunclassified\n")
    with pytest.raises(ValueError, match="per-read"):
        extract.parse_kraken2(f)


def test_centrifuge_parser_read_with_any_hit_is_classified(tmp_path):
    f = tmp_path / "c.out"
    f.write_text("readID\tseqID\ttaxID\tscore\n"
                 "a\tunclassified\t0\t0\n"
                 "b\tNC_1\t562\t900\n"
                 "c\tunclassified\t0\t0\n"
                 "c\tNC_2\t10239\t500\n")
    ids, total, classified, low, _ = extract.parse_centrifuge(f)
    assert ids == {"a"} and total == 3 and classified == 2


def test_filter_fastq_keeps_listed_reads(tmp_path):
    src = tmp_path / "r.fq"
    src.write_text("@a/1\nACGT\n+\nIIII\n@b/1\nCCCC\n+\nIIII\n")
    dst = tmp_path / "o.fq.gz"
    assert extract.filter_fastq(src, dst, {"b"}) == 1


def test_merged_cover_merges_overlaps_and_reverse_intervals():
    assert classify.merged_cover([(1, 100), (50, 150), (300, 201)]) == 250
    assert classify.merged_cover([]) == 0


def test_parse_blast_cover_and_thresholds(tmp_path):
    f = tmp_path / "b.tsv"
    f.write_text("c1\tref\t95.0\t200\t400\t1\t200\t1e-50\t300\tref title\n"
                 "c1\tref\t90.0\t150\t400\t201\t350\t1e-30\t200\tref title\n"
                 "c2\tref\t70.0\t300\t300\t1\t300\t1e-40\t250\tref title\n")
    hits = classify.parse_blast(f, min_identity=85)
    assert set(hits) == {"c1"}
    assert hits["c1"]["cover"] == pytest.approx(350 / 400)
    assert hits["c1"]["title"] == "ref title"


def test_kraken_category_walks_lineage():
    parent = {"1": "1", "2759": "1", "33090": "2759", "3398": "33090", "10239": "1", "12345": "10239"}
    assert classify.kraken_category("3398", parent) == "plant"
    assert classify.kraken_category("12345", parent) == "virus"
    assert classify.kraken_category("999", parent) == "other"


def test_category_counts_adds_not_assembled():
    out = readback.category_counts(Counter({"c1": 6, "c2": 2}), {"c1": "virus", "c2": "host:h"}, 10)
    assert out == {"virus": 6, "host:h": 2, "not_assembled": 2}
    with pytest.raises(ValueError):
        readback.category_counts(Counter({"c1": 11}), {"c1": "virus"}, 10)


def test_read_category_table_fractions_sum_to_one_and_scale():
    inputs = pd.DataFrame([{"sample": "S", "reads_used": 10, "unclassified_reads": 100}])
    t = summarize.read_category_table(inputs, {"S": {"virus": 6, "host:h": 2, "not_assembled": 2}})
    fr = [c for c in t.columns if c.startswith("frac_")]
    assert t[fr].sum(axis=1).iloc[0] == pytest.approx(1.0)
    assert t["est_virus"].iloc[0] == 60


def test_memory_warning_when_estimate_exceeds_limit():
    assert assemble.memory_warning("rnaspades", 1_000, 64) is None
    assert assemble.memory_warning("rnaspades+rnaviralspades", 1_000, 64) is None
    w = assemble.memory_warning("rnaspades", 500_000_000, 16)
    assert w and "--subsample" in w


def test_choose_assembler_modes_and_merged_rna():
    assert assemble.choose_assembler({"assembler": "auto", "mode": "rna"}) == "rnaspades"
    assert assemble.choose_assembler({"assembler": "auto", "mode": "dna"}) == "penguin"
    assert assemble.choose_assembler({"assembler": "penguin", "mode": "dna"}) == "penguin"
    assert assemble.choose_assembler({"assembler": "megahit", "mode": "dna"}) == "megahit"
    assert assemble.choose_assembler({"assembler": "rnaviralspades", "mode": "rna"}) == "rnaviralspades"
    assert assemble.choose_assembler({"assembler": "rnaspades+rnaviralspades", "mode": "rna"}) == "rnaspades+rnaviralspades"
    args = cli.build_parser().parse_args([
        "run", "--input-dir", "in", "--host", "h=h.fa", "--assembler", "rnaspades+rnaviralspades",
    ])
    assert cli._cfg(args)["assembler"] == "rnaspades+rnaviralspades"
    with pytest.raises(ValueError):
        assemble.choose_assembler({"assembler": "cdhit", "mode": "rna"})


def test_assemble_merged_rna_keeps_all_contigs_without_cdhit(tmp_path, monkeypatch):
    calls = []

    def fake_require(name):
        assert name == "spades.py"

    def fake_run_timed(cmd, logfile):
        calls.append(cmd)
        out_dir = Path(cmd[cmd.index("-o") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        if "--rna" in cmd:
            (out_dir / "transcripts.fasta").write_text(">NODE_1\nAAAAACCCCCGGGGG\n")
            return {"max_rss_gb": 5.5, "wall": "0:10:30"}
        assert "--rnaviral" in cmd
        # Same header NODE_1 and identical sequence plus a unique contig: must NOT be collapsed by CD-HIT.
        (out_dir / "contigs.fasta").write_text(">NODE_1\nAAAAACCCCCGGGGG\n>NODE_2\nTTTTTGGGGGCCCCC\n")
        return {"max_rss_gb": 7.2, "wall": "05:45.40"}

    monkeypatch.setattr(assemble, "require", fake_require)
    monkeypatch.setattr(assemble, "run_timed", fake_run_timed)

    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@r\nACGT\n+\nIIII\n")
    r2.write_text("@r\nACGT\n+\nIIII\n")
    fa, res = assemble.assemble("rnaspades+rnaviralspades", {"r1": r1, "r2": r2, "s": None}, tmp_path / "asm", 8, 32)
    assert len(calls) == 2
    assert res == {"max_rss_gb": 7.2, "wall": "0:16:15"}

    out_fa = tmp_path / "contigs.fa"
    map_tsv = tmp_path / "contig_names.tsv"
    kept = assemble.filter_and_rename(fa, out_fa, map_tsv, 10)
    assert kept == 3
    lines = map_tsv.read_text().splitlines()
    assert lines[0] == "contig\tassembler_name\tlength"
    names = [l.split("\t")[1] for l in lines[1:]]
    assert names == ["rnaspades:NODE_1", "rnaviralspades:NODE_1", "rnaviralspades:NODE_2"]


def test_subsample_parsing():
    assert config.parse_subsample("all") is None
    assert config.parse_subsample("2e6") == 2_000_000
    assert config.load_config(None)["subsample"] == 1_000_000


def test_detect_samples_pairs_and_classifier_outputs(tmp_path):
    for n in ("A_R1.fastq.gz", "A_R2.fastq.gz", "B_1.fq.gz", "B_2.fq.gz", "C.fastq.gz"):
        (tmp_path / n).write_bytes(b"")
    (tmp_path / "A.kraken2").write_text("U\tr\t0\t1\t0:1\n")
    (tmp_path / "A.report").write_text(" 1.0\t1\t1\tU\t0\tunclassified\n")
    (tmp_path / "B.centrifuge").write_text("readID\tseqID\ttaxID\tscore\n")
    s = {x.name: x for x in config.detect_samples(tmp_path)}
    assert set(s) == {"A", "B", "C"}
    assert s["A"].paired and s["A"].classifier == "kraken2"
    assert s["B"].classifier == "centrifuge" and s["C"].classifier == "none" and not s["C"].paired


def test_missing_references_fail_early(tmp_path):
    cfg = config.load_config(None, {"references": {"refs_dir": str(tmp_path)}})
    with pytest.raises(ValueError, match="download-refs"):
        config.check_references(cfg)


def test_megahit_options_cli_validation_and_forwarding(tmp_path, monkeypatch):
    from unclassified_meta import full_pipeline

    calls = []

    def fake_require(name):
        assert name == "megahit"

    def fake_run_timed(cmd, logfile):
        calls.append(cmd)
        out_dir = Path(cmd[cmd.index("-o") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "final.contigs.fa").write_text(">k141_1\n" + "ACGT" * 80 + "\n")
        return {"max_rss_gb": 1.2, "wall": "0:02:00"}

    monkeypatch.setattr(assemble, "require", fake_require)
    monkeypatch.setattr(assemble, "run_timed", fake_run_timed)

    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@r\nACGT\n+\nIIII\n")
    r2.write_text("@r\nACGT\n+\nIIII\n")

    # 1. Default call keeps exact MEGAHIT command without extra flags
    assemble.assemble("megahit", {"r1": r1, "r2": r2, "s": None}, tmp_path / "asm_default", 8, 32)
    assert "--k-list" not in calls[-1]
    assert "--min-count" not in calls[-1]
    assert "--presets" not in calls[-1]

    # 2. Explicit --k-list + --min-count and --presets + --min-count
    assemble.assemble(
        "megahit", {"r1": r1, "r2": r2, "s": None}, tmp_path / "asm_tuned", 16, 64,
        megahit_opts={"k_list": " 29, 57, 85, 113, 141 ", "min_count": 3},
    )
    cmd = calls[-1]
    assert cmd[cmd.index("--k-list") + 1] == "29,57,85,113,141"
    assert cmd[cmd.index("--min-count") + 1] == "3"

    assemble.assemble(
        "megahit", {"r1": r1, "r2": r2, "s": None}, tmp_path / "asm_preset", 16, 64,
        megahit_opts={"preset": "meta-large"},
    )
    cmd = calls[-1]
    assert cmd[cmd.index("--presets") + 1] == "meta-large"
    assert "--min-count" not in cmd

    # 3. Validation rejects invalid k-lists, bad min_count, preset conflicts, and non-megahit assembler
    for bad_k in ("28,55", "13,29", "29,59", "57,29", "29,257", "abc"):
        with pytest.raises(ValueError):
            assemble.validate_megahit_options(k_list=bad_k)
    with pytest.raises(ValueError):
        assemble.validate_megahit_options(min_count=0)
    with pytest.raises(ValueError):
        assemble.validate_megahit_options(preset="meta-large", k_list="29,57")
    with pytest.raises(ValueError):
        assemble.validate_megahit_options(preset="meta-large", min_count=3)
    with pytest.raises(ValueError):
        config.load_config(None, {"mode": "rna", "megahit_min_count": 3})
    with pytest.raises(ValueError):
        config.load_config(None, {"mode": "dna", "megahit_min_count": 3})  # auto -> penguin, not megahit

    # 4. CLI `run --assembler megahit` parsing and `full-pipeline` Stage 3 forwarding
    args = cli.build_parser().parse_args([
        "run", "--mode", "dna", "--assembler", "megahit", "--input-dir", "in", "--host", "h=h.fa",
        "--megahit-k-list", "29,57,85,113,141", "--megahit-min-count", "3",
    ])
    cfg = cli._cfg(args)
    assert cfg["megahit_k_list"] == "29,57,85,113,141"
    assert cfg["megahit_min_count"] == 3
    assert cfg["megahit_preset"] is None

    forwarded = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: forwarded.append(argv))
    fp_cfg = full_pipeline.load_full_config(None, {
        "domain": "environment", "mode": "dna",
        "from_stage": "assemble", "to_stage": "assemble",
        "outdir": str(tmp_path / "fp_out"),
        "assemble": {"assembler": "megahit", "megahit_k_list": "29,57,85,113,141", "megahit_min_count": 3},
    })
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample\tr1\tr2\nS1\t{r1}\t{r2}\n")
    full_pipeline._run_stage3_assemble(
        fp_cfg, tmp_path / "fp_out" / "03_run", sheet, None, tmp_path / "fp.log", lambda *a: None
    )
    assert len(forwarded) == 1
    assert "--megahit-k-list" in forwarded[0]
    assert forwarded[0][forwarded[0].index("--megahit-k-list") + 1] == "29,57,85,113,141"
    assert forwarded[0][forwarded[0].index("--megahit-min-count") + 1] == "3"


def test_penguin_assembler_paired_single_and_mixed_pools(tmp_path, monkeypatch):
    calls = []
    seen_mixed_fasta = []

    def fake_require(name):
        assert name == "penguin"

    def fake_run_timed(cmd, logfile):
        calls.append(cmd)
        subcmd = cmd[1]
        if subcmd == "mergereads":
            out_db = Path(cmd[4])
            out_db.parent.mkdir(parents=True, exist_ok=True)
            out_db.write_text("pe_db")
            Path(f"{out_db}_h").write_text("pe_h")
            return {"max_rss_gb": 1.1, "wall": "0:00:05"}
        if subcmd == "createdb":
            out_db = Path(cmd[3])
            out_db.parent.mkdir(parents=True, exist_ok=True)
            out_db.write_text("se_db")
            Path(f"{out_db}_h").write_text("se_h")
            return {"max_rss_gb": 0.6, "wall": "0:00:02"}
        if subcmd == "concatdbs":
            Path(cmd[4]).write_text("all_db")
            return {"max_rss_gb": 0.5, "wall": "0:00:01"}
        if subcmd == "convert2fasta":
            Path(cmd[3]).write_text(">pe_merged\nAAAATTTT\n>se\nCCCC\n")
            return {"max_rss_gb": 0.4, "wall": "0:00:01"}
        # Positional layout: penguin guided_nuclassemble <in...> <out_fa> <tmp_dir> [opts...]
        opt_idx = next(i for i, tok in enumerate(cmd) if tok.startswith("-"))
        out_fa = Path(cmd[opt_idx - 2])
        inputs = [Path(x) for x in cmd[2:opt_idx - 2]]
        if len(inputs) == 1 and "mixed_pool" in inputs[0].name:
            seen_mixed_fasta.append(inputs[0].read_text())
        out_fa.parent.mkdir(parents=True, exist_ok=True)
        out_fa.write_text(">p1\n" + "ACGT" * 90 + "\n")
        return {"max_rss_gb": 2.4, "wall": "0:01:15"}

    monkeypatch.setattr(assemble, "require", fake_require)
    monkeypatch.setattr(assemble, "run_timed", fake_run_timed)

    r1, r2, rs = tmp_path / "r1.fq", tmp_path / "r2.fq", tmp_path / "rs.fq"
    r1.write_text("@a/1\nAAAA\n+\nIIII\n")
    r2.write_text("@a/2\nTTTT\n+\nIIII\n")
    rs.write_text("@b\nCCCC\n+\nIIII\n")

    # Paired-end pool
    fa, _ = assemble.assemble("penguin", {"r1": r1, "r2": r2, "s": None}, tmp_path / "p_pe", 16, 64, min_contig_len=300)
    assert fa.exists()
    cmd = calls[-1]
    assert cmd[:4] == ["penguin", "guided_nuclassemble", str(r1), str(r2)]
    assert cmd[cmd.index("--min-contig-len") + 1] == "300"
    assert cmd[cmd.index("--threads") + 1] == "16"
    assert cmd[cmd.index("--split-memory-limit") + 1] == "51G"
    assert cmd[cmd.index("--remove-tmp-files") + 1] == "1"

    # Single-end pool
    assemble.assemble("penguin", {"r1": None, "r2": None, "s": rs}, tmp_path / "p_se", 8, 16, min_contig_len=200)
    cmd = calls[-1]
    assert cmd[:3] == ["penguin", "guided_nuclassemble", str(rs)]
    assert cmd[cmd.index("--min-contig-len") + 1] == "200"

    # Mixed paired + single pool merges paired mates via `penguin mergereads` before co-assembly and cleans up
    calls.clear()
    assemble.assemble("penguin", {"r1": r1, "r2": r2, "s": rs}, tmp_path / "p_mix", 8, 16, min_contig_len=250)
    assert calls[0][:4] == ["penguin", "mergereads", str(r1), str(r2)]
    assert len(seen_mixed_fasta) == 1
    assert seen_mixed_fasta[0] == ">pe_merged\nAAAATTTT\n>se\nCCCC\n"
    assert [p.name for p in (tmp_path / "p_mix" / "penguin").iterdir()] == ["contigs.fasta"]


@pytest.mark.network
def test_download_refs_dry_run_lists_all_sources(tmp_path):
    from unclassified_meta import refs
    try:
        rows = refs.plan(tmp_path / "refs")
    except OSError as e:
        pytest.skip(f"no network: {e}")
    names = {r[0] for r in rows}
    assert {"refseq_viral_genomic", "refseq_viral_protein", "silva", "rfam_5.8S", "sprot_viridiplantae"} <= names
    assert any(r[1].endswith(".1.genomic.fna.gz") for r in rows)
    assert not (tmp_path / "refs" / "viral" / "refseq_viral.fna").exists()   # nothing downloaded
