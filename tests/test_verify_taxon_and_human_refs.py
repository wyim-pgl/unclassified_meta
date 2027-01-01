"""Tests for human T2T-CHM13v2.0 decoy support (`refs`, `config`, `taxa`) and `verify-taxon` competitive BLAST."""
from __future__ import annotations

import gzip
import json
import logging
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import cli, config, manifest, refs, verify_taxon


def _has_blast() -> bool:
    return bool(shutil.which("makeblastdb") and shutil.which("blastn"))


def _dummy_refs_dir(base: Path) -> Path:
    r = base / "refs"
    for sub, fname in (("viral", "refseq_viral.fna"), ("rrna", "plant_rrna.fasta")):
        d = r / sub
        d.mkdir(parents=True, exist_ok=True)
        (d / fname).write_text(">seq1\nACGTACGTACGT\n")
    (r / "viral/refseq_viral_protein.dmnd").write_bytes(b"dmnd")
    p = r / "protein"
    p.mkdir(parents=True, exist_ok=True)
    (p / "sprot_viridiplantae.dmnd").write_bytes(b"dmnd")
    return r


def test_human_t2t_download_refs_and_config_autodiscovery(tmp_path):
    human_gz = tmp_path / "t2t.fna.gz"
    with gzip.open(human_gz, "wt") as fh:
        fh.write(">NC_060925.1 Homo sapiens T2T-CHM13v2.0 chr1\nACGTACGTACGTACGTACGTACGT\n")

    refs_dir = _dummy_refs_dir(tmp_path)
    vt = refs.download_refs(refs_dir, only=("human",), human_fasta=human_gz)
    assert vt.is_file()
    human_fa = refs_dir / refs.HUMAN_T2T_REL
    assert human_fa.is_file()
    rec = manifest.verify(refs_dir / "human", required=["human_t2t_chm13v2.fna"])
    assert rec["source_mode"] == "local_fasta"
    assert "accession" not in rec
    assert rec["input_sha256"] == manifest.sha256(human_gz)
    assert rec["input_filename"] == "t2t.fna.gz"
    vt_text = vt.read_text()
    assert "human_t2t_chm13v2" in vt_text
    assert "user-provided FASTA" in vt_text
    assert refs.HUMAN_T2T_ACCESSION not in vt_text

    # Human-domain config without explicit --host automatically picks up refs_dir/human/human_t2t_chm13v2.fna.
    cfg = config.load_config(None, overrides={"domain": "human", "references": {"refs_dir": str(refs_dir)}})
    assert cfg["references"]["host"] == [{"name": "human", "fasta": str(human_fa)}]
    config.check_references(cfg)

    # Plant-domain config does not silently attach the human genome when host is unset.
    cfg_plant = config.load_config(None, overrides={"domain": "plant", "references": {"refs_dir": str(refs_dir)}})
    assert cfg_plant["references"]["host"] == []

    # Without T2T bundled, human domain failure includes actionable GCF_009914755.1 guidance.
    refs_no_human = _dummy_refs_dir(tmp_path / "no_human")
    cfg_missing = config.load_config(None, overrides={"domain": "human", "references": {"refs_dir": str(refs_no_human)}})
    with pytest.raises(ValueError, match="GCF_009914755.1"):
        config.check_references(cfg_missing)

    guide = refs.human_decoy_guidance(domain="plant", has_human_host=False, human_pct=19.0)
    assert guide and "download-refs --only human" in guide

    # seal-refs also adopts an existing human FASTA when present alongside viral/rrna/protein.
    (refs_dir / "viral/refseq_viral.fna").write_text(">v1\nACGTACGT\n")
    (refs_dir / "rrna/plant_rrna.fasta").write_text(">r1\nACGTACGT\n")
    if _has_blast():
        vt2 = refs.seal_refs(refs_dir, versions={"human_t2t_chm13v2": "CHM13v2.0"})
        assert "human_t2t_chm13v2" in vt2.read_text()


def test_human_fasta_cache_invalidation_and_mode_switch(tmp_path, monkeypatch):
    refs_dir = _dummy_refs_dir(tmp_path)
    fa_a = tmp_path / "human_a.fa"
    fa_b = tmp_path / "human_b.fa.gz"
    seq_a = ">chrA\nACGTACGTACGTACGT\n"
    seq_b = ">chrB\nTTTTTTTTCCCCCCCC\n>chrB2\nGGGGAAAA\n"
    fa_a.write_text(seq_a)
    with gzip.open(fa_b, "wt") as fh:
        fh.write(seq_b)

    out_h = refs_dir / refs.HUMAN_T2T_REL
    vt = refs.download_refs(refs_dir, only=("human",), human_fasta=fa_a)
    assert out_h.read_text() == seq_a
    rec_a = manifest.verify(refs_dir / "human", required=[out_h.name])
    assert rec_a["source_mode"] == "local_fasta"
    assert "accession" not in rec_a
    assert rec_a["input_sha256"] == manifest.sha256(fa_a)
    human_row_a = [l for l in vt.read_text().splitlines() if l.startswith("human_t2t_chm13v2\t")][0]
    assert "user-provided FASTA" in human_row_a
    assert "human_a.fa" in human_row_a
    assert refs.HUMAN_T2T_ACCESSION not in human_row_a

    # Rerunning with the exact same FASTA reuses the staged output without rewriting it.
    mtime_a = out_h.stat().st_mtime_ns
    refs.download_refs(refs_dir, only=("human",), human_fasta=fa_a)
    assert out_h.stat().st_mtime_ns == mtime_a

    # Passing a different --human-fasta (A -> B) must invalidate the cache and replace the output.
    vt_b = refs.download_refs(refs_dir, only=("human",), human_fasta=fa_b)
    assert out_h.read_text() == seq_b
    rec_b = manifest.verify(refs_dir / "human", required=[out_h.name])
    assert rec_b["source_mode"] == "local_fasta"
    assert "accession" not in rec_b
    assert rec_b["input_sha256"] == manifest.sha256(fa_b)
    assert rec_b["input_filename"] == "human_b.fa.gz"
    human_row_b = [l for l in vt_b.read_text().splitlines() if l.startswith("human_t2t_chm13v2\t")][0]
    assert "human_b.fa.gz" in human_row_b
    assert manifest.sha256(fa_b)[:12] in human_row_b
    assert refs.HUMAN_T2T_ACCESSION not in human_row_b

    # Editing the same --human-fasta path in place also triggers a rebuild.
    seq_b_mod = ">chrB_mod\nACACACACACACACAC\n"
    with gzip.open(fa_b, "wt") as fh:
        fh.write(seq_b_mod)
    refs.download_refs(refs_dir, only=("human",), human_fasta=fa_b)
    assert out_h.read_text() == seq_b_mod
    rec_b_mod = manifest.verify(refs_dir / "human", required=[out_h.name])
    assert rec_b_mod["input_sha256"] == manifest.sha256(fa_b)

    # Switching from local FASTA to official NCBI download replaces the output and records GCF_009914755.1.
    seq_ncbi = ">NC_060925.1 official\nGGGGTTTTAAAACCCC\n"
    monkeypatch.setattr(refs, "size_check", lambda *a, **k: None)
    monkeypatch.setattr(refs, "plan", lambda *a, **k: [])
    monkeypatch.setattr(refs, "upstream_md5_from_manifest", lambda *a, **k: "0" * 32)

    def fake_download(url, dest, **kwargs):
        dest.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(dest, "wt") as fh:
            fh.write(seq_ncbi)
        return dest

    monkeypatch.setattr(refs, "download", fake_download)
    vt_ncbi = refs.download_refs(refs_dir, only=("human",))
    assert out_h.read_text() == seq_ncbi
    rec_ncbi = manifest.verify(refs_dir / "human", required=[out_h.name])
    assert rec_ncbi["source_mode"] == "ncbi"
    assert rec_ncbi["accession"] == refs.HUMAN_T2T_ACCESSION
    human_row_ncbi = [l for l in vt_ncbi.read_text().splitlines() if l.startswith("human_t2t_chm13v2\t")][0]
    assert f"T2T-CHM13v2.0 ({refs.HUMAN_T2T_ACCESSION})" in human_row_ncbi

    # Switching back from official NCBI download to local FASTA replaces it and drops GCF_009914755.1.
    vt_back = refs.download_refs(refs_dir, only=("human",), human_fasta=fa_a)
    assert out_h.read_text() == seq_a
    rec_back = manifest.verify(refs_dir / "human", required=[out_h.name])
    assert rec_back["source_mode"] == "local_fasta"
    assert "accession" not in rec_back
    human_row_back = [l for l in vt_back.read_text().splitlines() if l.startswith("human_t2t_chm13v2\t")][0]
    assert "user-provided FASTA" in human_row_back
    assert refs.HUMAN_T2T_ACCESSION not in human_row_back


def test_upstream_md5_from_manifest_parser(monkeypatch):
    sample_manifest = (
        "abcdef0123456789abcdef0123456789  ./README.txt\n"
        "1234567890abcdef1234567890abcdef  ./GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz\n"
    )
    monkeypatch.setattr(refs, "fetch_text", lambda url: sample_manifest)
    assert refs.upstream_md5_from_manifest(refs.HUMAN_T2T_MD5_URL, refs.HUMAN_T2T_FILE) == \
        "1234567890abcdef1234567890abcdef"
    assert refs.upstream_md5_from_manifest(refs.HUMAN_T2T_MD5_URL, "missing.fna.gz") is None


@pytest.mark.skipif(not _has_blast(), reason="makeblastdb / blastn not available")
def test_verify_taxon_competitive_blast_e2e(tmp_path):
    rng = np.random.default_rng(42)
    bases = np.array(list("ACGT"))
    phyto_seq = "".join(rng.choice(bases, size=360))
    chloro_seq = "".join(rng.choice(bases, size=360))
    # Shared conserved region with SNVs closer to chloroplast than phytoplasma.
    conserved = "".join(rng.choice(bases, size=180))
    chloro_conserved = chloro_seq[:100] + conserved + chloro_seq[280:]
    mutated = list(conserved)
    for pos in range(0, 180, 12):
        mutated[pos] = {"A": "T", "T": "A", "C": "G", "G": "C"}[mutated[pos]]
    phyto_alt = phyto_seq[:100] + "".join(mutated) + phyto_seq[280:]

    target_fa = tmp_path / "phytoplasma.fa"
    comp_fa = tmp_path / "chloroplast.fa"
    target_fa.write_text(f">phyto_ref\n{phyto_seq}\n>phyto_homolog\n{phyto_alt}\n")
    comp_fa.write_text(f">cp_ref\n{chloro_seq}\n>cp_homolog\n{chloro_conserved}\n")

    # Mix FASTA and FASTQ.gz queries cleanly:
    # q1: true phytoplasma 150bp read
    # q2: chloroplast 150bp read (matches cp_homolog strictly better than phyto_homolog)
    # q3: identical 150bp tie inside a shared segment if both carry an exact copy
    shared = "".join(rng.choice(bases, size=150))
    with open(target_fa, "a") as fh:
        fh.write(f">phyto_shared\n{shared}\n")
    with open(comp_fa, "a") as fh:
        fh.write(f">cp_shared\n{shared}\n")

    q_fa = tmp_path / "queries.fa"
    q_fa.write_text(
        f">q_phyto\n{phyto_seq[40:190]}\n"
        f">q_cp_homolog\n{conserved[:150]}\n"
        f">q_tie\n{shared}\n"
        f">q_noise\n{'A' * 40 + 'C' * 40 + 'G' * 40}\n"
    )
    q_fq_gz = tmp_path / "extra.fq.gz"
    with gzip.open(q_fq_gz, "wt") as fh:
        fh.write(f"@q_cp_only/1 desc\n{chloro_seq[30:180]}\n+\n{'I' * 150}\n")

    outdir = tmp_path / "vt_out"
    rc = cli.main([
        "verify-taxon",
        "--query", str(q_fa),
        "--query", str(q_fq_gz),
        "--target", f"phytoplasma={target_fa}",
        "--competitor", f"chloroplast={comp_fa}",
        "--min-identity", "85",
        "--min-cover", "0.8",
        "--min-aligned-bp", "60",
        "--min-bitscore-diff", "10",
        "-o", str(outdir),
    ])
    assert rc == 0
    manifest.verify(outdir, required=["competitive_hits.tsv", "competitive_summary.tsv", "verify_taxon_report.md"])
    hits = pd.read_csv(outdir / "competitive_hits.tsv", sep="\t").set_index("query_id")
    assert hits.loc["q_phyto", "classification"] == "target_exclusive"
    assert hits.loc["q_cp_homolog", "classification"] == "competitor_preferred"
    assert hits.loc["q_cp_only/1", "classification"] == "competitor_exclusive"
    assert hits.loc["q_tie", "classification"] == "ambiguous_tie"
    assert hits.loc["q_noise", "classification"] == "unaligned"


def test_evaluate_competitive_hits_symmetric_bitscore_diff():
    def hit(role: str, bitscore: float, cover: float = 1.0, pident: float = 99.0) -> verify_taxon.SubjectHit:
        return verify_taxon.SubjectHit(
            role=role,
            group=role,
            subject_id=f"{role}_subj",
            pident=pident,
            aligned_bp=int(150 * cover),
            qlen=150,
            cover=cover,
            evalue=1e-40,
            bitscore=bitscore,
        )

    q_lens = {
        "q_101_vs_100": 150,
        "q_100_vs_101": 150,
        "q_109_vs_100": 150,
        "q_100_vs_109": 150,
        "q_115_vs_100": 150,
        "q_100_vs_115": 150,
        "q_110_vs_100": 150,
        "q_100_vs_110": 150,
        "q_partial_comp_high": 150,
    }
    hits_by_q = {
        "q_101_vs_100": [hit("target", 101.0), hit("competitor", 100.0)],
        "q_100_vs_101": [hit("target", 100.0), hit("competitor", 101.0)],
        "q_109_vs_100": [hit("target", 109.9), hit("competitor", 100.0)],
        "q_100_vs_109": [hit("target", 100.0), hit("competitor", 109.9)],
        "q_115_vs_100": [hit("target", 115.0), hit("competitor", 100.0)],
        "q_100_vs_115": [hit("target", 100.0), hit("competitor", 115.0)],
        "q_110_vs_100": [hit("target", 110.0), hit("competitor", 100.0)],
        "q_100_vs_110": [hit("target", 100.0), hit("competitor", 110.0)],
        "q_partial_comp_high": [hit("target", 100.0), hit("competitor", 115.0, cover=0.3)],
    }
    hits_df, _ = verify_taxon.evaluate_competitive_hits(q_lens, hits_by_q, min_bitscore_diff=10.0)
    cls_by_q = hits_df.set_index("query_id")["classification"].to_dict()
    assert cls_by_q["q_101_vs_100"] == "ambiguous_tie"
    assert cls_by_q["q_100_vs_101"] == "ambiguous_tie"
    assert cls_by_q["q_109_vs_100"] == "ambiguous_tie"
    assert cls_by_q["q_100_vs_109"] == "ambiguous_tie"
    assert cls_by_q["q_115_vs_100"] == "target_preferred"
    assert cls_by_q["q_100_vs_115"] == "competitor_preferred"
    assert cls_by_q["q_110_vs_100"] == "target_preferred"
    assert cls_by_q["q_100_vs_110"] == "competitor_preferred"
    assert cls_by_q["q_partial_comp_high"] == "ambiguous_tie"

    tie_df, _ = verify_taxon.evaluate_competitive_hits(
        {"q_exact_tie": 150},
        {"q_exact_tie": [hit("target", 100.0), hit("competitor", 100.0)]},
        min_bitscore_diff=0.0,
    )
    assert tie_df.iloc[0]["classification"] == "ambiguous_tie"


@pytest.mark.skipif(not _has_blast(), reason="makeblastdb / blastn not available")
def test_verify_taxon_many_tied_targets_never_crowds_out_competitor(tmp_path, caplog):
    rng = np.random.default_rng(99)
    bases = np.array(list("ACGT"))
    shared = "".join(rng.choice(bases, size=150))
    comp_exact = "".join(rng.choice(bases, size=150))
    mutated = list(comp_exact)
    for pos in range(10, 150, 24):
        mutated[pos] = {"A": "T", "T": "A", "C": "G", "G": "C"}[mutated[pos]]
    target_near = "".join(mutated)

    target_fa = tmp_path / "many_targets.fa"
    comp_fa = tmp_path / "competitor.fa"
    with open(target_fa, "w") as fh:
        for i in range(35):
            fh.write(f">t_tie_{i:02d}\n{shared}\n")
        for i in range(35):
            fh.write(f">t_near_{i:02d}\n{target_near}\n")
    comp_fa.write_text(f">c_tie\n{shared}\n>c_exact\n{comp_exact}\n")

    q_fa = tmp_path / "queries.fa"
    q_fa.write_text(f">q_tie\n{shared}\n>q_comp_better\n{comp_exact}\n")

    outdir_default = tmp_path / "vt_default"
    rc = cli.main([
        "verify-taxon",
        "--query", str(q_fa),
        "--target", f"target={target_fa}",
        "--competitor", f"decoy={comp_fa}",
        "--min-identity", "85",
        "--min-cover", "0.8",
        "--min-aligned-bp", "60",
        "--min-bitscore-diff", "10",
        "-o", str(outdir_default),
    ])
    assert rc == 0
    hits_default = pd.read_csv(outdir_default / "competitive_hits.tsv", sep="\t").set_index("query_id")
    assert hits_default.loc["q_tie", "classification"] == "ambiguous_tie"
    assert hits_default.loc["q_comp_better", "classification"] == "competitor_preferred"

    # Even with a small explicit --max-target-seqs, target hits cannot crowd out competitor hits,
    # and the truncation warning is logged.
    outdir_capped = tmp_path / "vt_capped"
    with caplog.at_level(logging.WARNING, logger="unclassified_meta"):
        rc_cap = cli.main([
            "verify-taxon",
            "--query", str(q_fa),
            "--target", f"target={target_fa}",
            "--competitor", f"decoy={comp_fa}",
            "--min-identity", "85",
            "--min-cover", "0.8",
            "--min-aligned-bp", "60",
            "--min-bitscore-diff", "10",
            "--max-target-seqs", "5",
            "-o", str(outdir_capped),
        ])
    assert rc_cap == 0
    hits_capped = pd.read_csv(outdir_capped / "competitive_hits.tsv", sep="\t").set_index("query_id")
    assert hits_capped.loc["q_tie", "classification"] == "ambiguous_tie"
    assert hits_capped.loc["q_comp_better", "classification"] == "competitor_preferred"
    assert any("max_target_seqs" in rec.message and "target" in rec.message for rec in caplog.records)
    assert hits_capped["target_hits_possibly_truncated"].all()
    assert not hits_capped["competitor_hits_possibly_truncated"].any()
    assert pd.read_csv(outdir_capped / "competitive_summary.tsv", sep="\t")["n_queries_possibly_truncated"].eq(2).all()
    assert manifest.verify(outdir_capped)["n_queries_possibly_truncated"] == 2
    assert "possibly truncated: 2" in (outdir_capped / "verify_taxon_report.md").read_text()

    # Both roles have exactly one subject, so reporting one subject cannot have hidden another hit.
    one = tmp_path / "one.fa"
    one.write_text(f">one\n{shared}\n")
    caplog.clear()
    single = tmp_path / "single"
    assert cli.main(["verify-taxon", "--query", str(q_fa), "--target", f"one={one}",
                     "--competitor", f"comp={one}", "--max-target-seqs", "1", "-o", str(single)]) == 0
    assert manifest.verify(single)["n_queries_possibly_truncated"] == 0
    assert not any("may be truncated" in rec.message for rec in caplog.records)


def test_legacy_human_reference_warns_before_replacing_unverified_origin(tmp_path, monkeypatch, caplog):
    folder = tmp_path / "refs"
    dest = folder / refs.HUMAN_T2T_REL
    dest.parent.mkdir(parents=True)
    dest.write_text(">legacy\nAAAA\n")
    manifest.seal(dest.parent, [dest.name], {"step": "download-refs human", "accession": refs.HUMAN_T2T_ACCESSION})
    monkeypatch.setattr(refs, "plan", lambda *a, **kw: [])
    monkeypatch.setattr(refs, "upstream_md5_from_manifest", lambda *a: "a" * 32)

    def fake_download(url, gz_path, **kwargs):
        assert any("Legacy human reference seal" in r.getMessage() and "download" in r.getMessage()
                   for r in caplog.records)
        gz_path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(gz_path, "wt") as f:
            f.write(">official\nACGT\n")
        return gz_path

    monkeypatch.setattr(refs, "download", fake_download)
    refs.download_refs(folder, only=("human",))
    assert manifest.verify(dest.parent)["source_mode"] == "ncbi"


def test_custom_human_guidance_uses_neutral_reference_label(tmp_path):
    custom = tmp_path / "custom.fa"
    custom.write_text(">custom\nAAAA\n")
    folder = tmp_path / "refs"
    refs.download_refs(folder, only=("human",), human_fasta=custom)
    hint = refs.human_decoy_guidance("human", refs_dir=folder)
    assert "T2T-CHM13v2.0 decoy" not in hint
    assert str(refs.human_decoy_path(folder)) in hint


def test_verify_taxon_preflight_overlap_and_unsealed_input_rejected(tmp_path, capsys):
    q_fa = tmp_path / "q.fa"
    q_fa.write_text(">q1\n" + "ACGT" * 40 + "\n")
    ext_fa = tmp_path / "ext.fa"
    ext_fa.write_text(">r1\n" + "ACGT" * 40 + "\n")

    # 1. --target and --competitor inside outdir are refused before touching outdir
    out_overlap = tmp_path / "vt_overlap"
    out_overlap.mkdir()
    in_target = out_overlap / "t.fa"
    in_target.write_text(">t\n" + "ACGT" * 40 + "\n")
    capsys.readouterr()
    assert cli.main(["verify-taxon", "--query", str(q_fa), "--target", f"t={in_target}", "-o", str(out_overlap)]) != 0
    assert "inside" in capsys.readouterr().err
    assert not (out_overlap / "verify-taxon.log").exists()
    assert not (out_overlap / manifest.MARKER).exists()

    in_comp = out_overlap / "c.fa"
    in_comp.write_text(">c\n" + "TGCA" * 40 + "\n")
    capsys.readouterr()
    assert cli.main(["verify-taxon", "--query", str(q_fa), "--target", f"t={ext_fa}",
                     "--competitor", f"c={in_comp}", "-o", str(out_overlap)]) != 0
    assert "inside" in capsys.readouterr().err
    assert not (out_overlap / "verify-taxon.log").exists()

    # 2. Unsealed/interrupted run output (contigs/contigs.fa) is rejected BEFORE manifest.begin touches outdir
    bad_run = tmp_path / "03_run"
    (bad_run / "contigs").mkdir(parents=True)
    bad_contigs = bad_run / "contigs" / "contigs.fa"
    bad_contigs.write_text(">c1\n" + "ACGT" * 40 + "\n")
    manifest.begin(bad_run, "run")  # interrupted run: marker present, no MANIFEST.json

    fresh_out = tmp_path / "vt_fresh"
    with pytest.raises(manifest.ManifestError):
        verify_taxon.run_verify_taxon([bad_contigs], [("t", ext_fa)], [], fresh_out)
    assert not fresh_out.exists()

    capsys.readouterr()
    assert cli.main(["verify-taxon", "--query", str(bad_contigs), "--target", f"t={ext_fa}",
                     "-o", str(fresh_out)]) != 0
    assert not fresh_out.exists()


@pytest.mark.skipif(not _has_blast(), reason="makeblastdb / blastn not available")
def test_verify_taxon_many_tied_competitors_never_crowd_out_target(tmp_path):
    # One target tied with 60 identical competitor subjects: a single capped search of a combined database
    # reports competitor subjects only and calls the read competitor_exclusive.
    rng = np.random.default_rng(28)
    shared = "".join(rng.choice(np.array(list("ACGT")), size=150))
    target_fa = tmp_path / "target.fa"
    comp_fa = tmp_path / "many_competitors.fa"
    target_fa.write_text(f">t_tie\n{shared}\n")
    comp_fa.write_text("".join(f">c_tie_{i:02d}\n{shared}\n" for i in range(60)))
    q_fa = tmp_path / "queries.fa"
    q_fa.write_text(f">q_tie\n{shared}\n")
    base = ["verify-taxon", "--query", str(q_fa), "--target", f"target={target_fa}",
            "--competitor", f"decoy={comp_fa}"]

    outdir_default = tmp_path / "vt_default"
    assert cli.main([*base, "-o", str(outdir_default)]) == 0
    hits_default = pd.read_csv(outdir_default / "competitive_hits.tsv", sep="\t").set_index("query_id")
    assert hits_default.loc["q_tie", "classification"] == "ambiguous_tie"
    assert hits_default.loc["q_tie", "best_target_subject"] == "t_tie"
    summ_default = pd.read_csv(outdir_default / "competitive_summary.tsv", sep="\t")
    assert summ_default["verdict"].eq("competitor_confounded").all()
    assert manifest.verify(outdir_default)["n_queries_possibly_truncated"] == 0

    # A small explicit cap truncates the competitor hits only; the target hit is still seen.
    outdir_capped = tmp_path / "vt_capped"
    assert cli.main([*base, "--max-target-seqs", "5", "-o", str(outdir_capped)]) == 0
    hits_capped = pd.read_csv(outdir_capped / "competitive_hits.tsv", sep="\t").set_index("query_id")
    assert hits_capped.loc["q_tie", "classification"] == "ambiguous_tie"
    assert hits_capped.loc["q_tie", "competitor_hits_possibly_truncated"]
    assert not hits_capped.loc["q_tie", "target_hits_possibly_truncated"]
    assert manifest.verify(outdir_capped)["verdict"] == "competitor_confounded"
