"""Regression tests for reference replacement, manifest verification, and base-R CI shim."""
from __future__ import annotations

from pathlib import Path

import pytest

from unclassified_meta import cli, manifest, refs


# ---------------------------------------------------------------------------
# #10a & #10b: REFS_VERSION.tsv replacement retry & verify_consumed on user FASTAs
# ---------------------------------------------------------------------------

def test_issue10a_failed_refs_version_write_during_replacement_recovers_on_retry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    refs_dir = tmp_path / "refs"
    fa_a = tmp_path / "human_A.fa"
    fa_b = tmp_path / "human_B.fa"
    # Same sequence count and same byte size to ensure content/sha256/source are checked, not just size!
    seq_a = ">seq\nAAAACCCCGGGGTTTT\n"
    seq_b = ">seq\nTTTTGGGGCCCCAAAA\n"
    fa_a.write_text(seq_a)
    fa_b.write_text(seq_b)

    vt = refs.download_refs(refs_dir, only=("human",), human_fasta=fa_a)
    assert "human_A.fa" in vt.read_text()
    assert manifest.sha256(fa_a)[:12] in vt.read_text()

    # Simulate failure when writing REFS_VERSION.tsv AFTER human_B.fa has been staged (and even if hdir was sealed)
    orig_write_versions = refs.write_versions

    def fail_once(*args, **kwargs):
        raise OSError("simulated disk error writing REFS_VERSION.tsv")

    monkeypatch.setattr(refs, "write_versions", fail_once)
    with pytest.raises(OSError, match="simulated disk error"):
        refs.download_refs(refs_dir, only=("human",), human_fasta=fa_b)

    # Also test the state where hdir/MANIFEST.json WAS already sealed with B while REFS_VERSION.tsv still holds A
    monkeypatch.setattr(refs, "write_versions", orig_write_versions)
    vt_retry = refs.download_refs(refs_dir, only=("human",), human_fasta=fa_b)
    row_b = [ln for ln in vt_retry.read_text().splitlines() if ln.startswith("human_t2t_chm13v2\t")][0]
    assert "human_B.fa" in row_b
    assert manifest.sha256(fa_b)[:12] in row_b
    assert "human_A.fa" not in row_b
    assert manifest.sha256(fa_a)[:12] not in row_b

    # Now explicitly force the post-seal / stale-REFS_VERSION.tsv state (FASTA + MANIFEST = B, REFS_VERSION.tsv = A)
    vt_retry.write_text(
        "reference\tversion\tsource\tfile\tn_sequences\tbytes\tdate\n"
        f"human_t2t_chm13v2\tuser-provided FASTA (human_A.fa, sha256:{manifest.sha256(fa_a)[:12]})\t"
        f"copied from {fa_a}\t{refs_dir / refs.HUMAN_T2T_REL}\t1\t{len(seq_a)}\t2026-01-01\n"
    )
    manifest.verify(refs_dir / "human", required=["human_t2t_chm13v2.fna"])

    vt_healed = refs.download_refs(refs_dir, only=("human",), human_fasta=fa_b)
    healed_row = [ln for ln in vt_healed.read_text().splitlines() if ln.startswith("human_t2t_chm13v2\t")][0]
    assert "human_B.fa" in healed_row
    assert manifest.sha256(fa_b)[:12] in healed_row
    assert str(fa_b) in healed_row
    assert "human_A.fa" not in healed_row

    # Also verify rrna_fasta replacement A -> B heals REFS_VERSION.tsv after a simulated write failure
    monkeypatch.setattr(refs, "require", lambda *a: None)
    monkeypatch.setattr(refs, "bind_blast_db", lambda *a: None)
    monkeypatch.setattr(refs, "db_files", lambda *a: [])
    rrna_a = tmp_path / "rrna_A.fa"
    rrna_b = tmp_path / "rrna_B.fa"
    rrna_a.write_text(seq_a)
    rrna_b.write_text(seq_b)
    refs.download_refs(refs_dir, only=("rrna",), rrna_fasta=rrna_a)
    monkeypatch.setattr(refs, "write_versions", fail_once)
    with pytest.raises(OSError, match="simulated disk error"):
        refs.download_refs(refs_dir, only=("rrna",), rrna_fasta=rrna_b)
    monkeypatch.setattr(refs, "write_versions", orig_write_versions)
    vt_rrna = refs.download_refs(refs_dir, only=("rrna",), rrna_fasta=rrna_b)
    rrna_row = [ln for ln in vt_rrna.read_text().splitlines() if ln.startswith("plant_rrna\t")][0]
    assert "rrna_B.fa" in rrna_row
    assert manifest.sha256(rrna_b)[:12] in rrna_row
    assert "rrna_A.fa" not in rrna_row


def test_issue10b_unsealed_generated_user_fasta_rejected_by_download_refs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    unsealed_dir = tmp_path / "unsealed_producer"
    (unsealed_dir / "contigs").mkdir(parents=True)
    manifest.begin(unsealed_dir, "run")  # writes .unclassified_meta_generation without MANIFEST.json

    custom_fa = unsealed_dir / "custom.fa"
    custom_fa.write_text(">c1\nACGTACGTACGT\n")
    nested_contigs = unsealed_dir / "contigs" / "contigs.fa"
    nested_contigs.write_text(">c2\nTTTTGGGGCCCC\n")

    monkeypatch.setattr(refs, "require", lambda *a: None)
    monkeypatch.setattr(refs, "bind_blast_db", lambda *a: None)
    monkeypatch.setattr(refs, "db_files", lambda *a: [])

    out_human = tmp_path / "refs_human"
    with pytest.raises(manifest.ManifestError):
        refs.download_refs(out_human, only=("human",), human_fasta=custom_fa)
    assert not out_human.exists()

    with pytest.raises(manifest.ManifestError):
        refs.download_refs(out_human, only=("human",), human_fasta=nested_contigs)
    assert not out_human.exists()

    out_rrna = tmp_path / "refs_rrna"
    with pytest.raises(manifest.ManifestError):
        refs.download_refs(out_rrna, only=("rrna",), rrna_fasta=custom_fa)
    assert not out_rrna.exists()

    # CLI entrypoint must also fail cleanly (non-zero exit code)
    rc = cli.main(["download-refs", "--only", "human", "--human-fasta", str(custom_fa), "-o", str(tmp_path / "cli_refs")])
    assert rc != 0


# ---------------------------------------------------------------------------
# CI failure: test_batch_r_um_prepare_inputs_shared_across_aldex2_linda_maaslin3 on base R
# ---------------------------------------------------------------------------

@pytest.mark.skipif(not Path("/usr/bin/Rscript").exists(), reason="base /usr/bin/Rscript not available")
def test_ci_prepare_inputs_passes_on_base_r_without_bioc_packages(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    import test_robustness as tr

    monkeypatch.setenv("UNCLASSIFIED_META_RSCRIPT", "/usr/bin/Rscript")
    monkeypatch.delenv("R_LIBS", raising=False)
    monkeypatch.delenv("R_LIBS_USER", raising=False)
    tr.test_batch_r_um_prepare_inputs_shared_across_aldex2_linda_maaslin3(tmp_path)


def test_verify_marks_a_deleted_sealed_file_as_missing_and_an_edited_one_by_name(tmp_path):
    from unclassified_meta import manifest

    manifest.begin(tmp_path, "test")
    (tmp_path / "a.tsv").write_text("a\n")
    (tmp_path / "b.tsv").write_text("b\n")
    manifest.seal(tmp_path, ["a.tsv", "b.tsv"])
    (tmp_path / "a.tsv").unlink()
    (tmp_path / "b.tsv").write_text("edited\n")

    with pytest.raises(manifest.ManifestError) as err:
        manifest.verify(tmp_path)

    assert "(a.tsv: missing, b.tsv)" in str(err.value)
    assert "changed after they were sealed" in str(err.value)
