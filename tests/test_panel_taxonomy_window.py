"""Tests for windowed contig tiling in `panel-taxonomy`."""
from __future__ import annotations

import pandas as pd
import pytest

from unclassified_meta import manifest, panel, panel_taxonomy as ptx, taxa

from test_ported_units import CFR_HEADER, taxonomy_files
from test_review_fixes import HAVE_PANEL_TOOLS, tiny_run


def _write_synthetic_panel(tmp_path, contigs: list[tuple[str, str, str]]):
    """Create a minimal verified panel directory with arbitrary contig sequences."""
    p = tmp_path / "panel"
    p.mkdir(parents=True, exist_ok=True)
    (p / "index").mkdir(exist_ok=True)
    fa_lines = []
    feat_rows = []
    seq2feat_rows = []
    for fid, sid, seq in contigs:
        fa_lines.append(f">{sid}\n{seq}\n")
        feat_rows.append({
            "feature_id": fid,
            "label": fid,
            "namespace": "test",
            "accession": sid,
            "identity_class": "unmatched",
            "n_sequences": 1,
            "total_length": len(seq),
            "evidence": "test",
            "n_contigs": 1,
            "weighted_identity": "",
            "identity_min": "",
            "identity_max": "",
            "mixed_identity": False,
            "reference_included": False,
            "best_hit_title": sid,
            "parent_feature": "",
            "short_contigs_only": False,
            "circular_candidate": False,
        })
        seq2feat_rows.append({"sequence_id": sid, "feature_id": fid})
    (p / "panel.fa").write_text("".join(fa_lines))
    pd.DataFrame(feat_rows, columns=panel.FEATURE_COLUMNS).to_csv(p / "features.tsv", sep="\t", index=False)
    pd.DataFrame(seq2feat_rows).to_csv(p / "seq2feature.tsv", sep="\t", index=False)
    pd.DataFrame(columns=["sequence_id", "source", "length"]).to_csv(p / "decoys.tsv", sep="\t", index=False)
    prov = {
        "step": "panel-build",
        "panel_id": "testpanelgen1234567890",
        "artifacts": panel.artifact_identities(p),
    }
    import json
    (p / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
    return p


def test_windowed_panel_taxonomy_rejects_spurious_single_hit_on_long_contig(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    p = _write_synthetic_panel(tmp_path, [("feat_long", "contig_26k", "A" * 26_000)])
    fa = ptx.write_fasta(p, tmp_path / "targets.fa", window_bp=300, window_step=150)
    recs = list(ptx.read_fasta(fa))
    assert len(recs) > 100
    assert recs[0][0].startswith("testpanelgen1234567890:contig_26k#w0:0:300")

    # Only window 0 has a 90 bp hit to 83333; remaining windows are unclassified -> cover = 300/26000 < 0.25
    lines = [CFR_HEADER]
    for idx, (rid, seq) in enumerate(recs):
        if idx == 0:
            lines.append(f"{rid}\tNC_1\t83333\t500\t0\t90\t{len(seq)}\t1\n")
        else:
            lines.append(f"{rid}\tunclassified\t0\t0\t0\t0\t{len(seq)}\t0\n")
    cl = tmp_path / "win.cfr.tsv"
    cl.write_text("".join(lines))

    # At min_cover=0.0 the 300 bp window is recorded as mean_hit_cover = 300/26000; at 0.25 it is blocked
    out0 = ptx.build(p, cl, nodes, names, tmp_path / "ptx0", min_cover=0.0, window_bp=300, window_step=150)
    df0 = pd.read_csv(out0, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert df0.loc["feat_long", "status"] == "assigned"
    assert float(df0.loc["feat_long", "mean_hit_cover"]) == pytest.approx(round(300 / 26_000, 4))

    out = ptx.build(p, cl, nodes, names, tmp_path / "ptx", min_cover=0.25, window_bp=300, window_step=150)
    df = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert df.loc["feat_long", "status"] == "unclassified"
    assert df.loc["feat_long", "taxid"] == ""
    assert df.loc["feat_long", "mean_hit_cover"] == ""


def test_windowed_panel_taxonomy_recovers_divergent_strain_and_genus_consensus(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    p = _write_synthetic_panel(
        tmp_path,
        [
            ("feat_strain", "contig_3k_a", "C" * 3_000),
            ("feat_sister", "contig_3k_b", "G" * 3_000),
        ],
    )
    fa = ptx.write_fasta(p, tmp_path / "targets.fa", window_bp=300, window_step=150)
    recs = list(ptx.read_fasta(fa))
    a_recs = [(r, s) for r, s in recs if ":contig_3k_a#w" in r]
    b_recs = [(r, s) for r, s in recs if ":contig_3k_b#w" in r]
    assert len(a_recs) == 19 and len(b_recs) == 19

    # feat_strain: 10 of 19 overlapping 300 bp windows (covering >= 1650 bp >= 0.25) hit E. coli (562)
    # feat_sister: 5 windows hit 562 (E. coli) and 5 windows hit 564 (E. fergusonii) -> genus 561 (Escherichia)
    lines = [CFR_HEADER]
    for idx, (rid, seq) in enumerate(a_recs):
        if idx < 10:
            lines.append(f"{rid}\tNC_562\t562\t400\t0\t75\t{len(seq)}\t1\n")
        else:
            lines.append(f"{rid}\tunclassified\t0\t0\t0\t0\t{len(seq)}\t0\n")
    for idx, (rid, seq) in enumerate(b_recs):
        if idx < 5:
            lines.append(f"{rid}\tNC_562\t562\t400\t0\t75\t{len(seq)}\t1\n")
        elif 10 <= idx < 15:
            lines.append(f"{rid}\tNC_564\t564\t400\t0\t75\t{len(seq)}\t1\n")
        else:
            lines.append(f"{rid}\tunclassified\t0\t0\t0\t0\t{len(seq)}\t0\n")
    cl = tmp_path / "win.cfr.tsv"
    cl.write_text("".join(lines))

    out = ptx.build(p, cl, nodes, names, tmp_path / "ptx", min_cover=0.25, window_bp=300, window_step=150)
    df = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert df.loc["feat_strain", "status"] == "assigned"
    assert df.loc["feat_strain", "taxid"] == "562"
    assert df.loc["feat_strain", "rank"] == "species"
    assert float(df.loc["feat_strain", "mean_hit_cover"]) >= 0.5

    assert df.loc["feat_sister", "status"] == "assigned"
    assert df.loc["feat_sister", "taxid"] == "561"
    assert df.loc["feat_sister", "rank"] == "genus"
    meta = manifest.verify(tmp_path / "ptx")
    assert meta["window_bp"] == 300 and meta["window_step"] == 150


def test_windowed_panel_taxonomy_completeness_and_mode_mismatch_guards(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    p = _write_synthetic_panel(tmp_path, [("feat_a", "contig_1k", "T" * 1_000)])
    fa = ptx.write_fasta(p, tmp_path / "targets.fa", window_bp=300, window_step=150)
    recs = list(ptx.read_fasta(fa))

    # Passing windowed output to window_bp=0 build must fail clearly
    full = CFR_HEADER + "".join(f"{r}\tunclassified\t0\t0\t0\t0\t{len(s)}\t0\n" for r, s in recs)
    cl_full = tmp_path / "full.cfr.tsv"
    cl_full.write_text(full)
    with pytest.raises(ValueError, match="window-bp"):
        ptx.build(p, cl_full, nodes, names, tmp_path / "ptx_mismatch", window_bp=0)

    # Dropping one window must fail completeness check
    partial = CFR_HEADER + "".join(f"{r}\tunclassified\t0\t0\t0\t0\t{len(s)}\t0\n" for r, s in recs[:-1])
    cl_part = tmp_path / "part.cfr.tsv"
    cl_part.write_text(partial)
    with pytest.raises(ValueError, match="missing 1 window"):
        ptx.build(p, cl_part, nodes, names, tmp_path / "ptx_part", window_bp=300, window_step=150)


@pytest.mark.skipif(not HAVE_PANEL_TOOLS, reason="bowtie2 / seqkit not on PATH")
def test_windowed_panel_taxonomy_on_real_panel(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    run, _ = tiny_run(tmp_path)
    p = panel.build_panel(run, tmp_path / "panel", ["virus"], [], None, None, None, threads=1)
    fa = ptx.write_fasta(p, tmp_path / "targets.fa", window_bp=200, window_step=100)
    lines = [CFR_HEADER]
    for rid, seq in ptx.read_fasta(fa):
        lines.append(f"{rid}\tNC_1\t83333\t300\t0\t60\t{len(seq)}\t1\n")
    cl = tmp_path / "win.cfr.tsv"
    cl.write_text("".join(lines))
    out = ptx.build(p, cl, nodes, names, tmp_path / "ptx", min_cover=0.5, window_bp=200, window_step=100)
    df = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False)
    assert (df["status"] == "assigned").all()
    assert (df["taxid"] == "83333").all()
