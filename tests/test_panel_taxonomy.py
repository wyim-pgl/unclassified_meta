"""panel-taxonomy: consensus taxID per panel feature."""
import pandas as pd
import pytest

from unclassified_meta import manifest, panel, panel_taxonomy as ptx, taxa

from test_ported_units import CFR_HEADER, cfr, taxonomy_files
from test_review_fixes import HAVE_PANEL_TOOLS, tiny_run


def test_consensus_takes_the_deepest_taxon_holding_most_of_the_classified_length(tmp_path):
    nodes, _ = taxonomy_files(tmp_path)
    tax = taxa.Taxonomy(nodes)
    lengths = {"c1": 700, "c2": 150, "c3": 150}
    t, sup, frac = ptx.consensus(lengths, {"c1": "83333", "c2": "562", "c3": "564"}, tax, 0.8, 0.5)
    assert t == "562" and sup == pytest.approx(0.85) and frac == 1.0          # strain 70 %, E. coli 85 %
    t, sup, _ = ptx.consensus(lengths, {"c1": "562", "c2": "564", "c3": "564"}, tax, 0.9, 0.5)
    assert t == "561"                                                          # two species: the genus holds 100 %
    t, _, frac = ptx.consensus(lengths, {"c1": None, "c2": "562", "c3": None}, tax, 0.8, 0.5)
    assert t is None and frac == pytest.approx(0.15)                           # too little classified


@pytest.mark.skipif(not HAVE_PANEL_TOOLS, reason="bowtie2 / seqkit not on PATH (activate the environment)")
def test_panel_taxonomy_from_classified_panel_sequences(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    run, _ = tiny_run(tmp_path)
    p = panel.build_panel(run, tmp_path / "panel", ["virus"], [], None, None, None, threads=1)
    fa = ptx.write_fasta(p, tmp_path / "targets.fa")
    targets = ptx.target_sequences(p)
    ids = [l[1:].strip() for l in fa.read_text().splitlines() if l.startswith(">")]
    tag = panel.verify_panel(p)["panel_id"]
    assert all(i.startswith(tag + ":") for i in ids) and {i.split(":", 1)[1] for i in ids} == set(targets)
    first = sorted(set(targets.values()))[0]
    feat = lambda i: targets[i.split(":", 1)[1]]
    body = CFR_HEADER + "".join(cfr(i, 83333 if feat(i) == first else 0, 500 if feat(i) == first else 0, 60)
                                for i in ids)
    cl = tmp_path / "targets.cfr.tsv"
    cl.write_text(body)
    out = ptx.build(p, cl, nodes, names, tmp_path / "ptx")
    df = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert df.loc[first, "taxid"] == "83333" and df.loc[first, "status"] == "assigned"
    assert df.loc[first, "name"] == "Escherichia coli K-12"
    assert (df.drop(index=first)["status"] == "unclassified").all()
    assert manifest.verify(tmp_path / "ptx")["min_support"] == 0.8
    cl.write_text(CFR_HEADER + cfr(f"{tag}:not_a_panel_sequence", 562, 500, 60))
    with pytest.raises(ValueError, match="not a target sequence"):
        ptx.build(p, cl, nodes, names, tmp_path / "ptx2")
    cl.write_text(body.replace(tag + ":", tag[:12] + "0" * 20 + ":"))      # same 12-character prefix, other panel           # classified FASTA of another panel generation
    with pytest.raises(ValueError, match="not written by --write-fasta for this panel"):
        ptx.build(p, cl, nodes, names, tmp_path / "ptx3")
    assert manifest.verify(tmp_path / "ptx")["nodes_sha256"] == manifest.sha256(nodes)


def test_panel_taxonomy_min_cover_blocks_short_conserved_island(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    run, _ = tiny_run(tmp_path)
    p = panel.build_panel(run, tmp_path / "panel", ["virus"], [], None, None, None, threads=1)
    fa = ptx.write_fasta(p, tmp_path / "targets.fa")
    targets = ptx.target_sequences(p)
    ids = [l[1:].strip() for l in fa.read_text().splitlines() if l.startswith(">")]
    tag = panel.verify_panel(p)["panel_id"]
    first = sorted(set(targets.values()))[0]
    feat = lambda i: targets[i.split(":", 1)[1]]

    # Give `first` a short 60 bp hit on a much longer contig (queryLength >> 60)
    seq_lens = {sid: len(seq) for sid, seq in ptx.read_fasta(p / "panel.fa") if sid in targets}
    lines = [CFR_HEADER]
    for i in ids:
        sid = i.split(":", 1)[1]
        if feat(i) == first:
            qlen = seq_lens[sid]
            lines.append(f"{i}\tNC_1\t83333\t500\t0\t60\t{qlen}\t1\n")
        else:
            lines.append(cfr(i, 0, 0, 0))
    cl = tmp_path / "targets.cfr.tsv"
    cl.write_text("".join(lines))

    # Default min_cover=0.0 keeps backward compatibility and records mean_hit_cover
    out0 = ptx.build(p, cl, nodes, names, tmp_path / "ptx0")
    df0 = pd.read_csv(out0, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert df0.loc[first, "status"] == "assigned"
    assert float(df0.loc[first, "mean_hit_cover"]) < 0.25

    # Raising min_cover=0.25 blocks the short conserved-island collapse
    out_cov = ptx.build(p, cl, nodes, names, tmp_path / "ptx_cov", min_cover=0.25)
    df_cov = pd.read_csv(out_cov, sep="\t", dtype=str, keep_default_na=False).set_index("feature_id")
    assert df_cov.loc[first, "status"] == "unclassified"
    assert df_cov.loc[first, "taxid"] == ""
    assert manifest.verify(tmp_path / "ptx_cov")["min_cover"] == 0.25

@pytest.mark.skipif(not HAVE_PANEL_TOOLS, reason="panel tools required")
def test_lower_scoring_long_hit_counts_for_panel_coverage(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    run, _ = tiny_run(tmp_path)
    panel_dir = panel.build_panel(run, tmp_path / "panel", ["virus"], [], None, None, None, threads=1)
    fa = ptx.write_fasta(panel_dir, tmp_path / "queries.fa")
    calls = tmp_path / "hits.tsv"
    with calls.open("w") as fh:
        fh.write(CFR_HEADER)
        for query, sequence in ptx.read_fasta(fa):
            for score, length in [(500, 15), (400, len(sequence))]:
                fh.write(cfr(query, 83333, score, length))
    table = ptx.build(panel_dir, calls, nodes, names, tmp_path / "annotations", min_cover=0.75)
    result = pd.read_csv(table, sep="\t")
    assert set(result["status"]) == {"assigned"}
    assert set(result["mean_hit_cover"]) == {1.0}
