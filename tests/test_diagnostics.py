"""Unit & integration tests for viroid/circularity/short-contig diagnostics, contamination QC, hit evidence,
and parallel `da --imputations` execution."""
import logging
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import classify, cli, config, da, manifest, panel, taxa


def test_detect_circular_overlap():
    rng = np.random.default_rng(1)
    core = "".join(rng.choice(list("ACGT"), 392))
    circ = core + core[:55]
    assert classify.detect_circular_overlap(circ) == (55, 392)
    assert classify.detect_circular_overlap(core + core[:15]) == (0, 0)         # overlap < 20 bp
    assert classify.detect_circular_overlap("A" * 300) == (0, 0)               # homopolymer ignored
    assert classify.detect_circular_overlap("N" * 300) == (0, 0)               # ambiguous N ignored
    too_short = "".join(rng.choice(list("ACGT"), 90))
    assert classify.detect_circular_overlap(too_short + too_short[:30]) == (0, 0)


def test_classifier_viroid_blastn_and_reliability_columns(tmp_path, caplog):
    rng = np.random.default_rng(7)
    viroid_seq = "".join(rng.choice(list("ACGT"), 392))
    unk_circ_core = "".join(rng.choice(list("ACGT"), 360))
    long_seq = "".join(rng.choice(list("ACGT"), 1200))

    vfa = tmp_path / "viroids.fa"
    vfa.write_text(f">NC_999999.1 Opuntia viroid 2, complete genome\n{viroid_seq}\n")
    contigs = tmp_path / "contigs.fa"
    contigs.write_text(
        f">c_viroid\n{viroid_seq + viroid_seq[:40]}\n"
        f">c_circ_unk\n{unk_circ_core + unk_circ_core[:35]}\n"
        f">c_long\n{long_seq}\n"
    )
    cfg = {
        "references": {"viroid": str(vfa)},
        "thresholds": config.DEFAULTS["thresholds"],
        "priority": ["virus"],
    }

    caplog.set_level(logging.WARNING, logger="unclassified_meta")
    res = classify.Classifier(cfg, tmp_path / "work", threads=1).run(contigs)

    assert res["c_viroid"]["category"] == "virus"
    assert res["c_viroid"]["method"] == "blastn_viroid"
    assert res["c_viroid"]["circular_overlap_bp"] == 40
    assert res["c_viroid"]["circular_unit_len"] == 392
    assert res["c_viroid"]["short_contig"] is True
    assert "circular_overlap:40bp(unit:392bp)" in res["c_viroid"]["reliability_note"]

    assert res["c_circ_unk"]["category"] == "unclassified"
    assert res["c_circ_unk"]["circular_overlap_bp"] == 35
    assert res["c_circ_unk"]["circular_unit_len"] == 360
    assert res["c_long"]["short_contig"] is False
    assert any("terminal circularity" in r.getMessage() for r in caplog.records)

    out_tsv = tmp_path / "contig_category.tsv"
    res["c_prot"] = {
        "length": 450, "category": "virus", "layer": "virus", "method": "diamond_blastx",
        "hit": "YP_1", "title": "Coat protein [Test virus]", "identity": 62.5, "cover": 0.85,
        "circular_overlap_bp": 0, "circular_unit_len": 0, "short_contig": True,
        "protein_only": True, "reliability_note": "short<1kb;protein_only",
    }
    classify.write_contig_table(res, out_tsv)
    df = pd.read_csv(out_tsv, sep="\t").set_index("contig")
    assert int(df.loc["c_viroid", "circular_overlap_bp"]) == 40
    assert bool(df.loc["c_viroid", "short_contig"]) is True
    assert bool(df.loc["c_prot", "protein_only"]) is True
    assert "protein_only" in str(df.loc["c_prot", "reliability_note"])


def test_panel_viroid_namespace_short_and_circular_and_cli_parsing(tmp_path):
    assert panel.FEATURE_COLUMNS[-2:] == ["short_contigs_only", "circular_candidate"]
    contigs = pd.DataFrame({
        "contig": ["c1", "c2", "c3"],
        "length": [432, 2500, 500],
        "category": ["virus", "virus", "virus"],
        "layer": ["virus", "virus", "virus"],
        "method": ["blastn_viroid", "blastn", "blastn"],
        "best_hit": ["NC_V1", "NC_LONG", "NC_LONG"],
        "best_hit_title": ["Opuntia viroid 2", "Long virus", "Long virus"],
        "identity": [99.0, 98.0, 97.0],
        "circular_overlap_bp": [40, 0, 0],
    })
    ns, _ = panel.refs_namespaces(None, None, "", viroid="viroid_refs.fa")
    feats, _ = panel.define_features(contigs, None, {"virus"}, ns)
    assert list(feats.columns) == panel.FEATURE_COLUMNS
    by_acc = feats.set_index("accession")
    assert by_acc.loc["NC_V1", "namespace"] == "viroid:viroid_refs.fa"
    assert bool(by_acc.loc["NC_V1", "short_contigs_only"]) is True
    assert bool(by_acc.loc["NC_V1", "circular_candidate"]) is True
    assert bool(by_acc.loc["NC_LONG", "short_contigs_only"]) is False
    assert bool(by_acc.loc["NC_LONG", "circular_candidate"]) is False

    # Backward compatibility when contig_category.tsv omits optional columns
    minimal = contigs.drop(columns=["circular_overlap_bp"])
    feats_min, _ = panel.define_features(minimal, None, {"virus"}, ns)
    assert list(feats_min.columns) == panel.FEATURE_COLUMNS
    assert not feats_min["circular_candidate"].any()

    parser = cli.build_parser()
    a_run = parser.parse_args(["run", "--input-dir", "in", "-o", "out", "--viroid", "v.fa"])
    assert a_run.viroid == "v.fa"
    a_pb = parser.parse_args(["panel-build", "--run", "r", "-o", "p", "--viroid", "v.fa"])
    assert a_pb.viroid == "v.fa"
    with pytest.raises(ValueError, match="references.viroid"):
        config.check_references({"references": {"viroid": str(tmp_path / "missing.fa")}})


def _mini_tax(tmp_path: Path) -> tuple[Path, Path]:
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "9606\t|\t1\t|\tspecies\t|\n"
        "10239\t|\t1\t|\tsuperkingdom\t|\n"
        "101\t|\t10239\t|\tspecies\t|\n"
        "102\t|\t10239\t|\tspecies\t|\n"
    )
    names.write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        "10239\t|\tViruses\t|\t\t|\tscientific name\t|\n"
        "101\t|\tShortHit virus\t|\t\t|\tscientific name\t|\n"
        "102\t|\tLongHit virus\t|\t\t|\tscientific name\t|\n"
    )
    return nodes, names


def test_taxa_table_contamination_qc_and_hit_evidence(tmp_path, caplog):
    nodes, names = _mini_tax(tmp_path)
    lines = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches"]
    idx = 0
    for _ in range(12):                                  # >= 10% classified human contamination
        idx += 1
        lines.append(f"r{idx}\tchr1\t9606\t140\t0\t55\t150\t1")
    for _ in range(15):                                  # short-hit-only kept taxon
        idx += 1
        lines.append(f"r{idx}\tsegA\t101\t32\t0\t24\t150\t1")
    for _ in range(15):                                  # long-hit kept taxon
        idx += 1
        lines.append(f"r{idx}\tsegB\t102\t210\t0\t68\t150\t1")
    for _ in range(5):                                   # below-threshold read when min_hitlen=20
        idx += 1
        lines.append(f"r{idx}\tsegA\t101\t10\t0\t15\t150\t1")
    for _ in range(5):                                   # unclassified
        idx += 1
        lines.append(f"r{idx}\tunclassified\t0\t0\t0\t0\t150\t0")
    tsv = tmp_path / "S1.tsv"
    tsv.write_text("\n".join(lines) + "\n")

    out = tmp_path / "taxa_em"
    caplog.set_level(logging.WARNING, logger="unclassified_meta")
    taxa.build_table_from_per_read({"S1": tsv}, out, nodes, names, rank="S", min_score=20, min_hitlen=20,
                                   assign="em", imputations=2, seed=1)

    rec = manifest.verify(out)
    assert "contamination_qc.tsv" in rec["artifacts"]
    assert "hit_evidence.tsv" in rec["artifacts"]

    qc = pd.read_csv(out / "contamination_qc.tsv", sep="\t").set_index("sample")
    assert int(qc.loc["S1", "human_reads"]) == 12
    assert int(qc.loc["S1", "input_fragments"]) == 52
    assert int(qc.loc["S1", "classified_reads"]) == 42
    assert qc.loc["S1", "human_pct_input"] == pytest.approx(100.0 * 12 / 52, abs=1e-3)

    he = pd.read_csv(out / "hit_evidence.tsv", sep="\t").set_index("taxon_id")
    assert bool(he.loc[101, "short_hit_only"]) is True
    assert he.loc[101, "median_hitlen"] == 24.0
    assert he.loc[101, "pct_hitlen_ge35"] == 0.0
    assert bool(he.loc[102, "short_hit_only"]) is False
    assert he.loc[102, "median_hitlen"] == 68.0
    assert he.loc[102, "pct_hitlen_ge35"] == 100.0

    msgs = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert any("human (taxID 9606)" in m for m in msgs)
    assert any("max hitLength < 30 bp" in m for m in msgs)

    # Overwriting same directory with a 3-column synthetic file clears stale hit_evidence.tsv cleanly
    tsv3 = tmp_path / "S1_3col.tsv"
    tsv3.write_text("readID\tseqID\ttaxID\nr1\tsegA\t101\nr2\tsegB\t102\n")
    taxa.build_table_from_per_read({"S1": tsv3}, out, nodes, names, rank="S", assign="lca")
    rec2 = manifest.verify(out)
    assert "contamination_qc.tsv" in rec2["artifacts"]
    assert "hit_evidence.tsv" not in rec2["artifacts"]
    assert not (out / "hit_evidence.tsv").exists()


def test_da_imputations_parallel_matches_sequential(tmp_path, monkeypatch):
    # Create a sealed taxa folder with 4 EM imputations
    tdir = tmp_path / "taxa"
    tdir.mkdir()
    samples = ["A1", "A2", "B1", "B2"]
    feats = ["f1", "f2", "f3"]
    base = pd.DataFrame({"feature_id": feats, "A1": [10.0, 20.0, 5.0], "A2": [11.0, 19.0, 4.0],
                         "B1": [40.0, 18.0, 5.0], "B2": [42.0, 21.0, 6.0]})
    base.to_csv(tdir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"feature_id": feats, "label": feats, "namespace": "t", "accession": feats,
                  "identity_class": "taxon", "rank": "S", "evidence": "e", "lineage": "L"}).to_csv(
        tdir / "features.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": samples, "input_fragments": [100] * 4}).to_csv(tdir / "ledger.tsv", sep="\t", index=False)
    files = ["counts.tsv", "features.tsv", "ledger.tsv"]
    for m in range(1, 5):
        imp = base.copy()
        imp["B1"] = (imp["B1"] + m).astype(int)
        for s in samples:
            imp[s] = imp[s].astype(int)
        (tdir / "imputations").mkdir(exist_ok=True)
        imp.to_csv(tdir / f"imputations/counts_{m:03d}.tsv", sep="\t", index=False)
        pd.DataFrame({"sample": samples, "input_fragments": [100] * 4}).to_csv(
            tdir / f"imputations/ledger_{m:03d}.tsv", sep="\t", index=False)
        files += [f"imputations/counts_{m:03d}.tsv", f"imputations/ledger_{m:03d}.tsv"]
    manifest.seal(tdir, files, {"step": "taxa-table", "assignment": "em", "imputations": 4})

    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tgroup\nA1\tctrl\nA2\tctrl\nB1\ttreat\nB2\ttreat\n")

    recorded_threads = []

    def fake_run(cmd, capture_output=True, text=True):
        arg = lambda k: cmd[cmd.index(k) + 1]
        o = Path(arg("--outdir"))
        o.mkdir(parents=True, exist_ok=True)
        c = pd.read_csv(arg("--counts"), sep="\t")
        recorded_threads.append((Path(arg("--counts")).name, int(arg("--threads"))))
        shift = float(c["B1"].sum()) * 0.01
        pd.DataFrame({
            "feature_id": c["feature_id"], "label": c["feature_id"],
            "lfc_(Intercept)": 0.0, "se_(Intercept)": 0.5,
            "lfc_grouptreat": [1.5 + shift, 0.2, -0.1],
            "se_grouptreat": [0.25, 0.3, 0.3],
            "W_grouptreat": [6.0 + shift, 0.7, -0.3],
            "p_grouptreat": [1e-4, 0.5, 0.75],
            "q_grouptreat": [3e-4, 0.75, 0.75],
            "diff_grouptreat": ["TRUE", "FALSE", "FALSE"],
            "passed_ss_grouptreat": ["TRUE", "TRUE", "TRUE"],
            "diff_robust_grouptreat": ["TRUE", "FALSE", "FALSE"],
        }).to_csv(o / "ancombc2_results.tsv", sep="\t", index=False)
        if "--struc-zero" in cmd:
            pd.DataFrame({"feature_id": c["feature_id"], "structural_zero_ctrl": ["FALSE", "FALSE", "FALSE"],
                          "structural_zero_treat": ["FALSE", "FALSE", "FALSE"]}).to_csv(
                o / "structural_zeros.tsv", sep="\t", index=False)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(da, "find_rscript", lambda x: "Rscript")
    monkeypatch.setattr(da, "has_ancombc", lambda r: True)
    monkeypatch.setattr(da.subprocess, "run", fake_run)

    parser = cli.build_parser()
    for t in (1, 4):
        da.run_ancombc2(parser.parse_args([
            "da", "--counts", str(tdir / "counts.tsv"), "--features", str(tdir / "features.tsv"),
            "--metadata", str(meta), "--group", "group", "--imputations", "--struc-zero",
            "--threads", str(t), "-o", str(tmp_path / f"da_t{t}"),
        ]))

    d1, d4 = tmp_path / "da_t1", tmp_path / "da_t4"
    for name in ("mi_results.tsv", "mi_structural_zeros.tsv", "imputations/ancombc2_results_002.tsv",
                 "imputations/structural_zeros_003.tsv"):
        assert (d1 / name).read_bytes() == (d4 / name).read_bytes()
    imp_calls = [th for fname, th in recorded_threads if "counts_00" in fname]
    assert 1 in imp_calls and len(imp_calls) == 8
