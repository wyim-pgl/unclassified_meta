"""Unit tests for Centrifuger contig classification, protozoa taxonomy mapping, and faidx panel extraction."""
import os
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import classify, cli, config, panel, pipeline, plots, summarize


def _write_mini_taxonomy(d: Path, *, inspect_names: bool = False) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    # 1 -> 2 Bacteria -> 543 Enterobacteriaceae -> {562 E. coli, 564 E. fergusonii}
    # 1 -> 2759 Eukaryota -> 2698737 Sar -> 5888 P. tetraurelia; 2759 -> 999999 unknown clade; 1 -> 12884 Viroids -> 185751
    nodes = [
        ("1", "1", "no rank"),
        ("2", "1", "superkingdom"),
        ("543", "2", "family"),
        ("562", "543", "species"),
        ("564", "543", "species"),
        ("12884", "1", "superkingdom"),
        ("185751", "12884", "genus"),
        ("2759", "1", "superkingdom"),
        ("4751", "2759", "kingdom"),
        ("33090", "2759", "kingdom"),
        ("33208", "2759", "kingdom"),
        ("2698737", "2759", "clade"),
        ("5888", "2698737", "species"),
        ("999999", "2759", "clade"),
    ]
    (d / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, p, r in nodes))
    names = [
        ("1", "root"),
        ("2", "Bacteria"),
        ("543", "Enterobacteriaceae"),
        ("562", "Escherichia coli"),
        ("564", "Escherichia fergusonii"),
        ("185751", "Pospiviroid"),
        ("5888", "Paramecium tetraurelia"),
        ("999999", "Unranked eukaryote"),
    ]
    if inspect_names:
        (d / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\tscientific name\t|\n" for t, n in names))
    else:
        (d / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names))
    return d


def test_kraken_category_protozoa_and_viroids():
    parent = {
        "1": "1",
        "10239": "1",
        "12884": "1",
        "185751": "12884",
        "2759": "1",
        "4751": "2759",
        "33090": "2759",
        "33208": "2759",
        "2698737": "2759",
        "5888": "2698737",
        "554915": "2759",
        "5755": "554915",
        "999999": "2759",
    }
    assert classify.kraken_category("5888", parent) == "protozoa"
    assert classify.kraken_category("5755", parent) == "protozoa"
    assert classify.kraken_category("999999", parent) == "other_eukaryote"
    assert classify.kraken_category("4751", parent) == "fungi"
    assert classify.kraken_category("33090", parent) == "plant"
    assert classify.kraken_category("33208", parent) == "animal"
    assert classify.kraken_category("185751", parent) == "virus"


def test_config_centrifuger_validation_and_cli_parsing(tmp_path):
    tax = _write_mini_taxonomy(tmp_path / "tax")
    p1 = tmp_path / "db1"
    p2 = tmp_path / "db2"
    (tmp_path / "db1.1.cfr").write_bytes(b"cfr1")
    (tmp_path / "db2.1.cfr").write_bytes(b"cfr2")

    bad_db = config.load_config(None, {"references": {"centrifuger_db": [str(tmp_path / "missing")], "centrifuger_taxonomy": str(tax)}})
    with pytest.raises(ValueError, match="centrifuger_db"):
        config.check_references(bad_db)

    no_tax = config.load_config(None, {"references": {"centrifuger_db": [str(p1)]}})
    with pytest.raises(ValueError, match="centrifuger_taxonomy"):
        config.check_references(no_tax)

    bad_tax = config.load_config(None, {"references": {"centrifuger_db": str(p1), "centrifuger_taxonomy": str(tmp_path / "empty_tax")}})
    with pytest.raises(ValueError, match="nodes file not found"):
        config.check_references(bad_tax)

    req_refs = {}
    for key in ("rrna", "virus", "virus_protein", "protein"):
        f = tmp_path / f"{key}.ref"
        f.write_text(">x\nACGT\n")
        req_refs[key] = str(f)
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">h\nACGT\n")
    req_refs["host"] = [{"name": "host_plant", "fasta": str(host_fa)}]

    good = config.load_config(None, {"references": {**req_refs, "centrifuger_db": [str(p1), str(p2)], "centrifuger_taxonomy": str(tax)}})
    config.check_references(good)

    good_dict_tax = config.load_config(None, {
        "references": {**req_refs, "centrifuger_db": str(p1),
                       "centrifuger_taxonomy": {"nodes": str(tax / "nodes.dmp"), "names": str(tax / "names.dmp")}}
    })
    config.check_references(good_dict_tax)

    args = cli.build_parser().parse_args([
        "run", "--input-dir", str(tmp_path),
        "--centrifuger-db", str(p1), "--centrifuger-db", str(p2),
        "--centrifuger-taxonomy", str(tax),
        "--centrifuger-min-hitlen", "80",
        "--centrifuger-min-score", "64",
        "--centrifuger-hitk-factor", "0",
    ])
    parsed = cli._cfg(args)
    assert parsed["references"]["centrifuger_db"] == [str(p1), str(p2)]
    assert parsed["references"]["centrifuger_taxonomy"] == str(tax)
    assert parsed["thresholds"]["centrifuger"]["min_hitlen"] == 80
    assert parsed["thresholds"]["centrifuger"]["min_score"] == 64
    assert parsed["thresholds"]["centrifuger"]["hitk_factor"] == 0


def test_classifier_centrifuger_multi_index_thresholds_and_lca(tmp_path, monkeypatch):
    tax = _write_mini_taxonomy(tmp_path / "tax", inspect_names=True)
    db1 = tmp_path / "idx_prok"
    db2 = tmp_path / "idx_euk"
    (tmp_path / "idx_prok.1.cfr").write_bytes(b"prok")
    (tmp_path / "idx_euk.1.cfr").write_bytes(b"euk")

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mock_cfr = bin_dir / "centrifuger"
    mock_cfr.write_text(f"""#!/usr/bin/env python3
import sys
args = sys.argv[1:]
idx = args[args.index("-x") + 1]
print("readID\\tseqID\\ttaxID\\tscore\\t2ndBestScore\\thitLength\\tqueryLength\\tnumMatches")
if idx.endswith("idx_prok"):
    print("c_bact\\tseq1\\t562\\t500\\t0\\t120\\t300\\t1")
    print("c_low\\tseq1\\t562\\t100\\t0\\t40\\t300\\t1")
    print("c_proto\\tseq1\\t562\\t80\\t0\\t65\\t400\\t1")
    print("c_tie\\tseq1\\t562\\t200\\t200\\t90\\t500\\t1")
else:
    print("c_proto\\tseq2\\t5888\\t450\\t0\\t200\\t400\\t1")
    print("c_tie\\tseq2\\t564\\t200\\t200\\t88\\t500\\t1")
    print("c_viroid\\tseq3\\t185751\\t320\\t0\\t150\\t300\\t1")
    print("c_unclass\\tunclassified\\t0\\t0\\t0\\t0\\t300\\t0")
""")
    mock_cfr.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    contigs = tmp_path / "contigs.fa"
    contigs.write_text("".join(
        f">{name}\n{'ACGT' * 100}\n"
        for name in ("c_bact", "c_low", "c_proto", "c_tie", "c_viroid", "c_unclass")
    ))
    cfg = config.load_config(None, {
        "priority": ["centrifuger"],
        "references": {"centrifuger_db": [str(db1), str(db2)], "centrifuger_taxonomy": str(tax)},
        "thresholds": {"centrifuger": {"min_hitlen": 60, "min_score": 50}},
    })
    work = tmp_path / "work"
    work.mkdir()
    res = classify.Classifier(cfg, work, threads=2).run(contigs)

    assert res["c_bact"]["category"] == "bacteria"
    assert res["c_bact"]["best_hit_title"] if "best_hit_title" in res["c_bact"] else res["c_bact"]["title"] == "Escherichia coli"
    assert res["c_proto"]["category"] == "protozoa"
    assert res["c_proto"]["hit"] == "5888"
    assert res["c_proto"]["title"] == "Paramecium tetraurelia"
    assert res["c_proto"]["cover"] == pytest.approx(0.5)
    assert res["c_tie"]["category"] == "bacteria"
    assert res["c_tie"]["hit"] == "543"
    assert res["c_tie"]["title"] == "Enterobacteriaceae"
    assert res["c_viroid"]["category"] == "virus"
    assert res["c_low"]["category"] == "unclassified"
    assert res["c_unclass"]["category"] == "unclassified"

    cats = summarize.ordered_categories(["unclassified", "protozoa", "bacteria", "fungi", "virus"])
    assert cats == ["virus", "bacteria", "fungi", "protozoa", "unclassified"]
    assert plots.color("protozoa", []) != "#999999"


def test_pipeline_reference_identity_and_panel_centrifuger_faidx(tmp_path):
    tax = _write_mini_taxonomy(tmp_path / "tax")
    p1 = tmp_path / "idx"
    s1 = tmp_path / "idx.1.cfr"
    s1.write_bytes(b"v1")
    refs = {"centrifuger_db": [str(p1)], "centrifuger_taxonomy": str(tax)}
    id1 = pipeline.reference_identity(refs)
    s1.write_bytes(b"v2-changed")
    id2 = pipeline.reference_identity(refs)
    assert id1 != id2

    df = pd.DataFrame([
        {"contig": "c1", "length": 400, "category": "protozoa", "layer": "centrifuger",
         "method": "centrifuger", "best_hit": "5888", "best_hit_title": "Paramecium tetraurelia",
         "identity": None},
    ])
    ns, _ = panel.refs_namespaces(None, None)
    assert ns["centrifuger"] == "centrifuger_taxid"
    feats, c2f = panel.define_features(df, None, {"protozoa"}, ns)
    assert len(feats) == 1
    assert feats.iloc[0]["feature_id"] == "centrifuger_taxid|taxid:5888|centrifuger"
    assert "(Centrifuger contig assignment)" in feats.iloc[0]["label"]
    assert c2f["c1"] == feats.iloc[0]["feature_id"]

    # Test samtools faidx O(k) lookup + missing-id guard
    import subprocess
    fa = tmp_path / "refs.fa"
    fa.write_text(">seqA desc A\nACGTACGT\n>seqB desc B\nTTTTGGGG\n>seqC desc C\nCCCCAAAA\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    ids_file = tmp_path / "want.txt"
    ids_file.write_text("seqA\nseq_missing\nseqC\n")
    out = tmp_path / "extracted.fa"
    panel._extract_reference_fasta(fa, ids_file, out, tmp_path / "found.txt")
    got = out.read_text()
    assert ">seqA\nACGTACGT\n" in got
    assert ">seqC\nCCCCAAAA\n" in got
    assert "seq_missing" not in got


def test_protein_ox_taxonomy_classification_and_uniprot_panel_binning(tmp_path, monkeypatch):
    tax = _write_mini_taxonomy(tmp_path / "tax", inspect_names=True)
    # Add fungi taxid 13684 -> 4751 and merged taxid 99562 -> 562
    with open(tax / "nodes.dmp", "a") as fh:
        fh.write("13684\t|\t4751\t|\tspecies\t|\n")
        fh.write("3702\t|\t33090\t|\tspecies\t|\n")
    (tax / "merged.dmp").write_text("99562\t|\t562\t|\n")

    # Validation: --protein-ox-taxonomy requires taxonomy
    req_refs = {}
    for key in ("rrna", "virus", "virus_protein", "protein"):
        f = tmp_path / f"{key}.ref"
        f.write_text(">x\nACGT\n")
        req_refs[key] = str(f)
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">h\nACGT\n")
    req_refs["host"] = [{"name": "host_plant", "fasta": str(host_fa)}]

    bad_cfg = config.load_config(None, {"references": req_refs, "thresholds": {"protein": {"assign_ox_category": True}}})
    with pytest.raises(ValueError, match="assign_ox_category"):
        config.check_references(bad_cfg)

    args = cli.build_parser().parse_args([
        "run", "--input-dir", str(tmp_path),
        "--protein-ox-taxonomy", "--protein-taxonomy", str(tax),
    ])
    parsed = cli._cfg(args)
    assert parsed["thresholds"]["protein"]["assign_ox_category"] is True
    assert parsed["references"]["protein_taxonomy"] == str(tax)

    # Mock diamond for protein layer
    prot_dmnd = tmp_path / "sprot_cellular.dmnd"
    prot_dmnd.write_bytes(b"dmnd")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mock_diamond = bin_dir / "diamond"
    mock_diamond.write_text("""#!/usr/bin/env python3
import sys
args = sys.argv[1:]
out = args[args.index("-o") + 1]
with open(out, "w") as fh:
    fh.write("c_fung1\\tsp|P1|GPD_PARNO\\t80.0\\t120\\t400\\t1\\t360\\t1e-30\\t200\\tsp|P1|GPD_PARNO GAPDH OS=Parastagonospora nodorum OX=13684 GN=GPD1 PE=3 SV=1\\n")
    fh.write("c_fung2\\tsp|P2|ACT_PARNO\\t85.0\\t100\\t400\\t1\\t300\\t1e-25\\t180\\tsp|P2|ACT_PARNO Actin OS=Parastagonospora nodorum OX=13684 GN=ACT1 PE=3 SV=1\\n")
    fh.write("c_bact\\tsp|P3|DNAA_ECOLI\\t90.0\\t150\\t400\\t1\\t450\\t1e-40\\t250\\tsp|P3|DNAA_ECOLI DnaA OS=Escherichia coli (strain K12) OX=99562 GN=dnaA PE=1 SV=1\\n")
    fh.write("c_proto\\tsp|P4|TUB_PARTE\\t75.0\\t110\\t400\\t1\\t330\\t1e-20\\t150\\tsp|P4|TUB_PARTE Tubulin OS=Paramecium tetraurelia OX=5888 PE=3 SV=1\\n")
    fh.write("c_plant\\tsp|P5|RBCL_ARATH\\t95.0\\t150\\t400\\t1\\t450\\t1e-50\\t300\\tsp|P5|RBCL_ARATH RuBisCO OS=Arabidopsis thaliana OX=3702 GN=rbcL PE=1 SV=1\\n")
    fh.write("c_noox\\tsp|P6|UNK\\t70.0\\t100\\t400\\t1\\t300\\t1e-15\\t120\\tsp|P6|UNK Unknown hypothetical\\n")
""")
    mock_diamond.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    contigs = tmp_path / "contigs.fa"
    contigs.write_text("".join(
        f">{n}\n{'ACGT' * 100}\n"
        for n in ("c_fung1", "c_fung2", "c_bact", "c_proto", "c_plant", "c_noox")
    ))

    # Default (backward-compatible) mode keeps everything as 'protein'
    cfg_default = config.load_config(None, {
        "priority": ["protein"],
        "references": {"protein": str(prot_dmnd)},
    })
    res_def = classify.Classifier(cfg_default, tmp_path / "w_def", threads=1).run(contigs)
    assert all(res_def[k]["category"] == "protein" for k in ("c_fung1", "c_bact", "c_plant", "c_noox"))

    # OX taxonomy mode assigns cellular categories cleanly
    cfg_ox = config.load_config(None, {
        "priority": ["protein"],
        "references": {"protein": str(prot_dmnd), "protein_taxonomy": str(tax)},
        "thresholds": {"protein": {"assign_ox_category": True}},
    })
    res_ox = classify.Classifier(cfg_ox, tmp_path / "w_ox", threads=1).run(contigs)
    assert res_ox["c_fung1"]["category"] == "fungi"
    assert res_ox["c_fung2"]["category"] == "fungi"
    assert res_ox["c_bact"]["category"] == "bacteria"
    assert res_ox["c_proto"]["category"] == "protozoa"
    assert res_ox["c_plant"]["category"] == "plant"
    assert res_ox["c_noox"]["category"] == "protein"

    # panel.define_features bins Swiss-Prot OS= proteins cleanly and excludes plant
    assert panel.organism_of("sp|P3|DNAA_ECOLI DnaA OS=Escherichia coli (strain K12) OX=99562 GN=dnaA PE=1 SV=1") == "Escherichia coli (strain K12)"
    assert panel.organism_of("YP_1.1 [Virus Q]") == "Virus Q"

    df = pd.DataFrame([
        {"contig": k, "length": 400, "category": v["category"], "layer": v["layer"],
         "method": v["method"], "best_hit": v["hit"], "best_hit_title": v["title"], "identity": v["identity"]}
        for k, v in res_ox.items()
    ])
    ns, _ = panel.refs_namespaces(None, None)
    feats, c2f = panel.define_features(df, None, {"bacteria", "fungi", "protozoa"}, ns)
    assert len(feats) == 3  # Parastagonospora nodorum (2 contigs merged), E. coli, Paramecium tetraurelia
    by_fid = feats.set_index("feature_id")
    assert "protein_ref_unversioned|org:Parastagonospora_nodorum|protein_like" in by_fid.index
    assert by_fid.loc["protein_ref_unversioned|org:Parastagonospora_nodorum|protein_like", "n_contigs"] == 2
    assert by_fid.loc["protein_ref_unversioned|org:Parastagonospora_nodorum|protein_like", "label"] == "Parastagonospora nodorum-like (protein only)"
    assert "c_plant" not in c2f
    assert "c_noox" not in c2f

