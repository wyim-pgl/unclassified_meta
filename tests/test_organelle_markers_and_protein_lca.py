"""Tests for Stage 1 low-complexity + species organelle filtering, 2-tier organelle split,
domain-aware rRNA/organelle auto-wiring, UNITE ITS + EukDetect2 marker cross-validation,
and balanced protein top-5% bitscore OX=<taxid> LCA."""
from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

import pandas as pd
import pytest

from unclassified_meta import classify, cli, config, full_pipeline, manifest, panel, refs


def _write_taxonomy(tax_dir: Path) -> Path:
    tax_dir.mkdir(parents=True, exist_ok=True)
    nodes = [
        ("1", "1", "no rank"),
        ("131567", "1", "no rank"),
        ("2", "131567", "superkingdom"),
        ("562", "2", "species"),
        ("2759", "131567", "superkingdom"),
        ("4751", "2759", "kingdom"),
        ("147541", "4751", "class"),
        ("5498", "147541", "genus"),
        ("29002", "147541", "genus"),
        ("27337", "4751", "species"),
        ("33090", "2759", "kingdom"),
        ("4232", "33090", "species"),
        ("3702", "33090", "species"),
        ("33208", "2759", "kingdom"),
        ("9606", "33208", "species"),
        ("10090", "33208", "species"),
        ("9913", "33208", "species"),
        ("7227", "33208", "species"),
        ("4932", "4751", "species"),
        ("559292", "4932", "strain"),
        ("4896", "4751", "species"),
        ("2698737", "2759", "clade"),
        ("5820", "2698737", "genus"),
    ]
    names = [
        ("1", "root"),
        ("131567", "cellular organisms"),
        ("2", "Bacteria"),
        ("562", "Escherichia coli"),
        ("2759", "Eukaryota"),
        ("4751", "Fungi"),
        ("147541", "Dothideomycetes"),
        ("5498", "Cladosporium"),
        ("29002", "Alternaria"),
        ("27337", "Verticillium dahliae"),
        ("4932", "Saccharomyces cerevisiae"),
        ("559292", "Saccharomyces cerevisiae S288C"),
        ("4896", "Schizosaccharomyces pombe"),
        ("33090", "Viridiplantae"),
        ("4232", "Helianthus annuus"),
        ("3702", "Arabidopsis thaliana"),
        ("33208", "Metazoa"),
        ("9606", "Homo sapiens"),
        ("10090", "Mus musculus"),
        ("9913", "Bos taurus"),
        ("7227", "Drosophila melanogaster"),
        ("2698737", "Sar"),
        ("5820", "Plasmodium"),
    ]
    (tax_dir / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, p, r in nodes))
    (tax_dir / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names))
    return tax_dir


def _make_exe(path: Path, body: str) -> None:
    path.write_text(body)
    path.chmod(0o755)


def test_preprocess_low_complexity_default_on_and_organelle_depletion(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    cmd_log = tmp_path / "cmds.log"

    _make_exe(bin_dir / "fastp", f"""#!/usr/bin/env python3
import shutil, sys, json
from pathlib import Path
args = sys.argv[1:]
Path({str(cmd_log)!r}).open("a").write("fastp " + " ".join(args) + "\\n")
shutil.copyfile(args[args.index("-i") + 1], args[args.index("-o") + 1])
if "-j" in args:
    Path(args[args.index("-j") + 1]).write_text(json.dumps({{"filtering_result": {{"low_complexity_reads": 7}}}}))
if "-h" in args:
    Path(args[args.index("-h") + 1]).write_text("<html/>")
""")
    _make_exe(bin_dir / "bowtie2-build", f"""#!/usr/bin/env python3
import sys
from pathlib import Path
args = sys.argv[1:]
Path({str(cmd_log)!r}).open("a").write("bowtie2-build " + " ".join(args) + "\\n")
Path(args[-1] + ".1.bt2").write_bytes(b"bt2")
""")
    _make_exe(bin_dir / "bowtie2", f"""#!/usr/bin/env python3
import sys
from pathlib import Path
args = sys.argv[1:]
Path({str(cmd_log)!r}).open("a").write("bowtie2 " + " ".join(args) + "\\n")
print("MOCK_SINGLE\\t" + args[args.index("-U") + 1])
""")
    _make_exe(bin_dir / "samtools", """#!/usr/bin/env python3
import gzip, sys
args = sys.argv[1:]
if args[0] == "view":
    sys.stdout.write(sys.stdin.read())
elif args[0] == "fastq":
    out = args[args.index("-0") + 1]
    src = sys.stdin.read().strip().split("\\t")[1]
    data = gzip.open(src, "rb").read()
    with gzip.open(out, "wb") as fh:
        fh.write(data)
""")
    monkeypatch.setenv("PATH", f"{bin_dir}:{shutil.os.environ.get('PATH', '')}")

    fq = tmp_path / "raw" / "S1.fastq.gz"
    fq.parent.mkdir()
    with gzip.open(fq, "wt") as fh:
        for i in range(10):
            fh.write(f"@r{i}\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n")
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">chr1\nACGTACGTACGTACGT\n")
    org_fa = tmp_path / "human_mt.fa"
    org_fa.write_text(">NC_012920.1\nACGTACGTACGTACGT\n")
    sheet = tmp_path / "samples.tsv"
    sheet.write_text(f"sample\tr1\nS1\t{fq}\n")

    out_on = tmp_path / "pre_on"
    assert cli.main([
        "preprocess", "--samples", str(sheet), "--mode", "dna", "--domain", "human",
        "--host-index", str(host_fa), "--organelle-index", str(org_fa), "-o", str(out_on), "-t", "2",
    ]) == 0
    rec = manifest.verify(out_on, required=("samplesheet.clean.tsv", "preprocess_summary.tsv"))
    assert rec["low_complexity_filter"] is True
    assert rec["complexity_threshold"] == 30
    assert rec["trim_poly_g"] is True
    assert rec["organelle_index"] == str(org_fa)
    df = pd.read_csv(out_on / "preprocess_summary.tsv", sep="\t")
    assert int(df.loc[0, "low_complexity_reads"]) == 7
    assert int(df.loc[0, "after_host"]) == 10
    logs = cmd_log.read_text().splitlines()
    fastp_line = next(l for l in logs if l.startswith("fastp "))
    assert "-g" in fastp_line.split() and "-y" in fastp_line.split() and "-Y 30" in fastp_line
    assert sum(1 for l in logs if l.startswith("bowtie2 ")) == 2

    cmd_log.write_text("")
    out_off = tmp_path / "pre_off"
    assert cli.main([
        "preprocess", "--samples", str(sheet), "--mode", "dna", "--domain", "environment",
        "--no-low-complexity-filter", "--no-trim-poly-g", "-o", str(out_off), "-t", "2",
    ]) == 0
    fastp_off = next(l for l in cmd_log.read_text().splitlines() if l.startswith("fastp "))
    assert "-y" not in fastp_off.split() and "-g" not in fastp_off.split()

    # Multi-species --organelle-species human,mouse in Stage 1 preprocess (must verify sealed organelle manifest)
    rdir_sp = tmp_path / "refs_sp"
    (rdir_sp / "organelle" / "models").mkdir(parents=True)
    (rdir_sp / "organelle" / "models" / "human_organelle.fna").write_text(">NC_012920.1\nACGTACGTACGTACGT\n")
    (rdir_sp / "organelle" / "models" / "mouse_organelle.fna").write_text(">NC_005089.1\nTGCATGCATGCATGCA\n")
    out_sp_unsealed = tmp_path / "pre_sp_unsealed"
    assert cli.main([
        "preprocess", "--samples", str(sheet), "--mode", "dna", "--domain", "human",
        "--host-index", str(host_fa), "--refs", str(rdir_sp), "--organelle-species", "human,mouse",
        "-o", str(out_sp_unsealed), "-t", "2",
    ]) != 0
    manifest.seal(
        rdir_sp / "organelle",
        ["models/human_organelle.fna", "models/mouse_organelle.fna"],
        {"step": "test"},
    )
    out_sp = tmp_path / "pre_sp"
    assert cli.main([
        "preprocess", "--samples", str(sheet), "--mode", "dna", "--domain", "human",
        "--host-index", str(host_fa), "--refs", str(rdir_sp), "--organelle-species", "human,mouse",
        "-o", str(out_sp), "-t", "2",
    ]) == 0
    rec_sp = manifest.verify(out_sp, required=("samplesheet.clean.tsv", "preprocess_summary.tsv"))
    assert rec_sp["organelle_species"] == ["human", "mouse"]
    comb_txt = (out_sp / "work" / "organelle_species_combined.fna").read_text()
    assert "NC_012920.1" in comb_txt and "NC_005089.1" in comb_txt


def test_two_tier_organelle_split_and_domain_auto_wiring(tmp_path, monkeypatch):
    tax_dir = _write_taxonomy(tmp_path / "tax")
    monkeypatch.setattr(refs, "require", lambda *a, **k: None)
    monkeypatch.setattr(refs, "bind_blast_db", lambda f: None)
    monkeypatch.setattr(refs, "db_files", lambda f: [])

    raw_org = tmp_path / "raw_organelles.fna"
    seq250 = "ACGT" * 70
    raw_org.write_text(
        f">NC_012920.1 Homo sapiens mitochondrion, complete genome\n{seq250}\n"
        f">NC_005089.1 Mus musculus mitochondrion, complete genome\n{seq250}\n"
        f">NC_006853.1 Bos taurus mitochondrion, complete genome\n{seq250}\n"
        f">NC_024511.2 Drosophila melanogaster mitochondrion, complete genome\n{seq250}\n"
        f">NC_007942.1 Helianthus annuus chloroplast, complete genome\n{seq250}\n"
        f">NC_000932.1 Arabidopsis thaliana chloroplast, complete genome\n{seq250}\n"
        f">NC_001224.1 Saccharomyces cerevisiae S288C mitochondrion, complete genome\n{seq250}\n"
        f">NC_001326.1 Schizosaccharomyces pombe mitochondrion, complete genome\n{seq250}\n"
        f">NW_009276968.1 Verticillium dahliae VdLs.17 mitochondrial scaffold\n{seq250}\n"
        f">NW_021703914.1 Plasmodium apicoplast, complete sequence\n{seq250}\n"
    )
    rdir = tmp_path / "refs"
    for sub, fn in (("viral", "refseq_viral.fna"), ("rrna", "plant_rrna.fasta")):
        (rdir / sub).mkdir(parents=True, exist_ok=True)
        (rdir / sub / fn).write_text(">s\nACGT\n")
    (rdir / "rrna" / "metazoa_rrna.fasta").write_text(">m\nACGT\n")
    (rdir / "rrna" / "eukaryote_rrna.fasta").write_text(">e\nACGT\n")
    (rdir / "viral" / "refseq_viral_protein.dmnd").write_bytes(b"dmnd")
    (rdir / "protein").mkdir(parents=True, exist_ok=True)
    (rdir / "protein" / "sprot_viridiplantae.dmnd").write_bytes(b"dmnd")
    (rdir / "human").mkdir(parents=True, exist_ok=True)
    (rdir / "human" / "human_t2t_chm13v2.fna").write_text(">chr1\nACGT\n")

    vt = refs.download_refs(
        rdir, only=("organelle",), taxonomy_dir=tax_dir, organelle_fastas=[raw_org]
    )
    assert "microbial_organelle_ox" in vt.read_text()
    manifest.verify(rdir / "organelle", required=refs.ORGANELLE_FILES)

    hum_txt = (rdir / "organelle" / "human_mitochondrion.fna").read_text()
    assert "NC_012920.1" in hum_txt and "NC_012920.1_circular_junction" in hum_txt
    assert "Bos taurus" not in hum_txt and "Verticillium" not in hum_txt

    mouse_txt = (rdir / "organelle" / "mouse_mitochondrion.fna").read_text()
    assert "NC_005089.1" in mouse_txt and "NC_005089.1_circular_junction" in mouse_txt
    assert "Homo sapiens" not in mouse_txt

    # Model-species organelle presets (including yeast strain S288C -> yeast, fission_yeast, arabidopsis, drosophila, mouse, cattle)
    cat_df = pd.read_csv(rdir / "organelle" / "MODEL_SPECIES.tsv", sep="\t").set_index("species_key")
    assert {"human", "mouse", "cattle", "drosophila", "arabidopsis", "yeast", "fission_yeast"} <= set(cat_df.index)
    yeast_txt = (rdir / "organelle" / "models" / "yeast_organelle.fna").read_text()
    assert "Saccharomyces cerevisiae S288C" in yeast_txt and "NC_001224.1_circular_junction" in yeast_txt

    # Alias & multi-species resolution (--organelle-species human,mus_musculus,scerevisiae)
    resolved_paths = refs.model_organelle_paths(rdir, ["human,mus_musculus", "scerevisiae"])
    assert [p.name for p in resolved_paths] == ["human_organelle.fna", "mouse_organelle.fna", "yeast_organelle.fna"]

    hd_txt = (rdir / "organelle" / "host_dietary_organelle.fna").read_text()
    assert "Homo sapiens" in hd_txt and "Mus musculus" in hd_txt and "Bos taurus" in hd_txt and "Helianthus annuus" in hd_txt
    # Fungal (including yeast!) & Protozoan organelles MUST NEVER enter default host/dietary organelle depletion!
    assert "Verticillium" not in hd_txt and "Plasmodium" not in hd_txt and "Saccharomyces" not in hd_txt

    mic_txt = (rdir / "organelle" / "microbial_organelle_ox.fna").read_text()
    assert "Verticillium dahliae" in mic_txt and "OX=27337" in mic_txt
    assert "Saccharomyces cerevisiae S288C" in mic_txt and "OX=559292" in mic_txt
    assert "Plasmodium" in mic_txt and "OX=5820" in mic_txt
    assert "Homo sapiens" not in mic_txt and "Helianthus" not in mic_txt

    # Opt-in --organelle-species yeast puts yeast_organelle.fna into Stage 3 host organelle depletion
    cfg_yeast = config.load_config(None, {
        "domain": "environment",
        "references": {"refs_dir": str(rdir), "protein_taxonomy": str(tax_dir), "organelle_species": ["scerevisiae"]},
    })
    assert Path(cfg_yeast["references"]["organelle"]).name == "yeast_organelle.fna"

    cfg_h_mouse = config.load_config(None, {
        "domain": "human",
        "references": {"refs_dir": str(rdir), "protein_taxonomy": str(tax_dir), "organelle_species": ["mouse"]},
    })
    assert [Path(p).name for p in config.organelle_fastas(cfg_h_mouse["references"])] == [
        "host_dietary_organelle.fna",
        "mouse_organelle.fna",
    ]

    cfg_h = config.load_config(None, {
        "domain": "human",
        "references": {"refs_dir": str(rdir), "protein_taxonomy": str(tax_dir)},
    })
    assert Path(cfg_h["references"]["rrna"]).name == "metazoa_rrna.fasta"
    assert Path(cfg_h["references"]["organelle"]).name == "host_dietary_organelle.fna"
    assert Path(cfg_h["references"]["microbial_organelle"]).name == "microbial_organelle_ox.fna"

    cfg_p = config.load_config(None, {
        "domain": "plant",
        "references": {"refs_dir": str(rdir), "protein_taxonomy": str(tax_dir), "host": [{"name": "h", "fasta": str(raw_org)}]},
    })
    assert Path(cfg_p["references"]["rrna"]).name == "plant_rrna.fasta"
    assert Path(cfg_p["references"]["organelle"]).name == "viridiplantae_organelle.fna"
    assert Path(cfg_p["references"]["microbial_organelle"]).name == "microbial_organelle_ox.fna"

    cfg_e = config.load_config(None, {
        "domain": "environment",
        "references": {"refs_dir": str(rdir), "protein_taxonomy": str(tax_dir)},
    })
    assert Path(cfg_e["references"]["rrna"]).name == "eukaryote_rrna.fasta"
    assert cfg_e["references"]["organelle"] is None
    assert Path(cfg_e["references"]["microbial_organelle"]).name == "microbial_organelle_ox.fna"


def test_balanced_protein_top5pct_ox_lca_blocks_cross_kingdom_ties(tmp_path):
    tax_dir = _write_taxonomy(tmp_path / "tax")
    parent, merged = classify._protein_taxonomy_parent({"protein_taxonomy": str(tax_dir)})

    tsv = tmp_path / "protein.diamond.tsv"
    # c_tie: conserved enzyme where Bacteria (OX=562, bits=410) and Fungi (OX=5498, bits=402 >= 0.95*410=389.5) tie -> LCA=131567 ('other')
    # c_fungi: clear fungal support across two fungal genera (OX=5498 bits=390, OX=29002 bits=380; bacterial hit far below at bits=210) -> LCA=147541 ('fungi')
    # c_lowcov: fungal hit covering only 100/1000 bp (0.10 < min_cover=0.25) -> dropped!
    tsv.write_text(
        "c_tie\tFUNG_1\t72.0\t280\t1000\t1\t840\t1e-80\t402\tFungal enzyme OX=5498\n"
        "c_tie\tBACT_1\t73.0\t280\t1000\t1\t840\t1e-82\t410\tBacterial enzyme OX=562\n"
        "c_fungi\tCLAD_1\t71.0\t260\t900\t1\t780\t1e-75\t390\tCladosporium protein OX=5498\n"
        "c_fungi\tALT_1\t69.5\t260\t900\t1\t780\t1e-72\t380\tAlternaria protein OX=29002\n"
        "c_fungi\tBACT_2\t41.0\t200\t900\t1\t600\t1e-25\t210\tDistant bacterial homolog OX=562\n"
        "c_lowcov\tCLAD_2\t80.0\t33\t1000\t1\t100\t1e-12\t120\tShort fungal domain OX=5498\n"
        "c_split_subjects\tBACT_A\t85.0\t50\t1000\t1\t150\t1e-30\t400\tBacterial domain OX=562\n"
        "c_split_subjects\tFUNG_B\t80.0\t66\t1000\t501\t700\t1e-12\t120\tUnrelated fungal domain OX=5498\n"
    )
    res = classify.parse_blast_ox_lca(
        tsv,
        parent=parent,
        merged=merged,
        max_evalue=1e-10,
        min_cover=0.25,
        top_fraction=0.95,
        default_category="protein",
    )
    assert set(res) == {"c_tie", "c_fungi"}
    assert res["c_tie"]["ox_taxid"] == "131567"
    assert res["c_tie"]["ox_category"] == "other"
    assert "OX_LCA=131567;n=2" in res["c_tie"]["title"]

    assert res["c_fungi"]["ox_taxid"] == "147541"
    assert res["c_fungi"]["ox_category"] == "fungi"
    assert panel.organism_of(
        "XP_1.1 hypothetical protein [Cladosporium sphaerospermum] OX=5498 [OX_LCA=147541;n=2]"
    ) == "Cladosporium sphaerospermum"
    fungi_ctab = pd.DataFrame([{
        "contig": "c_fungi",
        "length": 900,
        "category": "fungi",
        "layer": "protein",
        "method": "diamond_blastx",
        "best_hit": res["c_fungi"]["hit"],
        "best_hit_title": f"XP_1.1 hypothetical protein [Cladosporium] OX=5498 [OX_LCA=147541;n=2]",
        "identity": 71.0,
        "cover": 0.86,
    }])
    f_feats, _ = panel.define_features(fungi_ctab, None, {"fungi"}, {"protein": "prot_test"})
    assert len(f_feats) == 1
    assert f_feats.loc[0, "label"] == "Cladosporium-like (protein only)"
    assert "OX_LCA" not in f_feats.loc[0, "label"]


@pytest.mark.skipif(
    any(not shutil.which(t) for t in ("blastn", "makeblastdb", "diamond", "minimap2")),
    reason="blastn, makeblastdb, diamond, and minimap2 are required",
)
def test_classifier_nucleotide_first_markers_crosscheck_and_panel_features(tmp_path, caplog):
    tax_dir = _write_taxonomy(tmp_path / "tax")

    # Distinct 600 bp deterministic sequences for each biological test contig
    import random
    rng = random.Random(20261210)
    s_plant_cp = "".join(rng.choices("ACGT", k=600))
    s_fungal_mt = "".join(rng.choices("ACGT", k=600))
    s_fungal_its = "".join(rng.choices("ACGT", k=600))
    s_proto_busco = "".join(rng.choices("ACGT", k=600))
    s_host = "".join(rng.choices("ACGT", k=600))
    s_tied_flank = "".join(rng.choices("ACGT", k=260))
    s_tied_euk = s_tied_flank + "".join(rng.choices("ACGT", k=340))

    host_fa = tmp_path / "host.fa"
    host_fa.write_text(f">host_chr1\n{s_host}\n")
    org_fa = tmp_path / "plant_org.fa"
    org_fa.write_text(f">NC_007942.1 Helianthus chloroplast\n{s_plant_cp}\n")
    mic_org_fa = tmp_path / "mic_org.fa"
    mic_org_fa.write_text(f">NW_009276968.1 Verticillium dahliae mitochondrion OX=27337\n{s_fungal_mt}\n")
    its_fa = tmp_path / "unite_its.fa"
    its_fa.write_text(
        f">SH1_FUNG Cladosporium ITS OX=5498\n{s_fungal_its}\n"
        f">SH2_PLANT Helianthus ITS OX=4232\n{s_host}\n"
        f">SH3_TIED_FUNG Cladosporium 5.8S OX=5498\n{s_tied_flank}\n"
        f">SH4_TIED_PLANT Helianthus 5.8S OX=4232\n{s_tied_flank}\n"
    )
    euk_fa = tmp_path / "eukdetect2.fa"
    euk_fa.write_text(
        f">Proto-Plasmodium-88at2759 Plasmodium BUSCO OX=5820\n{s_proto_busco}\n"
        f">Fungi-Clado-99at2759 Cladosporium BUSCO OX=5498\n{s_fungal_its}\n"
        f">Fungi-Tied-77at2759 Cladosporium BUSCO OX=5498\n{s_tied_euk}\n"
    )
    rrna_fa = tmp_path / "rrna.fa"
    rrna_fa.write_text(">r1\n" + "A" * 200 + "\n")
    vir_fa = tmp_path / "vir.fa"
    vir_fa.write_text(">v1\n" + "C" * 200 + "\n")
    vprot_fa = tmp_path / "vprot.faa"
    vprot_fa.write_text(">vp1\n" + "M" * 80 + "\n")
    prot_fa = tmp_path / "prot.faa"
    prot_fa.write_text(">sp1 Cladosporium protein OX=5498\n" + "M" * 80 + "\n")

    contigs_fa = tmp_path / "contigs.fa"
    contigs_fa.write_text(
        f">c_plant_cp\n{s_plant_cp}\n"
        f">c_fungal_mt\n{s_fungal_mt}\n"
        f">c_fungal_its\n{s_fungal_its}\n"
        f">c_proto_busco\n{s_proto_busco}\n"
        f">c_host_with_its\n{s_host}\n"
        f">c_its_tied_euk\n{s_tied_euk}\n"
    )

    cfg = config.load_config(None, {
        "domain": "plant",
        "references": {
            "host": [{"name": "plant_host", "fasta": str(host_fa)}],
            "rrna": str(rrna_fa),
            "virus": str(vir_fa),
            "virus_protein": str(vprot_fa),
            "protein": str(prot_fa),
            "protein_taxonomy": str(tax_dir),
            "organelle": str(org_fa),
            "microbial_organelle": str(mic_org_fa),
            "its_fasta": str(its_fa),
            "euk_markers": str(euk_fa),
        },
        "thresholds": {"protein": {"assign_ox_category": True, "min_cover": 0.25}},
    })
    config.check_references(cfg)

    # Verify default nucleotide-first priority ordering
    prio = cfg["priority"]
    assert prio.index("centrifuger") < prio.index("microbial_organelle") < prio.index("its") < prio.index("euk_markers") < prio.index("protein")

    clf = classify.Classifier(cfg, tmp_path / "work", threads=2)
    res = clf.run(contigs_fa)

    assert res["c_plant_cp"]["category"] == "organelle"
    assert res["c_fungal_mt"]["category"] == "fungi"
    assert res["c_fungal_mt"]["layer"] == "microbial_organelle"
    assert res["c_fungal_its"]["category"] == "fungi"
    assert res["c_fungal_its"]["layer"] == "its"
    assert "its_confirmed" in res["c_fungal_its"]["reliability_note"]
    assert "euk_marker_confirmed" in res["c_fungal_its"]["reliability_note"]
    assert res["c_proto_busco"]["category"] == "protozoa"
    assert res["c_proto_busco"]["layer"] == "euk_markers"
    assert res["c_host_with_its"]["category"] == "host:plant_host"
    assert "its_confirmed" in res["c_host_with_its"]["reliability_note"]
    assert res["c_its_tied_euk"]["category"] == "fungi"
    assert res["c_its_tied_euk"]["layer"] == "euk_markers"

    mcheck_tsv = tmp_path / "marker_cross_check.tsv"
    classify.write_marker_cross_check(clf.marker_cross_check_rows, mcheck_tsv)
    mdf = pd.read_csv(mcheck_tsv, sep="\t").set_index("contig")
    assert set(mdf.index) == {"c_fungal_its", "c_proto_busco", "c_host_with_its", "c_its_tied_euk"}
    assert mdf.loc["c_fungal_its", "concordance"] == "concordant"
    assert mdf.loc["c_fungal_its", "its_category"] == "fungi"
    assert mdf.loc["c_fungal_its", "euk_marker_category"] == "fungi"
    assert mdf.loc["c_host_with_its", "concordance"] == "concordant"

    # Verify panel-build define_features includes microbial_organelle/its/euk_markers (fungi + protozoa) and excludes plant organelle + host!
    ctab = tmp_path / "contig_category.tsv"
    classify.write_contig_table(res, ctab)
    cdf = pd.read_csv(ctab, sep="\t")
    feats, c2f = panel.define_features(cdf, None, set(config.MICROBIAL_CATEGORIES), {})
    assert set(c2f) == {"c_fungal_mt", "c_fungal_its", "c_proto_busco", "c_its_tied_euk"}

    # Verify manifest.remove_stale cleans up tables/marker_cross_check.tsv when dropped in a later generation
    fake_run = tmp_path / "sealed_run"
    (fake_run / "tables").mkdir(parents=True)
    shutil.copyfile(ctab, fake_run / "tables" / "contig_category.tsv")
    shutil.copyfile(mcheck_tsv, fake_run / "tables" / "marker_cross_check.tsv")
    manifest.begin(fake_run, "run")
    manifest.seal(fake_run, ["tables/contig_category.tsv", "tables/marker_cross_check.tsv"], {"step": "run"})
    prev = manifest.previous_artifacts(fake_run)
    manifest.begin(fake_run, "run")
    manifest.remove_stale(fake_run, prev, ["tables/contig_category.tsv"])
    assert not (fake_run / "tables" / "marker_cross_check.tsv").exists()


def test_kraken2_query_sdust_hard_masking_and_min_hit_groups(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    k2_log = tmp_path / "k2_cmd.log"
    seen_q = tmp_path / "seen_query.fa"

    _make_exe(bin_dir / "kraken2", f"""#!/usr/bin/env python3
import shutil, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(k2_log)!r}).write_text(" ".join(args))
qpath = Path(args[-1])
shutil.copyfile(qpath, {str(seen_q)!r})
out_p = Path(args[args.index("--output") + 1])
rep_p = Path(args[args.index("--report") + 1])
out_p.write_text("C\\tc_lcr\\t562\\t300\\t562:5\\n")
rep_p.write_text("")
""")
    monkeypatch.setenv("PATH", f"{bin_dir}:{shutil.os.environ.get('PATH', '')}")

    k2_db = tmp_path / "k2db"
    k2_db.mkdir()
    (k2_db / "ktaxonomy.tsv").write_text("1\t|\t1\t|\tno rank\t|\t0\t|\troot\n2\t|\t1\t|\tsuperkingdom\t|\t1\t|\tBacteria\n562\t|\t2\t|\tspecies\t|\t2\t|\tEscherichia coli\n")

    contigs = tmp_path / "contigs.fa"
    flank_l = "ACGTACGTAGCTAGCTAGCTGATCGATCGATC"
    repeat_mid = "ATAT" * 25
    flank_r = "TGCATGCATCGATCGATCGTAGCTAGCTAGCT"
    contigs.write_text(f">c_lcr\n{flank_l}{repeat_mid}{flank_r}\n")

    cfg = config.load_config(None, {
        "domain": "environment",
        "references": {"kraken2_db": str(k2_db)},
        "priority": ["kraken2"],
        "thresholds": {"kraken2": {"dust_mask": True, "min_hit_groups": 3, "confidence": 0.1}},
    })
    clf = classify.Classifier(cfg, tmp_path / "work", threads=2)
    res = clf.run(contigs)
    assert res["c_lcr"]["category"] == "bacteria"
    cmd_txt = k2_log.read_text()
    assert "--minimum-hit-groups 3" in cmd_txt
    assert "--confidence 0.1" in cmd_txt
    if shutil.which("sdust") or shutil.which("dustmasker"):
        masked_txt = seen_q.read_text()
        assert "NNNNNNNNNN" in masked_txt
        assert flank_l[:12] in masked_txt


def test_large_pool_assembler_autoswitch_and_adaptive_blast_task(tmp_path, monkeypatch):
    from unclassified_meta import assemble as asm

    cfg_dna = config.load_config(None, {"mode": "dna", "assembler": "auto"})
    assert asm.choose_assembler(cfg_dna) == "penguin"
    assert asm.choose_assembler(cfg_dna, n_reads=10_000_000) == "penguin"
    assert asm.choose_assembler(cfg_dna, n_reads=131_080_084) == "megahit"

    cfg_no_switch = config.load_config(None, {"mode": "dna", "assembler": "auto", "large_pool_reads": 0})
    assert asm.choose_assembler(cfg_no_switch, n_reads=131_080_084) == "penguin"

    cfg_rna = config.load_config(None, {"mode": "rna", "assembler": "auto"})
    assert asm.choose_assembler(cfg_rna, n_reads=200_000_000) == "rnaspades"

    small_q = tmp_path / "q.fa"
    small_q.write_text(">c1\n" + "ACGT" * 100 + "\n")
    small_ref = tmp_path / "ref.fa"
    small_ref.write_text(">r1\n" + "ACGT" * 100 + "\n")

    assert classify.resolve_blast_task("auto", small_q, small_ref) == "dc-megablast"
    assert classify.resolve_blast_task("auto", small_q, small_ref, default_task="blastn") == "blastn"
    assert classify.resolve_blast_task("megablast", small_q, small_ref) == "megablast"

    monkeypatch.setattr(classify, "_blast_ref_bytes", lambda _r: 20_000_000_000)
    assert classify.resolve_blast_task("auto", small_q, small_ref) == "megablast"
    assert classify.resolve_blast_task("auto", small_q, small_ref, default_task="blastn") == "blastn"


def test_organelle_species_output_dir_name_and_multi_organelle_forwarding(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "human").mkdir()
    rrna_fa = tmp_path / "rrna.fa"
    rrna_fa.write_text(">r\nACGT\n")

    # _paths_in must never treat organelle_species preset names (e.g. 'human') as filesystem paths
    ins = cli._paths_in({"organelle_species": ["human"], "rrna": str(rrna_fa)})
    assert ins == [str(rrna_fa)]

    # full_pipeline Stage 3 must forward list-valued assemble.references.organelle cleanly via repeated --organelle
    forwarded: list[list[str]] = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: forwarded.append(argv))
    oa = tmp_path / "a.fna"
    ob = tmp_path / "b.fna"
    oa.write_text(">a\nACGT\n")
    ob.write_text(">b\nACGT\n")
    fp_cfg = full_pipeline.load_full_config(None, {
        "domain": "environment",
        "mode": "dna",
        "from_stage": "assemble",
        "to_stage": "assemble",
        "outdir": str(tmp_path / "fp_out"),
        "assemble": {"references": {"organelle": [str(oa), str(ob)]}},
    })
    sheet = tmp_path / "sheet.tsv"
    r1 = tmp_path / "s_1.fq.gz"
    r1.write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n"))
    sheet.write_text(f"sample\tr1\nS1\t{r1}\n")
    full_pipeline._run_stage3_assemble(
        fp_cfg, tmp_path / "fp_out" / "03_run", sheet, None, tmp_path / "fp.log", lambda *a: None
    )
    assert len(forwarded) == 1
    argv = forwarded[0]
    org_flags = [argv[i + 1] for i, tok in enumerate(argv) if tok == "--organelle"]
    assert org_flags == [str(oa), str(ob)]

    parsed = cli.build_parser().parse_args([
        "run", "--input-dir", "in", "--host", "h=h.fa", "--organelle", str(oa), "--organelle", str(ob),
    ])
    parsed_cfg = cli._cfg(parsed)
    assert parsed_cfg["references"]["organelle"] == [str(oa), str(ob)]



