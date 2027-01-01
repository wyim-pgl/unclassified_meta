"""Microbial contig evidence must survive classification, display, and quantification."""
import random
import shutil
import subprocess

import pandas as pd
import pytest
import yaml

from unclassified_meta import cli, config, plots, summarize


def test_panel_defaults_keep_microbial_taxids_and_exclude_host():
    from unclassified_meta.panel import define_features

    table = pd.DataFrame([
        (category, 1000, category, "centrifuger", "centrifuger", taxid, category, None)
        for category, taxid in (("virus", "10239"), ("bacteria", "2"), ("archaea", "2157"),
                                ("fungi", "4751"), ("protozoa", "5888"), ("human", "9606"),
                                ("other_eukaryote", "2759"))
    ], columns=["contig", "length", "category", "layer", "method", "best_hit", "best_hit_title", "identity"])
    parser = cli.build_parser()
    for opts, want in (([], {"virus", "bacteria", "archaea", "fungi", "protozoa"}),
                       (["--categories", "bacteria"], {"bacteria"})):
        args = parser.parse_args(["panel-build", "--run", "run", *opts])
        _, mapping = define_features(table, None, set(args.categories.split(",")), {})
        assert set(mapping) == want


def test_reference_hits_visible_in_bacterial_sankey(tmp_path):
    inputs = pd.DataFrame([dict(sample="S", total_reads=4, classified_reads=0, unclassified_reads=4, reads_used=4)])
    table = summarize.read_category_table(inputs, {"S": {"bacteria": 3, "fungi": 1}})
    refs = pd.DataFrame([("bacteria", "2", "Mock bacterium", 75.), ("fungi", "4751", "Mock fungus", 25.)],
                        columns=["category", "best_hit", "best_hit_title", "pct_S"])
    html = plots.sankey(inputs, table, refs, tmp_path / "s.html", sample="S").read_text()
    assert "Mock bacterium" in html and "Mock fungus" in html


def test_centrifuger_index_suffices_for_host_free_mock(tmp_path):
    prefix = tmp_path / "mock"
    (tmp_path / "mock.1.cfr").touch()
    for name in ("nodes.dmp", "names.dmp"):
        (tmp_path / name).touch()
    cfg = config.load_config(None, {"domain": "environment", "references": {
        "centrifuger_db": str(prefix), "centrifuger_taxonomy": str(tmp_path)}})
    config.check_references(cfg)
    cfg["references"]["virus"] = str(tmp_path / "missing.fa")
    with pytest.raises(ValueError, match="references.virus: file not found"):
        config.check_references(cfg)


def test_no_hit_read_produces_empty_rank_table_and_complete_ledger(tmp_path):
    from unclassified_meta import manifest, taxa

    nodes, names = tmp_path / "nodes.dmp", tmp_path / "names.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
    names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    report = tmp_path / "mix.cfr.tsv"
    report.write_text("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
                      "q\tunclassified\t0\t0\t0\t0\t100\t0\n")
    output = tmp_path / "taxa"
    taxa.build_table_from_per_read({"mix": report}, output, nodes, names, rank="S")
    manifest.verify(output, required=("counts.tsv", "ledger.tsv", "features.tsv"))
    counts = pd.read_csv(output / "counts.tsv", sep="\t")
    assert counts.empty and counts.columns.tolist() == ["feature_id", "mix"]
    ledger = pd.read_csv(output / "ledger.tsv", sep="\t").iloc[0]
    assert ledger.input_fragments == ledger.unclassified == 1 and ledger.kept_at_rank == 0


@pytest.mark.skipif(any(not shutil.which(t) for t in ("centrifuger", "centrifuger-build", "megahit", "seqkit",
                                                      "bowtie2", "bowtie2-build", "samtools", "seqtk",
                                                      "minimap2", "blastn", "makeblastdb", "diamond")),
                    reason="native Centrifuger and the assembly/panel tools are needed")
@pytest.mark.parametrize("initial_no_hits", [False, True], ids=["short-read-threshold", "missing-in-core"])
def test_unclassified_fragments_reach_microbial_counts(tmp_path, initial_no_hits):
    # Artificial strings and taxonomy. The fourth sample member is absent from both indexes.
    rng = random.Random(42)
    seqs = ["".join(rng.choices("ACGT", k=2400)) for _ in range(5)]
    genome = tmp_path / "ref.fa"
    genome.write_text(f">b\n{seqs[0]}\n>a\n{seqs[1]}\n>p\n{seqs[2]}\n")
    nodes, names = tmp_path / "snapshot.nodes.dmp", tmp_path / "snapshot.names.dmp"
    taxa = [(1, 1, "no rank", "root"), (2, 1, "superkingdom", "Bacteria"),
            (2157, 1, "superkingdom", "Archaea"), (90001, 2, "species", "Mock bacterium"),
            (90002, 2157, "species", "Mock archaeon"), (2759, 1, "superkingdom", "Eukaryota"),
            (2698737, 2759, "clade", "Sar"), (90003, 2698737, "species", "Mock ciliate")]
    nodes.write_text("".join(f"{i}\t|\t{p}\t|\t{r}\t|\n" for i, p, r, _ in taxa))
    names.write_text("".join(f"{i}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for i, _, _, n in taxa))
    mapping = tmp_path / "map"
    mapping.write_text("b\t90001\na\t90002\np\t90003\nd\t2\n")
    db = tmp_path / "mock"
    build = ["centrifuger-build", "--conversion-table", mapping, "--taxonomy-tree", nodes,
             "--name-table", names, "--ftabchars", "5"]
    subprocess.run([*build, "-r", genome, "-o", db], check=True)
    core = db
    options = []
    if initial_no_hits:
        core = tmp_path / "core"
        unrelated = tmp_path / "unrelated.fa"
        unrelated.write_text(f">d\n{seqs[4]}\n")
        subprocess.run([*build, "-r", unrelated, "-o", core], check=True)
        options = ["--contig-centrifuger-db", str(db)]
    reads = tmp_path / "reads"
    reads.mkdir()
    with (reads / "mix.fastq").open("w") as fh:
        for i, seq in enumerate(seqs[:4]):
            spacing = (4, 5, 6, 4)[i]
            for start in range(0, len(seq) - 99, spacing):
                fh.write(f"@r{i}_{start}\n{seq[start:start+100]}\n+\n{'I'*100}\n")
    out = tmp_path / "full"
    yml = tmp_path / "cfg.yaml"
    # One arm uses a disjoint core, the other keeps short reads below the read threshold.
    yml.write_text(yaml.safe_dump({"domain": "environment", "mode": "dna", "assemble": {"assembler": "megahit"},
                                   "classify": {"centrifuger_db": str(core), "nodes": str(nodes),
                                                "names": str(names), "min_hitlen": 25 if initial_no_hits else 125}}))
    assert cli.main(["full-pipeline", "--config", str(yml), "--input-dir", str(reads), "--from-stage", "classify",
                     "--to-stage", "panel", "--ranks", "S", "-t", "2", "-o", str(out), *options]) == 0
    if initial_no_hits:
        baseline = pd.read_csv(out / "02_classify/classify_summary.tsv", sep="\t").iloc[0]
        assert baseline.no_hit_reads == baseline.total_reads == 1997
        assert baseline.low_score_reads == 0
    run = out / "03_run"
    contigs = pd.read_csv(run / "tables/contig_category.tsv", sep="\t")
    assert set(contigs.category) == {"bacteria", "archaea", "protozoa", "unclassified"}
    panel, quant = tmp_path / "panel", tmp_path / "quant"
    assert cli.main(["panel-build", "--run", str(run), "-o", str(panel), "-t", "2"]) == 0
    assert cli.main(["panel-quant", "--panel", str(panel), "--input-dir", str(reads), "-o", str(quant), "-t", "2"]) == 0
    counts = pd.read_csv(quant / "counts.tsv", sep="\t").set_index("feature_id")["mix"]
    assert counts.to_dict() == {"centrifuger_taxid|taxid:90001|centrifuger": 576,
                                "centrifuger_taxid|taxid:90002|centrifuger": 461,
                                "centrifuger_taxid|taxid:90003|centrifuger": 384}
    merged = pd.read_csv(out / "04_taxa_S_em/merged/counts.tsv", sep="\t")
    if initial_no_hits:
        assert merged.set_index("feature_id")["mix"].to_dict() == counts.to_dict()
    assert sorted(merged.loc[merged["mix"] > 0, "mix"]) == [384, 461, 576]
    ledger = pd.read_csv(quant / "ledger.tsv", sep="\t").iloc[0]
    assert ledger["decoy_other_contigs"] == 576
