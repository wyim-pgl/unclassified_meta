"""Unit and mocked end-to-end tests for Stage 1 (preprocess), Stage 2 (classify-reads),
one-shot panel-taxonomy (--centrifuger-db), and the 5-stage full-pipeline orchestrator."""
from __future__ import annotations

import gzip
import os
import runpy
import stat
from pathlib import Path

import pandas as pd
import pytest
import yaml

from unclassified_meta import cli, full_pipeline, manifest, taxa


def _write_fq_gz(path: Path, reads: list[tuple[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for rid, seq in reads:
            fh.write(f"@{rid}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def _make_exe(path: Path, body: str) -> Path:
    path.write_text(body)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _write_mini_taxonomy(d: Path) -> tuple[Path, Path]:
    d.mkdir(parents=True, exist_ok=True)
    nodes = [
        ("1", "1", "no rank"),
        ("10239", "1", "superkingdom"),
        ("12345", "10239", "genus"),
        ("12346", "12345", "species"),
    ]
    names = [
        ("1", "root"),
        ("10239", "Viruses"),
        ("12345", "Testvirus"),
        ("12346", "Testvirus alpha"),
    ]
    nodes_p = d / "nodes.dmp"
    names_p = d / "names.dmp"
    nodes_p.write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, p, r in nodes))
    names_p.write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names))
    return nodes_p, names_p


def _install_mock_stage1_tools(bin_dir: Path, log_file: Path) -> None:
    bin_dir.mkdir(parents=True, exist_ok=True)

    # fastp: copies -i -> -o and -I -> -O, writes empty json/html
    _make_exe(bin_dir / "fastp", f"""#!/usr/bin/env python3
import shutil, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("fastp " + " ".join(args) + "\\n")
shutil.copyfile(args[args.index("-i") + 1], args[args.index("-o") + 1])
if "-I" in args:
    shutil.copyfile(args[args.index("-I") + 1], args[args.index("-O") + 1])
if "-j" in args:
    Path(args[args.index("-j") + 1]).write_text("{{}}")
if "-h" in args:
    Path(args[args.index("-h") + 1]).write_text("<html/>")
""")

    # bowtie2-build: creates <prefix>.1.bt2
    _make_exe(bin_dir / "bowtie2-build", f"""#!/usr/bin/env python3
import sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("bowtie2-build " + " ".join(args) + "\\n")
prefix = args[-1]
Path(prefix + ".1.bt2").write_bytes(b"bt2")
""")

    # bowtie2: emits a fake SAM stream containing the input paths so mock samtools can copy reads
    _make_exe(bin_dir / "bowtie2", f"""#!/usr/bin/env python3
import sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("bowtie2 " + " ".join(args) + "\\n")
if "-1" in args:
    print("MOCK_PAIRED\\t" + args[args.index("-1") + 1] + "\\t" + args[args.index("-2") + 1])
else:
    print("MOCK_SINGLE\\t" + args[args.index("-U") + 1])
""")

    # samtools: view/sort pass stdin through; fastq copies the input fastq to -1/-2 or -0
    _make_exe(bin_dir / "samtools", f"""#!/usr/bin/env python3
import gzip, shutil, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("samtools " + " ".join(args) + "\\n")
sub = args[0]
data = sys.stdin.read()
def _emit_fastq(src: str, dst: str) -> None:
    raw = gzip.decompress(Path(src).read_bytes()) if src.endswith(".gz") else Path(src).read_bytes()
    Path(dst).write_bytes(gzip.compress(raw) if dst.endswith(".gz") else raw)
if sub in ("view", "sort"):
    sys.stdout.write(data)
elif sub == "fastq":
    line = data.strip().splitlines()[0].split("\\t")
    if line[0] == "MOCK_PAIRED":
        _emit_fastq(line[1], args[args.index("-1") + 1])
        _emit_fastq(line[2], args[args.index("-2") + 1])
    else:
        _emit_fastq(line[1], args[args.index("-0") + 1])
""")

    # bbduk.sh: copies in1/in2 or in -> out1/out2 or out
    _make_exe(bin_dir / "bbduk.sh", f"""#!/usr/bin/env python3
import shutil, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("bbduk.sh " + " ".join(args) + "\\n")
kv = dict(a.split("=", 1) for a in args if "=" in a)
if "in1" in kv:
    shutil.copyfile(kv["in1"], kv["out1"])
    shutil.copyfile(kv["in2"], kv["out2"])
else:
    shutil.copyfile(kv["in"], kv["out"])
""")

    # sortmerna: writes --other_fwd.fq.gz / _rev.fq.gz (paired) or --other.fq.gz (single)
    _make_exe(bin_dir / "sortmerna", f"""#!/usr/bin/env python3
import shutil, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("sortmerna " + " ".join(args) + "\\n")
reads = [args[i + 1] for i, a in enumerate(args) if a == "--reads"]
other = args[args.index("--other") + 1]
if len(reads) == 2:
    shutil.copyfile(reads[0], other + "_fwd.fq.gz")
    shutil.copyfile(reads[1], other + "_rev.fq.gz")
else:
    shutil.copyfile(reads[0], other + ".fq.gz")
""")

    # STAR: genomeGenerate creates Genome & SA; mapping creates Unmapped.out.mate1[/mate2]
    _make_exe(bin_dir / "STAR", f"""#!/usr/bin/env python3
import gzip, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("STAR " + " ".join(args) + "\\n")
if "--runMode" in args and args[args.index("--runMode") + 1] == "genomeGenerate":
    gd = Path(args[args.index("--genomeDir") + 1])
    gd.mkdir(parents=True, exist_ok=True)
    (gd / "Genome").write_bytes(b"G")
    (gd / "SA").write_bytes(b"S")
    sys.exit(0)
prefix = args[args.index("--outFileNamePrefix") + 1]
i = args.index("--readFilesIn") + 1
rfiles = []
while i < len(args) and not args[i].startswith("--"):
    rfiles.append(Path(args[i]))
    i += 1
for idx, rf in enumerate(rfiles, 1):
    out = Path(f"{{prefix}}Unmapped.out.mate{{idx}}")
    raw = gzip.open(rf, "rb").read() if rf.read_bytes()[:2] == b"\\x1f\\x8b" else rf.read_bytes()
    out.write_bytes(raw)
""")


def _install_mock_centrifuger(bin_dir: Path, log_file: Path) -> None:
    bin_dir.mkdir(parents=True, exist_ok=True)
    _make_exe(bin_dir / "centrifuger", f"""#!/usr/bin/env python3
import gzip, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(log_file)!r}).open("a").write("centrifuger " + " ".join(args) + "\\n")
inp = args[args.index("-1") + 1] if "-1" in args else args[args.index("-u") + 1]
p = Path(inp)
opener = gzip.open if p.read_bytes()[:2] == b"\\x1f\\x8b" else open
print("readID\\tseqID\\ttaxID\\tscore\\t2ndBestScore\\thitLength\\tqueryLength\\tnumMatches")
with opener(p, "rt") as fh:
    first = fh.readline()
    if first.startswith("@"):
        # FASTQ
        idx = 0
        line = first
        while line:
            rid = line[1:].strip().split()[0]
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            if idx % 2 == 0:
                print(f"{{rid}}\\tseq1\\t12346\\t100\\t0\\t45\\t{{len(seq)}}\\t1")
            else:
                print(f"{{rid}}\\tunclassified\\t0\\t0\\t0\\t0\\t{{len(seq)}}\\t0")
            idx += 1
            line = fh.readline()
    else:
        # FASTA (panel-taxonomy)
        rid = None
        seqlen = 0
        for ln in [first, *fh]:
            ln = ln.strip()
            if ln.startswith(">"):
                if rid is not None:
                    print(f"{{rid}}\\tseq1\\t12346\\t120\\t0\\t60\\t{{seqlen}}\\t1")
                rid = ln[1:].split()[0]
                seqlen = 0
            else:
                seqlen += len(ln)
        if rid is not None:
            print(f"{{rid}}\\tseq1\\t12346\\t120\\t0\\t60\\t{{seqlen}}\\t1")
""")


def test_preprocess_dna_and_rna_mocked(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    log_file = tmp_path / "cmds.log"
    _install_mock_stage1_tools(bin_dir, log_file)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    r1 = _write_fq_gz(tmp_path / "raw" / "S1_R1.fastq.gz", [("r1", "ACGT" * 20), ("r2", "TGCA" * 20)])
    r2 = _write_fq_gz(tmp_path / "raw" / "S1_R2.fastq.gz", [("r1", "TGCA" * 20), ("r2", "ACGT" * 20)])
    sheet = tmp_path / "raw_samples.tsv"
    sheet.write_text(f"sample\tr1\tr2\nS1\t{r1}\t{r2}\n")
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">chr1\n" + "ACGT" * 50 + "\n")
    rrna_fa = tmp_path / "rrna.fa"
    rrna_fa.write_text(">rrna1\n" + "GGGG" * 30 + "\n")

    # DNA paired
    dna_out = tmp_path / "pre_dna"
    rc = cli.main(["preprocess", "--samples", str(sheet), "--mode", "dna",
                   "--host-index", str(host_fa), "-t", "2", "-o", str(dna_out)])
    assert rc == 0
    manifest.verify(dna_out, required=("samplesheet.clean.tsv", "preprocess_summary.tsv",
                                       "clean_reads/S1_clean_R1.fastq.gz", "clean_reads/S1_clean_R2.fastq.gz"))
    df_dna = pd.read_csv(dna_out / "preprocess_summary.tsv", sep="\t")
    assert list(df_dna["clean_reads"]) == [2]
    cmds = log_file.read_text()
    assert "bowtie2-build" in cmds
    assert "bowtie2 --local" in cmds
    assert "samtools view -b -f 12 -F 256" in cmds

    # RNA paired (fastp -> bbduk -> sortmerna -> STAR)
    rna_out = tmp_path / "pre_rna"
    rc = cli.main(["preprocess", "--samples", str(sheet), "--mode", "rna",
                   "--host-index", str(host_fa), "--rrna", str(rrna_fa), "-t", "2", "-o", str(rna_out)])
    assert rc == 0
    manifest.verify(rna_out, required=("samplesheet.clean.tsv", "preprocess_summary.tsv",
                                       "clean_reads/S1_clean_R1.fastq.gz", "clean_reads/S1_clean_R2.fastq.gz"))
    cmds = log_file.read_text()
    assert "bbduk.sh" in cmds
    assert "sortmerna" in cmds
    assert "STAR --runThreadN 2 --runMode genomeGenerate" in cmds
    assert "--outReadsUnmapped Fastx" in cmds


def test_classify_reads_paired_and_single(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    log_file = tmp_path / "cmds.log"
    _install_mock_centrifuger(bin_dir, log_file)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    db_prefix = tmp_path / "cfr_db"
    (tmp_path / "cfr_db.1.cfr").write_bytes(b"cfr")

    # Paired
    r1 = _write_fq_gz(tmp_path / "in" / "S1_R1.fastq.gz", [("r1", "ACGT" * 20), ("r2", "TGCA" * 20)])
    r2 = _write_fq_gz(tmp_path / "in" / "S1_R2.fastq.gz", [("r1", "TGCA" * 20), ("r2", "ACGT" * 20)])
    sh_p = tmp_path / "paired.tsv"
    sh_p.write_text(f"sample\tr1\tr2\nS1\t{r1}\t{r2}\n")
    out_p = tmp_path / "cls_paired"
    assert cli.main(["classify-reads", "--samples", str(sh_p), "--centrifuger-db", str(db_prefix),
                     "-k", "5", "--hitk-factor", "40", "--min-hitlen", "25", "-t", "2", "-o", str(out_p)]) == 0
    manifest.verify(out_p, required=("samplesheet.classified.tsv", "reports.tsv",
                                     "classify_summary.tsv", "reports/S1.cfr.tsv"))
    df_p = pd.read_csv(out_p / "classify_summary.tsv", sep="\t")
    assert int(df_p.loc[0, "classified_reads"]) == 1
    assert int(df_p.loc[0, "unclassified_reads"]) == 1

    # Single-end must pass lowercase -u to centrifuger
    se = _write_fq_gz(tmp_path / "in" / "S2.fastq.gz", [("s1", "ACGT" * 20), ("s2", "TGCA" * 20)])
    sh_s = tmp_path / "single.tsv"
    sh_s.write_text(f"sample\tr1\nS2\t{se}\n")
    out_s = tmp_path / "cls_single"
    assert cli.main(["classify-reads", "--samples", str(sh_s), "--centrifuger-db", str(db_prefix),
                     "-t", "2", "-o", str(out_s)]) == 0
    cmds = log_file.read_text()
    assert f" -u {se}" in cmds


def test_panel_taxonomy_oneshot_centrifuger_db(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    log_file = tmp_path / "cmds.log"
    _install_mock_centrifuger(bin_dir, log_file)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    db_prefix = tmp_path / "cfr_db"
    (tmp_path / "cfr_db.1.cfr").write_bytes(b"cfr")

    # Minimal sealed panel
    panel_dir = tmp_path / "panel"
    panel_dir.mkdir()
    (panel_dir / "panel.fa").write_text(">seqA\n" + "ACGT" * 30 + "\n>decoy1\n" + "TTTT" * 30 + "\n")
    from unclassified_meta.fragments import DECOY_PREFIX
    (panel_dir / "seq2feature.tsv").write_text(f"sequence\tfeature_id\nseqA\tvirus_feat1\ndecoy1\t{DECOY_PREFIX}host\n")
    (panel_dir / "features.tsv").write_text("feature_id\tlabel\tparent_feature\nvirus_feat1\tTestvirus\tvirus\n")
    (panel_dir / "decoys.tsv").write_text("decoy_id\trole\n")
    manifest.seal(panel_dir, ["panel.fa", "seq2feature.tsv", "features.tsv", "decoys.tsv"],
                  {"step": "panel-build", "panel_id": "testpanel123"}, name="provenance.json")

    ptx_out = tmp_path / "ptx"
    rc = cli.main(["panel-taxonomy", "--panel", str(panel_dir),
                   "--centrifuger-db", str(db_prefix),
                   "--nodes", str(nodes), "--names", str(names),
                   "--min-hitlen", "25", "-t", "2", "-o", str(ptx_out)])
    assert rc == 0
    manifest.verify(ptx_out, required=("panel_taxonomy.tsv",))
    df = pd.read_csv(ptx_out / "panel_taxonomy.tsv", sep="\t", dtype=str)
    assert df.loc[0, "feature_id"] == "virus_feat1"
    assert df.loc[0, "taxid"] == "12346"
    assert df.loc[0, "status"] == "assigned"


def test_full_pipeline_config_and_validation(capsys, tmp_path):
    assert cli.main(["config", "--full"]) == 0
    out = capsys.readouterr().out
    parsed = yaml.safe_load(out)
    assert set(parsed.keys()) >= {"mode", "from_stage", "to_stage", "preprocess", "classify", "assemble", "panel", "stats"}
    assert parsed["stats"]["p_adjust"] == "BH"

    with pytest.raises(ValueError, match="comes after"):
        full_pipeline.load_full_config(None, {"from_stage": "stats", "to_stage": "preprocess"})

    # Missing metadata when to_stage == stats
    cfg = full_pipeline.load_full_config(None, {"outdir": str(tmp_path / "fp"), "from_stage": "stats", "to_stage": "stats"})
    with pytest.raises(ValueError, match="stats.metadata"):
        full_pipeline.run_full_pipeline(cfg)


def test_full_pipeline_stage1_to_stage2_e2e_mocked(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    log_file = tmp_path / "cmds.log"
    _install_mock_stage1_tools(bin_dir, log_file)
    _install_mock_centrifuger(bin_dir, log_file)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    r1 = _write_fq_gz(tmp_path / "raw" / "S1_R1.fastq.gz", [("r1", "ACGT" * 20), ("r2", "TGCA" * 20)])
    r2 = _write_fq_gz(tmp_path / "raw" / "S1_R2.fastq.gz", [("r1", "TGCA" * 20), ("r2", "ACGT" * 20)])
    sheet = tmp_path / "raw.tsv"
    sheet.write_text(f"sample\tr1\tr2\nS1\t{r1}\t{r2}\n")
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">chr1\n" + "ACGT" * 40 + "\n")
    db_prefix = tmp_path / "cfr_db"
    (tmp_path / "cfr_db.1.cfr").write_bytes(b"cfr")

    out = tmp_path / "full_s1_s2"
    rc = cli.main([
        "full-pipeline", "--mode", "dna",
        "--samples", str(sheet),
        "--host-index", str(host_fa),
        "--core-centrifuger-db", str(db_prefix),
        "--from-stage", "preprocess", "--to-stage", "classify",
        "-t", "2", "-o", str(out),
    ])
    assert rc == 0
    manifest.verify(out, required=("config.full.used.yaml", "full_pipeline_summary.tsv"))
    manifest.verify(out / "01_preprocess", required=("samplesheet.clean.tsv",))
    manifest.verify(out / "02_classify", required=("samplesheet.classified.tsv", "reports.tsv"))
    summary = pd.read_csv(out / "full_pipeline_summary.tsv", sep="\t")
    statuses = dict(zip(summary["step"], summary["status"]))
    assert statuses["preprocess"] == "completed"
    assert statuses["classify-reads"] == "completed"
    assert statuses["run"] == "skipped"
    assert (summary.loc[summary.status == "skipped", "elapsed_seconds"] == 0).all()
    assert (summary.loc[summary.status == "completed", "elapsed_seconds"] >= 0).all()
    figure = out / "figures/pipeline_overview"
    manifest.verify(figure, required=["render.py", "overview.png", "overview.pdf", "overview.svg"])
    inputs = figure / "input"
    manifest.verify(inputs, required=["steps.tsv", "reads.tsv"])
    reads = pd.read_csv(inputs / "reads.tsv", sep="\t")
    assert dict(zip(reads.metric, reads["count"])) == {
        "Raw": 2, "After QC": 2, "Classified": 1, "Unclassified": 1,
    }
    page = (out / "full_pipeline_report.html").read_text()
    assert 'href="01_preprocess/"' in page and 'href="03_run/' not in page
    assert "figures/pipeline_overview/overview.png" in page
    assert 'href="02_classify/classify_summary.tsv"' in page
    assert 'src="figures/workflow_dag/dag.png"' in page
    dag = out / "figures/workflow_dag"
    nodes = pd.read_csv(dag / "input/nodes.tsv", sep="\t", index_col="id")
    assert nodes.loc["run", "detail"] == "Skipped"
    assert nodes.loc["classify", "detail"] == "Per read"
    assert nodes.loc["merge", "parents"] == "calls panel"
    runpy.run_path(str(dag / "render.py"), run_name="__main__")
    manifest.verify(dag / "redrawn", required=["dag.png", "dag.pdf", "dag.svg"])
    manifest.verify(out, required=["figures/workflow_dag/dag.png"])
    assert "classify-reads" not in (out / "01_preprocess/logs/preprocess.log").read_text()
    log_text = (out / "logs/full_pipeline.log").read_text()
    assert "classify-reads completed" in log_text and "run skipped" in log_text
    runpy.run_path(str(figure / "render.py"), run_name="__main__")
    manifest.verify(figure / "redrawn", required=["overview.png", "overview.pdf", "overview.svg"])
    manifest.verify(out, required=["full_pipeline_report.html", "figures/pipeline_overview/overview.svg"])
    (inputs / "reads.tsv").write_text("changed")
    with pytest.raises(manifest.ManifestError, match="reads.tsv"):
        runpy.run_path(str(figure / "render.py"), run_name="__main__")
    with pytest.raises(manifest.ManifestError, match="reads.tsv"):
        manifest.verify(out)


def test_full_pipeline_all_5_stages_orchestration_order(tmp_path, monkeypatch):
    """Verify exact Stage 1->5 subcommand chaining, EM/BH/unit/BLAS rules without running heavy tools."""
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">h\nACGT\n")
    db_prefix = tmp_path / "cfr_db"
    (tmp_path / "cfr_db.1.cfr").write_bytes(b"cfr")
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tcondition\tplant\nS1\thealthy\tP1\n")
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("sample\tr1\nS1\t/tmp/s1.fq.gz\n")

    recorded: list[tuple[list[str], str | None]] = []

    def fake_run_cli(argv: list[str], top_log: Path) -> None:
        recorded.append((list(argv), os.environ.get("OMP_NUM_THREADS")))
        cmd = argv[0]
        if cmd == "preprocess":
            od = Path(argv[argv.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "samplesheet.clean.tsv").write_text("sample\tr1\nS1\t/tmp/s1_clean.fq.gz\n")
        elif cmd == "classify-reads":
            od = Path(argv[argv.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "samplesheet.classified.tsv").write_text("sample\tr1\tclassifier_output\tclassifier\nS1\t/tmp/s1.fq.gz\t/tmp/s1.cfr.tsv\tcentrifuger\n")
            (od / "reports.tsv").write_text("sample\treport\nS1\t/tmp/s1.cfr.tsv\n")
        elif cmd == "panel-taxonomy":
            od = Path(argv[argv.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "panel_taxonomy.tsv").write_text("feature_id\ttaxid\n")
        elif cmd == "taxa-table":
            od = Path(argv[argv.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)

    monkeypatch.setattr(full_pipeline, "_run_cli", fake_run_cli)

    cfg = full_pipeline.load_full_config(None, {
        "mode": "rna",
        "outdir": str(tmp_path / "full5"),
        "threads": 4,
        "preprocess": {"host_index": str(host_fa)},
        "classify": {"centrifuger_db": str(db_prefix), "nodes": str(nodes), "names": str(names)},
        "panel": {"ranks": ["G", "S"], "imputations": 10, "panel_taxonomy_min_cover": 0.75},
        "stats": {"metadata": str(meta), "group": "condition", "formula": "condition + plant",
                  "reference_level": "healthy", "rand_formula": "(1|plant)", "unit": "plant"},
    })
    summary_tsv = full_pipeline.run_full_pipeline(cfg, samples_path=sheet)
    manifest.verify(tmp_path / "full5", required=("config.full.used.yaml", "full_pipeline_summary.tsv"))
    assert summary_tsv.exists()

    cmds = [a[0] for a, _ in recorded]
    assert cmds == [
        "preprocess",
        "classify-reads",
        "run",
        "panel-build",
        "panel-quant",
        "panel-taxonomy",
        "taxa-table", "taxa-table",  # G: lca, em
        "taxa-table", "taxa-table",  # S: lca, em
        # Stage 5 G
        "taxa-uncertainty", "bleed-floor", "bleed-floor", "detection", "da", "da-robustness",
        # Stage 5 S
        "taxa-uncertainty", "bleed-floor", "bleed-floor", "detection", "da", "da-robustness",
    ]
    # Check Stage 5 BLAS pinning and BH / EM / unit / rand_formula / struc_zero flags
    for argv, omp in recorded:
        if argv[0] in ("da", "da-robustness"):
            assert omp == "1"
            assert "--p-adjust" in argv and argv[argv.index("--p-adjust") + 1] == "BH"
            assert "--rand-formula" in argv and argv[argv.index("--rand-formula") + 1] == "(1|plant)"
            assert "--struc-zero" in argv
        if argv[0] == "panel-taxonomy":
            assert argv[argv.index("--min-cover") + 1] == "0.75"
        if argv[0] == "panel-quant":
            assert "--ambiguous" in argv and argv[argv.index("--ambiguous") + 1] == "em"
            assert "--imputations" in argv and argv[argv.index("--imputations") + 1] == "10"
        if argv[0] == "da-robustness":
            assert "--unit" in argv and argv[argv.index("--unit") + 1] == "plant"


@pytest.mark.parametrize("supply_directory", [False, True])
def test_resume_assembles_and_counts_the_explicit_inputs(tmp_path, monkeypatch, supply_directory):
    out = tmp_path / "out"
    previous = out / "02_classify"
    previous.mkdir(parents=True)
    (previous / "samplesheet.classified.tsv").write_text("old sample sheet")
    (previous / "reports.tsv").write_text("old reports")
    old_ptx = out / "04_ptx" / "panel_taxonomy.tsv"
    old_ptx.parent.mkdir()
    old_ptx.write_text("taxonomy from a previous run")
    (out / "03_run").mkdir()
    raw = tmp_path / "current"
    raw.mkdir()
    (raw / "S1_R1.fastq").write_text("@read/1\nACGT\n+\nIIII\n")
    (raw / "S1_R2.fastq").write_text("@read/2\nACGT\n+\nIIII\n")
    report = raw / "S1.cfr.tsv"
    report.write_text("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
                      "read\tunclassified\t0\t0\t0\t0\t4\t0\n")
    sheet = raw / "samples.tsv"
    sheet.write_text("sample\tr1\tclassifier_output\tclassifier\nS1\tS1_R1.fastq\tS1.cfr.tsv\tcentrifuger\n")
    monkeypatch.chdir(tmp_path)
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    cfg = full_pipeline.load_full_config(None, {
        "from_stage": "assemble", "to_stage": "panel", "outdir": str(out),
        "classify": {"nodes": str(nodes), "names": str(names)},
        "panel": {"run_panel_taxonomy": False},
    })
    calls = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: calls.append(argv))
    kwargs = {"input_dir": "current"} if supply_directory else {"samples_path": "current/samples.tsv"}
    full_pipeline.run_full_pipeline(cfg, **kwargs)
    assembly = next(a for a in calls if a[0] == "run")
    flag, expected = ("--input-dir", raw) if supply_directory else ("--samples", sheet)
    assert flag in assembly and Path(assembly[assembly.index(flag) + 1]).resolve() == expected
    for args in (a for a in calls if a[0] == "taxa-table"):
        report_sheet = Path(args[args.index("--reports") + 1])
        assert taxa.read_report_sheet(report_sheet) == {"S1": report}
        assert "--panel-taxonomy" not in args


def test_four_omics_domains_and_host_free_environment(tmp_path, monkeypatch, capsys):
    from unclassified_meta import config

    # 1. Domain YAML templates
    expected_drop = {
        "plant": "Viridiplantae,Metazoa",
        "human": "Metazoa",
        "animal": "Metazoa",
        "environment": "",
    }
    for dom, drop in expected_drop.items():
        assert cli.main(["config", "--full", "--domain", dom]) == 0
        parsed = yaml.safe_load(capsys.readouterr().out)
        assert parsed["domain"] == dom
        assert parsed["panel"]["drop_lineage"] == drop

    # 2. check_references allows host-free only for environment
    req_refs = {}
    for key in ("rrna", "virus", "virus_protein", "protein"):
        f = tmp_path / f"{key}.ref"
        f.write_text(">x\nACGT\n")
        req_refs[key] = str(f)
    env_cfg = config.load_config(None, {"domain": "environment", "references": req_refs})
    config.check_references(env_cfg)
    for dom in ("plant", "human", "animal"):
        host_cfg = config.load_config(None, {"domain": dom, "references": req_refs})
        with pytest.raises(ValueError, match="references.host"):
            config.check_references(host_cfg)

    # 3. Host-free preprocess (--domain environment without --host-index)
    bin_dir = tmp_path / "bin"
    log_file = tmp_path / "cmds.log"
    _install_mock_stage1_tools(bin_dir, log_file)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    r1 = _write_fq_gz(tmp_path / "env_raw" / "E1_R1.fastq.gz", [("e1", "ACGT" * 20), ("e2", "TGCA" * 20)])
    r2 = _write_fq_gz(tmp_path / "env_raw" / "E1_R2.fastq.gz", [("e1", "TGCA" * 20), ("e2", "ACGT" * 20)])
    sheet = tmp_path / "env_samples.tsv"
    sheet.write_text(f"sample\tr1\tr2\nE1\t{r1}\t{r2}\n")

    env_pre = tmp_path / "env_pre"
    assert cli.main(["preprocess", "--mode", "dna", "--domain", "environment",
                     "--samples", str(sheet), "-t", "2", "-o", str(env_pre)]) == 0
    manifest.verify(env_pre, required=("samplesheet.clean.tsv", "preprocess_summary.tsv",
                                       "clean_reads/E1_clean_R1.fastq.gz", "clean_reads/E1_clean_R2.fastq.gz"))
    cmds = log_file.read_text()
    assert "fastp" in cmds
    assert "bowtie2" not in cmds
    assert "STAR" not in cmds

    # 4. full-pipeline --domain environment passes --no-host-decoy and omits --drop-lineage
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    db_prefix = tmp_path / "cfr_db"
    (tmp_path / "cfr_db.1.cfr").write_bytes(b"cfr")
    recorded: list[list[str]] = []

    def fake_run_cli(argv: list[str], top_log: Path) -> None:
        recorded.append(list(argv))
        cmd = argv[0]
        if cmd == "preprocess":
            od = Path(argv[argv.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "samplesheet.clean.tsv").write_text(f"sample\tr1\tr2\nE1\t{r1}\t{r2}\n")
        elif cmd == "classify-reads":
            od = Path(argv[argv.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "samplesheet.classified.tsv").write_text(
                f"sample\tr1\tr2\tclassifier_output\tclassifier\nE1\t{r1}\t{r2}\t/tmp/e1.cfr.tsv\tcentrifuger\n")
            (od / "reports.tsv").write_text("sample\treport\nE1\t/tmp/e1.cfr.tsv\n")
        elif cmd == "panel-taxonomy":
            od = Path(argv[argv.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "panel_taxonomy.tsv").write_text("feature_id\ttaxid\n")

    monkeypatch.setattr(full_pipeline, "_run_cli", fake_run_cli)
    cfg = full_pipeline.load_full_config(None, {
        "mode": "dna",
        "domain": "environment",
        "outdir": str(tmp_path / "env_full"),
        "to_stage": "panel",
        "classify": {"centrifuger_db": str(db_prefix), "nodes": str(nodes), "names": str(names)},
        "panel": {"ranks": ["G"]},
    })
    full_pipeline.run_full_pipeline(cfg, samples_path=sheet)
    assert "host" not in cmds  # just checking mock ran cleanly
    pb_cmd = next(a for a in recorded if a[0] == "panel-build")
    assert "--no-host-decoy" in pb_cmd
    tt_cmds = [a for a in recorded if a[0] == "taxa-table"]
    assert all("--drop-lineage" not in a for a in tt_cmds)

    # Regression check: --assign lca does not treat an existing ./lca directory as an input path
    monkeypatch.chdir(tmp_path)
    (tmp_path / "lca").mkdir(exist_ok=True)
    rep_tsv = tmp_path / "reports_chk.tsv"
    rep_tsv.write_text(f"sample\treport\nE1\t{tmp_path / 'one.cfr'}\n")
    (tmp_path / "one.cfr").write_text(
        "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
        "r1\tseq1\t12346\t100\t0\t50\t100\t1\n"
    )
    assert cli.main(["taxa-table", "--reports", str(rep_tsv), "--per-read",
                     "--nodes", str(nodes), "--names", str(names),
                     "--taxonomy-name", "sim", "--rank", "G", "--assign", "lca",
                     "-o", str(tmp_path / "lca_out")]) == 0


def test_nested_clean_reads_and_reports_manifest_verification_and_stale_cleanup(tmp_path, monkeypatch, capsys):
    bin_dir = tmp_path / "bin"
    log_file = tmp_path / "cmds.log"
    _install_mock_stage1_tools(bin_dir, log_file)
    _install_mock_centrifuger(bin_dir, log_file)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    db_prefix = tmp_path / "cfr_db"
    (tmp_path / "cfr_db.1.cfr").write_bytes(b"cfr")

    s1_r1 = _write_fq_gz(tmp_path / "raw" / "S1_R1.fastq.gz", [("r1", "ACGT" * 20), ("r2", "TGCA" * 20)])
    s2_r1 = _write_fq_gz(tmp_path / "raw" / "S2_R1.fastq.gz", [("r1", "ACGT" * 20), ("r2", "TGCA" * 20)])
    sheet_two = tmp_path / "two.tsv"
    sheet_two.write_text(f"sample\tr1\nS1\t{s1_r1}\nS2\t{s2_r1}\n")
    sheet_one = tmp_path / "one.tsv"
    sheet_one.write_text(f"sample\tr1\nS1\t{s1_r1}\n")

    pre_dir = tmp_path / "01_preprocess"
    assert cli.main(["preprocess", "--mode", "dna", "--domain", "environment",
                     "--samples", str(sheet_two), "-t", "2", "-o", str(pre_dir)]) == 0
    assert (pre_dir / "clean_reads" / "S2_clean.fastq.gz").exists()

    cls_dir = tmp_path / "02_classify"
    assert cli.main(["classify-reads", "--samples", str(pre_dir / "samplesheet.clean.tsv"),
                     "--centrifuger-db", str(db_prefix), "-t", "2", "-o", str(cls_dir)]) == 0
    assert (cls_dir / "reports" / "S2.cfr.tsv").exists()

    # Rerun preprocess and classify-reads with only S1 -> dropped S2 nested artifacts are cleaned up
    assert cli.main(["preprocess", "--mode", "dna", "--domain", "environment",
                     "--samples", str(sheet_one), "-t", "2", "-o", str(pre_dir)]) == 0
    assert not (pre_dir / "clean_reads" / "S2_clean.fastq.gz").exists()
    assert (pre_dir / "clean_reads" / "S1_clean.fastq.gz").exists()

    assert cli.main(["classify-reads", "--samples", str(pre_dir / "samplesheet.clean.tsv"),
                     "--centrifuger-db", str(db_prefix), "-t", "2", "-o", str(cls_dir)]) == 0
    assert not (cls_dir / "reports" / "S2.cfr.tsv").exists()
    assert (cls_dir / "reports" / "S1.cfr.tsv").exists()

    # verify_file works on nested artifacts too
    rec_pre = manifest.verify_file(pre_dir / "clean_reads" / "S1_clean.fastq.gz")
    assert "clean_reads/S1_clean.fastq.gz" in rec_pre["artifacts"]

    # Corrupting nested clean_reads file is caught by verify_consumed and classify-reads CLI
    clean_s1 = pre_dir / "clean_reads" / "S1_clean.fastq.gz"
    orig_clean_bytes = clean_s1.read_bytes()
    _write_fq_gz(clean_s1, [("tampered", "AAAA" * 20)])
    with pytest.raises(manifest.ManifestError):
        manifest.verify_consumed([clean_s1])
    capsys.readouterr()
    assert cli.main(["classify-reads", "--samples", str(pre_dir / "samplesheet.clean.tsv"),
                     "--centrifuger-db", str(db_prefix), "-t", "2", "-o", str(tmp_path / "cls_bad")]) != 0
    assert "clean_reads/S1_clean.fastq.gz" in capsys.readouterr().err
    assert not (tmp_path / "cls_bad").exists()
    clean_s1.write_bytes(orig_clean_bytes)

    # Interrupted preprocess folder (marker without MANIFEST.json) is refused when consuming clean_reads/*
    pre_mf = (pre_dir / "MANIFEST.json").read_text()
    (pre_dir / "MANIFEST.json").unlink()
    with pytest.raises(manifest.ManifestError):
        manifest.verify_consumed([clean_s1])
    (pre_dir / "MANIFEST.json").write_text(pre_mf)

    # Corrupting nested reports/S1.cfr.tsv or unsealing 02_classify is caught by taxa-table --reports
    rep_s1 = cls_dir / "reports" / "S1.cfr.tsv"
    orig_rep = rep_s1.read_text()
    rep_s1.write_text(orig_rep + "extra\tunclassified\t0\t0\t0\t0\t80\t0\n")
    capsys.readouterr()
    assert cli.main(["taxa-table", "--reports", str(cls_dir / "reports.tsv"), "--per-read",
                     "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "sim",
                     "--rank", "G", "--assign", "lca", "-o", str(tmp_path / "taxa_bad")]) != 0
    assert "reports/S1.cfr.tsv" in capsys.readouterr().err
    assert not (tmp_path / "taxa_bad").exists()
    rep_s1.write_text(orig_rep)


def test_panel_taxonomy_shard_guard_and_manifest_invalidation_on_failed_rerun(tmp_path, monkeypatch, capsys):
    from unclassified_meta import panel_taxonomy as ptx
    from unclassified_meta.fragments import DECOY_PREFIX
    from unclassified_meta.runner import StepError

    bin_dir = tmp_path / "bin"
    log_file = tmp_path / "cmds.log"
    _install_mock_centrifuger(bin_dir, log_file)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ.get('PATH', '')}")

    nodes, names = _write_mini_taxonomy(tmp_path / "tax")

    panel_dir = tmp_path / "panel"
    panel_dir.mkdir()
    (panel_dir / "panel.fa").write_text(">seqA\n" + "ACGT" * 30 + "\n>decoy1\n" + "TTTT" * 30 + "\n")
    (panel_dir / "seq2feature.tsv").write_text(f"sequence\tfeature_id\nseqA\tvirus_feat1\ndecoy1\t{DECOY_PREFIX}host\n")
    (panel_dir / "features.tsv").write_text("feature_id\tlabel\tparent_feature\nvirus_feat1\tTestvirus\tvirus\n")
    (panel_dir / "decoys.tsv").write_text("decoy_id\trole\n")
    manifest.seal(panel_dir, ["panel.fa", "seq2feature.tsv", "features.tsv", "decoys.tsv"],
                  {"step": "panel-build", "panel_id": "testpanel123"}, name="provenance.json")

    # 1. Centrifuger shard inside outdir is refused by CLI _guard before touching outdir
    overlap_out = tmp_path / "ptx_overlap"
    overlap_out.mkdir()
    (overlap_out / "db.1.cfr").write_bytes(b"cfr")
    capsys.readouterr()
    assert cli.main(["panel-taxonomy", "--panel", str(panel_dir),
                     "--centrifuger-db", str(overlap_out / "db"),
                     "--nodes", str(nodes), "--names", str(names),
                     "-o", str(overlap_out)]) != 0
    assert "inside" in capsys.readouterr().err
    assert not (overlap_out / "panel-taxonomy.log").exists()
    assert not (overlap_out / manifest.MARKER).exists()

    # 2. Unsealed panel is rejected BEFORE manifest.begin touches outdir
    bad_panel = tmp_path / "bad_panel"
    bad_panel.mkdir()
    manifest.begin(bad_panel, "panel-build", name="provenance.json")
    db_prefix = tmp_path / "cfr_db"
    (tmp_path / "cfr_db.1.cfr").write_bytes(b"cfr")
    untouched = tmp_path / "ptx_untouched"
    with pytest.raises((manifest.ManifestError, StepError)):
        ptx.classify_and_build(bad_panel, db_prefix, nodes, names, untouched)
    assert not untouched.exists()

    # 3. Valid run seals MANIFEST.json; a failed rerun invalidates MANIFEST.json before centrifuger runs
    ptx_out = tmp_path / "ptx_good"
    assert cli.main(["panel-taxonomy", "--panel", str(panel_dir),
                     "--centrifuger-db", str(db_prefix),
                     "--nodes", str(nodes), "--names", str(names),
                     "--min-hitlen", "25", "-t", "2", "-o", str(ptx_out)]) == 0
    manifest.verify(ptx_out, required=("panel_taxonomy.tsv",))

    # Replace mock centrifuger with failing script
    _make_exe(bin_dir / "centrifuger", "#!/usr/bin/env bash\nexit 1\n")
    with pytest.raises(Exception):
        ptx.classify_and_build(panel_dir, db_prefix, nodes, names, ptx_out)
    assert (ptx_out / manifest.MARKER).exists()
    assert not (ptx_out / manifest.NAME).exists()
    with pytest.raises(manifest.ManifestError):
        manifest.verify(ptx_out, required=("panel_taxonomy.tsv",))


def test_full_pipeline_preflight_indirect_inputs_validation_before_logging_and_ptx_reuse(tmp_path, monkeypatch, capsys):
    from unclassified_meta.fragments import DECOY_PREFIX

    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">h\nACGT\n")

    # 1. Invalid config raises BEFORE creating outdir or outdir/logs/full_pipeline.log
    bad_out = tmp_path / "invalid_fp"
    bad_cfg = full_pipeline.load_full_config(None, {
        "outdir": str(bad_out), "from_stage": "stats", "to_stage": "stats",
    })
    with pytest.raises(ValueError, match="stats.metadata"):
        full_pipeline.run_full_pipeline(bad_cfg)
    assert not bad_out.exists()

    # 2. Indirect inputs inside outdir (--samples R1, --reports report, classify/assemble *.cfr shards) refused before touching outdir
    ov_out = tmp_path / "fp_ov"
    ov_out.mkdir()
    in_r1 = ov_out / "s1.fq.gz"
    _write_fq_gz(in_r1, [("r1", "ACGT" * 20)])
    ext_sheet = tmp_path / "sheet_ov.tsv"
    ext_sheet.write_text(f"sample\tr1\nS1\t{in_r1}\n")
    ext_db = tmp_path / "ext_db"
    (tmp_path / "ext_db.1.cfr").write_bytes(b"cfr")

    capsys.readouterr()
    assert cli.main(["full-pipeline", "--domain", "environment", "--samples", str(ext_sheet),
                     "--core-centrifuger-db", str(ext_db), "--to-stage", "classify",
                     "-o", str(ov_out)]) != 0
    assert "inside" in capsys.readouterr().err
    assert not (ov_out / "logs").exists()

    # Indirect report in --reports
    ov_out2 = tmp_path / "fp_ov2"
    ov_out2.mkdir()
    in_rep = ov_out2 / "s1.cfr.tsv"
    in_rep.write_text("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n")
    rep_sheet = tmp_path / "rep_ov.tsv"
    rep_sheet.write_text(f"sample\treport\nS1\t{in_rep}\n")
    capsys.readouterr()
    assert cli.main(["full-pipeline", "--from-stage", "panel", "--to-stage", "panel",
                     "--reports", str(rep_sheet), "--nodes", str(nodes), "--names", str(names),
                     "-o", str(ov_out2)]) != 0
    assert "inside" in capsys.readouterr().err
    assert not (ov_out2 / "logs").exists()

    # Indirect *.cfr shard in core-centrifuger-db and assemble.references.centrifuger_db
    ov_out3 = tmp_path / "fp_ov3"
    ov_out3.mkdir()
    (ov_out3 / "core.1.cfr").write_bytes(b"cfr")
    ok_r1 = _write_fq_gz(tmp_path / "ok.fq.gz", [("r1", "ACGT" * 20)])
    ok_sheet = tmp_path / "ok_sheet.tsv"
    ok_sheet.write_text(f"sample\tr1\nS1\t{ok_r1}\n")
    capsys.readouterr()
    assert cli.main(["full-pipeline", "--domain", "environment", "--samples", str(ok_sheet),
                     "--core-centrifuger-db", str(ov_out3 / "core"), "--to-stage", "classify",
                     "-o", str(ov_out3)]) != 0
    assert "inside" in capsys.readouterr().err
    assert not (ov_out3 / "logs").exists()

    ov_out4 = tmp_path / "fp_ov4"
    ov_out4.mkdir()
    (ov_out4 / "aux.1.cfr").write_bytes(b"cfr")
    cfg_yaml = tmp_path / "fp_aux.yaml"
    cfg_yaml.write_text(yaml.safe_dump({
        "domain": "environment",
        "from_stage": "assemble",
        "to_stage": "assemble",
        "outdir": str(ov_out4),
        "assemble": {"references": {"centrifuger_db": [str(ov_out4 / "aux")]}},
    }))
    capsys.readouterr()
    assert cli.main(["full-pipeline", "--config", str(cfg_yaml), "--samples", str(ok_sheet)]) != 0
    assert "inside" in capsys.readouterr().err
    assert not (ov_out4 / "logs").exists()

    # 3. Stage 4 04_ptx reuse when centrifuger_db is absent:
    #    - Unsealed or mismatched panel_id 04_ptx is NOT reused
    #    - Sealed 04_ptx matching current 04_panel panel_id IS reused
    fp_dir = tmp_path / "fp_ptx_reuse"
    (fp_dir / "04_ptx").mkdir(parents=True)
    (fp_dir / "04_ptx" / "panel_taxonomy.tsv").write_text("feature_id\ttaxid\nold\t1\n")  # unsealed leftover
    rep_ok = tmp_path / "s1_ok.cfr.tsv"
    rep_ok.write_text("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n")
    reps_ok = tmp_path / "reps_ok.tsv"
    reps_ok.write_text(f"sample\treport\nS1\t{rep_ok}\n")

    current_panel_id = "panel_gen_current"

    def seal_panel(panel_dir: Path, pid: str) -> None:
        panel_dir.mkdir(parents=True, exist_ok=True)
        (panel_dir / "panel.fa").write_text(">seqA\n" + "ACGT" * 30 + "\n")
        (panel_dir / "seq2feature.tsv").write_text(f"sequence\tfeature_id\nseqA\tf1\ndecoy\t{DECOY_PREFIX}h\n")
        (panel_dir / "features.tsv").write_text("feature_id\tlabel\tparent_feature\nf1\tV\tvirus\n")
        (panel_dir / "decoys.tsv").write_text("decoy_id\trole\n")
        manifest.seal(panel_dir, ["panel.fa", "seq2feature.tsv", "features.tsv", "decoys.tsv"],
                      {"step": "panel-build", "panel_id": pid}, name="provenance.json")

    calls: list[list[str]] = []

    def fake_run_cli(argv: list[str], top_log: Path) -> None:
        calls.append(list(argv))
        if argv[0] == "panel-build":
            seal_panel(Path(argv[argv.index("-o") + 1]), current_panel_id)

    monkeypatch.setattr(full_pipeline, "_run_cli", fake_run_cli)
    cfg_ptx = full_pipeline.load_full_config(None, {
        "outdir": str(fp_dir),
        "from_stage": "panel",
        "to_stage": "panel",
        "classify": {"nodes": str(nodes), "names": str(names)},  # no centrifuger_db
        "panel": {"ranks": ["G"], "run_panel_taxonomy": True},
    })

    # Case A: unsealed 04_ptx -> NOT passed as --panel-taxonomy
    full_pipeline.run_full_pipeline(cfg_ptx, reports_path=reps_ok)
    em_call = [a for a in calls if a[0] == "taxa-table" and "em" in a][-1]
    assert "--panel-taxonomy" not in em_call

    # Case B: sealed 04_ptx with WRONG panel_id -> NOT passed as --panel-taxonomy
    manifest.begin(fp_dir / "04_ptx", "panel-taxonomy")
    manifest.seal(fp_dir / "04_ptx", ["panel_taxonomy.tsv"],
                  {"step": "panel-taxonomy", "panel": str((fp_dir / "04_panel").resolve()),
                   "panel_id": "stale_panel_id"})
    calls.clear()
    full_pipeline.run_full_pipeline(cfg_ptx, reports_path=reps_ok)
    em_call = [a for a in calls if a[0] == "taxa-table" and "em" in a][-1]
    assert "--panel-taxonomy" not in em_call

    # Case C: sealed 04_ptx with MATCHING panel_id -> reused via --panel-taxonomy
    manifest.begin(fp_dir / "04_ptx", "panel-taxonomy")
    manifest.seal(fp_dir / "04_ptx", ["panel_taxonomy.tsv"],
                  {"step": "panel-taxonomy", "panel": str((fp_dir / "04_panel").resolve()),
                   "panel_id": current_panel_id})
    calls.clear()
    full_pipeline.run_full_pipeline(cfg_ptx, reports_path=reps_ok)
    em_call = [a for a in calls if a[0] == "taxa-table" and "em" in a][-1]
    assert "--panel-taxonomy" in em_call
    assert Path(em_call[em_call.index("--panel-taxonomy") + 1]) == fp_dir / "04_ptx" / "panel_taxonomy.tsv"


def test_domain_default_mode_and_merged_stage5_detection(tmp_path, monkeypatch, capsys):
    # 1. Domain default modes match configs/domains/*.yaml
    expected_modes = {"plant": "rna", "human": "dna", "animal": "dna", "environment": "dna"}
    for dom, exp_mode in expected_modes.items():
        assert full_pipeline.default_full_config(dom)["mode"] == exp_mode
        assert full_pipeline.load_full_config(None, {"domain": dom})["mode"] == exp_mode
        capsys.readouterr()
        assert cli.main(["config", "--full", "--domain", dom]) == 0
        assert yaml.safe_load(capsys.readouterr().out)["mode"] == exp_mode

    # Explicit mode in overrides or YAML still wins
    assert full_pipeline.load_full_config(None, {"domain": "human", "mode": "rna"})["mode"] == "rna"
    yml = tmp_path / "animal_rna.yaml"
    yml.write_text("domain: animal\nmode: rna\n")
    assert full_pipeline.load_full_config(yml)["mode"] == "rna"
    yml_no_mode = tmp_path / "human_default.yaml"
    yml_no_mode.write_text("domain: human\n")
    assert full_pipeline.load_full_config(yml_no_mode)["mode"] == "dna"
    assert full_pipeline.load_full_config(yml_no_mode, {"mode": "rna"})["mode"] == "rna"

    # 2. Stage 5 passes d_merged and d_bleed_m to detection
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tcondition\nS1\thealthy\nS2\thealthy\nS3\tdiseased\nS4\tdiseased\n")
    out5 = tmp_path / "fp_s5"
    (out5 / "04_taxa_G_lca").mkdir(parents=True)

    recorded: list[list[str]] = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: recorded.append(list(argv)))
    cfg5 = full_pipeline.load_full_config(None, {
        "domain": "human",
        "outdir": str(out5),
        "from_stage": "stats",
        "to_stage": "stats",
        "panel": {"ranks": ["G"], "imputations": 4},
        "stats": {"metadata": str(meta), "group": "condition", "skip_robustness": True},
    })
    assert cfg5["mode"] == "dna"
    full_pipeline.run_full_pipeline(cfg5)
    det_cmd = next(a for a in recorded if a[0] == "detection")
    assert Path(det_cmd[det_cmd.index("--em") + 1]) == (out5 / "04_taxa_G_em" / "merged").resolve()
    assert Path(det_cmd[det_cmd.index("--bleed-floor") + 1]) == (out5 / "05_bleed_G_merged").resolve()
    assert Path(det_cmd[det_cmd.index("--lca") + 1]) == (out5 / "04_taxa_G_lca").resolve()

    # 3. End-to-end detection CLI on sealed merged EM table + LCA table + merged bleed-floor
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    samples = ("S1", "S2", "S3", "S4")
    rep_dir = tmp_path / "reps"
    rep_dir.mkdir()
    run_dir = tmp_path / "03_run"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "unclassified_reads").mkdir(parents=True)

    rep_rows = []
    in_sum_rows = []
    uncl_files = []
    for i, s in enumerate(samples):
        # 2 classified reads + 1 unclassified read per sample
        rp = rep_dir / f"{s}.cfr.tsv"
        n_cls = 10 if i < 2 else 1
        lines = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches"]
        for r in range(n_cls):
            lines.append(f"c{r}\tseq1\t12346\t120\t0\t80\t80\t1")
        lines.append("u0\tunclassified\t0\t0\t0\t0\t80\t0")
        rp.write_text("\n".join(lines) + "\n")
        rep_rows.append({"sample": s, "report": str(rp)})
        ufq = run_dir / "unclassified_reads" / f"{s}.fastq.gz"
        _write_fq_gz(ufq, [("u0", "ACGT" * 20)])
        uncl_files.append(f"{s}.fastq.gz")
        in_sum_rows.append({
            "sample": s, "paired": False, "classifier": "centrifuger",
            "total_reads": n_cls + 1, "classified_reads": n_cls,
            "low_score_reads": 0, "no_hit_reads": 1, "unclassified_reads": 1,
        })

    pd.DataFrame(in_sum_rows).to_csv(run_dir / "tables" / "input_summary.tsv", sep="\t", index=False)
    manifest.seal(run_dir / "unclassified_reads", [*uncl_files, "../tables/input_summary.tsv"], {"step": "extract"})
    manifest.seal(run_dir, ["tables/input_summary.tsv"], {"step": "run"})

    rep_tsv = tmp_path / "reports_e2e.tsv"
    pd.DataFrame(rep_rows).to_csv(rep_tsv, sep="\t", index=False)

    d_lca = tmp_path / "taxa_G_lca"
    assert cli.main(["taxa-table", "--reports", str(rep_tsv), "--per-read",
                     "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "sim",
                     "--rank", "G", "--assign", "lca", "-o", str(d_lca)]) == 0

    # Minimal sealed panel-quant output on unclassified reads (1 unclassified fragment per sample)
    d_quant = tmp_path / "quant_em"
    d_quant.mkdir()
    pf_id = "panel|novel_virus_1"
    pd.DataFrame({"feature_id": [pf_id], **{s: [1] for s in samples}}).to_csv(
        d_quant / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"feature_id": [pf_id], **{s: [1] for s in samples}}).to_csv(
        d_quant / "unique_counts.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample": s, "candidates": pf_id, "fragments": 1} for s in samples]).to_csv(
        d_quant / "equivalence_classes.tsv", sep="\t", index=False)
    pd.DataFrame([{"feature_id": pf_id, "label": "Novel virus 1", "parent_feature": "virus"}]).to_csv(
        d_quant / "features.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample": s, "input_fragments": 1, "assigned_to_features": 1} for s in samples]).to_csv(
        d_quant / "ledger.tsv", sep="\t", index=False)
    (d_quant / "imputations").mkdir()
    q_arts = ["counts.tsv", "unique_counts.tsv", "equivalence_classes.tsv", "features.tsv", "ledger.tsv"]
    for m in range(1, 3):
        c_rel = f"imputations/counts_{m:03d}.tsv"
        l_rel = f"imputations/ledger_{m:03d}.tsv"
        pd.DataFrame({"feature_id": [pf_id], **{s: [1] for s in samples}}).to_csv(
            d_quant / c_rel, sep="\t", index=False)
        pd.DataFrame([{"sample": s, "input_fragments": 1, "assigned_to_features": 1} for s in samples]).to_csv(
            d_quant / l_rel, sep="\t", index=False)
        q_arts.extend([c_rel, l_rel])
    manifest.seal(
        d_quant, q_arts,
        {
            "step": "panel-quant",
            "reads_scope": "unclassified",
            "ambiguous": "em",
            "imputations": 2,
            "input_summary": str((run_dir / "tables" / "input_summary.tsv").resolve()),
            "input_summary_sha256": manifest.sha256(run_dir / "tables" / "input_summary.tsv"),
            "panel": {"panel_id": "p1", "categories": ["virus"]},
        },
        name="provenance.json",
    )

    d_em = tmp_path / "taxa_G_em"
    assert cli.main(["taxa-table", "--reports", str(rep_tsv), "--per-read",
                     "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "sim",
                     "--rank", "G", "--assign", "em", "--imputations", "2", "--seed", "7",
                     "--merge-panel", str(d_quant / "counts.tsv"), "-o", str(d_em)]) == 0
    d_merged = d_em / "merged"
    manifest.verify(d_merged, required=("counts.tsv", "unique_counts.tsv", "features.tsv"))

    d_bleed_m = tmp_path / "bleed_G_merged"
    assert cli.main(["bleed-floor", "--counts", str(d_merged / "counts.tsv"),
                     "--metadata", str(meta), "--group", "condition", "--min-markers", "1",
                     "--min-marker-reads", "5", "-o", str(d_bleed_m)]) == 0

    d_det = tmp_path / "det_G_merged"
    assert cli.main(["detection", "--em", str(d_merged), "--lca", str(d_lca),
                     "--metadata", str(meta), "--group", "condition",
                     "--bleed-floor", str(d_bleed_m), "-o", str(d_det)]) == 0
    manifest.verify(d_det, required=("detection_by_sample.tsv", "detection_by_group.tsv", "detection_summary.tsv"))

    det_sum = pd.read_csv(d_det / "detection_summary.tsv", sep="\t", comment="#", keep_default_na=False)
    assert any(f.startswith("panel|") for f in det_sum["feature_id"])
    assert any(f.startswith("sim|") for f in det_sum["feature_id"])
    assert (det_sum.loc[det_sum["feature_id"].str.startswith("panel|"), "struc_zero_levels_lca"] == "NA").all()
    det_smp = pd.read_csv(d_det / "detection_by_sample.tsv", sep="\t", comment="#")
    det_smp_raw = pd.read_csv(d_det / "detection_by_sample.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
    panel_rows = det_smp[det_smp["feature_id"].str.startswith("panel|")]
    assert panel_rows["lca_count"].isna().all()
    assert (det_smp_raw.loc[det_smp_raw["feature_id"].str.startswith("panel|"), "lca_count"] == "NA").all()
    assert det_smp.loc[det_smp["feature_id"].str.startswith("sim|"), "lca_count"].notna().all()
    assert (panel_rows["em_expected"] == 1).all()
    assert "bleed_flag" in panel_rows.columns


def test_full_pipeline_stage4_joint_em_and_contig_bin_orchestration(tmp_path, monkeypatch):
    """`panel.run_contig_bin: true` chains `contig-bin` -> `panel-build --contig-bins`, and
    `panel.merge_mode: joint-em` passes `--merge-mode joint-em` to `taxa-table` while validating bad modes."""
    nodes, names = _write_mini_taxonomy(tmp_path / "tax")
    rep = tmp_path / "S1.cfr.tsv"
    rep.write_text("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"
                   "r1\tunclassified\t0\t0\t0\t0\t100\t0\n")
    rep_sheet = tmp_path / "reports.tsv"
    rep_sheet.write_text(f"sample\treport\nS1\t{rep}\n")

    bad_cfg = full_pipeline.load_full_config(None, {
        "from_stage": "panel", "to_stage": "panel", "outdir": str(tmp_path / "bad_mm"),
        "classify": {"nodes": str(nodes), "names": str(names)},
        "panel": {"merge_mode": "not-a-mode"},
    })
    with pytest.raises(ValueError, match="merge_mode"):
        full_pipeline.run_full_pipeline(bad_cfg, reports_path=rep_sheet)
    assert not (tmp_path / "bad_mm").exists()

    calls: list[list[str]] = []
    monkeypatch.setattr(full_pipeline, "_run_cli", lambda argv, top_log: calls.append(list(argv)))
    cfg = full_pipeline.load_full_config(None, {
        "domain": "environment",
        "from_stage": "panel",
        "to_stage": "panel",
        "outdir": str(tmp_path / "fp_s4"),
        "classify": {"nodes": str(nodes), "names": str(names)},
        "panel": {
            "ranks": ["S"],
            "run_contig_bin": True,
            "merge_mode": "joint-em",
            "run_panel_taxonomy": False,
        },
    })
    full_pipeline.run_full_pipeline(cfg, reports_path=rep_sheet)
    assert [c[0] for c in calls] == ["contig-bin", "panel-build", "panel-quant", "taxa-table", "taxa-table"]
    pb_argv = calls[1]
    assert "--contig-bins" in pb_argv
    assert pb_argv[pb_argv.index("--contig-bins") + 1].endswith("04_contig_bins/contig_bins.tsv")
    em_tt = calls[4]
    assert "--merge-mode" in em_tt and em_tt[em_tt.index("--merge-mode") + 1] == "joint-em"








def test_full_report_uses_only_current_sealed_summaries(tmp_path):
    from unclassified_meta.report import _pipeline_reads, write_pipeline_report

    run = tmp_path / "03_run"
    manifest.begin(run, "run")
    (run / "tables").mkdir()
    path = run / "tables/input_summary.tsv"
    path.write_text("sample\tclassified_reads\tunclassified_reads\treads_used\n001\t12\t8\t3\n")
    manifest.seal(run, ["tables/input_summary.tsv"])
    reads = _pipeline_reads({"run": run})
    assert reads["sample"].tolist() == ["001"] * 3
    assert dict(zip(reads.metric, reads["count"])) == {
        "Classified": 12, "Unclassified": 8, "Assembly input": 3,
    }
    path.write_text("corrupt")
    with pytest.raises(manifest.ManifestError, match="input_summary"):
        _pipeline_reads({"run": run})

    (run / manifest.NAME).unlink()
    (run / manifest.MARKER).unlink()
    with pytest.raises(manifest.ManifestError, match="producer manifest"):
        _pipeline_reads({"run": run})

    (run / "report.html").write_text("old report")
    # Resuming later must not present an earlier run's reads, even when its outputs remain.
    steps = pd.DataFrame([["3_assemble", "run", str(run), "skipped", 0],
                          ["5_stats", "da-<G>", str(tmp_path / "stats #1"), "completed", 120]],
                         columns=["stage", "step", "outdir", "status", "elapsed_seconds"])
    files = write_pipeline_report(tmp_path, {"mode": "dna", "domain": "environment"}, steps)
    assert all((tmp_path / f).is_file() for f in files)
    html = (tmp_path / "full_pipeline_report.html").read_text()
    assert "03_run" not in html and "Counts by sample" not in html
    assert "da-&lt;G&gt;" in html and "stats%20%231/" in html


def test_child_logging_is_scoped_on_errors_and_success(tmp_path, monkeypatch):
    from unclassified_meta import runner

    previous = list(runner.log.handlers)

    def dispatch(args, stack):
        runner.setup_logging(tmp_path / "child.log")
        runner.log.info("in child")
        raise runner.StepError("intentional test failure")

    monkeypatch.setattr(cli, "_dispatch", dispatch)
    with runner.logging_scope():
        runner.setup_logging(tmp_path / "outer.log")
        assert cli.main(["config"]) == 1
        runner.log.info("after child")
    child = (tmp_path / "child.log").read_text()
    outer = (tmp_path / "outer.log").read_text()
    assert "intentional test failure" in child and "after child" not in child
    assert "in child" in outer and "after child" in outer
    assert runner.log.handlers == previous


def test_failed_chart_does_not_replace_original(tmp_path):
    from unclassified_meta import plots

    class FailingPlot:
        def savefig(self, path, **kwargs):
            path.write_bytes(b"unfinished")
            raise OSError("drawing failed")

    (tmp_path / "chart.png").write_bytes(b"original")
    with pytest.raises(OSError, match="drawing failed"):
        plots.save_formats(FailingPlot(), tmp_path / "chart")
    assert (tmp_path / "chart.png").read_bytes() == b"original"
    assert not list(tmp_path.glob("*.part"))

def test_report_wraps_wide_tables_and_preserves_escaped_values():
    from unclassified_meta import report
    import pandas as pd

    value = "sample_" + "x" * 160
    html = report._table(pd.DataFrame({"sample": [value], "name": ["<mock>"]}))
    assert html.startswith('<div class="table-wrap" tabindex="0">') and html.endswith("</table></div>")
    assert value in html and "&lt;mock&gt;" in html
    assert "overflow-x:auto" in report._CSS
