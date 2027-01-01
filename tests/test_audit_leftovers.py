"""Regression tests for the remaining items of #139."""
from __future__ import annotations

import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from unclassified_meta import da
from unclassified_meta import robustness as rb


def _rb_args(**kw):
    base = dict(group="group", formula=None, reference_level="ctrl", rand_formula=None, alpha=0.05,
                p_adjust="BH", struc_zero=False, seed=1, mc_samples=16)
    base.update(kw)
    return SimpleNamespace(**base)


def _job(tmp_path, name, method="ancombc2"):
    a = rb.Analysis(name=name, kind="boot", counts=tmp_path / "c.tsv", metadata=tmp_path / "m.tsv")
    return rb.Job(method=method, analysis=a, outdir=tmp_path / "fits" / f"{method}__{name}")


# ------------------------------------------------------------------ ANCOM-BC2 --no-plots

def test_robustness_asks_ancombc2_for_no_plots_in_single_and_batch_fits(tmp_path):
    job = _job(tmp_path, "boot_001")
    assert "--no-plots" in rb._command("Rscript", job, tmp_path / "f.tsv", _rb_args())
    assert rb._batch_row(job, tmp_path / "f.tsv", _rb_args())["no_plots"] == "1"


def test_ancombc2_no_plots_writes_results_without_figures(tmp_path, rscript):
    rng = np.random.default_rng(7)
    samples = [f"s{i}" for i in range(10)]
    counts = pd.DataFrame({s: rng.integers(5, 80, size=6) for s in samples}, index=[f"f{k}" for k in range(6)])
    counts.index.name = "feature_id"
    counts.to_csv(tmp_path / "counts.tsv", sep="\t")
    pd.DataFrame({"feature_id": counts.index, "label": counts.index}).to_csv(tmp_path / "f.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": samples, "group": ["ctrl"] * 5 + ["trt"] * 5}).to_csv(tmp_path / "m.tsv", sep="\t",
                                                                                  index=False)
    out = tmp_path / "out"
    subprocess.run([rscript, str(da.SCRIPT), "--counts", str(tmp_path / "counts.tsv"), "--features",
                    str(tmp_path / "f.tsv"), "--metadata", str(tmp_path / "m.tsv"), "--group", "group",
                    "--reference-level", "ctrl", "--prv-cut", "0", "--lib-cut", "0", "--outdir", str(out),
                    "--no-plots"], check=True, capture_output=True)
    assert (out / "ancombc2_results.tsv").is_file() and (out / "warnings.txt").is_file()
    assert not list(out.glob("*.png")) and not list(out.glob("*.pdf"))


# ------------------------------------------------------------------ a dead batch worker's jobs

FAKE_R = r'''#!{python}
import pathlib, sys
a = sys.argv[1:]
log = pathlib.Path({log!r})
RES = "feature_id\tterm\teffect\tse\tci_low\tci_high\tstat\tp\tq\teffect_definition\nf1\tgrouptrt\t1\t1\t-1\t3\t1\t0.1\t0.2\tlfc\n"
if "--supports-batch" in a:
    print("BATCH_OK"); sys.exit(0)
if "--batch" in a:
    mp = pathlib.Path(a[a.index("--batch") + 1])
    rows = [l.split("\t") for l in mp.read_text().splitlines()]
    cols = rows[0]
    sp = pathlib.Path(f"{{mp}}.status.tsv")
    sp.write_text("job_id\tstatus\tmessage\n")
    for r in rows[1:]:
        r = dict(zip(cols, r))
        with log.open("a") as fo:
            fo.write("batch " + r["job_id"] + "\n")
        if r["job_id"] == "linda__boot_001":
            sys.exit("killed")                 # the worker dies on this job
        pathlib.Path(r["outdir"], "results.tsv").write_text(RES)
        with sp.open("a") as fo:
            fo.write(r["job_id"] + "\tok\t\n")
    sys.exit(0)
od = pathlib.Path(a[a.index("--outdir") + 1])
with log.open("a") as fo:
    fo.write("single " + od.name + "\n")
(od / "results.tsv").write_text(RES)
'''


def test_dead_worker_reruns_its_crashing_job_alone_and_the_rest_as_one_batch(tmp_path):
    import sys
    log = tmp_path / "calls.log"
    fake = tmp_path / "fake_rscript"
    fake.write_text(FAKE_R.format(python=sys.executable, log=str(log)))
    fake.chmod(0o755)
    stage = tmp_path / "stage"
    (stage / "fits").mkdir(parents=True)
    jobs = [rb.Job("linda", rb.Analysis(n, "boot", tmp_path / "c.tsv", tmp_path / "m.tsv"),
                   stage / "fits" / f"linda__{n}") for n in ("primary", "boot_001", "boot_002", "boot_003", "boot_004")]
    out = rb._run_batch("linda", jobs, 0, str(fake), tmp_path / "f.tsv", _rb_args(), stage, tmp_path / "out", "ctrl")
    assert [j for j, _ in out] == jobs and all(st["status"] == "ok" for _, (st, _) in out)
    calls = log.read_text().splitlines()
    assert [c for c in calls if c.startswith("single")] == ["single linda__boot_001"]     # only the job it died on
    ran = [c.split()[1] for c in calls if c != "batch linda__boot_001"]
    assert sorted(ran) == sorted(f"linda__{n}" for n in ("primary", "boot_001", "boot_002", "boot_003", "boot_004"))


# ------------------------------------------------------------------ strains._slug collisions

def test_strain_slugs_of_different_names_never_collide():
    from unclassified_meta import strains as st
    names = ["A b", "A_b", "A__b", "A/b", "_A_b"]
    assert len({st._slug(n) for n in names}) == len(names)
    assert st._slug("REF1") == "REF1" and st._slug("A_b") == "A_b"          # clean names keep their file names
    assert st._slug("A b") == st._slug("A b")                                # deterministic


# ------------------------------------------------------------------ RefSeq viral provider checksums

def test_refseq_viral_parts_are_checked_against_the_release_catalog_md5(tmp_path, monkeypatch):
    import pytest
    from unclassified_meta import refs
    md5 = {"viral.1.1.genomic.fna.gz": "a" * 32, "viral.1.protein.faa.gz": "b" * 32}
    catalog = "".join(f"{v}\t{k}\n" for k, v in md5.items()) + f"{'c' * 32}\tplant.1.1.genomic.fna.gz\n"
    urls = {refs.REFSEQ_RELEASE_URL: "238\n", "https://ftp.ncbi.nlm.nih.gov/refseq/release/release-catalog/release238.files.installed": catalog}
    monkeypatch.setattr(refs, "fetch_text", lambda url: urls.get(url, ""))
    monkeypatch.setattr(refs, "list_refseq_viral", lambda: (["viral.1.1.genomic.fna.gz"], ["viral.1.protein.faa.gz"]))
    monkeypatch.setattr(refs, "size_check", lambda *a, **k: None)
    monkeypatch.setattr(refs, "plan", lambda *a, **k: [])
    monkeypatch.setattr(refs, "require", lambda *a: None)
    seen = {}

    class Stop(Exception):
        pass

    def fake_download(url, dest, is_gzip=True, release=None, md5=None):
        seen[Path(dest).name] = (release, md5)
        raise Stop

    monkeypatch.setattr(refs, "download", fake_download)
    with pytest.raises(Stop):
        refs.download_refs(tmp_path / "refs", only=("viral",))
    assert seen == {"viral.1.1.genomic.fna.gz": ("RefSeq 238", "a" * 32)}
