"""Audit fixes: da removes only files it sealed (#119), the benchmark runner refuses a foreign outdir (#120),
dot-only sample names (#121), formulas that would run R code (#133), and the da items of #139."""
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from benchmarks.metagenomics_eval import run_benchmark
from unclassified_meta import classify_audit, config, da, full_pipeline, manifest
from unclassified_meta.cli import build_parser
from unclassified_meta.runner import StepError

from test_struc_zero_em import em_folder, fake_r


# ------------------------------------------------------------------ #119 da removes only what it sealed

def _da_args(counts_dir, meta, outdir, *extra):
    return build_parser().parse_args(["da", "--counts", str(counts_dir / "counts.tsv"), "--features",
                                      str(counts_dir / "features.tsv"), "--metadata", str(meta), "--group", "group",
                                      "-o", str(outdir), *extra])


def test_da_rerun_keeps_user_files_and_removes_only_its_own_unchanged_outputs(tmp_path, monkeypatch):
    out, _, _ = em_folder(tmp_path, imputations=0)
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tgroup\ns\tA\n")
    d = tmp_path / "figures"
    d.mkdir()
    for name in ("Fig1.pdf", "Fig2.png", "session_info.txt"):
        (d / name).write_text("the user's own file\n")
    monkeypatch.setattr(da, "find_rscript", lambda x: "Rscript")
    monkeypatch.setattr(da, "has_ancombc", lambda r: True)
    calls = []
    base = fake_r(calls)

    def run(cmd, **kw):                    # the first run also draws a figure; the second one does not
        p = base(cmd, **kw)
        o = Path(cmd[cmd.index("--outdir") + 1])
        if len(calls) == 1:
            (o / "volcano.png").write_text("plot\n")
            (o / "volcano.pdf").write_text("plot\n")
        return p

    monkeypatch.setattr(da.subprocess, "run", run)
    da.run_ancombc2(_da_args(out, meta, d))
    assert "volcano.png" in manifest.verify(d)["artifacts"]
    (d / "volcano.pdf").write_text("edited by the user since\n")
    da.run_ancombc2(_da_args(out, meta, d))
    rec = manifest.verify(d)
    for name in ("Fig1.pdf", "Fig2.png", "session_info.txt"):
        assert (d / name).read_text() == "the user's own file\n", name
    assert not (d / "volcano.png").exists()                           # sealed by da, unchanged: stale
    assert (d / "volcano.pdf").read_text() == "edited by the user since\n"   # changed since: not da's any more
    assert "volcano.png" not in rec["artifacts"] and "ancombc2_results.tsv" in rec["artifacts"]


# ------------------------------------------------------------------ #139 da items

def _imputation_inputs(tmp_path):
    counts = tmp_path / "counts.tsv"
    table = "feature_id\ts1\ts2\n001\t3\t4\n002\t5\t6\n"           # ids that read as numbers
    counts.write_text(table)
    imps = []
    for m in range(2):
        f = tmp_path / f"imp_{m}.tsv"
        f.write_text(table)
        imps.append(str(f))
    return counts, imps


def test_fit_imputations_reads_numeric_looking_feature_ids_as_text_and_keeps_each_fits_warnings(tmp_path,
                                                                                               monkeypatch):
    counts, imps = _imputation_inputs(tmp_path)
    stage = tmp_path / "stage"
    stage.mkdir()
    calls = []
    base = fake_r(calls, struc_zero_fit=-1)

    def run(cmd, **kw):
        p = base(cmd, **kw)
        (Path(cmd[cmd.index("--outdir") + 1]) / "warnings.txt").write_text(f"fit {len(calls)}: singular fit\n")
        return p

    monkeypatch.setattr(da.subprocess, "run", run)
    args = SimpleNamespace(counts=str(counts), struc_zero=False, threads=1, alpha=0.05, p_adjust="BH")
    cmd = ["Rscript", "ancombc2.R", "--counts", str(counts), "--outdir", str(stage), "--threads", "1"]
    made = da._fit_imputations(args, cmd, {str(counts): str(counts), **{f: f for f in imps}}, imps, stage,
                               tmp_path / "out")
    assert "imputations/warnings_001.txt" in made and "imputations/warnings_002.txt" in made
    assert (stage / "imputations/warnings_002.txt").read_text() == "fit 2: singular fit\n"
    assert manifest.STALE_NAME.fullmatch("imputations/warnings_002.txt")   # a rerun with fewer fits removes it


def test_find_rscript_refuses_a_folder(tmp_path, monkeypatch):
    monkeypatch.delenv("UNCLASSIFIED_META_RSCRIPT", raising=False)
    with pytest.raises(StepError, match="Rscript not found"):
        da.find_rscript(str(tmp_path))
    plain = tmp_path / "Rscript"
    plain.write_text("#!/bin/sh\n")
    with pytest.raises(StepError, match="Rscript not found"):          # not executable
        da.find_rscript(str(plain))
    plain.chmod(0o755)
    assert da.find_rscript(str(plain)) == str(plain)


# ------------------------------------------------------------------ #120 benchmark outdir

def test_benchmark_refuses_a_folder_it_did_not_write_and_reruns_in_its_own(tmp_path, monkeypatch):
    ran = []
    monkeypatch.setattr(run_benchmark, "_supports_mkfifo", lambda folder: True)
    monkeypatch.setattr(run_benchmark, "_run_local_benchmark_in_dir", lambda work, out, **kw: ran.append(out) or {})
    user = tmp_path / "project"
    (user / "results").mkdir(parents=True)
    (user / "results/my_data.tsv").write_text("keep\n")
    (user / "samples.tsv").write_text("keep\n")
    with pytest.raises(ValueError, match="not empty"):
        run_benchmark.run_local_benchmark(user)
    assert not ran and (user / "results/my_data.tsv").read_text() == "keep\n"
    assert not (user / run_benchmark.OUTDIR_MARKER).exists()

    mine = tmp_path / "bench"
    run_benchmark.run_local_benchmark(mine)
    (mine / "results").mkdir()
    run_benchmark.run_local_benchmark(mine)                           # its own folder: a rerun goes ahead
    assert len(ran) == 2


# ------------------------------------------------------------------ #121 dot-only sample names

@pytest.mark.parametrize("name", [".", "..", "..."])
def test_dot_only_sample_names_are_refused(tmp_path, name):
    r1 = tmp_path / "r1.fq"
    r1.write_text("@a\nA\n+\nI\n")
    with pytest.raises(ValueError, match="dots only"):
        config.validate_samples([config.Sample(name=name, r1=r1)])
    with pytest.raises(ValueError, match="dots only"):
        classify_audit._validate_audit_token(name, "sample", "reports.tsv")


def test_names_with_dots_inside_still_pass(tmp_path):
    r1 = tmp_path / "r1.fq"
    r1.write_text("@a\nA\n+\nI\n")
    config.validate_samples([config.Sample(name="s.1", r1=r1)])
    classify_audit._validate_audit_token(".s1", "sample", "reports.tsv")


# ------------------------------------------------------------------ #133 formulas that would run R code

BAD = ["g + I(nchar(system('touch PWNED', intern=TRUE))+0*g)", "log(depth) + g", "g + `system`('x')",
       "g; system('x')", "g + poly (x, 2)", "g + x^2", "g + \"a\""]
GOOD = ["group + batch", "group * site", "group:site + 0", "group - 1", "(1|unit)", "(1 | unit) + (1|plot)",
        "(1|site/plot)", "group + `odd name`", "condition + plant"]


@pytest.mark.parametrize("text", BAD)
def test_formula_with_a_call_or_other_code_is_refused(text):
    with pytest.raises(StepError, match="function calls"):
        da.check_formula(text, "--formula")


@pytest.mark.parametrize("text", GOOD)
def test_plain_formulas_pass(text):
    da.check_formula(text, "--formula")


def test_da_refuses_a_code_formula_before_any_r_runs(tmp_path, monkeypatch):
    def no_r(*a, **kw):
        raise AssertionError("R must not run")

    monkeypatch.setattr(da.subprocess, "run", no_r)
    args = _da_args(tmp_path, tmp_path / "meta.tsv", tmp_path / "d", "--rand-formula", "(1|unit) + I(system('x'))")
    with pytest.raises(StepError, match="--rand-formula"):
        da.run_ancombc2(args)
    assert not (tmp_path / "d").exists()


def test_da_robustness_refuses_a_code_formula(tmp_path):
    args = build_parser().parse_args(["da-robustness", "--counts", str(tmp_path / "c.tsv"), "--features",
                                      str(tmp_path / "f.tsv"), "--metadata", str(tmp_path / "m.tsv"),
                                      "--group", "group", "--formula", "group + I(system('x'))",
                                      "-o", str(tmp_path / "r")])
    from unclassified_meta import robustness
    with pytest.raises(StepError, match="--formula"):
        robustness.run_robustness(args)


@pytest.mark.parametrize("key", ["formula", "rand_formula"])
def test_full_pipeline_config_refuses_a_code_formula(tmp_path, key):
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tgroup\n")
    cfg = full_pipeline.load_full_config(None, {
        "domain": "environment", "mode": "dna", "outdir": str(tmp_path / "fp"),
        "from_stage": "stats", "to_stage": "stats",
        "stats": {"metadata": str(meta), "group": "group", key: "group + I(system('x'))"},
    })
    with pytest.raises((ValueError, StepError), match=f"stats.{key}"):
        full_pipeline._validate_full_config(cfg)
