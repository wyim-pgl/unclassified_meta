"""An interrupted R batch may have published some, all, or none of its job status rows."""
import sys
from pathlib import Path
from textwrap import dedent

import pandas as pd
import pytest

from unclassified_meta import cli, da, manifest, robustness as rb
from unclassified_meta.runner import StepError


def executable(path, program):
    path.write_text(f"#!{sys.executable}\n" + dedent(program))
    path.chmod(0o755)
    return str(path)


@pytest.mark.parametrize("first_status", ["ok", "failed"])
def test_da_imputation_worker_killed_mid_chunk(tmp_path, first_status):
    inputs = tmp_path / "inputs"
    (inputs / "imputations").mkdir(parents=True)
    counts = "feature_id\tA\tB\nf1\t7\t9\n"
    names = [f"imputations/counts_{m:03d}.tsv" for m in (1, 2, 3)]
    for name in ["counts.tsv", *names]:
        (inputs / name).write_text(counts)
    (inputs / "features.tsv").write_text("feature_id\tlabel\nf1\tf1\n")
    manifest.seal(inputs, ["counts.tsv", "features.tsv", *names], {"imputations": 3})
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tgroup\nA\ta\nB\tb\n")
    (tmp_path / "first_status").write_text(first_status)
    worker = executable(tmp_path / "rworker", r"""
        import csv, os, signal, sys
        from pathlib import Path

        here = Path(__file__).parent
        args = sys.argv
        if "-e" in args:
            sys.exit(0)
        if "--supports-batch" in args:
            print("BATCH_OK")
            sys.exit(0)
        def result(out, val):
            (out / "ancombc2_results.tsv").write_text(
                f"feature_id\tlfc_groupb\tse_groupb\tW_groupb\tp_groupb\nf1\t{val}\t1\t{val}\t0.1\n"
            )
        if "--batch" in args:
            batch = Path(args[args.index("--batch")+1])
            with batch.open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            r0, r1 = rows[:2]
            result(Path(r0["outdir"]), 1)
            result(Path(r1["outdir"]), 100)
            status = (here / "first_status").read_text()
            Path(str(batch) + ".status.tsv").write_text(
                f"job_id\tstatus\tmessage\n{r0['job_id']}\t{status}\tfirst fit\n{r1['job_id']}\tok"
            )
            os.kill(os.getpid(), signal.SIGKILL)
        counts = Path(args[args.index("--counts")+1])
        out = Path(args[args.index("--outdir")+1])
        if (out / "ancombc2_results.tsv").exists():
            sys.exit("retry reused unfinished fit")
        with (here / "calls").open("a") as f:
            print(counts.name, file=f)
        result(out, 4)
    """)
    out = tmp_path / "out"
    args = cli.build_parser().parse_args([
        "da", "--counts", str(inputs / "counts.tsv"), "--features", str(inputs / "features.tsv"),
        "--metadata", str(meta), "--group", "group", "--imputations", "--rscript", worker, "-o", str(out)
    ])
    if first_status == "failed":
        with pytest.raises(StepError, match="imputation 1.*first fit"):
            da.run_ancombc2(args)
        assert not (out / manifest.NAME).exists()
        return
    da.run_ancombc2(args)
    calls = (tmp_path / "calls").read_text().splitlines()
    assert len(calls) == 3  # primary fit, then the two unrecorded fits
    assert calls[1].endswith("counts_002.tsv") and calls[2].endswith("counts_003.tsv")
    manifest.verify(out, required=["mi_results.tsv"])
    pooled = pd.read_csv(out / "mi_results.tsv", sep="\t", comment="#")
    assert pooled.loc[0, "lfc_groupb"] == 3  # (1 + 4 + 4) / 3


@pytest.mark.parametrize("same_error", [True, False])
def test_robustness_empty_batch_stops_only_for_matching_diagnostic(tmp_path, same_error):
    stage = tmp_path / "stage"
    jobs = [rb.Job("linda", rb.Analysis(str(k), "boot", Path("counts"), Path("meta")),
                   stage / "fits" / f"job{k}") for k in range(3)]
    marker = tmp_path / "different"
    if not same_error:
        marker.touch()
    worker = executable(tmp_path / "rworker", r"""
        import sys
        from pathlib import Path
        here = Path(__file__).parent
        error = "R package initialization failed: package unavailable"
        if "--batch" not in sys.argv:
            with (here / "calls").open("a") as f:
                print("single", file=f)
            if (here / "different").exists():
                error = "input-specific failure"
        print(error, file=sys.stderr)
        print("common\ncleanup\nExecution halted", file=sys.stderr)
        sys.exit(78 if error.startswith("R package initialization failed: ") else 1)
    """)
    args = cli.build_parser().parse_args(["da-robustness", "--counts", "counts", "--metadata", "meta",
                                          "--group", "group", "-o", "out"])
    out = rb._run_batch("linda", jobs, 0, worker, Path("features"), args, stage, tmp_path / "out")
    assert len((tmp_path / "calls").read_text().splitlines()) == (1 if same_error else 3)
    assert [job for job, _ in out] == jobs
    for _, (status, result) in out:
        assert status["status"] == "failed" and result is None
        assert ("package unavailable" if same_error else "input-specific failure") in status["message"]


def test_matching_input_error_cannot_fail_unattempted_batch_jobs(tmp_path):
    stage = tmp_path / "stage"
    jobs = [rb.Job("linda", rb.Analysis(str(i), "boot", Path(f"counts{i}"), Path("meta")),
                   stage / "fits" / f"job{i}") for i in range(3)]
    worker = executable(tmp_path / "rworker", r"""
        from pathlib import Path
        import sys
        a = sys.argv
        if "--batch" in a or a[a.index("--counts") + 1] == "counts0":
            sys.exit("nonfinite value in first fit")
        out = Path(a[a.index("--outdir") + 1])
        (out / "results.tsv").write_text("feature_id\tterm\teffect\tse\tci_low\tci_high\tstat\tp\tq\teffect_definition\nf\tgroupB\t1\t1\t-1\t3\t1\t0.1\t0.2\tlfc\n")
    """)
    args = cli.build_parser().parse_args(["da-robustness", "--counts", "counts", "--metadata", "meta",
                                          "--group", "group", "-o", "out"])
    result = rb._run_batch("linda", jobs, 0, worker, Path("features"), args, stage, tmp_path / "out")
    assert [status["status"] for _, (status, _) in result] == ["failed", "ok", "ok"]
