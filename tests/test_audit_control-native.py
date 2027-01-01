"""control-summary through `um-fragments control-grid` (#129): the same counts as the Python grid, the same errors,
and the same table with files read in parallel."""
from __future__ import annotations

import gzip
import random
import stat

import pytest

from unclassified_meta import control, native
from unclassified_meta.runner import StepError

SCORES = control.SCORE_GRID
HITLENS = control.HITLEN_AUTO_GRID
HEADER = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


@pytest.fixture
def helper():
    if not native.enabled():
        pytest.skip(f"native helpers are switched off ({native.ENV_SWITCH}=0)")
    if native.find("um-fragments") is None:
        pytest.skip("um-fragments is not built")


def _random_cfr(path, seed, n_reads=3000):
    """Centrifuger per-read lines: control and real reads, multi-hit reads (with @, /1 /2 and comments in the ID),
    taxID 0 / blank / unclassified lines, and scores and hit lengths on and next to the grid cutoffs."""
    rng = random.Random(seed)
    near = lambda grid: rng.choice([*grid, *(g - 1 for g in grid), *(g + 1 for g in grid), rng.randrange(400)])  # noqa: E731
    lines = [HEADER]
    for r in range(n_reads):
        rid = f"{'CTRL_' if rng.random() < 0.5 else ''}read{r}"
        n_lines = rng.choice([1, 1, 2, 3, 5])
        for k in range(n_lines):
            name = rng.choice([rid, f"@{rid}/1 x", f"{rid}/2"]) if k else rid
            kind = rng.random()
            if kind < 0.15:
                lines.append(f"{name}\tunclassified\t0\t0\t0\t0\t150\t1\n")
            elif kind < 0.25:
                lines.append(f"{name}\tNC_9\t{rng.choice(['0', ' 0 ', ''])}\t77\t0\t33\t150\t1\n")
            else:
                score = near(SCORES) + rng.choice([0, 0, 0.5, 0.99])
                hitlen = near(HITLENS) + rng.choice([0, 0, 0.9])
                lines.append(f"{name}\tNC_{k}\t{rng.choice(['562', '9606', ' 12908 '])}\t{score}\t0\t{hitlen}\t150\t{n_lines}\n")
    text = "".join(lines)
    if path.name.endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


def _both(monkeypatch, job):
    """`_file_grids` with the helper and with the Python code, as comparable tuples or (exception type, text)."""
    out = []
    for switch in ("1", "0"):
        monkeypatch.setenv(native.ENV_SWITCH, switch)
        try:
            out.append([(g.n, g.sampled, g.cell) for g in control._file_grids(job)])
        except Exception as e:      # noqa: BLE001 - compared, not swallowed
            out.append((type(e), str(e)))
    return out


@pytest.mark.parametrize("name,seed", [("a.cfr.tsv", 1), ("b.cfr.tsv.gz", 2), ("c.tsv", 3)])
@pytest.mark.parametrize("prefix,all_control", [("CTRL_", False), (None, False), ("CTRL_", True)])
def test_helper_grid_equals_python_grid_on_random_input(tmp_path, monkeypatch, helper, name, seed, prefix, all_control):
    path = _random_cfr(tmp_path / name, seed)
    native_out, python_out = _both(monkeypatch, (path, "centrifuger", SCORES, HITLENS, prefix, all_control, None, 11))
    assert native_out == python_out
    assert sum(n for n, _, _ in native_out) == 3000
    monkeypatch.setenv(native.ENV_SWITCH, "1")
    assert control._native_grids(path, SCORES, HITLENS, prefix, all_control) is not None     # the helper ran


def test_helper_reports_separated_blocks_and_short_lines_like_python(tmp_path, monkeypatch, helper):
    reads = "".join(f"u{i}\tNC_1\t562\t50\t0\t30\t150\t1\n" for i in range(50))
    cases = {
        "dup.tsv": HEADER + "dup\tNC_1\t562\t50\t0\t30\t150\t1\n" + reads + "@dup/2 x\tNC_1\t562\t50\t0\t30\t150\t1\n",
        "short.tsv": HEADER + reads + "u99\tNC_1\t562\t50\t0\n",
        "float.tsv": HEADER + "a\tNC_1\t562\t50\t0\t30\n" + reads + "a\tNC_1\t562\tbad\t0\t30\n",
    }
    for name, text in cases.items():
        (tmp_path / name).write_text(text)
        native_out, python_out = _both(monkeypatch, (tmp_path / name, "centrifuger", SCORES, HITLENS, "CTRL_", False,
                                                     None, 11))
        assert native_out == python_out
        assert isinstance(native_out, tuple), name
        if name == "dup.tsv":
            assert native_out[0] is ValueError and "read dup occurs in separated blocks" in native_out[1]


def test_parallel_files_give_the_same_table_as_serial_and_as_python(tmp_path, monkeypatch):
    ctrl = [_random_cfr(tmp_path / f"S{i}_ctrl.cfr.tsv", 10 + i, 800) for i in range(3)]
    real = [_random_cfr(tmp_path / f"S{i}.cfr.tsv.gz", 20 + i, 800) for i in range(3)]
    tables = {}
    for switch in ("1", "0"):
        monkeypatch.setenv(native.ENV_SWITCH, switch)
        for threads in (1, 3):
            out = tmp_path / f"out_{switch}_{threads}"
            control.summarise(ctrl, out, scores=SCORES, hitlens=HITLENS, real_per_read=real, threads=threads)
            tables[switch, threads] = (out / "control_summary.tsv").read_bytes()
    assert len(set(tables.values())) == 1


def test_subsample_stays_python_and_matches_between_serial_and_parallel(tmp_path):
    ctrl = [_random_cfr(tmp_path / f"S{i}_ctrl.cfr.tsv", 30 + i, 300) for i in range(2)]
    real = [_random_cfr(tmp_path / f"S{i}.cfr.tsv", 40 + i, 500) for i in range(2)]
    a = control.summarise(ctrl, tmp_path / "a", real_per_read=real, max_real_reads_per_file=100, threads=1)
    b = control.summarise(ctrl, tmp_path / "b", real_per_read=real, max_real_reads_per_file=100, threads=2)
    assert a.equals(b)


def _fake_helper(tmp_path, monkeypatch, script):
    d = tmp_path / "bin"
    d.mkdir()
    exe = d / "um-fragments"
    exe.write_text("#!/bin/sh\n" + script)
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv(native.ENV_SWITCH, "1")
    monkeypatch.setenv(native.ENV_DIR, str(d))


@pytest.mark.parametrize("script", [
    'echo "um-fragments: unknown command control-grid" >&2; exit 2\n',       # a build from before control-grid
    'echo "um-fragments control-grid 0"; echo "control\t0"; echo "real\t0"\n',   # another output format
])
def test_old_or_foreign_helper_is_refused_with_a_rebuild_message(tmp_path, monkeypatch, script):
    _fake_helper(tmp_path, monkeypatch, script)
    path = _random_cfr(tmp_path / "x.tsv", 5, 10)
    with pytest.raises(StepError, match="rebuild the helper"):
        control._file_grids((path, "centrifuger", SCORES, HITLENS, "CTRL_", False, None, 11))
