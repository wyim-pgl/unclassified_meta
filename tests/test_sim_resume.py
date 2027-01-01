"""Simulation runs must be reusable only under the design that produced them."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks" / "sim_structural_zero"))
import run_sim


def test_resume_rejects_changed_seed_or_group_size_and_preserves_user_files(tmp_path, monkeypatch):
    monkeypatch.setattr(run_sim, "_run_cli", lambda *a, **kw: None)
    args = ["-o", str(tmp_path), "--regimes", "global_null", "--null-depths", "100",
            "--methods", "lca", "--rep-end", "1"]
    assert run_sim.main(args) == 0
    folder, = (tmp_path / "runs").iterdir()
    before = (folder / "run.json").read_bytes()
    for option in (["--base-seed", "99"], ["--n-per-group", "3"], ["--methods", "em_expected"]):
        with pytest.raises(ValueError, match="overwrite"):
            run_sim.main(args + option)
        assert (folder / "run.json").read_bytes() == before
    assert run_sim.main(args) == 0
    data = folder / "lca" / "user-note.txt"
    data.parent.mkdir()
    data.write_text("user")
    assert run_sim.main(args + ["--base-seed", "99", "--overwrite"]) == 0
    assert data.read_text() == "user"


def test_partial_grid_keeps_dataset_seed_and_append_requires_a_base(tmp_path):
    def jobs(depths, ambiguity):
        return run_sim.build_jobs(["low_depth"], depths, ambiguity, 1, 1, [], [], 3, 1.0, 0.4, 11)
    full = {name: cfg.seed for name, _, cfg in jobs([5000, 20000], [0.3, 0.5])}
    name, _, cfg = jobs([20000], [0.5])[0]
    assert cfg.seed == full[name] == 1122
    with pytest.raises(ValueError, match="completed"):
        run_sim.main(["-o", str(tmp_path), "--regimes", "global_null", "--null-depths", "100",
                      "--methods", "lca", "--rep-end", "1", "--append-sensitivity"])
