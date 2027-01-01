"""Audit fixes: #132 (um-em build identity in provenance), #134 (Python EM draws every class by conditional
binomials) and #139 (taxa-uncertainty reconstruction tolerance, Bowtie 2 read-count summary required)."""
import os
import stat

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import em, fragments as fr, manifest, native, taxa, taxa_uncertainty
from unclassified_meta.runner import StepError

from test_taxa_uncertainty import _make_unmerged_per_read_pair


class _NoUniform:
    """A generator whose uniform draws fail: the read-by-read (one uniform per read) path is gone."""

    def __init__(self, seed):
        self._rng = np.random.default_rng(seed)

    def random(self, *a, **k):
        raise AssertionError("read-by-read draw used")

    def binomial(self, *a, **k):
        return self._rng.binomial(*a, **k)


def test_small_classes_are_drawn_by_conditional_binomials_not_read_by_read():
    c = em._Classes({("A", "B", "C"): 3, ("B", "C"): 1, ("C", "D"): 500, ("A",): 2})
    draws = em._draw_assignments(c, np.tile([0.5, 0.3, 0.2, 0.0], (2000, 1)), _NoUniform(4))
    assert (draws.sum(axis=1) == c.total).all() and (draws[:, 3] == 0).all()
    a_share = (draws[:, 0] - 2) / 3                         # A's share of the 3-read class: 0.5
    assert a_share.mean() == pytest.approx(0.5, abs=4 * np.sqrt(0.25 / 3 / 2000))


def test_taxa_uncertainty_refuses_em_counts_off_by_a_hundredth(tmp_path):
    nodes, names, inputs, ms, mh = _make_unmerged_per_read_pair(tmp_path)
    tdir = tmp_path / "taxa_em"
    taxa.build_table_from_per_read(inputs, tdir, nodes, names, rank="S", drop=("Viruses",),
                                   min_score=ms, min_hitlen=mh, assign="em", imputations=2, seed=1)
    rec = manifest.verify(tdir)
    counts = pd.read_csv(tdir / "counts.tsv", sep="\t", dtype={"feature_id": str})
    counts.loc[0, "S1"] += 0.01                              # the old bound was 0.05 + 1e-3 * features
    counts.to_csv(tdir / "counts.tsv", sep="\t", index=False)
    files = list(rec["artifacts"])
    manifest.seal(tdir, files, {k: v for k, v in rec.items() if k not in ("artifacts", "sealed")})
    with pytest.raises(ValueError, match="reconstructed primary EM counts differ"):
        taxa_uncertainty.run(tdir, tmp_path / "unc", bootstraps=2, realizations=1, seed=1)


def test_bowtie2_without_its_read_count_summary_is_an_error(tmp_path, monkeypatch):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    exe = bindir / "bowtie2"
    exe.write_text("#!/bin/sh\necho 'r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII'\n")   # as with --quiet: no summary
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    with pytest.raises(StepError, match="reads; of these"):
        fr.run_bowtie2(tmp_path / "idx", tmp_path / "r1.fq", None, tmp_path / "bt2.log", 1, "--quiet",
                       lambda fh: list(fh))


@pytest.mark.skipif(native.find(em.NATIVE_TOOL) is None, reason="um-em is not built")
def test_native_engine_record_names_the_helper_binary_by_sha256():
    with em.use_engine("native"):
        rec = em.engine_record()["engine_native"]
    assert rec["helper_sha256"] == manifest.sha256(native.find(em.NATIVE_TOOL))
