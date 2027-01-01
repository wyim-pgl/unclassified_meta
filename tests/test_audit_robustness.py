"""Audit fixes in robustness.py: failed fits never yield a pass (#123), significance stability needs the primary's
sign (#124), LinDA single-chunk rule only without random effects (#139)."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from tests.test_robustness import FakeR, SAMPLES, UP, read, run_counts, synthetic
from unclassified_meta import da, robustness as rb


def _prim(effect=1.0):
    return rb._index(pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [effect], "q": [0.001],
                                   "se": 0.2, "effect_definition": "x"}))


def _fit(effect, q):
    return pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [effect], "q": [q]})


def test_resample_significance_stability_ignores_opposite_direction_significant_fits():
    # 14 same-direction significant, 4 not significant, 2 opposite-direction significant (issue #124)
    fits = [_fit(1.0, 0.001)] * 14 + [_fit(1.0, 0.5)] * 4 + [_fit(-1.0, 0.001)] * 2
    out = rb.resample_stability(_prim(), fits, 0.05)
    assert out.loc[("a", "g"), "direction_stability"] == pytest.approx(0.9)
    assert out.loc[("a", "g"), "significance_stability"] == pytest.approx(0.7)


def test_resample_stability_not_assessed_when_fewer_than_half_of_requested_fits_succeeded():
    fits = [_fit(1.0, 0.001)]
    low = rb.resample_stability(_prim(), fits, 0.05, requested=20)
    assert low.loc[("a", "g"), "n"] == 1
    assert np.isnan(low.loc[("a", "g"), "direction_stability"])
    assert np.isnan(low.loc[("a", "g"), "significance_stability"])
    half = rb.resample_stability(_prim(), fits * 10, 0.05, requested=20)   # failed fits still leave the denominator
    assert half.loc[("a", "g"), "direction_stability"] == 1.0
    assert half.loc[("a", "g"), "significance_stability"] == 1.0


def test_leave_one_out_significance_needs_the_primary_sign():
    prim = pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [2.0], "se": [0.5], "q": [0.001]})
    loo = [("S1", _fit(1.5, 0.001)), ("S2", _fit(-1.5, 0.001)), ("S3", _fit(1.5, 0.001))]
    out = rb.replicate_rows("linda", prim, loo, 0.05, {})
    s = out[out["left_out"] == "SUMMARY"].iloc[0]
    assert s["loo_significance_stability"] == pytest.approx(2 / 3)
    assert bool(s["single_sample_driven"]) and s["drivers"] == "S2"
    row = out[out["left_out"] == "S2"].iloc[0]
    assert row["significant"] == False  # noqa: E712 (numpy bool)


def test_failed_leave_one_out_fit_blocks_replicate_consistency(tmp_path, monkeypatch):
    # every method fails without A1 (as R does when a group falls below 2 samples): loo_n 11 of 12 left-outs
    fail = {(m, "loo_A1") for m in rb.METHODS}
    out, _ = run_counts(tmp_path, monkeypatch, synthetic(np.random.default_rng(2)), FakeR(fail=fail))
    rep = read(out / "replicate_sensitivity.tsv")
    s = rep[(rep["left_out"] == "SUMMARY") & (rep["feature_id"] == UP)]
    assert (s["loo_n"] == len(SAMPLES) - 1).all() and (s["loo_direction_stability"] == 1.0).all()
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert bool(summ.loc[UP, "replicate_consistency"]) is False


@pytest.mark.parametrize("rand_formula,expected", [(None, 1), ("(1|plant)", 3)])
def test_linda_single_chunk_rule_only_without_random_effects(monkeypatch, rand_formula, expected):
    chunks = []
    monkeypatch.setattr(da, "supports_batch", lambda *a, **k: True)
    monkeypatch.setattr(rb, "_run_batch", lambda m, ch, *a: chunks.append(ch) or [(j, ({}, None)) for j in ch])
    jobs = [rb.Job("linda", SimpleNamespace(name=f"x{i}"), None) for i in range(10)]
    rb._execute_jobs(jobs, "Rscript", None, SimpleNamespace(threads=3, rand_formula=rand_formula), None, None, "a")
    assert len(chunks) == expected
