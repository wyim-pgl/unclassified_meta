"""da-robustness / da-resolutions: shared feature set, stability arithmetic, concordance, leave-one-out, the
conclusion rule, the wording rule and the seal (R replaced by a fake), plus one run of the real R scripts."""
import os
import shutil
import subprocess
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import da, manifest, robustness as rb

SAMPLES = [f"A{i}" for i in range(1, 7)] + [f"B{i}" for i in range(1, 7)]
UP = "f05"                       # six-fold more abundant in group B
RARE = "f30"                     # in one sample only: below the shared prevalence filter


def synthetic(rng, n_feat=30, fold=8.0) -> pd.DataFrame:
    base = rng.uniform(20, 200, n_feat)
    rows = {}
    for i in range(n_feat):
        fid = f"f{i + 1:02d}"
        mu = np.array([base[i] * (fold if (fid == UP and s.startswith("B")) else 1.0) for s in SAMPLES])
        rows[fid] = rng.poisson(mu).astype(float)
    df = pd.DataFrame(rows, index=SAMPLES).T
    df.loc[RARE] = 0.0
    df.loc[RARE, "A1"] = 5.0
    df.index.name = "feature_id"
    return df


def write_counts(df: pd.DataFrame, path: Path, decimals=6) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.round(decimals).reset_index().to_csv(path, sep="\t", index=False)


def em_folder(tmp_path, n_boot=4, n_real=3, low_conf=(), seed=0) -> tuple[Path, Path, Path]:
    """A sealed em-uncertainty folder, a sealed features table and a metadata table."""
    rng = np.random.default_rng(seed)
    em = tmp_path / "emu"
    em.mkdir()
    primary = synthetic(rng) * rng.uniform(0.97, 1.03, (30, 12))     # fractional, like EM expected counts
    write_counts(primary, em / "em_expected_counts.tsv")
    write_counts(primary.round(), em / "unique_counts.tsv")
    write_counts(primary / primary.sum() * 1e6, em / "normalized_abundance.tsv")
    files = ["em_expected_counts.tsv", "unique_counts.tsv", "normalized_abundance.tsv"]
    for i in range(1, n_boot + 1):
        write_counts(primary * rng.uniform(0.9, 1.1, primary.shape), em / f"bootstrap/counts_{i:03d}.tsv")
        files.append(f"bootstrap/counts_{i:03d}.tsv")
    for i in range(1, n_real + 1):
        write_counts((primary * rng.uniform(0.95, 1.05, primary.shape)).round(), em / f"realizations/counts_{i:03d}.tsv",
                     0)
        files.append(f"realizations/counts_{i:03d}.tsv")
    sup = pd.DataFrame({"feature_id": primary.index, "unique_fraction": 0.9, "boot_cv_median": 0.05,
                        "em_driven": False,
                        "assignment_confidence": ["low" if f in low_conf else "high" for f in primary.index]})
    with open(em / "viral_unique_read_support.tsv", "w") as fo:
        fo.write("# assignment_confidence rule: ...\n")
        sup.to_csv(fo, sep="\t", index=False)
    ba = [{"feature_id": f, "label": f, "sample": s, "em": primary.loc[f, s], "boot_mean": primary.loc[f, s],
           "boot_sd": 1, "boot_p2_5": 0, "boot_p97_5": 1, "boot_cv": 0.05} for f in primary.index for s in SAMPLES]
    pd.DataFrame(ba).to_csv(em / "em_bootstrap_abundance.tsv", sep="\t", index=False)
    files += ["viral_unique_read_support.tsv", "em_bootstrap_abundance.tsv"]
    for name in ("aggregated_counts.tsv", "aggregated_unique_counts.tsv", "aggregated_groups.tsv",
                 "em_assignment_uncertainty.tsv"):                    # sealed by em-uncertainty, not read here
        (em / name).write_text("feature_id\n")
        files.append(name)
    manifest.seal(em, files, {"step": "em-uncertainty", "bootstraps": n_boot, "realizations": n_real, "seed": 7})
    quant = tmp_path / "quant"
    quant.mkdir()
    feats = pd.DataFrame({"feature_id": primary.index, "label": [f"virus {f}" for f in primary.index],
                          "parent_feature": [f"bin{int(f[1:]) % 10}" for f in primary.index]})
    feats.to_csv(quant / "features.tsv", sep="\t", index=False)
    manifest.seal(quant, ["features.tsv"], {"step": "panel-quant"})
    meta = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": SAMPLES, "condition": ["ctrl"] * 6 + ["macho"] * 6,
                  "plant": [f"p{i // 2}" for i in range(12)],
                  "batch": (["b1"] * 3 + ["b2"] * 3) * 2}).to_csv(meta, sep="\t", index=False)
    return em, quant / "features.tsv", meta


class FakeR:
    """Stands in for the three R scripts: effect = log2 ratio of group means (centred over features); a feature
    with |effect| > 1.5 gets p = 1e-4. Records the features every call received; can fail chosen fits."""

    def __init__(self, fail=(), alter=None):
        self.calls, self.fail, self.alter = [], set(fail), alter

    def __call__(self, cmd, capture_output=True, text=True):
        if cmd[1] == "-e":                                         # package check
            return subprocess.CompletedProcess(cmd, 0, "", "")
        arg = lambda k: cmd[cmd.index(k) + 1] if k in cmd else None
        method = Path(cmd[1]).stem
        out = Path(arg("--outdir"))
        counts = pd.read_csv(arg("--counts"), sep="\t", dtype={"feature_id": str}).set_index("feature_id")
        meta = pd.read_csv(arg("--metadata"), sep="\t", dtype=str)
        self.calls.append({"method": method, "analysis": out.name.split("__", 1)[1], "features": list(counts.index),
                           "samples": list(meta["sample"]), "cmd": cmd, "totals": counts.sum(axis=0).to_dict()})
        if (method, out.name.split("__", 1)[1]) in self.fail:
            return subprocess.CompletedProcess(cmd, 1, "", "Error: fake failure\n")
        group, ref = arg("--group"), arg("--reference-level")
        assert ref is not None, "every fit must get the resolved reference level"
        g = meta.set_index("sample")[group].astype(str)
        g = g[~g.str.strip().isin(["", "NA"])]
        a = counts[[s for s in counts.columns if g.get(s) == ref]].mean(axis=1)
        parts = []
        for lv in sorted(set(g) - {ref}):
            b = counts[[s for s in counts.columns if g.get(s) == lv]].mean(axis=1)
            eff = np.log2((b + 0.5) / (a + 0.5))
            eff = eff - eff.median()
            p = np.where(eff.abs() > 1.5, 1e-4, 0.5)
            parts.append(pd.DataFrame({"feature_id": counts.index, "term": f"{group}{lv}", "effect": eff.to_numpy(),
                                       "se": 0.3, "ci_low": eff - 0.6, "ci_high": eff + 0.6, "stat": eff / 0.3,
                                       "p": p, "q": p, "effect_definition": method}))
        res = pd.concat(parts, ignore_index=True)
        if self.alter:
            res = self.alter(method, out.name.split("__", 1)[1], res)
        out.mkdir(parents=True, exist_ok=True)
        if method == "ancombc2":
            assert arg("--prv-cut") == "0" and arg("--lib-cut") == "0"
            wide = pd.DataFrame({"feature_id": list(dict.fromkeys(res["feature_id"])), "label": "x",
                                 "lfc_(Intercept)": 0.0})
            for t, r in res.groupby("term", sort=False):
                r = r.set_index("feature_id").reindex(wide["feature_id"])
                wide[f"lfc_{t}"] = (r["effect"] * np.log(2)).to_numpy()
                wide[f"se_{t}"] = 0.3
                wide[f"W_{t}"] = r["stat"].to_numpy()
                wide[f"p_{t}"] = r["p"].to_numpy()
                wide[f"q_{t}"] = r["q"].to_numpy()
                wide[f"diff_{t}"] = (r["q"] < 0.05).to_numpy()
            with open(out / "ancombc2_results.tsv", "w") as fo:
                fo.write("# ANCOM-BC2 fake\n")
                wide.to_csv(fo, sep="\t", index=False)
        else:
            res.to_csv(out / "results.tsv", sep="\t", index=False)
        (out / "session_info.txt").write_text("R version 4.5.1\nother attached packages: ANCOMBC_2.14.0 "
                                              "ALDEx2_1.42.0 MicrobiomeStat_1.2\n")
        (out / "warnings.txt").write_text("none\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")


def parse(argv) -> object:
    p = ArgumentParser()
    rb.add_arguments_robustness(p)
    return p.parse_args(argv)


def run_fake(tmp_path, monkeypatch, fake=None, extra=(), low_conf=(), out="rob", em=None):
    if em is None:
        em = em_folder(tmp_path, low_conf=low_conf)
    emdir, feats, meta = em
    fake = fake or FakeR()
    monkeypatch.setattr(da, "find_rscript", lambda x: "Rscript")
    monkeypatch.setattr(rb.subprocess, "run", fake)
    args = parse(["--em-uncertainty", str(emdir), "--features", str(feats), "--metadata", str(meta), "--group",
                  "condition", "--reference-level", "ctrl", "-o", str(tmp_path / out), "--threads", "3", *extra])
    assert rb.main_robustness(args) == 0
    return tmp_path / out, fake


def read(path) -> pd.DataFrame:
    return rb._read_tsv(path, ("feature_id", "term", "left_out", "drivers", "methods_significant", "significant_at",
                               "signs_97", "signs_99", "parent"))


# ------------------------------------------------------------------------------------------------ unit tests

def test_prevalence_filter_keeps_features_present_in_enough_samples():
    df = pd.DataFrame({"a": [1, 0, 0], "b": [1, 1, 0], "c": [1, 0, 0], "d": [1, 0, 0]}, index=["x", "y", "z"])
    assert rb.prevalence_filter(df, 0.25) == ["x", "y"]
    assert rb.prevalence_filter(df, 0.5) == ["x"]


def test_stability_counts_untested_features_as_neither_and_uses_successful_fits_only():
    prim = rb._index(pd.DataFrame({"feature_id": ["a", "b"], "term": "g", "effect": [1.0, -2.0], "q": [0.01, 0.01],
                                   "se": 0.2, "effect_definition": "x"}))
    fit = lambda eff, q, ids=("a", "b"): pd.DataFrame({"feature_id": list(ids), "term": "g", "effect": eff, "q": q})
    fits = [fit([0.8, -1.0], [0.01, 0.2]), fit([-0.1, -3.0], [0.5, 0.01]), fit([2.0], [0.001], ids=("a",))]
    out = rb.resample_stability(prim, fits, 0.05)
    assert out.loc[("a", "g"), "n"] == 3
    assert out.loc[("a", "g"), "direction_stability"] == pytest.approx(2 / 3)
    assert out.loc[("a", "g"), "significance_stability"] == pytest.approx(2 / 3)
    # b is not tested in the third fit: it counts as neither same-direction nor significant
    assert out.loc[("b", "g"), "direction_stability"] == pytest.approx(2 / 3)
    assert out.loc[("b", "g"), "significance_stability"] == pytest.approx(1 / 3)
    assert out.loc[("b", "g"), "effect_median"] == pytest.approx(-2.0)
    none = rb.resample_stability(prim, [], 0.05)
    assert (none["n"] == 0).all() and none["direction_stability"].isna().all()


@pytest.mark.parametrize("signs,sig,n,expected", [
    ({"a": 1, "b": 1, "c": 1}, {"a", "b", "c"}, 3, "all_significant_same_direction"),
    ({"a": 1, "b": 1, "c": -1}, {"a", "b"}, 3, "majority_significant_same_direction"),
    ({"a": 1, "b": 1}, {"a", "b"}, 3, "majority_significant_same_direction"),    # third method did not test it
    ({"a": 1, "b": -1, "c": 1}, {"a"}, 3, "single_method"),
    ({"a": 1, "b": -1, "c": 1}, {"a", "b"}, 3, "conflicting_direction"),
    ({"a": 1, "b": 1, "c": 1}, set(), 3, "none"),
])
def test_concordance_classes(signs, sig, n, expected):
    assert rb.classify_concordance(signs, sig, n) == expected


def test_concordance_table_reports_signs_and_rank_correlation_without_pooling():
    tab = lambda e, q: pd.DataFrame({"feature_id": ["a", "b", "c", "d"], "term": "g", "effect": e, "q": q})
    prim = {"ancombc2": tab([1.0, 0.5, -0.2, -1.0], [0.01, 0.5, 0.5, 0.01]),
            "aldex2": tab([2.0, 1.0, -0.4, -2.0], [0.01, 0.5, 0.5, 0.5]),
            "linda": tab([1.5, 0.2, -0.1, 1.0], [0.01, 0.5, 0.5, 0.01])}
    t, header = rb.concordance_table(prim, list(rb.METHODS), 0.05, {})
    t = t.set_index("feature_id")
    assert t.loc["a", "concordance"] == "all_significant_same_direction" and bool(t.loc["a", "direction_agreement"])
    assert t.loc["d", "concordance"] == "conflicting_direction" and t.loc["d", "methods_significant"] == "ancombc2,linda"
    assert t.loc["b", "concordance"] == "none"
    assert "ancombc2 vs aldex2: 1.000" in header[0] and not any("p" == c for c in t.columns)


def test_single_sample_driven_names_the_sample_that_carries_the_call():
    prim = pd.DataFrame({"feature_id": ["a", "b"], "term": "g", "effect": [2.0, 1.0], "se": [0.5, 0.4],
                         "q": [0.001, 0.001]})
    loo = []
    for s in ("S1", "S2", "S3"):
        q = [0.4 if s == "S2" else 0.001, 0.001]
        loo.append((s, pd.DataFrame({"feature_id": ["a", "b"], "term": "g", "effect": [1.5, 1.1], "q": q})))
    out = rb.replicate_rows("linda", prim, loo, 0.05, {"a": "A"})
    s = out[out["left_out"] == "SUMMARY"].set_index("feature_id")
    assert bool(s.loc["a", "single_sample_driven"]) and s.loc["a", "drivers"] == "S2"
    assert s.loc["a", "loo_significance_stability"] == pytest.approx(2 / 3)
    assert s.loc["a", "loo_direction_stability"] == 1.0
    assert not bool(s.loc["b", "single_sample_driven"]) and s.loc["b", "drivers"] == ""
    assert s.loc["a", "mde_80"] == pytest.approx((1.959964 + 0.841621) * 0.5, rel=1e-5)
    assert len(out[out["left_out"] != "SUMMARY"]) == 6


def test_untestable_leave_one_out_fit_is_not_assessed_rather_than_a_reversal():
    # ANCOM-BC2 returns no effect (NaN) when leaving a unit out makes one group all zero; that is not a reversal
    prim = pd.DataFrame({"feature_id": ["a", "b"], "term": "g", "effect": [-6.0, 1.0], "se": [0.5, 0.4],
                         "q": [1e-6, 0.001]})
    loo = []
    for s in ("P1", "P2", "P3"):
        eff = [np.nan if s == "P2" else -5.5, 1.1]
        q = [np.nan if s == "P2" else 1e-4, 0.001]
        loo.append((s, pd.DataFrame({"feature_id": ["a", "b"], "term": "g", "effect": eff, "q": q})))
    out = rb.replicate_rows("ancombc2", prim, loo, 0.05, {})
    s = out[out["left_out"] == "SUMMARY"].set_index("feature_id")
    assert s.loc["a", "loo_direction_stability"] == 1.0
    assert s.loc["a", "loo_significance_stability"] == 1.0
    assert not bool(s.loc["a", "single_sample_driven"]) and s.loc["a", "drivers"] == ""
    assert s.loc["a", "loo_n_untestable"] == 1 and s.loc["a", "loo_untestable"] == "P2"
    assert s.loc["b", "loo_n_untestable"] == 0 and s.loc["b", "loo_direction_stability"] == 1.0
    row = out[(out["left_out"] == "P2") & (out["feature_id"] == "a")].iloc[0]
    assert pd.isna(row["same_direction"]) and pd.isna(row["significant"])


def test_every_leave_one_out_fit_untestable_leaves_stability_not_assessed():
    prim = pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [2.0], "se": [0.5], "q": [0.001]})
    loo = [(s, pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [np.nan], "q": [np.nan]}))
           for s in ("P1", "P2")]
    s = rb.replicate_rows("ancombc2", prim, loo, 0.05, {}).query("left_out == 'SUMMARY'").iloc[0]
    assert np.isnan(s["loo_direction_stability"]) and np.isnan(s["loo_significance_stability"])
    assert s["loo_n_untestable"] == 2 and not bool(s["single_sample_driven"])


def test_max_single_sample_share_is_the_largest_share_of_a_group():
    ab = pd.DataFrame({"s1": [9.0, 1], "s2": [1.0, 1], "s3": [2.0, 1], "s4": [2.0, 1]}, index=["a", "b"])
    g = pd.Series(["A", "A", "B", "B"], index=["s1", "s2", "s3", "s4"])
    out = rb.max_single_sample_share(ab, g)
    assert out["a"] == pytest.approx(0.9) and out["b"] == pytest.approx(0.5)


GOOD = {"boot_direction_stability": 1.0, "real_direction_stability": 0.95, "boot_significance_stability": 0.9,
        "real_significance_stability": 0.85}


def test_conclusion_rule():
    three = {"ancombc2": 1.0, "aldex2": 1.0, "linda": 1.0}
    stab = {m: GOOD for m in three}
    assert rb.conclude(three, stab, "high", "stable", True)[0] == "high_confidence"
    # significant in all methods, but the reads cannot be assigned reliably
    c, why = rb.conclude(three, stab, "low", "stable", True)
    assert c == "exploratory" and "assignment_confidence low" in why
    assert rb.conclude(three, stab, "high", "unstable", True)[0] == "exploratory"
    assert rb.conclude(three, stab, "high", "stable", False)[0] == "exploratory"
    assert rb.conclude({"linda": 1.0}, stab, "high", "stable", True)[0] == "exploratory"
    assert rb.conclude({"linda": 1.0, "aldex2": -1.0}, stab, "high", "stable", True)[0] == "exploratory"
    shaky = {**stab, "aldex2": {**GOOD, "boot_direction_stability": 0.7}}
    assert rb.conclude(three, shaky, "high", "stable", True)[0] == "exploratory"
    unassessed = {m: {**GOOD, "real_direction_stability": np.nan} for m in three}
    assert rb.conclude(three, unassessed, "high", "stable", True)[0] == "exploratory"
    assert rb.conclude({}, stab, "high", "stable", True)[0] == "not_significant"


def test_cv_classes():
    assert [rb.classify_cv(x) for x in (0.1, 0.2, 0.4, 0.9, np.nan)] == \
        ["stable", "stable", "moderate", "unstable", "not_assessed"]


def test_ancombc2_table_becomes_the_standard_table():
    wide = pd.DataFrame({"feature_id": ["01", "b"], "lfc_(Intercept)": [0, 0], "lfc_gB": [0.7, -0.2],
                         "se_gB": [0.1, 0.2], "W_gB": [7, -1], "p_gB": [0.001, 0.3], "q_gB": [0.002, 0.3]})
    std = rb.ancombc2_to_standard(wide)
    assert list(std.columns) == list(rb.STANDARD_COLUMNS) and list(std["term"]) == ["gB", "gB"]
    assert std.loc[0, "stat"] == 7 and std.loc[0, "ci_low"] == pytest.approx(0.7 - 1.959964 * 0.1)
    assert "natural log" in std.loc[0, "effect_definition"]


# ------------------------------------------------------------------------------------------------ pipeline (fake R)

def test_every_method_gets_the_same_prevalence_filtered_features(tmp_path, monkeypatch):
    out, fake = run_fake(tmp_path, monkeypatch, extra=["--bootstrap-fits", "2", "--realization-fits", "2"])
    by = {}
    for c in fake.calls:
        by.setdefault(c["analysis"], {})[c["method"]] = c["features"]
    assert set(by["primary"]) == set(rb.METHODS)
    for analysis, per in by.items():
        assert len({tuple(v) for v in per.values()}) == 1, analysis
    assert RARE not in by["primary"]["linda"] and UP in by["primary"]["linda"]
    used = pd.read_csv(out / "features.used.tsv", sep="\t", comment="#")
    assert list(used["feature_id"]) == by["primary"]["aldex2"]
    # 12 leave-one-sample-out analyses, 2 + 2 resampled, unique, 2 prevalence cuts
    assert sum(a.startswith("loo_") for a in by) == 12 and {"boot_001", "boot_002", "real_002", "unique",
                                                            "prv_0.25", "prv_0.5"} <= set(by)


def test_failed_fit_is_recorded_and_left_out_of_the_denominator(tmp_path, monkeypatch):
    fake = FakeR(fail={("linda", "boot_002")})
    out, _ = run_fake(tmp_path, monkeypatch, fake, extra=["--bootstrap-fits", "3", "--realization-fits", "2"])
    st = read(out / "fit_status.tsv")
    row = st[(st["method"] == "linda") & (st["analysis"] == "boot_002")].iloc[0]
    assert row["status"] == "failed" and "fake failure" in row["message"]
    stab = read(out / "differential_abundance_stability.tsv")
    assert set(stab.loc[stab["method"] == "linda", "boot_n"]) == {2}
    assert set(stab.loc[stab["method"] == "aldex2", "boot_n"]) == {3}
    up = stab[(stab["feature_id"] == UP)].set_index("method")
    assert (up["boot_direction_stability"] == 1.0).all() and (up["primary_significant"]).all()
    assert not (out / "fits/linda__boot_002").exists()
    report = (out / "robustness_report.md").read_text()
    assert "## Failed fits" in report and "boot_002" in report


def test_significant_everywhere_but_low_assignment_confidence_is_exploratory(tmp_path, monkeypatch):
    out, _ = run_fake(tmp_path, monkeypatch, low_conf=(UP,), extra=["--bootstrap-fits", "3"])
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "cross_method_agreement"] == "all_significant_same_direction"
    assert summ.loc[UP, "assignment_confidence"] == "low"
    assert summ.loc[UP, "conclusion"] == "exploratory" and "assignment_confidence low" in summ.loc[UP, "unmet_conditions"]
    assert "method agreement" in summ.loc[UP, "robustness_basis"]
    assert "read-assignment stability" not in summ.loc[UP, "robustness_basis"]
    assert (summ.drop(UP)["conclusion"] == "not_significant").all()


def test_high_confidence_needs_every_dimension_and_report_wording(tmp_path, monkeypatch):
    out, _ = run_fake(tmp_path, monkeypatch, extra=["--bootstrap-fits", "3"])
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "conclusion"] == "high_confidence"
    assert summ.loc[UP, "robustness_basis"].split(";") == [
        "method agreement", "effect-direction stability", "read-assignment stability",
        "biological replicate consistency"]
    summary_text = (out / "robustness_summary.tsv").read_text()
    assert rb.CONCLUSION_RULE in summary_text
    report = (out / "robustness_report.md").read_text()
    assert "Robust across three complementary differential abundance frameworks" in report
    for f in out.rglob("*"):
        if f.is_file() and f.suffix in (".md", ".tsv"):
            assert "validated by" not in f.read_text().lower(), f
    assert "## Low replication" not in report             # 6 per group
    conc = (out / "cross_method_concordance.tsv").read_text()
    assert "not independent validation" in conc and "Spearman" in conc


def test_single_sample_driven_call_is_not_high_confidence(tmp_path, monkeypatch):
    def alter(method, analysis, res):           # without sample B3 the call is lost in every method
        if analysis == "loo_B3":
            res.loc[res["feature_id"] == UP, ["p", "q"]] = 0.3
        return res
    out, _ = run_fake(tmp_path, monkeypatch, FakeR(alter=alter), extra=["--bootstrap-fits", "2"])
    rep = read(out / "replicate_sensitivity.tsv")
    s = rep[(rep["left_out"] == "SUMMARY") & (rep["feature_id"] == UP)]
    assert s["single_sample_driven"].astype(str).eq("True").all() and set(s["drivers"]) == {"B3"}
    assert set(s["n_per_group"]) == {"ctrl=6;macho=6"}
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "conclusion"] == "exploratory"
    assert str(summ.loc[UP, "replicate_consistency"]) == "False"


def test_leave_one_unit_out_drops_every_sample_of_the_unit(tmp_path, monkeypatch):
    out, fake = run_fake(tmp_path, monkeypatch, extra=["--unit", "plant", "--bootstrap-fits", "1",
                                                       "--realization-fits", "1", "--prv-cuts", ""])
    loo = {c["analysis"] for c in fake.calls if c["analysis"].startswith("loo_")}
    assert loo == {f"loo_p{i}" for i in range(6)}
    kept = [c for c in fake.calls if c["analysis"] == "loo_p0"][0]["samples"]
    assert len(kept) == 10 and not {"A1", "A2"} & set(kept)


def test_manifest_seals_every_output_and_a_rerun_removes_stale_fits(tmp_path, monkeypatch):
    em = em_folder(tmp_path)
    out, _ = run_fake(tmp_path, monkeypatch, extra=["--bootstrap-fits", "3"], em=em)
    rec = manifest.verify(out)
    arts = rec["artifacts"]
    for f in ("differential_abundance_stability.tsv", "cross_method_concordance.tsv", "replicate_sensitivity.tsv",
              "robustness_summary.tsv", "robustness_report.md", "features.used.tsv", "fit_status.tsv",
              "figures/bootstrap_effects.png", "figures/direction_stability_heatmap.png", "figures/concordance.png",
              "figures/replicate_abundance.png", "fits/aldex2__boot_003/results.tsv",
              "fits/linda__primary/session_info.txt"):
        assert f in arts, f
    assert rec["step"] == "da-robustness" and rec["seed"] == 1 and rec["em_uncertainty"]["seed"] == 7
    assert "ALDEx2 1.42.0" in rec["versions"]["R (aldex2)"]
    assert not list(out.glob(".staging-*"))
    out, _ = run_fake(tmp_path, monkeypatch, extra=["--bootstrap-fits", "1"], em=em)
    assert not (out / "fits/aldex2__boot_003").exists() and (out / "fits/aldex2__boot_001/results.tsv").exists()
    manifest.verify(out)


def test_refuses_a_changed_em_folder(tmp_path, monkeypatch):
    em = em_folder(tmp_path)
    with open(em[0] / "bootstrap/counts_002.tsv", "a") as fo:
        fo.write("f99\t" + "\t".join(["1"] * 12) + "\n")
    with pytest.raises(Exception, match="changed after"):
        run_fake(tmp_path, monkeypatch, em=em)


def test_da_resolutions_compares_parents_across_runs(tmp_path, monkeypatch):
    em = em_folder(tmp_path)
    a, _ = run_fake(tmp_path, monkeypatch, extra=["--bootstrap-fits", "1"], em=em, out="r97")

    def flip(method, analysis, res):            # at the second resolution the change is not detected
        res.loc[res["feature_id"] == UP, ["p", "q"]] = 0.5
        return res
    b, _ = run_fake(tmp_path, monkeypatch, FakeR(alter=flip), extra=["--bootstrap-fits", "1"], em=em, out="r99")
    p = ArgumentParser()
    rb.add_arguments_resolutions(p)
    args = p.parse_args(["--run", f"97={a}", "--run", f"99={b}", "-o", str(tmp_path / "res")])
    assert rb.main_resolutions(args) == 0
    t = read(tmp_path / "res/multi_resolution_robustness.tsv")
    t = t.rename(columns=str)
    row = t[t["parent"] == "bin5"].iloc[0]                      # f05 and f15, f25 share bin5
    assert row["significant_at"] == "97" and row["resolution_stability"] == "resolution_dependent"
    assert row["n_features_97"] == 3 and row["signs_97"] == "+"
    assert set(t.loc[t["parent"] != "bin5", "resolution_stability"]) == {"not_significant"}
    manifest.verify(tmp_path / "res")


def test_resolution_table_stable_when_significant_everywhere_in_one_direction():
    conc = pd.DataFrame({"feature_id": ["x1"], "term": "g", "n_methods_significant": [2],
                         "methods_significant": ["linda,aldex2"], "sign_linda": [1.0], "sign_aldex2": [1.0],
                         "concordance": ["majority_significant_same_direction"]})
    used = pd.DataFrame({"feature_id": ["x1"], "parent_feature": [""]})
    t = rb.resolution_table({"97": (conc, used), "98": (conc, used)})
    assert t.loc[0, "parent"] == "x1" and t.loc[0, "resolution_stability"] == "stable"
    assert bool(t.loc[0, "consistent_direction"])
    neg = conc.assign(sign_linda=-1.0, sign_aldex2=-1.0)
    t = rb.resolution_table({"97": (conc, used), "98": (neg, used)})
    assert t.loc[0, "resolution_stability"] == "resolution_dependent" and not bool(t.loc[0, "consistent_direction"])


# ------------------------------------------------------------------------------------------------ unit-level evidence

def paired_meta(tmp_path) -> Path:
    """3 plants, each with 2 ctrl and 2 macho replicates (the OSD18 shape: condition within plant)."""
    meta = tmp_path / "meta_paired.tsv"
    plant = {s: f"P{(int(s[1:]) - 1) // 2 + 1}" for s in SAMPLES}          # A1,A2 / B1,B2 -> P1 ...
    pd.DataFrame({"sample": SAMPLES, "condition": ["ctrl"] * 6 + ["macho"] * 6,
                  "plant": [plant[s] for s in SAMPLES]}).to_csv(meta, sep="\t", index=False)
    return meta


def test_sign_flip_p_of_three_units_in_one_direction_is_the_attainable_minimum():
    p, p_min = rb.unit_exact_test(np.array([0.5, 1.0, 2.0]), paired=True)
    assert p == pytest.approx(0.25) and p_min == pytest.approx(0.25)
    p, _ = rb.unit_exact_test(np.array([0.5, -1.0, 2.0]), paired=True)
    assert p == pytest.approx(0.75)                       # 6 of the 8 sign patterns reach |sum| >= 1.5


def test_label_permutation_p_of_separated_unpaired_units():
    # 3 units per condition, completely separated: 2 of the C(6,3) = 20 labelings are as extreme (two-sided)
    p, p_min = rb.unit_exact_test(np.array([1.0, 1.2, 0.9, 3.0, 3.1, 2.8]), paired=False,
                                  labels=np.array([0, 0, 0, 1, 1, 1]))
    assert p == pytest.approx(0.1) and p_min == pytest.approx(0.1)


def test_unit_level_summary_with_three_plants_in_one_direction_gives_p_one_quarter(tmp_path, monkeypatch):
    em, feats, _ = em_folder(tmp_path)
    out, _ = run_fake(tmp_path, monkeypatch, em=(em, feats, paired_meta(tmp_path)),
                      extra=["--unit", "plant", "--formula", "condition + plant", "--prv-cuts", ""])
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "units_same_direction"] == "3/3"
    assert summ.loc[UP, "unit_exact_p"] == pytest.approx(0.25)
    assert summ.loc[UP, "unit_exact_p_min"] == pytest.approx(0.25)
    assert summ.loc[UP, "unit_effect_median"] > 0.5                        # ~log10(8) per plant
    assert summ.loc[UP, "conclusion"] == "high_confidence"                 # the recorded rule is unchanged
    ul = read(out / "unit_level.tsv")
    up = ul[(ul["feature_id"] == UP) & (ul["unit"] != "SUMMARY")]
    assert set(up["unit"]) == {"P1", "P2", "P3"} and (up["unit_effect"] > 0).all()
    assert set(ul["design"]) == {"paired"}
    assert "unit_level.tsv" in manifest.verify(out)["artifacts"]
    report = (out / "robustness_report.md").read_text()
    assert "## Unit-level evidence" in report and "descriptive" in report
    assert "minimum attainable exact p = 0.25" in report


def test_without_unit_the_unit_columns_are_not_assessed(tmp_path, monkeypatch):
    out, fake = run_fake(tmp_path, monkeypatch, extra=["--bootstrap-fits", "1", "--prv-cuts", ""])
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    for c in ("unit_effect_median", "units_same_direction", "unit_exact_p", "unit_exact_p_min", "rarefied_support",
              "share_direction_agrees", "share_change_lt_1.5x"):
        assert c in summ.columns, c
    assert summ["unit_exact_p"].isna().all() and (summ["rarefied_support"] == "not_assessed").all()
    assert not (out / "unit_level.tsv").exists() and not (out / "rarefied_stability.tsv").exists()
    assert not any(c["analysis"].startswith("rare_") for c in fake.calls)
    assert "## Unit-level evidence" in (out / "robustness_report.md").read_text()


# ------------------------------------------------------------------------------------------------ share / depth checks

def sealed_counts(tmp_path, table: pd.DataFrame, meta_df: pd.DataFrame | None = None) -> tuple[Path, Path, Path]:
    """A sealed count table (--counts), a sealed features table and a ctrl/macho metadata table (or meta_df)."""
    folder = tmp_path / "cnt"
    folder.mkdir()
    write_counts(table, folder / "counts.tsv")
    pd.DataFrame({"feature_id": table.index, "label": [f"taxon {f}" for f in table.index]}).to_csv(
        folder / "features.tsv", sep="\t", index=False)
    manifest.seal(folder, ["counts.tsv", "features.tsv"], {"step": "panel-quant"})
    meta = tmp_path / "meta.tsv"
    if meta_df is None:
        meta_df = pd.DataFrame({"sample": SAMPLES, "condition": ["ctrl"] * 6 + ["macho"] * 6})
    meta_df.to_csv(meta, sep="\t", index=False)
    return folder / "counts.tsv", folder / "features.tsv", meta


def run_counts(tmp_path, monkeypatch, table, fake=None, extra=(), meta_df=None, ref="ctrl"):
    counts, feats, meta = sealed_counts(tmp_path, table, meta_df)
    fake = fake or FakeR()
    monkeypatch.setattr(da, "find_rscript", lambda x: "Rscript")
    monkeypatch.setattr(rb.subprocess, "run", fake)
    args = parse(["--counts", str(counts), "--features", str(feats), "--metadata", str(meta), "--group",
                  "condition", *(["--reference-level", ref] if ref else []), "-o", str(tmp_path / "rob"),
                  "--prv-cuts", "", "--bootstrap-fits", "0", "--realization-fits", "0", *extra])
    assert rb.main_robustness(args) == 0
    return tmp_path / "rob", fake


def load_table() -> pd.DataFrame:
    """Every taxon has the same reads in both groups except 'load', which is 30x higher in macho: the shares of all
    the others fall ~3.6x in macho although their counts do not change."""
    rng = np.random.default_rng(3)
    rows = {f"t{i:02d}": rng.poisson(100, 12).astype(float) for i in range(1, 11)}
    rows["load"] = np.array([100.0] * 6 + [3000.0] * 6)
    df = pd.DataFrame(rows, index=SAMPLES).T
    df.index.name = "feature_id"
    return df


def test_da_call_up_while_the_share_falls_does_not_agree_with_the_share_direction(tmp_path, monkeypatch):
    def alter(method, analysis, res):             # a CLR-like artefact: t01 called up in every method
        if analysis == "primary":
            res.loc[res["feature_id"] == "t01", ["effect", "p", "q"]] = [1.17, 1e-4, 1e-4]
        return res
    out, _ = run_counts(tmp_path, monkeypatch, load_table(), FakeR(alter=alter))
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert str(summ.loc["t01", "share_direction_agrees"]) == "False"
    assert str(summ.loc["t01", "share_change_lt_1.5x"]) == "False"           # a ~3.6x fall, not a small change
    assert str(summ.loc["load", "share_direction_agrees"]) == "True"
    sc = read(out / "share_check.tsv").set_index("feature_id")
    assert sc.loc["t01", "share_log2fc"] < -1.5 and sc.loc["load", "share_log2fc"] > 1
    assert str(sc.loc["t01", "share_direction_agrees_linda"]) == "False"
    shares = read(out / "sample_shares.tsv").set_index("feature_id")
    assert np.allclose(shares.sum(axis=0), 1.0)
    report = (out / "robustness_report.md").read_text()
    section = report.split("## Share direction check", 1)[1].split("\n## ", 1)[0]
    assert "taxon t01" in section and "total load / depth" in section and "taxon load" not in section
    arts = manifest.verify(out)["artifacts"]
    assert "share_check.tsv" in arts and "sample_shares.tsv" in arts


def test_feature_subset_restricts_the_table_and_the_share_denominator(tmp_path, monkeypatch):
    subset = tmp_path / "bacteria.txt"
    subset.write_text("# bacteria only\n" + "\n".join(f"t{i:02d}" for i in range(1, 11)) + "\n\n")
    out, fake = run_counts(tmp_path, monkeypatch, load_table(), extra=["--feature-subset", str(subset)])
    prim = [c for c in fake.calls if c["analysis"] == "primary"]
    assert all("load" not in c["features"] and len(c["features"]) == 10 for c in prim)
    shares = read(out / "sample_shares.tsv").set_index("feature_id")
    assert "load" not in shares.index and np.allclose(shares.sum(axis=0), 1.0)
    sc = read(out / "share_check.tsv").set_index("feature_id")
    assert (sc["share_log2fc"].abs() < 0.6).all()          # without 'load' in the denominator nothing falls 3.6x
    rec = manifest.verify(out)
    assert any(k.endswith("bacteria.txt") for k in rec["inputs_sha256"])


def test_rarefied_fits_see_exactly_n_reads_per_sample_and_drop_shallow_samples(tmp_path, monkeypatch):
    em = em_folder(tmp_path)
    tot = np.floor(rb.read_counts(em[0] / "em_expected_counts.tsv").drop(RARE).sum(axis=0) + 0.5)
    shallow = tot.idxmin()
    depth = int(tot.drop(shallow).min())                  # the shallowest sample falls below the depth
    out, fake = run_fake(tmp_path, monkeypatch, em=em,
                         extra=["--rarefy-depth", str(depth), "--rarefy-seeds", "3", "--bootstrap-fits", "1",
                                "--prv-cuts", ""])
    rare = [c for c in fake.calls if c["analysis"].startswith("rare_")]
    assert {c["analysis"] for c in rare} == {"rare_001", "rare_002", "rare_003"}
    assert len(rare) == 3 * len(rb.METHODS)
    for c in rare:
        assert shallow not in c["samples"] and len(c["samples"]) == 11
        assert set(c["totals"].values()) == {float(depth)}, c["totals"]
    rs = read(out / "rarefied_stability.tsv")
    up = rs[rs["feature_id"] == UP].set_index("method")
    assert (up["rare_n"] == 3).all() and (up["rare_direction_stability"] == 1.0).all()
    assert (up["rare_significance_stability"] == 1.0).all()
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "rarefied_support"].startswith("ancombc2: sig 1.00, dir 1.00")
    rec = manifest.verify(out)
    assert "rarefied_stability.tsv" in rec["artifacts"]
    assert rec["rarefaction"]["depth"] == depth and rec["rarefaction"]["dropped_samples"] == [shallow]


def test_rarefaction_refuses_a_negative_depth(tmp_path, monkeypatch):
    with pytest.raises(rb.StepError, match="rarefy"):
        run_fake(tmp_path, monkeypatch, extra=["--rarefy-depth", "-5"])


# ------------------------------------------------------------------------------------------------ real R

def _rscript():
    r = os.environ.get("UNCLASSIFIED_META_RSCRIPT") or shutil.which("Rscript")
    return r if r and Path(r).exists() else None


def _has_packages(r) -> bool:
    expr = 'q(status = if (all(vapply(c("ANCOMBC", "ALDEx2", "MicrobiomeStat"), requireNamespace, logical(1), ' \
           'quietly = TRUE))) 0 else 1)'
    return subprocess.run([r, "-e", expr], capture_output=True).returncode == 0


@pytest.mark.skipif(not _rscript() or not _has_packages(_rscript()),
                    reason="Rscript with ANCOMBC, ALDEx2 and MicrobiomeStat not available")
def test_three_r_methods_on_synthetic_data(tmp_path):
    # kept small for time: R start-up alone is ~13 s here, so 18 fits (3 methods x primary, unique, 1 bootstrap,
    # 1 realization, leave-one-batch-out x 2) on 12 threads
    em, feats, meta = em_folder(tmp_path, n_boot=1, n_real=1)
    args = parse(["--em-uncertainty", str(em), "--features", str(feats), "--metadata", str(meta), "--group",
                  "condition", "--reference-level", "ctrl", "-o", str(tmp_path / "rob"), "--threads", "12",
                  "--bootstrap-fits", "1", "--realization-fits", "1", "--mc-samples", "16", "--prv-cuts", "",
                  "--unit", "batch", "--rscript", _rscript(), "--p-adjust", "BH"])
    assert rb.main_robustness(args) == 0
    out = tmp_path / "rob"
    st = read(out / "fit_status.tsv")
    assert len(st) == 18 and (st["status"] == "ok").all(), st[st["status"] != "ok"].to_string()
    prim = {m: read(out / f"fits/{m}__primary/results.tsv") for m in rb.METHODS}
    tested = {m: set(r["feature_id"]) for m, r in prim.items()}
    assert tested["ancombc2"] == tested["aldex2"] == tested["linda"] and RARE not in tested["linda"]
    for m, r in prim.items():
        assert set(r["term"]) == {"conditionmacho"}, m              # model.matrix column name in every method
        assert list(r.columns) == list(rb.STANDARD_COLUMNS)
        up = r.set_index("feature_id").loc[UP]
        assert up["effect"] > 1 and up["q"] < 0.05, (m, up.to_dict())    # macho vs ctrl: up in every method
    conc = read(out / "cross_method_concordance.tsv").set_index("feature_id")
    assert conc.loc[UP, "concordance"] == "all_significant_same_direction"
    assert {conc.loc[UP, f"sign_{m}"] for m in rb.METHODS} == {1.0}
    assert (conc.drop(UP)["n_methods_significant"] == 0).all()
    rho = [ln for ln in (out / "cross_method_concordance.tsv").read_text().splitlines() if "Spearman" in ln]
    assert len(rho) == 3 and all(float(ln.split(": ")[1].split()[0]) > 0.5 for ln in rho), rho
    stab = read(out / "differential_abundance_stability.tsv")
    up = stab[stab["feature_id"] == UP].set_index("method")
    assert (up["boot_direction_stability"] == 1).all() and (up["real_direction_stability"] == 1).all()
    assert "rounded" in (out / "fits/aldex2__primary/warnings.txt").read_text()
    # ALDEx2's interval uses the t reference of its lm tests (12 samples, 2 model columns: df 10), not the normal one
    ald = read(out / "fits/aldex2__primary/results.tsv").dropna(subset=["se"])
    half = ((ald["ci_high"] - ald["effect"]) / ald["se"]).to_numpy()
    assert np.allclose(half, 2.228139, atol=1e-4), half[:3]
    versions = manifest.verify(out)["versions"]
    assert "ALDEx2 1.42.0" in versions["R (aldex2)"] and "MicrobiomeStat 1.4" in versions["R (linda)"]


# ---------------------------------------------------------------- regressions from the code review of `integrate`

def test_group_terms_are_matched_by_model_matrix_column_not_by_name_prefix():
    levels = ["A", "B"]
    assert rb.is_group_term("gB", "g", levels)
    assert rb.is_group_term("batch2:gB", "g", levels)            # interaction with the group written second
    assert not rb.is_group_term("genderM", "g", levels)          # covariate whose name starts with the group name
    assert rb.is_group_term("dose", "dose", [])                  # numeric group: the column is its own name


def test_an_ancombc2_fit_that_could_not_test_a_feature_counts_as_not_tested():
    res = pd.DataFrame({"feature_id": ["untested", "zero_w", "ok"], "lfc_gB": [3.0, 0.0, 1.0],
                        "se_gB": [0.1, 0.5, 0.4], "W_gB": [30.0, 0.0, 2.5], "p_gB": [1.0, 1.0, 0.01],
                        "q_gB": [1.0, 1.0, 0.02]})
    out = rb.ancombc2_to_standard(res).set_index("feature_id")
    assert np.isnan(out.loc["untested", "effect"]) and np.isnan(out.loc["untested", "p"])
    assert out.loc["zero_w", "effect"] == 0.0 and out.loc["zero_w", "p"] == 1.0      # W = 0: a real p = 1
    assert out.loc["ok", "effect"] == 1.0 and "normal approximation" in out.loc["ok", "effect_definition"]


def test_mde_follows_alpha():
    assert rb.z_mde80(0.05) == pytest.approx(2.801585, rel=1e-6)
    assert rb.z_mde80(0.01) == pytest.approx(2.575829 + 0.841621, rel=1e-6)


def test_da_imputations_refuses_an_unsupported_p_adjust_before_unpublishing_anything(tmp_path, monkeypatch):
    def must_not_run(*a, **k):
        raise AssertionError("inputs were read before the --p-adjust check")
    monkeypatch.setattr(da, "verify_inputs", must_not_run)
    from unclassified_meta.cli import build_parser
    args = build_parser().parse_args(["da", "--counts", "c.tsv", "--features", "f.tsv", "--metadata", "m.tsv",
                                      "--group", "g", "--imputations", "--p-adjust", "hochberg",
                                      "-o", str(tmp_path / "da")])
    with pytest.raises(da.StepError, match="not available"):
        da.run_ancombc2(args)
    assert not (tmp_path / "da").exists()


# ------------------------------------------------------------------------------------------------ --taxa-table

def taxa_folder(tmp_path, n_imp=3, unique_share=None, seed=0, step="taxa-table --merge-panel") -> tuple[Path, Path]:
    """A sealed `taxa-table --merge-panel` folder (EM expected counts, unique counts, n_imp integer imputations)
    and a metadata table. unique_share: {feature: share of its EM count observed as unique reads} (default 0.9)."""
    rng = np.random.default_rng(seed)
    d = tmp_path / "taxa" / "merged"
    d.mkdir(parents=True)
    primary = synthetic(rng) * rng.uniform(0.97, 1.03, (30, 12))
    write_counts(primary, d / "counts.tsv")
    share = pd.Series(0.9, index=primary.index)
    for f, v in (unique_share or {}).items():
        share[f] = v
    write_counts(np.floor(primary.mul(share, axis=0)), d / "unique_counts.tsv", 0)
    pd.DataFrame({"feature_id": primary.index, "label": [f"taxon {f}" for f in primary.index],
                  "identity_class": "taxon", "source": "background"}).to_csv(d / "features.tsv", sep="\t",
                                                                               index=False)
    (d / "merge_summary.tsv").write_text("sample\n")
    (d / "reconciliation.tsv").write_text("sample\n")
    files = ["counts.tsv", "unique_counts.tsv", "features.tsv", "merge_summary.tsv", "reconciliation.tsv"]
    for i in range(1, n_imp + 1):
        write_counts((primary * rng.uniform(0.95, 1.05, primary.shape)).round(), d / f"imputations/counts_{i:03d}.tsv",
                     0)
        files.append(f"imputations/counts_{i:03d}.tsv")
    manifest.seal(d, files, {"step": step, "reads_scope": "unclassified", "imputations": n_imp})
    meta = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": SAMPLES, "condition": ["ctrl"] * 6 + ["macho"] * 6,
                  "plant": [f"p{i // 2}" for i in range(12)]}).to_csv(meta, sep="\t", index=False)
    return d, meta


def run_fake_taxa(tmp_path, monkeypatch, fake=None, extra=(), folder=None, out="rob_taxa"):
    tdir, meta = folder or taxa_folder(tmp_path)
    fake = fake or FakeR()
    monkeypatch.setattr(da, "find_rscript", lambda x: "Rscript")
    monkeypatch.setattr(rb.subprocess, "run", fake)
    args = parse(["--taxa-table", str(tdir), "--metadata", str(meta), "--group", "condition", "--reference-level",
                  "ctrl", "-o", str(tmp_path / out), "--threads", "3", "--prv-cuts", "", *extra])
    assert rb.main_robustness(args) == 0
    return tmp_path / out, fake


def test_taxa_table_folder_maps_counts_unique_and_imputations_to_the_analyses(tmp_path, monkeypatch):
    out, fake = run_fake_taxa(tmp_path, monkeypatch, extra=["--realization-fits", "3"])
    analyses = {c["analysis"] for c in fake.calls}
    assert {"primary", "unique", "real_001", "real_002", "real_003"} <= analyses
    assert not any(a.startswith("boot_") for a in analyses)
    used = pd.read_csv(out / "features.used.tsv", sep="\t", comment="#")
    assert used.loc[used["feature_id"] == UP, "label"].iloc[0] == f"taxon {UP}"     # features.tsv of the folder
    stab = read(out / "differential_abundance_stability.tsv")
    assert set(stab["real_n"]) == {3} and set(stab["boot_n"]) == {0}
    rec = manifest.verify(out)
    assert rec["taxa_table"]["imputations"] == 3 and rec["taxa_table"]["step"] == "taxa-table --merge-panel"
    assert "assignment_support.tsv" in rec["artifacts"]


def test_realization_stability_is_computed_from_the_imputations(tmp_path, monkeypatch):
    def alter(method, analysis, res):            # the second imputation reverses the change
        if analysis == "real_002":
            res.loc[res["feature_id"] == UP, "effect"] *= -1
        return res
    out, _ = run_fake_taxa(tmp_path, monkeypatch, FakeR(alter=alter), extra=["--realization-fits", "3"])
    stab = read(out / "differential_abundance_stability.tsv")
    up = stab[stab["feature_id"] == UP].set_index("method")
    assert up["real_direction_stability"].tolist() == pytest.approx([2 / 3] * 3)
    assert up["real_significance_stability"].tolist() == [1.0] * 3


def test_taxa_table_without_bootstraps_is_never_high_confidence_and_says_why(tmp_path, monkeypatch):
    out, _ = run_fake_taxa(tmp_path, monkeypatch, extra=["--realization-fits", "3"])
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "cross_method_agreement"] == "all_significant_same_direction"
    assert summ.loc[UP, "conclusion"] == "exploratory"
    assert "boot_direction_stability not assessed" in summ.loc[UP, "unmet_conditions"]
    assert summ.loc[UP, "abundance_stability"] == "not_assessed"
    report = (out / "robustness_report.md").read_text()
    assert "read-resampling bootstrap was not assessed" in report and "cannot reach high_confidence" in report


def test_assignment_confidence_from_unique_share_of_the_em_counts(tmp_path, monkeypatch):
    low = "f06"
    out, _ = run_fake_taxa(tmp_path, monkeypatch, folder=taxa_folder(tmp_path, unique_share={low: 0.3}),
                           extra=["--realization-fits", "1"])
    sup = rb._read_tsv(out / "assignment_support.tsv").set_index("feature_id")
    assert sup.loc[low, "unique_fraction"] == pytest.approx(0.3, abs=0.02)
    assert sup.loc[low, "assignment_confidence"] == "low"
    assert sup.loc[UP, "assignment_confidence"] == "moderate"        # no bootstrap CV: never high
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[low, "assignment_confidence"] == "low" and summ.loc[UP, "assignment_confidence"] == "moderate"


def test_taxa_table_and_em_uncertainty_are_mutually_exclusive(capsys):
    with pytest.raises(SystemExit):
        parse(["--taxa-table", "t", "--em-uncertainty", "e", "--metadata", "m", "--group", "g"])
    assert "not allowed with" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        parse(["--taxa-table", "t", "--counts", "c", "--metadata", "m", "--group", "g"])


def test_taxa_table_takes_its_features_from_the_folder(tmp_path):
    tdir, meta = taxa_folder(tmp_path)
    args = parse(["--taxa-table", str(tdir), "--features", str(tdir / "features.tsv"), "--metadata", str(meta),
                  "--group", "condition"])
    with pytest.raises(rb.StepError, match="--features"):
        rb.collect_inputs(args)
    args = parse(["--counts", str(tdir / "counts.tsv"), "--metadata", str(meta), "--group", "condition"])
    with pytest.raises(rb.StepError, match="--features"):
        rb.collect_inputs(args)


def test_refuses_a_folder_that_is_not_a_taxa_table(tmp_path, monkeypatch):
    folder = taxa_folder(tmp_path, step="em-uncertainty")
    with pytest.raises(rb.StepError, match="not a taxa-table folder"):
        run_fake_taxa(tmp_path, monkeypatch, folder=folder)


def test_refuses_a_tampered_taxa_table_file(tmp_path, monkeypatch):
    folder = taxa_folder(tmp_path)
    with open(folder[0] / "imputations/counts_002.tsv", "a") as fo:
        fo.write("f99\t" + "\t".join(["1"] * 12) + "\n")
    with pytest.raises(manifest.ManifestError, match="changed after"):
        run_fake_taxa(tmp_path, monkeypatch, folder=folder)
    assert not (tmp_path / "rob_taxa" / "robustness_summary.tsv").exists()


# ---------------------------------------------------------------- issues #1 #2 #3 #6 #8 #10 (review of `integrate`)

def three_groups(labels) -> pd.DataFrame:
    """Four samples per label, in SAMPLES order."""
    return pd.DataFrame({"sample": SAMPLES, "condition": [labels[i // 4] for i in range(12)]})


# #1 reference level -----------------------------------------------------------------------------------------

def test_numeric_group_labels_take_the_numerically_smallest_level_as_reference():
    ref, others = rb.resolve_reference(["10", "2", "3", "2", "10", "3"])
    assert ref == "2" and others == ["3", "10"]


def test_mixed_case_text_labels_without_reference_level_ask_for_one():
    # C collation puts 'Treated' first, en_US puts 'beta' first: Python cannot know R's choice
    with pytest.raises(rb.StepError, match="--reference-level"):
        rb.resolve_reference(["control", "Treated", "beta"])


def test_mixed_case_text_labels_with_reference_level_use_it():
    ref, others = rb.resolve_reference(["control", "Treated", "beta"], "beta")
    assert ref == "beta" and set(others) == {"control", "Treated"}


def test_lowercase_text_labels_resolve_without_reference_level():
    assert rb.resolve_reference(["macho", "healthy", "macho"]) == ("healthy", ["macho"])


def test_numeric_labels_that_r_rewrites_are_refused():
    with pytest.raises(rb.StepError, match="reads the group column as numbers"):
        rb.resolve_reference(["01", "02", "03"], "01")


def test_unknown_reference_level_is_refused():
    with pytest.raises(rb.StepError, match="not a level"):
        rb.resolve_reference(["ctrl", "macho"], "control")


def test_numeric_labels_pin_one_reference_for_every_fit_and_the_unit_share_checks(tmp_path, monkeypatch):
    out, fake = run_counts(tmp_path, monkeypatch, load_table(), meta_df=three_groups(["2", "3", "10"]), ref=None)
    assert {c["cmd"][c["cmd"].index("--reference-level") + 1] for c in fake.calls} == {"2"}
    terms_fit = set(read(out / "fits/linda__primary/results.tsv")["term"])
    assert terms_fit == {"condition3", "condition10"}
    sc = read(out / "share_check.tsv")
    assert set(sc["term"]) == terms_fit
    assert manifest.verify(out)["reference_level"] == "2"
    summ = read(out / "robustness_summary.tsv")
    assert summ["share_direction_agrees"].notna().any()


def test_mixed_case_labels_without_reference_level_are_refused_before_fitting(tmp_path, monkeypatch):
    with pytest.raises(rb.StepError, match="--reference-level"):
        run_counts(tmp_path, monkeypatch, load_table(), meta_df=three_groups(["control", "Treated", "beta"]),
                   ref=None)


def test_mixed_case_labels_with_reference_level_fit_one_contrast(tmp_path, monkeypatch):
    out, fake = run_counts(tmp_path, monkeypatch, load_table(), meta_df=three_groups(["control", "Treated", "beta"]),
                           ref="beta")
    assert {c["cmd"][c["cmd"].index("--reference-level") + 1] for c in fake.calls} == {"beta"}
    assert set(read(out / "share_check.tsv")["term"]) == {"conditioncontrol", "conditionTreated"}


def test_a_level_term_missing_from_the_primary_results_is_refused(tmp_path, monkeypatch):
    def alter(method, analysis, res):            # the fit names the contrast differently from Python
        res["term"] = res["term"].str.replace("conditionmacho", "conditionMACHO")
        return res
    with pytest.raises(rb.StepError, match="conditionmacho"):
        run_counts(tmp_path, monkeypatch, load_table(), FakeR(alter=alter))


@pytest.mark.skipif(not _rscript(), reason="Rscript not available")
def test_python_reference_matches_r_factor_order_for_numeric_labels(tmp_path):
    meta = tmp_path / "m.tsv"
    three_groups(["10", "2", "3"]).to_csv(meta, sep="\t", index=False)
    expr = (f"m <- read.delim('{meta}', check.names = FALSE, stringsAsFactors = FALSE, "
            "colClasses = c(sample = 'character'), na.strings = character(0)); cat(levels(factor(m$condition))[1])")
    r_ref = subprocess.run([_rscript(), "-e", expr], capture_output=True, text=True).stdout.strip()
    assert rb.resolve_reference(three_groups(["10", "2", "3"])["condition"])[0] == r_ref == "2"


# #2 rarefaction ---------------------------------------------------------------------------------------------

def test_integerization_preserves_each_sample_total():
    t = pd.DataFrame({"s1": [0.5, 0.5, 0.5, 0.5], "s2": [1.3, 2.4, 0.3, 7.0], "s3": [3.0, 0.0, 1.0, 2.0]},
                     index=list("abcd"))
    out = rb.integerize_counts(t, seed=1)
    assert (out == np.floor(out)).all().all()
    assert out.sum().tolist() == [2.0, 11.0, 6.0]
    assert (out["s3"] == t["s3"]).all()                                   # integer counts unchanged
    assert out["s2"].tolist() == [1.0, 3.0, 0.0, 7.0]                     # largest fractional part gets the read
    assert out.equals(rb.integerize_counts(t, seed=1))                    # seeded


def test_fractional_counts_at_the_depth_keep_the_sample(tmp_path, monkeypatch):
    table = load_table()
    table["A1"] = 0.0
    table.loc[["t01", "t02", "t03", "t04"], "A1"] = 0.5          # two reads in all, cell-wise rounding gives zero
    out, fake = run_counts(tmp_path, monkeypatch, table, extra=["--rarefy-depth", "2", "--rarefy-seeds", "2"])
    rare = [c for c in fake.calls if c["analysis"].startswith("rare_")]
    assert rare and all("A1" in c["samples"] and c["totals"]["A1"] == 2.0 for c in rare)
    assert manifest.verify(out)["rarefaction"]["dropped_samples"] == []


def shallow(table: pd.DataFrame, samples) -> pd.DataFrame:
    t = table.copy()
    t[list(samples)] = np.floor(t[list(samples)] / 50)
    return t


def test_reference_group_lost_to_rarefaction_leaves_the_rarefied_check_not_assessed(tmp_path, monkeypatch):
    meta = three_groups(["ctrl", "mid", "macho"])
    ctrl = list(meta["sample"][meta["condition"] == "ctrl"])
    out, fake = run_counts(tmp_path, monkeypatch, shallow(load_table(), ctrl), meta_df=meta,
                           extra=["--rarefy-depth", "500", "--rarefy-seeds", "2"])
    assert not any(c["analysis"].startswith("rare_") for c in fake.calls)       # no C-vs-B contrast fitted
    summ = read(out / "robustness_summary.tsv")
    assert summ["rarefied_support"].str.startswith("not_assessed").all()
    assert "reference level ctrl" in summ["rarefied_support"].iloc[0]
    rs = read(out / "rarefied_stability.tsv")
    assert rs["rare_direction_stability"].isna().all() and rs["rare_significance_stability"].isna().all()


def test_tested_level_lost_to_rarefaction_is_not_assessed_for_its_term_only(tmp_path, monkeypatch):
    meta = three_groups(["ctrl", "mid", "macho"])
    mid = list(meta["sample"][meta["condition"] == "mid"])
    out, fake = run_counts(tmp_path, monkeypatch, shallow(load_table(), mid), meta_df=meta,
                           extra=["--rarefy-depth", "500", "--rarefy-seeds", "2"])
    rare = [c for c in fake.calls if c["analysis"].startswith("rare_")]
    assert rare and all(not set(mid) & set(c["samples"]) for c in rare)
    assert {c["cmd"][c["cmd"].index("--reference-level") + 1] for c in rare} == {"ctrl"}
    rs = read(out / "rarefied_stability.tsv")
    assert rs.loc[rs["term"] == "conditionmid", "rare_direction_stability"].isna().all()
    load = rs[(rs["term"] == "conditionmacho") & (rs["feature_id"] == "load")]
    assert (load["rare_direction_stability"] == 1.0).all()
    summ = read(out / "robustness_summary.tsv")
    assert summ.loc[summ["term"] == "conditionmid", "rarefied_support"].str.contains("level mid").all()


# #3 leave-one-out ---------------------------------------------------------------------------------------------

def test_unit_holding_every_nonzero_count_of_a_group_drives_the_call():
    # significant with 3 units; leaving P1 or P2 out gives no effect, but only P1 held the group's reads; P3 agrees
    prim = pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [-6.0], "se": [0.5], "q": [1e-6]})
    loo = [(u, pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [np.nan if u != "P3" else -5.0],
                             "q": [np.nan if u != "P3" else 1e-4]})) for u in ("P1", "P2", "P3")]
    idx = pd.MultiIndex.from_tuples([("a", "g")], names=["feature_id", "term"])
    zero = {"P1": pd.Series([True], index=idx), "P2": pd.Series([False], index=idx),
            "P3": pd.Series([False], index=idx)}
    out = rb.replicate_rows("ancombc2", prim, loo, 0.05, {}, zero_group=zero)
    s = out.query("left_out == 'SUMMARY'").iloc[0]
    assert bool(s["single_sample_driven"]) and s["drivers"] == "P1"
    assert s["loo_zero_group"] == "P1" and s["loo_untestable"] == "P2" and s["loo_n_untestable"] == 1
    assert s["loo_direction_stability"] == pytest.approx(0.5)            # P1 counts as not same direction
    row = out.query("left_out == 'P1'").iloc[0]
    assert row["same_direction"] is False and row["significant"] is False


def test_fewer_than_half_testable_leave_one_out_fits_leave_stability_not_assessed():
    prim = pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [2.0], "se": [0.5], "q": [0.001]})
    loo = [(u, pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [1.8 if u == "P4" else np.nan],
                             "q": [0.01 if u == "P4" else np.nan]})) for u in ("P1", "P2", "P3", "P4")]
    s = rb.replicate_rows("ancombc2", prim, loo, 0.05, {}).query("left_out == 'SUMMARY'").iloc[0]
    assert np.isnan(s["loo_direction_stability"]) and np.isnan(s["loo_significance_stability"])
    assert s["loo_n_untestable"] == 3


def test_effect_without_q_is_not_significance_evidence_nor_a_driver():
    prim = pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [2.0], "se": [0.5], "q": [0.001]})
    loo = [("S1", pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [1.9], "q": [np.nan]})),
           ("S2", pd.DataFrame({"feature_id": ["a"], "term": "g", "effect": [1.7], "q": [0.01]}))]
    out = rb.replicate_rows("linda", prim, loo, 0.05, {})
    s = out.query("left_out == 'SUMMARY'").iloc[0]
    assert not bool(s["single_sample_driven"]) and s["drivers"] == ""
    assert s["loo_direction_stability"] == 1.0 and s["loo_significance_stability"] == 1.0   # 1 of 1 with a q
    row = out.query("left_out == 'S1'").iloc[0]
    assert pd.isna(row["significant"]) and row["same_direction"] is True


def test_zero_group_after_leaving_out_a_unit():
    counts = pd.DataFrame({"A1": [5.0, 1.0], "A2": [0.0, 1.0], "B1": [3.0, 0.0], "B2": [4.0, 2.0]}, index=["a", "b"])
    groups = pd.Series({"A1": "ctrl", "A2": "ctrl", "B1": "macho", "B2": "macho"})
    z = rb.zero_group_after_leaving_out(counts, groups, "ctrl", {"gmacho": "macho"}, ["A1"])
    assert bool(z[("a", "gmacho")]) and not bool(z[("b", "gmacho")])
    z = rb.zero_group_after_leaving_out(counts, groups, "ctrl", {"gmacho": "macho"}, ["B2"])
    assert not bool(z[("a", "gmacho")]) and bool(z[("b", "gmacho")])      # b's macho reads are all in B2


def test_pipeline_counts_a_unit_carrying_one_group_as_driver(tmp_path, monkeypatch):
    table = load_table()
    table.loc["t01"] = [40.0, 30.0, 0, 0, 0, 0] + [400.0] * 6       # ctrl reads of t01 only in plant P1 (A1, A2)
    def alter(method, analysis, res):            # ANCOM-BC2-like: no effect when the ctrl group is all zero
        if analysis == "loo_P1":
            res.loc[res["feature_id"] == "t01", ["effect", "q", "p"]] = np.nan
        return res
    meta = pd.read_csv(paired_meta(tmp_path), sep="\t")
    out, _ = run_counts(tmp_path, monkeypatch, table, FakeR(alter=alter), meta_df=meta,
                        extra=["--unit", "plant"])
    rep = read(out / "replicate_sensitivity.tsv")
    s = rep[(rep["left_out"] == "SUMMARY") & (rep["feature_id"] == "t01")].set_index("method")
    assert s["single_sample_driven"].astype(str).eq("True").all() and (s["drivers"] == "P1").all()
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert str(summ.loc["t01", "replicate_consistency"]) == "False"
    assert "loo_n_untestable" in summ.columns
    raw = pd.read_csv(out / "replicate_sensitivity.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
    loo_rows = raw[raw["left_out"] != "SUMMARY"]
    assert set(loo_rows["same_direction"]) <= {"True", "False", "NA"}
    assert set(loo_rows["significant"]) <= {"True", "False", "NA"}


# #6 unit / share checks -----------------------------------------------------------------------------------------

def test_unit_and_share_checks_use_the_fitted_cohort(tmp_path, monkeypatch):
    table = load_table()
    table.loc["t01", "B1"] = 50000.0                     # B1 is dropped by the fit (blank batch) and must not count
    meta = pd.DataFrame({"sample": SAMPLES, "condition": ["ctrl"] * 6 + ["macho"] * 6,
                         "batch": ["b1", "b2"] * 3 + ["", "b2", "b1", "b2", "b1", "b2"]})
    out, _ = run_counts(tmp_path, monkeypatch, table, meta_df=meta, extra=["--formula", "condition + batch"])
    rec = manifest.verify(out)
    assert "B1" not in rec["fitted_samples"] and len(rec["fitted_samples"]) == 11
    cohort = [s for s in SAMPLES if s != "B1"]
    share = table[cohort] / table[cohort].sum()
    sc = read(out / "share_check.tsv").set_index("feature_id")
    macho = [s for s in cohort if s.startswith("B")]
    assert sc.loc["t01", "mean_share_level"] == pytest.approx(share.loc["t01", macho].mean(), rel=1e-5)
    assert "B1" in (out / "share_check.tsv").read_text().split("feature_id")[0]       # header names the left-out


def test_paired_unit_t_uses_the_finite_pairs_only():
    samples = ["c1", "m1", "c2", "m2", "c3", "m3"]
    counts = pd.DataFrame({"c1": [10.0, 90], "m1": [30.0, 70], "c2": [10.0, 90], "m2": [40.0, 60],
                           "c3": [10.0, 90], "m3": [0.0, 0]}, index=["x", "y"])
    meta = pd.DataFrame({"sample": samples, "condition": ["ctrl", "macho"] * 3, "plant": ["P1", "P1", "P2", "P2",
                                                                                        "P3", "P3"]})
    long, _ = rb.unit_level(counts, ["x", "y"], meta, "condition", "plant", "ctrl", ["macho"], {})
    s = long[(long["unit"] == "SUMMARY") & (long["feature_id"] == "x")].iloc[0]
    d = np.log10(np.array([0.3, 0.4]) * 1e6 + 1) - np.log10(0.1 * 1e6 + 1)
    assert s["n_units"] == 2 and s["unit_t_df"] == 1 and s["units_same_direction"] == "2/2"
    assert s["unit_t"] == pytest.approx(d.mean() / (d.std(ddof=1) / np.sqrt(2)))
    assert s["unit_exact_p_min"] == pytest.approx(0.5)                    # 2 / 2^2 with two finite pairs


def test_many_units_switch_to_monte_carlo_and_report_its_resolution():
    p, p_min, kind = rb.unit_exact_test_detail(np.linspace(0.1, 1.7, 17), paired=True)
    assert kind == "monte_carlo" and p_min == pytest.approx(1 / (rb.EXACT_MC_DRAWS + 1))
    assert p == pytest.approx(1 / (rb.EXACT_MC_DRAWS + 1))
    assert rb.unit_exact_test_detail(np.array([0.5, 1.0, 2.0]), paired=True)[2] == "exact"


def test_unit_level_labels_the_monte_carlo_branch():
    n = 17
    samples = [f"{c}{i}" for i in range(n) for c in ("c", "m")]
    counts = pd.DataFrame({s: [10.0 if s[0] == "c" else 20.0 + int(s[1:]), 100.0] for s in samples},
                          index=["x", "y"])
    meta = pd.DataFrame({"sample": samples, "condition": ["ctrl", "macho"] * n,
                         "plant": [f"P{i}" for i in range(n) for _ in range(2)]})
    long, info = rb.unit_level(counts, ["x", "y"], meta, "condition", "plant", "ctrl", ["macho"], {})
    s = long[(long["unit"] == "SUMMARY") & (long["feature_id"] == "x")].iloc[0]
    assert s["unit_p_method"] == "monte_carlo" and "Monte Carlo" in s["exact_test"]
    assert s["unit_exact_p_min"] == pytest.approx(1 / (rb.EXACT_MC_DRAWS + 1))


# #8 feature subset ----------------------------------------------------------------------------------------------

def test_tampered_feature_subset_in_a_sealed_folder_is_refused(tmp_path, monkeypatch):
    folder = tmp_path / "subsets"
    folder.mkdir()
    (folder / "bacteria.txt").write_text("\n".join(f"t{i:02d}" for i in range(1, 11)) + "\n")
    manifest.seal(folder, ["bacteria.txt"], {"step": "taxa-table"})
    with open(folder / "bacteria.txt", "a") as fo:
        fo.write("load\n")
    with pytest.raises(manifest.ManifestError):
        run_counts(tmp_path, monkeypatch, load_table(), extra=["--feature-subset", str(folder / "bacteria.txt")])
    assert not (tmp_path / "rob" / "robustness_summary.tsv").exists()


def test_feature_subset_in_a_sealed_folder_is_accepted_when_unchanged(tmp_path, monkeypatch):
    folder = tmp_path / "subsets"
    folder.mkdir()
    (folder / "bacteria.txt").write_text("\n".join(f"t{i:02d}" for i in range(1, 11)) + "\n")
    manifest.seal(folder, ["bacteria.txt"], {"step": "taxa-table"})
    out, _ = run_counts(tmp_path, monkeypatch, load_table(), extra=["--feature-subset", str(folder / "bacteria.txt")])
    assert any(k.endswith("bacteria.txt") for k in manifest.verify(out)["inputs_sha256"])


# #10 bootstrap message ----------------------------------------------------------------------------------------

def test_taxa_table_default_bootstrap_fits_does_not_warn(tmp_path, monkeypatch, caplog):
    caplog.set_level("INFO", logger="unclassified_meta")
    run_fake_taxa(tmp_path, monkeypatch, extra=["--realization-fits", "1"])
    msgs = [r for r in caplog.records if "no read-bootstrap tables" in r.getMessage()]
    assert msgs and all(r.levelname == "INFO" for r in msgs)


def test_taxa_table_explicit_bootstrap_fits_warns(tmp_path, monkeypatch, caplog):
    caplog.set_level("INFO", logger="unclassified_meta")
    run_fake_taxa(tmp_path, monkeypatch, extra=["--realization-fits", "1", "--bootstrap-fits", "5"])
    assert any(r.levelname == "WARNING" and "no read-bootstrap tables" in r.getMessage() for r in caplog.records)


# #10 remaining coverage -------------------------------------------------------------------------------------

def test_taxa_table_with_feature_subset_and_rarefy_depth(tmp_path, monkeypatch):
    tdir, meta = taxa_folder(tmp_path)
    sub = tmp_path / "subset.txt"
    keep = [f"f{i:02d}" for i in range(1, 16)]
    sub.write_text("\n".join(keep) + "\n")
    out, fake = run_fake_taxa(tmp_path, monkeypatch, folder=(tdir, meta),
                              extra=["--feature-subset", str(sub), "--rarefy-depth", "200", "--rarefy-seeds", "3"])
    assert all(set(c["features"]) <= set(keep) for c in fake.calls)
    rare_calls = [c for c in fake.calls if c["analysis"] == "rare_001"]
    assert rare_calls and all(v == pytest.approx(200.0) for v in rare_calls[0]["totals"].values())
    rs = read(out / "rarefied_stability.tsv")
    up = rs[rs["feature_id"] == UP]
    assert set(up["rare_n"]) == {3} and (up["rare_direction_stability"] == 1.0).all()
    assert (up["rare_significance_stability"] == 1.0).all()


def test_unpaired_mixed_designs_and_unequal_unit_p_min(tmp_path, monkeypatch):
    # Unpaired unequal groups: 2 ctrl units x 3 macho units -> C(5, 2) = 10 -> min p = 0.1
    unpaired_meta = pd.DataFrame({
        "sample": SAMPLES,
        "condition": ["ctrl"] * 6 + ["macho"] * 6,
        "unit": ["c1"] * 3 + ["c2"] * 3 + ["m1"] * 2 + ["m2"] * 2 + ["m3"] * 2,
    })
    (tmp_path / "unpaired").mkdir()
    out_u, _ = run_counts(tmp_path / "unpaired", monkeypatch, synthetic(np.random.default_rng(1)),
                          extra=["--unit", "unit"], meta_df=unpaired_meta)
    ul = pd.read_csv(out_u / "unit_level.tsv", sep="\t", comment="#")
    usum = ul[(ul["unit"] == "SUMMARY") & (ul["feature_id"] == UP)].iloc[0]
    assert usum["design"] == "unpaired" and int(usum["n_units"]) == 5
    assert usum["unit_exact_p_min"] == pytest.approx(0.1)
    assert manifest.verify(out_u)["unit_level"]["conditionmacho"]["design"] == "unpaired"
    summ = read(out_u / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "unit_exact_p_min"] == pytest.approx(0.1)

    # Mixed design: u1 contains both conditions while others contain one
    mixed_meta = pd.DataFrame({
        "sample": SAMPLES,
        "condition": ["ctrl"] * 6 + ["macho"] * 6,
        "unit": ["u1", "c1", "c1", "c2", "c2", "c3", "u1", "m1", "m1", "m2", "m2", "m3"],
    })
    (tmp_path / "mixed").mkdir()
    out_m, _ = run_counts(tmp_path / "mixed", monkeypatch, synthetic(np.random.default_rng(1)),
                          extra=["--unit", "unit"], meta_df=mixed_meta)
    assert manifest.verify(out_m)["unit_level"]["conditionmacho"]["design"] == "mixed"
    msumm = read(out_m / "robustness_summary.tsv").set_index("feature_id")
    assert pd.isna(msumm.loc[UP, "unit_exact_p"]) and pd.isna(msumm.loc[UP, "unit_exact_p_min"])
    assert not (out_m / "unit_level.tsv").exists()


def test_partially_untestable_leave_one_out_majority_vs_minority(tmp_path, monkeypatch):
    na_minority = {"loo_A1", "loo_A2"}                                        # 2 of 12 NA (>= half testable)
    na_majority = {f"loo_A{i}" for i in range(1, 7)} | {"loo_B1"}             # 7 of 12 NA (< half testable)

    def alter(method, analysis, res):
        if analysis in na_minority:
            res.loc[res["feature_id"] == UP, ["effect", "p", "q"]] = np.nan
        if analysis in na_majority:
            res.loc[res["feature_id"] == "f04", ["effect", "p", "q"]] = np.nan
        return res

    out, _ = run_counts(tmp_path, monkeypatch, synthetic(np.random.default_rng(2)), FakeR(alter=alter))
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    rep = read(out / "replicate_sensitivity.tsv")
    rep_sum = rep[rep["left_out"] == "SUMMARY"]
    assert int(summ.loc[UP, "loo_n_untestable"]) == 2
    assert rep_sum[rep_sum["feature_id"] == UP]["loo_direction_stability"].notna().all()
    assert bool(summ.loc[UP, "replicate_consistency"]) is True
    assert int(summ.loc["f04", "loo_n_untestable"]) == 7
    assert rep_sum[rep_sum["feature_id"] == "f04"]["loo_direction_stability"].isna().all()
    assert bool(summ.loc["f04", "replicate_consistency"]) is False


def test_resolve_reference_matches_real_r_logical_and_locale_ordering(tmp_path):
    rscript = da.find_rscript(None)

    def r_levels(vals: list[str]) -> list[str]:
        tsv = tmp_path / "col.tsv"
        pd.DataFrame({"grp": vals}).to_csv(tsv, sep="\t", index=False)
        code = f'd <- read.delim("{tsv}"); cat(levels(factor(d$grp)), sep="\\n")'
        p = subprocess.run([rscript, "-e", code], capture_output=True, text=True, check=True)
        return [line for line in p.stdout.splitlines() if line]

    assert rb.resolve_reference(["TRUE", "FALSE"]) == ("FALSE", ["TRUE"])
    assert r_levels(["TRUE", "FALSE"]) == ["FALSE", "TRUE"]
    with pytest.raises(da.StepError, match="logical TRUE / FALSE"):
        rb.resolve_reference(["T", "F"])
    with pytest.raises(da.StepError, match="locale's collation"):
        rb.resolve_reference(["ctrl", "Treat"])
    assert rb.resolve_reference(["ctrl", "Treat"], reference_level="Treat") == ("Treat", ["ctrl"])
    assert rb.resolve_reference(["10", "2"]) == ("2", ["10"])
    assert r_levels(["10", "2"]) == ["2", "10"]

