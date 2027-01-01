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
        if cmd[1] == "-e" or "--supports-batch" in cmd:
            return subprocess.CompletedProcess(cmd, 1 if "--supports-batch" in cmd else 0, "", "")
        arg = lambda k: cmd[cmd.index(k) + 1] if k in cmd else None
        method = Path(cmd[1]).stem
        out = Path(arg("--outdir"))
        counts = pd.read_csv(arg("--counts"), sep="\t", dtype={"feature_id": str}).set_index("feature_id")
        meta = pd.read_csv(arg("--metadata"), sep="\t", dtype=str)
        call = {"method": method, "analysis": out.name.split("__", 1)[1], "features": list(counts.index),
                "samples": list(meta["sample"]), "cmd": cmd, "totals": counts.sum(axis=0).to_dict()}
        if method == "maaslin3":
            call["zero_threshold"] = arg("--zero-threshold") or "0"
        self.calls.append(call)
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
            if method == "maaslin3":
                all_res = res.rename(columns={"feature_id": "feature", "effect": "coef", "se": "stderr",
                                              "p": "pval_individual", "q": "qval_individual"}).copy()
                all_res["model"] = "abundance"
                prev = all_res.copy()
                prev["model"] = "prevalence"
                prev["coef"] = 0.0
                prev["pval_individual"] = 0.8
                prev["qval_individual"] = 0.8
                pd.concat([all_res, prev], ignore_index=True).to_csv(out / "maaslin3_all_results.tsv", sep="\t",
                                                                      index=False)
        (out / "session_info.txt").write_text("R version 4.5.1\nother attached packages: ANCOMBC_2.14.0 "
                                              "ALDEx2_1.42.0 MicrobiomeStat_1.2 maaslin3_1.5.8\n")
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
    ({"a": 1, "b": 1, "c": 1, "d": 1}, {"a", "b", "c", "d"}, 4, "all_significant_same_direction"),
    ({"a": 1, "b": 1, "c": 1, "d": -1}, {"a", "b", "c"}, 4, "majority_significant_same_direction"),
    ({"a": 1, "b": 1, "c": -1, "d": -1}, {"a", "b"}, 4, "partial_significant_same_direction"),
    ({"a": 1, "b": -1, "c": 1, "d": 1}, {"a", "b"}, 4, "conflicting_direction"),
    ({"a": 1, "b": 1, "c": 1, "d": 1}, {"a"}, 4, "single_method"),
    ({"a": 1, "b": 1, "c": 1, "d": 1}, set(), 4, "none"),
    ({"a": 1, "b": 1, "c": 1, "d": 1, "e": 1}, {"a", "b"}, 5, "partial_significant_same_direction"),
    ({"a": 1, "b": 1, "c": 1, "d": 1, "e": 1}, {"a", "b", "c"}, 5, "majority_significant_same_direction"),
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
    c_uz, why_uz = rb.conclude(three, stab, "high", "stable", True, unique_zero_in_group=True, em_only_groups="ctrl")
    assert c_uz == "exploratory" and "unique_zero_in_group (ctrl)" in "; ".join(why_uz)
    c_sz, why_sz = rb.conclude(three, stab, "high", "stable", True, ancombc2_structural_zero=True)
    assert c_sz == "exploratory" and "structural_zero:" in "; ".join(why_sz)
    assert rb.conclude({}, stab, "high", "stable", True, unique_zero_in_group=True, em_only_groups="ctrl")[0] == "not_significant"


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
    """3 units, each with 2 ctrl and 2 treated replicates (paired condition within unit)."""
    meta = tmp_path / "meta_paired.tsv"
    plant = {s: f"P{(int(s[1:]) - 1) // 2 + 1}" for s in SAMPLES}          # A1,A2 / B1,B2 -> P1 ...
    pd.DataFrame({"sample": SAMPLES, "condition": ["ctrl"] * 6 + ["macho"] * 6,
                  "plant": [plant[s] for s in SAMPLES]}).to_csv(meta, sep="\t", index=False)
    return meta


def test_sign_flip_p_of_three_units_in_one_direction_is_the_attainable_minimum():
    p, p_min, _ = rb.unit_exact_test_detail(np.array([0.5, 1.0, 2.0]), paired=True)
    assert p == pytest.approx(0.25) and p_min == pytest.approx(0.25)
    p, _, _ = rb.unit_exact_test_detail(np.array([0.5, -1.0, 2.0]), paired=True)
    assert p == pytest.approx(0.75)                       # 6 of the 8 sign patterns reach |sum| >= 1.5


def test_label_permutation_p_of_separated_unpaired_units():
    # 3 units per condition, completely separated: 2 of the C(6,3) = 20 labelings are as extreme (two-sided)
    p, p_min, _ = rb.unit_exact_test_detail(np.array([1.0, 1.2, 0.9, 3.0, 3.1, 2.8]), paired=False,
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


def test_three_r_methods_on_synthetic_data(tmp_path, rscript_three_methods):
    # kept small for time: R start-up alone is ~13 s here, so 18 fits (3 methods x primary, unique, 1 bootstrap,
    # 1 realization, leave-one-batch-out x 2) on 12 threads
    em, feats, meta = em_folder(tmp_path, n_boot=1, n_real=1)
    args = parse(["--em-uncertainty", str(em), "--features", str(feats), "--metadata", str(meta), "--group",
                  "condition", "--reference-level", "ctrl", "-o", str(tmp_path / "rob"), "--threads", "12",
                  "--bootstrap-fits", "1", "--realization-fits", "1", "--mc-samples", "16", "--prv-cuts", "",
                  "--unit", "batch", "--rscript", rscript_three_methods, "--p-adjust", "BH"])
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
    assert up["real_significance_stability"].tolist() == pytest.approx([2 / 3] * 3)   # reversed call is not support (#124)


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


@pytest.mark.skipif(not _rscript(), reason="Rscript not available for R factor reference check")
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


def test_unique_zero_in_group_demotes_em_only_call_from_high_confidence(tmp_path, monkeypatch):
    em, feats, meta = em_folder(tmp_path, n_boot=3, n_real=3)
    old_rec = manifest.verify(em)
    prim = rb.read_counts(em / "em_expected_counts.tsv")
    uniq = rb.read_counts(em / "unique_counts.tsv")
    ctrl = [s for s in SAMPLES if s.startswith("A")]
    macho = [s for s in SAMPLES if s.startswith("B")]

    # f06: zero unique reads in ctrl, but EM assigns 0.33 to A1 (overall unique_fraction stays > 0.99 => high conf)
    uniq.loc["f06", ctrl] = 0.0
    uniq.loc["f06", macho] = 200.0
    prim.loc["f06", ctrl] = 0.0
    prim.loc["f06", "A1"] = 0.33
    prim.loc["f06", macho] = 200.0

    # f07: pure structural zero in ctrl (unique == 0 and EM == 0 in ctrl, 200 in macho)
    uniq.loc["f07", ctrl] = 0.0
    uniq.loc["f07", macho] = 200.0
    prim.loc["f07", ctrl] = 0.0
    prim.loc["f07", macho] = 200.0

    write_counts(prim, em / "em_expected_counts.tsv")
    write_counts(uniq, em / "unique_counts.tsv", 0)
    for i in range(1, 4):
        bp = em / f"bootstrap/counts_{i:03d}.tsv"
        b = rb.read_counts(bp)
        b.loc["f06", ctrl] = 0.0
        b.loc["f06", "A1"] = 0.33
        b.loc["f06", macho] = 200.0
        b.loc["f07", ctrl] = 0.0
        b.loc["f07", macho] = 200.0
        write_counts(b, bp)
        rp = em / f"realizations/counts_{i:03d}.tsv"
        r = rb.read_counts(rp)
        r.loc["f06", ctrl] = 0.0
        r.loc["f06", "A1"] = 1.0
        r.loc["f06", macho] = 200.0
        r.loc["f07", ctrl] = 0.0
        r.loc["f07", macho] = 200.0
        write_counts(r, rp, 0)

    manifest.seal(em, list(old_rec["artifacts"]), {k: old_rec[k] for k in ("step", "bootstraps", "realizations", "seed")})

    out, fake = run_fake(tmp_path, monkeypatch, em=(em, feats, meta),
                         extra=["--bootstrap-fits", "3", "--realization-fits", "3", "--struc-zero"])
    summ = read(out / "robustness_summary.tsv").set_index("feature_id")
    assert summ.loc[UP, "conclusion"] == "high_confidence"
    assert str(summ.loc[UP, "unique_zero_in_group"]) == "False"
    assert pd.isna(summ.loc[UP, "unique_zero_groups"]) and pd.isna(summ.loc[UP, "em_only_groups"])

    assert summ.loc["f06", "assignment_confidence"] == "high"
    assert str(summ.loc["f06", "unique_zero_in_group"]) == "True"
    assert summ.loc["f06", "unique_zero_groups"] == "ctrl"
    assert summ.loc["f06", "em_only_groups"] == "ctrl"
    assert summ.loc["f06", "conclusion"] == "exploratory"
    assert "unique_zero_in_group (ctrl)" in summ.loc["f06", "unmet_conditions"]

    # Pure structural zero (f07) has unique_zero_groups == "ctrl" but is NOT an EM-only broken zero
    assert str(summ.loc["f07", "unique_zero_in_group"]) == "False"
    assert summ.loc["f07", "unique_zero_groups"] == "ctrl"
    assert pd.isna(summ.loc["f07", "em_only_groups"])

    # When ANCOM-BC2 --struc-zero writes structural_zeros.tsv flagging f07, f07 is also demoted even if ALDEx2+LinDA agree
    class FakeRWithSZ(FakeR):
        def __call__(self, cmd, capture_output=True, text=True):
            cp = super().__call__(cmd, capture_output=True, text=True)
            if cmd[1] == "-e" or "--outdir" not in cmd:
                return cp
            out_dir = Path(cmd[cmd.index("--outdir") + 1])
            if Path(cmd[1]).stem == "ancombc2" and "--struc-zero" in cmd:
                counts = pd.read_csv(cmd[cmd.index("--counts") + 1], sep="\t", dtype={"feature_id": str})
                sz = pd.DataFrame({
                    "feature_id": counts["feature_id"],
                    "label": counts["feature_id"],
                    "structural_zero (condition = ctrl)": counts["feature_id"] == "f07",
                    "structural_zero (condition = macho)": False,
                    "flagged_by_ancombc2": counts["feature_id"] == "f07",
                    "absent_in_groups": np.where(counts["feature_id"] == "f07", "ctrl", ""),
                    "absent_in_a_group": counts["feature_id"] == "f07",
                })
                # A selected feature missing from zero_ind has no ANCOM-BC2 structural-zero decision.
                sz = sz[sz["feature_id"] != "f08"]
                sz.to_csv(out_dir / "structural_zeros.tsv", sep="\t", index=False)
                # Drop f07 from ancombc2_results.tsv (ANCOM-BC2 leaves structural zeros untested)
                res_p = out_dir / "ancombc2_results.tsv"
                df_res = da.read_results(res_p)
                df_res = df_res[df_res["feature_id"] != "f07"]
                with open(res_p, "w") as fo:
                    fo.write("# ANCOM-BC2 fake\n")
                    df_res.to_csv(fo, sep="\t", index=False)
            return cp

    out_sz, _ = run_fake(tmp_path, monkeypatch, fake=FakeRWithSZ(), em=(em, feats, meta), out="rob_sz",
                         extra=["--bootstrap-fits", "3", "--realization-fits", "3", "--struc-zero"])
    summ_sz = read(out_sz / "robustness_summary.tsv").set_index("feature_id")
    assert str(summ_sz.loc["f07", "ancombc2_structural_zero"]) == "True"
    assert summ_sz.loc["f07", "n_methods_significant"] == 2
    assert summ_sz.loc["f07", "conclusion"] == "exploratory"
    assert "structural_zero:" in summ_sz.loc["f07", "unmet_conditions"]
    assert summ_sz.loc[UP, "conclusion"] == "high_confidence"
    assert str(summ_sz.loc[UP, "ancombc2_structural_zero"]) == "False"
    assert summ_sz.loc["f08", "ancombc2_structural_zero"] == "not_assessed"
    manifest.verify(out_sz, required=["fits/ancombc2__primary/structural_zeros.tsv"])

    class PartialFit(FakeRWithSZ):
        def __call__(self, cmd, capture_output=True, text=True):
            cp = super().__call__(cmd, capture_output=capture_output, text=text)
            if "--outdir" in cmd and Path(cmd[cmd.index("--outdir") + 1]).name == "ancombc2__primary":
                return subprocess.CompletedProcess(cmd, 1, "", "failed after writing zero_ind")
            return cp

    # A failed rerun cannot use the partial table or retain the formerly published one.
    run_fake(tmp_path, monkeypatch, fake=PartialFit(), em=(em, feats, meta), out="rob_sz",
             extra=["--bootstrap-fits", "3", "--realization-fits", "3", "--struc-zero"])
    partial = read(out_sz / "robustness_summary.tsv")
    assert (partial["ancombc2_structural_zero"] == "not_assessed").all()
    assert not (out_sz / "fits/ancombc2__primary/structural_zeros.tsv").exists()


    report = (out / "robustness_report.md").read_text()
    assert "unique_zero_in_group" in report
    rec = manifest.verify(out)
    assert rec["struc_zero"] is True and rec["unique_zero_in_group_flagged"] == 1

    # --struc-zero forwarded only to ancombc2
    for c in fake.calls:
        if c["method"] == "ancombc2":
            assert "--struc-zero" in c["cmd"]
        else:
            assert "--struc-zero" not in c["cmd"]

    # Without unique_counts.tsv (--counts), the columns report not_assessed
    (tmp_path / "no_uniq").mkdir()
    out_c, _ = run_counts(tmp_path / "no_uniq", monkeypatch, load_table())
    csumm = read(out_c / "robustness_summary.tsv").set_index("feature_id")
    assert (csumm["unique_zero_in_group"] == "not_assessed").all()
    assert (csumm["em_only_groups"] == "not_assessed").all()



def test_structural_zero_guard_uses_only_ancombc2_flags_for_the_contrast(tmp_path):
    path = tmp_path / "structural_zeros.tsv"
    path.write_text(
        "feature_id\tstructural_zero (condition = A)\tstructural_zero (condition = B)\t"
        "structural_zero (condition = C)\tflagged_by_ancombc2\tabsent_in_groups\n"
        "001\tFALSE\tNA\tTRUE\tTRUE\tB,C\n"
        "002\tFALSE\tFALSE\tTRUE\tTRUE\tC\n"
        "003\tTRUE\tNA\tNA\tTRUE\tA\n"
    )
    selected = ["001", "002", "003", "004"]
    terms = {"conditionB": "B", "conditionC": "C"}
    flags = rb.ancombc2_structural_zero_lookup(path, "condition", "A", terms, selected)
    assert flags.get(("001", "conditionB"), "not_assessed") == "not_assessed"
    assert flags[("001", "conditionC")] is True
    assert flags[("002", "conditionB")] is False
    assert flags[("003", "conditionC")] is True
    assert flags.get(("004", "conditionB"), "not_assessed") == "not_assessed"

    # A flag somewhere in A/B/C is insufficient to attribute it to A vs B.
    # Raw all-zero groups describe the counts, not ANCOM-BC2's decision.
    path.write_text("feature_id\tflagged_by_ancombc2\tabsent_in_groups\n001\tTRUE\tB\n")
    flags = rb.ancombc2_structural_zero_lookup(path, "condition", "A", terms, selected)
    assert flags.get(("001", "conditionB"), "not_assessed") == "not_assessed"


def test_r_batch_mode_matches_single_runs_and_isolates_failures(tmp_path, rscript_three_methods):
    rscript = rscript_three_methods
    assert da.supports_batch(rscript, rb.SCRIPTS["ancombc2"])
    assert da.supports_batch(rscript, rb.SCRIPTS["aldex2"])
    assert da.supports_batch(rscript, rb.SCRIPTS["linda"])
    assert not da.supports_batch(rscript, rb.SCRIPTS["linda"], sub_run=lambda *a, **kw: None)

    rng = np.random.default_rng(7)
    samples = [f"s{i}" for i in range(10)]
    counts = pd.DataFrame({s: rng.integers(5, 80, size=6) for s in samples}, index=[f"f{k}" for k in range(6)])
    counts.loc["f0", samples[5:]] += 150
    counts.index.name = "feature_id"
    cpath = tmp_path / "counts.tsv"
    counts.to_csv(cpath, sep="\t")
    fpath = tmp_path / "features.tsv"
    pd.DataFrame({"feature_id": counts.index, "label": counts.index}).to_csv(fpath, sep="\t", index=False)
    mpath = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": samples, "group": ["ctrl"] * 5 + ["trt"] * 5}).to_csv(mpath, sep="\t", index=False)

    # Verify ANCOM-BC2 batch preserves plots, exact results, and error isolation across fits
    s_anc = tmp_path / "s_anc"
    subprocess.run([rscript, str(rb.SCRIPTS["ancombc2"]), "--counts", str(cpath), "--features", str(fpath),
                    "--metadata", str(mpath), "--group", "group", "--reference-level", "ctrl",
                    "--prv-cut", "0", "--lib-cut", "0", "--outdir", str(s_anc)], check=True)
    b_anc1, b_anc_bad, b_anc2 = tmp_path / "b_anc1", tmp_path / "b_anc_bad", tmp_path / "b_anc2"
    rows_anc = [
        {"job_id": "ok1", "outdir": str(b_anc1), "counts": str(cpath), "features": str(fpath),
         "metadata": str(mpath), "group": "group", "reference_level": "ctrl", "prv_cut": "0", "lib_cut": "0"},
        {"job_id": "bad", "outdir": str(b_anc_bad), "counts": str(tmp_path / "missing.tsv"), "features": str(fpath),
         "metadata": str(mpath), "group": "group", "reference_level": "ctrl", "prv_cut": "0", "lib_cut": "0"},
        {"job_id": "ok2", "outdir": str(b_anc2), "counts": str(cpath), "features": str(fpath),
         "metadata": str(mpath), "group": "group", "reference_level": "ctrl", "prv_cut": "0", "lib_cut": "0"},
    ]
    proc, outcomes = da.run_r_batch(rscript, rb.SCRIPTS["ancombc2"], tmp_path / "anc_batch.tsv", rows_anc)
    assert proc.returncode == 0
    assert outcomes["ok1"][0] == "ok" and outcomes["ok2"][0] == "ok" and outcomes["bad"][0] == "failed"
    for fn in ("ancombc2_results.tsv", "warnings.txt"):
        assert (b_anc1 / fn).read_bytes() == (s_anc / fn).read_bytes()
        assert (b_anc2 / fn).read_bytes() == (s_anc / fn).read_bytes()
    assert (b_anc1 / "volcano.png").is_file() and (b_anc2 / "feature_abundance.pdf").is_file()

    # Verify ALDEx2 & LinDA deterministic batch parity
    for method, extra_single, extra_row in (
        ("aldex2", ["--mc-samples", "16", "--seed", "3"], {"mc_samples": "16", "seed": "3"}),
        ("linda", ["--seed", "3"], {"seed": "3"}),
    ):
        s_dir = tmp_path / f"s_{method}"
        subprocess.run([rscript, str(rb.SCRIPTS[method]), "--counts", str(cpath), "--metadata", str(mpath),
                        "--group", "group", "--reference-level", "ctrl", "--outdir", str(s_dir),
                        *extra_single], check=True)
        b1, b2 = tmp_path / f"b1_{method}", tmp_path / f"b2_{method}"
        rows_m = [
            {"job_id": "j1", "outdir": str(b1), "counts": str(cpath), "metadata": str(mpath),
             "group": "group", "reference_level": "ctrl", **extra_row},
            {"job_id": "j2", "outdir": str(b2), "counts": str(cpath), "metadata": str(mpath),
             "group": "group", "reference_level": "ctrl", **extra_row},
        ]
        p_m, st_m = da.run_r_batch(rscript, rb.SCRIPTS[method], tmp_path / f"{method}_batch.tsv", rows_m)
        assert p_m.returncode == 0 and st_m["j1"][0] == "ok" and st_m["j2"][0] == "ok"
        assert (b1 / "results.tsv").read_bytes() == (s_dir / "results.tsv").read_bytes()
        assert (b2 / "results.tsv").read_bytes() == (s_dir / "results.tsv").read_bytes()


def test_maaslin3_integration_preserves_core_rule_and_zero_threshold(tmp_path, monkeypatch):
    def alter(method, analysis, res):
        # Leave UP significant only in ancombc2 and maaslin3 so core-only vs opt-in inclusion diverges.
        if method in ("aldex2", "linda"):
            res = res.copy()
            res.loc[res["feature_id"] == UP, ["p", "q"]] = 0.5
        return res

    fake = FakeR(alter=alter)
    for sub in ("core_gate", "inc_gate", "bad_thr", "bad_m"):
        (tmp_path / sub).mkdir()
    out_core, _ = run_fake(
        tmp_path / "core_gate", monkeypatch, fake,
        extra=["--methods", "ancombc2,aldex2,linda,maaslin3", "--maaslin3-zero-threshold", "0.99",
               "--bootstrap-fits", "2", "--realization-fits", "1", "--prv-cuts", ""],
    )
    m_calls = [c for c in fake.calls if c["method"] == "maaslin3"]
    assert m_calls and all(c.get("zero_threshold") == "0.99" for c in m_calls)
    assert all("--zero-threshold" in c["cmd"] for c in m_calls)

    summ = read(out_core / "robustness_summary.tsv").set_index("feature_id")
    conc = read(out_core / "cross_method_concordance.tsv").set_index("feature_id")
    assert conc.loc[UP, "methods_significant"] == "ancombc2,maaslin3"
    assert conc.loc[UP, "concordance"] == "partial_significant_same_direction"
    assert summ.loc[UP, "cross_method_agreement"] == "partial_significant_same_direction"
    assert summ.loc[UP, "n_methods_significant"] == 2
    assert summ.loc[UP, "conclusion"] == "exploratory"
    assert "fewer than 2 methods" in summ.loc[UP, "unmet_conditions"]

    rec = manifest.verify(out_core)
    assert "maaslin3" in rec["methods"]
    assert "maaslin3 1.5.8" in rec["versions"]["R (maaslin3)"]
    assert "fits/maaslin3__primary/maaslin3_all_results.tsv" in rec["artifacts"]
    conc_raw = (out_core / "cross_method_concordance.tsv").read_text()
    assert "partial_significant_same_direction" in conc_raw.splitlines()[1]
    assert "Robust across three complementary differential abundance frameworks" in conc_raw
    assert "Robust across four complementary differential abundance frameworks" not in conc_raw
    assert "MaAsLin 3" in conc_raw
    report = (out_core / "robustness_report.md").read_text()
    assert "Robust across three complementary differential abundance frameworks" in report
    assert "Robust across four complementary differential abundance frameworks" not in report
    assert "MaAsLin 3" in report
    assert "validated by" not in report.lower()

    fake2 = FakeR(alter=alter)
    out_inc, _ = run_fake(
        tmp_path / "inc_gate", monkeypatch, fake2,
        extra=["--methods", "ancombc2,aldex2,linda,maaslin3", "--maaslin3-in-conclusion",
               "--bootstrap-fits", "2", "--realization-fits", "1", "--prv-cuts", ""],
    )
    summ_inc = read(out_inc / "robustness_summary.tsv").set_index("feature_id")
    assert summ_inc.loc[UP, "conclusion"] == "high_confidence"

    with pytest.raises(rb.StepError, match="zero-threshold"):
        run_fake(tmp_path / "bad_thr", monkeypatch, FakeR(),
                 extra=["--methods", "maaslin3", "--maaslin3-zero-threshold", "-0.5"])

    with pytest.raises(rb.StepError, match="unknown"):
        run_fake(tmp_path / "bad_m", monkeypatch, FakeR(), extra=["--methods", "nonexistent"])


@pytest.mark.parametrize("arg", [
    None,
    3,
    4,
    ["ancombc2", "aldex2", "linda"],
    ["ancombc2", "aldex2", "linda", "maaslin3"],
])
def test_preferred_wording_uses_canonical_three_frameworks_phrase_only_when_all_three_run(arg):
    got = rb.preferred_wording() if arg is None else rb.preferred_wording(arg)
    assert got == "Robust across three complementary differential abundance frameworks"
    for partial in (1, 2, ["linda"], ["ancombc2", "linda"], ["maaslin3"], ["ancombc2", "linda", "maaslin3"]):
        assert rb.preferred_wording(partial) != "Robust across three complementary differential abundance frameworks"


def test_group_unique_support_returns_typed_container_without_sentinel_keys():
    cohort = ["A1", "A2", "B1", "B2"]
    cgroups = pd.Series(["ctrl", "ctrl", "macho", "macho"], index=cohort)
    prim = pd.DataFrame([[0.5, 0.0, 10.0, 12.0], [3.0, 4.0, 10.0, 12.0]], index=["f_em", "f_ok"], columns=cohort)
    uniq = pd.DataFrame([[0.0, 0.0, 10.0, 12.0], [3.0, 4.0, 10.0, 12.0]], index=["f_em", "f_ok"], columns=cohort)

    empty = rb.group_unique_support(prim, None, ["f_em", "f_ok"], cohort, cgroups, "ctrl", {"conditionmacho": "macho"})
    assert not empty
    assert rb._lookup_group_unique(empty, "f_em", "conditionmacho") == ("not_assessed", "not_assessed", "not_assessed")

    sup = rb.group_unique_support(prim, uniq, ["f_em", "f_ok"], cohort, cgroups, "ctrl", {"conditionmacho": "macho"})
    assert isinstance(sup, rb.GroupUniqueSupport)
    assert bool(sup)
    assert "_all_levels" not in sup
    assert all(isinstance(k, tuple) and len(k) == 2 for k in sup)
    assert ("f_em", "conditionmacho") in sup
    assert sup[("f_em", "conditionmacho")] == (True, "ctrl", "ctrl")
    assert sup[("f_ok", "conditionmacho")] == (False, "", "")
    assert rb._lookup_group_unique(sup, "f_em", "other_covariate") == (True, "ctrl", "ctrl")


@pytest.mark.skipif(not _rscript(), reason="Rscript not available")
def test_batch_r_um_prepare_inputs_shared_across_aldex2_linda_maaslin3(tmp_path):
    rscript = _rscript()
    cpath = tmp_path / "counts.tsv"
    pd.DataFrame(
        {"feature_id": ["f1", "f2", "f3"], "s2": [10, 20, 30], "s1": [12, 18, 25],
         "s3": [40, 5, 15], "s4": [42, 6, 14], "s_drop": [9, 9, 9], "s_extra": [1, 2, 3]}
    ).to_csv(cpath, sep="\t", index=False)
    mpath = tmp_path / "meta.tsv"
    pd.DataFrame(
        {"sample": ["s1", "s2", "s3", "s4", "s_drop"],
         "group": ["trt", "trt", "ctrl", "ctrl", "ctrl"],
         "cov": ["1.5", "2.5", "3.5", "4.5", "NA"],
         "unit": ["u1", "u2", "u1", "u2", "u1"]}
    ).to_csv(mpath, sep="\t", index=False)

    r_code = f"""
    source({repr(str(rb.R_DIR / 'batch.R'))}, local = TRUE)
    stopifnot(is.function(um_prepare_inputs))
    warns <- character(0)
    note <- function(...) warns <<- c(warns, gsub("[[:space:]]+", " ", trimws(paste0(...))))
    opt <- list(counts = {repr(str(cpath))}, metadata = {repr(str(mpath))}, group = "group",
                formula = "group + cov", `reference-level` = "ctrl", `rand-formula` = "(1|unit)")
    prep <- um_prepare_inputs(opt, note, allow_random = TRUE)
    stopifnot(identical(colnames(prep$mat), c("s1", "s2", "s3", "s4")))
    stopifnot(identical(levels(prep$meta$group), c("ctrl", "trt")))
    stopifnot(is.numeric(prep$meta$cov))
    stopifnot(is.factor(prep$meta$unit))
    stopifnot(any(grepl("s_extra", warns, fixed = TRUE)))
    stopifnot(any(grepl("s_drop", warns, fixed = TRUE)))

    warns2 <- character(0)
    note2 <- function(...) warns2 <<- c(warns2, gsub("[[:space:]]+", " ", trimws(paste0(...))))
    prep2 <- um_prepare_inputs(opt, note2, allow_random = FALSE, ignore_random_label = "ALDEx2 (aldex.glm)")
    stopifnot(is.null(prep2$rand) && length(prep2$rvars) == 0L)
    stopifnot(any(grepl("ALDEx2 (aldex.glm) has no random effects", warns2, fixed = TRUE)))
    """
    proc = subprocess.run([rscript, "--vanilla", "-e", r_code], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr

    env = os.environ.copy()
    missing_pkgs = [
        (pkg, export_fn)
        for pkg, export_fn in (
            ("ALDEx2", "aldex.clr"),
            ("MicrobiomeStat", "linda"),
            ("maaslin3", "maaslin3"),
        )
        if not _has_r_package(rscript, pkg, env=env)
    ]
    if missing_pkgs:
        r_bin = shutil.which("R", path=str(Path(rscript).parent)) or shutil.which("R")
        lib_dir = tmp_path / "r_pkg_shims_lib"
        lib_dir.mkdir(exist_ok=True)
        for pkg, export_fn in missing_pkgs:
            pkg_dir = tmp_path / f"{pkg}_shim"
            (pkg_dir / "R").mkdir(parents=True, exist_ok=True)
            (pkg_dir / "DESCRIPTION").write_text(
                f"Package: {pkg}\nVersion: 1.5.8\nTitle: S\nDescription: S\n"
                "Author: T\nMaintainer: T <t@e>\nLicense: MIT\n"
            )
            (pkg_dir / "NAMESPACE").write_text(f"export({export_fn})\n")
            (pkg_dir / "R" / "m.R").write_text(f"`{export_fn}` <- function(...) stop('not reached')\n")
            subprocess.run(
                [r_bin, "CMD", "INSTALL", "--no-multiarch", "--no-test-load", "-l", str(lib_dir), str(pkg_dir)],
                check=True,
                capture_output=True,
                text=True,
            )
        env["R_LIBS"] = f"{lib_dir}{os.pathsep}{env['R_LIBS']}" if env.get("R_LIBS") else str(lib_dir)

    for method in ("aldex2", "linda", "maaslin3"):
        src_txt = rb.SCRIPTS[method].read_text()
        assert "um_prepare_inputs(" in src_txt
        bad = subprocess.run(
            [rscript, str(rb.SCRIPTS[method]), "--counts", str(cpath), "--metadata", str(mpath),
             "--group", "group", "--reference-level", "nonexistent", "--outdir", str(tmp_path / f"bad_{method}")],
            capture_output=True, text=True, env=env,
        )
        assert bad.returncode != 0 and "reference level not in column group" in bad.stderr


def _has_r_package(r, pkg: str, env=None) -> bool:
    if not r:
        return False
    expr = f'q(status = if (requireNamespace("{pkg}", quietly = TRUE)) 0 else 1)'
    return subprocess.run([r, "-e", expr], capture_output=True, env=env).returncode == 0


def _has_maaslin3(r) -> bool:
    return _has_r_package(r, "maaslin3")


@pytest.mark.skipif(not _has_maaslin3(_rscript()), reason="R maaslin3 package not available")
def test_real_maaslin3_single_and_batch(tmp_path):
    rscript = _rscript()
    assert da.supports_batch(rscript, rb.SCRIPTS["maaslin3"])
    rng = np.random.default_rng(11)
    samples = [f"s{i}" for i in range(10)]
    counts = pd.DataFrame({s: rng.integers(5, 80, size=6) for s in samples}, index=[f"f{k}" for k in range(6)])
    counts.loc["f0", samples[5:]] += 200
    counts.index.name = "feature_id"
    cpath = tmp_path / "counts.tsv"
    counts.to_csv(cpath, sep="\t")
    mpath = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": samples, "group": ["ctrl"] * 5 + ["trt"] * 5}).to_csv(mpath, sep="\t", index=False)

    s_dir = tmp_path / "s_m3"
    subprocess.run([rscript, str(rb.SCRIPTS["maaslin3"]), "--counts", str(cpath), "--metadata", str(mpath),
                    "--group", "group", "--reference-level", "ctrl", "--zero-threshold", "0",
                    "--outdir", str(s_dir)], check=True)
    res = rb.read_standard(s_dir / "results.tsv")
    assert set(res["term"]) == {"grouptrt"}
    assert (s_dir / "maaslin3_all_results.tsv").is_file()

    b1, b2 = tmp_path / "b1_m3", tmp_path / "b2_m3"
    rows = [
        {"job_id": "m1", "outdir": str(b1), "counts": str(cpath), "metadata": str(mpath),
         "group": "group", "reference_level": "ctrl", "zero_threshold": "0"},
        {"job_id": "m2", "outdir": str(b2), "counts": str(cpath), "metadata": str(mpath),
         "group": "group", "reference_level": "ctrl", "zero_threshold": "0"},
    ]
    proc, outcomes = da.run_r_batch(rscript, rb.SCRIPTS["maaslin3"], tmp_path / "m3_batch.tsv", rows)
    assert proc.returncode == 0 and outcomes["m1"][0] == "ok" and outcomes["m2"][0] == "ok"
    assert (b1 / "results.tsv").read_bytes() == (s_dir / "results.tsv").read_bytes()
    assert (b2 / "results.tsv").read_bytes() == (s_dir / "results.tsv").read_bytes()

    # #22, #23, #30 checks against real maaslin3 when installed
    s_fdr = tmp_path / "s_m3_fdr"
    subprocess.run([rscript, str(rb.SCRIPTS["maaslin3"]), "--counts", str(cpath), "--metadata", str(mpath),
                    "--group", "group", "--reference-level", "ctrl", "--zero-threshold", "0.999999",
                    "--p-adjust", "fdr", "--outdir", str(s_fdr)], check=True)
    res_fdr = rb.read_standard(s_fdr / "results.tsv")
    assert len(res_fdr) == len(counts)
    s_none = tmp_path / "s_m3_none"
    subprocess.run([rscript, str(rb.SCRIPTS["maaslin3"]), "--counts", str(cpath), "--metadata", str(mpath),
                    "--group", "group", "--reference-level", "ctrl", "--zero-threshold", "0.999999",
                    "--p-adjust", "none", "--outdir", str(s_none)], check=True)
    res_none = rb.read_standard(s_none / "results.tsv")
    assert np.allclose(res_none["q"], res_none["p"], equal_nan=True)


@pytest.mark.skipif(not _rscript(), reason="Rscript not available")
def test_r_scripts_resolve_batch_helper_from_dir_with_spaces(tmp_path):
    rscript = _rscript()
    copy_dir = tmp_path / "dir with spaces copy"
    copy_dir.mkdir()
    for p in rb.R_DIR.glob("*.R"):
        shutil.copy2(p, copy_dir / p.name)
    sym_dir = tmp_path / "dir with spaces"
    sym_dir.symlink_to(rb.R_DIR)

    for base in (copy_dir, sym_dir):
        for method, script in rb.SCRIPTS.items():
            target = base / script.name
            proc = subprocess.run([rscript, str(target), "--supports-batch"], capture_output=True, text=True)
            assert proc.returncode == 0, f"{method} in {base}: {proc.stderr}"
            assert "BATCH_OK" in proc.stdout
    assert da.supports_batch(rscript, sym_dir / "ancombc2.R")


@pytest.mark.parametrize("method", ["ancombc2", "aldex2", "linda"])
def test_r_scripts_run_single_and_batch_from_dir_with_spaces(tmp_path, method, rscript_three_methods):
    rscript = rscript_three_methods
    r_dir = tmp_path / "dir with spaces"
    shutil.copytree(rb.R_DIR, r_dir)
    script = r_dir / rb.SCRIPTS[method].name
    rng = np.random.default_rng(7)
    samples = [f"s{i}" for i in range(10)]
    counts = pd.DataFrame({s: rng.integers(5, 80, size=6) for s in samples}, index=[f"f{k}" for k in range(6)])
    counts.index.name = "feature_id"
    cpath, fpath, mpath = tmp_path / "counts.tsv", tmp_path / "features.tsv", tmp_path / "meta.tsv"
    counts.to_csv(cpath, sep="\t")
    pd.DataFrame({"feature_id": counts.index, "label": counts.index}).to_csv(fpath, sep="\t", index=False)
    pd.DataFrame({"sample": samples, "group": ["ctrl"] * 5 + ["trt"] * 5}).to_csv(mpath, sep="\t", index=False)
    row = {"counts": str(cpath), "metadata": str(mpath), "group": "group", "reference_level": "ctrl"}
    row.update({"features": str(fpath), "prv_cut": "0", "lib_cut": "0"} if method == "ancombc2" else {"seed": "3"})
    if method == "aldex2":
        row["mc_samples"] = "16"
    result = "ancombc2_results.tsv" if method == "ancombc2" else "results.tsv"

    single = tmp_path / "single"
    cmd = [rscript, str(script), "--outdir", str(single)]
    for key, value in row.items():
        cmd += ["--" + key.replace("_", "-"), value]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert (single / result).is_file()

    rows = [{"job_id": f"j{k}", "outdir": str(tmp_path / f"batch{k}"), **row} for k in (1, 2)]
    proc, outcomes = da.run_r_batch(rscript, script, tmp_path / "batch.tsv", rows)
    assert proc.returncode == 0, proc.stderr
    assert outcomes == {"j1": ("ok", ""), "j2": ("ok", "")}
    for k in (1, 2):
        assert (tmp_path / f"batch{k}" / result).read_bytes() == (single / result).read_bytes()


@pytest.mark.skipif(not _rscript(), reason="Rscript not available")
def test_batch_r_writes_incremental_status_before_mid_batch_crash(tmp_path):
    rscript = _rscript()
    batch_r = (rb.R_DIR / "batch.R").as_posix()
    manifest_p = tmp_path / "crash_batch.tsv"
    pd.DataFrame([
        {"job_id": "j1", "outdir": str(tmp_path / "o1"), "mode": "ok"},
        {"job_id": "j2", "outdir": str(tmp_path / "o2"), "mode": "error"},
        {"job_id": "j3", "outdir": str(tmp_path / "o3"), "mode": "crash"},
        {"job_id": "j4", "outdir": str(tmp_path / "o4"), "mode": "ok"},
    ]).to_csv(manifest_p, sep="\t", index=False)

    driver = tmp_path / "run_crash.R"
    driver.write_text(
        f'source("{batch_r}", local = TRUE)\n'
        'defaults <- list(outdir = NULL, mode = "ok")\n'
        'run_one <- function(opt) {\n'
        '  dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)\n'
        '  if (opt$mode == "error") stop("simulated per-job error")\n'
        '  if (opt$mode == "crash") quit(save = "no", status = 1)\n'
        '  writeLines("ok", file.path(opt$outdir, "done.txt"))\n'
        '}\n'
        f'um_run_batch("{manifest_p.as_posix()}", defaults, character(0), c("outdir"), run_one)\n'
    )
    proc = subprocess.run([rscript, str(driver)], capture_output=True, text=True)
    assert proc.returncode == 1
    status_p = Path(f"{manifest_p}.status.tsv")
    assert status_p.is_file()
    got = da.read_batch_status(status_p)
    assert got == {"j1": ("ok", ""), "j2": ("failed", "simulated per-job error")}
    assert (tmp_path / "o1" / "done.txt").is_file()
    assert not (tmp_path / "o4" / "done.txt").exists()


def test_run_batch_recovers_completed_jobs_and_retries_unrecorded_on_crash(tmp_path, monkeypatch):
    import sys

    stage = tmp_path / "stage"
    outdir = tmp_path / "out"
    (stage / "fits").mkdir(parents=True)
    counts_p = tmp_path / "counts.tsv"
    meta_p = tmp_path / "meta.tsv"
    feats_p = tmp_path / "features.tsv"
    counts_p.write_text("feature_id\tA1\tB1\nf1\t10\t20\n")
    meta_p.write_text("sample\tcondition\nA1\tctrl\nB1\ttrt\n")
    feats_p.write_text("feature_id\tlabel\nf1\tf1\n")

    def make_job(name):
        an = rb.Analysis(name=name, kind="boot" if name.startswith("boot") else name,
                         counts=counts_p, metadata=meta_p, n_features=1)
        return rb.Job(method="linda", analysis=an, outdir=stage / "fits" / f"linda__{name}")

    jobs = [make_job("primary"), make_job("unique"), make_job("boot_001"), make_job("boot_002")]
    args = parse(["--counts", str(counts_p), "--metadata", str(meta_p), "--group", "condition",
                  "--reference-level", "ctrl", "-o", str(outdir)])

    # Executable wrapper acting as Rscript: finishes job 1, fails job 2 cleanly, crashes before job 3,
    # and handles individual fallback run_job invocations cleanly.
    single_log = tmp_path / "single_calls.log"
    fake_r = tmp_path / "fake_rscript.py"
    fake_r.write_text(
        f"#!{sys.executable}\n"
        "import pathlib, sys\n"
        "import pandas as pd\n"
        "args = sys.argv[1:]\n"
        "if '--supports-batch' in args:\n"
        "    print('BATCH_OK')\n"
        "    sys.exit(0)\n"
        "def write_res(d, val):\n"
        "    p = pathlib.Path(d)\n"
        "    p.mkdir(parents=True, exist_ok=True)\n"
        "    pd.DataFrame([{\n"
        "        'feature_id': 'f1', 'term': 'conditiontrt', 'effect': val, 'se': 0.2,\n"
        "        'ci_low': val - 0.4, 'ci_high': val + 0.4, 'stat': val / 0.2,\n"
        "        'p': 0.01, 'q': 0.02, 'effect_definition': 'fake',\n"
        "    }]).to_csv(p / 'results.tsv', sep='\\t', index=False)\n"
        "if '--batch' in args:\n"
        "    mp = pathlib.Path(args[args.index('--batch') + 1])\n"
        "    df = pd.read_csv(mp, sep='\\t', dtype=str, keep_default_na=False)\n"
        "    sp = pathlib.Path(f'{mp}.status.tsv')\n"
        "    sp.write_text('job_id\\tstatus\\tmessage\\n')\n"
        "    for r in df.itertuples(index=False):\n"
        "        if r.job_id == 'linda__primary':\n"
        "            write_res(r.outdir, 1.5)\n"
        "            with sp.open('a') as fo:\n"
        "                fo.write(f'{r.job_id}\\tok\\t\\n')\n"
        "        elif r.job_id == 'linda__unique':\n"
        "            with sp.open('a') as fo:\n"
        "                fo.write(f'{r.job_id}\\tfailed\\texplicit bad input\\n')\n"
        "        else:\n"
        "            sys.stderr.write('segfault on boot_001\\n')\n"
        "            sys.exit(139)\n"
        "    sys.exit(0)\n"
        "od = pathlib.Path(args[args.index('--outdir') + 1])\n"
        f"with pathlib.Path({str(single_log)!r}).open('a') as fo:\n"
        "    fo.write(od.name + '\\n')\n"
        "write_res(od, 2.5)\n"
    )
    fake_r.chmod(0o755)

    out = rb._run_batch("linda", jobs, 0, str(fake_r), feats_p, args, stage, outdir, "ctrl")
    by_name = {j.analysis.name: (st, df) for j, (st, df) in out}

    assert by_name["primary"][0]["status"] == "ok"
    assert by_name["primary"][1]["effect"].iloc[0] == pytest.approx(1.5)
    assert by_name["unique"][0]["status"] == "failed"
    assert "explicit bad input" in by_name["unique"][0]["message"]
    assert by_name["boot_001"][0]["status"] == "ok"
    assert by_name["boot_001"][1]["effect"].iloc[0] == pytest.approx(2.5)
    assert by_name["boot_002"][0]["status"] == "ok"
    assert by_name["boot_002"][1]["effect"].iloc[0] == pytest.approx(2.5)

    retried = single_log.read_text().splitlines()
    assert retried == ["linda__boot_001", "linda__boot_002"]

    # Also test full fallback when batch crashes before recording any status row
    single_log.unlink()
    crash_all_r = tmp_path / "crash_all_rscript.py"
    crash_all_r.write_text(
        fake_r.read_text().replace(
            "        if r.job_id == 'linda__primary':",
            "        sys.stderr.write('early crash\\n'); sys.exit(1)\n        if False:",
        )
    )
    crash_all_r.chmod(0o755)
    jobs2 = [make_job("primary"), make_job("boot_001")]
    out2 = rb._run_batch("linda", jobs2, 1, str(crash_all_r), feats_p, args, stage, outdir, "ctrl")
    assert all(st["status"] == "ok" for _, (st, _) in out2)
    assert single_log.read_text().splitlines() == ["linda__primary", "linda__boot_001"]


@pytest.fixture(scope="module")
def maaslin3_shim(tmp_path_factory):
    """Environment whose `maaslin3` is a local shim package modeling upstream 1.5.8 (#22, #23, #30, #64)."""
    rscript = _rscript()
    if not rscript:
        pytest.skip("Rscript not available")
    r_bin = shutil.which("R", path=str(Path(rscript).parent)) or shutil.which("R")
    assert r_bin is not None
    tmp_path = tmp_path_factory.mktemp("maaslin3_shim")
    pkg_dir = tmp_path / "pkg"
    lib_dir = tmp_path / "rlib"
    (pkg_dir / "R").mkdir(parents=True)
    lib_dir.mkdir()
    (pkg_dir / "DESCRIPTION").write_text(
        "Package: maaslin3\nVersion: 1.5.8\nTitle: Shim\nDescription: Shim\n"
        "Author: Test\nMaintainer: Test <t@example.com>\nLicense: MIT\n"
    )
    (pkg_dir / "NAMESPACE").write_text("export(maaslin3)\n")
    (pkg_dir / "R" / "maaslin3.R").write_text(
        'maaslin3 <- function(input_data, input_metadata, output, formula, reference = NULL,\n'
        '                     min_abundance = 0, min_prevalence = 0, max_prevalence = 1.01,\n'
        '                     zero_threshold = 0, min_variance = 0, max_significance = 0.05,\n'
        '                     normalization = "TSS", transform = "LOG", correction = "BH",\n'
        '                     median_comparison_abundance = TRUE, median_comparison_prevalence = FALSE,\n'
        '                     subtract_median = FALSE, small_random_effects = FALSE,\n'
        '                     warn_prevalence = FALSE, plot_summary_plot = FALSE,\n'
        '                     plot_associations = FALSE, save_models = FALSE,\n'
        '                     cores = 1, verbosity = "ERROR") {\n'
        '  allowed_corr <- c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY")\n'
        '  if (!correction %in% allowed_corr) {\n'
        '    stop("correction must be one of: ", paste(allowed_corr, collapse = ", "))\n'
        '  }\n'
        '  mat <- as.matrix(input_data)\n'
        '  mat[mat <= zero_threshold] <- 0\n'
        '  rs <- rowSums(mat)\n'
        '  norm <- mat\n'
        '  pos_r <- rs > 0\n'
        '  norm[pos_r, ] <- sweep(mat[pos_r, , drop = FALSE], 1, rs[pos_r], "/")\n'
        '  # Upstream maaslin_filter() re-applies zero_threshold to TSS proportions!\n'
        '  keep <- apply(norm, 2, function(col) mean(col > zero_threshold) > min_prevalence)\n'
        '  feats <- colnames(norm)[keep]\n'
        '  if (!length(feats)) stop("all features filtered out by post-TSS zero_threshold")\n'
        '  grp <- input_metadata[[sub(",.*$", "", reference)]]\n'
        '  ref_lv <- sub("^[^,]*,", "", reference)\n'
        '  grp <- relevel(factor(grp), ref = ref_lv)\n'
        '  lv <- levels(grp)[2]\n'
        '  term_name <- paste0(sub(",.*$", "", reference), lv)\n'
        '  coefs <- numeric(length(feats)); ses <- numeric(length(feats))\n'
        '  for (i in seq_along(feats)) {\n'
        '    y <- norm[, feats[i]]\n'
        '    nz <- y > 0\n'
        '    if (sum(nz) < 3 || length(unique(grp[nz])) < 2) {\n'
        '      coefs[i] <- NA_real_; ses[i] <- NA_real_\n'
        '    } else {\n'
        '      fit <- summary(lm(log2(y[nz]) ~ grp[nz]))$coefficients\n'
        '      coefs[i] <- fit[2, "Estimate"]; ses[i] <- fit[2, "Std. Error"]\n'
        '    }\n'
        '  }\n'
        '  med <- if (isTRUE(median_comparison_abundance)) median(coefs, na.rm = TRUE) else 0\n'
        '  df_r <- max(1, nrow(norm) - 2)\n'
        '  pvals <- 2 * pt(-abs((coefs - med) / ses), df = df_r)\n'
        '  out_coefs <- if (isTRUE(subtract_median)) coefs - med else coefs\n'
        '  qvals <- p.adjust(pvals, method = correction)\n'
        '  ab_df <- data.frame(\n'
        '    feature = feats, metadata = sub(",.*$", "", reference), value = lv,\n'
        '    name = term_name, coef = out_coefs, stderr = ses, null_hypothesis = med,\n'
        '    pval_individual = pvals, qval_individual = qvals,\n'
        '    pval_joint = pvals, qval_joint = qvals, error = NA_character_,\n'
        '    model = "abundance", stringsAsFactors = FALSE\n'
        '  )\n'
        '  ab_df$pval_individual[feats == "f_m2"] <- NA_real_\n'
        '  ab_df$null_hypothesis[feats == "f_m3"] <- NA_real_\n'
        '  dir.create(output, showWarnings = FALSE, recursive = TRUE)\n'
        '  write.table(ab_df, file.path(output, "all_results.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE)\n'
        '  list(fit_data_abundance = list(results = ab_df), fit_data_prevalence = list(results = NULL))\n'
        '}\n'
    )
    subprocess.run([r_bin, "CMD", "INSTALL", "--no-multiarch", "--no-test-load", "-l", str(lib_dir), str(pkg_dir)],
                   check=True, capture_output=True, text=True)
    env = os.environ.copy()
    env["R_LIBS"] = f"{lib_dir}{os.pathsep}{env.get('R_LIBS', '')}".rstrip(os.pathsep)
    env["R_LIBS_USER"] = str(lib_dir)
    return rscript, env


def _maaslin3_shim_fit(shim, tmp_path, *options, low=False, expect_ok=True):
    # f_drop falls steeply (100 -> 5) and f_m1..m3 rise strongly (10 -> 30). f_inv rises slightly in TSS (+0.93)
    # but less than the median (+1.93), so the tested effect (coef - median) is negative. f_low (optional) never
    # exceeds a raw count of 0.5.
    rscript, env = shim
    samples = [f"c{i}" for i in range(5)] + [f"t{i}" for i in range(5)]
    jitter = np.array([0, 1, -1, 1, -1])
    rows = {
        "f_drop": list(100 + jitter * 5) + list(5 + np.array([0, 1, 0, 1, 0])),
        "f_inv": list(10 + jitter) + list(15 + jitter),
        "f_m1": list(10 + jitter) + list(30 + jitter * 2),
        "f_m2": list(10 - jitter) + list(31 + jitter * 2),
        "f_m3": list(10 + jitter) + list(32 - jitter * 2),
    }
    if low:
        rows = {"f_low": [0.5] * 10, **rows}
    counts = pd.DataFrame(rows, index=samples).T
    counts.index.name = "feature_id"
    counts.to_csv(tmp_path / "counts.tsv", sep="\t")
    pd.DataFrame({"sample": samples, "group": ["ctrl"] * 5 + ["trt"] * 5}).to_csv(
        tmp_path / "meta.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    proc = subprocess.run(
        [rscript, str(rb.SCRIPTS["maaslin3"]), "--counts", str(tmp_path / "counts.tsv"),
         "--metadata", str(tmp_path / "meta.tsv"), "--group", "group", "--reference-level", "ctrl",
         "--outdir", str(out), *options], env=env, capture_output=True, text=True)
    if not expect_ok:
        return proc
    assert proc.returncode == 0, proc.stderr
    return rb.read_standard(out / "results.tsv").set_index("feature_id")


def test_maaslin3_raw_zero_threshold_is_not_reapplied_to_proportions(maaslin3_shim, tmp_path):
    # #22: every TSS proportion is below 0.999999, yet features with raw counts above it must survive.
    res = _maaslin3_shim_fit(maaslin3_shim, tmp_path, "--zero-threshold", "0.999999", low=True)
    assert {"f_drop", "f_inv", "f_m1", "f_m2", "f_m3"} <= set(res.index)
    assert res["effect"].notna().any()
    assert "f_low" in (tmp_path / "out" / "warnings.txt").read_text()
    assert (tmp_path / "out" / "maaslin3_all_results.tsv").is_file()

    # All-zero after --zero-threshold fails cleanly with an informative message.
    (tmp_path / "zero").mkdir()
    proc = _maaslin3_shim_fit(maaslin3_shim, tmp_path / "zero", "--zero-threshold", "1000", expect_ok=False)
    assert proc.returncode != 0
    assert "zero-threshold" in proc.stderr


def test_maaslin3_effect_is_the_tested_median_contrast(maaslin3_shim, tmp_path):
    # #23: the raw TSS slope of f_inv is positive, but the effect tested against the median is negative.
    res = _maaslin3_shim_fit(maaslin3_shim, tmp_path)
    assert res.loc["f_inv", "effect"] < -0.5
    assert res.loc["f_inv", "p"] < 1


@pytest.mark.parametrize("adjust", ["fdr", "none"])
def test_maaslin3_p_adjust_feeds_only_the_scripts_own_adjustment(maaslin3_shim, tmp_path, adjust):
    # #30: maaslin3() refuses "fdr" and "none" as `correction`; the script must still adjust with them.
    res = _maaslin3_shim_fit(maaslin3_shim, tmp_path, "--p-adjust", adjust)
    p = res["p"].dropna()
    assert len(p) >= 2
    assert np.allclose(res.loc[p.index, "q"], da.p_adjust(p.to_numpy(), adjust))


def test_maaslin3_accepts_every_r_p_adjust_method(maaslin3_shim, tmp_path):
    # #30: the same --p-adjust values as the other three methods (all of R's p.adjust.methods).
    rscript, env = maaslin3_shim
    _maaslin3_shim_fit(maaslin3_shim, tmp_path)
    methods = subprocess.check_output([rscript, "--vanilla", "-e", 'cat(p.adjust.methods, sep="\\n")'],
                                      text=True).splitlines()
    rows = [dict(job_id=m, outdir=str(tmp_path / m), counts=str(tmp_path / "counts.tsv"),
                 metadata=str(tmp_path / "meta.tsv"), group="group", reference_level="ctrl", p_adjust=m)
            for m in methods]
    proc, outcomes = da.run_r_batch(
        rscript, rb.SCRIPTS["maaslin3"], tmp_path / "batch.tsv", rows,
        sub_run=lambda cmd, **kw: subprocess.run(cmd, env=env, **kw))
    assert proc.returncode == 0, proc.stderr
    assert outcomes == {m: ("ok", "") for m in methods}


def test_maaslin3_withholds_uncertainty_and_unassessed_directions(maaslin3_shim, tmp_path):
    res = _maaslin3_shim_fit(maaslin3_shim, tmp_path)
    # #63: the package's stderr belongs to the original coefficient, not to the median contrast behind p.
    assert res["p"].notna().any()
    assert res[["stat", "se", "ci_low", "ci_high"]].isna().all().all()
    assert "contrast variance unavailable" in res["effect_definition"].iloc[0]
    # #64: no p-value (f_m2) or no tested median (f_m3) leaves no effect, so no direction for concordance.
    assert res.loc[["f_m2", "f_m3"], ["effect", "p", "q"]].isna().all().all()
    primary = {"maaslin3": res.reset_index(), "linda": res.reset_index().assign(effect=1.0, q=0.01)}
    conc, _ = rb.concordance_table(primary, ["linda", "maaslin3"], 0.05, {})
    conc = conc.set_index("feature_id")
    assert conc.loc[["f_m2", "f_m3"], "sign_maaslin3"].isna().all()
    assert (conc.loc[["f_m2", "f_m3"], "n_methods_tested"] == 1).all()
