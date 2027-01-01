"""--engine native: the um-em Rust helper against the Python EM, through the same public entry points.

The two engines share the model, the start, the SQUAREM scheme, the stop test and the tolerances; the order of
floating-point sums and the random stream differ. So the tests ask for agreement, not for equal bytes:
  - expected counts: both fits are certified within em.DUAL_TOL nats of the maximum, so their log-likelihoods
    differ by at most DUAL_TOL; counts agree within COUNT_TOL reads at the default tolerance and within TIGHT_TOL
    when both engines are run to a 1e-10 certificate (flat, non-identified directions excepted);
  - totals, reconciliation and everything the EM does not produce: exact / byte-identical;
  - random draws: reproducible for a seed whatever the thread count, and statistically equal to the Python
    engine's (means within Z standard errors, variances within VAR_RATIO) with fixed seeds.
Tests that need the helper are skipped when it is not built.
"""
import itertools
import math
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import cli, da, em, manifest, native, panel, taxa, taxa_uncertainty, uncertainty
from unclassified_meta import fragments as fr
from unclassified_meta.config import Sample

import test_taxa_uncertainty as ttu
import test_uncertainty as tu
from test_em_merge import quant as merge_quant
from test_em_panel import fake_bowtie2
from test_em_taxa import em_file
from test_panel_units import sam
from test_ported_units import fastq, taxonomy_files
from test_review_fixes import HAVE_PANEL_TOOLS, tiny_run

HELPER = native.find(em.NATIVE_TOOL)
needs_helper = pytest.mark.skipif(
    HELPER is None, reason="um-em is not built (cargo build --release --locked -p um-em --manifest-path "
                           "native/Cargo.toml, or set UNCLASSIFIED_META_NATIVE_DIR)")

COUNT_TOL = 0.25       # reads, default tolerance (the largest difference measured on the README input is 0.028)
TIGHT_TOL = 1e-5       # reads, both engines certified within 1e-10 nats
Z = 5.0                # standard errors allowed between two Monte Carlo means
VAR_RATIO = (0.6, 1 / 0.6)


def loglik(classes: dict, fit: em.Fit) -> float:
    c = em._Classes(classes)
    return c.loglik(np.array([fit.theta.get(t, 0.0) for t in c.targets]))


def both(classes: dict, **kw) -> tuple[em.Fit, em.Fit]:
    py = em.expected_counts(classes, **kw)
    with em.use_engine("native"):
        return py, em.expected_counts(classes, **kw)


def random_classes(seed: int, n_feat: int = 120, groups: int = 6, size: int = 9) -> dict:
    """Unique reads, zero-count features, crossing groups and laminar pairs, as in the README's synthetic input."""
    rng = np.random.default_rng(seed)
    feats = [f"F{i:03d}" for i in range(n_feat)]
    ab = rng.lognormal(0, 2, n_feat)
    ab[rng.random(n_feat) < 0.1] = 0
    classes = {(f,): int(a * 20) + 1 for f, a in zip(feats, ab) if a}
    for g in range(groups):
        members = list(range(g * size, (g + 1) * size))
        for a in range(size - 1):
            classes[(feats[members[a]], feats[members[a + 1]])] = int(rng.integers(1, 200))
        for _ in range(size):
            k = tuple(sorted(feats[j] for j in rng.choice(members, int(rng.integers(3, 6)), replace=False)))
            classes[k] = classes.get(k, 0) + int(rng.integers(1, 100))
    for j in range(groups * size, n_feat - 1, 2):
        classes[(feats[j], feats[j + 1])] = int(rng.integers(1, 150))
    return classes


# ---------------------------------------------------------------- selection (no helper needed)

def test_the_default_engine_is_python_and_never_starts_a_helper(monkeypatch):
    def refuse(*a, **k):
        raise AssertionError("the default engine started a helper")
    monkeypatch.delenv(em.ENV_ENGINE, raising=False)
    monkeypatch.setattr(em.subprocess, "run", refuse)
    assert em.engine() == "python" and em.engine_record() == {"engine": "python"}
    mapped = {k: v for k, v in tu.CLASSES["s1"].items() if k}
    fit = em.expected_counts(mapped)
    assert fit.converged
    assert len(em.imputations(mapped, fit, 2, np.random.default_rng(1))) == 2


def test_native_without_the_helper_fails_with_a_clear_message_and_does_not_fall_back(monkeypatch, tmp_path):
    monkeypatch.setenv(native.ENV_SWITCH, "0")
    with pytest.raises(RuntimeError, match="needs the um-em helper"):
        em.set_engine("native")
    assert em.engine() == "python"
    q = tu.quant(tmp_path)
    rc = cli.main(["em-uncertainty", "--quant", str(q), "-o", str(tmp_path / "unc"), "--bootstraps", "2",
                   "--realizations", "1", "--engine", "native"])
    assert rc == 1 and not (tmp_path / "unc" / manifest.NAME).exists()
    with pytest.raises(ValueError, match="choose one of"):
        em.set_engine("rust")


def test_use_engine_puts_the_previous_engine_back(monkeypatch):
    monkeypatch.setattr(em, "native_binary", lambda: Path("um-em"))
    monkeypatch.delenv(em.ENV_ENGINE, raising=False)
    with em.use_engine("native"):
        assert em.engine() == "native"
        with em.use_engine("python"):
            assert em.engine() == "python"
        assert em.engine() == "native"
    assert em.engine() == "python"


# ---------------------------------------------------------------- the helper itself

@needs_helper
def test_version_and_a_failing_helper_raises_with_its_message():
    done = subprocess.run([str(HELPER), "--version"], capture_output=True, text=True, check=True)
    assert re.fullmatch(r"um-em \d+\.\d+\.\d+", done.stdout.strip())
    bad = subprocess.run([str(HELPER), "fit"], input="not a job\n", capture_output=True, text=True)
    assert bad.returncode != 0 and "um-em 1" in bad.stderr
    with em.use_engine("native"):
        with pytest.raises(ValueError, match="whole, non-negative"):
            em.expected_counts({("A",): 1.5, ("A", "B"): 2})
        with pytest.raises(ValueError, match="distinct candidates"):
            em.expected_counts({("A", "A"): 2})
        assert em.engine_record()["engine_native"]["helper"] == done.stdout.strip()


# ---------------------------------------------------------------- expected counts

IDENTIFIED = {
    "one shared class (laminar)": {("A",): 30, ("B",): 10, ("A", "B"): 40},
    "nested classes (laminar)": {("A",): 20, ("B",): 10, ("C",): 20, ("A", "B"): 30, ("A", "B", "C"): 12},
    "a single class": {("A", "B", "C"): 9},
    "one unique class": {("A",): 7},
    "crossing": {k: v for k, v in tu.CLASSES["s1"].items() if k},
    "crossing, zero-count classes and features": {("A",): 200, ("B",): 0, ("A", "B"): 100, ("C",): 50,
                                                  ("B", "D"): 40, ("A", "D"): 20, ("E",): 0, ("E", "F"): 0},
    "one feature takes everything": {("A",): 10, ("A", "B"): 30, ("A", "C"): 5, ("A", "B", "C"): 4},
    "dominant taxon": {("A",): 10**6, ("B",): 1, ("A", "B"): 10**5, ("B", "C"): 7, ("A", "C"): 3, ("C",): 2},
    "test_em_fast: tiny unique support": {("A",): 0.5e6, ("A", "B", "C"): 1e5, ("B", "D"): 10, ("C", "D"): 15,
                                           ("D",): 1},
    "test_em_fast: crossing with one unique read set": {("A", "B"): 1_000, ("C", "D"): 500, ("A", "C"): 20,
                                                        ("B", "D"): 1, ("A",): 3},
}
FLAT = {       # an interior optimum that the data do not identify: only the likelihood and the margins are compared
    "test_em_fast: high depth crossing margins": {("A", "B"): 10**9, ("C", "D"): 5 * 10**8, ("A", "C"): 20,
                                                  ("B", "D"): 1},
    "test_em_fast: newton polish on a flat likelihood": {("A", "X", "B"): 10**9, ("C", "D"): 10**6,
                                                         ("A", "X", "C"): 20, ("B", "D"): 1},
}


@needs_helper
@pytest.mark.parametrize("name", list(IDENTIFIED))
def test_expected_counts_agree_within_the_certified_tolerance(name):
    classes = {k: v for k, v in IDENTIFIED[name].items() if k}
    py, rs = both(classes)
    live = {k: v for k, v in classes.items() if v}
    assert py.converged and rs.converged
    assert set(rs.counts) == set(py.counts)
    assert sum(rs.counts.values()) == pytest.approx(sum(live.values()), rel=1e-12)
    assert abs(loglik(live, rs) - loglik(live, py)) <= em.DUAL_TOL + 1e-9
    assert max(abs(rs.counts[t] - py.counts[t]) for t in py.counts) <= COUNT_TOL
    assert all((rs.counts[t] == 0) == (py.counts[t] == 0) for t in py.counts)      # exact zeros stay exact zeros
    assert rs.theta == pytest.approx({t: v / sum(live.values()) for t, v in rs.counts.items()})


@needs_helper
@pytest.mark.parametrize("name", list(FLAT))
def test_slow_high_depth_fits_are_certified_by_the_native_engine_too(name):
    classes = FLAT[name]
    py, rs = both(classes)
    assert py.converged and rs.converged
    assert loglik(classes, rs) >= loglik(classes, py) - em.DUAL_TOL - 1e-9
    c = em._Classes(classes)                                  # the Python certificate accepts the native solution
    theta = np.array([rs.theta[t] for t in c.targets])
    s = c.sums(theta)
    assert em._dual_gap(c, theta, s, em._grad(c, theta, s), em.DUAL_TOL) <= em.DUAL_TOL * (1 + 1e-6)
    assert sum(rs.counts.values()) == pytest.approx(sum(classes.values()), rel=1e-12)
    if "X" in rs.theta:
        assert rs.theta["A"] == pytest.approx(rs.theta["X"], abs=1e-12)           # exchangeable targets stay equal
    else:
        assert rs.theta["A"] + rs.theta["C"] == pytest.approx(20 / 21, abs=0.001)
        assert rs.theta["A"] + rs.theta["C"] == pytest.approx(py.theta["A"] + py.theta["C"], abs=1e-6)


@needs_helper
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_a_randomized_larger_case_agrees_and_tightens_with_the_tolerance(seed):
    classes = random_classes(seed)
    py, rs = both(classes)
    assert py.converged and rs.converged and set(py.counts) == set(rs.counts)
    assert abs(loglik(classes, rs) - loglik(classes, py)) <= em.DUAL_TOL + 1e-9
    assert max(abs(rs.counts[t] - py.counts[t]) for t in py.counts) <= COUNT_TOL
    assert sum(rs.counts.values()) == pytest.approx(sum(classes.values()), rel=1e-12)
    py, rs = both(classes, gap_tol=1e-10, dual_tol=1e-10)
    assert py.converged and rs.converged
    assert max(abs(rs.counts[t] - py.counts[t]) for t in py.counts) <= TIGHT_TOL


@needs_helper
def test_the_native_fit_does_not_depend_on_class_order_or_on_the_stop_options():
    classes = random_classes(4)
    with em.use_engine("native"):
        a = em.expected_counts(classes)
        b = em.expected_counts(dict(reversed(list(classes.items()))))
        loose = em.expected_counts(classes, dual_tol=None)
        capped = em.expected_counts(classes, max_iter=1)
    assert a.counts == b.counts and a.iterations == b.iterations
    assert loose.converged and loose.iterations <= a.iterations             # gap_tol 0.5 alone stops earlier
    assert not capped.converged and capped.iterations == 1


# ---------------------------------------------------------------- realizations and bootstrap

def moments(rows: list, key) -> tuple[float, float]:
    x = np.array([r.get(key, 0) for r in rows], dtype=float)
    return float(x.mean()), float(x.var(ddof=1))


@needs_helper
def test_native_imputations_keep_every_read_and_are_reproducible_from_the_callers_generator():
    classes = {k: v for k, v in tu.CLASSES["s1"].items() if k}
    with em.use_engine("native"):
        a = em.imputations(classes, None, 6, np.random.default_rng([3, 2, 0]))
        b = em.imputations(classes, None, 6, np.random.default_rng([3, 2, 0]))
        c = em.imputations(classes, None, 6, np.random.default_rng([3, 2, 1]))
        assert em.imputations(classes, None, 0, np.random.default_rng(1)) == []
        assert em.imputations({}, None, 2, np.random.default_rng(1)) == [{}, {}]
    assert a == b and a != c
    for d in a:
        assert sum(d.values()) == sum(classes.values())
        assert all(isinstance(v, int) and v > 0 for v in d.values())
        assert d["ns|A|same"] >= 200 and d["ns|C|same"] == 50


@needs_helper
def test_native_imputations_follow_the_exact_posterior_of_one_shared_class():
    # shares ~ Dirichlet(0.5 + 30, 0.5 + 10); the 40 shared reads are binomial given the share (beta-binomial)
    with em.use_engine("native"):
        draws = em.imputations({("A",): 30, ("B",): 10, ("A", "B"): 40}, None, 4000, np.random.default_rng(5))
    a, b, n = 30.5, 10.5, 40.0
    mean, var = 30 + n * a / (a + b), n * a * b * (a + b + n) / ((a + b) ** 2 * (a + b + 1))
    m, v = moments(draws, "A")
    assert abs(m - mean) <= Z * math.sqrt(var / 4000)
    assert VAR_RATIO[0] <= v / var <= VAR_RATIO[1]


@needs_helper
def test_bootstrap_and_realizations_agree_statistically_between_the_engines():
    classes = tu.CLASSES["s1"]
    n_boot = n_real = 400
    task = ("s1", 0, classes, 11, n_boot, n_real)
    py = uncertainty._sample_task(task)
    with em.use_engine("native"):
        rs = uncertainty._sample_task(task, 3)
    assert rs["total"] == py["total"] and rs["not_converged"] == py["not_converged"] == 0
    assert rs["em"] == pytest.approx(py["em"], abs=COUNT_TOL)
    total = sum(classes.values())
    for kind, n in (("boot", n_boot), ("real", n_real)):
        assert len(rs[kind]) == n
        for f in tu.FEATURES + [tu.DECOY]:
            (m1, v1), (m2, v2) = moments(py[kind], f), moments(rs[kind], f)
            assert abs(m1 - m2) <= Z * math.sqrt((v1 + v2) / n) + 1e-9, (kind, f, m1, m2)
            if v1 > 0 or v2 > 0:
                assert VAR_RATIO[0] <= v2 / v1 <= VAR_RATIO[1], (kind, f, v1, v2)
    # C has unique reads only: its bootstrap count is Binomial(input fragments, 50 / input fragments) exactly
    m, v = moments(rs["boot"], "ns|C|same")
    var = total * (50 / total) * (1 - 50 / total)
    assert abs(m - 50) <= Z * math.sqrt(var / n_boot) and VAR_RATIO[0] <= v / var <= VAR_RATIO[1]
    for r in rs["boot"]:                                   # a replicate keeps at most the input fragments
        assert sum(r.values()) <= total + 1e-6
    for r in rs["real"]:                                   # a realization keeps every mapped fragment, in whole reads
        assert sum(r.values()) == total - classes[()] and r["ns|C|same"] == 50


# ---------------------------------------------------------------- em-uncertainty

def files(folder: Path) -> dict:
    return {str(p.relative_to(folder)): p.read_bytes() for p in sorted(folder.rglob("*.tsv"))}


def frame(path: Path) -> pd.DataFrame:
    skip = sum(1 for line in open(path) if line.startswith("#"))
    return pd.read_csv(path, sep="\t", skiprows=skip)


@needs_helper
@pytest.mark.parametrize("single", [False, True])
def test_em_uncertainty_native_end_to_end(tmp_path, monkeypatch, single):
    if single:
        monkeypatch.setattr(tu, "CLASSES", {"s1": tu.CLASSES["s1"]})
    q = tu.quant(tmp_path)
    py = uncertainty.run(q, tmp_path / "py", bootstraps=6, realizations=4, seed=5)
    argv = ["em-uncertainty", "--quant", str(q), "--bootstraps", "6", "--realizations", "4", "--seed", "5"]
    assert cli.main([*argv, "-o", str(tmp_path / "n1"), "--engine", "native"]) == 0
    assert cli.main([*argv, "-o", str(tmp_path / "n3"), "--engine", "native", "--threads", "3"]) == 0
    assert cli.main([*argv[:-1], "6", "-o", str(tmp_path / "n_seed"), "--engine", "native"]) == 0
    assert em.engine() == "python"                               # the command's engine does not leak
    n1, n3, other = files(tmp_path / "n1"), files(tmp_path / "n3"), files(tmp_path / "n_seed")
    reference = files(py)
    assert n1 == n3                                              # same bytes for any thread count
    assert n1["bootstrap/counts_001.tsv"] != other["bootstrap/counts_001.tsv"]
    assert set(n1) == set(reference)                             # same files
    for name in reference:                                       # same schema
        assert list(frame(tmp_path / "n1" / name).columns) == list(frame(py / name).columns), name
    for name in ("unique_counts.tsv", "aggregated_unique_counts.tsv", "aggregated_groups.tsv"):
        assert n1[name] == reference[name], name                 # nothing the EM does not produce changes
    a, b = frame(tmp_path / "n1/em_expected_counts.tsv"), frame(py / "em_expected_counts.tsv")
    assert list(a["feature_id"]) == list(b["feature_id"])
    assert np.abs(a.drop(columns="feature_id").to_numpy() - b.drop(columns="feature_id").to_numpy()).max() <= COUNT_TOL
    sa, sb = frame(tmp_path / "n1/em_assignment_uncertainty.tsv"), frame(py / "em_assignment_uncertainty.tsv")
    for col in ("feature_id", "sample", "unique", "shared", "even_split", "any_candidate"):
        assert list(sa[col]) == list(sb[col]), col               # non-random, non-EM columns are the same
    classes = panel.read_class_tables(q)[0]
    for r in range(1, 5):                                        # realizations keep every mapped fragment
        real = frame(tmp_path / f"n1/realizations/counts_{r:03d}.tsv").set_index("feature_id")
        assert (real.dtypes == np.int64).all()
        for s in real.columns:                                   # features get every read no decoy can claim
            is_decoy = lambda t: t.startswith(fr.DECOY_PREFIX) or t == tu.DECOY      # noqa: E731
            mapped = sum(v for k, v in classes[s].items() if k)
            any_decoy = sum(v for k, v in classes[s].items() if k and any(is_decoy(t) for t in k))
            only_decoy = sum(v for k, v in classes[s].items() if k and all(is_decoy(t) for t in k))
            assert mapped - any_decoy <= real[s].sum() <= mapped - only_decoy
    rec, ref = uncertainty.verify_uncertainty(tmp_path / "n1"), uncertainty.verify_uncertainty(py)
    assert ref["engine"] == "python" and "engine_native" not in ref and ref["rng"] == uncertainty.RNG_DESCRIPTION
    assert rec["engine"] == "native" and rec["rng"] == uncertainty.NATIVE_RNG_DESCRIPTION
    info = rec["engine_native"]
    assert info["helper"].startswith("um-em ") and "Pcg64" in info["generator"]
    assert info["tolerance"]["dual_tol"] == em.DUAL_TOL and info["seed_derivation"] and info["sampling"]
    assert rec["seed"] == 5 and rec["bootstraps"] == 6 and rec["samples"] == ref["samples"]


# ---------------------------------------------------------------- taxa-table and taxa-uncertainty

@needs_helper
def test_taxa_table_em_native_agrees_closes_the_ledger_and_records_the_engine(tmp_path):
    nodes, names = taxonomy_files(tmp_path)
    out = {}
    for engine in em.ENGINES:
        out[engine] = tmp_path / engine
        with em.use_engine(engine):
            taxa.build_table_from_per_read({"s": em_file(tmp_path)}, out[engine], nodes, names, "S", ("Viruses",),
                                           "t", 0, 0, assign="em", imputations=4, seed=3)
    py, rs = out["python"], out["native"]
    c_py, c_rs = frame(py / "counts.tsv"), frame(rs / "counts.tsv")
    assert list(c_py["feature_id"]) == list(c_rs["feature_id"])
    assert np.abs(c_py["s"] - c_rs["s"]).max() <= 1e-4
    assert c_rs.set_index("feature_id")["s"]["t|562|S"] == pytest.approx(18, abs=1e-4)
    for name in ("unique_counts.tsv", taxa.TAXA_CLASS_ARTIFACT, "features.tsv"):
        assert (py / name).read_bytes() == (rs / name).read_bytes(), name
    l_py, l_rs = frame(py / "ledger.tsv").iloc[0], frame(rs / "ledger.tsv").iloc[0]
    assert sum(l_rs[k] for k in taxa.LEDGER_COLS[1:]) == pytest.approx(l_rs.input_fragments, abs=1e-6)
    for col in ("input_fragments", "unclassified", "below_threshold", "reads_shared_by_em", "assignment"):
        assert l_py[col] == l_rs[col], col
    assert l_rs.dropped_lineages == pytest.approx(l_py.dropped_lineages, abs=1e-4)
    for m in range(1, 5):                                  # every imputation is a whole-read table that closes
        ic = frame(rs / f"imputations/counts_{m:03d}.tsv")
        il = frame(rs / f"imputations/ledger_{m:03d}.tsv").iloc[0]
        assert ic["s"].dtype == np.int64
        assert il.kept_at_rank == ic["s"].sum()
        assert il.kept_at_rank + il.dropped_lineages + il.unresolved_above_rank + il.unclassified \
            + il.below_threshold == il.input_fragments
    rec_py, rec_rs = manifest.verify(py), manifest.verify(rs)
    assert rec_py["engine"] == "python" and rec_rs["engine"] == "native"
    assert rec_rs["engine_native"]["helper"].startswith("um-em ") and rec_rs["assignment"] == "em"
    lca = tmp_path / "lca"                                 # LCA runs no EM: nothing to record, same bytes
    with em.use_engine("native"):
        taxa.build_table_from_per_read({"s": em_file(tmp_path)}, lca, nodes, names, "S", ("Viruses",), "t")
    assert "engine" not in manifest.verify(lca)
    assert frame(lca / "counts.tsv").set_index("feature_id")["s"].to_dict() == {"t|562|S": 9, "t|564|S": 1}


@needs_helper
def test_taxa_uncertainty_native_unmerged_and_single_sample(tmp_path):
    nodes, names, inputs, ms, mh = ttu._make_unmerged_per_read_pair(tmp_path)
    for label, chosen in (("two", inputs), ("one", {"S1": inputs["S1"]})):
        tdir, ndir = tmp_path / f"taxa_{label}", tmp_path / f"taxa_native_{label}"
        taxa.build_table_from_per_read(chosen, tdir, nodes, names, rank="S", drop=("Viruses",), min_score=ms,
                                       min_hitlen=mh, assign="em")
        with em.use_engine("native"):                      # each engine reads the tables it made itself
            taxa.build_table_from_per_read(chosen, ndir, nodes, names, rank="S", drop=("Viruses",), min_score=ms,
                                           min_hitlen=mh, assign="em")
        py = taxa_uncertainty.run(tdir, tmp_path / f"py_{label}", bootstraps=6, realizations=4, seed=3)
        argv = ["taxa-uncertainty", "--taxa-table", str(ndir), "--bootstraps", "6", "--realizations", "4",
                "--seed", "3", "--engine", "native"]
        assert cli.main([*argv, "-o", str(tmp_path / f"n1_{label}"), "--threads", "1"]) == 0
        assert cli.main([*argv, "-o", str(tmp_path / f"n4_{label}"), "--threads", "4"]) == 0
        n1, n4, ref = files(tmp_path / f"n1_{label}"), files(tmp_path / f"n4_{label}"), files(py)
        assert n1 == n4 and set(n1) == set(ref)
        for name in ("unique_counts.tsv", "features.tsv"):
            assert n1[name] == ref[name], name
        for name in ref:
            assert list(frame(tmp_path / f"n1_{label}" / name).columns) == list(frame(py / name).columns), name
        a = frame(tmp_path / f"n1_{label}/em_expected_counts.tsv").set_index("feature_id")
        b = frame(py / "em_expected_counts.tsv").set_index("feature_id")
        assert np.abs(a.to_numpy() - b.to_numpy()).max() <= COUNT_TOL
        led = frame(tdir / "ledger.tsv").set_index("sample")
        for r in range(1, 5):                              # the realization of a sample holds its kept reads
            real = frame(tmp_path / f"n1_{label}/realizations/counts_{r:03d}.tsv").set_index("feature_id")
            for s in real.columns:
                assert real[s].sum() == pytest.approx(led.loc[s, "kept_at_rank"], abs=1e-3)
        rec = manifest.verify(tmp_path / f"n1_{label}")
        assert rec["engine"] == "native" and rec["reads_scope"] == "taxa_only" and rec["bootstrap_not_converged"] == 0
        assert manifest.verify(py)["engine"] == "python"
        sup = frame(tmp_path / f"n1_{label}/assignment_support.tsv").set_index("feature_id")
        assert sup.loc["taxid|203|S", "unique_total"] == 0 and sup.loc["taxid|203|S", "assignment_confidence"] == "low"


def merged_unclassified(tmp_path):
    nodes, names, inputs, ms, mh = ttu._make_unmerged_per_read_pair(tmp_path)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read(inputs, tdir, nodes, names, rank="S", drop=(), min_score=ms, min_hitlen=mh,
                                   assign="em")
    led = pd.read_csv(tdir / "ledger.tsv", sep="\t").set_index("sample")
    summ = tmp_path / "input_summary.tsv"
    pd.DataFrame({"sample": ["S1", "S2"], "total_reads": [int(led.loc[s, "input_fragments"]) for s in ("S1", "S2")],
                  "unclassified_reads": [15, 15]}).to_csv(summ, sep="\t", index=False)
    pf1, pf2 = "p|V1|same", "p|V2|same"
    p_cls = {"S1": {(pf1,): 6, (pf2,): 4, (pf1, pf2): 3, (): 2}, "S2": {(pf1,): 5, (pf2,): 3, (pf1, pf2): 4, (): 3}}
    qdir = ttu._sealed_panel_quant(tmp_path, ["S1", "S2"], [pf1, pf2], p_cls, ambiguous="em",
                                   reads_scope="unclassified", input_summary=summ)
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{pf1}\t201\n{pf2}\t\n")
    merged = tmp_path / "merged"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", merged, panel_taxonomy=ptax, nodes=nodes,
                          names=names)
    return merged, pf2


def merged_all(tmp_path):
    nodes, names, inputs, ms, mh = ttu._make_unmerged_per_read_pair(tmp_path)
    tdir = tmp_path / "taxa_all"
    taxa.build_table_from_per_read(inputs, tdir, nodes, names, rank="S", panel_lineage=("Viruses",), min_score=ms,
                                   min_hitlen=mh, assign="em")
    led = pd.read_csv(tdir / "ledger.tsv", sep="\t").set_index("sample")
    pf = "p|VirusX|same"
    p_cls = {s: {(pf,): n, (): int(led.loc[s, "input_fragments"]) - n} for s, n in (("S1", 20), ("S2", 15))}
    qdir = ttu._sealed_panel_quant(tmp_path, ["S1", "S2"], [pf], p_cls, ambiguous="ledger", reads_scope="all",
                                   with_classes=False)
    merged = tmp_path / "merged_all"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", merged)
    return merged, pf


@needs_helper
@pytest.mark.parametrize("build, scope", [(merged_unclassified, "unclassified"), (merged_all, "all")])
def test_taxa_uncertainty_native_merged_tables(tmp_path, build, scope):
    (tmp_path / "python_tables").mkdir()
    (tmp_path / "native_tables").mkdir()
    py_merged, panel_feature = build(tmp_path / "python_tables")
    py = taxa_uncertainty.run(py_merged, tmp_path / "py", bootstraps=300, realizations=6, seed=2, threads=2)
    with em.use_engine("native"):                          # each engine reads the tables it made itself
        merged, _ = build(tmp_path / "native_tables")
        n1 = taxa_uncertainty.run(merged, tmp_path / "n1", bootstraps=300, realizations=6, seed=2, threads=1)
        n3 = taxa_uncertainty.run(merged, tmp_path / "n3", bootstraps=300, realizations=6, seed=2, threads=3)
    assert files(n1) == files(n3) and set(files(n1)) == set(files(py))
    assert (n1 / "unique_counts.tsv").read_bytes() == (py / "unique_counts.tsv").read_bytes()
    rec = manifest.verify(n1)
    assert rec["engine"] == "native" and rec["merged"] is True and rec["reads_scope"] == scope
    a = frame(n1 / "em_expected_counts.tsv").set_index("feature_id")
    b = frame(py / "em_expected_counts.tsv").set_index("feature_id")
    assert list(a.index) == list(b.index) and np.abs(a.to_numpy() - b.to_numpy()).max() <= COUNT_TOL
    mc = frame(merged / "counts.tsv").set_index("feature_id")
    assert np.allclose(a.loc[mc.index].to_numpy(), mc.to_numpy(), atol=1e-2)    # the merged table is reconstructed
    ab_py = frame(py / "em_bootstrap_abundance.tsv").set_index(["feature_id", "sample"])
    ab_rs = frame(n1 / "em_bootstrap_abundance.tsv").set_index(["feature_id", "sample"])
    assert list(ab_py.index) == list(ab_rs.index)
    se = np.sqrt((ab_py["boot_sd"] ** 2 + ab_rs["boot_sd"] ** 2) / 300)
    assert (np.abs(ab_py["boot_mean"] - ab_rs["boot_mean"]) <= Z * se + 1e-6).all()
    seen = ab_py["boot_sd"] > 0
    ratio = (ab_rs["boot_sd"][seen] / ab_py["boot_sd"][seen]) ** 2
    assert ((ratio >= VAR_RATIO[0]) & (ratio <= VAR_RATIO[1])).all()
    assert ab_rs.loc[(panel_feature, "S1"), "boot_sd"] > 0                     # the panel side is resampled too
    for r in range(1, 7):
        real_py = frame(py / f"realizations/counts_{r:03d}.tsv").set_index("feature_id")
        real_rs = frame(n1 / f"realizations/counts_{r:03d}.tsv").set_index("feature_id")
        assert (real_rs.sum() == real_py.sum()).all()                           # every fragment once, both engines


# ---------------------------------------------------------------- panel-quant

@needs_helper
@pytest.mark.skipif(not HAVE_PANEL_TOOLS, reason="bowtie2 / seqkit not on PATH (activate the environment)")
def test_panel_quant_em_native_agrees_and_keeps_every_fragment(tmp_path, monkeypatch):
    run, _ = tiny_run(tmp_path)
    p = panel.build_panel(run, tmp_path / "panel", ["virus"], [], None, None, None, threads=1)
    s2f = panel.load_seq2feature(p)
    targets = sorted({(seq, f) for seq, f in s2f.items() if not f.startswith(fr.DECOY_PREFIX)}, key=lambda x: x[1])
    feats = sorted({f for _, f in targets})
    if len(feats) < 2:
        pytest.skip("the tiny panel has fewer than two features")
    seq_a = next(s for s, f in targets if f == feats[0])
    seq_b = next(s for s, f in targets if f == feats[1])
    names = (f"r{i}" for i in itertools.count())
    lines = ([sam(next(names), 0, seq_a) for _ in range(30)] + [sam(next(names), 0, seq_b) for _ in range(10)]
             + [l for _ in range(20) for n in [next(names)] for l in (sam(n, 0, seq_a, -2), sam(n, 256, seq_b, -2))]
             + [sam(next(names), 4, "*") for _ in range(5)])
    monkeypatch.setattr(panel, "run_bowtie2", fake_bowtie2(lines))
    fastq(tmp_path / "r.fastq.gz", "ab")
    samples = [Sample("s1", tmp_path / "r.fastq.gz")]
    out = {}
    for engine in em.ENGINES:
        out[engine] = tmp_path / f"q_{engine}"
        with em.use_engine(engine):
            panel.quantify(p, samples, out[engine], threads=1, ambiguous="em", imputations=4, seed=2)
    py, rs = out["python"], out["native"]
    c_py = frame(py / "counts.tsv").set_index("feature_id")["s1"]
    c_rs = frame(rs / "counts.tsv").set_index("feature_id")["s1"]
    assert list(c_py.index) == list(c_rs.index) and np.abs(c_py - c_rs).max() <= 1e-6
    assert c_rs[feats[0]] == pytest.approx(45, abs=1e-3) and c_rs[feats[1]] == pytest.approx(15, abs=1e-3)
    for name in ("unique_counts.tsv", "features.tsv", *panel.CLASS_ARTIFACTS):
        assert (py / name).read_bytes() == (rs / name).read_bytes(), name
    led = frame(rs / "ledger.tsv").iloc[0]
    cols = [c for c in led.index if c not in ("sample", "paired", "input_fragments", "wall_s", "max_rss_gb")]
    assert sum(led[c] for c in cols) == pytest.approx(led.input_fragments, abs=1e-6)
    assert led[fr.AMBIGUOUS] == 0 and led[fr.UNMAPPED] == 5
    rec_py, rec_rs = manifest.verify(py, "provenance.json"), manifest.verify(rs, "provenance.json")
    assert rec_py["engine"] == "python" and rec_rs["engine"] == "native"
    assert rec_rs["engine_native"]["helper"].startswith("um-em ") and rec_rs["em"]["s1"]["converged"]
    assert rec_rs["em"]["s1"]["shared_fragments"] == rec_py["em"]["s1"]["shared_fragments"] == 20
    for m in range(1, 5):
        ic = frame(rs / f"imputations/counts_{m:03d}.tsv").set_index("feature_id")["s1"]
        il = frame(rs / f"imputations/ledger_{m:03d}.tsv").iloc[0]
        assert ic.sum() == 60 == il.assigned_to_features and il.input_fragments == 65 and il[fr.UNMAPPED] == 5
        assert 30 <= ic[feats[0]] <= 50
    ledger = tmp_path / "q_ledger"                        # the ledger policy runs no EM: nothing recorded
    with em.use_engine("native"):
        panel.quantify(p, samples, ledger, threads=1)
    assert "engine" not in manifest.verify(ledger, "provenance.json")


# ---------------------------------------------------------------- da --imputations (Rubin's rules)

@needs_helper
def test_da_imputations_pools_native_tables_like_python_ones(tmp_path, monkeypatch):
    """ANCOM-BC2 is replaced by a stub (as in test_em_da) whose estimate is a fixed function of the count table
    it is given, so the pooled result depends on the imputations only."""
    nodes, names = taxonomy_files(tmp_path)
    m = 40
    meta = tmp_path / "meta.tsv"
    meta.write_text("sample\tgroup\ns\tA\n")

    def run(cmd, capture_output=True, text=True):
        o = Path(cmd[cmd.index("--outdir") + 1])
        counts = pd.read_csv(cmd[cmd.index("--counts") + 1], sep="\t").set_index("feature_id")["s"]
        lfc = math.log((counts.get("t|562|S", 0) + 1) / (counts.get("t|564|S", 0) + 1))
        pd.DataFrame({"feature_id": counts.index, "label": "x", "lfc_(Intercept)": 0.0, "se_(Intercept)": 1,
                      "lfc_groupB": lfc, "se_groupB": 0.2, "diff_groupB": "TRUE", "passed_ss_groupB": "TRUE",
                      "diff_robust_groupB": "TRUE"}).to_csv(o / "ancombc2_results.tsv", sep="\t", index=False)
        return subprocess.CompletedProcess(cmd, 0, "", "")
    for engine in em.ENGINES:                             # the tables first: the stub below replaces subprocess.run
        work = tmp_path / engine
        work.mkdir()
        with em.use_engine(engine):
            taxa.build_table_from_per_read({"s": em_file(tmp_path)}, work / "taxa", nodes, names, "S", ("Viruses",),
                                           "t", 0, 0, assign="em", imputations=m, seed=7)
        taxa.merge_with_panel(work / "taxa", merge_quant(work, [1, 0, 0], 1), None, work / "taxa/merged")
        assert manifest.verify(work / "taxa/merged").get("taxa_engine") == engine
    monkeypatch.setattr(da, "find_rscript", lambda x: "Rscript")
    monkeypatch.setattr(da, "has_ancombc", lambda r: True)
    monkeypatch.setattr(da.subprocess, "run", run)
    pooled = {}
    for engine in em.ENGINES:
        work = tmp_path / engine
        args = cli.build_parser().parse_args([
            "da", "--counts", str(work / "taxa/merged/counts.tsv"), "--features",
            str(work / "taxa/merged/features.tsv"), "--metadata", str(meta), "--group", "group", "--imputations",
            "-o", str(work / "da")])
        da.run_ancombc2(args)
        assert manifest.verify(work / "da")["imputations"] == m
        pooled[engine] = frame(work / "da/mi_results.tsv")
    py, rs = pooled["python"], pooled["native"]
    assert list(py.columns) == list(rs.columns) and list(py["feature_id"]) == list(rs["feature_id"])
    assert not [c for c in rs.columns if "struc" in c.lower() and c.split("_")[0] in ("lfc", "se", "p", "q", "W")]
    # between-imputation variance B = (se^2 - 0.2^2) / (1 + 1/m); two Monte Carlo means of m draws each
    b_py, b_rs = ((x["se_groupB"].iloc[0] ** 2 - 0.04) / (1 + 1 / m) for x in (py, rs))
    assert b_py > 0 and b_rs > 0
    assert abs(py["lfc_groupB"].iloc[0] - rs["lfc_groupB"].iloc[0]) <= Z * math.sqrt((b_py + b_rs) / m)
    assert VAR_RATIO[0] ** 2 <= b_rs / b_py <= VAR_RATIO[1] ** 2
    assert (rs["n_fits_groupB"] == m).all() and (rs["fmi_groupB"] > 0).all()


# ---------------------------------------------------------------- review fixes

@needs_helper
def test_taxa_uncertainty_refuses_tables_made_by_the_other_engine(tmp_path):
    nodes, names, inputs, ms, mh = ttu._make_unmerged_per_read_pair(tmp_path)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read(inputs, tdir, nodes, names, rank="S", drop=("Viruses",), min_score=ms,
                                   min_hitlen=mh, assign="em")
    with em.use_engine("native"):
        with pytest.raises(ValueError, match="made by the python EM engine .* --engine python"):
            taxa_uncertainty.run(tdir, tmp_path / "out", bootstraps=6, realizations=4, seed=3)
    assert not (tmp_path / "out").exists()


@needs_helper
def test_native_bootstrap_refit_proportions_sum_to_one():
    classes = {("a",): 40, ("b",): 30, ("a", "b"): 20}
    res = em.native_job("resample", [{"classes": classes, "fit": True, "realize": True}],
                        [{"blocks": [0], "other": 60}], key=(1, 0), bootstraps=20, realizations=1)
    totals = {sum(rep[0].counts.values()) for rep in res["boot"]}
    assert len(totals) > 1                                 # the replicates draw different numbers of mapped reads
    for rep in res["boot"]:
        if rep[0].counts:
            assert sum(rep[0].theta.values()) == pytest.approx(1.0)
    assert sum(res["point"][0].theta.values()) == pytest.approx(1.0)


@needs_helper
def test_native_engine_accepts_a_numpy_gap_tolerance_and_names_an_oversized_seed():
    classes = {("a",): 40, ("b",): 30, ("a", "b"): 20}
    with em.use_engine("native"):
        fit = em.expected_counts(classes, gap_tol=np.float64(0.5))
    assert fit.converged and sum(fit.counts.values()) == pytest.approx(90)
    with pytest.raises(ValueError, match="seed from 0 to 2\\^64 - 1"):
        em.native_job("resample", [{"classes": classes, "fit": True, "realize": True}],
                      [{"blocks": [0], "other": 0}], key=(2 ** 64, 0), bootstraps=2, realizations=1)


def test_full_pipeline_names_an_engine_only_when_an_em_stage_ran():
    from unclassified_meta import full_pipeline as fp
    first, last = fp.STAGES[0], fp.STAGES[-1]
    assert fp._engine_record({"from_stage": first, "to_stage": first}) == {}
    assert fp._engine_record({"from_stage": first, "to_stage": last}) == {"engine": "python"}
    assert fp._engine_record({"from_stage": "panel", "to_stage": "panel"}) == {"engine": "python"}
