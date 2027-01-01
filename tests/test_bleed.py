"""Cross-sample contamination (bleed) floor: evidence next to ANCOM-BC2's structural-zero rule, never a change of
any count (`unclassified-meta bleed-floor`, `detection --bleed-floor`)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import bleed, da, manifest
from unclassified_meta.cli import main

HEALTHY, DISEASED = ("h1", "h2", "h3"), ("d1", "d2", "d3")
SAMPLES = HEALTHY + DISEASED
LEAK = 5e-4                    # share of a taxon's reads in the other libraries that lands in a library


def bleed_counts(seed=7) -> pd.DataFrame:
    """Six libraries on one lane. `virus` is huge in the healthy three and absent from the diseased three, where it
    shows up only by leaking at LEAK. `common` is truly present (about 10 % of each library). Twenty marker taxa
    are each truly present in one library and leak at LEAK into the other five."""
    rng = np.random.default_rng(seed)
    truth = {"virus": [2_000_000, 1_800_000, 2_200_000, 0, 0, 0],
             "common": [250_000, 240_000, 260_000, 60_000, 55_000, 65_000]}
    for i in range(20):
        own = [0] * 6
        own[i % 6] = 200_000 + 10_000 * i
        truth[f"marker{i:02d}"] = own
    rows = {}
    for f, true in truth.items():
        true = np.asarray(true, dtype=float)
        leaked = LEAK * (true.sum() - true)                    # reads that arrive from the other libraries
        rows[f] = np.where(true > 0, true, rng.poisson(leaked)).astype(int) if f != "common" else true.astype(int)
    df = pd.DataFrame(rows, index=list(SAMPLES)).T
    df.index.name = "feature_id"
    return df


def sealed_counts(tmp_path, counts: pd.DataFrame, name="taxa") -> Path:
    """A taxa-table style folder: counts.tsv and features.tsv sealed by MANIFEST.json."""
    folder = tmp_path / name
    manifest.begin(folder, "taxa-table")
    counts.reset_index().to_csv(folder / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"feature_id": counts.index, "label": [f"{f} label" for f in counts.index]}).to_csv(
        folder / "features.tsv", sep="\t", index=False)
    manifest.seal(folder, ["counts.tsv", "features.tsv"], {"step": "taxa-table", "assignment": "lca",
                                                            "rank": "S", "namespace": "t"})
    return folder


def sealed_em(tmp_path, counts: pd.DataFrame) -> Path:
    """A taxa-table --assign em style folder (no imputations) holding these counts as expected counts."""
    folder = tmp_path / "em"
    manifest.begin(folder, "taxa-table")
    counts.reset_index().to_csv(folder / "counts.tsv", sep="\t", index=False)
    counts.reset_index().to_csv(folder / "unique_counts.tsv", sep="\t", index=False)
    pd.DataFrame({"feature_id": counts.index, "label": list(counts.index)}).to_csv(folder / "features.tsv", sep="\t",
                                                                                 index=False)
    manifest.seal(folder, ["counts.tsv", "unique_counts.tsv", "features.tsv"],
                  {"step": "taxa-table", "assignment": "em", "rank": "S", "namespace": "t", "imputations": 0})
    return folder


def metadata(tmp_path, lane=False) -> Path:
    meta = tmp_path / "meta.tsv"
    lines = ["sample\tcondition" + ("\tlane" if lane else "")]
    for s in SAMPLES:
        lines.append(f"{s}\t{'healthy' if s in HEALTHY else 'diseased'}" + ("\tL1" if lane else ""))
    meta.write_text("\n".join(lines) + "\n")
    return meta


def run_bleed(tmp_path, folder, meta, *extra):
    out = tmp_path / "bleed"
    rc = main(["bleed-floor", "--counts", str(folder / "counts.tsv"), "--metadata", str(meta), "--group", "condition",
               "--min-marker-reads", "100000", "-o", str(out), *extra])
    assert rc == 0
    return out


def folder_bytes(folder: Path) -> dict:
    return {p.name: p.read_bytes() for p in sorted(folder.iterdir()) if p.is_file()}


def test_leaked_reads_of_an_absent_virus_fall_below_the_floor_and_the_group_is_a_bleed_aware_structural_zero(tmp_path):
    # Arrange
    folder = sealed_counts(tmp_path, bleed_counts())
    meta = metadata(tmp_path)

    # Act
    out = run_bleed(tmp_path, folder, meta)

    # Assert
    rec = manifest.verify(out)
    assert set(bleed.OUTPUTS) <= set(rec["artifacts"])
    flags = da.read_results(out / "bleed_flags.tsv").set_index(["feature_id", "sample"])
    for s in DISEASED:
        cell = flags.loc[("virus", s)]
        assert cell["count"] > 0 and cell["count"] <= cell["floor"]
        assert cell["flag"] == "below_bleed_floor"
    for s in HEALTHY:
        assert flags.loc[("virus", s), "flag"] == "above_bleed_floor"
    group = da.read_results(out / "bleed_by_group.tsv").set_index(["feature_id", "level"])
    sick = group.loc[("virus", "diseased")]
    assert sick["n_nonzero"] == 3 and sick["n_above_floor"] == 0
    assert not bool(sick["structural_zero_ancombc2_rule"])        # count != 0: ANCOM-BC2 sees the virus present
    assert bool(sick["structural_zero_bleed_aware"]) and bool(sick["bleed_only_zero"])
    assert not bool(group.loc[("virus", "healthy"), "structural_zero_bleed_aware"])


def test_the_floor_rate_estimates_the_leak_rate_and_names_the_markers_it_used(tmp_path):
    # Arrange
    folder = sealed_counts(tmp_path, bleed_counts())

    # Act
    out = run_bleed(tmp_path, folder, metadata(tmp_path))

    # Assert
    rates = da.read_results(out / "bleed_rates.tsv").set_index("sample")
    assert list(rates.index) == list(SAMPLES)
    assert (rates["method"] == "marker_quantile").all() and (rates["quantile"] == 0.10).all()
    assert ((rates["rate"] > LEAK / 2) & (rates["rate"] < LEAK * 2)).all()
    assert (rates["n_markers"] >= 15).all() and (rates["median_rate"] >= rates["rate"]).all()
    markers = da.read_results(out / "bleed_markers.tsv")
    assert {"sample", "feature_id", "count", "pooled_other", "implied_rate", "used"} <= set(markers.columns)
    used = markers[markers["used"].astype(bool)]
    assert used.groupby("sample").size().to_dict() == rates["n_markers"].to_dict()


def test_a_taxon_truly_present_in_every_library_is_never_flagged(tmp_path):
    # Arrange
    folder = sealed_counts(tmp_path, bleed_counts())

    # Act
    out = run_bleed(tmp_path, folder, metadata(tmp_path))

    # Assert
    flags = da.read_results(out / "bleed_flags.tsv")
    common = flags[flags["feature_id"] == "common"]
    assert len(common) == 6 and (common["flag"] == "above_bleed_floor").all()
    group = da.read_results(out / "bleed_by_group.tsv")
    assert not group.loc[group["feature_id"] == "common", "structural_zero_bleed_aware"].astype(bool).any()


def test_known_absent_pairs_give_the_rate_directly(tmp_path):
    # Arrange
    counts = bleed_counts()
    folder = sealed_counts(tmp_path, counts)
    absent = tmp_path / "absent.tsv"
    absent.write_text("feature_id\tsample\nvirus\td1\nvirus\td2\n")

    # Act
    out = run_bleed(tmp_path, folder, metadata(tmp_path), "--absent-markers", str(absent))

    # Assert
    rates = da.read_results(out / "bleed_rates.tsv").set_index("sample")
    d1_pool = counts.loc["virus", list(HEALTHY)].sum() + counts.loc["virus", ["d2", "d3"]].sum()
    assert rates.loc["d1", "method"] == "absent_markers" and rates.loc["d1", "n_markers"] == 1
    assert rates.loc["d1", "rate"] == pytest.approx(counts.loc["virus", "d1"] / d1_pool)
    assert rates.loc["d3", "method"] == "marker_quantile"          # no known-absent pair: the marker estimate


def test_a_lane_column_pools_only_libraries_of_the_same_lane(tmp_path):
    # Arrange
    counts = bleed_counts()
    folder = sealed_counts(tmp_path, counts)
    meta = tmp_path / "meta_lanes.tsv"
    meta.write_text("sample\tcondition\trun\n" + "".join(
        f"{s}\t{'healthy' if s in HEALTHY else 'diseased'}\t{'A' if s in ('h1', 'd1', 'd2') else 'B'}\n"
        for s in SAMPLES))

    # Act
    out = run_bleed(tmp_path, folder, meta, "--lane", "run")

    # Assert
    flags = da.read_results(out / "bleed_flags.tsv").set_index(["feature_id", "sample"])
    want = counts.loc["virus", ["h1", "d2"]].sum()
    assert flags.loc[("virus", "d1"), "pooled_other"] == want
    assert flags.loc[("virus", "d1"), "lane"] == "A"


def test_bleed_floor_leaves_the_counts_and_every_ancombc2_input_byte_identical(tmp_path):
    # Arrange
    counts = bleed_counts()
    folder = sealed_counts(tmp_path, counts)
    em = sealed_em(tmp_path, counts)
    meta = metadata(tmp_path)
    before_taxa, before_em = folder_bytes(folder), folder_bytes(em)

    # Act
    out = run_bleed(tmp_path, em, meta)
    rc_plain = main(["detection", "--em", str(em), "--metadata", str(meta), "--group", "condition",
                     "-o", str(tmp_path / "det_plain")])
    rc_bleed = main(["detection", "--em", str(em), "--metadata", str(meta), "--group", "condition",
                     "--bleed-floor", str(out), "-o", str(tmp_path / "det_bleed")])
    sealed_counts(tmp_path, counts, name="taxa_again")

    # Assert
    assert rc_plain == 0 and rc_bleed == 0
    assert folder_bytes(folder) == before_taxa and folder_bytes(em) == before_em
    assert (tmp_path / "taxa_again/counts.tsv").read_bytes() == before_taxa["counts.tsv"]
    for name in ("detection_by_sample.tsv", "detection_by_group.tsv", "detection_summary.tsv"):
        plain = da.read_results(tmp_path / "det_plain" / name)
        with_bleed = da.read_results(tmp_path / "det_bleed" / name)
        assert not any("bleed" in c for c in plain.columns)            # default off: the old columns only
        pd.testing.assert_frame_equal(with_bleed[plain.columns], plain)


def test_detection_with_a_bleed_floor_adds_the_bleed_aware_columns(tmp_path):
    # Arrange
    counts = bleed_counts()
    em = sealed_em(tmp_path, counts)
    meta = metadata(tmp_path)
    out = run_bleed(tmp_path, em, meta)

    # Act
    rc = main(["detection", "--em", str(em), "--metadata", str(meta), "--group", "condition",
               "--bleed-floor", str(out), "-o", str(tmp_path / "det")])

    # Assert
    assert rc == 0
    rec = manifest.verify(tmp_path / "det")
    assert rec["bleed_floor"]["source"] == "em_expected"
    g = da.read_results(tmp_path / "det/detection_by_group.tsv").set_index(["feature_id", "level"])
    sick = g.loc[("virus", "diseased")]
    assert not bool(sick["struc_zero_em_expected"]) and sick["em_expected_above_bleed_floor_samples"] == 0
    assert bool(sick["struc_zero_bleed_aware"])
    s = da.read_results(tmp_path / "det/detection_by_sample.tsv").set_index(["feature_id", "sample"])
    assert s.loc[("virus", "d1"), "bleed_flag"] == "below_bleed_floor"
    assert s.loc[("common", "d1"), "bleed_flag"] == "above_bleed_floor"
    summ = da.read_results(tmp_path / "det/detection_summary.tsv").set_index("feature_id")
    assert summ.loc["virus", "struc_zero_levels_bleed_aware"] == "diseased"


def test_detection_refuses_a_bleed_floor_made_from_other_counts(tmp_path):
    # Arrange
    counts = bleed_counts()
    em = sealed_em(tmp_path, counts)
    other = sealed_counts(tmp_path, counts * 2, name="other")
    meta = metadata(tmp_path)
    out = run_bleed(tmp_path, other, meta)

    # Act / Assert
    with pytest.raises(ValueError, match="bleed-floor"):
        from unclassified_meta import detection
        detection.run(em, meta, "condition", tmp_path / "det", bleed_dir=out)


def test_bleed_floor_refuses_an_unsealed_count_table(tmp_path):
    # Arrange
    loose = tmp_path / "loose"
    loose.mkdir()
    bleed_counts().reset_index().to_csv(loose / "counts.tsv", sep="\t", index=False)

    # Act / Assert
    with pytest.raises(manifest.ManifestError):
        bleed.run(loose / "counts.tsv", metadata(tmp_path), "condition", tmp_path / "bleed")


# ---------------------------------------------------------------- estimator (#4), lanes and options (#5)

def lane_meta(samples, lanes=None) -> pd.DataFrame:
    """The metadata frame bleed.estimate takes: sample, level, lane."""
    return pd.DataFrame({"sample": list(samples), "level": ["g"] * len(samples),
                         "lane": lanes or ["all"] * len(samples)})


def table(rows: dict, samples) -> pd.DataFrame:
    df = pd.DataFrame(rows, index=list(samples)).T.astype(float)
    df.index.name = "feature_id"
    return df


def alone_metadata(tmp_path) -> Path:
    """d3 is the only library of lane B; the other five share lane A."""
    meta = tmp_path / "meta_alone.tsv"
    meta.write_text("sample\tcondition\trun\n" + "".join(
        f"{s}\t{'healthy' if s in HEALTHY else 'diseased'}\t{'B' if s == 'd3' else 'A'}\n" for s in SAMPLES))
    return meta


def test_absent_markers_with_zero_reads_keep_the_rate_low_so_truly_present_markers_are_above_the_floor():
    # Arrange: in s, 7 well-exposed markers are absent (0 reads) and 3 are truly present at an implied rate of 0.2
    rows = {f"absent{i}": [0, 1_000_000] for i in range(7)}
    rows.update({f"present{i}": [200_000, 1_000_000] for i in range(3)})
    counts = table(rows, ["s", "donor"])
    meta = lane_meta(["s", "donor"])

    # Act
    est = bleed.estimate(counts, meta, n_markers=50, min_marker_reads=100_000, quantile=0.10, min_markers=3)
    ft = bleed.flags(est, counts, meta, k=3.0)

    # Assert
    s = est["rates"].set_index("sample").loc["s"]
    assert s["method"] == "marker_quantile" and s["n_markers"] == 10 and s["n_zero_markers"] == 7
    assert s["rate"] < 1e-5                                          # the zeros count: not 0.2
    cells = ft[(ft["sample"] == "s") & ft["feature_id"].str.startswith("present")]
    assert (cells["flag"] == "above_bleed_floor").all()


def test_sub_read_em_fractions_do_not_move_the_rate():
    # Arrange: the same table with the absent cells at 0 and at an EM fraction of a read (0.002)
    rng = np.random.default_rng(3)
    samples = [f"s{i}" for i in range(6)]
    rows = {}
    for i in range(12):
        own = [0.0] * 6
        own[i % 6] = 300_000.0
        rows[f"m{i:02d}"] = [v if v else float(rng.poisson(150)) for v in own]
    for i in range(6):
        own = [0.0] * 6
        own[i] = 400_000.0
        rows[f"z{i}"] = own                                          # absent elsewhere, no leaked read
    whole = table(rows, samples)
    frac = whole.where(whole != 0, 0.002)
    meta = lane_meta(samples)

    # Act
    a = bleed.estimate(whole, meta, n_markers=50, min_marker_reads=100_000)
    b = bleed.estimate(frac, meta, n_markers=50, min_marker_reads=100_000)

    # Assert
    pd.testing.assert_series_equal(a["rates"]["rate"], b["rates"]["rate"])
    fr = b["markers"][b["markers"]["count"] == 0.002]
    assert len(fr) > 0 and (fr["rate_count"] == 0).all()


def test_unique_counts_of_an_em_folder_give_the_rate_and_the_floor_applies_to_the_expected_counts(tmp_path):
    # Arrange: expected counts carry 0.3 of a shared read in every cell; the unique counts are whole reads
    counts = bleed_counts()
    em = counts.astype(float) + 0.3
    folder = tmp_path / "em"
    manifest.begin(folder, "taxa-table")
    em.reset_index().to_csv(folder / "counts.tsv", sep="\t", index=False)
    counts.reset_index().to_csv(folder / "unique_counts.tsv", sep="\t", index=False)
    manifest.seal(folder, ["counts.tsv", "unique_counts.tsv"], {"step": "taxa-table", "assignment": "em",
                                                                "rank": "S", "namespace": "t", "imputations": 0})

    # Act
    out = run_bleed(tmp_path, folder, metadata(tmp_path))

    # Assert
    rates = da.read_results(out / "bleed_rates.tsv")
    assert (rates["rate_counts"] == "unique_counts").all()
    assert ((rates["rate"] > LEAK / 2) & (rates["rate"] < LEAK * 2)).all()
    flags = da.read_results(out / "bleed_flags.tsv").set_index(["feature_id", "sample"])
    assert flags.loc[("virus", "d1"), "count"] == pytest.approx(counts.loc["virus", "d1"] + 0.3)
    markers = da.read_results(out / "bleed_markers.tsv").set_index(["feature_id", "sample"])
    assert markers.loc[("virus", "d1"), "rate_count"] == counts.loc["virus", "d1"]


def test_the_poisson_floor_flags_a_one_or_two_read_leak_when_the_expected_leak_is_0_3_reads():
    # Arrange: rate 1e-6 and 300000 reads in the other library: lambda = 0.3, k x lambda = 0.9
    counts = table({"one": [1, 300_000], "two": [2, 300_000], "four": [4, 300_000]}, ["s", "donor"])
    meta = lane_meta(["s", "donor"])
    x = counts.to_numpy()
    est = {"x": x, "pooled_other": bleed.pooled_other(x, meta["lane"].to_numpy()),
           "rates": pd.DataFrame({"sample": ["s", "donor"], "rate": [1e-6, np.nan]})}

    # Act
    ft = bleed.flags(est, counts, meta, k=3.0, level=0.999).set_index(["feature_id", "sample"])

    # Assert
    assert ft.loc[("one", "s"), "expected_leak"] == pytest.approx(0.3)
    assert ft.loc[("one", "s"), "floor"] == 3                       # Poisson(0.3) 0.999 quantile
    assert ft.loc[("one", "s"), "flag"] == "below_bleed_floor"
    assert ft.loc[("two", "s"), "flag"] == "below_bleed_floor"
    assert ft.loc[("four", "s"), "flag"] == "above_bleed_floor"
    assert ft.loc[("one", "s"), "tail_p"] == pytest.approx(1 - np.exp(-0.3))
    assert ft.loc[("two", "s"), "tail_p"] == pytest.approx(1 - np.exp(-0.3) * 1.3)
    assert ft.loc[("one", "donor"), "flag"] == "no_rate" and np.isnan(ft.loc[("one", "donor"), "tail_p"])


def test_a_library_alone_on_its_lane_has_floor_zero_so_its_reads_are_above_the_floor(tmp_path):
    # Arrange
    folder = sealed_counts(tmp_path, bleed_counts())

    # Act
    out = run_bleed(tmp_path, folder, alone_metadata(tmp_path), "--lane", "run")

    # Assert
    flags = da.read_results(out / "bleed_flags.tsv")
    alone = flags[(flags["sample"] == "d3") & (flags["count"] > 0)]
    assert len(alone) > 0 and (alone["floor"] == 0).all() and (alone["flag"] == "above_bleed_floor").all()
    rates = da.read_results(out / "bleed_rates.tsv").set_index("sample")
    assert rates.loc["d3", "method"] == "unassessed"


def test_markers_are_chosen_within_each_lane(tmp_path):
    # Arrange: lane A markers are much larger than lane B markers, and each set exists only in its own lane
    rng = np.random.default_rng(11)
    lane_a, lane_b = ["h1", "h2", "h3"], ["d1", "d2", "d3"]
    rows = {}
    for prefix, members, size in (("A", lane_a, 2_000_000), ("B", lane_b, 300_000)):
        for i in range(12):
            vals = dict.fromkeys(SAMPLES, 0)
            for j, s in enumerate(members):
                vals[s] = size if j == i % 3 else int(rng.poisson(LEAK * size))
            rows[f"{prefix}{i:02d}"] = [vals[s] for s in SAMPLES]
    folder = sealed_counts(tmp_path, table(rows, SAMPLES).astype(int))
    meta = tmp_path / "meta_lanes.tsv"
    meta.write_text("sample\tcondition\trun\n" + "".join(
        f"{s}\t{'healthy' if s in HEALTHY else 'diseased'}\t{'A' if s in lane_a else 'B'}\n" for s in SAMPLES))

    # Act
    out = run_bleed(tmp_path, folder, meta, "--lane", "run", "--markers", "12")

    # Assert
    rates = da.read_results(out / "bleed_rates.tsv").set_index("sample")
    assert (rates["method"] == "marker_quantile").all()
    assert ((rates["rate"] > LEAK / 3) & (rates["rate"] < LEAK * 3)).all()
    markers = da.read_results(out / "bleed_markers.tsv")
    assert set(markers.loc[markers["sample"] == "d1", "feature_id"].str[0]) == {"B"}


@pytest.mark.parametrize("option, value", [("--markers", "0"), ("--markers", "-3"), ("--min-markers", "0"),
                                           ("--min-marker-reads", "-1"), ("--quantile", "0"), ("--quantile", "1"),
                                           ("--k", "0"), ("--poisson-level", "1"), ("--max-rate", "0")])
def test_bleed_floor_refuses_an_option_out_of_range_before_writing(tmp_path, capsys, option, value):
    # Arrange
    folder = sealed_counts(tmp_path, bleed_counts())
    out = tmp_path / "bleed_bad"

    # Act
    rc = main(["bleed-floor", "--counts", str(folder / "counts.tsv"), "--metadata", str(metadata(tmp_path)),
               "--group", "condition", option, value, "-o", str(out)])

    # Assert
    assert rc == 1
    assert option in capsys.readouterr().err
    assert not out.exists()


def test_a_library_with_too_few_exposed_markers_is_unassessed_and_its_reads_are_no_rate(tmp_path):
    # Arrange
    folder = sealed_counts(tmp_path, bleed_counts())

    # Act
    out = run_bleed(tmp_path, folder, metadata(tmp_path), "--min-markers", "40")

    # Assert
    rates = da.read_results(out / "bleed_rates.tsv")
    assert (rates["method"] == "unassessed").all() and rates["rate"].isna().all()
    flags = da.read_results(out / "bleed_flags.tsv")
    assert set(flags.loc[flags["count"] > 0, "flag"]) == {"no_rate"}
    group = da.read_results(out / "bleed_by_group.tsv").set_index(["feature_id", "level"])
    assert pd.isna(group.loc[("virus", "diseased"), "structural_zero_bleed_aware"])


def test_a_rate_above_max_rate_is_taken_as_real_reads_and_left_unassessed():
    # Arrange: every marker is truly present in s
    counts = table({f"m{i}": [500_000, 1_000_000] for i in range(5)}, ["s", "donor"])
    meta = lane_meta(["s", "donor"])

    # Act
    est = bleed.estimate(counts, meta, min_marker_reads=100_000, max_rate=0.05)

    # Assert
    s = est["rates"].set_index("sample").loc["s"]
    assert s["method"] == "unassessed" and np.isnan(s["rate"]) and s["n_markers"] == 5


def test_known_absent_pairs_without_reads_in_other_libraries_are_warned_about(tmp_path, caplog):
    # Arrange: d3 is alone on its lane, so its known-absent pair has no exposure
    folder = sealed_counts(tmp_path, bleed_counts())
    absent = tmp_path / "absent.tsv"
    absent.write_text("feature_id\tsample\nvirus\td3\n")

    # Act
    with caplog.at_level("WARNING", logger="unclassified_meta"):
        run_bleed(tmp_path, folder, alone_metadata(tmp_path), "--lane", "run", "--absent-markers", str(absent))

    # Assert
    assert any("absent" in r.getMessage() and "d3" in r.getMessage() for r in caplog.records)


# ---------------------------------------------------------------- detection --bleed-floor (#9, #10)

def test_detection_seals_the_digest_of_the_bleed_manifest_it_verified_the_flags_against(tmp_path, monkeypatch):
    # Arrange: the bleed manifest is replaced right after detection has read and verified it
    from unclassified_meta import detection
    counts = bleed_counts()
    em = sealed_em(tmp_path, counts)
    meta = metadata(tmp_path)
    out = run_bleed(tmp_path, em, meta)
    used = manifest.sha256(out / manifest.NAME)
    real_load = bleed.load

    def load_then_rerun(path):
        b = real_load(path)
        mf = out / manifest.NAME
        mf.write_text(mf.read_text() + " ")                       # a concurrent rerun reseals the folder
        return b

    monkeypatch.setattr(bleed, "load", load_then_rerun)

    # Act
    detection.run(em, meta, "condition", tmp_path / "det", bleed_dir=out)

    # Assert
    rec = manifest.verify(tmp_path / "det")
    assert manifest.sha256(out / manifest.NAME) != used
    assert rec["bleed_floor"]["manifest_sha256"] == used


def test_bleed_load_refuses_flags_that_differ_from_the_manifest_it_read(tmp_path):
    # Arrange
    out = run_bleed(tmp_path, sealed_counts(tmp_path, bleed_counts()), metadata(tmp_path))
    f = out / "bleed_flags.tsv"
    f.write_text(f.read_text() + "\n")

    # Act / Assert
    with pytest.raises(manifest.ManifestError):
        bleed.load(out)


def test_detection_with_a_bleed_floor_made_from_the_lca_table_and_features_missing_from_it(tmp_path):
    # Arrange: the LCA table lacks `common` and holds `lca_only`, which the EM table lacks
    counts = bleed_counts()
    em = sealed_em(tmp_path, counts)
    lca_counts = counts.drop(index="common")
    lca_counts.loc["lca_only"] = [7, 0, 0, 0, 0, 0]
    lca = sealed_counts(tmp_path, lca_counts, name="lca")
    meta = metadata(tmp_path)
    out = run_bleed(tmp_path, lca, meta)

    # Act
    rc = main(["detection", "--em", str(em), "--lca", str(lca), "--metadata", str(meta), "--group", "condition",
               "--bleed-floor", str(out), "-o", str(tmp_path / "det")])

    # Assert
    assert rc == 0
    rec = manifest.verify(tmp_path / "det")
    assert rec["bleed_floor"]["source"] == "lca"
    s = da.read_results(tmp_path / "det/detection_by_sample.tsv").set_index(["feature_id", "sample"])
    assert s.loc[("virus", "d1"), "bleed_flag"] == "below_bleed_floor"
    assert s.loc[("common", "d1"), "bleed_flag"] == "zero" and pd.isna(s.loc[("common", "d1"), "bleed_floor"])
    assert s.loc[("lca_only", "h1"), "bleed_flag"] == "above_bleed_floor"   # nothing of it on the lane to leak
    g = da.read_results(tmp_path / "det/detection_by_group.tsv").set_index(["feature_id", "level"])
    assert g.loc[("virus", "diseased"), "lca_above_bleed_floor_samples"] == 0
    assert bool(g.loc[("virus", "diseased"), "struc_zero_bleed_aware"])


# #10 remaining bleed-floor end-to-end tests -----------------------------------------------------------------

def _seal_table_only(tmp_path: Path, counts_df: pd.DataFrame, record: dict | None = None,
                     name: str = "tab") -> tuple[Path, Path]:
    d = tmp_path / name
    d.mkdir()
    cpath = d / "counts.tsv"
    counts_df.reset_index().to_csv(cpath, sep="\t", index=False)
    pd.DataFrame({"feature_id": counts_df.index, "label": list(counts_df.index)}).to_csv(
        d / "features.tsv", sep="\t", index=False)
    manifest.seal(d, ["counts.tsv", "features.tsv"], record or {"step": "taxa-table", "assignment": "lca"})
    return d, cpath


def test_run_absent_markers_zero_counts_gives_zero_rate_and_above_floor(tmp_path):
    samples = ["s1", "s2", "s3"]
    df = pd.DataFrame({
        "s1": [0, 50000, 50000, 50000, 10],
        "s2": [200000, 100000, 100000, 100000, 0],
        "s3": [200000, 100000, 100000, 100000, 0],
    }, index=pd.Index(["m_abs", "m1", "m2", "m3", "v_real"], name="feature_id"))
    _, cpath = _seal_table_only(tmp_path, df)
    meta = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": samples, "condition": ["A", "B", "B"]}).to_csv(meta, sep="\t", index=False)
    absent = tmp_path / "absent.tsv"
    absent.write_text("feature_id\tsample\nm_abs\ts1\n")

    out = bleed.run(cpath, meta, "condition", tmp_path / "bf", min_marker_reads=100_000,
                    absent_markers=absent).parent
    rates = da.read_results(out / "bleed_rates.tsv").set_index("sample")
    assert rates.loc["s1", "method"] == "absent_markers"
    assert rates.loc["s1", "rate"] == 0.0
    assert int(rates.loc["s1", "n_zero_markers"]) == 1
    fl = da.read_results(out / "bleed_flags.tsv").set_index(["feature_id", "sample"])
    assert fl.loc[("v_real", "s1"), "flag"] == "above_bleed_floor"


def test_run_em_fractional_counts_without_unique_ignores_subread_fractions(tmp_path):
    samples = ["s1", "s2", "s3"]
    df = pd.DataFrame({
        "s1": [0.4, 0.3, 0.2, 5.0],
        "s2": [120000.0, 120000.0, 120000.0, 0.0],
        "s3": [120000.0, 120000.0, 120000.0, 0.0],
    }, index=pd.Index(["m1", "m2", "m3", "target"], name="feature_id"))
    _, cpath = _seal_table_only(tmp_path, df, {"step": "taxa-table", "assignment": "em"})
    meta = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": samples, "condition": ["A", "B", "B"]}).to_csv(meta, sep="\t", index=False)

    out = bleed.run(cpath, meta, "condition", tmp_path / "bf_em", min_marker_reads=100_000, min_markers=3).parent
    rates = da.read_results(out / "bleed_rates.tsv").set_index("sample")
    assert rates.loc["s1", "rate_counts"] == "counts"
    assert int(rates.loc["s1", "n_zero_markers"]) == 3        # sub-read < 1 fractions ignored
    assert rates.loc["s1", "rate"] == pytest.approx(0.5 / 240_000.0)


def test_run_max_rate_exceeded_flags_nonzero_counts_as_no_rate(tmp_path):
    samples = ["s1", "s2", "s3"]
    df = pd.DataFrame({
        "s1": [40000, 40000, 40000],
        "s2": [100000, 100000, 100000],
        "s3": [100000, 100000, 100000],
    }, index=pd.Index(["m1", "m2", "m3"], name="feature_id"))
    _, cpath = _seal_table_only(tmp_path, df)
    meta = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": samples, "condition": ["A", "B", "B"]}).to_csv(meta, sep="\t", index=False)

    out = bleed.run(cpath, meta, "condition", tmp_path / "bf_max", min_marker_reads=100_000, min_markers=3,
                    max_rate=0.05).parent
    rates = da.read_results(out / "bleed_rates.tsv").set_index("sample")
    assert rates.loc["s1", "method"] == "unassessed" and pd.isna(rates.loc["s1", "rate"])
    fl = da.read_results(out / "bleed_flags.tsv")
    assert set(fl.loc[fl["count"] > 0, "flag"]) == {"no_rate"}

