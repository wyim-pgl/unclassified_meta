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
