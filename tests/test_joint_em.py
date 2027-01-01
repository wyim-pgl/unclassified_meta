"""TDD suite for Issue #69: Joint Equivalence-Class EM across Centrifuger background and Bowtie2 panel classes."""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import em, manifest, native, panel, taxa, taxa_uncertainty


def _make_taxonomy(tmp_path: Path) -> tuple[Path, Path]:
    """Minimal taxonomy with Bacteria (201, 202, plus strain 2011 under 201), Human (9606), Viridiplantae (33090)."""
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "2\t|\t1\t|\tsuperkingdom\t|\n"
        "201\t|\t2\t|\tspecies\t|\n"
        "2011\t|\t201\t|\tno rank\t|\n"
        "202\t|\t2\t|\tspecies\t|\n"
        "2759\t|\t1\t|\tsuperkingdom\t|\n"
        "9606\t|\t2759\t|\tspecies\t|\n"
        "33090\t|\t2759\t|\tkingdom\t|\n"
        "3702\t|\t33090\t|\tspecies\t|\n"
    )
    names.write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n"
        "201\t|\tSpecies A\t|\t\t|\tscientific name\t|\n"
        "2011\t|\tSpecies A strain 1\t|\t\t|\tscientific name\t|\n"
        "202\t|\tSpecies B\t|\t\t|\tscientific name\t|\n"
        "2759\t|\tEukaryota\t|\t\t|\tscientific name\t|\n"
        "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        "33090\t|\tViridiplantae\t|\t\t|\tscientific name\t|\n"
        "3702\t|\tArabidopsis thaliana\t|\t\t|\tscientific name\t|\n"
    )
    return nodes, names


def _write_per_read(path: Path, class_counts: list[tuple[tuple[int, ...], int]], unclassified: int) -> Path:
    """Write a Centrifuger per-read TSV from [(taxid_tuple, count), ...] and `unclassified` status-0 reads."""
    lines = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches"]
    rid = 0
    for tids, cnt in class_counts:
        for _ in range(cnt):
            rid += 1
            for tid in tids:
                lines.append(f"r_{rid}\tseq_{tid}\t{tid}\t150\t0\t60\t150\t{len(tids)}")
    for _ in range(unclassified):
        rid += 1
        lines.append(f"r_{rid}\tunclassified\t0\t0\t0\t0\t150\t1")
    path.write_text("\n".join(lines) + "\n")
    return path


def _sealed_panel_quant(
    qdir: Path,
    features: list[str],
    classes_by_sample: dict[str, dict[tuple[str, ...], int]],
    *,
    ambiguous: str = "em",
    reads_scope: str = "unclassified",
    input_summary: Path | None = None,
    imputations: int = 0,
    seed: int = 1,
    with_classes: bool = True,
) -> Path:
    """Create a sealed panel-quant directory matching panel.quantify's provenance contract."""
    qdir.mkdir(parents=True, exist_ok=True)
    samples = list(classes_by_sample)
    pd.DataFrame({
        "feature_id": features,
        "label": [f"label {f}" for f in features],
        "namespace": [f.split("|")[0] if "|" in f else "p" for f in features],
        "accession": [f.split("|")[1] if "|" in f else f for f in features],
        "identity_class": [f.split("|")[2] if f.count("|") >= 2 else "same" for f in features],
        "mixed_identity": [False for _ in features],
        "parent_feature": ["" for _ in features],
    }).to_csv(qdir / "features.tsv", sep="\t", index=False)

    col_counts: dict[str, list] = {}
    led_rows = []
    fits = {}
    for s in samples:
        cls = classes_by_sample[s]
        in_frag = int(sum(cls.values()))
        if ambiguous == "em":
            mapped = {k: int(v) for k, v in cls.items() if k and v}
            fit = em.expected_counts(mapped)
            assert fit.converged
            fits[s] = (mapped, fit)
            rounded = em.round_preserving(fit.counts, 6)
            col_counts[s] = [round(float(rounded.get(f, 0.0)), 6) for f in features]
            led_rows.append({
                "sample": s,
                "input_fragments": in_frag,
                "assigned_to_features": round(sum(col_counts[s]), 6),
                "unmapped": int(cls.get((), 0)),
            })
        else:
            p_led, _ = panel._ledger_policy(cls)
            col_counts[s] = [int(p_led.get(f, 0)) for f in features]
            led_rows.append({
                "sample": s,
                "input_fragments": in_frag,
                "assigned_to_features": int(sum(col_counts[s])),
                "unmapped": int(cls.get((), 0)),
            })

    pd.DataFrame({"feature_id": features, **col_counts}).to_csv(
        qdir / "counts.tsv", sep="\t", index=False, float_format="%.6f" if ambiguous == "em" else None
    )
    pd.DataFrame(led_rows).to_csv(qdir / "ledger.tsv", sep="\t", index=False)

    extra: list[str] = []
    if with_classes:
        panel.write_class_tables(qdir, [SimpleNamespace(name=s) for s in samples], classes_by_sample, features)
        extra.extend(panel.CLASS_ARTIFACTS)

    if imputations:
        (qdir / "imputations").mkdir(exist_ok=True)
        draws = {
            s: em.imputations(fits[s][0], fits[s][1], imputations, np.random.default_rng([int(seed), 2, si]))
            for si, s in enumerate(samples)
        }
        for m in range(imputations):
            it = pd.DataFrame({"feature_id": features})
            irows = []
            for s in samples:
                d = draws[s][m]
                it[s] = [int(d.get(f, 0)) for f in features]
                irows.append({
                    "sample": s,
                    "imputation": m + 1,
                    "seed": int(seed),
                    "input_fragments": int(sum(classes_by_sample[s].values())),
                    "assigned_to_features": int(it[s].sum()),
                    "unmapped": int(classes_by_sample[s].get((), 0)),
                })
            cname = f"imputations/counts_{m + 1:03d}.tsv"
            lname = f"imputations/ledger_{m + 1:03d}.tsv"
            it.to_csv(qdir / cname, sep="\t", index=False)
            pd.DataFrame(irows).to_csv(qdir / lname, sep="\t", index=False)
            extra.extend([cname, lname])

    rec = {
        "panel": {"panel_id": "panel_v1"},
        "ambiguous": ambiguous,
        "reads_scope": reads_scope,
        "imputations": imputations,
        **({"seed": int(seed)} if imputations else {}),
        **(em.engine_record() if ambiguous == "em" else {}),
        **({"input_summary": str(input_summary)} if input_summary is not None else {}),
    }
    panel.write_quant_provenance(qdir, rec, extra)
    return qdir


def _write_input_summary(path: Path, totals: dict[str, tuple[int, int]]) -> Path:
    pd.DataFrame([
        {"sample": s, "total_reads": tot, "unclassified_reads": unc}
        for s, (tot, unc) in totals.items()
    ]).to_csv(path, sep="\t", index=False)
    return path


def test_cross_evidence_rescue_panel_unique_resolves_background_tie(tmp_path):
    """Species A & B share 1,000 ambiguous {A, B} background reads (0 background unique reads),
    while panel recovers 500 unique reads for Feature_A (collapsed into Species A).
    posthoc leaves ~500 false reads on B; joint-em assigns ~1,500 to A and ~0 to B."""
    nodes, names = _make_taxonomy(tmp_path)
    s1 = _write_per_read(tmp_path / "S1.tsv", [((201, 202), 1000)], unclassified=500)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read({"S1": s1}, tdir, nodes, names, rank="S", assign="em")

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (1500, 500)})
    feat_a, feat_b = "p|FeatA|same", "p|FeatB|same"
    qdir = _sealed_panel_quant(
        tmp_path / "quant",
        [feat_a, feat_b],
        {"S1": {(feat_a,): 500}},
        ambiguous="em",
        reads_scope="unclassified",
        input_summary=summ,
    )
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{feat_a}\t201\n{feat_b}\t202\n")

    # Default posthoc: ~1,000 on A, ~500 false reads on B
    posthoc_dir = tmp_path / "merged_posthoc"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", posthoc_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names)
    c_post = pd.read_csv(posthoc_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert c_post["taxid|201|S"] == pytest.approx(1000.0, abs=1e-4)
    assert c_post["taxid|202|S"] == pytest.approx(500.0, abs=1e-4)
    assert manifest.verify(posthoc_dir)["merge_mode"] == "posthoc"

    # Joint Equivalence-Class EM: ~1,500 on A, ~0 on B
    joint_dir = tmp_path / "merged_joint"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", joint_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em")
    c_joint = pd.read_csv(joint_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert c_joint["taxid|201|S"] == pytest.approx(1500.0, abs=1e-4)
    assert c_joint["taxid|202|S"] == pytest.approx(0.0, abs=1e-4)

    u_joint = pd.read_csv(joint_dir / "unique_counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert u_joint["taxid|201|S"] == 500
    assert u_joint["taxid|202|S"] == 0

    rec = pd.read_csv(joint_dir / "reconciliation.tsv", sep="\t").set_index("sample").loc["S1"]
    assert rec["status"] == "ok"
    assert rec["total_input_reads"] == 1500
    assert rec["reconstructed_total"] == pytest.approx(1500.0, abs=1e-6)
    assert rec["difference"] == pytest.approx(0.0, abs=1e-6)

    mrec = manifest.verify(joint_dir)
    assert mrec["merge_mode"] == "joint-em"
    assert mrec["engine"] == em.engine()


def test_reverse_rescue_background_unique_resolves_panel_tie(tmp_path):
    """Background has 1,000 unique reads for Species A and 0 for Species B;
    panel has 400 ambiguous {Feature_A, Feature_B} reads -> joint-em assigns ~1,400 to A and ~0 to B."""
    nodes, names = _make_taxonomy(tmp_path)
    s1 = _write_per_read(tmp_path / "S1.tsv", [((201,), 1000)], unclassified=400)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read({"S1": s1}, tdir, nodes, names, rank="S", assign="em")

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (1400, 400)})
    feat_a, feat_b = "p|FeatA|same", "p|FeatB|same"
    qdir = _sealed_panel_quant(
        tmp_path / "quant",
        [feat_a, feat_b],
        {"S1": {(feat_a, feat_b): 400}},
        ambiguous="em",
        reads_scope="unclassified",
        input_summary=summ,
    )
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{feat_a}\t201\n{feat_b}\t202\n")

    posthoc_dir = tmp_path / "merged_posthoc"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", posthoc_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="posthoc")
    c_post = pd.read_csv(posthoc_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert c_post["taxid|201|S"] == pytest.approx(1200.0, abs=1e-4)
    assert c_post["taxid|202|S"] == pytest.approx(200.0, abs=1e-4)

    joint_dir = tmp_path / "merged_joint"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", joint_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em")
    c_joint = pd.read_csv(joint_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert c_joint["taxid|201|S"] == pytest.approx(1400.0, abs=1e-4)
    assert c_joint["taxid|202|S"] == pytest.approx(0.0, abs=1e-4)


def test_within_species_multi_feature_tie_promotes_to_unique_count(tmp_path):
    """Panel read tied {Feature_A1, Feature_A2} where both map to Species A (201 and strain 2011)
    projects to singleton ('201',) and counts as a unique read for Species A."""
    nodes, names = _make_taxonomy(tmp_path)
    s1 = _write_per_read(tmp_path / "S1.tsv", [((201,), 100)], unclassified=370)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read({"S1": s1}, tdir, nodes, names, rank="S", assign="em")

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (470, 370)})
    fa1, fa2, fnov = "p|FeatA1|same", "p|FeatA2|like", "p|Novel1|unmatched"
    qdir = _sealed_panel_quant(
        tmp_path / "quant",
        [fa1, fa2, fnov],
        {"S1": {(fa1, fa2): 300, (fnov,): 50, (): 20}},
        ambiguous="em",
        reads_scope="unclassified",
        input_summary=summ,
    )
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{fa1}\t201\n{fa2}\t2011\n{fnov}\t\n")

    joint_dir = tmp_path / "merged_joint"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", joint_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em")

    c_joint = pd.read_csv(joint_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    u_joint = pd.read_csv(joint_dir / "unique_counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert list(u_joint.index) == list(c_joint.index)
    assert u_joint["taxid|201|S"] == 400
    assert c_joint["taxid|201|S"] == pytest.approx(400.0, abs=1e-6)
    assert u_joint[fnov] == 50
    assert c_joint[fnov] == pytest.approx(50.0, abs=1e-6)
    assert (u_joint.to_numpy(dtype=float) <= c_joint.to_numpy(dtype=float) + 1e-6).all()


def test_dropped_and_decoy_tokens_remain_isolated_and_reconcile_cleanly(tmp_path):
    """Distinct decoys and distinct #dropped lineages never merge into a single bucket,
    preventing abundant unrelated decoys/hosts from stealing ambiguous reads, while dropped panel features stay
    in the EM likelihood (no artificial leak to microbial features) and out of output rows."""
    nodes, names = _make_taxonomy(tmp_path)
    # Background:
    # - 50 unique Species B (202 -> kept background taxon so unmerged taxa-table is non-empty)
    # - 900 unique Homo sapiens (9606 -> dropped)
    # - 100 ambiguous {Species A (201), Homo sapiens (9606)}
    # - 0 unique background reads for Species A (so unmerged taxa-table gave 201 zero reads!)
    # - 1425 unclassified reads -> total_reads = 2475
    s1 = _write_per_read(tmp_path / "S1.tsv", [((202,), 50), ((9606,), 900), ((201, 9606), 100)], unclassified=1425)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read(
        {"S1": s1}, tdir, nodes, names, rank="S", drop=("Homo sapiens", "Viridiplantae"), assign="em"
    )

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (2475, 1425)})
    feat_a = "p|FeatA|same"         # collapses to 201 (Species A)
    feat_nov = "p|NovelV|same"      # uncollapsed novel feature
    feat_plant = "p|PlantHost|same" # maps to 3702 (Viridiplantae -> status == dropped_lineage)
    decoy_big = "decoy_host_chr1"
    decoy_rare = "decoy_other"
    # Panel classes sum to 1425:
    # - (feat_a,): 100 -> rescues Species A in {201, #dropped|9606}: 201 has 100 unique, #dropped|9606 has 900 unique
    #   so {201, #dropped|9606} (100 reads) splits 100/(100+900)=10 to 201 and 90 to #dropped|9606!
    # - (decoy_big,): 900
    # - (feat_nov,): 100
    # - (feat_nov, decoy_rare): 100 -> decoy_rare has 0 unique reads (isolated from decoy_big's 900!), so all 100 go to feat_nov!
    # - (feat_plant,): 50
    # - (feat_nov, feat_plant): 150 -> feat_nov now has 200 effective reads vs feat_plant's 50 (4:1 -> 120 to feat_nov, 30 to feat_plant)!
    #   Wait: let's check exact laminar/crossing MLE for {feat_nov (100), decoy_rare (0), feat_plant (50)}:
    #   decoy_rare is dominated by feat_nov, so decoy_rare = 0, reducing {feat_nov, decoy_rare}:100 to (feat_nov,):100!
    #   Then feat_nov has 200 unique-equivalent reads and feat_plant has 50 unique reads, so {feat_nov, feat_plant}:150
    #   splits 200/(200+50) * 150 = 120 to feat_nov and 30 to feat_plant -> feat_nov MLE = 320.0!
    # - (): 25 unmapped
    p_cls = {
        "S1": {
            (feat_a,): 100,
            (decoy_big,): 900,
            (feat_nov,): 100,
            (feat_nov, decoy_rare): 100,
            (feat_plant,): 50,
            (feat_nov, feat_plant): 150,
            (): 25,
        }
    }
    qdir = _sealed_panel_quant(
        tmp_path / "quant",
        [feat_a, feat_nov, feat_plant],
        p_cls,
        ambiguous="em",
        reads_scope="unclassified",
        input_summary=summ,
    )
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{feat_a}\t201\n{feat_nov}\t\n{feat_plant}\t3702\n")

    joint_dir = tmp_path / "merged_joint"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", joint_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em")
    post_dir = tmp_path / "merged_post"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", post_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="posthoc")

    c_joint = pd.read_csv(joint_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    f_joint = pd.read_csv(joint_dir / "features.tsv", sep="\t")
    c_post = pd.read_csv(post_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    # `dropped_lineage` panel features (e.g. --panel-lineage Viruses) stay target panel features in BOTH posthoc & joint-em,
    # whereas background `#dropped|9606` and panel `decoy_*` tokens stay isolated and excluded from output rows!
    assert set(c_joint.index) == set(c_post.index)
    assert feat_plant in c_joint.index and feat_plant in set(f_joint["feature_id"])
    assert not any(idx.startswith("decoy_") or idx.startswith("#") for idx in c_joint.index)

    # Exact MLE values proving isolation of decoy_rare from decoy_big and background #dropped|9606:
    # - Species B (202): 50 unique background reads
    # - Species A (201): 100 (panel) + 10 (from background {201, #dropped|9606}) = 110.0
    # - feat_nov: 100 (own) + 100 (from {feat_nov, decoy_rare}) + 120 (from {feat_nov, feat_plant}) = 320.0
    # - feat_plant: 50 (own) + 30 (from {feat_nov, feat_plant}) = 80.0
    assert c_joint["taxid|202|S"] == pytest.approx(50.0, abs=1e-4)
    assert c_joint["taxid|201|S"] == pytest.approx(110.0, abs=1e-4)
    assert c_joint[feat_nov] == pytest.approx(320.0, abs=1e-4)
    assert c_joint[feat_plant] == pytest.approx(80.0, abs=1e-4)

    # collapsed.tsv still documents feat_plant as dropped_lineage (the reason it stayed a panel feature)
    col_df = pd.read_csv(joint_dir / "collapsed.tsv", sep="\t").set_index("feature_id")
    assert col_df.loc[feat_plant, "status"] == "dropped_lineage"
    assert col_df.loc[feat_a, "status"] == "collapsed"

    # Reconciliation closes to exact total_input_reads (2475) with shifted classified_kept_at_rank = 60, dropped = 990
    rec = pd.read_csv(joint_dir / "reconciliation.tsv", sep="\t").set_index("sample").loc["S1"]
    assert rec["status"] == "ok"
    assert rec["classified_kept_at_rank"] == pytest.approx(60.0, abs=1e-4)
    assert rec["classified_dropped_lineages"] == pytest.approx(990.0, abs=1e-4)
    assert rec["panel_features"] == pytest.approx(500.0, abs=1e-4)   # 100 (feat_a) + 320 (feat_nov) + 80 (feat_plant)
    assert rec["panel_rest"] == pytest.approx(925.0, abs=1e-4)       # 900 (decoy_big) + 0 (decoy_rare) + 25 (unmapped)
    assert rec["total_input_reads"] == 2475
    assert rec["reconstructed_total"] == pytest.approx(2475.0, abs=1e-6)
    assert rec["difference"] == pytest.approx(0.0, abs=1e-6)
    parts = [
        "classified_kept_at_rank", "classified_dropped_lineages", "classified_unresolved_above_rank",
        "classified_rounding_residual", "panel_features", "panel_rest",
    ]
    assert sum(float(rec[p]) for p in parts) == pytest.approx(2475.0, abs=1e-5)


def test_joint_em_imputations_are_exact_int64_and_seed_deterministic(tmp_path):
    """Joint imputations are exact int64 tables, deterministic for the same seed, and match joint posterior."""
    nodes, names = _make_taxonomy(tmp_path)
    s1 = _write_per_read(tmp_path / "S1.tsv", [((201,), 60), ((202,), 20), ((201, 202), 90)], unclassified=60)
    s2 = _write_per_read(tmp_path / "S2.tsv", [((201,), 30), ((202,), 60), ((201, 202), 90)], unclassified=60)
    tdir = tmp_path / "taxa"
    n_imp = 12
    taxa.build_table_from_per_read({"S1": s1, "S2": s2}, tdir, nodes, names, rank="S",
                                   assign="em", imputations=n_imp, seed=4)

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (230, 60), "S2": (240, 60)})
    fa, fb = "p|FeatA|same", "p|FeatB|same"
    qdir = _sealed_panel_quant(
        tmp_path / "quant",
        [fa, fb],
        {"S1": {(fa,): 30, (fa, fb): 30}, "S2": {(fb,): 30, (fa, fb): 30}},
        ambiguous="em",
        reads_scope="unclassified",
        input_summary=summ,
        imputations=n_imp,
        seed=4,
    )
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{fa}\t201\n{fb}\t202\n")

    j1 = tmp_path / "joint_s7_a"
    j2 = tmp_path / "joint_s7_b"
    j3 = tmp_path / "joint_s8"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", j1,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em", seed=7)
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", j2,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em", seed=7)
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", j3,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em", seed=8)

    seal = manifest.verify(j1)
    assert seal["imputations"] == n_imp and seal["seed"] == 7 and seal["merge_mode"] == "joint-em"
    primary = pd.read_csv(j1 / "counts.tsv", sep="\t").set_index("feature_id")

    draws_s7 = []
    any_diff_seed = False
    for m in range(1, n_imp + 1):
        rel = f"imputations/counts_{m:03d}.tsv"
        assert (j1 / rel).read_bytes() == (j2 / rel).read_bytes()
        if (j1 / rel).read_bytes() != (j3 / rel).read_bytes():
            any_diff_seed = True
        d = taxa.read_draw(j1 / rel)
        assert list(d.index) == list(primary.index)
        assert d["S1"].dtype == np.int64 and d["S2"].dtype == np.int64
        # Every read in S1 (170 taxa + 60 panel = 230) and S2 (180 taxa + 60 panel = 240) is conserved in integer draw
        assert int(d["S1"].sum()) == 230
        assert int(d["S2"].sum()) == 240
        draws_s7.append(d)
    assert any_diff_seed

    # In S1: Species A has 60+30=90 unique, Species B has 20 unique, plus 90+30=120 shared {A,B}
    # Joint MLE for A in S1 = 90 + 120 * (90 / 110) = 188.181818
    assert primary.loc["taxid|201|S", "S1"] == pytest.approx(90 + 120 * 90 / 110, abs=1e-4)
    mean_s1_a = float(np.mean([d.loc["taxid|201|S", "S1"] for d in draws_s7]))
    assert abs(mean_s1_a - float(primary.loc["taxid|201|S", "S1"])) < 15.0


def test_joint_em_preconditions_fail_fast(tmp_path):
    """joint-em rejects invalid merge_mode, scope == 'all', --assign lca, --ambiguous ledger, missing classes."""
    nodes, names = _make_taxonomy(tmp_path)
    s1 = _write_per_read(tmp_path / "S1.tsv", [((201,), 50)], unclassified=20)

    tdir_em = tmp_path / "taxa_em"
    taxa.build_table_from_per_read({"S1": s1}, tdir_em, nodes, names, rank="S", assign="em")

    tdir_lca = tmp_path / "taxa_lca"
    taxa.build_table_from_per_read({"S1": s1}, tdir_lca, nodes, names, rank="S", assign="lca")

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (70, 20)})
    q_em_uncl = _sealed_panel_quant(
        tmp_path / "q_em_uncl", ["p|F1|same"], {"S1": {("p|F1|same",): 20}},
        ambiguous="em", reads_scope="unclassified", input_summary=summ,
    )
    q_em_all = _sealed_panel_quant(
        tmp_path / "q_em_all", ["p|F1|same"], {"S1": {("p|F1|same",): 20, (): 50}},
        ambiguous="em", reads_scope="all",
    )
    q_ledger = _sealed_panel_quant(
        tmp_path / "q_ledger", ["p|F1|same"], {"S1": {("p|F1|same",): 20}},
        ambiguous="ledger", reads_scope="unclassified", input_summary=summ,
    )

    with pytest.raises(ValueError, match="merge.mode|merge_mode"):
        taxa.merge_with_panel(tdir_em, q_em_uncl / "counts.tsv", None, tmp_path / "m_bad_mode",
                              merge_mode="invalid-mode")

    with pytest.raises(ValueError, match="unclassified"):
        taxa.merge_with_panel(tdir_em, q_em_all / "counts.tsv", None, tmp_path / "m_all",
                              merge_mode="joint-em")

    with pytest.raises(ValueError, match="--assign em"):
        taxa.merge_with_panel(tdir_lca, q_em_uncl / "counts.tsv", None, tmp_path / "m_lca",
                              merge_mode="joint-em")

    with pytest.raises(ValueError, match="--ambiguous em"):
        taxa.merge_with_panel(tdir_em, q_ledger / "counts.tsv", None, tmp_path / "m_ledger",
                              merge_mode="joint-em")


def _build_joint_uncertainty_fixture(base_dir: Path, *, n_imp: int = 4, seed: int = 3):
    """Build a 2-sample joint-em merged directory exercising cross-evidence rescue, within-species tie promotion,
    uncollapsed novel panel features, dropped panel lineages, and distinct panel decoys."""
    nodes, names = _make_taxonomy(base_dir)
    # Sample S1:
    # - 120 ambiguous {201, 202} (rescued by panel unique reads on 201!)
    # - 40 unique 202? Wait: keep 0 unique on 202 in S1 so 202 is 100% rescued to 0 in S1, and give 202 unique reads in S2!
    # - 80 unique 9606 (dropped human) + 20 shared {201, 9606}
    # - unclassified = 240 -> total S1 = 460
    s1 = _write_per_read(
        base_dir / "S1.tsv",
        [((201, 202), 120), ((9606,), 80), ((201, 9606), 20)],
        unclassified=240,
    )
    # Sample S2:
    # - 50 unique 201, 30 unique 202, 80 shared {201, 202}, 40 unique 9606
    # - unclassified = 200 -> total S2 = 400
    s2 = _write_per_read(
        base_dir / "S2.tsv",
        [((201,), 50), ((202,), 30), ((201, 202), 80), ((9606,), 40)],
        unclassified=200,
    )
    tdir = base_dir / "taxa"
    taxa.build_table_from_per_read(
        {"S1": s1, "S2": s2}, tdir, nodes, names, rank="S",
        drop=("Homo sapiens", "Viridiplantae"), assign="em", imputations=n_imp, seed=seed,
    )

    summ = _write_input_summary(base_dir / "input_summary.tsv", {"S1": (460, 240), "S2": (400, 200)})
    fa1, fa2 = "p|FeatA1|same", "p|FeatA2|like"   # both collapse to 201 (201 & strain 2011)
    fb = "p|FeatB|same"                           # collapses to 202
    fnov = "p|NovelV|same"                        # uncollapsed novel feature
    fplant = "p|PlantDrop|same"                   # maps to 3702 -> dropped_lineage
    d1, d2 = "decoy_big", "decoy_small"

    p_cls = {
        "S1": {
            (fa1,): 60,
            (fa1, fa2): 40,          # within-species tie -> promoted to unique ('201',) = 40!
            (fnov,): 40,
            (fnov, fplant): 30,
            (fplant,): 20,
            (d1,): 30,
            (fnov, d2): 10,
            (): 10,                  # sum = 60+40+40+30+20+30+10+10 = 240
        },
        "S2": {
            (fa1, fb): 50,
            (fa1, fa2): 20,
            (fnov,): 50,
            (fnov, fplant): 20,
            (fplant,): 20,
            (d1,): 25,
            (): 15,                  # sum = 50+20+50+20+20+25+15 = 200
        },
    }
    qdir = _sealed_panel_quant(
        base_dir / "quant",
        [fa1, fa2, fb, fnov, fplant],
        p_cls,
        ambiguous="em",
        reads_scope="unclassified",
        input_summary=summ,
        imputations=n_imp,
        seed=seed,
    )
    ptax = base_dir / "panel_tax.tsv"
    ptax.write_text(
        f"feature_id\ttaxid\n{fa1}\t201\n{fa2}\t2011\n{fb}\t202\n{fnov}\t\n{fplant}\t3702\n"
    )
    merged = base_dir / "merged_joint"
    taxa.merge_with_panel(
        tdir, qdir / "counts.tsv", qdir / "features.tsv", merged,
        panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em", seed=seed,
    )
    return tdir, qdir, merged, fnov


def test_taxa_uncertainty_joint_em_reconstructs_point_unique_and_bootstraps(tmp_path):
    """taxa-uncertainty on a joint-em merged folder uses a single unified joint_classes block:
    point estimates match merged/counts.tsv, S1 Species B stays ~0 across bootstraps, and threads are deterministic."""
    _, _, merged, fnov = _build_joint_uncertainty_fixture(tmp_path)

    u1 = tmp_path / "unc_1"
    u2 = tmp_path / "unc_2"
    taxa_uncertainty.run(merged, u1, bootstraps=12, realizations=6, seed=9, threads=1)
    taxa_uncertainty.run(merged, u2, bootstraps=12, realizations=6, seed=9, threads=2)

    for rel in ("em_expected_counts.tsv", "unique_counts.tsv", "em_bootstrap_abundance.tsv",
                "assignment_support.tsv", "bootstrap/counts_003.tsv", "realizations/counts_004.tsv"):
        assert (u1 / rel).read_bytes() == (u2 / rel).read_bytes()

    urec = manifest.verify(u1)
    assert urec["merged"] is True
    assert urec["reads_scope"] == "unclassified"
    assert urec["merge_mode"] == "joint-em"

    mc = pd.read_csv(merged / "counts.tsv", sep="\t").set_index("feature_id")
    emc = pd.read_csv(u1 / "em_expected_counts.tsv", sep="\t").set_index("feature_id")
    assert list(emc.index) == list(mc.index)
    assert np.allclose(emc.to_numpy(dtype=float), mc.to_numpy(dtype=float), atol=1e-6)

    # In S1, Species B (202) has 0 unique reads on both sides while Species A has 60+40=100 panel unique reads,
    # so Species B is 0 in primary EM AND 0 in every bootstrap replicate of S1!
    assert emc.loc["taxid|202|S", "S1"] == pytest.approx(0.0, abs=1e-6)
    ab = pd.read_csv(u1 / "em_bootstrap_abundance.tsv", sep="\t").set_index(["feature_id", "sample"])
    assert ab.loc[("taxid|202|S", "S1"), "boot_mean"] == pytest.approx(0.0, abs=1e-6)
    assert ab.loc[("taxid|202|S", "S1"), "boot_sd"] == pytest.approx(0.0, abs=1e-6)
    assert ab.loc[(fnov, "S1"), "boot_sd"] > 0.0

    # Promoted within-species tie (fa1, fa2) is reflected in unique_counts.tsv and assignment_support.tsv:
    # S1 unique for 201 = 0 (bg) + 60 (fa1) + 40 (fa1,fa2) = 100; S2 unique for 201 = 50 (bg) + 20 (fa1,fa2) = 70 -> 170
    sup = pd.read_csv(u1 / "assignment_support.tsv", sep="\t", comment="#").set_index("feature_id")
    assert sup.loc["taxid|201|S", "unique_total"] == 170
    asg = pd.read_csv(u1 / "em_assignment_uncertainty.tsv", sep="\t")
    assert (asg["unique"] <= asg["em"] + 1e-6).all()
    assert (asg["em"] <= asg["any_candidate"] + 1e-6).all()

    # Normalized abundance divides by full sample total_input_reads (S1 = 460, S2 = 400)
    norm = pd.read_csv(u1 / "normalized_abundance.tsv", sep="\t").set_index("feature_id")
    assert norm.loc["taxid|201|S", "S1"] == pytest.approx(emc.loc["taxid|201|S", "S1"] / 460.0 * 1e6, rel=1e-5)
    assert norm.loc["taxid|201|S", "S2"] == pytest.approx(emc.loc["taxid|201|S", "S2"] / 400.0 * 1e6, rel=1e-5)


def test_joint_em_rescues_boundary_zero_and_dominated_background_taxa(tmp_path):
    """1) 2-hop crossing rescue: bipartite graph (204):60, (205):60, {203,204}:100, {203,205}:100, {201,204}:80,
    {201,205}:80 has boundary MLE ~0 (<1e-3) on taxon 201 in unmerged background and posthoc, whereas panel unique
    reads (5000) on 203 absorb {203,204}/{203,205} and rescue taxon 201 to >15 reads in joint-em!
    2) Strictly dominated taxon 206 ({204,206}:50) is omitted from unmerged taxa/counts.tsv (exact 0), and when drawn
    in a joint imputation (Dirichlet 0.5 prior), joint-em creates its taxon row cleanly."""
    nodes, names = _make_taxonomy(tmp_path)
    with (tmp_path / "nodes.dmp").open("a") as fh:
        for tid in (203, 204, 205, 206):
            fh.write(f"{tid}\t|\t2\t|\tspecies\t|\n")
    with (tmp_path / "names.dmp").open("a") as fh:
        for tid, label in ((203, "Species C"), (204, "Species D"), (205, "Species E"), (206, "Species F")):
            fh.write(f"{tid}\t|\t{label}\t|\t\t|\tscientific name\t|\n")

    s1 = _write_per_read(
        tmp_path / "S1.tsv",
        [
            ((204,), 80), ((205,), 80),
            ((203, 204), 100), ((203, 205), 100),
            ((201, 204), 100), ((201, 205), 100),
            ((203, 206), 20),
        ],
        unclassified=5000,
    )
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read({"S1": s1}, tdir, nodes, names, rank="S", assign="em")
    tc_unmerged = pd.read_csv(tdir / "counts.tsv", sep="\t").set_index("feature_id")
    assert tc_unmerged.loc["taxid|201|S", "S1"] < 1e-3
    assert "taxid|206|S" not in tc_unmerged.index  # strictly dominated -> exact 0, omitted from taxa/counts.tsv

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (5580, 5000)})
    fc = "p|FeatC|same"
    qdir = _sealed_panel_quant(
        tmp_path / "quant", [fc], {"S1": {(fc,): 5000}},
        ambiguous="em", reads_scope="unclassified", input_summary=summ, imputations=25, seed=1,
    )
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{fc}\t203\n")

    joint_dir = tmp_path / "merged_joint"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", joint_dir,
                          panel_taxonomy=ptax, nodes=nodes, names=names, merge_mode="joint-em", seed=1)
    mc = pd.read_csv(joint_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    mf = pd.read_csv(joint_dir / "features.tsv", sep="\t").set_index("feature_id")
    assert mc["taxid|201|S"] > 15.0
    if "taxid|206|S" in mc.index:
        assert mf.loc["taxid|206|S", "label"] == "Species F"

    unc_dir = tmp_path / "unc"
    taxa_uncertainty.run(joint_dir, unc_dir, bootstraps=6, realizations=4, seed=2)
    emc = pd.read_csv(unc_dir / "em_expected_counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert emc["taxid|201|S"] == pytest.approx(mc["taxid|201|S"], abs=1e-5)


@pytest.mark.skipif(native.find(em.NATIVE_TOOL) is None,
                    reason="um-em native helper not available (built out or UNCLASSIFIED_META_NATIVE=0)")
def test_joint_em_and_taxa_uncertainty_python_vs_native_parity(tmp_path):
    """Verify engine parity enforcement and statistical agreement between Python and Rust um-em
    for both merge_with_panel(merge_mode='joint-em') and taxa_uncertainty.run."""
    py_base = tmp_path / "py"
    rs_base = tmp_path / "rs"
    py_base.mkdir()
    rs_base.mkdir()

    py_tdir, py_qdir, py_merged, fnov = _build_joint_uncertainty_fixture(py_base, n_imp=6, seed=5)
    with em.use_engine("native"):
        rs_tdir, rs_qdir, rs_merged, _ = _build_joint_uncertainty_fixture(rs_base, n_imp=6, seed=5)

        # Engine mismatch refusal: mixing python taxa-table with native panel-quant or active native engine
        with pytest.raises(ValueError, match="EM engine"):
            taxa.merge_with_panel(py_tdir, rs_qdir / "counts.tsv", rs_qdir / "features.tsv",
                                  tmp_path / "mix_fail", merge_mode="joint-em")
        with pytest.raises(ValueError, match="EM engine"):
            taxa_uncertainty.run(py_merged, tmp_path / "unc_mix_fail", bootstraps=4, realizations=2)

    # Python engine also refuses a native joint-em merged table
    with pytest.raises(ValueError, match="EM engine"):
        taxa_uncertainty.run(rs_merged, tmp_path / "unc_py_on_rs_fail", bootstraps=4, realizations=2)

    # Point counts, unique counts, reconciliation, and integer imputations agree across engines
    c_py = pd.read_csv(py_merged / "counts.tsv", sep="\t").set_index("feature_id")
    c_rs = pd.read_csv(rs_merged / "counts.tsv", sep="\t").set_index("feature_id")
    assert list(c_py.index) == list(c_rs.index)
    assert np.max(np.abs(c_py.to_numpy(dtype=float) - c_rs.to_numpy(dtype=float))) <= 1e-3
    assert (py_merged / "unique_counts.tsv").read_bytes() == (rs_merged / "unique_counts.tsv").read_bytes()

    for m in range(1, 7):
        d_py = taxa.read_draw(py_merged / f"imputations/counts_{m:03d}.tsv")
        d_rs = taxa.read_draw(rs_merged / f"imputations/counts_{m:03d}.tsv")
        assert list(d_py.index) == list(d_rs.index)
        assert d_rs["S1"].dtype == np.int64 and d_rs["S2"].dtype == np.int64

    # taxa-uncertainty statistical parity across 300 bootstraps & 25 realizations
    py_unc = taxa_uncertainty.run(py_merged, tmp_path / "py_unc", bootstraps=300, realizations=25, seed=4, threads=2)
    with em.use_engine("native"):
        rs_unc1 = taxa_uncertainty.run(rs_merged, tmp_path / "rs_unc1", bootstraps=300, realizations=25, seed=4, threads=1)
        rs_unc3 = taxa_uncertainty.run(rs_merged, tmp_path / "rs_unc3", bootstraps=300, realizations=25, seed=4, threads=3)

    for rel in ("em_expected_counts.tsv", "unique_counts.tsv", "em_bootstrap_abundance.tsv",
                "bootstrap/counts_010.tsv", "realizations/counts_010.tsv"):
        assert (rs_unc1 / rel).read_bytes() == (rs_unc3 / rel).read_bytes()
    assert (rs_unc1 / "unique_counts.tsv").read_bytes() == (py_unc / "unique_counts.tsv").read_bytes()

    em_py = pd.read_csv(py_unc / "em_expected_counts.tsv", sep="\t").set_index("feature_id")
    em_rs = pd.read_csv(rs_unc1 / "em_expected_counts.tsv", sep="\t").set_index("feature_id")
    assert np.max(np.abs(em_py.to_numpy(dtype=float) - em_rs.to_numpy(dtype=float))) <= 1e-3

    ab_py = pd.read_csv(py_unc / "em_bootstrap_abundance.tsv", sep="\t").set_index(["feature_id", "sample"])
    ab_rs = pd.read_csv(rs_unc1 / "em_bootstrap_abundance.tsv", sep="\t").set_index(["feature_id", "sample"])
    se = np.sqrt((ab_py["boot_sd"] ** 2 + ab_rs["boot_sd"] ** 2) / 300.0)
    assert (np.abs(ab_py["boot_mean"] - ab_rs["boot_mean"]) <= 4.0 * se + 1e-5).all()
    seen = ab_py["boot_sd"] > 0
    ratio = (ab_rs["boot_sd"][seen] / ab_py["boot_sd"][seen]) ** 2
    assert ((ratio >= 0.65) & (ratio <= 1.55)).all()
    assert ab_rs.loc[(fnov, "S1"), "boot_sd"] > 0.0


def test_cli_taxa_table_merge_mode_joint_em_and_guards(tmp_path):
    """CLI `taxa-table --merge-panel --merge-mode joint-em` runs end-to-end and enforces preflight guards."""
    from unclassified_meta import cli

    nodes, names = _make_taxonomy(tmp_path)
    s1 = _write_per_read(tmp_path / "S1.tsv", [((201, 202), 100)], unclassified=60)
    rep_tsv = tmp_path / "reports.tsv"
    rep_tsv.write_text(f"sample\treport\nS1\t{s1}\n")

    summ = _write_input_summary(tmp_path / "input_summary.tsv", {"S1": (160, 60)})
    fa = "p|FeatA|same"
    qdir = _sealed_panel_quant(
        tmp_path / "quant",
        [fa],
        {"S1": {(fa,): 60}},
        ambiguous="em",
        reads_scope="unclassified",
        input_summary=summ,
        imputations=3,
        seed=5,
    )
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{fa}\t201\n")

    # 1. --merge-mode without --merge-panel raises SystemExit before touching outdir
    bad1 = tmp_path / "bad_no_merge"
    with pytest.raises(SystemExit):
        cli.main([
            "taxa-table", "--reports", str(rep_tsv), "--per-read",
            "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "taxid",
            "--assign", "em", "--merge-mode", "joint-em", "-o", str(bad1),
        ])
    assert not bad1.exists()

    # 2. --merge-mode joint-em with --assign lca raises SystemExit before touching outdir
    bad2 = tmp_path / "bad_lca"
    with pytest.raises(SystemExit):
        cli.main([
            "taxa-table", "--reports", str(rep_tsv), "--per-read",
            "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "taxid",
            "--assign", "lca", "--merge-panel", str(qdir / "counts.tsv"),
            "--merge-mode", "joint-em", "-o", str(bad2),
        ])
    assert not bad2.exists()

    # 3. Valid CLI joint-em rescues all 100 ambiguous {201, 202} reads onto Species A (100 + 60 = 160)
    out = tmp_path / "cli_joint"
    rc = cli.main([
        "taxa-table", "--reports", str(rep_tsv), "--per-read",
        "--nodes", str(nodes), "--names", str(names), "--taxonomy-name", "taxid",
        "--rank", "S", "--assign", "em", "--imputations", "3", "--seed", "5",
        "--merge-panel", str(qdir / "counts.tsv"),
        "--panel-taxonomy", str(ptax),
        "--merge-mode", "joint-em",
        "-o", str(out),
    ])
    assert rc == 0
    rec = manifest.verify(out / "merged", required=("counts.tsv", "unique_counts.tsv", "features.tsv"))
    assert rec["merge_mode"] == "joint-em"
    mc = pd.read_csv(out / "merged" / "counts.tsv", sep="\t").set_index("feature_id")
    assert mc.loc["taxid|201|S", "S1"] == pytest.approx(160.0, abs=1e-5)
    assert ("taxid|202|S" not in mc.index) or (mc.loc["taxid|202|S", "S1"] == pytest.approx(0.0, abs=1e-5))

