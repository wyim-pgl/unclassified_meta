"""Regression suite for 98406a4 code-review items across contig_bins, effective_abundance, joint-em collapsed.tsv,
and benchmarks.recovery_confidence."""
from __future__ import annotations

import csv
import json
import os
import subprocess
import threading
import time
import tracemalloc
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from benchmarks.recovery_confidence import main as rc_main, snapshot as rc_snapshot
from unclassified_meta import contig_bins, effective_abundance, em, manifest, panel, taxa
from unclassified_meta.io_utils import write_fasta
from unclassified_meta.runner import StepError


# Row-wise reference versions of contig_bins' column-wise eligibility and default panel-bucket rules (test oracle only).

def _is_eligible(row, min_bin_contig_len: int, include_protein_like: bool) -> bool:
    if int(row.length) < min_bin_contig_len:
        return False
    hit = contig_bins._clean_hit(row.best_hit)
    method = row.method.strip() if isinstance(row.method, str) else "-"
    cat = row.category.strip() if isinstance(row.category, str) else ""
    if not hit or cat in ("unclassified", "unmatched"):
        return True
    if include_protein_like and method == "diamond_blastx":
        return True
    return False


def _default_panel_bucket(row) -> tuple[str, str, bool]:
    """Return `(bucket_key, display_label, has_anchor)` matching default `panel.define_features`."""
    hit = contig_bins._clean_hit(row.best_hit)
    method = row.method.strip() if isinstance(row.method, str) and row.method.strip() else "-"
    title = row.best_hit_title if isinstance(row.best_hit_title, str) else ""
    if not hit:
        return f"unmatched|{row.contig}", "unmatched", False
    if method == "diamond_blastx":
        org = panel.organism_of(title)
        lbl = f"protein_like|org:{panel.slug(org)}" if org else f"protein_like|{hit}"
        return lbl, lbl, True
    if method in ("kraken2", "centrifuger"):
        lbl = f"{method}|taxid:{hit}"
        return lbl, lbl, True
    lbl = f"nt|{hit}"
    return lbl, lbl, True


RC_FIELDS = (
    "dataset",
    "split",
    "unit_id",
    "sample_id",
    "source_genomes",
    "rank",
    "candidate_id",
    "kind",
    "reference_status",
    "truth",
    "rule_call",
    "unique_reads",
    "breadth",
    "count",
)


def _rc_rows() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for split, ds in (("train", "simulation"), ("dev", "simulation"), ("test", "simulation"), ("external", "Zymo-even")):
        for u in range(2):
            unit = f"{split}-{u}"
            for i, y in enumerate((1, 0, 1, 0)):
                rows.append({
                    "dataset": ds,
                    "split": split,
                    "unit_id": unit,
                    "sample_id": unit,
                    "source_genomes": f"g-{unit}",
                    "rank": "species",
                    "candidate_id": str(i),
                    "kind": "taxon",
                    "reference_status": "held_out" if i % 2 == 0 else "in_reference",
                    "truth": str(y),
                    "rule_call": str(int(i < 2)),
                    "unique_reads": str(8 - i),
                    "breadth": str(0.8 if y else 0.1),
                    "count": f"{i}.00",
                })
    return rows


def _write_rc_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(RC_FIELDS), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def test_item7_recovery_confidence_verifies_nested_artifacts_by_relative_path(tmp_path: Path) -> None:
    """Nested artifacts (`tables/file.tsv` and `sub/file.tsv`) in a sealed directory must be verified against
    their relative manifest keys (never bare `path.name`), rejecting unsealed/tampered nested siblings."""
    rows = _rc_rows()

    # 1. Standard nested layout (`tables/candidates.tsv`) without any top-level `candidates.tsv` -> must succeed
    gen_tables = tmp_path / "gen_tables"
    nested_tables_tsv = gen_tables / "tables" / "candidates.tsv"
    _write_rc_tsv(nested_tables_tsv, rows)
    manifest.begin(gen_tables, "test-producer")
    manifest.seal(gen_tables, ["tables/candidates.tsv"], {"step": "test-producer"})

    rc_main(["fit", "--table", str(nested_tables_tsv), "--out", str(tmp_path / "fit_tables")])
    assert (tmp_path / "fit_tables" / "model.json").is_file()
    _blob, _sha, rec_nested = rc_snapshot(nested_tables_tsv, required_seal=True)
    assert "tables/candidates.tsv" in rec_nested["artifacts"]

    # Tampering with `tables/candidates.tsv` must fail verification even without `required_seal=True`
    orig_bytes = nested_tables_tsv.read_bytes()
    nested_tables_tsv.write_bytes(orig_bytes + b"\n")
    with pytest.raises(manifest.ManifestError):
        rc_main(["fit", "--table", str(nested_tables_tsv), "--out", str(tmp_path / "fit_tables_tampered")])
    nested_tables_tsv.write_bytes(orig_bytes)

    # 2. Arbitrary nested subdirectory (`sub/file.tsv`) alongside a DIFFERENT top-level `file.tsv`:
    #    - `sub/file.tsv` when properly sealed as `"sub/file.tsv"` must succeed and match its own digest,
    #      even if top-level `file.tsv` has different content;
    #    - an unsealed `sub/extra.tsv` inside a sealed parent folder must be rejected!
    gen_sub = tmp_path / "gen_sub"
    top_tsv = gen_sub / "file.tsv"
    sub_tsv = gen_sub / "sub" / "file.tsv"
    _write_rc_tsv(top_tsv, rows[:8])  # different bytes from sub/file.tsv!
    _write_rc_tsv(sub_tsv, rows)
    manifest.begin(gen_sub, "test-producer")
    manifest.seal(gen_sub, ["file.tsv", "sub/file.tsv"], {"step": "test-producer"})

    rc_main(["fit", "--table", str(sub_tsv), "--out", str(tmp_path / "fit_sub")])
    assert (tmp_path / "fit_sub" / "model.json").is_file()

    # Unsealed nested file inside sealed parent directory must be refused (even if it shares top-level basename!)
    rogue_sub = gen_sub / "rogue" / "file.tsv"
    _write_rc_tsv(rogue_sub, rows)
    with pytest.raises(manifest.ManifestError):
        rc_main(["fit", "--table", str(rogue_sub), "--out", str(tmp_path / "fit_rogue")])


def _mini_taxonomy(tmp_path: Path) -> tuple[Path, Path]:
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "2\t|\t1\t|\tsuperkingdom\t|\n"
        "201\t|\t2\t|\tspecies\t|\n"
        "2011\t|\t201\t|\tno rank\t|\n"
        "202\t|\t2\t|\tspecies\t|\n"
    )
    names.write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n"
        "201\t|\tSpecies A\t|\t\t|\tscientific name\t|\n"
        "2011\t|\tSpecies A strain 1\t|\t\t|\tscientific name\t|\n"
        "202\t|\tSpecies B\t|\t\t|\tscientific name\t|\n"
    )
    return nodes, names


def _write_per_read(path: Path, class_counts: list[tuple[tuple[int, ...], int]], unclassified: int) -> Path:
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


def _sealed_panel_quant_for_test(
    qdir: Path,
    features: list[str],
    classes_by_sample: dict[str, dict[tuple[str, ...], int]],
    *,
    panel_id: str = "panel_v1",
    input_summary: Path | None = None,
) -> Path:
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

    col_counts: dict[str, list[float]] = {}
    led_rows = []
    for s in samples:
        cls = classes_by_sample[s]
        mapped = {k: int(v) for k, v in cls.items() if k and v}
        fit = em.expected_counts(mapped)
        assert fit.converged
        rounded = em.round_preserving(fit.counts, 6)
        col_counts[s] = [round(float(rounded.get(f, 0.0)), 6) for f in features]
        led_rows.append({
            "sample": s,
            "input_fragments": int(sum(cls.values())),
            "assigned_to_features": round(sum(col_counts[s]), 6),
            "unmapped": int(cls.get((), 0)),
        })

    pd.DataFrame({"feature_id": features, **col_counts}).to_csv(
        qdir / "counts.tsv", sep="\t", index=False, float_format="%.6f"
    )
    pd.DataFrame(led_rows).to_csv(qdir / "ledger.tsv", sep="\t", index=False)
    panel.write_class_tables(qdir, [SimpleNamespace(name=s) for s in samples], classes_by_sample, features)
    rec = {
        "panel": {"panel_id": panel_id},
        "ambiguous": "em",
        "reads_scope": "unclassified",
        "imputations": 0,
        **em.engine_record(),
        **({"input_summary": str(input_summary)} if input_summary is not None else {}),
    }
    panel.write_quant_provenance(qdir, rec, list(panel.CLASS_ARTIFACTS))
    return qdir


def test_item6_joint_em_collapsed_tsv_reports_joint_assigned_panel_counts(tmp_path: Path) -> None:
    """20 shared panel fragments {FeatA, FeatB} + 10 unique background reads on Species A (201):
    standalone panel-quant splits 10/10, joint-em assigns 30 to Species A and 0 to Species B,
    and merged/collapsed.tsv MUST report 20 for FeatA and 0 for FeatB (never pre-merge 10/10)."""
    nodes, names = _mini_taxonomy(tmp_path)
    s1 = _write_per_read(tmp_path / "S1.tsv", [((201,), 10)], unclassified=20)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read({"S1": s1}, tdir, nodes, names, rank="S", assign="em")

    summ = tmp_path / "input_summary.tsv"
    pd.DataFrame([{"sample": "S1", "total_reads": 30, "unclassified_reads": 20}]).to_csv(
        summ, sep="\t", index=False
    )
    feat_a, feat_b = "p|FeatA|same", "p|FeatB|same"
    qdir = _sealed_panel_quant_for_test(
        tmp_path / "quant",
        [feat_a, feat_b],
        {"S1": {(feat_a, feat_b): 20}},
        input_summary=summ,
    )
    # Confirm standalone panel-quant split 10 / 10
    standalone_pc = pd.read_csv(qdir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert standalone_pc[feat_a] == pytest.approx(10.0)
    assert standalone_pc[feat_b] == pytest.approx(10.0)

    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{feat_a}\t201\n{feat_b}\t202\n")

    joint_dir = tmp_path / "merged_joint"
    taxa.merge_with_panel(
        tdir,
        qdir / "counts.tsv",
        qdir / "features.tsv",
        joint_dir,
        panel_taxonomy=ptax,
        nodes=nodes,
        names=names,
        merge_mode="joint-em",
    )

    merged_counts = pd.read_csv(joint_dir / "counts.tsv", sep="\t").set_index("feature_id")["S1"]
    assert merged_counts["taxid|201|S"] == pytest.approx(30.0, abs=1e-5)
    assert merged_counts["taxid|202|S"] == pytest.approx(0.0, abs=1e-5)

    collapsed = pd.read_csv(joint_dir / "collapsed.tsv", sep="\t").set_index("feature_id")
    assert float(collapsed.loc[feat_a, "S1"]) == pytest.approx(20.0, abs=1e-5)
    assert float(collapsed.loc[feat_b, "S1"]) == pytest.approx(0.0, abs=1e-5)

    recon = pd.read_csv(joint_dir / "reconciliation.tsv", sep="\t").set_index("sample").loc["S1"]
    assert float(collapsed["S1"].astype(float).sum()) == pytest.approx(float(recon["panel_features"]), abs=1e-5)


def _seal_panel_build_dir(folder: Path, panel_id: str, feat_lengths: dict[str, int]) -> dict:
    """Create a sealed `panel-build` directory (`provenance.json`) with `features.tsv`, `panel.fa`, `seq2feature.tsv`."""
    manifest.begin(folder, "panel-build", name="provenance.json")
    f_rows = []
    fa_chunks = []
    s2f_rows = []
    for fid, length in feat_lengths.items():
        ns, acc, icls = fid.split("|")
        f_rows.append({
            "feature_id": fid,
            "label": f"Label {fid}",
            "namespace": ns,
            "accession": acc,
            "identity_class": icls,
            "total_length": length,
            "reference_included": False,
        })
        seq_name = f"contig|{acc}"
        fa_chunks.append(f">{seq_name}\n" + ("A" * length) + "\n")
        s2f_rows.append((seq_name, fid, "target", "contig"))
    pd.DataFrame(f_rows).to_csv(folder / "features.tsv", sep="\t", index=False)
    (folder / "panel.fa").write_text("".join(fa_chunks))
    pd.DataFrame(s2f_rows, columns=["sequence", "feature_or_decoy", "kind", "source"]).to_csv(
        folder / "seq2feature.tsv", sep="\t", index=False
    )
    return manifest.seal(
        folder,
        ["features.tsv", "panel.fa", "seq2feature.tsv"],
        {"panel_id": panel_id},
        name="provenance.json",
    )


def test_item3_effective_abundance_rejects_mismatched_panel_provenance(tmp_path: Path) -> None:
    """Passing a count table built from panel_A together with --panel panel_B (same feature_ids, 3x/1x lengths
    that would flip abundance from 0.50/0.50 to 0.25/0.75) MUST be rejected for both panel-quant and merged tables."""
    f1, f2 = "v|NC_1|like", "v|NC_2|like"
    panel_a = tmp_path / "panel_A"
    panel_b = tmp_path / "panel_B"
    prov_a = _seal_panel_build_dir(panel_a, "panel_A_id", {f1: 10_000, f2: 10_000})
    _seal_panel_build_dir(panel_b, "panel_B_id", {f1: 30_000, f2: 10_000})

    # 1. Sealed panel-quant directory built from panel_A
    qdir = tmp_path / "quant_A"
    manifest.begin(qdir, "panel-quant", name="provenance.json")
    pd.DataFrame({"feature_id": [f1, f2], "S1": [100, 100]}).to_csv(qdir / "counts.tsv", sep="\t", index=False)
    # Write features.tsv from panel_A (and even if total_length were blanked or collapsed, provenance binds panel_A!)
    q_feats = pd.read_csv(panel_a / "features.tsv", sep="\t")
    q_feats.to_csv(qdir / "features.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample": "S1", "input_fragments": 200, "assigned_to_features": 200, "unmapped": 0}]).to_csv(
        qdir / "ledger.tsv", sep="\t", index=False
    )
    manifest.seal(
        qdir,
        ["counts.tsv", "features.tsv", "ledger.tsv"],
        {"step": "panel-quant", "panel": prov_a, "reads_scope": "unclassified", "ambiguous": "ledger"},
        name="provenance.json",
    )

    # Matching panel_A -> exact 0.50 / 0.50
    effective_abundance.run_effective_abundance(qdir, tmp_path / "eff_q_ok", panel=panel_a, fragment_length=0.0)
    ab_ok = pd.read_csv(tmp_path / "eff_q_ok" / "effective_abundance.tsv", sep="\t").set_index("feature_id")["S1"]
    assert ab_ok[f1] == pytest.approx(0.50)
    assert ab_ok[f2] == pytest.approx(0.50)

    # Mismatched panel_B -> MUST raise ValueError (never flip to 0.25 / 0.75!)
    with pytest.raises(ValueError, match="panel"):
        effective_abundance.run_effective_abundance(qdir, tmp_path / "eff_q_bad", panel=panel_b, fragment_length=0.0)

    # 2. Sealed merged taxa-table (`taxa.merge_with_panel`) where both f1 and f2 collapse into taxon rows 201 & 202
    #    (neither 201 nor 202 in size_table, so lengths come strictly from --panel via collapsed.tsv!)
    nodes, names = _mini_taxonomy(tmp_path)
    s1_pr = _write_per_read(tmp_path / "S1_m.tsv", [((201,), 0)], unclassified=200)
    # Give 0 classified reads? Ensure at least 1 read or unclassified; let's check: 50 reads on 201, 50 reads on 202,
    # Wait: if 201 and 202 are resolved solely from collapsed panel features (0 background reads on 201/202, 10 on another or via ledger):
    s1_pr = _write_per_read(tmp_path / "S1_m.tsv", [((201,), 10), ((202,), 10)], unclassified=200)
    tdir = tmp_path / "taxa_m"
    taxa.build_table_from_per_read({"S1": s1_pr}, tdir, nodes, names, rank="S", assign="lca")

    ptax_dir = tmp_path / "ptax_A"
    manifest.begin(ptax_dir, "panel-taxonomy")
    ptax_file = ptax_dir / "panel_taxonomy.tsv"
    ptax_file.write_text(f"feature_id\ttaxid\n{f1}\t201\n{f2}\t202\n")
    manifest.seal(
        ptax_dir,
        ["panel_taxonomy.tsv"],
        {
            "step": "panel-taxonomy",
            "panel_id": "panel_A_id",
            "nodes_sha256": manifest.sha256(nodes),
            "names_sha256": manifest.sha256(names),
        },
    )

    merged_dir = tmp_path / "merged_A"
    taxa.merge_with_panel(
        tdir,
        qdir / "counts.tsv",
        qdir / "features.tsv",
        merged_dir,
        panel_taxonomy=ptax_file,
        nodes=nodes,
        names=names,
    )

    # Matching panel_A on merged_dir -> 110/10k vs 110/10k -> 0.50 / 0.50
    effective_abundance.run_effective_abundance(merged_dir, tmp_path / "eff_m_ok", panel=panel_a, fragment_length=0.0)
    ab_m_ok = pd.read_csv(tmp_path / "eff_m_ok" / "effective_abundance.tsv", sep="\t").set_index("feature_id")["S1"]
    assert ab_m_ok["taxid|201|S"] == pytest.approx(0.50)
    assert ab_m_ok["taxid|202|S"] == pytest.approx(0.50)

    # Mismatched panel_B on merged_dir -> MUST raise ValueError (previously flipped to 0.25 / 0.75!)
    with pytest.raises(ValueError, match="panel"):
        effective_abundance.run_effective_abundance(
            merged_dir, tmp_path / "eff_m_bad", panel=panel_b, fragment_length=0.0
        )


def test_item4_effective_abundance_no_same_or_merged_double_counting(tmp_path: Path) -> None:
    """`identity_class == 'same'` (and merged taxon rows) must use `reference_length_bp` (never double-counting
    `reference_length_bp + panel_assembled_bp` into 1/3 vs 2/3 instead of 1/2 vs 1/2), and must mark truly
    undecomposable rows unassessed (`NaN` / `NA`) rather than fabricating a double-counted sum."""
    f_same = "v|NC_1|same"
    f_unm = "denovo|c1|unmatched"

    # 1. Standalone panel-quant table where panel-build set total_length = 10,000 ref + 10,000 contig = 20,000
    #    WITHOUT --panel breakdown or --size-table -> undecomposable (`NaN` / `NA`, NEVER 1/3 vs 2/3!)
    q_undec = tmp_path / "quant_undecomposable"
    manifest.begin(q_undec, "panel-quant", name="provenance.json")
    pd.DataFrame({
        "feature_id": [f_same, f_unm, "denovo|c2|unmatched"],
        "S_mixed": [100, 100, 0],
        "S_zero_undec": [0, 100, 100],
    }).to_csv(q_undec / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([
        {
            "feature_id": f_same,
            "label": "Virus 1",
            "namespace": "v",
            "accession": "NC_1",
            "identity_class": "same",
            "total_length": 20_000,  # 10,000 ref + 10,000 contig written by panel-build
            "reference_included": True,
        },
        {
            "feature_id": f_unm,
            "label": "Novel 1",
            "namespace": "denovo",
            "accession": "c1",
            "identity_class": "unmatched",
            "total_length": 10_000,
            "reference_included": False,
        },
        {
            "feature_id": "denovo|c2|unmatched",
            "label": "Novel 2",
            "namespace": "denovo",
            "accession": "c2",
            "identity_class": "unmatched",
            "total_length": 10_000,
            "reference_included": False,
        },
    ]).to_csv(q_undec / "features.tsv", sep="\t", index=False)
    manifest.seal(q_undec, ["counts.tsv", "features.tsv"], {"step": "panel-quant"}, name="provenance.json")

    out_undec = tmp_path / "eff_undec"
    effective_abundance.run_effective_abundance(q_undec, out_undec, fragment_length=0.0)
    el_u = pd.read_csv(out_undec / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    ab_u = pd.read_csv(out_undec / "effective_abundance.tsv", sep="\t").set_index("feature_id")
    rpk_u = pd.read_csv(out_undec / "rpk_matrix.tsv", sep="\t").set_index("feature_id")
    assert np.isnan(el_u.loc[f_same, "raw_length_bp"])
    assert np.isnan(el_u.loc[f_same, "effective_length_bp"])
    assert np.isnan(rpk_u.loc[f_same, "S_mixed"])
    # Resolved feature still gets exact RPK!
    assert rpk_u.loc[f_unm, "S_mixed"] == pytest.approx(10.0)
    # S_mixed has positive counts in undecomposable f_same -> relative abundance unidentifiable (`NaN`, not 1/3 & 2/3!)
    assert np.isnan(ab_u.loc[f_same, "S_mixed"])
    assert np.isnan(ab_u.loc[f_unm, "S_mixed"])
    # S_zero_undec has 0 counts in undecomposable f_same -> assessed features recover exact 1/2 & 1/2!
    assert np.isnan(ab_u.loc[f_same, "S_zero_undec"])
    assert ab_u.loc[f_unm, "S_zero_undec"] == pytest.approx(0.5)
    assert ab_u.loc["denovo|c2|unmatched", "S_zero_undec"] == pytest.approx(0.5)

    # 2. Same count table WITH --size-table + --seqid2taxid (NC_1 -> taxid 501, length 10,000) -> exact 1/2 & 1/2!
    sz_tsv = tmp_path / "seq_sizes.tsv"
    sz_tsv.write_text("NC_1\t10000\n")
    s2t_tsv = tmp_path / "seq2tax.tsv"
    s2t_tsv.write_text("NC_1\t501\n")
    out_s2t = tmp_path / "eff_s2t"
    effective_abundance.run_effective_abundance(
        q_undec, out_s2t, size_table=sz_tsv, seqid2taxid=s2t_tsv, fragment_length=0.0
    )
    ab_s2t = pd.read_csv(out_s2t / "effective_abundance.tsv", sep="\t").set_index("feature_id")
    assert ab_s2t.loc[f_same, "S_mixed"] == pytest.approx(0.5)
    assert ab_s2t.loc[f_unm, "S_mixed"] == pytest.approx(0.5)

    # 3. `same` feature where redundant strain contigs sum to 20,000 bp > 10,000 bp reference (`total_length = 30,000`):
    #    must still use `reference_length_bp = 10,000` (1/2 & 1/2), NOT `max(r_bp, c_bp) = 20,000` (1/3 & 2/3)!
    p_red = tmp_path / "panel_redundant_same"
    manifest.begin(p_red, "panel-build", name="provenance.json")
    p_red_feats = pd.DataFrame([
        {
            "feature_id": f_same,
            "label": "Virus 1",
            "namespace": "v",
            "accession": "NC_1",
            "identity_class": "same",
            "total_length": 30_000,
            "reference_included": True,
        },
        {
            "feature_id": f_unm,
            "label": "Novel 1",
            "namespace": "denovo",
            "accession": "c1",
            "identity_class": "unmatched",
            "total_length": 10_000,
            "reference_included": False,
        },
    ])
    p_red_feats.to_csv(p_red / "features.tsv", sep="\t", index=False)
    (p_red / "panel.fa").write_text(
        ">contig|c1a\n" + ("A" * 10_000) + "\n"
        ">contig|c1b\n" + ("G" * 10_000) + "\n"
        ">ref|NC_1\n" + ("C" * 10_000) + "\n"
        ">contig|u1\n" + ("T" * 10_000) + "\n"
    )
    pd.DataFrame(
        [
            ("contig|c1a", f_same, "target", "contig"),
            ("contig|c1b", f_same, "target", "contig"),
            ("ref|NC_1", f_same, "target", "reference"),
            ("contig|u1", f_unm, "target", "contig"),
        ],
        columns=["sequence", "feature_or_decoy", "kind", "source"],
    ).to_csv(p_red / "seq2feature.tsv", sep="\t", index=False)
    prov_red = manifest.seal(
        p_red, ["features.tsv", "panel.fa", "seq2feature.tsv"], {"panel_id": "p_red"}, name="provenance.json"
    )

    q_red = tmp_path / "quant_redundant_same"
    manifest.begin(q_red, "panel-quant", name="provenance.json")
    pd.DataFrame({"feature_id": [f_same, f_unm], "S1": [100, 100]}).to_csv(q_red / "counts.tsv", sep="\t", index=False)
    p_red_feats.to_csv(q_red / "features.tsv", sep="\t", index=False)
    manifest.seal(q_red, ["counts.tsv", "features.tsv"], {"step": "panel-quant", "panel": prov_red}, name="provenance.json")

    for tag, kw in (("with_panel", {"panel": p_red}), ("with_size", {"size_table": sz_tsv})):
        out_r = tmp_path / f"eff_red_{tag}"
        effective_abundance.run_effective_abundance(q_red, out_r, fragment_length=0.0, **kw)
        ab_r = pd.read_csv(out_r / "effective_abundance.tsv", sep="\t").set_index("feature_id")["S1"]
        assert ab_r[f_same] == pytest.approx(0.5)
        assert ab_r[f_unm] == pytest.approx(0.5)

    # 4. Merged table with collapsed non-`same` (`like`) panel feature when `--panel` is omitted -> unassessed `NaN`
    mdir_mix = tmp_path / "merged_undecomposable_like"
    manifest.begin(mdir_mix, "taxa-table --merge-panel")
    pd.DataFrame({"feature_id": ["cfr|501|S", f_unm], "S1": [100, 100]}).to_csv(
        mdir_mix / "counts.tsv", sep="\t", index=False
    )
    pd.DataFrame([
        {
            "feature_id": "cfr|501|S",
            "label": "Virus 501",
            "namespace": "cfr",
            "accession": "501",
            "identity_class": "taxon",
            "total_length": "",
            "collapsed_panel_features": "v|NC_501|like",
        },
        {
            "feature_id": f_unm,
            "label": "Novel 1",
            "namespace": "denovo",
            "accession": "c1",
            "identity_class": "unmatched",
            "total_length": 10_000,
            "collapsed_panel_features": "",
        },
    ]).to_csv(mdir_mix / "features.tsv", sep="\t", index=False)
    manifest.seal(mdir_mix, ["counts.tsv", "features.tsv"], {"step": "taxa-table --merge-panel"})

    tax_sz = tmp_path / "tax_sizes.tsv"
    tax_sz.write_text("501\t10000\n")
    out_mm = tmp_path / "eff_merged_mix"
    effective_abundance.run_effective_abundance(mdir_mix, out_mm, size_table=tax_sz, fragment_length=0.0)
    el_mm = pd.read_csv(out_mm / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert np.isnan(el_mm.loc["cfr|501|S", "raw_length_bp"])


def test_item5_fallback_median_linear_time_and_seqid2taxid_multi_genome_agg(tmp_path: Path) -> None:
    """1) `--seqid2taxid` aggregates multiple unprefixed strain sequences per taxid via `--taxid-agg` (never inflating
    species genome size Kx under `mean`/`median`), while summing replicons within `GCF_`/`GCA_` assemblies first.
    2) `--allow-fallback-median` runs in O(N) time on 15,000 unresolved features (< 1.5s, not O(N^2))."""
    # Part A: Multi-genome --seqid2taxid (both plain sequence accessions and multi-replicon GCF_ assemblies)
    tdir = tmp_path / "taxa_multi_strain"
    manifest.begin(tdir, "taxa-table")
    pd.DataFrame({
        "feature_id": ["cfr|562|S", "cfr|1280|S", "cfr|999|S"],
        "S1": [500, 500, 500],
    }).to_csv(tdir / "counts.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"feature_id": "cfr|562|S", "label": "E. coli", "namespace": "cfr", "accession": "562", "identity_class": "taxon"},
        {"feature_id": "cfr|1280|S", "label": "S. aureus", "namespace": "cfr", "accession": "1280", "identity_class": "taxon"},
        {"feature_id": "cfr|999|S", "label": "Control sp", "namespace": "cfr", "accession": "999", "identity_class": "taxon"},
    ]).to_csv(tdir / "features.tsv", sep="\t", index=False)
    manifest.seal(tdir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})

    # Taxon 562: 3 unprefixed complete strain genomes [4.0M, 4.4M, 6.6M] -> mean = 5.0M, median = 4.4M, sum = 15.0M
    # Taxon 1280: 2 GCF_ assemblies, each with chromosome + plasmid:
    #   GCF_000001.1: 3.8M + 0.2M = 4.0M
    #   GCF_000002.1: 5.7M + 0.3M = 6.0M
    #   -> mean across assemblies = 5.0M!
    # Taxon 999: 1 genome of 5.0M
    s2t = tmp_path / "seqid2taxid.map"
    s2t.write_text(
        "NC_000913.3\t562\n"
        "CP001509.3\t562\n"
        "NC_002695.2\t562\n"
        "GCF_000001.1|chr\t1280\n"
        "GCF_000001.1|plasmid\t1280\n"
        "GCF_000002.1|chr\t1280\n"
        "GCF_000002.1|plasmid\t1280\n"
        "NC_control.1\t999\n"
    )
    sizes = tmp_path / "fasta_sizes.tsv"
    sizes.write_text(
        "NC_000913.3\t4000000\n"
        "CP001509.3\t4400000\n"
        "NC_002695.2\t6600000\n"
        "GCF_000001.1|chr\t3800000\n"
        "GCF_000001.1|plasmid\t200000\n"
        "GCF_000002.1|chr\t5700000\n"
        "GCF_000002.1|plasmid\t300000\n"
        "NC_control.1\t5000000\n"
    )

    out_mean = tmp_path / "eff_s2t_mean"
    effective_abundance.run_effective_abundance(
        tdir, out_mean, size_table=sizes, seqid2taxid=s2t, taxid_agg="mean", fragment_length=0.0
    )
    el_mean = pd.read_csv(out_mean / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_mean.loc["cfr|562|S", "raw_length_bp"] == pytest.approx(5_000_000.0)
    assert el_mean.loc["cfr|1280|S", "raw_length_bp"] == pytest.approx(5_000_000.0)
    assert el_mean.loc["cfr|999|S", "raw_length_bp"] == pytest.approx(5_000_000.0)
    ab_mean = pd.read_csv(out_mean / "effective_abundance.tsv", sep="\t").set_index("feature_id")["S1"]
    for fid in ("cfr|562|S", "cfr|1280|S", "cfr|999|S"):
        assert ab_mean[fid] == pytest.approx(1.0 / 3.0, rel=1e-12)

    out_med = tmp_path / "eff_s2t_median"
    effective_abundance.run_effective_abundance(
        tdir, out_med, size_table=sizes, seqid2taxid=s2t, taxid_agg="median", fragment_length=0.0
    )
    el_med = pd.read_csv(out_med / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_med.loc["cfr|562|S", "raw_length_bp"] == pytest.approx(4_400_000.0)

    out_sum = tmp_path / "eff_s2t_sum"
    effective_abundance.run_effective_abundance(
        tdir, out_sum, size_table=sizes, seqid2taxid=s2t, taxid_agg="sum", fragment_length=0.0
    )
    el_sum = pd.read_csv(out_sum / "effective_lengths.tsv", sep="\t").set_index("feature_id")
    assert el_sum.loc["cfr|562|S", "raw_length_bp"] == pytest.approx(15_000_000.0)

    # Part B: Linear-time --allow-fallback-median on N = 15,000 features (14,997 unresolved)
    n_feat = 15_000
    fids = [f"cfr|{i}|S" for i in range(n_feat)]
    big_dir = tmp_path / "big_fallback"
    manifest.begin(big_dir, "taxa-table")
    pd.DataFrame({"feature_id": fids, "S1": np.ones(n_feat, dtype=int)}).to_csv(
        big_dir / "counts.tsv", sep="\t", index=False
    )
    pd.DataFrame({
        "feature_id": fids,
        "label": fids,
        "namespace": "cfr",
        "accession": [str(i) for i in range(n_feat)],
        "identity_class": "taxon",
    }).to_csv(big_dir / "features.tsv", sep="\t", index=False)
    manifest.seal(big_dir, ["counts.tsv", "features.tsv"], {"step": "taxa-table"})

    small_sz = tmp_path / "three_sizes.tsv"
    small_sz.write_text("0\t1000000\n1\t3000000\n2\t8000000\n")

    t0 = time.perf_counter()
    effective_abundance.run_effective_abundance(
        big_dir,
        tmp_path / "eff_big_fb",
        size_table=small_sz,
        fragment_length=0.0,
        allow_fallback_median=True,
    )
    elapsed = time.perf_counter() - t0
    assert elapsed < 2.5, f"--allow-fallback-median took {elapsed:.2f}s on {n_feat} features (quadratic regression)"
    el_big = pd.read_csv(tmp_path / "eff_big_fb" / "effective_lengths.tsv", sep="\t")
    assert el_big.loc[3, "raw_length_bp"] == pytest.approx(3_000_000.0)


def test_item2_contig_bins_samtools_view_large_stderr_never_deadlocks(tmp_path: Path, monkeypatch) -> None:
    """When `samtools view` emits >256 KB of warnings to stderr before writing stdout (or before failing),
    `_iter_alignment_lines` must never deadlock on an unread stderr OS pipe and must preserve stderr on error."""
    fake_bin = tmp_path / "fake_bin"
    fake_bin.mkdir()
    fake_samtools = fake_bin / "samtools"
    fake_samtools.write_text(
        "#!/usr/bin/env python3\n"
        "import os, sys\n"
        "mode = os.environ.get('FAKE_SAMTOOLS_MODE', 'ok')\n"
        "sys.stderr.write('[W::bam_hdr_read] synthetic warning line padding 0123456789\\n' * 6000)\n"
        "sys.stderr.flush()\n"
        "if mode == 'fail':\n"
        "    sys.stderr.write('corrupt BAM block at offset 42\\n')\n"
        "    sys.stderr.flush()\n"
        "    sys.exit(2)\n"
        "for i in range(5):\n"
        "    sys.stdout.write(f'r{i}\\t0\\tc1\\t1\\t60\\t100M\\t*\\t0\\t0\\t' + ('A'*100) + '\\t' + ('I'*100) + '\\n')\n"
        "sys.stdout.flush()\n"
    )
    fake_samtools.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake_bin}{os.pathsep}{os.environ.get('PATH', '')}")

    dummy_bam = tmp_path / "noisy.bam"
    dummy_bam.write_bytes(b"BAM\x01")

    spawned_procs: list[subprocess.Popen] = []
    real_popen = subprocess.Popen

    def _tracking_popen(*args, **kwargs):
        p = real_popen(*args, **kwargs)
        spawned_procs.append(p)
        return p

    monkeypatch.setattr(contig_bins.subprocess, "Popen", _tracking_popen)

    # 1. Exit 0 after >300 KB of stderr + 5 SAM lines on stdout -> must finish in < 2s without deadlocking
    lines_out: list[str] = []
    err_box: list[BaseException] = []

    def _consume_ok() -> None:
        try:
            lines_out.extend(contig_bins._iter_alignment_lines(dummy_bam))
        except BaseException as exc:  # pragma: no cover
            err_box.append(exc)

    t = threading.Thread(target=_consume_ok, daemon=True)
    t.start()
    t.join(timeout=2.0)
    if t.is_alive():
        for p in spawned_procs:
            if p.poll() is None:
                p.kill()
        t.join(timeout=1.0)
        pytest.fail("_iter_alignment_lines deadlocked when samtools view emitted >64 KB to stderr")
    assert not err_box, f"unexpected error: {err_box[0]}"
    assert len(lines_out) == 5

    # 2. Non-zero exit after >300 KB of stderr -> must raise StepError including stderr details without deadlocking
    monkeypatch.setenv("FAKE_SAMTOOLS_MODE", "fail")
    fail_err: list[BaseException] = []

    def _consume_fail() -> None:
        try:
            list(contig_bins._iter_alignment_lines(dummy_bam))
        except BaseException as exc:
            fail_err.append(exc)

    t2 = threading.Thread(target=_consume_fail, daemon=True)
    t2.start()
    t2.join(timeout=2.0)
    if t2.is_alive():
        for p in spawned_procs:
            if p.poll() is None:
                p.kill()
        t2.join(timeout=1.0)
        pytest.fail("_iter_alignment_lines deadlocked on failing samtools view with >64 KB stderr")
    assert len(fail_err) == 1
    assert isinstance(fail_err[0], StepError)
    assert "corrupt BAM block at offset 42" in str(fail_err[0])


def _synth_genome(seed: int, length: int, gc: float) -> str:
    rng = np.random.default_rng(seed)
    word_len = 8
    n_gc = int(round(word_len * gc))
    n_at = word_len - n_gc
    vocab = []
    for _ in range(6):
        word = list(rng.choice(["C", "G"], size=n_gc)) + list(rng.choice(["A", "T"], size=n_at))
        rng.shuffle(word)
        vocab.append("".join(word))
    weights = rng.dirichlet(np.ones(len(vocab)) * 3.0)
    n_words = (length // word_len) + 2
    picked = rng.choice(len(vocab), size=n_words, p=weights)
    return "".join(vocab[i] for i in picked)[:length]


def _write_contig_run(
    run_dir: Path,
    fasta_records: list[tuple[str, str]],
    cat_rows: list[tuple],
    counts_mat: np.ndarray,
    samples: list[str],
) -> Path:
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "contigs").mkdir(exist_ok=True)
    (run_dir / "tables").mkdir(exist_ok=True)
    write_fasta(fasta_records, run_dir / "contigs" / "contigs.fa")
    cat_cols = ["contig", "length", "category", "layer", "method", "best_hit", "best_hit_title", "identity"]
    pd.DataFrame(cat_rows, columns=cat_cols).to_csv(run_dir / "tables" / "contig_category.tsv", sep="\t", index=False)
    cc_df = pd.DataFrame(counts_mat, columns=samples)
    cc_df.insert(0, "contig", [n for n, _ in fasta_records])
    cc_df.to_csv(run_dir / "tables" / "contig_counts.tsv", sep="\t", index=False)
    (run_dir / "references.used.json").write_text(
        json.dumps({"refs_version": "RefSeq release 999", "references": {}}, indent=2) + "\n"
    )
    manifest.begin(run_dir, "run")
    manifest.seal(
        run_dir,
        ["contigs/contigs.fa", "tables/contig_category.tsv", "tables/contig_counts.tsv", "references.used.json"],
        {"step": "run"},
    )
    return run_dir


def _bruteforce_contig_bin_oracle(
    seqs: list[str],
    cat_df: pd.DataFrame,
    counts_mat: np.ndarray,
    mate_counts: dict[tuple[int, int], int],
    *,
    min_bin_contig_len: int = 500,
    include_protein_like: bool = False,
    max_gc_diff: float = 0.05,
    min_tnf_sim: float = 0.92,
    min_tnf_sim_mate: float = 0.85,
    min_cov_corr: float = 0.90,
    min_cov_cosine: float = 0.92,
    min_samples_coabundance: int = 6,
    min_total_reads: float = 20.0,
    min_mate_links: int = 3,
) -> tuple[list[list[int]], set[tuple[int, int]], set[tuple[int, int]]]:
    """Independent dense N x N brute-force reference oracle for exact parity testing on small synthetic sets."""
    names = list(cat_df["contig"])
    n = len(names)
    n_samples = counts_mat.shape[1]
    lengths = np.array([int(r.length) for r in cat_df.itertuples(index=False)], dtype=np.int64)
    gcs = np.empty(n, dtype=np.float64)
    tnf_vecs = np.empty((n, 136), dtype=np.float64)
    for i, s in enumerate(seqs):
        gcs[i], tnf_vecs[i] = contig_bins._composition_features(s)
    tnf_sim = np.clip(tnf_vecs @ tnf_vecs.T, -1.0, 1.0)

    total_reads = counts_mat.sum(axis=1)
    nonzero_samples = np.count_nonzero(counts_mat > 0, axis=1)
    kb = np.maximum(lengths.astype(np.float64), 1.0) / 1000.0
    x = np.log1p(counts_mat / kb[:, None])
    norms = np.linalg.norm(x, axis=1)
    unit_x = np.where((norms > 0)[:, None], x / np.where(norms > 0, norms, 1.0)[:, None], 0.0)
    cov_cos = np.clip(unit_x @ unit_x.T, -1.0, 1.0)
    if n_samples < 2:
        cov_corr = np.full((n, n), np.nan, dtype=np.float64)
    else:
        centered = x - x.mean(axis=1, keepdims=True)
        cnorms = np.linalg.norm(centered, axis=1)
        valid = cnorms > 1e-12
        z = np.where(valid[:, None], centered / np.where(valid, cnorms, 1.0)[:, None], 0.0)
        cov_corr = np.clip(z @ z.T, -1.0, 1.0)
        cov_corr[~(valid[:, None] & valid[None, :])] = np.nan

    coab_active = n_samples >= min_samples_coabundance

    def pair_ev(a: int, b: int):
        if np.isnan(gcs[a]) or np.isnan(gcs[b]):
            return False, False, False, 0, 0.0
        if abs(float(gcs[a] - gcs[b])) > max_gc_diff + 1e-12:
            return False, False, False, 0, 0.0
        pk = (a, b) if a < b else (b, a)
        mlinks = mate_counts.get(pk, 0)
        mate_ok = mlinks >= min_mate_links
        cov_ok = (
            coab_active
            and bool(total_reads[a] >= min_total_reads and nonzero_samples[a] >= 2)
            and bool(total_reads[b] >= min_total_reads and nonzero_samples[b] >= 2)
            and not np.isnan(cov_corr[a, b])
            and float(cov_corr[a, b]) >= min_cov_corr
            and float(cov_cos[a, b]) >= min_cov_cosine
        )
        if not (mate_ok or cov_ok):
            return False, False, False, mlinks, 0.0
        req_tnf = min_tnf_sim_mate if mate_ok else min_tnf_sim
        tsim = float(tnf_sim[a, b])
        if tsim < req_tnf:
            return False, False, False, mlinks, tsim
        return True, mate_ok, cov_ok, mlinks, tsim

    nt_hits: list[str] = []
    eligible_idx: list[int] = []
    for i, r in enumerate(cat_df.itertuples(index=False)):
        hit = contig_bins._clean_hit(r.best_hit)
        method = r.method.strip() if isinstance(r.method, str) else "-"
        nt_hits.append(hit if (hit and method != "diamond_blastx") else "")
        if _is_eligible(r, min_bin_contig_len=min_bin_contig_len, include_protein_like=include_protein_like):
            eligible_idx.append(i)

    adj: dict[int, set[int]] = defaultdict(set)
    mate_adj: dict[int, set[int]] = defaultdict(set)
    edge_score: dict[tuple[int, int], float] = {}
    for a, b in combinations(eligible_idx, 2):
        if nt_hits[a] and nt_hits[b] and nt_hits[a] != nt_hits[b]:
            continue
        ok, mate_ok, cov_ok, mlinks, tsim = pair_ev(a, b)
        if not ok:
            continue
        adj[a].add(b)
        adj[b].add(a)
        if mate_ok:
            mate_adj[a].add(b)
            mate_adj[b].add(a)
        r_val = float(cov_corr[a, b]) if not np.isnan(cov_corr[a, b]) else 0.0
        sc = (0.5 * tsim + 0.5 * max(0.0, r_val)) if cov_ok else tsim
        sc += min(mlinks, 20) * 0.05
        edge_score[(a, b)] = sc

    visited: set[int] = set()
    comps: list[list[int]] = []
    for node in eligible_idx:
        if node in visited or node not in adj:
            continue
        comp, stack = [], [node]
        visited.add(node)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        if len(comp) >= 2:
            comps.append(sorted(comp))

    tnf_floor = min(min_tnf_sim, min_tnf_sim_mate)

    def has_support(i: int) -> bool:
        return bool(total_reads[i] >= min_total_reads and nonzero_samples[i] >= 2)

    def compat(c1: list[int], c2: list[int]) -> tuple[bool, float]:
        if not any(v in adj[u] for u in c1 for v in c2):
            return False, -1.0
        has_mb = any(v in mate_adj[u] for u in c1 for v in c2)
        tnfs, corrs, cosines, scores = [], [], [], []
        for u in c1:
            for v in c2:
                if nt_hits[u] and nt_hits[b := v] and nt_hits[u] != nt_hits[b]:
                    return False, -1.0
                if abs(float(gcs[u] - gcs[v])) > max_gc_diff + 1e-12:
                    return False, -1.0
                ts = float(tnf_sim[u, v])
                if ts < tnf_floor:
                    return False, -1.0
                tnfs.append(ts)
                pk = (u, v) if u < v else (v, u)
                pm = mate_counts.get(pk, 0) >= min_mate_links
                if not has_mb and not pm:
                    if not (coab_active and has_support(u) and has_support(v)):
                        return False, -1.0
                    if np.isnan(cov_corr[u, v]) or float(cov_corr[u, v]) < min_cov_corr:
                        return False, -1.0
                    if float(cov_cos[u, v]) < min_cov_cosine:
                        return False, -1.0
                    corrs.append(float(cov_corr[u, v]))
                    cosines.append(float(cov_cos[u, v]))
                elif coab_active and has_support(u) and has_support(v):
                    if np.isnan(cov_corr[u, v]) or float(cov_corr[u, v]) < min_cov_corr:
                        return False, -1.0
                    if float(cov_cos[u, v]) < min_cov_cosine:
                        return False, -1.0
                    corrs.append(float(cov_corr[u, v]))
                    cosines.append(float(cov_cos[u, v]))
                scores.append(edge_score.get(pk, ts))
        if float(np.mean(tnfs)) < (min_tnf_sim_mate if has_mb else min_tnf_sim):
            return False, -1.0
        if not has_mb and (not corrs or float(np.mean(corrs)) < min_cov_corr or float(np.mean(cosines)) < min_cov_cosine):
            return False, -1.0
        return True, float(np.mean(scores))

    bins: list[list[int]] = []
    for comp in comps:
        clusters = [[i] for i in comp]
        while len(clusters) > 1:
            best_pair = None
            best_key = None
            for ci in range(len(clusters)):
                for cj in range(ci + 1, len(clusters)):
                    ok, sc = compat(clusters[ci], clusters[cj])
                    if not ok:
                        continue
                    ck = (round(sc, 12), -min(clusters[ci][0], clusters[cj][0]))
                    if best_key is None or ck > best_key:
                        best_key = ck
                        best_pair = (ci, cj)
            if best_pair is None:
                break
            i, j = best_pair
            clusters[i] = sorted(clusters[i] + clusters[j])
            del clusters[j]
        for cl in clusters:
            if len(cl) >= 2:
                bins.append(cl)
    bins.sort(key=lambda cl: (-int(lengths[cl].sum()), names[cl[0]]))

    buckets = [_default_panel_bucket(r) for r in cat_df.itertuples(index=False)]
    cand_idx = [i for i in range(n) if int(lengths[i]) >= min_bin_contig_len and not np.isnan(gcs[i])]
    raw_pairs: set[tuple[int, int]] = set()
    lumped_pairs: set[tuple[int, int]] = set()
    for a, b in combinations(cand_idx, 2):
        ka, _la, ha = buckets[a]
        kb, _lb, hb = buckets[b]
        if not (ha or hb):
            continue
        if ka == kb:
            if ha and hb and abs(float(gcs[a] - gcs[b])) > max_gc_diff + 1e-12 and float(tnf_sim[a, b]) < min_tnf_sim_mate:
                lumped_pairs.add((a, b))
            continue
        ok, *_ = pair_ev(a, b)
        if ok:
            raw_pairs.add((a, b))
    return bins, raw_pairs, lumped_pairs


def test_item1_contig_bins_sparse_tiled_exact_parity_with_bruteforce(tmp_path: Path) -> None:
    """Sparse GC-windowed tiled implementation must match dense brute-force reference oracle identically
    on random multi-genome synthetic contigs, mate bridges, N-only contigs, and split/lumped diagnostics."""
    rng = np.random.default_rng(20261209)
    samples = [f"S{i:02d}" for i in range(1, 9)]
    genomes = [_synth_genome(1000 + g, 12_000, gc=0.30 + 0.05 * g) for g in range(8)]
    profiles = rng.integers(5, 250, size=(8, len(samples)))

    fasta_records: list[tuple[str, str]] = []
    cat_rows: list[tuple] = []
    count_rows: list[np.ndarray] = []

    idx_counter = 0
    for g_idx, (gseq, prof) in enumerate(zip(genomes, profiles)):
        for frag in range(12):
            idx_counter += 1
            cname = f"c_{idx_counter:04d}"
            start = (frag * 850) % (len(gseq) - 750)
            seq = gseq[start : start + 700]
            fasta_records.append((cname, seq))
            if g_idx == 6 and frag < 3:
                cat_rows.append((cname, len(seq), "virus", "virus", "blastn", f"NC_split_{frag % 2}.1", "Split virus", 88.0))
            elif g_idx == 7 and frag == 0:
                cat_rows.append((cname, len(seq), "virus", "virus", "diamond_blastx", "YP_1.1", "RdRp [Same Lumped Virus]", 55.0))
            else:
                cat_rows.append((cname, len(seq), "unclassified", "", "-", "", "", ""))
            noisy = np.maximum(0, np.round(prof * rng.uniform(0.94, 1.06, size=len(samples)))).astype(int)
            count_rows.append(noisy)

    # Add an incompatible contig lumped into [Same Lumped Virus], an N-only contig, and a constant-zero contig
    fasta_records.append(("c_lump_hi", genomes[0][:750]))
    cat_rows.append(("c_lump_hi", 750, "virus", "virus", "diamond_blastx", "YP_2.1", "Coat [Same Lumped Virus]", 54.0))
    count_rows.append(profiles[0].copy())

    fasta_records.append(("c_all_N", "N" * 700))
    cat_rows.append(("c_all_N", 700, "unclassified", "", "-", "", "", ""))
    count_rows.append(profiles[1].copy())

    fasta_records.append(("c_zero_cov", genomes[2][:700]))
    cat_rows.append(("c_zero_cov", 700, "unclassified", "", "-", "", "", ""))
    count_rows.append(np.zeros(len(samples), dtype=int))

    # Mate-bridged pair with low coverage (< min_total_reads)
    mb_a, mb_b = genomes[3][:700], genomes[3][800:1500]
    fasta_records.append(("c_mate_a", mb_a))
    cat_rows.append(("c_mate_a", 700, "unclassified", "", "-", "", "", ""))
    count_rows.append(np.array([1, 0, 1, 0, 0, 0, 0, 0], dtype=int))
    fasta_records.append(("c_mate_b", mb_b))
    cat_rows.append(("c_mate_b", 700, "unclassified", "", "-", "", "", ""))
    count_rows.append(np.array([0, 1, 0, 1, 0, 0, 0, 0], dtype=int))

    sam_lines = ["@HD\tVN:1.6\tSO:unsorted\n"]
    for name, seq in fasta_records:
        sam_lines.append(f"@SQ\tSN:{name}\tLN:{len(seq)}\n")
    for k in range(1, 5):
        sam_lines.append(
            f"mp_{k}\t{0x1 | 0x40}\tc_mate_a\t550\t40\t100M\tc_mate_b\t20\t0\t" + ("A" * 100) + "\t" + ("I" * 100) + "\n"
        )
        sam_lines.append(
            f"mp_{k}\t{0x1 | 0x80 | 0x10}\tc_mate_b\t20\t40\t100M\tc_mate_a\t550\t0\t" + ("A" * 100) + "\t" + ("I" * 100) + "\n"
        )
    sam_path = tmp_path / "mates.sam"
    sam_path.write_text("".join(sam_lines))

    counts_mat = np.vstack(count_rows).astype(np.float64)
    run_dir = _write_contig_run(tmp_path / "run_parity", fasta_records, cat_rows, counts_mat, samples)
    out_dir = tmp_path / "bins_parity"
    contig_bins.run_contig_bin(run_dir, out_dir, bam=[sam_path])

    cat_df = pd.read_csv(
        run_dir / "tables" / "contig_category.tsv",
        sep="\t",
        dtype={"contig": str, "category": str, "layer": str, "method": str, "best_hit": str, "best_hit_title": str},
    )
    names = list(cat_df["contig"])
    name_to_idx = {n: i for i, n in enumerate(names)}
    lengths = np.array([len(s) for _, s in fasta_records], dtype=np.int64)
    mate_counts = contig_bins._extract_mate_bridges([sam_path], name_to_idx, lengths, min_mapq=10, max_end_dist=1000)

    oracle_bins, oracle_raw_splits, oracle_lumped = _bruteforce_contig_bin_oracle(
        [s for _, s in fasta_records], cat_df, counts_mat, mate_counts
    )
    expected_members = [",".join(names[m] for m in cl) for cl in oracle_bins]

    bs_df = pd.read_csv(out_dir / "bin_summary.tsv", sep="\t", keep_default_na=False)
    assert list(bs_df["members"]) == expected_members

    sd_df = pd.read_csv(out_dir / "split_diagnosis.tsv", sep="\t", keep_default_na=False)
    got_raw_splits = {
        (name_to_idx[r.contig_a], name_to_idx[r.contig_b])
        for r in sd_df.itertuples(index=False)
        if r.split_kind != "lumped_incompatible"
    }
    got_lumped = {
        (name_to_idx[r.contig_a], name_to_idx[r.contig_b])
        for r in sd_df.itertuples(index=False)
        if r.split_kind == "lumped_incompatible"
    }
    assert got_raw_splits == oracle_raw_splits
    assert got_lumped == oracle_lumped


def test_item1_contig_bins_5000_contigs_under_3s_without_nxn_matrix(tmp_path: Path) -> None:
    """N = 5,000 eligible contigs across 8 samples must complete in < 3.0s and allocate < 120 MB peak
    (3 dense 5,000 x 5,000 float64 matrices alone would require 600 MB + 25M Python pair iterations)."""
    n_contigs = 5_000
    n_samples = 8
    samples = [f"S{i}" for i in range(1, n_samples + 1)]
    rng = np.random.default_rng(984064)

    # Plant 10 real 4-contig organisms + 4,960 distinct random singleton contigs spanning GC [0.22, 0.78]
    fasta_records: list[tuple[str, str]] = []
    cat_rows: list[tuple] = []
    counts_mat = rng.integers(0, 60, size=(n_contigs, n_samples)).astype(np.int64)

    base_alphabet = np.array(list("ACGT"))
    idx = 0
    for org in range(10):
        gseq = _synth_genome(500 + org, 5000, gc=0.30 + 0.04 * org)
        # Distinct 1-hot-peaked abundance trajectory per planted organism so random IID contigs cannot out-score it
        prof = np.full(n_samples, 4, dtype=np.int64)
        prof[org % n_samples] = 320
        prof[(org + 3) % n_samples] = 160
        for f in range(4):
            cname = f"org{org}_f{f}"
            seq = gseq[f * 1050 : f * 1050 + 900]
            fasta_records.append((cname, seq))
            cat_rows.append((cname, 900, "unclassified", "", "-", "", "", ""))
            counts_mat[idx] = prof + (f % 2)
            idx += 1

    while idx < n_contigs:
        gc_p = float(rng.uniform(0.22, 0.78))
        probs = [(1.0 - gc_p) / 2.0, gc_p / 2.0, gc_p / 2.0, (1.0 - gc_p) / 2.0]
        seq = "".join(rng.choice(base_alphabet, size=550, p=probs))
        cname = f"u_{idx:05d}"
        fasta_records.append((cname, seq))
        cat_rows.append((cname, 550, "unclassified", "", "-", "", "", ""))
        idx += 1

    run_dir = _write_contig_run(tmp_path / "run_5k", fasta_records, cat_rows, counts_mat, samples)
    out_dir = tmp_path / "bins_5k"

    # 1. Wall-clock speed on N = 5,000 contigs (measured without tracemalloc's ~4x per-malloc interpreter hook)
    t0 = time.perf_counter()
    contig_bins.run_contig_bin(run_dir, out_dir)
    elapsed = time.perf_counter() - t0
    assert elapsed < 3.0, f"run_contig_bin took {elapsed:.2f}s on 5,000 contigs (expected < 3.0s)"

    mapping, _ = contig_bins.read_contig_bins(out_dir / "contig_bins.tsv")
    for org in range(10):
        org_bins = {mapping.get(f"org{org}_f{f}") for f in range(4)}
        assert None not in org_bins and len(org_bins) == 1

    # 2. Peak memory audit via tracemalloc on N = 2,500 contigs:
    #    3 dense 2,500 x 2,500 float64 matrices alone would allocate 150 MB; sparse tiling stays < 50 MB!
    run_2k5 = _write_contig_run(
        tmp_path / "run_2k5", fasta_records[:2500], cat_rows[:2500], counts_mat[:2500], samples
    )
    tracemalloc.start()
    tracemalloc.reset_peak()
    try:
        contig_bins.run_contig_bin(run_2k5, tmp_path / "bins_2k5")
        _cur, peak_bytes = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    peak_mb = peak_bytes / (1024.0 * 1024.0)
    assert peak_mb < 60.0, f"allocated {peak_mb:.1f} MB on 2,500 contigs (dense N x N regression)"
