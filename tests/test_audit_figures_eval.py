"""Audit fixes for benchmark scorers (#135, #139)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest


# ---------------------------------------------------------------- #135 metapangenome evaluate

def _minimal_metapangenome(tmp_path, **kw):
    from tests.test_metapangenome import _build_minimal_pangenome_and_sim, _read_tsv
    pg_dir, sim_dir = _build_minimal_pangenome_and_sim(tmp_path, **kw)
    sids = sorted({r["sample_id"] for r in _read_tsv(sim_dir / "sample_truth.tsv")})
    return pg_dir, sim_dir, sids


def test_rna_rates_are_na_not_zero_when_a_regime_has_no_such_genes(tmp_path):
    from benchmarks.metapangenome.evaluate import evaluate_regimes
    from tests.test_metapangenome import _read_tsv
    pg_dir, sim_dir, _ = _minimal_metapangenome(tmp_path, n_r1_replicates=2, spike_r1_rep=None, include_rna=True)
    out = tmp_path / "eval"
    evaluate_regimes(pg_dir, sim_dir, out, n_imputations=4, seed=1010)
    rows = _read_tsv(out / "rna_copy_adjustment.tsv")
    gene_truth = _read_tsv(sim_dir / "gene_truth.tsv")
    assert rows
    for r in rows:
        genes = [g for g in gene_truth if g["regime"] == r["regime"]]
        if not any(g["true_rna_de"] == "1" for g in genes):
            assert r["induced_power"] == "NA", r
        if not any(g["true_rna_de"] == "0" and g["true_carriage_da"] == "1" for g in genes):
            assert r["constitutive_copy_shift_fp_rate"] == "NA", r


def test_external_profile_rejects_duplicate_species_and_gene_rows(tmp_path):
    from benchmarks.metapangenome.evaluate import parse_external_profiles
    sp = tmp_path / "dup_sp.tsv"
    sp.write_text("tool\tsample_id\tlevel\tspecies\trel_abundance\nt\tS1\tspecies\tX\t0.5\nt\tS1\tspecies\tX\t0.4\n")
    with pytest.raises(ValueError, match="duplicate species row"):
        parse_external_profiles(sp)
    gene = tmp_path / "dup_gene.tsv"
    gene.write_text("tool\tsample_id\tlevel\tspecies\tcluster_id\tcopy_number_per_cell\n"
                    "t\tS1\tgene\tX\tc1\t1\nt\tS1\tgene\tY\tc1\t2\n")
    with pytest.raises(ValueError, match="duplicate gene row"):
        parse_external_profiles(gene)


def test_external_species_lfc_does_not_depend_on_reporting_unit(tmp_path):
    from benchmarks.metapangenome.evaluate import evaluate_regimes
    from tests.test_metapangenome import _read_tsv
    pg_dir, sim_dir, sids = _minimal_metapangenome(tmp_path, n_r1_replicates=1, spike_r1_rep=None, include_rna=False)
    frac, cpm = tmp_path / "frac.tsv", tmp_path / "cpm.tsv"
    head = "tool\tsample_id\tlevel\tspecies\tunit\tvalue\n"
    lines_f, lines_p = [head], [head]
    for i, sid in enumerate(sids):
        x = 0.002 + 0.001 * (i % 3)  # small values: the old x1000 scaling put them near the 0.5 pseudocount
        for name, v in (("species_X", x), ("species_B", 1.0 - x - 0.001), ("species_Y", 0.001)):
            lines_f.append(f"frac_tool\t{sid}\tspecies\t{name}\tfraction\t{v}\n")
            lines_p.append(f"cpm_tool\t{sid}\tspecies\t{name}\tcpm\t{v * 1e6}\n")
    frac.write_text("".join(lines_f))
    cpm.write_text("".join(lines_p))
    out = tmp_path / "eval"
    evaluate_regimes(pangenome_dir=pg_dir, sim_dir=sim_dir, out_dir=out,
                     external_profile_paths=[frac, cpm], n_imputations=4)
    rows = [r for r in _read_tsv(out / "regime_comparison.tsv") if r["catalog"] == "external"]
    by_tool = {(r["regime"], r["method"]): r for r in rows}
    lfc_cols = [c for c in rows[0] if "lfc" in c.lower()]
    assert lfc_cols
    for (regime, method), r in by_tool.items():
        if method == "frac_tool":
            other = by_tool[(regime, "cpm_tool")]
            for c in lfc_cols:
                assert r[c] == other[c], (regime, c)


# ---------------------------------------------------------------- #135/#139 paired_marker_eval

def _pm_fixture(tmp_path, pairs, marker_text):
    from tests.test_closed_issue_audit_paired_marker import _load_pm, _write_um_taxa_dir
    pm = _load_pm("pm_audit_figures_eval")
    feats = [{"feature_id": "t|4932|S", "accession": "4932", "label": "Saccharomyces cerevisiae",
              "identity_class": "taxon", "source": "background", "rank": "S",
              "lineage": "Eukaryota;Fungi;Ascomycota;Saccharomyces cerevisiae"}]
    runs = sorted({p["shotgun_run"] for p in pairs})
    base = _write_um_taxa_dir(tmp_path / "base", feats, {r: [0.0] for r in runs})
    rec = _write_um_taxa_dir(tmp_path / "rec", feats, {r: [15.0] for r in runs})
    pairs_p = tmp_path / "pairs.tsv"
    pd.DataFrame(pairs).to_csv(pairs_p, sep="\t", index=False)
    marker = tmp_path / "marker.tsv"
    marker.write_text(marker_text)
    res = pm.evaluate_paired_markers(pairs_tsv=pairs_p, shotgun_baseline=base, shotgun_recovered=rec,
                                     marker_table=marker, outdir=tmp_path / "out")
    return res["candidates"]


def _pair(run, project="P1", participant="H1", assay="ITS2"):
    return {"domain": "human", "bioproject": project, "biosample": f"B_{run}", "shotgun_run": f"SG_{run}",
            "marker_assay": assay, "marker_run": run, "participant_id": participant}


def test_positive_marker_row_wins_over_a_missing_row_of_the_same_taxon(tmp_path):
    cands = _pm_fixture(tmp_path, [_pair("F1")],
                        "#OTU ID\tF1\n"
                        "k__Fungi;g__Saccharomyces;s__cerevisiae\tNA\n"
                        "k__Fungi;g__Saccharomyces;s__cerevisiae\t150\n")
    row = cands.set_index("taxon_label").loc["Saccharomyces cerevisiae"]
    assert row["marker_status"] == "supported"
    assert float(row["marker_count"]) == 150


def test_repeat_visit_key_includes_bioproject(tmp_path):
    cands = _pm_fixture(tmp_path, [_pair("F1", project="P1"), _pair("F2", project="P2")],
                        "#OTU ID\tF1\tF2\n"
                        "k__Fungi;g__Saccharomyces;s__cerevisiae\t150\t150\n")
    assert not cands["is_repeat_visit"].astype(bool).any()


def test_named_species_is_kept_under_a_hyphenated_genus():
    from tests.test_closed_issue_audit_paired_marker import _load_pm
    pm = _load_pm("pm_audit_figures_eval_genus")
    lineage = "d__Bacteria;g__Escherichia-Shigella;s__Escherichia coli"
    assert pm._classify_marker_taxon(lineage, "", "", "S") == ("exact", ("escherichia coli",))
    assert pm._classify_marker_taxon("d__Bacteria;g__Escherichia-Shigella", "", "", "S")[0] == "unresolved_genus"


# ---------------------------------------------------------------- #139 qc_anomaly, sample_selection

_QC_FEATURES = ["log_total_reads", "logit_host_fraction", "logit_rrna_fraction",
                "logit_unclassified_fraction", "logit_unique_support_fraction", "duplication_rate"]


def _qc_model():
    k = len(_QC_FEATURES)
    return {"features": _QC_FEATURES, "batch_adjustment": False,
            "strata": {"env\tdna": {"mu_global": [0.0] * k, "cov_within": np.diag([1.0] * (k - 1) + [0.25]).tolist(),
                                    "cov_between": np.zeros((k, k)).tolist(), "batch_offsets": {},
                                    "batch_counts": {}, "kappa": [2.0] * k}}}


def _qc_row(sid, values, status="normal", rule="0"):
    row = {"sample_id": sid, "unit_id": sid, "batch_id": "b1", "domain": "env", "assay": "dna", "split": "test",
           "rule_flag": rule, "independent_qc_status": status}
    row.update({f: ("NA" if v is None else str(v)) for f, v in zip(_QC_FEATURES, values)})
    return row


def test_qc_rank_uses_df_aware_tail_not_raw_distance():
    from benchmarks.qc_anomaly.model import chi2_tail_z, score_rows
    # Six metrics each 1.41 off: d2 = 12 on 6 df (p ~ 0.06). One metric 3 off: d2 = 9 on 1 df (p ~ 0.003).
    rows = [_qc_row("complete", [1.41421356] * 5 + [0.70710678]), _qc_row("partial", [3.0, None, None, None, None, None])]
    scores, ranks, _ = score_rows(["sample_id", *_QC_FEATURES], rows, _qc_model())
    assert scores[0] > scores[1]  # the reported distance is unchanged
    assert ranks == [2, 1]
    assert chi2_tail_z(9.0, 1) > chi2_tail_z(12.0, 6)
    # Wilson-Hilferty matches the chi-square 0.95 quantile (11.07 on 5 df) to about 0.01 z.
    assert chi2_tail_z(11.0705, 5) == pytest.approx(1.6449, abs=0.02)


def test_qc_rule_columns_count_unscorable_held_out_rows():
    from benchmarks.qc_anomaly.evaluation import evaluate
    rows = [_qc_row(f"n{i}", [0.1 * i] * 6) for i in range(3)]  # duplication_rate stays in [0, 1]
    rows.append(_qc_row("unscorable", [None] * 6, status="confirmed_anomaly", rule="1"))
    budget, strata, _ = evaluate(["sample_id", *_QC_FEATURES, "rule_flag", "independent_qc_status"], rows,
                                 _qc_model(), review_budgets=(1,))
    assert strata[0]["rule_alerts"] == 1
    assert strata[0]["rule_confirmed_found"] == 1
    rule_row = next(r for r in budget if r["method"] == "existing_rule")
    assert rule_row["rule_total_confirmed_found"] == 1


def test_sample_selection_does_not_adopt_from_three_units(tmp_path):
    from tests.test_sample_selection import make_cohort, read_table, write_table
    from benchmarks.sample_selection import main
    rows = make_cohort()
    table = tmp_path / "cohort.tsv"
    write_table(table, rows)
    main(["fit", "--table", str(table), "--out", str(tmp_path / "model")])
    # plant_div_2, plant_div_3, plant_trap_0: the point estimate alone beats both comparators here.
    test_units = sorted({r["unit_id"] for r in rows if r["split"] == "test"})[2:5]
    small = [r for r in rows if r["split"] != "test" or r["unit_id"] in test_units]
    write_table(table, small)
    main(["evaluate", "--table", str(table), "--model", str(tmp_path / "model"), "--budgets", "5.0,10.0,20.0",
          "--seeds", "200", "--out", str(tmp_path / "eval")])
    domain = [r for r in read_table(tmp_path / "eval/domain_summary.tsv") if r["split"] == "test"]
    assert domain and all(r["n_units"] == "3" for r in domain)
    assert all(r["recommendation"] == "insufficient_gain_keep_heuristic" for r in domain)
    overall = next(r for r in read_table(tmp_path / "eval/decision_summary.tsv") if r["scope"] == "overall")
    assert overall["recommendation"] == "insufficient_gain_keep_heuristic"
