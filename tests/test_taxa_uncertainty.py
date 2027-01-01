"""taxa-uncertainty: equivalence_classes.tsv, full-sample read bootstrap (unmerged and merged with panel),
manifest tamper checks, and da-robustness --taxa-uncertainty integration."""
import json
import logging
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import cli, da, em, manifest, panel, robustness as rb, taxa, taxa_uncertainty


def _taxonomy(tmp_path: Path, n_species: int = 3) -> tuple[Path, Path]:
    nodes_lines = [
        "1\t|\t1\t|\tno rank\t|\n",
        "2\t|\t1\t|\tsuperkingdom\t|\n",
        "10239\t|\t1\t|\tsuperkingdom\t|\n",
        "10\t|\t10239\t|\tspecies\t|\n",
    ]
    names_lines = [
        "1\t|\troot\t|\t\t|\tscientific name\t|\n",
        "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n",
        "10239\t|\tViruses\t|\t\t|\tscientific name\t|\n",
        "10\t|\tDrop virus\t|\t\t|\tscientific name\t|\n",
    ]
    for i in range(1, n_species + 1):
        tid = 200 + i
        nodes_lines.append(f"{tid}\t|\t2\t|\tspecies\t|\n")
        names_lines.append(f"{tid}\t|\tBacterium {i}\t|\t\t|\tscientific name\t|\n")
    nodes, names = tmp_path / "nodes.dmp", tmp_path / "names.dmp"
    nodes.write_text("".join(nodes_lines))
    names.write_text("".join(names_lines))
    return nodes, names


def _write_per_read(path: Path, records: list[tuple[str, str, int | str, int, int]]) -> Path:
    rows = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches"]
    for rid, seqid, tid, score, hl in records:
        rows.append(f"{rid}\t{seqid}\t{tid}\t{score}\t0\t{hl}\t150\t1")
    path.write_text("\n".join(rows) + "\n")
    return path


def _make_unmerged_per_read_pair(tmp_path: Path, min_score: int = 20, min_hitlen: int = 20):
    nodes, names = _taxonomy(tmp_path, 4)
    # Taxon 201 has strong unique support; 201 & 202 share reads; 203 & 204 only share reads with each other (EM-only)
    def sample_reads(tag: str, u201: int, s201_202: int, s203_204: int, u202: int):
        recs = []
        k = 0
        for _ in range(u201):
            k += 1
            recs.append((f"{tag}_{k}", "seq1", 201, 150, 60))
        for _ in range(u202):
            k += 1
            recs.append((f"{tag}_{k}", "seq2", 202, 150, 60))
        for _ in range(s201_202):
            k += 1
            recs.append((f"{tag}_{k}", "seq1", 201, 120, 50))
            recs.append((f"{tag}_{k}", "seq2", 202, 120, 50))
        for _ in range(s203_204):
            k += 1
            recs.append((f"{tag}_{k}", "seq3", 203, 120, 50))
            recs.append((f"{tag}_{k}", "seq4", 204, 120, 50))
        for _ in range(4):                               # dropped lineage (Viruses -> 10)
            k += 1
            recs.append((f"{tag}_{k}", "seqv", 10, 140, 55))
        for _ in range(3):                               # unresolved above rank (Bacteria -> 2)
            k += 1
            recs.append((f"{tag}_{k}", "seqb", 2, 140, 55))
        for _ in range(6):                               # low-score
            k += 1
            recs.append((f"{tag}_{k}", "seq1", 201, 5, 10))
        for _ in range(9):                               # unclassified
            k += 1
            recs.append((f"{tag}_{k}", "unclassified", 0, 0, 0))
        return recs

    s1 = _write_per_read(tmp_path / "S1.tsv", sample_reads("S1", 100, 20, 30, 60))
    s2 = _write_per_read(tmp_path / "S2.tsv", sample_reads("S2", 80, 16, 24, 50))
    return nodes, names, {"S1": s1, "S2": s2}, min_score, min_hitlen


def test_taxa_table_per_read_em_writes_and_cleans_equivalence_classes(tmp_path):
    nodes, names, inputs, ms, mh = _make_unmerged_per_read_pair(tmp_path)
    out = tmp_path / "taxa_out"
    taxa.build_table_from_per_read(inputs, out, nodes, names, rank="S", panel_lineage=("Viruses",),
                                   min_score=ms, min_hitlen=mh, assign="em", imputations=2, seed=1)

    rec = manifest.verify(out)
    assert taxa.TAXA_CLASS_ARTIFACT in rec["artifacts"]
    assert "unique_counts.tsv" in rec["artifacts"]
    em_classes, non_em, _ = taxa.read_taxa_class_tables(out)
    assert non_em["S1"] == {"dropped_whole": 4, "unclassified": 9, "below_threshold": 6}
    assert em_classes["S1"][("201",)] == 100
    assert em_classes["S1"][("203", "204")] == 30

    # Re-running the same directory as LCA cleans up equivalence_classes.tsv and unique_counts.tsv
    taxa.build_table_from_per_read(inputs, out, nodes, names, rank="S", panel_lineage=("Viruses",),
                                   min_score=ms, min_hitlen=mh, assign="lca")
    rec_lca = manifest.verify(out)
    assert taxa.TAXA_CLASS_ARTIFACT not in rec_lca["artifacts"]
    assert not (out / taxa.TAXA_CLASS_ARTIFACT).exists()
    assert not (out / "unique_counts.tsv").exists()


def test_taxa_uncertainty_unmerged_full_sample_bootstrap_and_seal(tmp_path):
    nodes, names, inputs, ms, mh = _make_unmerged_per_read_pair(tmp_path)
    tdir = tmp_path / "taxa_em"
    taxa.build_table_from_per_read(inputs, tdir, nodes, names, rank="S", drop=("Viruses",),
                                   min_score=ms, min_hitlen=mh, assign="em", imputations=2, seed=1)

    u1, u2 = tmp_path / "unc_t1", tmp_path / "unc_t2"
    rc = cli.main(["taxa-uncertainty", "--taxa-table", str(tdir), "-o", str(u1),
                   "--bootstraps", "6", "--realizations", "4", "--seed", "3", "--threads", "1"])
    assert rc == 0
    rc = cli.main(["taxa-uncertainty", "--taxa-table", str(tdir), "-o", str(u2),
                   "--bootstraps", "6", "--realizations", "4", "--seed", "3", "--threads", "2"])
    assert rc == 0

    for fname in ("em_bootstrap_abundance.tsv", "assignment_support.tsv", "bootstrap/counts_002.tsv",
                  "realizations/counts_003.tsv"):
        assert (u1 / fname).read_bytes() == (u2 / fname).read_bytes()

    rec = manifest.verify(u1)
    assert rec["step"] == "taxa-uncertainty" and rec["reads_scope"] == "taxa_only"
    assert rec["bootstraps"] == 6 and rec["realizations"] == 4

    sup = pd.read_csv(u1 / "assignment_support.tsv", sep="\t", comment="#").set_index("feature_id")
    assert sup.loc["taxid|203|S", "unique_total"] == 0
    assert bool(sup.loc["taxid|203|S", "em_driven"]) is True
    assert sup.loc["taxid|203|S", "assignment_confidence"] == "low"
    assert sup.loc["taxid|201|S", "unique_total"] == 180
    assert sup.loc["taxid|201|S", "assignment_confidence"] in ("high", "moderate")

    asg = pd.read_csv(u1 / "em_assignment_uncertainty.tsv", sep="\t")
    assert (asg["unique"] <= asg["em"] + 1e-6).all()
    assert (asg["em"] <= asg["any_candidate"] + 1e-6).all()

    norm = pd.read_csv(u1 / "normalized_abundance.tsv", sep="\t").set_index("feature_id")
    emc = pd.read_csv(u1 / "em_expected_counts.tsv", sep="\t").set_index("feature_id")
    led = pd.read_csv(tdir / "ledger.tsv", sep="\t").set_index("sample")
    assert norm.loc["taxid|201|S", "S1"] == pytest.approx(
        emc.loc["taxid|201|S", "S1"] / led.loc["S1", "input_fragments"] * 1e6, rel=1e-4)


def _sealed_panel_quant(tmp_path: Path, samples: list[str], feats: list[str], classes_by_sample: dict,
                        ambiguous: str = "em", reads_scope: str = "unclassified",
                        input_summary: Path | None = None, with_classes: bool = True, name: str = "quant") -> Path:
    q = tmp_path / name
    q.mkdir()
    pd.DataFrame({
        "feature_id": feats,
        "label": [f"label {f}" for f in feats],
        "namespace": ["p" for _ in feats],
        "accession": feats,
        "identity_class": ["same" for _ in feats],
        "mixed_identity": [False for _ in feats],
        "parent_feature": ["" for _ in feats],
    }).to_csv(q / "features.tsv", sep="\t", index=False)

    col_em = {}
    col_uniq = {}
    led_rows = []
    for s in samples:
        cls = classes_by_sample[s]
        if ambiguous == "em":
            mapped = {k: v for k, v in cls.items() if k and v}
            fit = em.expected_counts(mapped)
            col_em[s] = [round(fit.counts.get(f, 0.0), 4) for f in feats]
            col_uniq[s] = [int(sum(v for k, v in cls.items() if len(k) == 1 and k[0] == f)) for f in feats]
            led_rows.append({"sample": s, "input_fragments": int(sum(cls.values())),
                             "mapped_to_targets": round(sum(fit.counts.get(f, 0.0) for f in feats), 4),
                             "ambiguous_same_policy": round(sum(v for k, v in cls.items() if len(k) > 1), 4)})
        else:
            p_led, _ = panel._ledger_policy({k: v for k, v in cls.items() if k})
            col_em[s] = [int(p_led.get(f, 0)) for f in feats]
            col_uniq[s] = list(col_em[s])
            led_rows.append({"sample": s, "input_fragments": int(sum(cls.values())),
                             "mapped_to_targets": sum(col_em[s])})

    cdf = pd.DataFrame({"feature_id": feats, **col_em})
    cdf.to_csv(q / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"feature_id": feats, **col_uniq}).to_csv(q / "unique_counts.tsv", sep="\t", index=False)
    pd.DataFrame(led_rows).to_csv(q / "ledger.tsv", sep="\t", index=False)
    extra = []
    if with_classes:
        panel.write_class_tables(q, [SimpleNamespace(name=s) for s in samples], classes_by_sample, feats)
        extra = list(panel.CLASS_ARTIFACTS)
    rec = {"panel": {"panel_id": "p1"}, "ambiguous": ambiguous, "reads_scope": reads_scope, "imputations": 0}
    if ambiguous == "em":                                 # as panel-quant records the engine of its EM
        rec.update(em.engine_record())
    if input_summary is not None:
        rec["input_summary"] = str(input_summary)
    panel.write_quant_provenance(q, rec, extra)
    return q


def test_taxa_uncertainty_merged_unclassified_joint_multinomial_and_collapse(tmp_path):
    nodes, names, inputs, ms, mh = _make_unmerged_per_read_pair(tmp_path)
    tdir = tmp_path / "taxa"
    taxa.build_table_from_per_read(inputs, tdir, nodes, names, rank="S", drop=(), min_score=ms, min_hitlen=mh,
                                   assign="em")
    # Unclassified + below_threshold from _make_unmerged_per_read_pair: 9 + 6 = 15 reads per sample
    led = pd.read_csv(tdir / "ledger.tsv", sep="\t").set_index("sample")
    summ_path = tmp_path / "input_summary.tsv"
    pd.DataFrame({
        "sample": ["S1", "S2"],
        "total_reads": [int(led.loc[s, "input_fragments"]) for s in ("S1", "S2")],
        "unclassified_reads": [15, 15],
    }).to_csv(summ_path, sep="\t", index=False)

    # Panel has 2 features: pf_collapses -> taxon 201, pf_stays -> uncollapsed panel feature; total = 15 per sample
    pf1, pf2 = "p|V1|same", "p|V2|same"
    p_cls = {
        "S1": {(pf1,): 6, (pf2,): 4, (pf1, pf2): 3, (): 2},
        "S2": {(pf1,): 5, (pf2,): 3, (pf1, pf2): 4, (): 3},
    }
    qdir = _sealed_panel_quant(tmp_path, ["S1", "S2"], [pf1, pf2], p_cls, ambiguous="em",
                               reads_scope="unclassified", input_summary=summ_path)
    ptax = tmp_path / "panel_tax.tsv"
    ptax.write_text(f"feature_id\ttaxid\n{pf1}\t201\n{pf2}\t\n")

    merged = tmp_path / "merged"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", merged,
                          panel_taxonomy=ptax, nodes=nodes, names=names)
    mrec = manifest.verify(merged)
    assert mrec["reads_scope"] == "unclassified"
    assert mrec["taxa_manifest_sha256"] and mrec["panel_provenance_sha256"]

    unc_out = tmp_path / "merged_unc"
    taxa_uncertainty.run(merged, unc_out, bootstraps=6, realizations=4, seed=2)
    urec = manifest.verify(unc_out)
    assert urec["merged"] is True and urec["reads_scope"] == "unclassified"

    # Both collapsed (taxid|201|S) and uncollapsed (pf2) features carry accurate unique and EM counts
    sup = pd.read_csv(unc_out / "assignment_support.tsv", sep="\t", comment="#").set_index("feature_id")
    assert sup.loc["taxid|201|S", "unique_total"] == (100 + 80) + (6 + 5)
    assert sup.loc[pf2, "unique_total"] == (4 + 3)
    assert sup.loc[pf2, "shared_total"] == (3 + 4)
    assert sup.loc[pf2, "em_total"] > sup.loc[pf2, "unique_total"]

    # Tamper detection: changing taxa/MANIFEST.json makes taxa-uncertainty refuse the stale merge
    (tdir / "MANIFEST.json").write_text((tdir / "MANIFEST.json").read_text() + "\n")
    with pytest.raises(manifest.ManifestError, match="changed since"):
        taxa_uncertainty.run(merged, tmp_path / "merged_unc_fail", bootstraps=4, realizations=2)


def test_taxa_uncertainty_merged_scope_all_panel_ledger(tmp_path):
    nodes, names, inputs, ms, mh = _make_unmerged_per_read_pair(tmp_path)
    tdir = tmp_path / "taxa_all"
    taxa.build_table_from_per_read(inputs, tdir, nodes, names, rank="S", panel_lineage=("Viruses",),
                                   min_score=ms, min_hitlen=mh, assign="em")
    led = pd.read_csv(tdir / "ledger.tsv", sep="\t").set_index("sample")
    tot_s1, tot_s2 = int(led.loc["S1", "input_fragments"]), int(led.loc["S2", "input_fragments"])

    pf = "p|VirusX|same"
    p_cls = {
        "S1": {(pf,): 20, (): tot_s1 - 20},
        "S2": {(pf,): 15, (): tot_s2 - 15},
    }
    qdir = _sealed_panel_quant(tmp_path, ["S1", "S2"], [pf], p_cls, ambiguous="ledger",
                               reads_scope="all", with_classes=False)
    merged = tmp_path / "merged_all"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", merged)

    unc = tmp_path / "unc_all"
    taxa_uncertainty.run(merged, unc, bootstraps=5, realizations=3, seed=4)
    rec = manifest.verify(unc)
    assert rec["merged"] is True and rec["reads_scope"] == "all"
    emc = pd.read_csv(unc / "em_expected_counts.tsv", sep="\t").set_index("feature_id")
    mc = pd.read_csv(merged / "counts.tsv", sep="\t").set_index("feature_id")
    assert np.allclose(emc.loc[mc.index, ["S1", "S2"]].to_numpy(), mc[["S1", "S2"]].to_numpy(), atol=1e-2)


def test_da_robustness_with_taxa_uncertainty_reaches_high_confidence(tmp_path, monkeypatch, caplog):
    samples = [f"A{i}" for i in range(1, 7)] + [f"B{i}" for i in range(1, 7)]
    n_sp = 25
    nodes, names = _taxonomy(tmp_path, n_sp)
    rng = np.random.default_rng(11)
    per_read = {}
    for s in samples:
        recs = []
        idx = 0
        for sp in range(1, n_sp + 1):
            tid = 200 + sp
            mean = 180 if (sp == 1 and s.startswith("B")) else 25
            for _ in range(int(rng.poisson(mean))):
                idx += 1
                recs.append((f"{s}_{idx}", f"seq{sp}", tid, 150, 60))
        # Add minor shared reads between species 2 and 3
        for _ in range(8):
            idx += 1
            recs.append((f"{s}_{idx}", "seq2", 202, 120, 50))
            recs.append((f"{s}_{idx}", "seq3", 203, 120, 50))
        per_read[s] = _write_per_read(tmp_path / f"{s}.tsv", recs)

    tdir = tmp_path / "taxa_12"
    taxa.build_table_from_per_read(per_read, tdir, nodes, names, rank="S", assign="em", imputations=3, seed=1)
    u_dir = tmp_path / "taxa_unc_12"
    taxa_uncertainty.run(tdir, u_dir, bootstraps=5, realizations=3, seed=5)

    meta = tmp_path / "meta.tsv"
    pd.DataFrame({"sample": samples, "condition": ["ctrl"] * 6 + ["macho"] * 6}).to_csv(meta, sep="\t", index=False)

    class SimpleFakeR:
        def __call__(self, cmd, capture_output=True, text=True):
            if cmd[1] == "-e":
                return subprocess.CompletedProcess(cmd, 0, "", "")
            arg = lambda k: cmd[cmd.index(k) + 1] if k in cmd else None
            method = Path(cmd[1]).stem
            out = Path(arg("--outdir"))
            counts = pd.read_csv(arg("--counts"), sep="\t", dtype={"feature_id": str}).set_index("feature_id")
            m = pd.read_csv(arg("--metadata"), sep="\t", dtype=str).set_index("sample")["condition"]
            a = counts[[c for c in counts.columns if m.get(c) == "ctrl"]].mean(axis=1)
            b = counts[[c for c in counts.columns if m.get(c) == "macho"]].mean(axis=1)
            eff = np.log2((b + 0.5) / (a + 0.5))
            eff = eff - eff.median()
            p = np.where(eff.abs() > 1.2, 1e-4, 0.5)
            out.mkdir(parents=True, exist_ok=True)
            if method == "ancombc2":
                wide = pd.DataFrame({
                    "feature_id": counts.index, "label": counts.index, "lfc_(Intercept)": 0.0,
                    "lfc_conditionmacho": (eff * np.log(2)).to_numpy(), "se_conditionmacho": 0.3,
                    "W_conditionmacho": (eff / 0.3).to_numpy(), "p_conditionmacho": p, "q_conditionmacho": p,
                    "diff_conditionmacho": (p < 0.05),
                })
                wide.to_csv(out / "ancombc2_results.tsv", sep="\t", index=False)
            else:
                pd.DataFrame({
                    "feature_id": counts.index, "term": "conditionmacho", "effect": eff.to_numpy(),
                    "se": 0.3, "ci_low": eff - 0.6, "ci_high": eff + 0.6, "stat": (eff / 0.3).to_numpy(),
                    "p": p, "q": p, "effect_definition": method,
                }).to_csv(out / "results.tsv", sep="\t", index=False)
            (out / "session_info.txt").write_text("R\n")
            (out / "warnings.txt").write_text("none\n")
            return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(da, "find_rscript", lambda x: "Rscript")
    monkeypatch.setattr(rb.subprocess, "run", SimpleFakeR())
    caplog.set_level(logging.WARNING, logger="unclassified_meta")

    rob_dir = tmp_path / "rob_unc"
    rc = cli.main(["da-robustness", "--taxa-uncertainty", str(u_dir), "--metadata", str(meta),
                   "--group", "condition", "--reference-level", "ctrl", "--prv-cuts", "",
                   "--bootstrap-fits", "5", "--realization-fits", "3", "-o", str(rob_dir)])
    assert rc == 0
    assert not any("no read-bootstrap tables" in r.getMessage() for r in caplog.records)

    summ = rb._read_tsv(rob_dir / "robustness_summary.tsv", ("feature_id", "term", "drivers")).set_index("feature_id")
    assert summ.loc["taxid|201|S", "conclusion"] == "high_confidence"
    stab = rb._read_tsv(rob_dir / "differential_abundance_stability.tsv", ("feature_id", "term"))
    up = stab[stab["feature_id"] == "taxid|201|S"]
    assert set(up["boot_n"]) == {5} and set(up["real_n"]) == {3}
    rrec = manifest.verify(rob_dir)
    assert rrec["taxa_table"]["step"] == "taxa-uncertainty" and rrec["taxa_table"]["bootstraps"] == 5
