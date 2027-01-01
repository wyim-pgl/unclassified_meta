"""taxa-uncertainty: pair-preserving full-sample read bootstrap and posterior realizations for taxa-table.

Supports both an unmerged `taxa-table --per-read --assign em` folder and a merged `taxa-table --merge-panel`
folder (`reads_scope` = 'unclassified' or 'all', `merge_mode` = 'posthoc' or 'joint-em', with or without
`--panel-taxonomy` collapse).

In `reads_scope == 'unclassified'` (disjoint partition), each bootstrap replicate draws ONE multinomial of
`total_input_reads`: across the two separate blocks (refitting EM on each side and collapsing) in `posthoc`, or
across the single unified `joint_classes` block in `joint-em`. In `reads_scope == 'all'`, each side resamples its
full read universe (`Multinomial(N_total)` per side).
"""
from __future__ import annotations

import argparse
import logging
import os
import platform
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__, em, joint_em, manifest, panel, taxa, uncertainty
from .fragments import DECOY_PREFIX
from .io_utils import make_staging_dir, refuse_overlap, remove_staging_dir

log = logging.getLogger("unclassified_meta")

STEP = "taxa-uncertainty"
CORE_FILES = ("features.tsv", "unique_counts.tsv", "em_expected_counts.tsv", "normalized_abundance.tsv",
              "em_bootstrap_abundance.tsv", "em_assignment_uncertainty.tsv", "assignment_support.tsv")
FIGURES = uncertainty.FIGURES


def _project_taxa(counts: dict, namespace: str, rank: str) -> dict[str, float]:
    return {f"{namespace}|{tok}|{rank}": float(val) for tok, val in counts.items()
            if val and taxa._outcome_of_token(tok) == "kept"}


def _collapse(taxa_counts: dict, panel_counts: dict, row_of: dict[str, str], integer: bool = False) -> dict:
    out = {k: (int(v) if integer else float(v)) for k, v in taxa_counts.items() if v}
    for f, v in panel_counts.items():
        if not v:
            continue
        target = row_of.get(f, f)
        out[target] = out.get(target, 0 if integer else 0.0) + (int(v) if integer else float(v))
    return out


def _panel_fit_and_real(panel_classes: dict, panel_ambiguous: str, realizations: int, seed: int, index: int,
                        row_of: dict[str, str]) -> tuple[dict, list[dict]]:
    if not panel_classes:
        return {}, [{} for _ in range(realizations)]
    if panel_ambiguous == "em":
        mapped = {k: int(v) for k, v in panel_classes.items() if k and v}
        pfit = em.expected_counts(mapped)
        if not pfit.converged:
            raise ValueError(f"panel EM did not converge in {pfit.iterations} iterations")
        p_em = {t: v for t, v in pfit.counts.items() if not t.startswith(DECOY_PREFIX)}
        reals = em.imputations(mapped, pfit, realizations, np.random.default_rng([seed, 6, index]))
        p_reals = [{t: int(v) for t, v in r.items() if v and not t.startswith(DECOY_PREFIX)} for r in reals]
        return p_em, p_reals
    p_led, _ = panel._ledger_policy(panel_classes)
    p_int = {f: int(v) for f, v in p_led.items() if v}
    return p_int, [dict(p_int) for _ in range(realizations)]


def _sample_task_native(task: tuple, threads: int) -> dict:
    """_sample_task by the um-em helper: fits, bootstrap refits and realizations in one call.
    In `merge_mode == 'joint-em'`, block 0 holds the single unified `joint_classes`; otherwise block 0 holds
    the taxa classes and block 1 (merged tables only) the mapped panel classes."""
    (name, index, taxa_classes, non_em, panel_classes, merged, reads_scope, panel_ambiguous,
     namespace, rank, row_of, merge_mode, token_map, seed, bootstraps, realizations) = task
    if merged and merge_mode == "joint-em":
        dw = int(non_em.get("dropped_whole", 0))
        p_unmapped = int(panel_classes.get((), 0))
        j_cls = joint_em.build_joint_classes(taxa_classes, panel_classes, token_map)
        total = int(sum(j_cls.values())) + dw + p_unmapped
        blocks = [{"classes": j_cls, "fit": True, "realize": True}]
        universes = [{"blocks": [0], "other": dw + p_unmapped}]
        res = em.native_job("resample", blocks, universes, key=(int(seed), int(index)), bootstraps=bootstraps,
                            realizations=realizations, threads=threads)
        jfit = res["point"].get(0, em.Fit({}, {}, 0, True))
        if not jfit.converged:
            raise ValueError(f"{name}: joint EM did not converge in {jfit.iterations} iterations")
        point = joint_em.project_point_counts(jfit.counts, namespace, rank, taxa.DECIMALS)
        boots, not_converged = [], 0
        for rep in res["boot"]:
            j_bfit = rep.get(0, em.Fit({}, {}, 0, True))
            not_converged += not j_bfit.converged
            boots.append(joint_em.project_point_counts(j_bfit.counts, namespace, rank, taxa.DECIMALS))
        j_reals = res["real"].get(0, [{} for _ in range(realizations)])
        reals = [joint_em.project_int_counts(j_reals[r], namespace, rank) for r in range(realizations)]
        return {"sample": name, "total": total, "em": point, "boot": boots, "real": reals,
                "not_converged": not_converged}
    t_mapped = {k: int(v) for k, v in taxa_classes.items() if k and v}
    p_mapped = {k: int(v) for k, v in panel_classes.items() if k and v} if merged else {}
    p_em_mode = panel_ambiguous == "em"
    dw, unc, bel = (int(non_em.get(k, 0)) for k in ("dropped_whole", "unclassified", "below_threshold"))
    p_unmapped = int(panel_classes.get((), 0)) if merged else 0
    t_total = int(sum(t_mapped.values())) + dw + unc + bel
    p_total = int(sum(panel_classes.values())) if merged else 0
    total = t_total if (not merged or reads_scope == "all") else (int(sum(t_mapped.values())) + dw + p_total)

    blocks = [{"classes": t_mapped, "fit": True, "realize": True}]
    if merged:
        blocks.append({"classes": p_mapped, "fit": p_em_mode, "realize": p_em_mode})
    if not merged:
        universes = [{"blocks": [0], "other": dw + unc + bel}]
    elif reads_scope == "unclassified":
        universes = [{"blocks": [0, 1], "other": dw + p_unmapped}]
    else:
        universes = [{"blocks": [0], "other": dw + unc + bel}, {"blocks": [1], "other": p_unmapped}]
    res = em.native_job("resample", blocks, universes, key=(int(seed), int(index)), bootstraps=bootstraps,
                        realizations=realizations, threads=threads)

    def no_decoy(d: dict) -> dict:
        return {t: v for t, v in d.items() if not t.startswith(DECOY_PREFIX)}
    tfit = res["point"].get(0, em.Fit({}, {}, 0, True))
    if not tfit.converged:
        raise ValueError(f"{name}: taxa EM did not converge in {tfit.iterations} iterations")
    t_em = _project_taxa(tfit.counts, namespace, rank)
    if not merged or not panel_classes:
        p_em, p_reals = {}, [{} for _ in range(realizations)]
    elif p_em_mode:
        pfit = res["point"].get(1, em.Fit({}, {}, 0, True))
        if not pfit.converged:
            raise ValueError(f"panel EM did not converge in {pfit.iterations} iterations")
        p_em = no_decoy(pfit.counts)
        p_reals = [no_decoy(r) for r in res["real"].get(1, [{} for _ in range(realizations)])]
    else:
        p_led, _ = panel._ledger_policy(panel_classes)
        p_em = {f: int(v) for f, v in p_led.items() if v}
        p_reals = [dict(p_em) for _ in range(realizations)]
    point = em.round_preserving(_collapse(t_em, p_em, row_of), taxa.DECIMALS)

    boots, not_converged = [], 0
    for rep in res["boot"]:
        t_bfit = rep.get(0, em.Fit({}, {}, 0, True))
        not_converged += not t_bfit.converged
        t_b = _project_taxa(t_bfit.counts, namespace, rank)
        if not merged:
            boots.append(em.round_preserving(t_b, taxa.DECIMALS))
            continue
        if p_em_mode:
            p_bfit = rep.get(1, em.Fit({}, {}, 0, True))
            not_converged += not p_bfit.converged
            p_b = no_decoy(p_bfit.counts)
        else:
            p_b, _ = panel._ledger_policy(rep.get(1, {}))
        boots.append(em.round_preserving(_collapse(t_b, p_b, row_of), taxa.DECIMALS))

    t_reals = res["real"].get(0, [{} for _ in range(realizations)])
    reals = [_collapse(_project_taxa(t_reals[r], namespace, rank), p_reals[r] if merged else {}, row_of, integer=True)
             for r in range(realizations)]
    return {"sample": name, "total": total, "em": point, "boot": boots, "real": reals,
            "not_converged": not_converged}


def _sample_task(task: tuple, threads: int = 1) -> dict:
    """EM point, B full-sample bootstrap refits and R realizations of one sample."""
    if em.engine() == "native":
        return _sample_task_native(task, threads)
    (name, index, taxa_classes, non_em, panel_classes, merged, reads_scope, panel_ambiguous,
     namespace, rank, row_of, merge_mode, token_map, seed, bootstraps, realizations) = task
    seed, index = int(seed), int(index)
    if merged and merge_mode == "joint-em":
        dw = int(non_em.get("dropped_whole", 0))
        p_unmapped = int(panel_classes.get((), 0))
        j_cls = joint_em.build_joint_classes(taxa_classes, panel_classes, token_map)
        total = int(sum(j_cls.values())) + dw + p_unmapped
        jfit = em.expected_counts(j_cls)
        if not jfit.converged:
            raise ValueError(f"{name}: joint EM did not converge in {jfit.iterations} iterations")
        point = joint_em.project_point_counts(jfit.counts, namespace, rank, taxa.DECIMALS)
        rng_j = np.random.default_rng([seed, 3, index])
        universe = {("J", k): v for k, v in j_cls.items() if k and v}
        other = dw + p_unmapped
        if other:
            universe[("O", ())] = other
        boots, not_converged = [], 0
        for _ in range(bootstraps):
            rep = uncertainty.resample_classes(universe, rng_j)
            bj = {k: v for (tag, k), v in rep.items() if tag == "J"}
            bfit = em.expected_counts(bj)
            not_converged += not bfit.converged
            boots.append(joint_em.project_point_counts(bfit.counts, namespace, rank, taxa.DECIMALS))
        j_reals_raw = em.imputations(j_cls, jfit, realizations, np.random.default_rng([seed, 4, index]))
        reals = [joint_em.project_int_counts(r, namespace, rank) for r in j_reals_raw]
        return {"sample": name, "total": total, "em": point, "boot": boots, "real": reals,
                "not_converged": not_converged}
    t_mapped = {k: int(v) for k, v in taxa_classes.items() if k and v}
    tfit = em.expected_counts(t_mapped)
    if not tfit.converged:
        raise ValueError(f"{name}: taxa EM did not converge in {tfit.iterations} iterations")
    t_em = _project_taxa(tfit.counts, namespace, rank)
    p_em, p_reals = _panel_fit_and_real(panel_classes, panel_ambiguous, realizations, seed, index, row_of)
    point = em.round_preserving(_collapse(t_em, p_em, row_of), taxa.DECIMALS)

    dw = int(non_em.get("dropped_whole", 0))
    unc = int(non_em.get("unclassified", 0))
    bel = int(non_em.get("below_threshold", 0))
    t_total = int(sum(t_mapped.values())) + dw + unc + bel
    p_total = int(sum(panel_classes.values())) if merged else 0
    total = t_total if (not merged or reads_scope == "all") else (int(sum(t_mapped.values())) + dw + p_total)

    rng_t = np.random.default_rng([seed, 3, index])
    rng_p = np.random.default_rng([seed, 5, index])
    boots, not_converged = [], 0
    if not merged:
        joint = {("T", k): v for k, v in t_mapped.items()}
        for tag, val in ((("DW", ()), dw), (("U", ()), unc), (("B", ()), bel)):
            if val:
                joint[tag] = val
        for _ in range(bootstraps):
            rep = uncertainty.resample_classes(joint, rng_t)
            bt = {k: v for (tag, k), v in rep.items() if tag == "T"}
            bfit = em.expected_counts(bt)
            not_converged += not bfit.converged
            boots.append(em.round_preserving(_project_taxa(bfit.counts, namespace, rank), taxa.DECIMALS))
    elif reads_scope == "unclassified":
        joint = {("T", k): v for k, v in t_mapped.items()}
        if dw:
            joint[("DW", ())] = dw
        for k, v in panel_classes.items():
            if v:
                joint[("P", k)] = int(v)
        for _ in range(bootstraps):
            rep = uncertainty.resample_classes(joint, rng_t)
            bt = {k: v for (tag, k), v in rep.items() if tag == "T"}
            bp = {k: v for (tag, k), v in rep.items() if tag == "P" and k}
            t_bfit = em.expected_counts(bt)
            not_converged += not t_bfit.converged
            if panel_ambiguous == "em":
                p_bfit = em.expected_counts(bp)
                not_converged += not p_bfit.converged
                p_b = {t: v for t, v in p_bfit.counts.items() if not t.startswith(DECOY_PREFIX)}
            else:
                p_b, _ = panel._ledger_policy(bp)
            merged_b = _collapse(_project_taxa(t_bfit.counts, namespace, rank), p_b, row_of)
            boots.append(em.round_preserving(merged_b, taxa.DECIMALS))
    else:
        t_joint = {("T", k): v for k, v in t_mapped.items()}
        for tag, val in ((("DW", ()), dw), (("U", ()), unc), (("B", ()), bel)):
            if val:
                t_joint[tag] = val
        for _ in range(bootstraps):
            trep = uncertainty.resample_classes(t_joint, rng_t)
            bt = {k: v for (tag, k), v in trep.items() if tag == "T"}
            t_bfit = em.expected_counts(bt)
            not_converged += not t_bfit.converged
            prep = uncertainty.resample_classes(panel_classes, rng_p)
            bp = {k: v for k, v in prep.items() if k}
            if panel_ambiguous == "em":
                p_bfit = em.expected_counts(bp)
                not_converged += not p_bfit.converged
                p_b = {t: v for t, v in p_bfit.counts.items() if not t.startswith(DECOY_PREFIX)}
            else:
                p_b, _ = panel._ledger_policy(bp)
            merged_b = _collapse(_project_taxa(t_bfit.counts, namespace, rank), p_b, row_of)
            boots.append(em.round_preserving(merged_b, taxa.DECIMALS))

    t_reals_raw = em.imputations(t_mapped, tfit, realizations, np.random.default_rng([seed, 4, index]))
    reals = []
    for r in range(realizations):
        tr = _project_taxa(t_reals_raw[r], namespace, rank)
        pr = p_reals[r] if merged else {}
        reals.append(_collapse(tr, pr, row_of, integer=True))
    return {"sample": name, "total": total, "em": point, "boot": boots, "real": reals,
            "not_converged": not_converged}


def _taxa_criteria(taxa_classes: dict, panel_classes: dict, features: list, namespace: str, rank: str,
                   row_of: dict[str, str], panel_ambiguous: str, merged: bool) -> dict:
    """unique, shared, even_split and any_candidate fragments per merged/taxa feature."""
    idx = {f: i for i, f in enumerate(features)}
    out = {k: np.zeros(len(features)) for k in ("unique", "shared", "even_split", "any_candidate")}
    for cls, v in taxa_classes.items():
        if not cls or not v:
            continue
        if len(cls) == 1:
            tok = cls[0]
            if taxa._outcome_of_token(tok) == "kept":
                i = idx.get(f"{namespace}|{tok}|{rank}")
                if i is not None:
                    out["unique"][i] += v
        else:
            for tok in cls:
                if taxa._outcome_of_token(tok) != "kept":
                    continue
                i = idx.get(f"{namespace}|{tok}|{rank}")
                if i is not None:
                    out["shared"][i] += v
                    out["even_split"][i] += v / len(cls)
    if merged and panel_classes:
        for cls, v in panel_classes.items():
            if not cls or not v:
                continue
            if panel_ambiguous == "em":
                targets = [None if c.startswith(DECOY_PREFIX) else row_of.get(c, c) for c in cls]
                if all(t is not None for t in targets) and len(set(targets)) == 1:
                    i = idx.get(targets[0])
                    if i is not None:
                        out["unique"][i] += v
                else:
                    for t in dict.fromkeys(t for t in targets if t is not None):
                        i = idx.get(t)
                        if i is not None:
                            out["shared"][i] += v
                            out["even_split"][i] += v * (targets.count(t) / len(cls))
            else:
                if len(cls) == 1 and not cls[0].startswith(DECOY_PREFIX):
                    t = row_of.get(cls[0], cls[0])
                    i = idx.get(t)
                    if i is not None:
                        out["unique"][i] += v
    out["even_split"] += out["unique"]
    out["any_candidate"] = out["unique"] + out["shared"]
    return out


def _check_merge_sources(table_dir: Path, rec: dict, tdir: Path, pdir: Path) -> tuple[dict, dict]:
    # Overrides relocate an input. They must identify the exact sealed generations recorded by the merge.
    t_seal = tdir / manifest.NAME
    p_seal = pdir / "provenance.json"
    rec_t = manifest.verify(tdir, name=manifest.NAME, what="taxa tables")
    rec_p = panel.verify_quant(pdir)
    for seal, field in ((t_seal, "taxa_manifest_sha256"),
                        (p_seal, "panel_provenance_sha256")):
        want = rec.get(field)
        if not want:
            raise manifest.ManifestError(
                f"{table_dir / manifest.NAME} does not record {field}; rerun taxa-table --merge-panel"
            )
        if manifest.sha256(seal) != want:
            raise manifest.ManifestError(f"{seal.parent} changed since {table_dir} was merged; rerun merge")
    want_tec = rec.get("taxa_equivalence_classes_sha256")
    if want_tec and rec_t["artifacts"].get(taxa.TAXA_CLASS_ARTIFACT) != want_tec:
        raise manifest.ManifestError(
            f"{tdir / taxa.TAXA_CLASS_ARTIFACT} does not match the equivalence classes recorded when {table_dir} was merged"
        )
    want_pec = rec.get("panel_equivalence_classes_sha256")
    if want_pec and rec_p["artifacts"].get(panel.CLASS_ARTIFACTS[0]) != want_pec:
        raise manifest.ManifestError(
            f"{pdir / panel.CLASS_ARTIFACTS[0]} does not match the equivalence classes recorded when {table_dir} was merged"
        )
    return rec_t, rec_p


def _resolve_sources(table_dir: Path, rec: dict, taxa_dir_arg: str | None, panel_quant_arg: str | None
                     ) -> tuple[bool, Path, Path | None, dict, dict | None]:
    step = rec.get("step")
    if step == "taxa-table":
        if panel_quant_arg is not None:
            raise ValueError(f"--panel-quant cannot be used when --taxa-table {table_dir} is an unmerged taxa-table")
        if taxa_dir_arg is not None and Path(taxa_dir_arg).resolve() != table_dir.resolve():
            raise ValueError(
                f"--taxa-dir {taxa_dir_arg} does not match unmerged --taxa-table {table_dir}; "
                f"{taxa.TAXA_CLASS_ARTIFACT} must come from the unmerged taxa-table folder itself"
            )
        if rec.get("assignment") != "em" or taxa.TAXA_CLASS_ARTIFACT not in rec["artifacts"]:
            raise ValueError(f"{table_dir} has no {taxa.TAXA_CLASS_ARTIFACT}; run taxa-table --per-read --assign em")
        return False, table_dir, None, rec, None
    if step == "taxa-table --merge-panel":
        t_rec_path = taxa_dir_arg or rec.get("taxa_dir")
        p_rec_path = panel_quant_arg or rec.get("panel_quant_dir")
        if not t_rec_path or not p_rec_path:
            raise ValueError(f"{table_dir} does not record taxa_dir / panel_quant_dir; pass --taxa-dir and "
                             "--panel-quant, or rerun taxa-table --merge-panel")
        tdir, pdir = Path(t_rec_path), Path(p_rec_path)
        _, rec_p = _check_merge_sources(table_dir, rec, tdir, pdir)
        return True, tdir, pdir, rec, rec_p
    raise ValueError(f"{table_dir} is a '{step}' folder, not a taxa-table or merged folder")


def run(table_dir, outdir, bootstraps: int = 100, realizations: int = 20, seed: int = 1, threads: int = 1,
        min_mean_for_cv: float = 1.0, unique_fraction_cut: float = 0.5, taxa_dir: str | None = None,
        panel_quant: str | None = None) -> Path:
    """Write the taxa-uncertainty folder (full-sample read bootstrap and realizations) and return it."""
    table_dir, outdir = Path(table_dir), Path(outdir)
    bootstraps, realizations, seed, threads = int(bootstraps), int(realizations), int(seed), max(int(threads), 1)
    if bootstraps < 2:
        raise ValueError("--bootstraps must be at least 2 (a standard deviation needs two replicates)")
    if realizations < 1:
        raise ValueError("--realizations must be at least 1")
    if seed < 0:
        raise ValueError("--seed must be 0 or a positive whole number")
    if min_mean_for_cv < 0 or not 0 <= unique_fraction_cut <= 1:
        raise ValueError("--min-mean-for-cv must be >= 0 and --unique-fraction-cut within [0, 1]")
    if outdir.exists() and outdir.resolve() == table_dir.resolve():
        raise ValueError(f"{STEP}: the output folder is the input folder {table_dir}; write to another folder")

    table_seal = table_dir / manifest.NAME
    table_digest = manifest.sha256(table_seal) if table_seal.exists() else None
    rec = manifest.verify(table_dir, required=("counts.tsv", "features.tsv"), what="taxa tables")
    merged, tdir, pdir, _, rec_p = _resolve_sources(table_dir, rec, taxa_dir, panel_quant)
    taxa_classes, non_em, rec_t = taxa.read_taxa_class_tables(tdir)
    if rec_t.get("assignment") != "em":
        raise ValueError(f"{tdir} was not made with --assign em")
    em.require_engine_of({tdir: rec_t, **({pdir: rec_p} if pdir is not None and rec_p.get("ambiguous") == "em"
                                          else {}), **({table_dir: rec} if merged and rec.get("engine") else {})}, STEP)

    panel_classes, row_of, token_map, panel_ambiguous, reads_scope = {}, {}, {}, None, "taxa_only"
    merge_mode = (rec.get("merge_mode") or "posthoc") if merged else "posthoc"
    if merge_mode not in joint_em.MERGE_MODES:
        raise ValueError(f"{table_dir} records unknown merge_mode {merge_mode!r}")
    is_joint = merged and merge_mode == "joint-em"
    if merged:
        reads_scope = rec.get("reads_scope") or rec_p.get("reads_scope", "all")
        panel_ambiguous = rec_p.get("ambiguous", "ledger")
        if is_joint:
            if reads_scope != "unclassified":
                raise ValueError(f"{table_dir}: joint-em requires reads_scope == 'unclassified', not {reads_scope!r}")
            if panel_ambiguous != "em" or panel.CLASS_ARTIFACTS[0] not in rec_p["artifacts"]:
                raise ValueError(f"{pdir}: joint-em requires panel-quant --ambiguous em with {panel.CLASS_ARTIFACTS[0]}")
        if panel.CLASS_ARTIFACTS[0] in rec_p["artifacts"]:
            panel_classes, _ = panel.read_class_tables(pdir)
        elif panel_ambiguous == "em":
            raise ValueError(f"{pdir} has no {panel.CLASS_ARTIFACTS[0]}; run panel-quant again")
        else:
            pc_df = pd.read_csv(pdir / (rec.get("panel_counts_name") or "counts.tsv"), sep="\t",
                                dtype={"feature_id": str}).set_index("feature_id")
            pled = (pd.read_csv(pdir / "ledger.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
                    if (pdir / "ledger.tsv").exists() else None)
            for s in pc_df.columns:
                cls = {(f,): int(v) for f, v in pc_df[s].items() if int(v)}
                if pled is not None and s in pled.index and "input_fragments" in pled.columns:
                    rest = max(int(pled.loc[s, "input_fragments"]) - sum(cls.values()), 0)
                    if rest:
                        cls[()] = rest
                panel_classes[s] = cls
        if "collapsed.tsv" in rec["artifacts"]:
            cdf = pd.read_csv(table_dir / "collapsed.tsv", sep="\t", dtype=str, keep_default_na=False)
            row_of = {r.feature_id: (r.into if r.status == "collapsed" else r.feature_id) for r in cdf.itertuples()}
            token_map = joint_em.panel_token_map(cdf)

    features = pd.read_csv(table_dir / "features.tsv", sep="\t", dtype={"feature_id": str}, keep_default_na=False)
    feats = list(features["feature_id"])
    counts_df = pd.read_csv(table_dir / "counts.tsv", sep="\t", dtype={"feature_id": str}).set_index("feature_id")
    samples = [str(c) for c in counts_df.columns]
    if list(counts_df.index) != feats:
        raise ValueError(f"{table_dir}: counts.tsv and features.tsv list different features")

    if merged and reads_scope == "unclassified":
        rec_tab = pd.read_csv(table_dir / "reconciliation.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
        for s in samples:
            t_cnt = sum(taxa_classes.get(s, {}).values()) + non_em.get(s, {}).get("dropped_whole", 0)
            p_cnt = sum(panel_classes.get(s, {}).values())
            tot = int(rec_tab.loc[s, "total_input_reads"]) if pd.notna(rec_tab.loc[s, "total_input_reads"]) else None
            if tot is not None and t_cnt + p_cnt != tot:
                raise ValueError(f"{s}: taxa ({t_cnt}) + panel ({p_cnt}) fragments != total_input_reads ({tot})")

    namespace, rank = rec_t.get("namespace", "taxid"), rec_t.get("rank", "S")
    refuse_overlap([outdir / n for n in (*CORE_FILES, *FIGURES, manifest.NAME, manifest.MARKER)],
                   [table_dir / "counts.tsv", table_dir / "features.tsv", tdir / taxa.TAXA_CLASS_ARTIFACT], STEP)

    if manifest.sha256(table_seal) != table_digest:
        raise manifest.ManifestError(f"{table_dir} changed during bootstrap input verification; rerun")
    if merged:
        _check_merge_sources(table_dir, rec, tdir, pdir)

    tasks = [(s, i, taxa_classes.get(s, {}), non_em.get(s, {}), panel_classes.get(s, {}), merged, reads_scope,
              panel_ambiguous, namespace, rank, row_of, merge_mode, token_map, seed, bootstraps, realizations)
             for i, s in enumerate(samples)]
    results = uncertainty.run_tasks(_sample_task, tasks, threads)
    res = {r["sample"]: r for r in results}
    not_conv = sum(r["not_converged"] for r in results)
    if not_conv:
        log.warning("%d bootstrap EM refits did not converge; they are kept and counted in the manifest", not_conv)

    if is_joint:
        crit = {
            s: joint_em.joint_criteria(
                joint_em.build_joint_classes(taxa_classes.get(s, {}), panel_classes.get(s, {}), token_map),
                feats, namespace, rank,
            )
            for s in samples
        }
    else:
        crit = {s: _taxa_criteria(taxa_classes.get(s, {}), panel_classes.get(s, {}), feats, namespace, rank, row_of,
                                  panel_ambiguous or "ledger", merged) for s in samples}
    if "unique_counts.tsv" in rec["artifacts"]:
        uq = pd.read_csv(table_dir / "unique_counts.tsv", sep="\t", dtype={"feature_id": str}).set_index("feature_id")
        for s in samples:
            if not np.array_equal(crit[s]["unique"], uq.loc[feats, s].to_numpy(dtype=float)):
                raise ValueError(f"{table_dir}: unique_counts.tsv of {s} does not match equivalence classes")

    em_v = {s: counts_df[s].to_numpy(dtype=float) for s in samples}
    for s in samples:
        recon = np.array([res[s]["em"].get(f, 0.0) for f in feats], dtype=float)
        # the same deterministic refit, rounded by round_preserving twice: each value within 1e-DECIMALS of exact
        if np.max(np.abs(recon - em_v[s])) > 100 * 10.0 ** -taxa.DECIMALS:
            raise ValueError(f"{s}: reconstructed primary EM counts differ from {table_dir / 'counts.tsv'}")

    vec = lambda d: np.array([d.get(f, 0.0) for f in feats], dtype=float)
    boot = {s: np.array([vec(b) for b in res[s]["boot"]]) for s in samples}
    real = {s: np.array([vec(r) for r in res[s]["real"]]) for s in samples}
    labels = list(features["label"]) if "label" in features.columns else feats

    ab_rows, as_rows, per_sample = [], [], {}
    for s in samples:
        b, r, e, c = boot[s], real[s], em_v[s], crit[s]
        bm, bsd = b.mean(axis=0), b.std(axis=0, ddof=1)
        bp = np.percentile(b, [2.5, 97.5], axis=0)
        rm = r.mean(axis=0)
        rsd = r.std(axis=0, ddof=1) if r.shape[0] > 1 else np.full(len(feats), np.nan)
        rp = np.percentile(r, [2.5, 97.5], axis=0)
        bcv, rcv = uncertainty._cv(bm, bsd, min_mean_for_cv), uncertainty._cv(rm, rsd, min_mean_for_cv)
        per_sample[s] = (bcv, rcv)
        with np.errstate(divide="ignore", invalid="ignore"):
            ufrac = np.where(e > 0, c["unique"] / np.where(e > 0, e, 1.0), np.nan)
        for i, f in enumerate(feats):
            ab_rows.append((f, labels[i], s, e[i], bm[i], bsd[i], bp[0, i], bp[1, i], bcv[i], b.shape[0]))
            as_rows.append((f, labels[i], s, c["unique"][i], c["shared"][i], e[i], ufrac[i], e[i] - c["unique"][i],
                            c["even_split"][i], c["any_candidate"][i], rm[i], rsd[i], rp[0, i], rp[1, i]))
    abundance = pd.DataFrame(ab_rows, columns=["feature_id", "label", "sample", "em", "boot_mean", "boot_sd",
                                               "boot_p2_5", "boot_p97_5", "boot_cv", "n_bootstraps"])
    assignment = pd.DataFrame(as_rows, columns=["feature_id", "label", "sample", "unique", "shared", "em",
                                                "unique_fraction", "em_from_shared", "even_split", "any_candidate",
                                                "realization_mean", "realization_sd", "realization_p2_5",
                                                "realization_p97_5"])

    tot = {k: sum(crit[s][k] for s in samples) for k in ("unique", "shared", "even_split", "any_candidate")}
    em_tot = sum(em_v[s] for s in samples) if samples else np.zeros(len(feats))
    srows = []
    for i, f in enumerate(feats):
        u, e = float(tot["unique"][i]), float(em_tot[i])
        ufrac = u / e if e > 0 else float("nan")
        bcv = uncertainty._median([per_sample[s][0][i] for s in samples])
        rcv = uncertainty._median([per_sample[s][1][i] for s in samples])
        ident = str(features["identity_class"].iloc[i]) if "identity_class" in features.columns else ""
        mixed = uncertainty._truthy(features["mixed_identity"].iloc[i]) if "mixed_identity" in features.columns else False
        driven, conf = uncertainty.classify(ufrac, u, e, bcv, ident, mixed, unique_fraction_cut)
        four = [u, float(tot["even_split"][i]), e, float(tot["any_candidate"][i])]
        row = {"feature_id": f, "label": labels[i], "identity_class": ident, "mixed_identity": mixed,
               "unique_total": u, "shared_total": float(tot["shared"][i]), "em_total": e,
               "even_split_total": four[1], "any_candidate_total": four[3], "unique_fraction": ufrac,
               "em_driven": driven, "criteria_ratio": four[3] / max(u, 1.0), "criteria_min": min(four),
               "criteria_max": max(four), "boot_cv_median": bcv, "realization_cv_median": rcv,
               "samples_with_unique_support": int(sum(crit[s]["unique"][i] > 0 for s in samples)),
               "assignment_confidence": conf}
        srows.append(row)
    support = pd.DataFrame(srows)

    norm = {s: (em_v[s] / res[s]["total"] * 1e6 if res[s]["total"] else np.zeros(len(feats))) for s in samples}
    em_mat = uncertainty._matrix(feats, samples, em_v)
    uniq_mat = uncertainty._matrix(feats, samples, {s: crit[s]["unique"] for s in samples}, None)
    boot_totals = np.array([sum(boot[s][b] for s in samples) for b in range(bootstraps)]) if samples \
        else np.zeros((bootstraps, len(feats)))

    outdir.mkdir(parents=True, exist_ok=True)
    for sub in ("bootstrap", "realizations", "figures"):
        if (outdir / sub).is_symlink():
            raise ValueError(f"{outdir / sub} is a link; {STEP} writes its tables inside the output folder itself")
    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, STEP)
    stage = make_staging_dir(outdir, STEP)
    try:
        shutil.copyfile(table_dir / "features.tsv", stage / "features.tsv")
        uncertainty._write(uniq_mat, stage / "unique_counts.tsv", None)
        uncertainty._write(em_mat, stage / "em_expected_counts.tsv")
        uncertainty._write(uncertainty._matrix(feats, samples, norm), stage / "normalized_abundance.tsv")
        uncertainty._write(abundance, stage / "em_bootstrap_abundance.tsv")
        uncertainty._write(assignment, stage / "em_assignment_uncertainty.tsv")
        uncertainty._write(support, stage / "assignment_support.tsv", header=[
            uncertainty.confidence_rule(unique_fraction_cut),
            f"full-sample read bootstrap ({reads_scope}); em_driven: unique_fraction < {unique_fraction_cut:g}; "
            f"CV medians over samples whose mean is >= {min_mean_for_cv:g} fragments"])
        if (manifest.sha256(stage / "features.tsv") != rec["artifacts"]["features.tsv"]
                or manifest.sha256(table_seal) != table_digest):
            raise manifest.ManifestError(f"{table_dir} changed during bootstrap processing; rerun")
        names = list(CORE_FILES)
        for b in range(bootstraps):
            names.append(uncertainty.bootstrap_name(b + 1))
            uncertainty._write(uncertainty._matrix(feats, samples, {s: boot[s][b] for s in samples}),
                               stage / names[-1])
        for r in range(realizations):
            names.append(uncertainty.realization_name(r + 1))
            uncertainty._write(uncertainty._matrix(feats, samples, {s: real[s][r] for s in samples}, None),
                               stage / names[-1], None)
        uncertainty._figures(support, boot_totals, feats, stage)
        names += list(FIGURES)
        manifest.remove_stale(outdir, previous, names)
        for sub in ("bootstrap", "realizations", "figures"):
            (outdir / sub).mkdir(exist_ok=True)
        for n in names:
            os.replace(stage / n, outdir / n)
    finally:
        remove_staging_dir(stage)

    inputs_sha = {"counts.tsv": rec["artifacts"]["counts.tsv"],
                  "features.tsv": rec["artifacts"]["features.tsv"],
                  "taxa_equivalence_classes.tsv": rec_t["artifacts"][taxa.TAXA_CLASS_ARTIFACT]}
    if pdir is not None and panel.CLASS_ARTIFACTS[0] in rec_p["artifacts"]:
        inputs_sha["panel_equivalence_classes.tsv"] = rec_p["artifacts"][panel.CLASS_ARTIFACTS[0]]
    import matplotlib
    manifest.seal(outdir, names, {
        "step": STEP, "taxa_table": str(table_dir.resolve()), "taxa_dir": str(tdir.resolve()),
        **({"panel_quant": str(pdir.resolve())} if pdir else {}),
        **({"merged_manifest_sha256": table_digest}
           if merged and rec.get("taxa_manifest_sha256") and rec.get("panel_provenance_sha256") else {}),
        "merged": merged, "reads_scope": reads_scope, **({"merge_mode": merge_mode} if merged else {}),
        "assignment": "em",
        "rank": rank, "namespace": namespace, "samples": samples,
        "bootstraps": bootstraps, "realizations": realizations, "seed": seed, **em.engine_record(),
        "min_mean_for_cv": min_mean_for_cv, "unique_fraction_cut": unique_fraction_cut,
        "confidence_rule": uncertainty.confidence_rule(unique_fraction_cut),
        "bootstrap_not_converged": int(not_conv),
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "matplotlib": matplotlib.__version__, "unclassified_meta": __version__},
        "inputs_sha256": inputs_sha})
    cnt = support["assignment_confidence"].value_counts()
    log.info("%s: %d features x %d samples, %d bootstraps, %d realizations (scope %s); confidence high %d, "
             "moderate %d, low %d -> %s", STEP, len(feats), len(samples), bootstraps, realizations, reads_scope,
             cnt.get("high", 0), cnt.get("moderate", 0), cnt.get("low", 0), outdir)
    return outdir


def add_arguments(p: argparse.ArgumentParser) -> None:
    p.add_argument("--taxa-table", required=True, metavar="DIR",
                   help="sealed folder from `taxa-table --per-read --assign em` or its merged/ folder")
    p.add_argument("--taxa-dir", metavar="DIR",
                   help="override the unmerged taxa-table folder when a merged folder was moved")
    p.add_argument("--panel-quant", metavar="DIR",
                   help="override the panel-quant folder when a merged folder was moved")
    p.add_argument("-o", "--outdir", default="taxa_uncertainty")
    p.add_argument("--bootstraps", type=int, default=100, help="read-bootstrap replicates per sample (default 100)")
    p.add_argument("--realizations", type=int, default=20, help="posterior realizations per sample (default 20)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--min-mean-for-cv", type=float, default=1.0,
                   help="compute per-sample bootstrap CV only where the bootstrap mean reaches this count (default 1)")
    p.add_argument("--unique-fraction-cut", type=float, default=0.5,
                   help="unique_total / em_total below this marks the feature em_driven and low confidence (default 0.5)")
    p.add_argument("-t", "--threads", type=int, default=1, help="samples run in parallel")
    em.add_engine_argument(p)


def main(args) -> int:
    run(args.taxa_table, args.outdir, args.bootstraps, args.realizations, args.seed, args.threads,
        args.min_mean_for_cv, args.unique_fraction_cut, args.taxa_dir, args.panel_quant)
    return 0
