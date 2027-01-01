"""Joint Equivalence-Class EM across Centrifuger background classes and Bowtie2 panel classes.

When `panel-quant` is run on the `unclassified_reads` left over by Centrifuger (`reads_scope == 'unclassified'`),
the background equivalence classes and the panel equivalence classes partition the sample's reads into two disjoint
sets that can still share biological targets through `--panel-taxonomy` collapse. Fitting separate EMs (`posthoc`)
hides one side's unique evidence from the other side's ambiguous ties.

This module projects both equivalence-class tables into a single collision-free token space:
  - kept taxa at the chosen rank (and collapsed panel features): raw `rank_taxid` -> output row `{ns}|{taxid}|{rank}`
  - uncollapsed panel features (including `--panel-lineage` / `dropped_lineage`, `above_rank`, `not_in_taxonomy`,
    `no_taxid` features that stay panel features per `collapse_plan`): `#panel|{feature_id}` -> output row `{feature_id}`
  - panel decoys: `#panel_decoy|{decoy_id}` (each decoy stays distinct; excluded from output rows)
  - background non-target tokens (`#dropped|{taxid}`, `#unresolved|{taxid}`, `#not_in_taxonomy|{taxid}`): kept as-is

Identical projected candidate tuples (after sorting and deduplication) are summed into `joint_classes` and fitted in
one unified EM (`em.expected_counts`) with posterior realizations / multiple imputations (`em.imputations`).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import em
from .fragments import DECOY_PREFIX

MERGE_MODES = ("posthoc", "joint-em")

T_PANEL = "#panel|"
T_PANEL_DECOY = "#panel_decoy|"

# RNG stream tag for joint-em merge imputations (1 = taxa-table, 2 = panel-quant, 3..6 = taxa-uncertainty)
JOINT_IMPUTATION_SIDE = 7


def panel_token_map(plan: pd.DataFrame | None) -> dict[str, str]:
    """Map panel `feature_id` -> joint EM token from a `collapse_plan` / `collapsed.tsv` DataFrame.

    Matches `posthoc` (`apply_collapse` and `merged_unique_counts`): only `status == 'collapsed'` features merge into
    their `rank_taxid` row; all other panel features (including `dropped_lineage`, e.g. `--panel-lineage Viruses`)
    remain distinct target panel features (`#panel|<feature_id>`).
    """
    if plan is None or plan.empty:
        return {}
    out: dict[str, str] = {}
    for r in plan.itertuples():
        fid = str(r.feature_id)
        status = str(r.status)
        if status == "collapsed":
            rt = str(r.rank_taxid).strip()
            if not rt:
                raise ValueError(f"collapsed panel feature {fid!r} has an empty rank_taxid")
            out[fid] = rt
        else:
            out[fid] = f"{T_PANEL}{fid}"
    return out


def project_panel_candidate(cand: str, token_map: dict[str, str]) -> str:
    """Project one candidate from a panel equivalence class into the joint token space."""
    if cand.startswith(DECOY_PREFIX):
        return f"{T_PANEL_DECOY}{cand}"
    return token_map.get(cand, f"{T_PANEL}{cand}")


def normalize_taxa_classes(taxa_classes: dict) -> dict[tuple[str, ...], int]:
    """Copy non-empty background equivalence classes with sorted deduplicated candidate tuples and int counts."""
    out: dict[tuple[str, ...], int] = {}
    for cls, n in taxa_classes.items():
        if not cls:
            continue
        cnt = int(n)
        if cnt < 0:
            raise ValueError(f"negative fragment count ({cnt}) in taxa equivalence class {cls[:3]}")
        if not cnt:
            continue
        key = tuple(sorted(set(cls)))
        out[key] = out.get(key, 0) + cnt
    return out


def project_panel_classes(panel_classes: dict, token_map: dict[str, str]) -> dict[tuple[str, ...], int]:
    """Project mapped panel equivalence classes (excluding unmapped `()`) into the joint token space."""
    out: dict[tuple[str, ...], int] = {}
    for cls, n in panel_classes.items():
        if not cls:
            continue
        cnt = int(n)
        if cnt < 0:
            raise ValueError(f"negative fragment count ({cnt}) in panel equivalence class {cls[:3]}")
        if not cnt:
            continue
        key = tuple(sorted({project_panel_candidate(str(c), token_map) for c in cls}))
        out[key] = out.get(key, 0) + cnt
    return out


def build_joint_classes(taxa_classes: dict, panel_classes: dict,
                        token_map: dict[str, str]) -> dict[tuple[str, ...], int]:
    """Merge background equivalence classes and projected mapped panel equivalence classes."""
    out = normalize_taxa_classes(taxa_classes)
    for key, cnt in project_panel_classes(panel_classes, token_map).items():
        out[key] = out.get(key, 0) + cnt
    return out


def target_feature_id(tok: str, namespace: str, rank: str) -> str | None:
    """Output `feature_id` of a joint token, or `None` for non-target tokens (decoys, dropped, above-rank)."""
    if tok.startswith(T_PANEL):
        return tok[len(T_PANEL):]
    if tok.startswith("#"):
        return None
    return f"{namespace}|{tok}|{rank}"


def project_point_counts(raw_counts: dict, namespace: str, rank: str, decimals: int = 6) -> dict[str, float]:
    """Round all fitted token counts with sum-preserving rounding, then keep output target features."""
    rounded = em.round_preserving(raw_counts, decimals)
    out: dict[str, float] = {}
    for tok, val in rounded.items():
        if not val:
            continue
        fid = target_feature_id(tok, namespace, rank)
        if fid is not None:
            out[fid] = out.get(fid, 0.0) + float(val)
    return out


def project_int_counts(raw_counts: dict, namespace: str, rank: str) -> dict[str, int]:
    """Project an integer imputation/realization draw onto output target features."""
    out: dict[str, int] = {}
    for tok, val in raw_counts.items():
        iv = int(round(val))
        if not iv:
            continue
        fid = target_feature_id(tok, namespace, rank)
        if fid is not None:
            out[fid] = out.get(fid, 0) + iv
    return out


def joint_unique_counts(joint_classes: dict, namespace: str, rank: str) -> dict[str, int]:
    """Exact whole reads whose projected candidate tuple resolves to one output target row alone."""
    out: dict[str, int] = {}
    for cls, n in joint_classes.items():
        cnt = int(n)
        if len(cls) == 1 and cnt:
            fid = target_feature_id(cls[0], namespace, rank)
            if fid is not None:
                out[fid] = out.get(fid, 0) + cnt
    return out


def joint_criteria(joint_classes: dict, features: list[str], namespace: str, rank: str) -> dict[str, np.ndarray]:
    """unique, shared, even_split and any_candidate fragment counts per output feature from `joint_classes`."""
    idx = {f: i for i, f in enumerate(features)}
    out = {k: np.zeros(len(features)) for k in ("unique", "shared", "even_split", "any_candidate")}
    for cls, v in joint_classes.items():
        if not cls or not v:
            continue
        val = float(v)
        if len(cls) == 1:
            fid = target_feature_id(cls[0], namespace, rank)
            if fid is not None and fid in idx:
                out["unique"][idx[fid]] += val
        else:
            for tok in cls:
                fid = target_feature_id(tok, namespace, rank)
                if fid is not None and fid in idx:
                    out["shared"][idx[fid]] += val
                    out["even_split"][idx[fid]] += val / len(cls)
    out["even_split"] += out["unique"]
    out["any_candidate"] = out["unique"] + out["shared"]
    return out


def _estep_counts(classes: dict[tuple[str, ...], int], theta_map: dict[str, float]) -> dict[str, float]:
    """Evaluate one E-step on `classes` at proportions `theta_map`; sums exactly to `sum(classes.values())`."""
    if not classes:
        return {}
    c = em._Classes(classes)
    th = np.array([float(theta_map.get(t, 0.0)) for t in c.targets], dtype=float)
    ev = c.estep(th)
    return {t: float(ev[i]) for i, t in enumerate(c.targets)}


def fit_joint_sample(
    sample: str,
    index: int,
    taxa_classes: dict,
    non_em: dict,
    panel_classes: dict,
    token_map: dict[str, str],
    namespace: str,
    rank: str,
    *,
    imputations: int = 0,
    seed: int = 1,
    panel_input_fragments: int | None = None,
    decimals: int = 6,
) -> dict:
    """Fit unified EM on one sample's `joint_classes`, decompose read accounting, and draw `imputations`."""
    t_cls = normalize_taxa_classes(taxa_classes)
    p_cls = project_panel_classes(panel_classes, token_map)
    j_cls = dict(t_cls)
    for k, cnt in p_cls.items():
        j_cls[k] = j_cls.get(k, 0) + cnt

    dw = int(non_em.get("dropped_whole", 0))
    p_unmapped = int(panel_classes.get((), 0))
    if p_unmapped < 0:
        raise ValueError(f"{sample}: negative unmapped fragment count ({p_unmapped})")
    p_cls_total = int(sum(p_cls.values())) + p_unmapped
    if panel_input_fragments is not None and p_cls_total != int(panel_input_fragments):
        raise ValueError(
            f"{sample}: panel equivalence_classes.tsv holds {p_cls_total} fragments, "
            f"but panel ledger.tsv records {panel_input_fragments}"
        )
    panel_in = int(panel_input_fragments) if panel_input_fragments is not None else p_cls_total

    fit = em.expected_counts(j_cls)
    if not fit.converged:
        raise ValueError(f"{sample}: joint EM did not converge in {fit.iterations} iterations")

    point = project_point_counts(fit.counts, namespace, rank, decimals)
    unique = joint_unique_counts(j_cls, namespace, rank)

    e_t = _estep_counts(t_cls, fit.theta)
    raw_kept = sum(v for tok, v in e_t.items() if target_feature_id(tok, namespace, rank) is not None)
    raw_drop = float(dw) + sum(v for tok, v in e_t.items() if tok.startswith("#dropped|"))
    raw_unres = sum(
        v for tok, v in e_t.items() if tok.startswith("#unresolved|") or tok.startswith("#not_in_taxonomy|")
    )
    r_t = em.round_preserving({"kept": raw_kept, "drop": raw_drop, "unres": raw_unres}, decimals)

    e_p = _estep_counts(p_cls, fit.theta)
    raw_p_feat = sum(v for tok, v in e_p.items() if target_feature_id(tok, namespace, rank) is not None)
    raw_p_non = sum(v for tok, v in e_p.items() if target_feature_id(tok, namespace, rank) is None)
    r_p = em.round_preserving({"feat": raw_p_feat, "rest": float(p_unmapped) + raw_p_non}, decimals)

    draws: list[dict[str, int]] = []
    if imputations > 0:
        rng = np.random.default_rng([int(seed), JOINT_IMPUTATION_SIDE, int(index)])
        raw_draws = em.imputations(j_cls, fit, int(imputations), rng)
        draws = [project_int_counts(d, namespace, rank) for d in raw_draws]

    return {
        "fit": fit,
        "joint_classes": j_cls,
        "point": point,
        "unique": unique,
        "draws": draws,
        "accounting": {
            "classified_kept": r_t["kept"],
            "classified_dropped": r_t["drop"],
            "classified_unresolved": r_t["unres"],
            "classified_total": int(sum(t_cls.values())) + dw,
            "panel_features": r_p["feat"],
            "panel_rest": r_p["rest"],
            "panel_in": panel_in,
        },
    }
