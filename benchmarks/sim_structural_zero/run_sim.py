"""Run the 6 comparative methods and optional MI sensitivity sweeps on simulated per-read datasets.

Methods:
  1. lca: taxa-table --assign lca -> da --struc-zero
  2. even_split: Centrifuger-quant-style equal split among accepted candidates (rounded integer counts) -> da --struc-zero
  3. bracken_style: Bayesian re-estimation of ambiguous reads using unique-read priors + smoothing -> da --struc-zero
  4. em_expected: taxa-table --assign em -> da --struc-zero (expected-count primary fit)
  5. em_mi: taxa-table --assign em --imputations M -> da --struc-zero --imputations (Rubin's rules)
  6. robustness_guarded: taxa-uncertainty -> da-robustness --taxa-uncertainty ... --struc-zero
"""
from __future__ import annotations

import argparse
import concurrent.futures
import datetime
from dataclasses import asdict
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from unclassified_meta import em, extract, taxa  # noqa: E402
from unclassified_meta.io_utils import folder_lock, staged
from sim_generator import SimConfig, generate_dataset, write_taxonomy  # noqa: E402

ALL_METHODS = ("lca", "even_split", "bracken_style", "em_expected", "em_mi", "robustness_guarded")


def _sub_env() -> dict[str, str]:
    env = os.environ.copy()
    existing_pp = env.get("PYTHONPATH", "")
    parts = [str(SRC_DIR)] + ([existing_pp] if existing_pp else [])
    env["PYTHONPATH"] = os.pathsep.join(parts)
    env.setdefault("OMP_NUM_THREADS", "1")
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("MKL_NUM_THREADS", "1")
    return env


def _collect_species_classes(
    reports: dict[str, Path],
    nodes_path: Path,
    names_path: Path,
    rank: str = "S",
) -> tuple[dict[str, dict[tuple[str, ...], int]], dict[str, str], dict[str, str]]:
    """Parse per-read .cfr.tsv files into species-level equivalence classes per sample."""
    tax = taxa.Taxonomy(nodes_path)
    target_ranks = taxa.RANK_NAMES[rank]
    resolved: dict[str, str | None] = {}

    def to_rank(tid: str) -> str | None:
        if tid not in resolved:
            path = tax.path(tid)
            resolved[tid] = next((t for t in path if tax.rank.get(t) in target_ranks), None)
        return resolved[tid]

    classes_by_sample: dict[str, dict[tuple[str, ...], int]] = {}
    all_taxids: set[str] = set()
    for sample, path in reports.items():
        cls_counts: dict[tuple[str, ...], int] = {}
        for _, status, taxids, _ in extract.centrifuge_read_hits(path, min_score=0, min_hitlen=0):
            if status != 2:
                continue
            cands = tuple(sorted({t for raw in taxids if (t := to_rank(raw)) is not None}))
            if cands:
                cls_counts[cands] = cls_counts.get(cands, 0) + 1
                all_taxids.update(cands)
        classes_by_sample[sample] = cls_counts

    lineage_ids = set().union(*(tax.path(t) for t in all_taxids)) if all_taxids else set()
    id_names, _ = taxa.scan_names(names_path, want_ids=lineage_ids)
    lineages = {
        t: ";".join(id_names.get(x, x) for x in reversed(tax.path(t)))
        for t in all_taxids
    }
    return classes_by_sample, id_names, lineages


def allocate_even_split(classes: dict[tuple[str, ...], int]) -> dict[str, int]:
    """Centrifuger-quant-style equal split among accepted candidates with half-up integer rounding."""
    raw: dict[str, float] = {}
    for cands, n_reads in classes.items():
        if not n_reads or not cands:
            continue
        share = float(n_reads) / len(cands)
        for tid in cands:
            raw[tid] = raw.get(tid, 0.0) + share
    return {tid: int(math.floor(val + 0.5)) for tid, val in raw.items() if int(math.floor(val + 0.5)) > 0}


def allocate_bracken_style(
    classes: dict[tuple[str, ...], int],
    prior_smooth: float = 0.5,
) -> dict[str, int]:
    """Bayesian re-estimation of ambiguous reads using unique-read priors + smoothing (total-preserving integers)."""
    unique = {cands[0]: float(n) for cands, n in classes.items() if len(cands) == 1 and n > 0}
    raw: dict[str, float] = dict(unique)
    for cands, n_reads in classes.items():
        if len(cands) <= 1 or not n_reads:
            continue
        weights = np.array([unique.get(t, 0.0) + prior_smooth for t in cands], dtype=float)
        wsum = float(weights.sum())
        probs = weights / wsum if wsum > 0 else np.full(len(cands), 1.0 / len(cands))
        for tid, p in zip(cands, probs):
            raw[tid] = raw.get(tid, 0.0) + float(n_reads) * float(p)
    rounded = em.round_preserving(raw, decimals=0)
    return {tid: int(round(val)) for tid, val in rounded.items() if int(round(val)) > 0}


def write_allocated_tables(
    samples: list[str],
    sample_counts: dict[str, dict[str, int]],
    id_names: dict[str, str],
    lineages: dict[str, str],
    outdir: Path,
    namespace: str = "sim",
    rank: str = "S",
    evidence: str = "allocated counts",
) -> Path:
    """Write counts.tsv and features.tsv in taxa-table schema for `da --unsealed-input`."""
    outdir.mkdir(parents=True, exist_ok=True)
    taxids = sorted(
        {tid for s in samples for tid, v in sample_counts[s].items() if v > 0},
        key=lambda t: (-sum(sample_counts[s].get(t, 0) for s in samples), t),
    )
    if not taxids:
        raise ValueError(f"No positive counts allocated in {outdir}")
    fids = [f"{namespace}|{t}|{rank}" for t in taxids]
    counts_df = pd.DataFrame(
        {s: [int(sample_counts[s].get(t, 0)) for t in taxids] for s in samples},
        index=fids,
    )
    counts_df.index.name = "feature_id"
    counts_path = outdir / "counts.tsv"
    counts_df.to_csv(counts_path, sep="\t")

    feats_df = pd.DataFrame({
        "feature_id": fids,
        "label": [id_names.get(t, f"taxID {t}") for t in taxids],
        "namespace": namespace,
        "accession": taxids,
        "identity_class": "taxon",
        "rank": rank,
        "evidence": evidence,
        "lineage": [lineages.get(t, t) for t in taxids],
    })
    feats_df.to_csv(outdir / "features.tsv", sep="\t", index=False)
    return counts_path


def _run_cli(
    folder: Path,
    label: str,
    cli_args: list[str],
    commands_log: list[dict],
    prior_override: float | None = None,
) -> None:
    env = _sub_env()
    if prior_override is not None and abs(prior_override - em.PRIOR) > 1e-12:
        code = (
            "import sys; "
            "from unclassified_meta import em, cli; "
            f"em.PRIOR = {float(prior_override)!r}; "
            f"em.imputations.__defaults__ = ({float(prior_override)!r}, em.SWEEPS); "
            "raise SystemExit(cli.main(sys.argv[1:]))"
        )
        cmd = [sys.executable, "-c", code, *map(str, cli_args)]
    else:
        cmd = [sys.executable, "-m", "unclassified_meta.cli", *map(str, cli_args)]

    t0 = time.monotonic()
    log_path = folder / f"{label}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w") as fh:
        proc = subprocess.run(cmd, cwd=folder, env=env, stdout=fh, stderr=subprocess.STDOUT)
    commands_log.append({
        "label": label,
        "command": shlex.join(cmd),
        "seconds": round(time.monotonic() - t0, 3),
        "exit": proc.returncode,
    })
    proc.check_returncode()


def dataset_id(cfg: SimConfig, rep: int) -> str:
    amb_tag = "agrad" if cfg.ambig_prob is None else f"a{cfg.ambig_prob:.2f}"
    return f"{cfg.regime}__d{cfg.depth}__{amb_tag}__r{rep:03d}"


def build_jobs(
    regimes: list[str],
    depths: list[int],
    ambig_probs: list[float],
    rep_start: int,
    rep_end: int,
    sz_depths: list[int],
    null_depths: list[int],
    n_per_group: int,
    effect_size: float,
    sigma_bio: float,
    base_seed: int,
) -> list[tuple[str, int, SimConfig]]:
    """Build deterministic list of (dataset_name, rep, SimConfig) jobs."""
    jobs: list[tuple[str, int, SimConfig]] = []
    # Keep historical seeds for the published default grid, independent of which subset is requested.
    default_depths = (5000, 20000, 200000)
    default_ambiguity = (0.30, 0.50, 0.75)
    for rep in range(rep_start, rep_end + 1):
        for reg in regimes:
            regime_depths = {"sz_leakage": sz_depths, "low_depth": depths, "global_null": null_depths}[reg]
            for depth in regime_depths:
                for ambiguity in (ambig_probs if reg == "low_depth" else [None]):
                    rep_seed = base_seed + rep * 1000
                    if reg == "sz_leakage":
                        seed = rep_seed + depth % 97
                    elif reg == "low_depth" and depth in default_depths and ambiguity in default_ambiguity:
                        seed = rep_seed + 100 + 10 * default_depths.index(depth) + default_ambiguity.index(ambiguity)
                    elif reg == "global_null" and depth in default_depths[:2]:
                        seed = rep_seed + 200 + default_depths.index(depth)
                    else:
                        key = f"{base_seed}:{rep}:{reg}:{depth}:{ambiguity}".encode()
                        seed = int.from_bytes(hashlib.sha256(key).digest()[:4], "big") & 0x7fffffff
                    cfg = SimConfig(
                        regime=reg, depth=depth, ambig_prob=ambiguity, n_per_group=n_per_group,
                        seed=seed, effect_size=0.0 if reg == "global_null" else effect_size,
                        sigma_bio=sigma_bio,
                    )
                    jobs.append((dataset_id(cfg, rep), rep, cfg))
    if len({name for name, _, _ in jobs}) != len(jobs):
        raise ValueError("Simulation grid contains duplicate dataset directory names")
    return jobs


def _write_record(path: Path, record: dict) -> None:
    with staged(path) as tmp:
        tmp.write_text(json.dumps(record, indent=2) + "\n")


def run_one_dataset(
    job: tuple[str, int, SimConfig],
    out_root: Path,
    taxonomy_dir: Path,
    methods: tuple[str, ...],
    imputations: int,
    prior: float,
    bracken_prior: float,
    bootstraps: int,
    boot_fits: int,
    real_fits: int,
    mc_samples: int,
    prv_cuts: str,
    r_threads: int,
    sensitivity_m: list[int],
    sensitivity_priors: list[float],
    rscript: str | None,
    overwrite: bool,
    append_sensitivity: bool = False,
) -> dict:
    name, rep, cfg = job
    out_root = out_root.resolve()
    taxonomy_dir = taxonomy_dir.resolve()
    folder = out_root / "runs" / name
    done_marker = folder / "run.json"
    settings = {
        "simulation": asdict(cfg), "methods": sorted(set(methods)), "imputations": imputations,
        "prior": prior, "bracken_prior": bracken_prior, "bootstraps": bootstraps,
        "boot_fits": boot_fits, "real_fits": real_fits, "mc_samples": mc_samples,
        "prv_cuts": prv_cuts, "rscript": rscript,
    }
    prev = json.loads(done_marker.read_text()) if done_marker.exists() else {}
    if append_sensitivity and prev.get("status") != "ok":
        raise ValueError(f"{name}: --append-sensitivity requires a completed base run")
    if prev.get("status") == "ok":
        if not overwrite and not append_sensitivity:
            if prev.get("settings") != settings:
                raise ValueError(f"{name}: cached settings differ or are unavailable; use --overwrite or a new outdir")
            completed = {(x["imputations"], x["prior"]) for x in prev.get("sensitivity", [])}
            completed.add((imputations, prior))
            if any((m, p) not in completed for m in sensitivity_m for p in sensitivity_priors):
                raise ValueError(f"{name}: missing requested sensitivity fits; use --append-sensitivity")
            return {"dataset": name, "status": "skipped_ok", "elapsed_s": prev.get("elapsed_s", 0.0)}
        if append_sensitivity:
            # Use the seed that generated the retained reads, including for pre-settings records.
            saved = json.loads((folder / "sim_config.json").read_text())["config"]
            if saved != {**asdict(cfg), "seed": saved["seed"]}:
                raise ValueError(f"{name}: sensitivity run does not match the completed base design")
            started = time.monotonic()
            nodes_path = taxonomy_dir / "nodes.dmp"
            names_path = taxonomy_dir / "names.dmp"
            rscript_args = ["--rscript", rscript] if rscript else []
            common_da = [
                "--metadata", "meta.tsv", "--group", "group", "--formula", "group",
                "--reference-level", "control", "--p-adjust", "BH", "--alpha", "0.05",
                "--struc-zero", *rscript_args,
            ]
            sens_records = list(prev.get("sensitivity", []))
            existing_tags = {s["tag"] for s in sens_records}
            cmds = list(prev.get("commands", []))
            try:
                for m_val in sensitivity_m:
                    for p_val in sensitivity_priors:
                        if int(m_val) == int(prev.get("imputations", imputations)) and abs(float(p_val) - float(prev.get("prior", prior))) < 1e-12:
                            continue
                        tag = f"m{int(m_val)}_p{float(p_val):g}"
                        if tag in existing_tags and not overwrite:
                            continue
                        em_sub = f"sensitivity/{tag}/em"
                        da_sub = f"sensitivity/{tag}/da_em"
                        _run_cli(
                            folder, f"sens_table_{tag}",
                            ["taxa-table", "--reports", "reports.tsv", "--per-read",
                             "--nodes", str(nodes_path), "--names", str(names_path),
                             "--taxonomy-name", cfg.namespace, "--rank", cfg.rank,
                             "--assign", "em", "--imputations", str(int(m_val)),
                             "--seed", str(saved["seed"]), "-o", em_sub],
                            cmds, prior_override=float(p_val),
                        )
                        _run_cli(
                            folder, f"sens_da_{tag}",
                            ["da", "--counts", f"{em_sub}/counts.tsv", "--features", f"{em_sub}/features.tsv",
                             *common_da, "--threads", str(r_threads), "--imputations", "-o", da_sub],
                            cmds,
                        )
                        if tag not in existing_tags:
                            sens_records.append({"tag": tag, "imputations": int(m_val), "prior": float(p_val)})
                            existing_tags.add(tag)
                prev["commands"] = cmds
                prev["sensitivity"] = sens_records
                prev.pop("sensitivity_error", None)
                _write_record(done_marker, prev)
                return {"dataset": name, "status": "ok", "elapsed_s": round(time.monotonic() - started, 3)}
            except Exception as exc:
                prev["commands"] = cmds
                prev["sensitivity_error"] = repr(exc)
                _write_record(done_marker, prev)
                return {"dataset": name, "status": "failed", "elapsed_s": round(time.monotonic() - started, 3)}

    folder.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    record: dict = {
        "dataset": name,
        "settings": settings,
        "rep": rep,
        "regime": cfg.regime,
        "depth": cfg.depth,
        "ambig_prob": cfg.ambig_prob,
        "seed": cfg.seed,
        "imputations": imputations,
        "prior": prior,
        "bracken_prior": bracken_prior,
        "methods": list(methods),
        "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "commands": [],
    }
    rscript_args = ["--rscript", rscript] if rscript else []
    common_da = [
        "--metadata", "meta.tsv", "--group", "group", "--formula", "group",
        "--reference-level", "control", "--p-adjust", "BH", "--alpha", "0.05",
        "--struc-zero", *rscript_args,
    ]

    try:
        _write_record(done_marker, {**record, "status": "running"})
        generate_dataset(folder, cfg, taxonomy_dir=taxonomy_dir)
        record["generation_s"] = round(time.monotonic() - started, 3)

        nodes_path = taxonomy_dir / "nodes.dmp"
        names_path = taxonomy_dir / "names.dmp"
        meta_df = pd.read_csv(folder / "meta.tsv", sep="\t", dtype=str)
        samples = list(meta_df["sample"])
        reports_df = pd.read_csv(folder / "reports.tsv", sep="\t", dtype=str)
        reports = {r.sample: folder / r.report for r in reports_df.itertuples()}

        # 1. LCA
        if "lca" in methods:
            _run_cli(
                folder, "table_lca",
                ["taxa-table", "--reports", "reports.tsv", "--per-read",
                 "--nodes", str(nodes_path), "--names", str(names_path),
                 "--taxonomy-name", cfg.namespace, "--rank", cfg.rank, "--assign", "lca", "-o", "taxa_lca"],
                record["commands"],
            )
            _run_cli(
                folder, "da_lca",
                ["da", "--counts", "taxa_lca/counts.tsv", "--features", "taxa_lca/features.tsv",
                 *common_da, "--threads", str(r_threads), "-o", "da_lca"],
                record["commands"],
            )

        # 2 & 3. even_split and bracken_style from identical per-read files
        need_alloc = ("even_split" in methods) or ("bracken_style" in methods)
        if need_alloc:
            t_alloc = time.monotonic()
            cls_by_sample, id_names, lineages = _collect_species_classes(
                reports, nodes_path, names_path, rank=cfg.rank,
            )
            record["parse_classes_s"] = round(time.monotonic() - t_alloc, 3)
            if "even_split" in methods:
                es_counts = {s: allocate_even_split(cls_by_sample[s]) for s in samples}
                write_allocated_tables(
                    samples, es_counts, id_names, lineages, folder / "even_split",
                    namespace=cfg.namespace, rank=cfg.rank, evidence="centrifuger-quant style even split",
                )
                _run_cli(
                    folder, "da_even_split",
                    ["da", "--unsealed-input", "--counts", "even_split/counts.tsv",
                     "--features", "even_split/features.tsv", *common_da,
                     "--threads", str(r_threads), "-o", "da_even_split"],
                    record["commands"],
                )
            if "bracken_style" in methods:
                br_counts = {s: allocate_bracken_style(cls_by_sample[s], prior_smooth=bracken_prior) for s in samples}
                write_allocated_tables(
                    samples, br_counts, id_names, lineages, folder / "bracken_style",
                    namespace=cfg.namespace, rank=cfg.rank,
                    evidence=f"bracken-style Bayesian unique prior (smooth={bracken_prior})",
                )
                _run_cli(
                    folder, "da_bracken_style",
                    ["da", "--unsealed-input", "--counts", "bracken_style/counts.tsv",
                     "--features", "bracken_style/features.tsv", *common_da,
                     "--threads", str(r_threads), "-o", "da_bracken_style"],
                    record["commands"],
                )

        # 4 & 5. EM expected and EM + MI
        need_em = any(m in methods for m in ("em_expected", "em_mi", "robustness_guarded"))
        if need_em:
            need_mi = "em_mi" in methods
            n_imp = max(2, imputations) if need_mi else 0
            tt_args = [
                "taxa-table", "--reports", "reports.tsv", "--per-read",
                "--nodes", str(nodes_path), "--names", str(names_path),
                "--taxonomy-name", cfg.namespace, "--rank", cfg.rank,
                "--assign", "em", "--seed", str(cfg.seed), "-o", "taxa_em",
            ]
            if n_imp > 0:
                tt_args += ["--imputations", str(n_imp)]
            _run_cli(folder, "table_em", tt_args, record["commands"], prior_override=prior)

            if ("em_expected" in methods) or need_mi:
                da_em_args = [
                    "da", "--counts", "taxa_em/counts.tsv", "--features", "taxa_em/features.tsv",
                    *common_da, "--threads", str(r_threads), "-o", "da_em",
                ]
                if need_mi:
                    da_em_args.append("--imputations")
                _run_cli(folder, "da_em", da_em_args, record["commands"])

        # 6. Robustness guarded (taxa-uncertainty -> da-robustness --struc-zero)
        if "robustness_guarded" in methods:
            n_real_gen = max(1, real_fits, bootstraps if bootstraps < 1 else 0)
            n_boot_gen = max(2, bootstraps, boot_fits)
            _run_cli(
                folder, "taxa_unc",
                ["taxa-uncertainty", "--taxa-table", "taxa_em", "-o", "taxa_unc",
                 "--bootstraps", str(n_boot_gen), "--realizations", str(max(real_fits, n_real_gen)),
                 "--seed", str(cfg.seed), "-t", "1"],
                record["commands"], prior_override=prior,
            )
            rob_args = [
                "da-robustness", "--taxa-uncertainty", "taxa_unc",
                "--metadata", "meta.tsv", "--group", "group", "--formula", "group",
                "--reference-level", "control", "--p-adjust", "BH", "--alpha", "0.05",
                "--struc-zero", "--bootstrap-fits", str(boot_fits), "--realization-fits", str(real_fits),
                "--prv-cuts", prv_cuts, "--mc-samples", str(mc_samples),
                "--seed", str(cfg.seed), "--threads", str(r_threads),
                *rscript_args, "-o", "da_robustness",
            ]
            _run_cli(folder, "da_robustness", rob_args, record["commands"])

        # Optional sensitivity sweeps over M and Dirichlet prior
        sens_records = []
        for m_val in sensitivity_m:
            for p_val in sensitivity_priors:
                if int(m_val) == int(imputations) and abs(float(p_val) - float(prior)) < 1e-12 and "em_mi" in methods:
                    continue
                tag = f"m{int(m_val)}_p{float(p_val):g}"
                em_sub = f"sensitivity/{tag}/em"
                da_sub = f"sensitivity/{tag}/da_em"
                _run_cli(
                    folder, f"sens_table_{tag}",
                    ["taxa-table", "--reports", "reports.tsv", "--per-read",
                     "--nodes", str(nodes_path), "--names", str(names_path),
                     "--taxonomy-name", cfg.namespace, "--rank", cfg.rank,
                     "--assign", "em", "--imputations", str(int(m_val)),
                     "--seed", str(cfg.seed), "-o", em_sub],
                    record["commands"], prior_override=float(p_val),
                )
                _run_cli(
                    folder, f"sens_da_{tag}",
                    ["da", "--counts", f"{em_sub}/counts.tsv", "--features", f"{em_sub}/features.tsv",
                     *common_da, "--threads", str(r_threads), "--imputations", "-o", da_sub],
                    record["commands"],
                )
                sens_records.append({"tag": tag, "imputations": int(m_val), "prior": float(p_val)})
        record["sensitivity"] = sens_records
        record["status"] = "ok"
    except Exception as exc:
        record["status"] = "failed"
        record["error"] = repr(exc)
    finally:
        record["elapsed_s"] = round(time.monotonic() - started, 3)
        _write_record(done_marker, record)
    return {"dataset": name, "status": record["status"], "elapsed_s": record["elapsed_s"]}


def _parse_int_list(text: str) -> list[int]:
    return [int(x.strip()) for x in text.split(",") if x.strip()]


def _parse_float_list(text: str) -> list[float]:
    return [float(x.strip()) for x in text.split(",") if x.strip()]


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Run structural-zero & low-depth simulation benchmark.")
    p.add_argument("-o", "--outdir", required=True, type=Path)
    p.add_argument("--regimes", nargs="+", choices=["sz_leakage", "low_depth", "global_null"],
                   default=["sz_leakage", "low_depth", "global_null"])
    p.add_argument("--depths", type=str, default="5000,20000,200000",
                   help="Comma-separated depths for low_depth regime")
    p.add_argument("--sz-depths", type=str, default="20000",
                   help="Comma-separated depths for sz_leakage regime")
    p.add_argument("--null-depths", type=str, default="20000",
                   help="Comma-separated depths for global_null regime")
    p.add_argument("--ambig-probs", type=str, default="0.30,0.50,0.75",
                   help="Comma-separated ambiguity probs for low_depth regime")
    p.add_argument("--rep-start", type=int, default=1)
    p.add_argument("--rep-end", type=int, default=2)
    p.add_argument("--n-per-group", type=int, default=6)
    p.add_argument("--effect-size", type=float, default=math.log(4.0))
    p.add_argument("--sigma-bio", type=float, default=0.40)
    p.add_argument("--base-seed", type=int, default=20261207)
    p.add_argument("--methods", type=str, default=",".join(ALL_METHODS))
    p.add_argument("--imputations", type=int, default=10)
    p.add_argument("--prior", type=float, default=0.5)
    p.add_argument("--bracken-prior", type=float, default=0.5)
    p.add_argument("--bootstraps", type=int, default=20)
    p.add_argument("--boot-fits", type=int, default=20)
    p.add_argument("--real-fits", type=int, default=10)
    p.add_argument("--mc-samples", type=int, default=128)
    p.add_argument("--prv-cuts", type=str, default="0.25,0.5")
    p.add_argument("--sensitivity-m", type=str, default="",
                   help="Optional comma list of M values for MI sensitivity sweep (e.g. 5,10,20)")
    p.add_argument("--sensitivity-priors", type=str, default="",
                   help="Optional comma list of Dirichlet priors for MI sensitivity sweep (e.g. 0.01,0.1,0.5)")
    p.add_argument("--workers", type=int, default=1, help="Concurrent datasets")
    p.add_argument("--threads", type=int, default=4, help="Threads per dataset for DA/robustness")
    p.add_argument("--rscript", type=str, default=None)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--append-sensitivity", action="store_true",
                   help="Add MI sensitivity sweep runs onto already-completed dataset folders without overwriting primary methods")
    args = p.parse_args(argv)

    methods = tuple(m.strip() for m in args.methods.split(",") if m.strip())
    bad = [m for m in methods if m not in ALL_METHODS]
    if bad or not methods:
        raise SystemExit(f"Unknown method(s): {bad}; choose from {ALL_METHODS}")

    sens_m = _parse_int_list(args.sensitivity_m)
    sens_p = _parse_float_list(args.sensitivity_priors)
    if sens_m and not sens_p:
        sens_p = [args.prior]
    if sens_p and not sens_m:
        sens_m = [args.imputations]

    args.outdir = args.outdir.resolve()
    args.outdir.mkdir(parents=True, exist_ok=True)
    tax_dir = (args.outdir / "taxonomy").resolve()
    # Slurm array tasks share these immutable files. Publish complete files before starting a replicate.
    tax_dir.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=tax_dir) as tmp:
        for path in write_taxonomy(tmp):
            os.replace(path, tax_dir / path.name)

    jobs = build_jobs(
        regimes=args.regimes,
        depths=_parse_int_list(args.depths),
        ambig_probs=_parse_float_list(args.ambig_probs),
        rep_start=args.rep_start,
        rep_end=args.rep_end,
        sz_depths=_parse_int_list(args.sz_depths),
        null_depths=_parse_int_list(args.null_depths),
        n_per_group=args.n_per_group,
        effect_size=args.effect_size,
        sigma_bio=args.sigma_bio,
        base_seed=args.base_seed,
    )
    if not jobs:
        raise SystemExit("No simulation jobs generated")

    def execute(job):
        with folder_lock(args.outdir / "runs" / job[0], "simulation"):
            return run_one_dataset(
                job, args.outdir, tax_dir, methods, args.imputations, args.prior, args.bracken_prior,
                args.bootstraps, args.boot_fits, args.real_fits, args.mc_samples, args.prv_cuts,
                args.threads, sens_m, sens_p, args.rscript, args.overwrite, args.append_sensitivity,
            )

    def report(result):
        print(result["dataset"], result["status"], f"{result['elapsed_s']:.1f}s", flush=True)
        return result["status"] == "failed"

    failed = False
    if args.workers <= 1:
        for job in jobs:
            failed |= report(execute(job))
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            futures = [ex.submit(execute, job) for job in jobs]
            for future in concurrent.futures.as_completed(futures):
                failed |= report(future.result())

    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
