"""Full 5-stage end-to-end pipeline orchestrator (Figure 1 workflow).

Chains all five stages reproducibly under one output root, with `--from-stage` / `--to-stage` entry/exit
and per-stage manifest sealing:

  Stage 1 (`preprocess`): fastp QC + DNA Bowtie2 host depletion / RNA BBDuk+SortMeRNA rRNA & STAR host filter
  Stage 2 (`classify`):   Centrifuger per-read classification against a core index
  Stage 3 (`assemble`):   `unclassified-meta run` (extract -> pool -> de novo assembly -> multi-DB classify)
  Stage 4 (`panel`):      `panel-build` -> `panel-quant` (SQUAREM EM + imputations) -> `panel-taxonomy`
                          -> `taxa-table` (LCA & EM + merged panel, per rank)
  Stage 5 (`stats`):      `taxa-uncertainty` -> `bleed-floor` -> `detection` -> `da` (ANCOM-BC2 + Rubin)
                          -> `da-robustness` (ANCOM-BC2 + LinDA + ALDEx2 + unit consistency)
"""
from __future__ import annotations

import copy
import csv
import io
import logging
import os
import re
import time
import warnings
from pathlib import Path

import pandas as pd
import yaml

from . import control, manifest
from .config import (
    DOMAIN_DROP_LINEAGE,
    DOMAINS,
    MICROBIAL_CATEGORIES,
    _merge,
    centrifuger_dbs,
    centrifuger_taxonomy_files,
    detect_samples,
    parse_subsample,
    read_samplesheet,
)
from .io_utils import staged
from .runner import StepError, logging_scope, setup_logging

log = logging.getLogger("unclassified_meta")

STAGES = ("preprocess", "classify", "assemble", "panel", "stats")
DOMAIN_DEFAULT_MODE = {"plant": "rna", "human": "dna", "animal": "dna", "environment": "dna"}

DEFAULT_FULL_CONFIG: dict = {
    "mode": "rna",
    "domain": "plant",          # plant | human | animal | environment
    "outdir": "full_results",
    "threads": 8,
    "memory_gb": 32,
    "from_stage": "preprocess",
    "to_stage": "stats",
    "seed": 11,
    "preprocess": {
        "host_index": None,
        "organelle_index": None,
        "organelle_species": [],
        "rrna": None,
        "skip_fastp": False,
        "skip_bbduk": False,
        "skip_sortmerna": False,
        "low_complexity_filter": True,
        "complexity_threshold": 30,
        "trim_poly_g": True,
        "bowtie2_mode": "--local",
        "fastp_args": "",
        "bbduk_args": "",
        "star_args": "",
        "keep_work": False,
    },
    "classify": {
        "centrifuger_db": None,
        "nodes": None,
        "names": None,
        "taxonomy_name": "ncbi_core_nt",
        "max_assignments": 5,
        "hitk_factor": 40,
        "min_score": 0,
        "min_hitlen": 25,
    },
    "assemble": {
        "subsample": None,
        "min_contig_len": None,
        "assembler": "auto",
        "large_pool_reads": 50_000_000,
        "blast_task": "auto",
        "megahit_preset": None,
        "megahit_k_list": None,
        "megahit_min_count": None,
        "keep_work": False,
        "protein_ox_taxonomy": False,
        "protein_min_cover": 0.0,
        "tblastx": False,
        "centrifuger_min_hitlen": 60,
        "centrifuger_min_score": 0,
        "centrifuger_hitk_factor": 40,
        "references": {
            "refs_dir": None,
            "host": [],
            "rrna": None,
            "virus": None,
            "viroid": None,
            "extra_virus_fasta": None,
            "virus_protein": None,
            "protein": None,
            "extra_protein": [],
            "protein_taxonomy": None,
            "organelle": None,
            "organelle_species": [],
            "microbial_organelle": None,
            "its_fasta": None,
            "euk_markers": None,
            "host_proteome": None,
            "kraken2_db": None,
            "centrifuger_db": None,  # inherit the read index; an explicit [] disables contig classification with it
            "centrifuger_taxonomy": None,
        },
    },
    "panel": {
        "categories": ",".join(MICROBIAL_CATEGORIES),
        "ranks": ["G", "S"],
        "drop_lineage": None,   # None -> domain preset (plant: Viridiplantae,Metazoa; human/animal: Metazoa; environment: "")
        "imputations": 10,
        "max_alignments": 10,
        "preset": "--sensitive",
        "same_identity": 95.0,
        "merge_mode": "posthoc",
        "run_contig_bin": False,
        "run_panel_taxonomy": True,
        "panel_taxonomy_min_support": 0.8,
        "panel_taxonomy_min_classified": 0.5,
        "panel_taxonomy_min_cover": 0.0,
        "taxonomy_window_bp": 0,
        "taxonomy_window_step": 0,
    },
    "stats": {
        "metadata": None,
        "group": None,
        "formula": None,
        "reference_level": None,
        "unit": None,
        "lane": None,
        "rand_formula": None,
        "p_adjust": "BH",
        "struc_zero": True,
        "neg_lb": False,
        "bootstraps": 100,
        "bootstrap_fits": 20,
        "da_threads": None,
        "rscript": None,
        "skip_robustness": False,
    },
}


def default_full_config(domain: str = "plant") -> dict:
    """Return a full-pipeline YAML config template pre-filled for the requested omics domain."""
    if domain not in DOMAINS:
        raise ValueError(f"domain must be one of {DOMAINS}, got {domain!r}")
    cfg = copy.deepcopy(DEFAULT_FULL_CONFIG)
    cfg["domain"] = domain
    cfg["mode"] = DOMAIN_DEFAULT_MODE[domain]
    cfg["panel"]["drop_lineage"] = DOMAIN_DROP_LINEAGE[domain]
    return cfg


_EXACT_INT_RE = re.compile(r"^[+-]?\d+$")


def _require_int(val, field_name: str, *, min_val: int = 0, allow_auto_msg: bool = False) -> int:
    suffix = " or 'auto'" if allow_auto_msg else ""
    if isinstance(val, bool) or isinstance(val, float):
        raise ValueError(f"{field_name} must be an integer >= {min_val}{suffix}, got {val!r}")
    if isinstance(val, int):
        n = val
    elif isinstance(val, str):
        s = val.strip()
        if not _EXACT_INT_RE.fullmatch(s):
            raise ValueError(f"{field_name} must be an integer >= {min_val}{suffix}, got {val!r}")
        n = int(s)
    else:
        raise ValueError(f"{field_name} must be an integer >= {min_val}{suffix}, got {val!r}")
    if n < min_val:
        raise ValueError(f"{field_name} must be {min_val} or larger, got {n}")
    return n


def _normalise_integer_fields(cfg: dict, *, explicit_auto_score: bool | None = None) -> None:
    cfg["threads"] = _require_int(cfg.get("threads", 8), "threads", min_val=1)
    cfg["seed"] = _require_int(cfg.get("seed", 11), "seed", min_val=0)
    pp = cfg.get("preprocess", {})
    pp["complexity_threshold"] = _require_int(
        pp.get("complexity_threshold", 30), "preprocess.complexity_threshold", min_val=1
    )
    if pp["complexity_threshold"] > 100:
        raise ValueError(f"preprocess.complexity_threshold must lie in 1..100, got {pp['complexity_threshold']}")

    cl = cfg["classify"]
    cl["max_assignments"] = _require_int(cl.get("max_assignments", 5), "classify.max_assignments", min_val=1)
    cl["hitk_factor"] = _require_int(cl.get("hitk_factor", 40), "classify.hitk_factor", min_val=0)
    raw_hl = cl.get("min_hitlen", 25)
    if isinstance(raw_hl, str) and raw_hl.strip().lower() == "auto":
        cl["min_hitlen"] = "auto"
        sc_val = cl.get("min_score")
        if explicit_auto_score is False:
            cl["min_score"] = None
        elif sc_val is not None:
            cl["min_score"] = _require_int(sc_val, "classify.min_score", min_val=0)
        else:
            cl["min_score"] = None
    else:
        cl["min_hitlen"] = _require_int(raw_hl, "classify.min_hitlen", min_val=0, allow_auto_msg=True)
        raw_sc = cl.get("min_score", 0)
        cl["min_score"] = 0 if raw_sc is None else _require_int(raw_sc, "classify.min_score", min_val=0)

    ac = cfg["assemble"]
    ac["large_pool_reads"] = _require_int(ac.get("large_pool_reads", 50_000_000), "assemble.large_pool_reads", min_val=0)
    if ac.get("min_contig_len") is not None:
        ac["min_contig_len"] = _require_int(ac["min_contig_len"], "assemble.min_contig_len", min_val=1)
    if ac.get("megahit_min_count") is not None:
        ac["megahit_min_count"] = _require_int(ac["megahit_min_count"], "assemble.megahit_min_count", min_val=1)
    ac["centrifuger_min_hitlen"] = _require_int(
        ac.get("centrifuger_min_hitlen", 60), "assemble.centrifuger_min_hitlen", min_val=0
    )
    ac["centrifuger_min_score"] = _require_int(
        ac.get("centrifuger_min_score", 0), "assemble.centrifuger_min_score", min_val=0
    )
    ac["centrifuger_hitk_factor"] = _require_int(
        ac.get("centrifuger_hitk_factor", 40), "assemble.centrifuger_hitk_factor", min_val=0
    )

    pc = cfg["panel"]
    pc["imputations"] = _require_int(pc.get("imputations", 10), "panel.imputations", min_val=0)
    pc["max_alignments"] = _require_int(pc.get("max_alignments", 10), "panel.max_alignments", min_val=1)
    pc["taxonomy_window_bp"] = _require_int(pc.get("taxonomy_window_bp", 0), "panel.taxonomy_window_bp", min_val=0)
    pc["taxonomy_window_step"] = _require_int(pc.get("taxonomy_window_step", 0), "panel.taxonomy_window_step", min_val=0)

    st = cfg["stats"]
    st["bootstraps"] = _require_int(st.get("bootstraps", 100), "stats.bootstraps", min_val=0)
    st["bootstrap_fits"] = _require_int(st.get("bootstrap_fits", 20), "stats.bootstrap_fits", min_val=0)
    if st.get("da_threads") is not None:
        st["da_threads"] = _require_int(st["da_threads"], "stats.da_threads", min_val=1)


def load_full_config(path: str | Path | None, overrides: dict | None = None) -> dict:
    """Load YAML full-pipeline configuration merged with defaults and CLI overrides."""
    cfg = copy.deepcopy(DEFAULT_FULL_CONFIG)
    user: dict = {}
    if path:
        with open(path) as fh:
            loaded = yaml.safe_load(fh) or {}
        if not isinstance(loaded, dict):
            raise ValueError(f"full-pipeline config must be a YAML mapping: {path}")
        user = loaded
        cfg = _merge(cfg, user)
    if overrides:
        cfg = _merge(cfg, overrides)
    if cfg["domain"] not in DOMAINS:
        raise ValueError(f"domain must be one of {DOMAINS}, got {cfg['domain']!r}")
    if "mode" not in user and not (overrides and "mode" in overrides):
        cfg["mode"] = DOMAIN_DEFAULT_MODE[cfg["domain"]]
        if cfg["mode"] != DEFAULT_FULL_CONFIG["mode"]:
            msg = (
                f"full-pipeline: 'mode' was not specified and defaulted to {cfg['mode']!r} "
                f"for domain {cfg['domain']!r} (set 'mode: rna' or '--mode rna' for metatranscriptome/RNA-seq)"
            )
            log.warning("%s", msg)
            warnings.warn(msg, UserWarning, stacklevel=2)
    if cfg["mode"] not in ("dna", "rna"):
        raise ValueError(f"mode must be 'dna' or 'rna', got {cfg['mode']!r}")
    if cfg["panel"].get("drop_lineage") is None:
        cfg["panel"]["drop_lineage"] = DOMAIN_DROP_LINEAGE[cfg["domain"]]
    if cfg["from_stage"] not in STAGES:
        raise ValueError(f"from_stage must be one of {STAGES}, got {cfg['from_stage']!r}")
    if cfg["to_stage"] not in STAGES:
        raise ValueError(f"to_stage must be one of {STAGES}, got {cfg['to_stage']!r}")
    if STAGES.index(cfg["from_stage"]) > STAGES.index(cfg["to_stage"]):
        raise ValueError(f"from_stage ({cfg['from_stage']}) comes after to_stage ({cfg['to_stage']})")
    ranks = cfg["panel"]["ranks"]
    if isinstance(ranks, str):
        ranks = [r.strip().upper() for r in ranks.split(",") if r.strip()]
    cfg["panel"]["ranks"] = [str(r).strip().upper() for r in ranks]
    if not cfg["panel"]["ranks"]:
        raise ValueError("panel.ranks must contain at least one rank (e.g. G, S)")

    user_cl = user.get("classify") if isinstance(user.get("classify"), dict) else {}
    over_cl = (overrides or {}).get("classify") if isinstance((overrides or {}).get("classify"), dict) else {}
    explicit_sc = ("min_score" in over_cl and over_cl["min_score"] is not None) or (
        "min_score" in user_cl and user_cl["min_score"] is not None
    )
    _normalise_integer_fields(cfg, explicit_auto_score=explicit_sc)
    return cfg


def _resolve_taxonomy_nodes_names(cfg: dict) -> tuple[str | None, str | None]:
    cl = cfg["classify"]
    nodes, names = cl.get("nodes"), cl.get("names")
    if nodes and names:
        return str(nodes), str(names)
    cfr_tax = cfg["assemble"]["references"].get("centrifuger_taxonomy")
    if cfr_tax:
        pair = centrifuger_taxonomy_files(cfr_tax)
        if pair:
            return str(pair[0]), str(pair[1])
    return nodes, names


def _run_cli(argv: list[str], top_log: Path) -> None:
    """Keep the parent log active while the child owns its step log."""
    from . import cli
    setup_logging(top_log)
    log.info("full-pipeline -> unclassified-meta %s", " ".join(argv))
    rc = cli.main(argv)
    if rc != 0:
        raise StepError(f"subcommand failed (exit {rc}): unclassified-meta {' '.join(argv)}")


def _write_reports_from_samples(samples, dest: Path) -> Path:
    missing = [s.name for s in samples if not s.classifier_output]
    if missing:
        raise ValueError(f"the supplied samples have no classifier_output for: {', '.join(missing[:5])}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with staged(dest) as tmp:
        pd.DataFrame([{"sample": s.name, "report": str(s.classifier_output.resolve())} for s in samples]).to_csv(
            tmp, sep="\t", index=False)
    return dest


def _stage_active(cfg: dict, stage: str) -> bool:
    i = STAGES.index(stage)
    return STAGES.index(cfg["from_stage"]) <= i <= STAGES.index(cfg["to_stage"])


def _centrifuger_shards_for(spec) -> list[Path]:
    if not spec:
        return []
    items = [spec] if isinstance(spec, (str, Path)) else list(spec)
    out: list[Path] = []
    for db in items:
        if not db:
            continue
        p = Path(db)
        if p.parent.exists():
            out.extend(sorted(p.parent.glob(f"{p.name}.*.cfr")))
    return out


def _expand_tsv_paths(tsv_path: str | Path | None, columns: tuple[str, ...]) -> list[Path]:
    if not tsv_path:
        return []
    p = Path(tsv_path)
    if not p.is_file():
        return []
    try:
        with open(p, encoding="utf-8") as fh:
            kept_lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
        if not kept_lines:
            return []
        df = pd.read_csv(
            io.StringIO("".join(kept_lines)),
            sep="\t",
            dtype=str,
            keep_default_na=False,
            quoting=csv.QUOTE_NONE,
        )
    except Exception as exc:
        raise ValueError(f"full-pipeline: could not read or parse TSV {p}: {exc}") from exc
    out: list[Path] = []
    for col in columns:
        if col not in df.columns:
            continue
        for raw in df[col]:
            v = str(raw).strip()
            if not v or v in (".", "NA", "-"):
                continue
            q = Path(v)
            q = q if q.is_absolute() else (p.parent / q)
            if q.exists():
                out.append(q)
    return out


def _verified_upstream_stage_dirs(cfg: dict) -> list[Path]:
    """Return resolved upstream stage folders in `cfg['outdir']` that precede `from_stage` and pass `manifest.verify`."""
    outdir = Path(cfg["outdir"])
    if not outdir.is_dir():
        return []
    from_idx = STAGES.index(cfg["from_stage"])
    candidates: list[tuple[int, Path, str, tuple[str, ...]]] = [
        (0, outdir / "01_preprocess", manifest.NAME, ("samplesheet.clean.tsv",)),
        (1, outdir / "02_classify", manifest.NAME, ("samplesheet.classified.tsv", "reports.tsv")),
        (1, outdir / "02_control_reads" / "control_reads", manifest.NAME, ()),
        (1, outdir / "02_control_classify", manifest.NAME, ()),
        (1, outdir / "02_control_summary", manifest.NAME, ("control_summary.tsv",)),
        (2, outdir / "03_run", manifest.NAME, ()),
        (3, outdir / "04_panel", "provenance.json", ()),
        (3, outdir / "04_quant_em", "provenance.json", ()),
        (3, outdir / "04_ptx", manifest.NAME, ()),
        (3, outdir / "04_contig_bins", manifest.NAME, ()),
    ]
    for rank in cfg.get("panel", {}).get("ranks") or ():
        candidates.append((3, outdir / f"04_taxa_{rank}_lca", manifest.NAME, ()))
        candidates.append((3, outdir / f"04_taxa_{rank}_em", manifest.NAME, ()))
        candidates.append((3, outdir / f"04_taxa_{rank}_em" / "merged", manifest.NAME, ()))

    trusted: list[Path] = []
    for stage_idx, d, mf_name, req in candidates:
        if stage_idx >= from_idx or not d.is_dir() or not manifest.is_generated(d):
            continue
        try:
            manifest.verify(d, name=mf_name, required=req, what="upstream stage outputs")
        except (manifest.ManifestError, OSError, ValueError):
            continue
        trusted.append(Path(os.path.realpath(d)))
        if d.name == "control_reads" and d.parent.name == "02_control_reads":
            trusted.append(Path(os.path.realpath(d.parent)))
    return trusted


def filter_external_pipeline_inputs(cfg: dict, inputs) -> list:
    """Exclude inputs that belong to verified upstream stage folders of `cfg['outdir']` when resuming."""
    trusted = _verified_upstream_stage_dirs(cfg)
    if not trusted:
        return list(inputs)
    out = []
    for item in inputs:
        if item is None:
            continue
        ri = Path(os.path.realpath(item))
        if any(ri == td or td in ri.parents for td in trusted):
            continue
        out.append(item)
    return out


def _expand_pipeline_inputs(
    cfg: dict,
    samples_path: str | Path | None = None,
    reports_path: str | Path | None = None,
) -> list:
    pp = cfg.get("preprocess", {})
    cl = cfg.get("classify", {})
    refs = cfg.get("assemble", {}).get("references", {})
    host_idx = pp.get("host_index")
    org_idx = pp.get("organelle_index")
    bt2_shards: list[Path] = []
    for idx_val in (host_idx, org_idx):
        if idx_val and str(idx_val).lower() not in ("none", "false"):
            hp = Path(idx_val)
            if hp.parent.exists():
                bt2_shards.extend(sorted(hp.parent.glob(f"{hp.name}.*.bt2*")))
    cs_spec = cl.get("control_summary")
    cs_inputs: list = []
    if cs_spec:
        csp = Path(cs_spec)
        cs_inputs.append(csp)
        if csp.is_dir():
            cs_inputs.append(csp / "control_summary.tsv")
    return [
        host_idx,
        org_idx if (org_idx and str(org_idx).lower() not in ("none", "false")) else None,
        *bt2_shards,
        pp.get("rrna"),
        cl.get("nodes"),
        cl.get("names"),
        *cs_inputs,
        *_centrifuger_shards_for(cl.get("centrifuger_db")),
        refs,
        *_centrifuger_shards_for(refs.get("centrifuger_db")),
        cfg.get("stats", {}).get("metadata"),
        *_expand_tsv_paths(samples_path, ("r1", "r2", "classifier_output")),
        *_expand_tsv_paths(reports_path, ("report",)),
    ]


def _engine_record(cfg: dict) -> dict:
    """The EM engine of this run; nothing when no stage that runs the EM (panel, stats) was active."""
    if not (_stage_active(cfg, "panel") or _stage_active(cfg, "stats")):
        return {}
    from . import em
    return em.engine_record()


def _validate_full_config(
    cfg: dict,
    samples_path: str | Path | None = None,
    input_dir: str | Path | None = None,
    reports_path: str | Path | None = None,
) -> None:
    _normalise_integer_fields(cfg, explicit_auto_score=None)
    domain = cfg["domain"]
    outdir = Path(cfg["outdir"])
    cl = cfg.get("classify", {})
    raw_hl = cl.get("min_hitlen", 25)
    is_auto_hl = isinstance(raw_hl, str) and raw_hl.strip().lower() == "auto"
    if is_auto_hl:
        t_pct = float(cl.get("target_pct", 1.0))
        t_fdr = float(cl.get("target_fdr_pct", 1.0))
        if not (0 <= t_pct <= 100) or not (0 <= t_fdr <= 100):
            raise ValueError("classify.target_pct and classify.target_fdr_pct must lie between 0 and 100")
        parse_subsample(cl.get("control_reads", 50000))
        cs_spec = cl.get("control_summary")
        if cs_spec:
            control.verify_control_summary_path(cs_spec)
        elif (_stage_active(cfg, "assemble") or _stage_active(cfg, "panel")) and not _stage_active(cfg, "classify"):
            existing_cs = outdir / "02_control_summary"
            if manifest.is_generated(existing_cs):
                control.verify_control_summary_path(existing_cs)
            else:
                raise ValueError(
                    "classify.min_hitlen='auto' without Stage 2 (classify) requires classify.control_summary "
                    "(--control-summary) or an existing sealed 02_control_summary/ in outdir"
                )

    if _stage_active(cfg, "preprocess"):
        if not (samples_path or input_dir):
            raise ValueError("Stage 1 (preprocess) requires --samples or --input-dir")
        if not cfg["preprocess"].get("host_index") and domain != "environment":
            raise ValueError("Stage 1 (preprocess) requires preprocess.host_index (or --host-index; "
                             "use --domain environment for host-free samples)")
    if _stage_active(cfg, "classify"):
        if not cfg["classify"].get("centrifuger_db"):
            raise ValueError("Stage 2 (classify) requires classify.centrifuger_db (or --core-centrifuger-db)")
        if cfg["from_stage"] == "classify" and not (samples_path or input_dir):
            d_pre = outdir / "01_preprocess"
            if manifest.is_generated(d_pre):
                manifest.verify(d_pre, required=["samplesheet.clean.tsv"], what="Stage 1 (preprocess) outputs")
            else:
                raise ValueError(
                    "starting at Stage 2 (classify) requires --samples or --input-dir "
                    "(or an existing sealed 01_preprocess/ in outdir)"
                )
    if _stage_active(cfg, "assemble"):
        if cfg["from_stage"] == "assemble" and not (samples_path or input_dir):
            d_cls = outdir / "02_classify"
            if manifest.is_generated(d_cls):
                manifest.verify(
                    d_cls,
                    required=["samplesheet.classified.tsv", "reports.tsv"],
                    what="Stage 2 (classify) outputs",
                )
            else:
                raise ValueError(
                    "starting at Stage 3 (assemble) requires --samples or --input-dir "
                    "(or an existing sealed 02_classify/ in outdir)"
                )
        from . import assemble as asm
        ac = cfg["assemble"]
        resolved_asm = asm.choose_assembler({"assembler": ac.get("assembler", "auto"), "mode": cfg["mode"]})
        mh_opts = asm.megahit_options(ac)
        if mh_opts and resolved_asm != "megahit":
            raise ValueError(f"MEGAHIT options ({', '.join(sorted(mh_opts))}) require the megahit assembler, "
                             f"not {resolved_asm!r} (mode={cfg['mode']!r}; pass --assembler megahit explicitly)")
        btask = str(ac.get("blast_task") or "auto").strip()
        if btask not in ("auto", "megablast", "dc-megablast", "blastn"):
            raise ValueError(f"assemble.blast_task must be auto, megablast, dc-megablast, or blastn, got {btask!r}")
        pmin_cov = float(ac.get("protein_min_cover") or 0.0)
        if not (0.0 <= pmin_cov <= 1.0):
            raise ValueError(f"assemble.protein_min_cover must lie in 0..1, got {pmin_cov!r}")
    if _stage_active(cfg, "panel"):
        if cfg["from_stage"] == "panel" and not (reports_path or samples_path or input_dir):
            d_cls = outdir / "02_classify"
            if manifest.is_generated(d_cls):
                manifest.verify(d_cls, required=["reports.tsv"], what="Stage 2 (classify) outputs")
            else:
                raise ValueError(
                    "starting at Stage 4 (panel) requires --reports, --samples, --input-dir, "
                    "or an existing sealed 02_classify/ in outdir"
                )
        from .joint_em import MERGE_MODES
        mm = cfg["panel"].get("merge_mode", "posthoc")
        if mm not in MERGE_MODES:
            raise ValueError(f"panel.merge_mode must be one of {MERGE_MODES}, got {mm!r}")
        nodes, names = _resolve_taxonomy_nodes_names(cfg)
        if not (nodes and names):
            raise ValueError("Stage 4 (panel) requires taxonomy nodes.dmp and names.dmp "
                             "(set classify.nodes/names or assemble.references.centrifuger_taxonomy)")
    if _stage_active(cfg, "stats"):
        st = cfg["stats"]
        if not st.get("metadata") or not st.get("group"):
            raise ValueError("Stage 5 (stats) requires stats.metadata (--metadata) and stats.group (--group)")
        from .da import check_formula
        for key in ("formula", "rand_formula"):
            v = st.get(key)
            if v is not None and not isinstance(v, str):
                raise ValueError(f"stats.{key} must be a string, got {v!r}")
            check_formula(v, f"stats.{key}")


def _reusable_panel_taxonomy(d_ptx: Path, d_panel: Path) -> Path | None:
    if not manifest.is_generated(d_ptx):
        if d_ptx.exists() and any(d_ptx.iterdir()):
            log.warning("full-pipeline: existing %s has no generation seal; not reusing panel-taxonomy", d_ptx)
        return None
    if not manifest.is_generated(d_panel):
        log.warning("full-pipeline: panel folder %s has no generation seal; cannot reuse %s", d_panel, d_ptx)
        return None
    try:
        ptx_rec = manifest.verify(d_ptx, required=["panel_taxonomy.tsv"], what="panel taxonomy")
        panel_rec = manifest.verify(d_panel, name="provenance.json", what="panel")
    except (manifest.ManifestError, OSError, ValueError) as exc:
        log.warning("full-pipeline: not reusing %s (seal verification failed: %s)", d_ptx, exc)
        return None
    if ptx_rec.get("step") != "panel-taxonomy":
        log.warning("full-pipeline: not reusing %s (manifest records step %r, expected 'panel-taxonomy')",
                    d_ptx, ptx_rec.get("step"))
        return None
    panel_id = panel_rec.get("panel_id")
    if not panel_id or ptx_rec.get("panel_id") != panel_id:
        log.warning("full-pipeline: not reusing %s (panel_id %r does not match current panel %r)",
                    d_ptx, ptx_rec.get("panel_id"), panel_id)
        return None
    rec_panel_path = ptx_rec.get("panel")
    if rec_panel_path and Path(rec_panel_path).resolve() != d_panel.resolve():
        log.warning("full-pipeline: not reusing %s (recorded panel path %s != %s)",
                    d_ptx, rec_panel_path, d_panel.resolve())
        return None
    return d_ptx / "panel_taxonomy.tsv"


def _run_stage1_preprocess(
    cfg: dict,
    d_pre: Path,
    samples_path: str | Path | None,
    input_dir: str | Path | None,
    top_log: Path,
    record_fn,
) -> None:
    if not _stage_active(cfg, "preprocess"):
        record_fn("1_preprocess", "preprocess", d_pre, "skipped")
        return
    pp = cfg["preprocess"]
    argv = ["preprocess", "--mode", cfg["mode"], "--domain", cfg["domain"],
            "-t", str(int(cfg["threads"])), "-o", str(d_pre)]
    if pp.get("host_index"):
        argv += ["--host-index", str(pp["host_index"])]
    rdir = cfg["assemble"]["references"].get("refs_dir")
    if rdir:
        argv += ["--refs", str(rdir)]
    sp_list = pp.get("organelle_species") or cfg["assemble"]["references"].get("organelle_species")
    if sp_list:
        from . import refs as refs_mod
        for sp in refs_mod.parse_organelle_species(sp_list):
            argv += ["--organelle-species", sp]
    org_idx = pp.get("organelle_index")
    if org_idx is None and not sp_list and cfg["domain"] == "human":
        if rdir:
            cand = Path(rdir) / "organelle" / "human_mitochondrion.fna"
            if cand.is_file() and cand.stat().st_size > 0:
                org_idx = cand
    if org_idx and str(org_idx).lower() not in ("none", "false"):
        argv += ["--organelle-index", str(org_idx)]
    if samples_path:
        argv += ["--samples", str(samples_path)]
    else:
        argv += ["--input-dir", str(input_dir)]
    rrna = pp.get("rrna") or cfg["assemble"]["references"].get("rrna")
    if not rrna:
        rdir = cfg["assemble"]["references"].get("refs_dir")
        if rdir:
            from .config import DOMAIN_RRNA_PREFERENCE
            for rel in DOMAIN_RRNA_PREFERENCE.get(cfg["domain"], ("rrna/plant_rrna.fasta",)):
                cand_r = Path(rdir) / rel
                if cand_r.is_file():
                    rrna = cand_r
                    break
    if rrna:
        argv += ["--rrna", str(rrna)]
    if pp.get("skip_fastp"):
        argv.append("--skip-fastp")
    if pp.get("skip_bbduk"):
        argv.append("--skip-bbduk")
    if pp.get("skip_sortmerna"):
        argv.append("--skip-sortmerna")
    if not pp.get("low_complexity_filter", True):
        argv.append("--no-low-complexity-filter")
    if int(pp.get("complexity_threshold", 30)) != 30:
        argv += ["--complexity-threshold", str(int(pp["complexity_threshold"]))]
    if not pp.get("trim_poly_g", True):
        argv.append("--no-trim-poly-g")
    if pp.get("bowtie2_mode"):
        argv.append(f"--bowtie2-mode={pp['bowtie2_mode']}")
    if pp.get("fastp_args"):
        argv.append(f"--fastp-args={pp['fastp_args']}")
    if pp.get("bbduk_args"):
        argv.append(f"--bbduk-args={pp['bbduk_args']}")
    if pp.get("star_args"):
        argv.append(f"--star-args={pp['star_args']}")
    if pp.get("keep_work"):
        argv.append("--keep-work")
    _run_cli(argv, top_log)
    record_fn("1_preprocess", "preprocess", d_pre, "completed")


def _stage2_input_flags(
    cfg: dict,
    clean_sheet: Path,
    samples_path: str | Path | None,
    input_dir: str | Path | None,
) -> list[str]:
    if clean_sheet.exists() and _stage_active(cfg, "preprocess"):
        return ["--samples", str(clean_sheet)]
    if samples_path:
        return ["--samples", str(samples_path)]
    if input_dir:
        return ["--input-dir", str(input_dir)]
    if clean_sheet.exists():
        return ["--samples", str(clean_sheet)]
    return []


def _run_stage2_classify(
    cfg: dict,
    outdir: Path,
    d_cls: Path,
    clean_sheet: Path,
    samples_path: str | Path | None,
    input_dir: str | Path | None,
    top_log: Path,
    record_fn,
) -> dict | None:
    cl = cfg["classify"]
    is_auto = isinstance(cl.get("min_hitlen"), str) and cl["min_hitlen"].strip().lower() == "auto"
    fixed_sc = None if cl.get("min_score") is None else int(cl["min_score"])
    t_pct = float(cl.get("target_pct", 1.0))
    t_fdr = float(cl.get("target_fdr_pct", 1.0))

    if is_auto and cl.get("control_summary"):
        cal = control.resolve_auto_thresholds(
            cl["control_summary"],
            target_pct=t_pct,
            target_fdr_pct=t_fdr,
            fixed_min_score=fixed_sc,
        )
        control.log_calibration(cal, label="full-pipeline")
        cl["min_hitlen"] = cal["min_hitlen"]
        cl["min_score"] = cal["min_score"]
        if not _stage_active(cfg, "classify"):
            record_fn("2_classify", "classify-reads", d_cls, "skipped")
            return cal
        in_flags = _stage2_input_flags(cfg, clean_sheet, samples_path, input_dir)
        argv = [
            "classify-reads", "--centrifuger-db", str(cl["centrifuger_db"]),
            "-k", str(cl["max_assignments"]), "--hitk-factor", str(cl["hitk_factor"]),
            "--min-score", str(cl["min_score"]), "--min-hitlen", str(cl["min_hitlen"]),
            "-t", str(int(cfg["threads"])), "-o", str(d_cls), *in_flags,
        ]
        _run_cli(argv, top_log)
        record_fn("2_classify", "classify-reads", d_cls, "completed")
        return cal

    if not _stage_active(cfg, "classify"):
        record_fn("2_classify", "classify-reads", d_cls, "skipped")
        if is_auto and (_stage_active(cfg, "assemble") or _stage_active(cfg, "panel")):
            cal = control.resolve_auto_thresholds(
                outdir / "02_control_summary",
                target_pct=t_pct,
                target_fdr_pct=t_fdr,
                fixed_min_score=fixed_sc,
            )
            control.log_calibration(cal, label="full-pipeline")
            cl["min_hitlen"] = cal["min_hitlen"]
            cl["min_score"] = cal["min_score"]
            return cal
        return None

    in_flags = _stage2_input_flags(cfg, clean_sheet, samples_path, input_dir)
    init_sc = 0 if cl.get("min_score") is None else int(cl["min_score"])
    init_hl = 25 if is_auto else int(cl["min_hitlen"])
    argv = [
        "classify-reads", "--centrifuger-db", str(cl["centrifuger_db"]),
        "-k", str(cl["max_assignments"]), "--hitk-factor", str(cl["hitk_factor"]),
        "--min-score", str(init_sc), "--min-hitlen", str(init_hl),
        "-t", str(int(cfg["threads"])), "-o", str(d_cls), *in_flags,
    ]
    _run_cli(argv, top_log)
    record_fn("2_classify", "classify-reads", d_cls, "completed")

    if not is_auto:
        cl["min_score"] = init_sc
        return None

    d_ctrl_reads = outdir / "02_control_reads"
    d_ctrl_cls = outdir / "02_control_classify"
    d_ctrl_sum = outdir / "02_control_summary"
    n_sub = parse_subsample(cl.get("control_reads", 50000))
    n_arg = "all" if n_sub is None else str(n_sub)
    _run_cli([
        "control-reads", *in_flags,
        "--n-reads", n_arg,
        "--seed", str(int(cfg["seed"])),
        "-o", str(d_ctrl_reads),
    ], top_log)
    record_fn("2_classify", "control-reads", d_ctrl_reads, "completed")

    _run_cli([
        "classify-reads",
        "--samples", str(d_ctrl_reads / "control_samples.tsv"),
        "--centrifuger-db", str(cl["centrifuger_db"]),
        "-k", str(cl["max_assignments"]),
        "--hitk-factor", str(cl["hitk_factor"]),
        "--min-score", str(init_sc),
        "--min-hitlen", "25",
        "-t", str(int(cfg["threads"])),
        "-o", str(d_ctrl_cls),
    ], top_log)
    record_fn("2_classify", "control-classify", d_ctrl_cls, "completed")

    scores = sorted(set(control.SCORE_GRID) | ({fixed_sc} if fixed_sc is not None else set()))
    _run_cli([
        "control-summary",
        "--control-reports", str(d_ctrl_cls / "reports.tsv"),
        "--real-reports", str(d_cls / "reports.tsv"),
        "--min-score-grid", ",".join(map(str, scores)),
        "--min-hitlen-grid", ",".join(map(str, control.HITLEN_AUTO_GRID)),
        "--target-pct", str(t_pct),
        "--target-fdr-pct", str(t_fdr),
        "-t", str(int(cfg["threads"])),
        "-o", str(d_ctrl_sum),
    ], top_log)

    cal = control.resolve_auto_thresholds(
        d_ctrl_sum,
        target_pct=t_pct,
        target_fdr_pct=t_fdr,
        fixed_min_score=fixed_sc,
    )
    control.log_calibration(cal, label="full-pipeline")
    cl["min_hitlen"] = cal["min_hitlen"]
    cl["min_score"] = cal["min_score"]
    from . import classify_reads
    classify_reads.recompute_classify_summary(
        d_cls,
        min_score=cal["min_score"],
        min_hitlen=cal["min_hitlen"],
        threshold_calibration=cal,
    )
    record_fn("2_classify", "control-summary", d_ctrl_sum, "completed")
    return cal


def _run_stage3_assemble(
    cfg: dict,
    d_run: Path,
    active_samples: Path | None,
    input_dir: str | Path | None,
    top_log: Path,
    record_fn,
) -> None:
    if not _stage_active(cfg, "assemble"):
        record_fn("3_assemble", "run", d_run, "skipped")
        return
    mode = cfg["mode"]
    ac = cfg["assemble"]
    cl = cfg["classify"]
    refs = ac["references"]
    sub = ac["subsample"] if ac["subsample"] is not None else ("all" if mode == "dna" else "1000000")
    min_len = ac["min_contig_len"] if ac["min_contig_len"] is not None else (300 if mode == "dna" else 200)
    argv = ["run", "--mode", mode, "--domain", cfg["domain"], "--subsample", str(sub),
            "--min-contig-len", str(min_len), "--seed", str(int(cfg["seed"])),
            "--memory", str(cfg["memory_gb"]), "-t", str(int(cfg["threads"])),
            "--min-score", str(cl["min_score"]), "--min-hitlen", str(cl["min_hitlen"]),
            "-o", str(d_run)]
    if active_samples and active_samples.exists():
        argv += ["--samples", str(active_samples)]
    elif input_dir:
        argv += ["--input-dir", str(input_dir)]
    else:
        raise ValueError("Stage 3 (assemble) found no classified samplesheet and no --input-dir")
    if ac.get("assembler") and ac["assembler"] != "auto":
        argv += ["--assembler", str(ac["assembler"])]
    if ac.get("large_pool_reads") is not None and int(ac["large_pool_reads"]) != 50_000_000:
        argv += ["--large-pool-reads", str(int(ac["large_pool_reads"]))]
    if ac.get("blast_task") and str(ac["blast_task"]) != "auto":
        argv += ["--blast-task", str(ac["blast_task"])]
    from . import assemble as asm
    mh_opts = asm.megahit_options(ac)
    if mh_opts.get("preset"):
        argv += ["--megahit-preset", str(mh_opts["preset"])]
    if mh_opts.get("k_list"):
        argv += ["--megahit-k-list", str(mh_opts["k_list"])]
    if mh_opts.get("min_count") is not None:
        argv += ["--megahit-min-count", str(mh_opts["min_count"])]
    if ac.get("keep_work"):
        argv.append("--keep-work")
    if refs.get("refs_dir"):
        argv += ["--refs", str(refs["refs_dir"])]
    for h in refs.get("host") or []:
        if isinstance(h, dict):
            argv += ["--host", f"{h['name']}={h['fasta']}"]
        else:
            argv += ["--host", str(h)]
    for key, flag in (
        ("rrna", "--rrna"), ("virus", "--virus"), ("viroid", "--viroid"),
        ("extra_virus_fasta", "--extra-virus-fasta"), ("virus_protein", "--virus-protein"),
        ("protein", "--protein"), ("protein_taxonomy", "--protein-taxonomy"),
        ("microbial_organelle", "--microbial-organelle"),
        ("its_fasta", "--its-fasta"), ("euk_markers", "--euk-markers"),
        ("host_proteome", "--host-proteome"),
        ("kraken2_db", "--kraken2-db"),
    ):
        if refs.get(key):
            argv += [flag, str(refs[key])]
    from .config import extra_protein_dbs, organelle_fastas
    for ofa in organelle_fastas(refs):
        argv += ["--organelle", str(ofa)]
    for ep in extra_protein_dbs(refs):
        argv += ["--extra-protein", str(ep)]
    sp_stage3 = refs.get("organelle_species") or cfg["preprocess"].get("organelle_species")
    if sp_stage3:
        from . import refs as refs_mod
        for sp in refs_mod.parse_organelle_species(sp_stage3):
            argv += ["--organelle-species", sp]
    inherit_index = refs.get("centrifuger_db") is None
    cfr_dbs = centrifuger_dbs(cl if inherit_index else refs)
    for db in cfr_dbs:
        argv += ["--centrifuger-db", db]
    taxonomy = refs.get("centrifuger_taxonomy")
    if cfr_dbs and (not taxonomy or inherit_index):
        nodes, names = _resolve_taxonomy_nodes_names(cfg)
        if not nodes or not names:
            raise ValueError("contig Centrifuger indexes require taxonomy files "
                             "(set classify.nodes/names or assemble.references.centrifuger_taxonomy)")
        taxonomy = {"nodes": nodes, "names": names}
    if taxonomy:
        if isinstance(taxonomy, dict):
            nodes, names = centrifuger_taxonomy_files(taxonomy)
            argv += ["--centrifuger-taxonomy-files", str(nodes), str(names)]
        else:
            argv += ["--centrifuger-taxonomy", str(taxonomy)]
    if ac.get("protein_ox_taxonomy"):
        argv.append("--protein-ox-taxonomy")
    if ac.get("protein_min_cover"):
        argv += ["--protein-min-cover", str(float(ac["protein_min_cover"]))]
    if ac.get("tblastx"):
        argv.append("--tblastx")
    if cfr_dbs:
        argv += ["--centrifuger-min-hitlen", str(ac["centrifuger_min_hitlen"]),
                 "--centrifuger-min-score", str(ac["centrifuger_min_score"]),
                 "--centrifuger-hitk-factor", str(ac["centrifuger_hitk_factor"])]
    _run_cli(argv, top_log)
    record_fn("3_assemble", "run", d_run, "completed")


def _run_stage4_panel(
    cfg: dict,
    outdir: Path,
    d_run: Path,
    d_panel: Path,
    d_quant: Path,
    d_ptx: Path,
    active_reports: Path | None,
    top_log: Path,
    record_fn,
) -> None:
    if not _stage_active(cfg, "panel"):
        record_fn("4_panel", "panel", d_panel, "skipped")
        return
    pc = cfg["panel"]
    cl = cfg["classify"]
    refs = cfg["assemble"]["references"]
    threads = int(cfg["threads"])
    seed = int(cfg["seed"])
    nodes, names = _resolve_taxonomy_nodes_names(cfg)
    if not active_reports or not active_reports.exists():
        raise ValueError("Stage 4 (panel) requires per-read classifier reports (from Stage 2 or --reports/--samples)")

    pb_argv = ["panel-build", "--run", str(d_run), "--categories", str(pc["categories"]),
               "--same-identity", str(pc["same_identity"]), "-t", str(threads), "-o", str(d_panel)]
    if pc.get("run_contig_bin"):
        d_cbin = outdir / "04_contig_bins"
        _run_cli(["contig-bin", "--run", str(d_run), "-o", str(d_cbin)], top_log)
        record_fn("4_panel", "contig-bin", d_cbin, "completed")
        pb_argv += ["--contig-bins", str(d_cbin / "contig_bins.tsv")]
    if refs.get("refs_dir"):
        pb_argv += ["--refs", str(refs["refs_dir"])]
    for key, flag in (("virus", "--virus"), ("viroid", "--viroid"), ("rrna", "--rrna")):
        if refs.get(key):
            pb_argv += [flag, str(refs[key])]
    hosts = refs.get("host") or []
    for h in hosts:
        if isinstance(h, dict):
            pb_argv += ["--host", f"{h['name']}={h['fasta']}"]
        else:
            pb_argv += ["--host", str(h)]
    if not hosts and cfg["domain"] == "environment":
        pb_argv.append("--no-host-decoy")
    _run_cli(pb_argv, top_log)
    record_fn("4_panel", "panel-build", d_panel, "completed")

    pq_argv = ["panel-quant", "--panel", str(d_panel),
               "--input-dir", str(d_run / "unclassified_reads"),
               "--reads-scope", "unclassified",
               "--ambiguous", "em", "--imputations", str(pc["imputations"]),
               "--seed", str(seed),
               "-k", str(pc["max_alignments"]), f"--preset={pc['preset']}",
               "-t", str(threads), "-o", str(d_quant)]
    _run_cli(pq_argv, top_log)
    record_fn("4_panel", "panel-quant", d_quant, "completed")

    ptx_tsv: Path | None = None
    if pc.get("run_panel_taxonomy") and cl.get("centrifuger_db"):
        ptx_argv = ["panel-taxonomy", "--panel", str(d_panel),
                    "--centrifuger-db", str(cl["centrifuger_db"]),
                    "--nodes", str(nodes), "--names", str(names),
                    "--min-score", str(cl["min_score"]), "--min-hitlen", str(cl["min_hitlen"]),
                    "--min-support", str(pc["panel_taxonomy_min_support"]),
                    "--min-classified", str(pc["panel_taxonomy_min_classified"]),
                    "--min-cover", str(pc.get("panel_taxonomy_min_cover", 0.0)),
                    "-k", str(cl["max_assignments"]), "--hitk-factor", str(cl["hitk_factor"]),
                    "-t", str(threads), "-o", str(d_ptx)]
        if int(pc.get("taxonomy_window_bp", 0)) > 0:
            ptx_argv += ["--window-bp", str(int(pc["taxonomy_window_bp"]))]
            if int(pc.get("taxonomy_window_step", 0)) > 0:
                ptx_argv += ["--window-step", str(int(pc["taxonomy_window_step"]))]
        _run_cli(ptx_argv, top_log)
        ptx_tsv = d_ptx / "panel_taxonomy.tsv"
        record_fn("4_panel", "panel-taxonomy", d_ptx, "completed")
    elif pc.get("run_panel_taxonomy"):
        ptx_tsv = _reusable_panel_taxonomy(d_ptx, d_panel)

    for rank in pc["ranks"]:
        d_lca = outdir / f"04_taxa_{rank}_lca"
        d_em = outdir / f"04_taxa_{rank}_em"
        base = ["taxa-table", "--reports", str(active_reports), "--per-read",
                "--nodes", str(nodes), "--names", str(names),
                "--taxonomy-name", str(cl["taxonomy_name"]),
                "--min-score", str(cl["min_score"]), "--min-hitlen", str(cl["min_hitlen"]),
                "--rank", rank]
        if pc.get("drop_lineage"):
            base += ["--drop-lineage", str(pc["drop_lineage"])]

        _run_cli([*base, "--assign", "lca", "-o", str(d_lca)], top_log)
        record_fn("4_panel", f"taxa-table-{rank}-lca", d_lca, "completed")

        em_argv = [*base, "--assign", "em", "--imputations", str(pc["imputations"]),
                   "--seed", str(seed), "--merge-panel", str(d_quant / "counts.tsv")]
        if pc.get("merge_mode", "posthoc") != "posthoc":
            em_argv += ["--merge-mode", str(pc["merge_mode"])]
        if ptx_tsv is not None:
            em_argv += ["--panel-taxonomy", str(ptx_tsv)]
        em_argv += ["-o", str(d_em)]
        _run_cli(em_argv, top_log)
        record_fn("4_panel", f"taxa-table-{rank}-em", d_em, "completed")


def _run_stage5_stats(cfg: dict, outdir: Path, top_log: Path, record_fn) -> None:
    if not _stage_active(cfg, "stats"):
        record_fn("5_stats", "stats", outdir, "skipped")
        return
    st = cfg["stats"]
    pc = cfg["panel"]
    threads = int(cfg["threads"])
    imp = int(pc["imputations"])
    da_threads = int(st["da_threads"]) if st.get("da_threads") else max(1, min(threads, max(imp, 1)))

    blas_vars = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
    saved_blas = {k: os.environ.get(k) for k in blas_vars}
    for k in blas_vars:
        os.environ[k] = "1"
    try:
        for rank in pc["ranks"]:
            d_lca = outdir / f"04_taxa_{rank}_lca"
            d_em = outdir / f"04_taxa_{rank}_em"
            d_merged = d_em / "merged"
            d_unc = outdir / f"05_taxa_{rank}_unc"
            d_bleed = outdir / f"05_bleed_{rank}"
            d_bleed_m = outdir / f"05_bleed_{rank}_merged"
            d_det = outdir / f"05_detection_{rank}"
            d_da = outdir / f"05_da_{rank}_em_sz"
            d_rob = outdir / f"05_rob_{rank}"

            unc_argv = ["taxa-uncertainty", "--taxa-table", str(d_merged),
                        "--bootstraps", str(st["bootstraps"]),
                        "--realizations", str(imp), "-t", str(threads), "-o", str(d_unc)]
            _run_cli(unc_argv, top_log)
            record_fn("5_stats", f"taxa-uncertainty-{rank}", d_unc, "completed")

            for tag, cnts, bdir in (
                (f"bleed-floor-{rank}", d_em / "counts.tsv", d_bleed),
                (f"bleed-floor-{rank}-merged", d_merged / "counts.tsv", d_bleed_m),
            ):
                b_argv = ["bleed-floor", "--counts", str(cnts),
                          "--metadata", str(st["metadata"]), "--group", str(st["group"]),
                          "-o", str(bdir)]
                if st.get("lane"):
                    b_argv += ["--lane", str(st["lane"])]
                _run_cli(b_argv, top_log)
                record_fn("5_stats", tag, bdir, "completed")

            det_argv = ["detection", "--em", str(d_merged), "--metadata", str(st["metadata"]),
                        "--group", str(st["group"]), "--bleed-floor", str(d_bleed_m), "-o", str(d_det)]
            if d_lca.exists():
                det_argv += ["--lca", str(d_lca)]
            _run_cli(det_argv, top_log)
            record_fn("5_stats", f"detection-{rank}", d_det, "completed")

            da_argv = ["da", "--counts", str(d_merged / "counts.tsv"),
                       "--features", str(d_merged / "features.tsv"),
                       "--metadata", str(st["metadata"]), "--group", str(st["group"]),
                       "--p-adjust", str(st["p_adjust"]), "-t", str(da_threads), "-o", str(d_da)]
            if st.get("formula"):
                da_argv += ["--formula", str(st["formula"])]
            if st.get("reference_level"):
                da_argv += ["--reference-level", str(st["reference_level"])]
            if st.get("rand_formula"):
                da_argv += ["--rand-formula", str(st["rand_formula"])]
            if st.get("struc_zero"):
                da_argv.append("--struc-zero")
            if st.get("neg_lb"):
                da_argv.append("--neg-lb")
            if imp > 0:
                da_argv.append("--imputations")
            if st.get("rscript"):
                da_argv += ["--rscript", str(st["rscript"])]
            _run_cli(da_argv, top_log)
            record_fn("5_stats", f"da-{rank}", d_da, "completed")

            if not st.get("skip_robustness"):
                rob_argv = ["da-robustness", "--taxa-uncertainty", str(d_unc),
                            "--metadata", str(st["metadata"]), "--group", str(st["group"]),
                            "--p-adjust", str(st["p_adjust"]),
                            "--bootstrap-fits", str(st["bootstrap_fits"]),
                            "--realization-fits", str(imp),
                            "-t", str(da_threads), "-o", str(d_rob)]
                if st.get("formula"):
                    rob_argv += ["--formula", str(st["formula"])]
                if st.get("reference_level"):
                    rob_argv += ["--reference-level", str(st["reference_level"])]
                if st.get("rand_formula"):
                    rob_argv += ["--rand-formula", str(st["rand_formula"])]
                if st.get("unit"):
                    rob_argv += ["--unit", str(st["unit"])]
                if st.get("struc_zero"):
                    rob_argv.append("--struc-zero")
                if st.get("rscript"):
                    rob_argv += ["--rscript", str(st["rscript"])]
                _run_cli(rob_argv, top_log)
                record_fn("5_stats", f"da-robustness-{rank}", d_rob, "completed")
    finally:
        for k, v in saved_blas.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


@logging_scope()
def run_full_pipeline(
    cfg: dict,
    samples_path: str | Path | None = None,
    input_dir: str | Path | None = None,
    reports_path: str | Path | None = None,
) -> Path:
    """Execute Stages `from_stage`..`to_stage` under `cfg['outdir']` and return `full_pipeline_summary.tsv`."""
    _validate_full_config(cfg, samples_path=samples_path, input_dir=input_dir, reports_path=reports_path)
    work_cfg = copy.deepcopy(cfg)

    outdir = Path(work_cfg["outdir"]).resolve()
    top_log = outdir / "logs" / "full_pipeline.log"
    setup_logging(top_log)
    log.info("Starting full-pipeline: %s to %s (%s, %s)", work_cfg["from_stage"],
             work_cfg["to_stage"], work_cfg["domain"], work_cfg["mode"])

    prev = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "full-pipeline")

    used_cfg_path = outdir / "config.full.used.yaml"
    with staged(used_cfg_path) as tmp:
        tmp.write_text(yaml.safe_dump(work_cfg, sort_keys=False))

    d_pre = outdir / "01_preprocess"
    d_cls = outdir / "02_classify"
    d_run = outdir / "03_run"
    d_panel = outdir / "04_panel"
    d_quant = outdir / "04_quant_em"
    d_ptx = outdir / "04_ptx"

    stage_records: list[dict] = []
    started = time.monotonic()

    def _record(stage: str, name: str, path: Path, status: str) -> None:
        nonlocal started
        now = time.monotonic()
        elapsed = round(now - started, 6) if status == "completed" else 0.0
        started = now
        stage_records.append({"stage": stage, "step": name, "outdir": str(path),
                              "status": status, "elapsed_seconds": elapsed})
        log.info("%s %s %s (%.3f s)", stage, name, status, elapsed)

    clean_sheet = d_pre / "samplesheet.clean.tsv"
    _run_stage1_preprocess(work_cfg, d_pre, samples_path, input_dir, top_log, _record)
    cal = _run_stage2_classify(work_cfg, outdir, d_cls, clean_sheet, samples_path, input_dir, top_log, _record)
    if cal is not None:
        work_cfg["threshold_calibration"] = cal
        with staged(used_cfg_path) as tmp:
            tmp.write_text(yaml.safe_dump(work_cfg, sort_keys=False))

    cls_sheet = d_cls / "samplesheet.classified.tsv"
    cls_reports = d_cls / "reports.tsv"
    active_samples = Path(samples_path) if samples_path else None
    if _stage_active(work_cfg, "classify") or (not (samples_path or input_dir) and _stage_active(work_cfg, "assemble")):
        active_samples = cls_sheet
    active_reports = Path(reports_path) if reports_path else None
    if active_reports is None and _stage_active(work_cfg, "panel"):
        if _stage_active(work_cfg, "classify") or not (samples_path or input_dir):
            active_reports = cls_reports
        else:
            if active_samples:
                manifest.verify_consumed([active_samples], "sample sheet")
                samples = read_samplesheet(active_samples)
            else:
                samples = detect_samples(input_dir)
            manifest.verify_consumed([f for s in samples for f in (s.r1, s.r2, s.classifier_output) if f], "sample inputs")
            active_reports = _write_reports_from_samples(samples, outdir / "work" / "reports.from_samples.tsv")

    _run_stage3_assemble(work_cfg, d_run, active_samples, input_dir, top_log, _record)
    _run_stage4_panel(work_cfg, outdir, d_run, d_panel, d_quant, d_ptx, active_reports, top_log, _record)
    _run_stage5_stats(work_cfg, outdir, top_log, _record)

    from .report import write_pipeline_report

    summary_tsv = outdir / "full_pipeline_summary.tsv"
    summary = pd.DataFrame(stage_records)
    with staged(summary_tsv) as tmp:
        summary.to_csv(tmp, sep="\t", index=False)

    keep = ["config.full.used.yaml", summary_tsv.name]
    keep.extend(write_pipeline_report(outdir, work_cfg, summary))
    manifest.remove_stale(outdir, prev, keep)
    seal_meta: dict = {
        "step": "full-pipeline",
        "mode": work_cfg["mode"],
        "domain": work_cfg["domain"],
        "from_stage": work_cfg["from_stage"],
        "to_stage": work_cfg["to_stage"],
        "ranks": work_cfg["panel"]["ranks"],
        **_engine_record(work_cfg),
    }
    if cal is not None:
        seal_meta["threshold_calibration"] = cal
    manifest.seal(outdir, keep, seal_meta)
    log.info("Finished full-pipeline: %s", outdir / "full_pipeline_report.html")
    return summary_tsv
