"""Threshold-enforced per-read classification audit and filtered centrifuger-quant report generation.

Separates citable threshold-passing classifications (`hitLength >= min_hitlen` and `score >= min_score`)
from short/low-score chance hits (`0 < hitLength < min_hitlen` or `score < min_score`) and fallback-only
self-reference taxIDs (e.g. `12908`), links reversed-read control chance-hit calibration (`control-summary`),
and optionally writes threshold-filtered `centrifuger-quant --min-length --min-score --em-reads` kreports
so unfiltered `< min_hitlen` hits are never conflated with classified reads.
"""
from __future__ import annotations

import argparse
import gc
import logging
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

from . import control, manifest, native
from .extract import _centrifuge_block_ids, _fits_helper
from .io_utils import RepeatedIds, normalise_read_id, open_text, refuse_overlap, staged
from .runner import StepError

log = logging.getLogger("unclassified_meta")

_DEFAULT_BLOOM_BYTES = 1 << 26      # 64 MiB (536,870,912 bits) per worker
_DEFAULT_QUANT_JOBS = 6             # cap concurrent centrifuger-quant --em-reads subprocesses by default
_POOL_MAX_TASKS_PER_CHILD = 4


def add_arguments(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--reports", required=True,
                    help="TSV with columns sample, report (and optional cohort)")
    ap.add_argument("--min-hitlen", type=control.parse_min_hitlen_arg, default=25,
                    help="minimum hit length required to count a read as classified, or 'auto' with --control-summary "
                         "(default: 25)")
    ap.add_argument("--min-score", type=int, default=None,
                    help="minimum score required to count a read as classified "
                         "(default: 0, or auto-calibrated with --min-hitlen auto)")
    ap.add_argument("--auto-target-pct", type=float, default=1.0,
                    help="accepted control chance-hit rate in %% for --min-hitlen auto (default: 1.0)")
    ap.add_argument("--auto-target-fdr-pct", type=float, default=1.0,
                    help="accepted empirical read-level FDR upper bound in %% for --min-hitlen auto (default: 1.0)")
    ap.add_argument("--fallback-taxid", action="append", default=[],
                    help="fallback/placeholder taxID(s) tracked separately from named taxa (repeatable, e.g. 12908)")
    ap.add_argument("--control-summary", action="append", default=[], metavar="[COHORT=]DIR_OR_TSV",
                    help="control-summary folder or control_summary.tsv (repeatable; prefix COHORT= for cohort-specific)")
    ap.add_argument("--centrifuger-quant-bin", default=None,
                    help="optional centrifuger-quant binary; when set, writes threshold-filtered --em-reads .kreport files")
    ap.add_argument("--nodes", default=None, help="taxonomy nodes.dmp for --centrifuger-quant-bin")
    ap.add_argument("--names", default=None, help="taxonomy names.dmp for --centrifuger-quant-bin")
    ap.add_argument("--size-table", default=None, help="optional size table TSV for --centrifuger-quant-bin")
    ap.add_argument("--write-centrifuge-report", action="store_true",
                    help="with --centrifuger-quant-bin: also write threshold-filtered --output-format 0 .report.tsv")
    ap.add_argument("-t", "--threads", type=int, default=1, help="worker processes across samples (default: 1)")
    ap.add_argument("--quant-jobs", type=int, default=None,
                    help=f"maximum concurrent centrifuger-quant processes (default: min(threads, {_DEFAULT_QUANT_JOBS}))")
    ap.add_argument("-o", "--outdir", required=True, help="output folder")


_SAFE_TOKEN_RE = re.compile(r"^(?!\.+$)[A-Za-z0-9._-]+$")


def _validate_audit_token(value: str, kind: str, where: str | Path, *, forbid_all: bool = False) -> None:
    if not value or not _SAFE_TOKEN_RE.fullmatch(value):
        raise ValueError(
            f"{where}: invalid {kind} name {value!r} "
            "(use letters, digits, '.', '_' or '-' only, and not dots only)"
        )
    if forbid_all and value.upper() == "ALL":
        raise ValueError(f"{where}: {kind} name {value!r} is reserved for the overall summary row")


def parse_report_entries(reports_tsv: str | Path) -> list[dict]:
    sheet = Path(reports_tsv)
    manifest.verify_consumed([sheet], "report sheet")
    df = pd.read_csv(sheet, sep="\t", dtype=str, keep_default_na=False)
    if not {"sample", "report"} <= set(df.columns):
        raise ValueError(f"{sheet}: expected columns 'sample' and 'report'")
    has_cohort = "cohort" in df.columns
    entries: list[dict] = []
    seen_keys: set[tuple[str, str]] = set()
    for _, r in df.iterrows():
        sample = str(r["sample"]).strip()
        rep_raw = str(r["report"]).strip()
        cohort = str(r["cohort"]).strip() if has_cohort else ""
        if not sample and not rep_raw and not cohort:
            continue
        if not sample or not rep_raw:
            raise ValueError(f"{sheet}: row has empty sample or report ({sample!r}, {rep_raw!r})")
        _validate_audit_token(sample, "sample", sheet)
        if cohort:
            _validate_audit_token(cohort, "cohort", sheet, forbid_all=True)
        key = (cohort, sample)
        if key in seen_keys:
            raise ValueError(f"{sheet}: duplicate sample entry {sample!r} (cohort={cohort!r})")
        seen_keys.add(key)
        p = Path(rep_raw)
        p = p if p.is_absolute() else (sheet.parent / p)
        entries.append({"cohort": cohort, "sample": sample, "report": p})
    if not entries:
        raise ValueError(f"{sheet}: contains no sample report rows")
    if has_cohort and any(e["cohort"] for e in entries) and any(not e["cohort"] for e in entries):
        raise ValueError(f"{sheet}: cohort column cannot mix empty and non-empty cohort names")
    manifest.verify_consumed([e["report"] for e in entries], "per-read classifier reports")
    return entries


def _resolve_control_summary_paths(specs: list[str]) -> tuple[dict[str, pd.DataFrame], dict[str, Path], list[Path]]:
    """Parse `[COHORT=]DIR_OR_TSV` specs, verify manifests, and return ({cohort: df}, {cohort: tsv}, input_paths)."""
    tables: dict[str, pd.DataFrame] = {}
    paths_by_key: dict[str, Path] = {}
    inputs: list[Path] = []
    for raw in specs or []:
        if "=" in raw and not Path(raw).exists():
            cohort, _, target = raw.partition("=")
            cohort = cohort.strip()
            if cohort:
                _validate_audit_token(cohort, "cohort", raw, forbid_all=True)
        else:
            cohort, target = "", raw
        tsv = control.verify_control_summary_path(target)
        inputs.append(tsv)
        paths_by_key[cohort] = tsv
        tables[cohort] = pd.read_csv(tsv, sep="\t")
    return tables, paths_by_key, inputs


def _resolve_control_summaries(specs: list[str]) -> tuple[dict[str, pd.DataFrame], list[Path]]:
    """Parse `[COHORT=]DIR_OR_TSV` specs, verify manifests, and return ({cohort_or_default: df}, input_paths)."""
    tables, _, inputs = _resolve_control_summary_paths(specs)
    return tables, inputs


def _quant_one_sample(job: dict) -> list[str]:
    quant_cfg: dict | None = job.get("quant_cfg")
    if quant_cfg is None:
        return []
    cohort: str = job["cohort"]
    sample: str = job["sample"]
    cfr_path: Path = job["report"]
    min_hitlen: int = job["min_hitlen"]
    min_score: int = job["min_score"]

    rel_dir = f"kreports/{cohort}" if cohort else "kreports"
    kdir = Path(quant_cfg["outdir"]) / rel_dir
    kdir.mkdir(parents=True, exist_ok=True)
    tag = f"minlen{min_hitlen}_minscore{min_score}"
    base_cmd = [
        str(quant_cfg["bin"]),
        "--taxonomy-tree", str(quant_cfg["nodes"]),
        "--name-table", str(quant_cfg["names"]),
        "--min-length", str(min_hitlen),
        "--min-score", str(min_score),
        "-c", str(cfr_path),
    ]
    if quant_cfg.get("size_table"):
        base_cmd += ["--size-table", str(quant_cfg["size_table"])]
    targets = [(f"{rel_dir}/{sample}.{tag}.kreport", ["--output-format", "3", "--em-reads"])]
    if quant_cfg.get("write_centrifuge_report"):
        targets.append((f"{rel_dir}/{sample}.{tag}.report.tsv", []))
    written_rels: list[str] = []
    for rel_out, extra in targets:
        dst = Path(quant_cfg["outdir"]) / rel_out
        with staged(dst) as tmp, open(tmp, "w") as fo:
            proc = subprocess.run(base_cmd + extra, stdout=fo, stderr=subprocess.PIPE, text=True)
            if proc.returncode != 0:
                raise StepError(f"centrifuger-quant failed on {sample} (exit {proc.returncode}): {proc.stderr}")
        written_rels.append(rel_out)
    return written_rels


def _run_pool(fn, items: list, max_workers: int) -> list:
    """Run `fn` across `items` using `ProcessPoolExecutor` (never `multiprocessing.Pool`, which deadlocks if a
    worker is SIGKILLed), preserving deterministic input order."""
    if max_workers <= 1 or len(items) <= 1:
        return [fn(item) for item in items]
    pool_kwargs: dict = (
        {"max_tasks_per_child": _POOL_MAX_TASKS_PER_CHILD}
        if sys.version_info >= (3, 11)
        else {}
    )
    with ProcessPoolExecutor(max_workers=min(max_workers, len(items)), **pool_kwargs) as pool:
        futures = {pool.submit(fn, item): idx for idx, item in enumerate(items)}
        ordered: list = [None] * len(items)
        try:
            for fut in as_completed(futures):
                ordered[futures[fut]] = fut.result()
        except BaseException:
            for fut in futures:
                fut.cancel()
            raise
        return ordered


def _native_audit(
    cfr_path: str | Path,
    min_score: int,
    min_hitlen: int,
    fallback_taxids: set[str],
) -> tuple[int, int, int, int, int, int, int, int, int, int, int] | None:
    """Audit one Centrifuge(r) per-read report with `um-fragments centrifuge-audit`, or None when not used."""
    if not all(isinstance(fb, str) and fb and fb == fb.strip() for fb in fallback_taxids):
        return None
    exe = native.find("um-fragments")
    if exe is None:
        return None
    with open_text(cfr_path) as fh:
        if not native.utf8_strict(fh):
            return None
    cmd = [str(exe), "centrifuge-audit", "--min-score", str(min_score), "--min-hitlen", str(min_hitlen)]
    for fb in sorted(fallback_taxids):
        cmd.extend(["--fallback-taxid", fb])
    cmd.extend(["--", str(cfr_path)])
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        native.raise_helper_error(exe, proc.returncode, proc.stderr, {
            "centrifuge-audit-columns": (
                ValueError,
                lambda line: f"{cfr_path}: expected >= 6 columns in Centrifuge(r) per-read output (line: {line[:80]!r})",
            ),
            "centrifuge-blocks": (
                ValueError,
                lambda rid: f"{cfr_path}: read {rid!r} occurs in separated blocks",
            ),
        })
    fields = proc.stdout.decode("utf-8").strip().split("\t")
    if len(fields) != 11:
        raise StepError(f"{exe} centrifuge-audit returned {len(fields)} fields, expected 11: {proc.stdout!r}")
    (
        total,
        unfiltered_any,
        no_hit,
        classified,
        named_classified,
        fallback_only,
        below_threshold,
        hl_lt25,
        hl_25_29,
        hl_ge30,
        unclassified,
    ) = map(int, fields)
    return (
        total,
        unfiltered_any,
        no_hit,
        classified,
        named_classified,
        fallback_only,
        below_threshold,
        hl_lt25,
        hl_25_29,
        hl_ge30,
        unclassified,
    )


def _audit_one_sample(job: dict) -> dict:
    cohort: str = job["cohort"]
    sample: str = job["sample"]
    cfr_path: Path = job["report"]
    min_hitlen: int = job["min_hitlen"]
    min_score: int = job["min_score"]
    fallback_taxids: set[str] = job["fallback_taxids"]
    quant_cfg: dict | None = job.get("quant_cfg")
    use_custom_bloom = "bloom_bytes" in job
    bloom_bytes: int = int(job.get("bloom_bytes") or _DEFAULT_BLOOM_BYTES)
    if bloom_bytes < 1 or bloom_bytes > (1 << 29) or (bloom_bytes & (bloom_bytes - 1)) != 0:
        raise ValueError(f"bloom_bytes must be a power of two in 1..{1 << 29}, got {bloom_bytes}")

    native_counts = (
        _native_audit(cfr_path, min_score, min_hitlen, fallback_taxids)
        if (not use_custom_bloom and _fits_helper(min_score, min_hitlen))
        else None
    )
    if native_counts is not None:
        (
            total,
            unfiltered_any,
            no_hit,
            classified,
            named_classified,
            fallback_only,
            below_threshold,
            hl_lt25,
            hl_25_29,
            hl_ge30,
            unclassified,
        ) = native_counts
    else:
        total = 0
        unfiltered_any = 0
        no_hit = 0
        classified = 0
        named_classified = 0
        fallback_only = 0
        below_threshold = 0
        hl_lt25 = 0
        hl_25_29 = 0
        hl_ge30 = 0

        seen = RepeatedIds(bloom_bytes)
        cur_rid: str | None = None
        has_any_hit = False
        passes = False
        has_named = False
        max_hl_at_score = -1

        def _flush() -> None:
            nonlocal total, unfiltered_any, no_hit, classified, named_classified, fallback_only, below_threshold
            nonlocal hl_lt25, hl_25_29, hl_ge30
            total += 1
            if has_any_hit:
                unfiltered_any += 1
            else:
                no_hit += 1
            if passes:
                classified += 1
                if has_named:
                    named_classified += 1
                else:
                    fallback_only += 1
            elif has_any_hit:
                below_threshold += 1
            if max_hl_at_score >= 0:
                if max_hl_at_score < 25:
                    hl_lt25 += 1
                elif max_hl_at_score < 30:
                    hl_25_29 += 1
                else:
                    hl_ge30 += 1

        with open_text(cfr_path) as fh:
            for line in fh:
                if not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if f[0] == "readID":
                    continue
                if len(f) < 6:
                    raise ValueError(f"{cfr_path}: expected >= 6 columns in Centrifuge(r) per-read output "
                                     f"(line: {line[:80]!r})")
                rid = normalise_read_id(f[0])
                if rid != cur_rid:
                    seen.add(rid)
                    if cur_rid is not None:
                        _flush()
                    cur_rid = rid
                    has_any_hit = False
                    passes = False
                    has_named = False
                    max_hl_at_score = -1
                taxid = f[2].strip()
                if f[1] != "unclassified" and taxid not in ("0", ""):
                    has_any_hit = True
                    sc = int(float(f[3]))
                    hl = int(float(f[5]))
                    if sc >= min_score:
                        if hl > max_hl_at_score:
                            max_hl_at_score = hl
                        if hl >= min_hitlen:
                            passes = True
                            if taxid not in fallback_taxids:
                                has_named = True
        if cur_rid is not None:
            _flush()
        rid = seen.first_repeat(_centrifuge_block_ids(cfr_path))
        if rid is not None:
            raise ValueError(f"{cfr_path}: read {rid!r} occurs in separated blocks")
        del seen
        gc.collect()

        unclassified = no_hit + below_threshold

    if classified + unclassified != total:
        raise RuntimeError(f"{sample}: read accounting mismatch ({classified} + {unclassified} != {total})")

    written_rels: list[str] = _quant_one_sample(job) if quant_cfg is not None else []

    pct = lambda x: round(100.0 * x / total, 4) if total else 0.0  # noqa: E731
    row: dict = {}
    if cohort:
        row["cohort"] = cohort
    row.update({
        "sample": sample,
        "min_hitlen": min_hitlen,
        "min_score": min_score,
        "total_reads": total,
        "classified_reads": classified,
        "classified_pct": pct(classified),
        "named_classified_reads": named_classified,
        "named_classified_pct": pct(named_classified),
        "fallback_only_reads": fallback_only,
        "fallback_only_pct": pct(fallback_only),
        "unclassified_reads": unclassified,
        "unclassified_pct": pct(unclassified),
        "no_hit_reads": no_hit,
        "no_hit_pct": pct(no_hit),
        "below_threshold_reads": below_threshold,
        "below_threshold_pct": pct(below_threshold),
        "hitlen_lt25_reads": hl_lt25,
        "hitlen_lt25_pct": pct(hl_lt25),
        "hitlen_25_29_reads": hl_25_29,
        "hitlen_25_29_pct": pct(hl_25_29),
        "hitlen_ge30_reads": hl_ge30,
        "hitlen_ge30_pct": pct(hl_ge30),
        "unfiltered_any_hit_reads": unfiltered_any,
        "unfiltered_any_hit_pct": pct(unfiltered_any),
    })
    return {"row": row, "artifacts": written_rels}


def _attach_control_columns(df: pd.DataFrame, ctrl_tables: dict[str, pd.DataFrame],
                            min_hitlen: int | str = 25, min_score: int | str = 0) -> pd.DataFrame:
    if not ctrl_tables:
        return df
    out = df.copy()
    chance_col, meets_col, rec_hl_col, rec_sc_col, beyond_col = [], [], [], [], []
    for _, r in out.iterrows():
        coh = str(r["cohort"]) if "cohort" in out.columns else ""
        cdf = ctrl_tables.get(coh)
        if cdf is None:
            cdf = ctrl_tables.get("")
        if cdf is None:
            chance_col.append(None)
            meets_col.append(None)
            rec_hl_col.append(None)
            rec_sc_col.append(None)
            beyond_col.append(None)
            continue
        row_hl = int(r["min_hitlen"]) if "min_hitlen" in out.columns else int(min_hitlen)
        row_sc = int(r["min_score"]) if "min_score" in out.columns else int(min_score)
        rec_rows = cdf[cdf["recommended"].astype(str).str.lower() == "true"] if "recommended" in cdf.columns else pd.DataFrame()
        rec_hl = int(rec_rows.iloc[0]["min_hitlen"]) if len(rec_rows) else None
        rec_sc = int(rec_rows.iloc[0]["min_score"]) if len(rec_rows) else None
        match = cdf[(cdf["min_hitlen"].astype(int) == row_hl) & (cdf["min_score"].astype(int) == row_sc)]
        if not len(match):
            raise ValueError(f"control_summary.tsv has no cell for (min_hitlen={row_hl}, min_score={row_sc})")
        c_pct = float(match.iloc[0]["control_classified_pct"])
        meets = str(match.iloc[0]["meets_target"]).lower() == "true"
        cls_pct = float(r["classified_pct"])
        beyond = round(max(0.0, 100.0 * (cls_pct - c_pct) / (100.0 - c_pct)), 4) if c_pct < 100.0 else 0.0
        chance_col.append(round(c_pct, 4))
        meets_col.append(meets)
        rec_hl_col.append(rec_hl)
        rec_sc_col.append(rec_sc)
        beyond_col.append(beyond)
    out["control_chance_hit_pct"] = chance_col
    out["control_meets_target"] = meets_col
    out["recommended_min_hitlen"] = rec_hl_col
    out["recommended_min_score"] = rec_sc_col
    out["beyond_chance_classified_pct"] = beyond_col
    return out


def _summarise_cohorts(df: pd.DataFrame, min_hitlen: int | str, min_score: int | str) -> pd.DataFrame:
    group_key = "cohort" if "cohort" in df.columns else None
    groups = list(df.groupby(group_key, sort=False)) if group_key else [("all", df)]
    if group_key and len(groups) > 1:
        groups.append(("ALL", df))
    rows = []
    sum_cols = [
        "total_reads", "classified_reads", "named_classified_reads", "fallback_only_reads",
        "unclassified_reads", "no_hit_reads", "below_threshold_reads",
        "hitlen_lt25_reads", "hitlen_25_29_reads", "hitlen_ge30_reads", "unfiltered_any_hit_reads",
    ]
    for label, g in groups:
        tot = int(g["total_reads"].sum())
        pct = lambda x: round(100.0 * x / tot, 4) if tot else 0.0  # noqa: E731
        sums = {c: int(g[c].sum()) for c in sum_cols}
        uniq_hl = g["min_hitlen"].unique().tolist() if "min_hitlen" in g.columns else [min_hitlen]
        uniq_sc = g["min_score"].unique().tolist() if "min_score" in g.columns else [min_score]
        g_hl: int | str = int(uniq_hl[0]) if len(uniq_hl) == 1 else "auto"
        g_sc: int | str = int(uniq_sc[0]) if len(uniq_sc) == 1 else "auto"
        rec = {
            "cohort": label,
            "n_samples": len(g),
            "min_hitlen": g_hl,
            "min_score": g_sc,
            "total_reads": tot,
            "classified_reads": sums["classified_reads"],
            "classified_pct": pct(sums["classified_reads"]),
            "named_classified_reads": sums["named_classified_reads"],
            "named_classified_pct": pct(sums["named_classified_reads"]),
            "fallback_only_reads": sums["fallback_only_reads"],
            "fallback_only_pct": pct(sums["fallback_only_reads"]),
            "unclassified_reads": sums["unclassified_reads"],
            "unclassified_pct": pct(sums["unclassified_reads"]),
            "no_hit_reads": sums["no_hit_reads"],
            "no_hit_pct": pct(sums["no_hit_reads"]),
            "below_threshold_reads": sums["below_threshold_reads"],
            "below_threshold_pct": pct(sums["below_threshold_reads"]),
            "hitlen_lt25_pct": pct(sums["hitlen_lt25_reads"]),
            "hitlen_25_29_pct": pct(sums["hitlen_25_29_reads"]),
            "hitlen_ge30_pct": pct(sums["hitlen_ge30_reads"]),
            "unfiltered_any_hit_pct": pct(sums["unfiltered_any_hit_reads"]),
        }
        if "control_chance_hit_pct" in g.columns and g["control_chance_hit_pct"].notna().all() and label != "ALL":
            c_pct = float(g["control_chance_hit_pct"].iloc[0])
            cls_pct = rec["classified_pct"]
            rec["control_chance_hit_pct"] = round(c_pct, 4)
            rec["control_meets_target"] = bool(g["control_meets_target"].iloc[0])
            rec["recommended_min_hitlen"] = g["recommended_min_hitlen"].iloc[0]
            rec["recommended_min_score"] = g["recommended_min_score"].iloc[0]
            rec["beyond_chance_classified_pct"] = (
                round(max(0.0, 100.0 * (cls_pct - c_pct) / (100.0 - c_pct)), 4) if c_pct < 100.0 else 0.0
            )
        rows.append(rec)
    return pd.DataFrame(rows)


def _render_audit_report(summary_df: pd.DataFrame, min_hitlen: int | str, min_score: int | str,
                         fallback_taxids: list[str], wrote_kreports: bool,
                         resolved_by_cohort: dict[str, dict] | None = None) -> str:
    fb_txt = ", ".join(fallback_taxids) if fallback_taxids else "none"
    if resolved_by_cohort:
        parts = [
            f"{k or 'default'}: --min-hitlen {v['min_hitlen']} --min-score {v['min_score']}"
            for k, v in resolved_by_cohort.items()
        ]
        thr_desc = f"`--min-hitlen auto` ({'; '.join(parts)})"
        krep_desc = "`--min-length <auto> --min-score <auto>`"
        rule_desc = "`hitLength >= min_hitlen` and `score >= min_score` (auto-calibrated per cohort)"
    else:
        thr_desc = f"`--min-hitlen {min_hitlen} --min-score {min_score}`"
        krep_desc = f"`--min-length {min_hitlen} --min-score {min_score}`"
        rule_desc = f"`hitLength >= {min_hitlen}` and `score >= {min_score}`"
    lines = [
        "# Threshold-Accounted Classification Audit",
        "",
        f"- **Active citation threshold**: {thr_desc}",
        f"- **Fallback / placeholder taxIDs tracked separately**: `{fb_txt}`",
        f"- **Threshold-filtered `.kreport` files written ({krep_desc})**: `{'yes' if wrote_kreports else 'no'}`",
        "",
        "## Reporting Rule (Do Not Cite Unfiltered Counts)",
        "- **Cite `classified_pct` (and `named_classified_pct` / `beyond_chance_classified_pct`)**: only reads meeting "
        f"{rule_desc} count as classified in `unclassified-meta`.",
        "- **Never cite `unfiltered_any_hit_pct` or unfiltered (`--min-length 0`) `centrifuger-quant` `.kreport` files**: "
        "those include short (`< min-hitlen`) chance k-mer collisions (`below_threshold_pct`) that `extract` / `run` / "
        "`taxa-table` return to the unclassified assembly pool.",
        "",
        "## Cohort Summary",
        "",
        "```tsv",
        summary_df.to_csv(sep="\t", index=False).rstrip("\n"),
        "```",
        "",
    ]
    return "\n".join(lines)


def run_classify_audit(
    reports_tsv: str | Path,
    outdir: str | Path,
    *,
    min_hitlen: int | str = 25,
    min_score: int | None = 0,
    fallback_taxids: list[str] | tuple[str, ...] = (),
    control_summaries: list[str] | tuple[str, ...] = (),
    centrifuger_quant_bin: str | Path | None = None,
    nodes: str | Path | None = None,
    names: str | Path | None = None,
    size_table: str | Path | None = None,
    write_centrifuge_report: bool = False,
    threads: int = 1,
    quant_jobs: int | None = None,
    auto_target_pct: float = 1.0,
    auto_target_fdr_pct: float = 1.0,
) -> Path:
    is_auto = isinstance(min_hitlen, str) and min_hitlen.strip().lower() == "auto"
    if is_auto:
        if min_score is not None and int(min_score) < 0:
            raise ValueError("--min-hitlen and --min-score must be 0 or larger")
        if not (0 <= auto_target_pct <= 100) or not (0 <= auto_target_fdr_pct <= 100):
            raise ValueError("--auto-target-pct and --auto-target-fdr-pct must lie between 0 and 100")
        eff_hitlen: int | str = "auto"
        eff_score: int | str = "auto" if min_score is None else int(min_score)
    else:
        eff_hitlen = int(min_hitlen)
        eff_score = 0 if min_score is None else int(min_score)
        if eff_hitlen < 0 or eff_score < 0:
            raise ValueError("--min-hitlen and --min-score must be 0 or larger")
    if threads < 1:
        raise ValueError("--threads must be at least 1")
    if quant_jobs is not None and quant_jobs < 1:
        raise ValueError("--quant-jobs must be at least 1")

    entries = parse_report_entries(reports_tsv)
    ctrl_tables, ctrl_paths, ctrl_inputs = _resolve_control_summary_paths(list(control_summaries))

    cal_by_key: dict[str, dict] | None = None
    if is_auto:
        if not ctrl_paths:
            raise ValueError("--min-hitlen auto requires --control-summary [COHORT=]DIR_OR_TSV")
        cal_by_key = {}
        for coh_key, tsv_p in ctrl_paths.items():
            cal = control.resolve_auto_thresholds(
                tsv_p,
                target_pct=auto_target_pct,
                target_fdr_pct=auto_target_fdr_pct,
                fixed_min_score=None if min_score is None else int(min_score),
            )
            cal_by_key[coh_key] = cal
            control.log_calibration(cal, label=coh_key)
        for e in entries:
            coh = e["cohort"]
            cal = cal_by_key.get(coh)
            if cal is None:
                cal = cal_by_key.get("")
            if cal is None:
                raise ValueError(
                    f"--min-hitlen auto: sample {e['sample']!r} (cohort={coh!r}) has no matching --control-summary "
                    f"(give --control-summary {coh}=DIR_OR_TSV or an unprefixed --control-summary DIR_OR_TSV)"
                )
            e["min_hitlen"] = cal["min_hitlen"]
            e["min_score"] = cal["min_score"]
    else:
        for e in entries:
            e["min_hitlen"] = int(eff_hitlen)
            e["min_score"] = int(eff_score)

    outdir = Path(outdir).resolve()
    quant_cfg: dict | None = None
    quant_inputs: list[Path] = []
    planned_kreports: list[Path] = []
    if centrifuger_quant_bin:
        if not (nodes and names):
            raise ValueError("--centrifuger-quant-bin requires --nodes and --names")
        qbin = Path(centrifuger_quant_bin)
        nodes_p, names_p = Path(nodes), Path(names)
        for label, fp in (("centrifuger-quant", qbin), ("nodes.dmp", nodes_p), ("names.dmp", names_p)):
            if not fp.is_file():
                raise FileNotFoundError(f"{label} not found: {fp}")
        quant_inputs.extend([nodes_p, names_p])
        size_p: Path | None = None
        if size_table:
            size_p = Path(size_table)
            if not size_p.is_file():
                raise FileNotFoundError(f"size table not found: {size_p}")
            quant_inputs.append(size_p)
        manifest.verify_consumed(quant_inputs, "centrifuger-quant taxonomy/size inputs")
        quant_cfg = {
            "bin": qbin,
            "nodes": nodes_p,
            "names": names_p,
            "size_table": size_p,
            "outdir": outdir,
            "write_centrifuge_report": write_centrifuge_report,
        }
        for e in entries:
            tag = f"minlen{e['min_hitlen']}_minscore{e['min_score']}"
            rel_dir = f"kreports/{e['cohort']}" if e["cohort"] else "kreports"
            planned_kreports.append(outdir / rel_dir / f"{e['sample']}.{tag}.kreport")
            if write_centrifuge_report:
                planned_kreports.append(outdir / rel_dir / f"{e['sample']}.{tag}.report.tsv")

    all_inputs = [Path(reports_tsv), *(e["report"] for e in entries), *ctrl_inputs, *quant_inputs]
    core_outs = [
        outdir / "classification_audit_by_sample.tsv",
        outdir / "classification_audit_summary.tsv",
        outdir / "AUDIT_REPORT.md",
        *planned_kreports,
    ]
    refuse_overlap(core_outs, all_inputs, "classify-audit")

    prev = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "classify-audit")

    fb_set = {str(x).strip() for x in fallback_taxids if str(x).strip()}
    scan_jobs = [{
        **e,
        "fallback_taxids": fb_set,
        "quant_cfg": None,
    } for e in entries]

    audit_results = _run_pool(_audit_one_sample, scan_jobs, min(threads, len(scan_jobs)))

    if quant_cfg is not None:
        eff_quant_cap = _DEFAULT_QUANT_JOBS if quant_jobs is None else quant_jobs
        quant_workers = min(threads, eff_quant_cap, len(entries))
        q_jobs = [{
            **e,
            "quant_cfg": quant_cfg,
        } for e in entries]
        artifacts_by_sample = _run_pool(_quant_one_sample, q_jobs, quant_workers)
        results = [
            {"row": ar["row"], "artifacts": arts}
            for ar, arts in zip(audit_results, artifacts_by_sample)
        ]
    else:
        results = audit_results

    sample_df = pd.DataFrame([r["row"] for r in results])
    sample_df = _attach_control_columns(sample_df, ctrl_tables, eff_hitlen, eff_score)
    summary_df = _summarise_cohorts(sample_df, eff_hitlen, eff_score)
    report_text = _render_audit_report(
        summary_df, eff_hitlen, eff_score, sorted(fb_set), wrote_kreports=bool(quant_cfg),
        resolved_by_cohort=cal_by_key,
    )

    by_sample_tsv = outdir / "classification_audit_by_sample.tsv"
    summary_tsv = outdir / "classification_audit_summary.tsv"
    report_md = outdir / "AUDIT_REPORT.md"

    with staged(by_sample_tsv) as tmp:
        sample_df.to_csv(tmp, sep="\t", index=False)
    with staged(summary_tsv) as tmp:
        summary_df.to_csv(tmp, sep="\t", index=False)
    with staged(report_md) as tmp:
        tmp.write_text(report_text)

    keep = [
        "classification_audit_by_sample.tsv",
        "classification_audit_summary.tsv",
        "AUDIT_REPORT.md",
        *(rel for r in results for rel in r["artifacts"]),
    ]
    manifest.remove_stale(outdir, prev, keep)
    seal_meta: dict = {
        "step": "classify-audit",
        "min_hitlen": eff_hitlen,
        "min_score": eff_score,
        "fallback_taxids": sorted(fb_set),
        "samples": len(sample_df),
        "kreports_filtered": bool(quant_cfg),
    }
    if cal_by_key is not None:
        uniq_hls = sorted({int(e["min_hitlen"]) for e in entries})
        uniq_scs = sorted({int(e["min_score"]) for e in entries})
        seal_meta["min_hitlen"] = uniq_hls[0] if len(uniq_hls) == 1 else "auto"
        seal_meta["min_score"] = uniq_scs[0] if len(uniq_scs) == 1 else "auto"
        seal_meta["threshold_mode"] = "auto"
        seal_meta["threshold_calibration"] = {k or "default": v for k, v in cal_by_key.items()}
    manifest.seal(outdir, keep, seal_meta)
    return summary_tsv
