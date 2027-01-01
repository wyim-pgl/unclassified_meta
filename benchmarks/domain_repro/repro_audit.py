#!/usr/bin/env python3
"""Clean third-party reproducibility auditor for `unclassified-meta` outputs.

Verifies `MANIFEST.json` / `provenance.json` checksum seals across stages present,
inspects `config.full.used.yaml` and software / R `sessionInfo()` versions, checks
read-accounting `reconciliation.tsv` (when present), and enforces wording compliance
(rejects `"validated by"` and verifies `"Robust across ... complementary differential
abundance frameworks"` for `da-robustness` outputs).

Outputs `reproducibility_audit.tsv` and `reproducibility_report.md` and exits 0 if
all checks pass, or 1 if any check fails.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from decimal import Decimal, InvalidOperation
from pathlib import Path

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from unclassified_meta import full_pipeline, manifest, robustness  # noqa: E402
from unclassified_meta.io_utils import staged  # noqa: E402

FORBIDDEN_WORDING_RE = re.compile(r"\bvalidated\s+by\b", re.IGNORECASE)
PREFERRED_WORDING_RE = re.compile(
    r"robust\s+across\s+(?:one|two|three|four|\d+)\s+complementary\s+differential\s+abundance\s+frameworks",
    re.IGNORECASE,
)
TEXT_EXTENSIONS = frozenset({".md", ".tsv", ".txt", ".html"})
SKIP_DIR_NAMES = frozenset({"__pycache__", ".git", "work"})
AUDIT_OUTPUT_FILES = frozenset({"reproducibility_audit.tsv", "reproducibility_report.md"})
R_VERSION_RE = re.compile(r"R version ([0-9.]+)")
R_PKG_RE = re.compile(r"\b(ANCOMBC|ALDEx2|MicrobiomeStat|lme4|lmerTest|phyloseq|TreeSummarizedExperiment)_([0-9][0-9.\-]*)")


def _rel(path: Path, root: Path) -> str:
    """Return a clean relative path string when inside `root`, else `str(path)`."""
    try:
        r = path.resolve().relative_to(root.resolve())
        return "." if str(r) == "." else str(r)
    except ValueError:
        return str(path)


def _add_check(
    checks: list[dict],
    check_id: str,
    category: str,
    target: str,
    status: str,
    details: str,
) -> None:
    """Append one audit check record."""
    checks.append({
        "check_id": check_id,
        "category": category,
        "target": target,
        "status": status,
        "details": details,
    })


def _discover_sealed_dirs(root: Path) -> tuple[list[tuple[Path, str]], list[Path]]:
    """Walk `root` and return ([(folder, manifest_name)], [unsealed_marker_folders])."""
    sealed: list[tuple[Path, str]] = []
    unsealed_markers: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIR_NAMES and not d.startswith(".staging"))
        cur = Path(dirpath)
        has_manifest = False
        for mf_name in (manifest.NAME, "provenance.json"):
            if mf_name in filenames:
                sealed.append((cur, mf_name))
                has_manifest = True
        if manifest.MARKER in filenames and not has_manifest:
            unsealed_markers.append(cur)
    return sealed, unsealed_markers


def _check_manifests(root: Path, checks: list[dict]) -> dict[str, tuple[Path, dict]]:
    """Verify every MANIFEST.json and provenance.json under `root`, and flag incomplete markers."""
    sealed, unsealed = _discover_sealed_dirs(root)
    verified_records: dict[str, tuple[Path, dict]] = {}

    for bad_dir in unsealed:
        rel = _rel(bad_dir, root)
        _add_check(
            checks,
            f"manifest:incomplete:{rel}",
            "manifest",
            rel,
            "FAIL",
            f"incomplete generation marker ({manifest.MARKER}) without {manifest.NAME} or provenance.json",
        )

    if not sealed:
        _add_check(
            checks,
            "manifest:presence",
            "manifest",
            ".",
            "FAIL",
            f"no {manifest.NAME} or provenance.json found under {root}",
        )
        return verified_records

    for folder, mf_name in sealed:
        rel = _rel(folder, root)
        rel_mf = mf_name if rel == "." else f"{rel}/{mf_name}"
        try:
            rec = manifest.verify(folder, name=mf_name, what="stage outputs")
        except (manifest.ManifestError, OSError, ValueError) as exc:
            _add_check(checks, f"manifest:{rel_mf}", "manifest", rel_mf, "FAIL", str(exc))
            continue

        arts = rec.get("artifacts") or {}
        step = rec.get("step") or ("panel-build" if "panel_id" in rec else "unknown")
        # Extra panel-build index completeness check when index/ exists on disk
        if mf_name == "provenance.json" and "panel_id" in rec and (folder / "index").is_dir():
            on_disk = {f"index/{p.name}" for p in sorted((folder / "index").glob("panel.*bt2*"))}
            recorded = {k for k in arts if k.startswith("index/")}
            if on_disk != recorded:
                _add_check(
                    checks,
                    f"manifest:{rel_mf}",
                    "manifest",
                    rel_mf,
                    "FAIL",
                    f"panel index mismatch between disk ({len(on_disk)}) and provenance ({len(recorded)})",
                )
                continue

        verified_records[rel_mf] = (folder, rec)
        _add_check(
            checks,
            f"manifest:{rel_mf}",
            "manifest",
            rel_mf,
            "PASS",
            f"verified {len(arts)} artifact checksum(s); step={step}; sealed={rec.get('sealed', 'unknown')}",
        )

    # If full_pipeline_summary.tsv exists, verify completed stages have verified manifests
    fp_summary = root / "full_pipeline_summary.tsv"
    if fp_summary.is_file() or (root / "config.full.used.yaml").is_file():
        root_record = verified_records.get(manifest.NAME)
        if root_record is None or not {"full_pipeline_summary.tsv", "config.full.used.yaml"} <= set(root_record[1]["artifacts"]):
            _add_check(checks, "manifest:full_pipeline_summary", "manifest", "full_pipeline_summary.tsv", "FAIL",
                       "full-pipeline summary and configuration require a verified top-level MANIFEST.json")
            return verified_records
        try:
            df = robustness._read_tsv(fp_summary, str_cols=("stage", "step", "outdir", "status"))
        except Exception as exc:
            _add_check(checks, "manifest:full_pipeline_summary", "manifest", "full_pipeline_summary.tsv", "FAIL",
                       f"unreadable full_pipeline_summary.tsv: {exc}")
            return verified_records
        if not {"step", "outdir", "status"} <= set(df.columns):
            _add_check(checks, "manifest:full_pipeline_summary", "manifest", "full_pipeline_summary.tsv", "FAIL",
                       "missing required columns (step, outdir, status)")
            return verified_records
        sealed_dirs = {folder.resolve() for folder, _ in verified_records.values()}
        for _, row in df.iterrows():
            if str(row["status"]).strip() != "completed":
                continue
            raw_out = Path(str(row["outdir"]))
            cand = raw_out if raw_out.exists() and root.resolve() in (raw_out.resolve(), *raw_out.resolve().parents) else (root / raw_out.name)
            if not cand.is_dir():
                _add_check(
                    checks,
                    f"manifest:stage:{row['step']}",
                    "manifest",
                    str(row["step"]),
                    "FAIL",
                    f"completed stage '{row['step']}' output directory missing: {cand}",
                )
            elif cand.resolve() not in sealed_dirs:
                _add_check(
                    checks,
                    f"manifest:stage:{row['step']}",
                    "manifest",
                    _rel(cand, root),
                    "FAIL",
                    f"completed stage '{row['step']}' has no verified manifest in {_rel(cand, root)}",
                )
    return verified_records


def _check_config(root: Path, verified_records: dict[str, tuple[Path, dict]], checks: list[dict]) -> dict | None:
    """Inspect `config.full.used.yaml` (or `config.used.yaml`) and cross-check stage parameters."""
    full_cfg_path = root / "config.full.used.yaml"
    is_full = full_cfg_path.is_file() or (root / "full_pipeline_summary.tsv").is_file()
    loaded_cfg: dict | None = None

    if is_full:
        if not full_cfg_path.is_file():
            _add_check(checks, "config:full_used", "config", "config.full.used.yaml", "FAIL",
                       "full-pipeline output missing config.full.used.yaml")
            return None
        if manifest.NAME not in verified_records or "config.full.used.yaml" not in verified_records[manifest.NAME][1]["artifacts"]:
            return None  # reported by _check_manifests
        try:
            loaded_cfg = full_pipeline.load_full_config(full_cfg_path)
        except Exception as exc:
            _add_check(checks, "config:full_used", "config", "config.full.used.yaml", "FAIL",
                       f"invalid config.full.used.yaml: {exc}")
            return None

        st = loaded_cfg.get("stats", {})
        pc = loaded_cfg.get("panel", {})
        p_adj = str(st.get("p_adjust", ""))
        sz = bool(st.get("struc_zero", False))
        details = (
            f"mode={loaded_cfg['mode']}, domain={loaded_cfg['domain']}, "
            f"drop_lineage={pc.get('drop_lineage', '')!r}, imputations={pc.get('imputations')}, "
            f"p_adjust={p_adj}, struc_zero={sz}, neg_lb={st.get('neg_lb')}, seed={loaded_cfg.get('seed')}"
        )
        _add_check(checks, "config:full_used", "config", "config.full.used.yaml", "PASS", details)
        if p_adj != "BH":
            _add_check(checks, "config:p_adjust_default", "config", "config.full.used.yaml", "WARN",
                       f"stats.p_adjust is {p_adj!r} rather than standard BH")

        # Cross-check da-robustness manifest p_adjust if present
        for rel_mf, (_, rec) in verified_records.items():
            if rec.get("step") == "da-robustness":
                rob_p_adj = (rec.get("parameters") or {}).get("p_adjust")
                if rob_p_adj and str(rob_p_adj) != p_adj:
                    _add_check(
                        checks,
                        f"config:p_adjust_match:{rel_mf}",
                        "config",
                        rel_mf,
                        "FAIL",
                        f"da-robustness p_adjust ({rob_p_adj}) mismatches config.full.used.yaml ({p_adj})",
                    )
    else:
        run_cfg_path = root / "config.used.yaml"
        if run_cfg_path.is_file():
            try:
                raw = yaml.safe_load(run_cfg_path.read_text()) or {}
                _add_check(
                    checks,
                    "config:run_used",
                    "config",
                    "config.used.yaml",
                    "PASS",
                    f"mode={raw.get('mode')}, domain={raw.get('domain')}, subsample={raw.get('subsample')}",
                )
            except Exception as exc:
                _add_check(checks, "config:run_used", "config", "config.used.yaml", "FAIL",
                           f"unreadable config.used.yaml: {exc}")
        else:
            _add_check(checks, "config:used", "config", ".", "INFO",
                       "no config.full.used.yaml or config.used.yaml at target root (single-stage directory)")

    refs_used = root / "references.used.json"
    if not refs_used.is_file() and (root / "03_run" / "references.used.json").is_file():
        refs_used = root / "03_run" / "references.used.json"
    if refs_used.is_file():
        try:
            rdata = json.loads(refs_used.read_text())
            _add_check(
                checks,
                "config:references",
                "config",
                _rel(refs_used, root),
                "PASS",
                f"recorded reference metadata keys: {', '.join(sorted(rdata.keys()))}",
            )
        except Exception as exc:
            _add_check(checks, "config:references", "config", _rel(refs_used, root), "FAIL",
                       f"unreadable references.used.json: {exc}")

    return loaded_cfg


def _parse_session_info(path: Path) -> str:
    """Summarize R version and key DA packages from a `session_info.txt` file."""
    txt = path.read_text(errors="replace")
    r_m = R_VERSION_RE.search(txt)
    pkgs = sorted({f"{k} {v}" for k, v in R_PKG_RE.findall(txt)})
    parts = ([f"R {r_m.group(1)}"] if r_m else []) + pkgs
    return ", ".join(parts)


def _check_versions(root: Path, verified_records: dict[str, tuple[Path, dict]], checks: list[dict]) -> dict[str, str]:
    """Inspect software versions in manifests and R `session_info.txt` files."""
    collected: dict[str, str] = {}
    has_da_stage = False

    for rel_mf, (_, rec) in verified_records.items():
        step = rec.get("step") or ("panel-build" if "panel_id" in rec else "")
        if step in ("da", "da-robustness"):
            has_da_stage = True
        if isinstance(rec.get("versions"), dict) and rec["versions"]:
            for k, v in rec["versions"].items():
                collected[f"{rel_mf}:{k}"] = str(v)
        for key in ("version", "unclassified_meta_version"):
            if rec.get(key):
                collected[f"{rel_mf}:{key}"] = str(rec[key])
        if isinstance(rec.get("tools"), dict) and rec["tools"]:
            for k, v in rec["tools"].items():
                collected[f"{rel_mf}:tool.{k}"] = str(v)

    session_files: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIR_NAMES and not d.startswith(".staging"))
        if "session_info.txt" in filenames:
            session_files.append(Path(dirpath) / "session_info.txt")

    for sf in sorted(session_files):
        rel = _rel(sf, root)
        if sf.stat().st_size == 0:
            _add_check(checks, f"versions:session_info:{rel}", "versions", rel, "FAIL", "empty session_info.txt")
            continue
        summary = _parse_session_info(sf)
        if not summary:
            _add_check(checks, f"versions:session_info:{rel}", "versions", rel, "WARN",
                       "session_info.txt lacks recognizable R version or DA package versions")
        else:
            collected[f"session:{rel}"] = summary
            _add_check(checks, f"versions:session_info:{rel}", "versions", rel, "PASS", summary)

    if has_da_stage and not session_files and not any("versions:" in k or "R (" in k for k in collected):
        _add_check(checks, "versions:da_software", "versions", ".", "FAIL",
                   "DA stage present without R session_info.txt or manifest versions record")
    elif collected:
        _add_check(checks, "versions:summary", "versions", ".", "PASS",
                   f"captured {len(collected)} software/tool version record(s)")
    else:
        _add_check(checks, "versions:summary", "versions", ".", "INFO",
                   "no explicit software version fields emitted by stages present")
    return collected


def _check_reconciliations(root: Path, checks: list[dict]) -> None:
    """Find and validate all `reconciliation.tsv` files under `root`."""
    recon_files: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIR_NAMES and not d.startswith(".staging"))
        if "reconciliation.tsv" in filenames:
            recon_files.append(Path(dirpath) / "reconciliation.tsv")

    if not recon_files:
        _add_check(checks, "reconciliation:presence", "reconciliation", ".", "INFO",
                   "no reconciliation.tsv present in audited output")
        return

    for rf in sorted(recon_files):
        rel = _rel(rf, root)
        try:
            df = robustness._read_tsv(rf, str_cols=("sample", "reads_scope", "status", "reconstructed_total",
                                                    "total_input_reads", "difference"))
        except Exception as exc:
            _add_check(checks, f"reconciliation:{rel}", "reconciliation", rel, "FAIL",
                       f"unreadable reconciliation.tsv: {exc}")
            continue
        req = {"sample", "reads_scope", "status", "reconstructed_total", "total_input_reads", "difference"}
        if not req <= set(df.columns):
            _add_check(checks, f"reconciliation:{rel}", "reconciliation", rel, "FAIL",
                       f"missing required columns: {sorted(req - set(df.columns))}")
            continue
        if df.empty:
            _add_check(checks, f"reconciliation:{rel}", "reconciliation", rel, "FAIL",
                       "reconciliation.tsv has 0 sample rows")
            continue

        bad_rows = []
        na_rows = []
        for _, row in df.iterrows():
            sample = str(row["sample"])
            scope = str(row["reads_scope"]).strip()
            status = str(row["status"]).strip()
            if scope == "all" and status == "not_applicable (panel counted all reads)":
                na_rows.append(sample)
                continue
            if scope != "unclassified" or status != "ok":
                bad_rows.append(f"{sample}:scope={scope},status={status}")
                continue
            try:
                actual, expected, difference = (Decimal(str(row[key])) for key in
                                                ("reconstructed_total", "total_input_reads", "difference"))
                tolerance = Decimal("0.0001")  # taxa-table precision for fractional counts
                if not all(n.is_finite() for n in (actual, expected, difference)) or (
                    abs(actual - expected) > tolerance or abs(difference) > tolerance
                    or abs((actual - expected) - difference) > tolerance
                ):
                    bad_rows.append(f"{sample}:reconstructed={actual},expected={expected},diff={difference}")
            except InvalidOperation:
                bad_rows.append(f"{sample}:invalid read totals")

        if bad_rows:
            _add_check(checks, f"reconciliation:{rel}", "reconciliation", rel, "FAIL",
                       f"read-accounting failure in {len(bad_rows)} sample(s): {', '.join(bad_rows[:8])}")
        elif na_rows and len(na_rows) == len(df):
            _add_check(checks, f"reconciliation:{rel}", "reconciliation", rel, "INFO",
                       f"read reconciliation not applicable across {len(df)} sample(s) (scope != unclassified)")
        else:
            _add_check(checks, f"reconciliation:{rel}", "reconciliation", rel, "PASS",
                       f"{len(df) - len(na_rows)} sample(s) reconciled; {len(na_rows)} not applicable")


def _check_wording(root: Path, outdir: Path, checks: list[dict]) -> None:
    """Reject forbidden validation phrasing and verify preferred wording on `da-robustness` outputs."""
    forbidden_hits: list[str] = []
    robustness_dirs: set[Path] = set()
    preferred_dirs: set[Path] = set()
    out_resolved = outdir.resolve()

    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIR_NAMES and not d.startswith(".staging"))
        cur = Path(dirpath)
        for fn in sorted(filenames):
            fp = cur / fn
            if fp.resolve().parent == out_resolved and fn in AUDIT_OUTPUT_FILES:
                continue
            if fp.suffix.lower() not in TEXT_EXTENSIONS:
                continue
            if fn in ("robustness_report.md", "cross_method_concordance.tsv", "robustness_summary.tsv"):
                robustness_dirs.add(cur)

            try:
                with fp.open(errors="replace") as fh:
                    forbidden = False
                    for number, line in enumerate(fh, 1):
                        if not forbidden and FORBIDDEN_WORDING_RE.search(line):
                            forbidden_hits.append(f"{_rel(fp, root)}:{number}")
                            forbidden = True
                        if (fn in ("robustness_report.md", "cross_method_concordance.tsv")
                                and PREFERRED_WORDING_RE.search(line)):
                            preferred_dirs.add(cur)
            except OSError as exc:
                _add_check(checks, f"wording:read:{_rel(fp, root)}", "wording", _rel(fp, root), "FAIL", str(exc))

    if forbidden_hits:
        _add_check(
            checks,
            "wording:forbidden_phrase",
            "wording",
            ", ".join(forbidden_hits[:5]),
            "FAIL",
            f"forbidden validation phrasing found in {len(forbidden_hits)} file(s): {', '.join(forbidden_hits[:5])}",
        )
    else:
        _add_check(
            checks,
            "wording:forbidden_phrase",
            "wording",
            ".",
            "PASS",
            "no forbidden validation-claim phrasing detected in text/report outputs",
        )

    if robustness_dirs:
        for folder in sorted(robustness_dirs):
            ok = folder in preferred_dirs
            _add_check(checks, "wording:preferred_phrase", "wording", _rel(folder, root),
                       "PASS" if ok else "FAIL", "preferred complementary-framework wording verified" if ok else
                       "da-robustness outputs missing preferred complementary-framework wording")
    else:
        _add_check(
            checks,
            "wording:preferred_phrase",
            "wording",
            ".",
            "INFO",
            "no da-robustness outputs present (preferred robustness wording check not required)",
        )


def _render_report(
    target: Path,
    checks: list[dict],
    cfg: dict | None,
    versions: dict[str, str],
) -> str:
    """Render human-readable `reproducibility_report.md`."""
    df = pd.DataFrame(checks)
    n_pass = int((df["status"] == "PASS").sum())
    n_fail = int((df["status"] == "FAIL").sum())
    n_warn = int((df["status"] == "WARN").sum())
    n_info = int((df["status"] == "INFO").sum())
    overall = "PASS" if n_fail == 0 else "FAIL"

    lines = [
        "# Third-Party Reproducibility Audit Report",
        "",
        f"- **Target directory**: `{target}`",
        f"- **Overall status**: **{overall}**",
        f"- **Checks**: {n_pass} PASS, {n_fail} FAIL, {n_warn} WARN, {n_info} INFO",
        "",
    ]
    if cfg is not None:
        st = cfg.get("stats", {})
        pc = cfg.get("panel", {})
        lines += [
            "## Configuration Summary (`config.full.used.yaml`)",
            "",
            f"- `mode`: `{cfg.get('mode')}`",
            f"- `domain`: `{cfg.get('domain')}`",
            f"- `panel.drop_lineage`: `{pc.get('drop_lineage', '')}`",
            f"- `panel.imputations`: `{pc.get('imputations')}`",
            f"- `stats.p_adjust`: `{st.get('p_adjust')}`",
            f"- `stats.struc_zero`: `{st.get('struc_zero')}`",
            f"- `stats.neg_lb`: `{st.get('neg_lb')}`",
            f"- `seed`: `{cfg.get('seed')}`",
            "",
        ]
    if versions:
        lines += ["## Captured Software Versions", ""]
        for k in sorted(versions):
            lines.append(f"- `{k}`: {versions[k]}")
        lines.append("")

    lines += [
        "## Audit Check Ledger",
        "",
        "| check_id | category | target | status | details |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ]
    for c in checks:
        det = str(c["details"]).replace("|", "/")
        tgt = str(c["target"]).replace("|", "/")
        lines.append(f"| `{c['check_id']}` | {c['category']} | `{tgt}` | **{c['status']}** | {det} |")
    lines.append("")
    return "\n".join(lines)


def audit_directory(target: str | Path, outdir: str | Path | None = None) -> tuple[bool, Path, Path]:
    """Run all reproducibility checks on `target` and write `reproducibility_audit.tsv` + `reproducibility_report.md`."""
    target_path = Path(target).resolve()
    out_path = Path(outdir).resolve() if outdir else target_path
    out_path.mkdir(parents=True, exist_ok=True)

    checks: list[dict] = []
    cfg: dict | None = None
    versions: dict[str, str] = {}

    if not target_path.is_dir():
        _add_check(checks, "target:exists", "manifest", str(target_path), "FAIL",
                   f"target directory does not exist: {target_path}")
    else:
        verified_records = _check_manifests(target_path, checks)
        cfg = _check_config(target_path, verified_records, checks)
        versions = _check_versions(target_path, verified_records, checks)
        _check_reconciliations(target_path, checks)
        _check_wording(target_path, out_path, checks)

    audit_tsv = out_path / "reproducibility_audit.tsv"
    report_md = out_path / "reproducibility_report.md"

    df = pd.DataFrame(checks, columns=["check_id", "category", "target", "status", "details"])
    # The default writes next to the audited artifacts. Keep their producer seal intact.
    seal_name = "reproducibility_audit.manifest.json"
    manifest.invalidate(out_path, seal_name)
    with staged(audit_tsv) as tmp:
        df.to_csv(tmp, sep="\t", index=False)
    with staged(report_md) as tmp:
        tmp.write_text(_render_report(target_path, checks, cfg, versions))

    passed = not any(c["status"] == "FAIL" for c in checks)
    manifest.seal(out_path, [audit_tsv.name, report_md.name],
                  {"step": "reproducibility-audit", "target": str(target_path), "passed": passed}, name=seal_name)
    return passed, audit_tsv, report_md


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for `repro_audit.py`."""
    parser = argparse.ArgumentParser(
        description="Audit manifest seals, config/versions, read reconciliation, and wording compliance "
                    "for an unclassified-meta output directory.",
    )
    parser.add_argument("target", help="full-pipeline or individual stage output directory to audit")
    parser.add_argument("-o", "--outdir", help="directory for reproducibility_audit.tsv and reproducibility_report.md "
                                               "(default: <target>)")
    args = parser.parse_args(argv)
    passed, audit_tsv, report_md = audit_directory(args.target, args.outdir)
    print(f"repro_audit: {'PASS' if passed else 'FAIL'} -> {audit_tsv}, {report_md}")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
