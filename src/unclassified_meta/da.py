"""Thin wrapper around the ANCOM-BC2 R script (r/ancombc2.R)."""
from __future__ import annotations

import os
import re
import shutil
import json
import logging
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .io_utils import leading_comments
from .runner import StepError

log = logging.getLogger("unclassified_meta")
SCRIPT = Path(__file__).parent / "r" / "ancombc2.R"
_ORIG_SUBPROCESS_RUN = subprocess.run
_BATCH_LOCK = threading.Lock()
_BATCH_CACHE: dict[tuple[str, str], bool] = {}


def supports_batch(rscript: str, script: str | Path, sub_run=None) -> bool:
    """True when subprocess.run is not mocked and `script` accepts `--batch`."""
    fn = subprocess.run if sub_run is None else sub_run
    if fn is not _ORIG_SUBPROCESS_RUN or subprocess.run is not _ORIG_SUBPROCESS_RUN:
        return False
    script_str = str(script)
    key = (str(rscript), script_str)
    with _BATCH_LOCK:
        cached = _BATCH_CACHE.get(key)
    if cached is not None:
        return cached
    try:
        p = fn([rscript, script_str, "--supports-batch"], capture_output=True, text=True)
        ok = p.returncode == 0 and "BATCH_OK" in (p.stdout or "")
    except OSError:
        ok = False
    with _BATCH_LOCK:
        _BATCH_CACHE[key] = ok
    return ok


def read_batch_status(status_path: Path) -> dict[str, tuple[str, str]]:
    """Parse completed rows from `<manifest>.status.tsv`, tolerating a mid-batch worker crash."""
    outcomes: dict[str, tuple[str, str]] = {}
    if not status_path.is_file():
        return outcomes
    try:
        lines = status_path.read_text(encoding="utf-8", errors="replace").splitlines(keepends=True)
    except OSError:
        return outcomes
    if not lines:
        return outcomes
    header = lines[0].split("\t")
    if len(header) < 2 or header[0].strip() != "job_id" or header[1].strip() != "status":
        return outcomes
    for line in lines[1:]:
        if not line.endswith("\n"):
            continue
        parts = line.rstrip("\r\n").split("\t", 2)
        if len(parts) != 3 or parts[1] not in ("ok", "failed"):
            continue
        outcomes[parts[0]] = (parts[1], parts[2])
    return outcomes


def run_r_batch(rscript: str, script: str | Path, manifest_path: Path, rows: list[dict],
                sub_run=None) -> tuple[subprocess.CompletedProcess, dict[str, tuple[str, str]]]:
    """Write a batch TSV manifest, invoke `script --batch`, and parse `<manifest>.status.tsv`."""
    import pandas as pd
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(manifest_path, sep="\t", index=False)
    fn = subprocess.run if sub_run is None else sub_run
    status_path = Path(f"{manifest_path}.status.tsv")
    status_path.unlink(missing_ok=True)
    proc = fn([rscript, str(script), "--batch", str(manifest_path)], capture_output=True, text=True)
    return proc, read_batch_status(status_path)


def find_rscript(explicit: str | None = None) -> str:
    cand = explicit or os.environ.get("UNCLASSIFIED_META_RSCRIPT") or shutil.which("Rscript")
    if not cand or not ((Path(cand).is_file() and os.access(cand, os.X_OK)) or shutil.which(cand)):
        raise StepError("Rscript not found. Create the R environment (micromamba create -f environment-r.yml) and "
                        "pass --rscript <env>/bin/Rscript or set UNCLASSIFIED_META_RSCRIPT.")
    return cand


def has_ancombc(rscript: str) -> bool:
    p = subprocess.run([rscript, "-e", "suppressPackageStartupMessages(library(ANCOMBC))"],
                       capture_output=True, text=True)
    return p.returncode == 0


def verify_inputs(counts: str | Path, features: str | Path, unsealed_ok: bool = False) -> dict:
    """Tables made by panel-quant or taxa-table are used only as their sealed generation: each consumed file must
    be listed, with an unchanged checksum, in its folder's manifest (provenance.json of panel-quant, MANIFEST.json
    of taxa-table). A folder this program wrote (producer marker, ledger.tsv) without a complete seal is refused.
    Tables made by hand carry no manifest and are used only with --unsealed-input.
    Returns {file: sha256 recorded by its manifest, or None for a table used unsealed}."""
    from . import manifest
    expected = {}
    for f in (counts, features):
        folder = Path(f).parent
        expected[str(f)] = None
        if any((folder / n).exists() for n in ("provenance.json", manifest.NAME)):
            rec = manifest.verify_file(f, what="count tables")
            expected[str(f)] = rec["artifacts"][Path(f).name]
        elif manifest.is_generated(folder) or (folder / "ledger.tsv").exists():
            raise StepError(f"{folder} was written by panel-quant or taxa-table but has no complete manifest "
                            "(provenance.json / MANIFEST.json): the tables were not published completely; run that "
                            "step again")
        elif not unsealed_ok:
            raise StepError(f"{f} has no manifest (not made by panel-quant or taxa-table); pass --unsealed-input to "
                            "use a table made by hand as it is")
        else:
            log.warning("using %s without a manifest (--unsealed-input): no completeness or checksum check", f)
    return expected


# a backquoted name, then the characters a model formula may hold: names, + * : | / - ( ), numbers, spaces
_FORMULA_QUOTED = re.compile(r"`[^`\n]+`")
_FORMULA_CHARS = re.compile(r"[A-Za-z0-9._+*:|/()\-\s]*")


def check_formula(text: str | None, option: str) -> None:
    """Refuse a --formula / --rand-formula that is more than variable names and formula operators: R evaluates
    any call in it (I(), log(), system()) while building the model matrix."""
    if not text:
        return
    s = _FORMULA_QUOTED.sub("v", str(text))
    if not _FORMULA_CHARS.fullmatch(s) or re.search(r"[A-Za-z0-9._]\s*\(", s):
        raise StepError(f"{option} {text!r}: use only variable names (or `backquoted` names), the operators "
                        "+ * : | / - ( ) and 0 or 1; function calls such as I(), log() or poly() are not allowed "
                        "(make the transformed variable a metadata column instead)")


P_ADJUST_METHODS = ("holm", "bh", "fdr", "by", "bonferroni", "none")      # what p_adjust implements (lower case)


def check_p_adjust(method: str) -> None:
    """Refuse, before any fit runs, a --p-adjust that the Python pooling (p_adjust) cannot apply."""
    if str(method).lower() not in P_ADJUST_METHODS:
        raise StepError(f"--p-adjust {method} is not available with --imputations (use holm, BH, BY, bonferroni, "
                        "none)")


def p_adjust(p, method: str):
    """R's p.adjust for holm, BH/fdr, BY, bonferroni and none (NaN entries are left out)."""
    import numpy as np
    p = np.asarray(p, dtype=float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    x = p[ok]
    n = len(x)
    if n == 0:
        return out
    m = method.lower()
    if m == "none":
        adj = x
    elif m == "bonferroni":
        adj = np.minimum(1, x * n)
    elif m == "holm":
        o = np.argsort(x)
        a = np.minimum(1, np.maximum.accumulate((n - np.arange(n)) * x[o]))
        adj = np.empty(n); adj[o] = a
    elif m in ("bh", "fdr", "by"):
        o = np.argsort(x)[::-1]
        q = (np.sum(1.0 / np.arange(1, n + 1)) if m == "by" else 1.0)
        a = np.minimum(1, np.minimum.accumulate(q * n / np.arange(n, 0, -1) * x[o]))
        adj = np.empty(n); adj[o] = a
    else:
        raise StepError(f"--p-adjust {method} is not available with --imputations (use holm, BH, BY, bonferroni, none)")
    out[ok] = adj
    return out


def read_results(path) -> "pd.DataFrame":
    """An ANCOM-BC2 result table: leading '#' lines are notes; a '#' inside a row (a label such as 'strain #2')
    is data."""
    import pandas as pd
    return pd.read_csv(path, sep="\t", skiprows=leading_comments(path), quoting=3)  # unquoted fields


# |W| at or below this is a zero statistic: a two-sided t test then has p = 1 legitimately. Above it a valid test has
# p < 1 (|W| = 1e-12 gives p = 1 - 8e-13, which R writes as < 1), so p = 1 there is ANCOM-BC2's fill for no test.
_ZERO_W = 1e-12
MI_STATUS = ("pooled", "untestable", "partly_untestable", "not_estimated", "incomplete")


def _untestable(p, w, lfc, se):
    """ANCOM-BC2 fits it could not test: p_hat = 2 pt(|W|, dof) is NaN when the feature's residual df is 0 (lm
    saturated: the feature is nonzero in no more samples than the design has columns) and ancombc2 then sets
    p_hat[is.na(p_hat)] = 1. A real two-sided test has p = 1 only at W = 0, so p >= 1 with a nonzero (or missing)
    W marks the fill. W = lfc / se in ANCOM-BC2; it is used where the W column is missing."""
    import numpy as np
    w = np.where(np.isfinite(w), w, lfc / np.where(se > 0, se, np.nan))
    return (p >= 1) & ~(np.abs(w) <= _ZERO_W)


def combine_imputations(results: list, alpha: float, method: str):
    """Rubin's rules over the ANCOM-BC2 result tables of the imputations, term by term (intercept left out).

    Every feature of any fit is reported. A fit counts for a feature only when its estimate, its standard error
    (finite, > 0) and its p are finite and ANCOM-BC2 could test it (see _untestable). A feature is pooled only when
    every fit counts; otherwise its p is set to 1 and it stays in the multiple-testing adjustment, as ANCOM-BC2 does
    for a failed test. Pooling only the fits that could test a feature would condition on the imputations that
    happened to give it enough nonzero samples, so it is not done. status_<term> says why a feature was not pooled:
    untestable (no fit could test it), partly_untestable (some could), not_estimated (no finite estimate in any fit:
    filtered by prevalence or a failed fit), incomplete (missing, or without a finite p, in some fits).

    The complete-data degrees of freedom of each feature are recovered from the counted fits' own t tests (W and p)
    and their median enters the Barnard-Rubin degrees of freedom (em.rubin), which stay below it even when the
    imputations agree (nu_com (nu_com + 1) / (nu_com + 3)); when no fit gives one (all W = 0,
    where p = 1 anyway, or all p underflowed to 0) the reference is normal. fmi_<term> is lambda = (1 + 1/M) B / T,
    the share of the total variance due to the read assignment (Rubin's gamma adds a small-df correction and is
    larger). diff_robust: diff, and ANCOM-BC2's own diff_robust (significant and stable under its pseudo-count
    sensitivity analysis) in at least half of the fits.
    """
    import numpy as np
    import pandas as pd
    from . import em
    if len(results) < 2:
        raise StepError(f"combining imputations needs at least 2 fits, got {len(results)}")
    base = results[0]
    need = {c for c in base.columns if c.split("_", 1)[0] in ("lfc", "se", "W", "p") and "(Intercept)" not in c}
    for m, r in enumerate(results[1:], 2):
        missing = sorted(need - set(r.columns))
        extra = sorted(c for c in r.columns if c.startswith("lfc_") and c not in base.columns)
        if missing or extra:
            raise StepError(f"imputation fit {m} does not have the coefficients of fit 1 "
                            f"(missing {', '.join(missing) or '-'}; extra {', '.join(extra) or '-'})")
    ids = list(dict.fromkeys(f for r in results for f in r["feature_id"]))
    rs = [r.drop_duplicates("feature_id").set_index("feature_id").reindex(ids) for r in results]
    meta_cols = [c for c in ("label", "identity_class") if c in base.columns]
    out = pd.DataFrame({"feature_id": ids})
    for c in meta_cols:
        vals = pd.concat([r[c] for r in rs], axis=1).bfill(axis=1).iloc[:, 0]
        out[c] = vals.to_numpy()
    terms = [c[4:] for c in base.columns if c.startswith("lfc_") and c != "lfc_(Intercept)"]
    true_frac = lambda col: np.column_stack([r[col].astype(str).str.upper().eq("TRUE").to_numpy() for r in rs]
                                            ).mean(axis=1) if col in base.columns else np.full(len(ids), np.nan)
    col = lambda name: np.column_stack([r[name].to_numpy(dtype=float) for r in rs])
    for t in terms:
        if f"se_{t}" not in base.columns:
            raise StepError(f"the imputation fits give lfc_{t} without se_{t}")
        est, se = col(f"lfc_{t}"), col(f"se_{t}")
        estimated = np.isfinite(est) & np.isfinite(se) & (se > 0)
        untestable = np.zeros_like(estimated)
        fin = estimated.copy()
        if f"p_{t}" in base.columns:              # a fit whose own test failed is not a successful fit
            pf = col(f"p_{t}")
            wf = col(f"W_{t}") if f"W_{t}" in base.columns else np.full_like(pf, np.nan)
            untestable = estimated & np.isfinite(pf) & _untestable(pf, wf, est, se)
            fin &= np.isfinite(pf) & ~untestable
        n_fits = fin.sum(axis=1)
        m = len(rs)
        n_est, n_unt = estimated.sum(axis=1), untestable.sum(axis=1)
        status = np.select([n_fits == m, n_est == 0, (n_unt > 0) & (n_unt == n_est), n_unt > 0],
                           ["pooled", "not_estimated", "untestable", "partly_untestable"], "incomplete")
        est = np.where(fin, est, np.nan)
        dfc = np.full(len(ids), np.inf)
        if f"W_{t}" in base.columns and f"p_{t}" in base.columns:
            for i in np.flatnonzero(n_fits == m):     # only pooled features need one, from the counted fits only
                d = [em.df_from_p(float(wf[i, j]), float(pf[i, j])) for j in range(m) if fin[i, j]]
                d = [x for x in d if not np.isnan(x)]
                dfc[i] = float(np.median(d)) if d else np.inf
        c = em.rubin(est, se, dfc)
        pv = np.where((n_fits == m) & np.isfinite(c["p"]), c["p"], 1.0)
        q = p_adjust(pv, method)
        out[f"lfc_{t}"], out[f"se_{t}"], out[f"df_{t}"] = c["estimate"], c["se"], c["df"]
        out[f"fmi_{t}"], out[f"p_{t}"], out[f"q_{t}"] = c["fmi_between"], pv, q
        out[f"n_fits_{t}"] = n_fits
        out[f"n_untestable_{t}"] = n_unt
        out[f"status_{t}"] = status
        out[f"diff_{t}"] = (q < alpha) & (n_fits == len(rs))
        out[f"diff_frac_{t}"] = true_frac(f"diff_{t}")
        out[f"robust_frac_{t}"] = true_frac(f"diff_robust_{t}")
        out[f"passed_ss_frac_{t}"] = true_frac(f"passed_ss_{t}")
        out[f"diff_robust_{t}"] = out[f"diff_{t}"] & (out[f"robust_frac_{t}"] >= 0.5)
    return out, terms


def _true(values) -> "pd.Series":
    """R logicals as written by write.table (TRUE/FALSE), or Python booleans, as booleans."""
    import pandas as pd
    return pd.Series(values).astype(str).str.strip().str.upper().isin(["TRUE", "1"])


def read_structural_zeros(path) -> "pd.DataFrame":
    """structural_zeros.tsv (or mi_structural_zeros.tsv) of ANCOM-BC2; leading '#' notes skipped, IDs stay text."""
    import pandas as pd
    df = pd.read_csv(path, sep="\t", skiprows=leading_comments(path), dtype=str, keep_default_na=False, quoting=3)
    for c in ("absent_in_a_group", "flagged_by_ancombc2", "absent_in_every_fit", "inconsistent"):
        if c in df.columns:
            df[c] = _true(df[c]).to_numpy()
    return df


def combine_structural_zeros(frames: list) -> "pd.DataFrame":
    """Per feature, how the structural-zero status varies over the fits of the imputations (one structural_zeros.tsv
    per fit). A descriptive stability metric: it is never pooled into a p-value or an estimate.

    One row per feature listed in any fit: n_fits (fits that list the feature, i.e. ANCOM-BC2 assessed it there),
    n_fits_absent (fits in which it is absent from every retained sample of a group, absent_in_a_group),
    frac_fits_absent, absent_in_groups (the group sets of the absent fits: "B" when all agree, else each set with its
    number of fits, most frequent first, e.g. "B (3); A (1)"), absent_in_every_fit, inconsistent
    (0 < n_fits_absent < n_fits) and, when the fits carry it, n_fits_flagged_by_ancombc2 (fits in which ANCOM-BC2
    left the feature untested as a structural zero, which with --neg-lb also covers a negative lower bound).
    """
    import pandas as pd
    from collections import Counter
    seen: dict[str, dict] = {}
    flagged_known = False
    for fr in frames:
        if fr is None or "feature_id" not in fr.columns:
            continue
        fr = fr.drop_duplicates("feature_id")
        absent = _true(fr["absent_in_a_group"]) if "absent_in_a_group" in fr.columns else pd.Series(False, fr.index)
        groups = (fr["absent_in_groups"] if "absent_in_groups" in fr.columns else pd.Series("", fr.index))
        flagged = None
        if "flagged_by_ancombc2" in fr.columns:
            flagged_known = True
            flagged = _true(fr["flagged_by_ancombc2"]).to_numpy()
        labels = fr["label"] if "label" in fr.columns else pd.Series("", fr.index)
        for i, (f, a, g, lab) in enumerate(zip(fr["feature_id"].astype(str), absent.to_numpy(),
                                                groups.fillna("").astype(str), labels.fillna("").astype(str))):
            r = seen.setdefault(f, {"label": "", "n": 0, "absent": 0, "sets": Counter(), "flagged": 0})
            if not r["label"] and lab and lab != "NA":
                r["label"] = lab
            r["n"] += 1
            if a:
                r["absent"] += 1
                r["sets"][g] += 1
            if flagged is not None and flagged[i]:
                r["flagged"] += 1
    rows = []
    for f, r in seen.items():
        sets = sorted(r["sets"].items(), key=lambda kv: (-kv[1], kv[0]))
        groups = sets[0][0] if len(sets) == 1 else "; ".join(f"{k} ({v})" for k, v in sets)
        row = {"feature_id": f, "label": r["label"], "n_fits": r["n"], "n_fits_absent": r["absent"],
               "frac_fits_absent": r["absent"] / r["n"], "absent_in_groups": groups,
               "absent_in_every_fit": r["absent"] == r["n"], "inconsistent": 0 < r["absent"] < r["n"]}
        if flagged_known:
            row["n_fits_flagged_by_ancombc2"] = r["flagged"]
        rows.append(row)
    cols = ["feature_id", "label", "n_fits", "n_fits_absent", "frac_fits_absent", "absent_in_groups",
            "absent_in_every_fit", "inconsistent"] + (["n_fits_flagged_by_ancombc2"] if flagged_known else [])
    return pd.DataFrame(rows, columns=cols)


def imputation_inputs(args, expected: dict) -> dict:
    """{imputation table: sha256} of the generation that sealed --counts, read from ONE manifest record that also
    vouches for the counts table itself (so the expected table and its imputations are one generation)."""
    from . import manifest
    folder = Path(args.counts).parent
    name = "provenance.json" if (folder / "provenance.json").exists() else manifest.NAME
    rec = manifest.verify(folder, name, what="count tables")
    if expected.get(str(args.counts)) is None or rec["artifacts"].get(Path(args.counts).name) != expected[str(args.counts)]:
        raise StepError(f"--imputations: {args.counts} is not the table sealed with its imputations; run the step again")
    n = int(rec.get("imputations") or 0)
    if n < 2:
        raise StepError(f"--imputations: {folder} holds {n} imputation table(s); make at least 2 (taxa-table / "
                        "panel-quant --imputations, then merge)")
    names = [f"imputations/counts_{m + 1:03d}.tsv" for m in range(n)]
    missing = [x for x in names if x not in rec["artifacts"]]
    if missing:
        raise StepError(f"--imputations: {folder} does not seal {', '.join(missing[:3])}")
    return {str(folder / x): rec["artifacts"][x] for x in names}


def _fit_imputations(args, cmd: list, cp: dict, imp_files: list, stage: Path, outdir: Path) -> list:
    """Fit ANCOM-BC2 on every imputation table (private copies) and combine the fits (mi_results.tsv). With
    --struc-zero each fit's structural_zeros.tsv is kept (imputations/structural_zeros_NNN.tsv) and summarised per
    feature (mi_structural_zeros.tsv, see combine_structural_zeros)."""
    import pandas as pd
    from .taxa import read_draw
    rows = list(pd.read_csv(cp[str(args.counts)], sep="\t", dtype=str, keep_default_na=False)["feature_id"])
    (stage / "imputations").mkdir()
    n = len(imp_files)
    tables = []
    for f in imp_files:
        table = cp[f]
        if list(read_draw(table).index) != rows:              # whole reads only, same rows
            raise StepError(f"{f}: its rows differ from {args.counts}")
        tables.append(table)

    threads = max(1, int(getattr(args, "threads", 1) or 1))
    rscript = cmd[0]
    ledger_val = cmd[cmd.index("--ledger") + 1] if "--ledger" in cmd else ""
    stderr_lock = threading.Lock()

    def _collect_fit(m: int, sub: Path):
        res = read_results(sub / "ancombc2_results.tsv")
        res_name = f"imputations/ancombc2_results_{m + 1:03d}.tsv"
        res.to_csv(stage / res_name, sep="\t", index=False)
        sz_name, sz_df = None, None
        if args.struc_zero:                                     # kept as written by the fit, per imputation
            sz = sub / "structural_zeros.tsv"
            if not sz.is_file():
                raise StepError(f"ANCOM-BC2 wrote no structural_zeros.tsv for imputation {m + 1} with --struc-zero")
            sz_name = f"imputations/structural_zeros_{m + 1:03d}.tsv"
            shutil.copyfile(sz, stage / sz_name)
            sz_df = read_structural_zeros(stage / sz_name)
        w_name = None
        if (sub / "warnings.txt").is_file():                     # the fit's model warnings, kept per imputation
            w_name = f"imputations/warnings_{m + 1:03d}.txt"
            shutil.copyfile(sub / "warnings.txt", stage / w_name)
        return res, res_name, sz_df, sz_name, w_name

    def _fit_one(m: int, r_threads: int, retry: bool = False):
        sub = stage / (f"retry_{m + 1:03d}" if retry else f"fit_{m + 1:03d}")
        sub.mkdir()
        c = list(cmd)
        c[c.index("--counts") + 1] = str(tables[m])
        c[c.index("--outdir") + 1] = str(sub)
        if "--threads" in c:
            c[c.index("--threads") + 1] = str(r_threads)
        if threads == 1:
            log.info("da --imputations: fit %d of %d", m + 1, n)
        p = subprocess.run(c, capture_output=True, text=True)
        if p.returncode != 0:
            with stderr_lock:
                if p.stderr.strip():
                    print(p.stderr.strip().replace(str(stage), str(outdir)))
            raise StepError(f"ANCOM-BC2 failed on imputation {m + 1} (exit {p.returncode}); see the messages above")
        return _collect_fit(m, sub)

    slots: list = [None] * n
    if n >= 2 and supports_batch(rscript, SCRIPT, subprocess.run):
        n_chunks = 1 if threads <= 1 else (min(threads, max(1, n // 2)) if n >= 4 else min(threads, n))
        r_threads = max(1, threads // n_chunks)
        log.info("da --imputations: fitting %d imputations in %d R batch worker(s) (%d R thread(s) each)",
                 n, n_chunks, r_threads)
        chunks = [list(range(i, n, n_chunks)) for i in range(n_chunks)]

        def _fit_chunk(c_idx: int, idxs: list[int]):
            brows = []
            for m in idxs:
                sub = stage / f"fit_{m + 1:03d}"
                sub.mkdir(exist_ok=True)
                brows.append({
                    "job_id": str(m), "outdir": str(sub), "counts": str(tables[m]),
                    "features": str(cp[str(args.features)]), "metadata": str(cp[str(args.metadata)]),
                    "group": args.group, "formula": args.formula or "",
                    "reference_level": args.reference_level or "", "prv_cut": str(args.prv_cut),
                    "lib_cut": str(args.lib_cut), "alpha": str(args.alpha), "p_adjust": args.p_adjust,
                    "threads": str(r_threads), "struc_zero": "1" if args.struc_zero else "0",
                    "neg_lb": "1" if getattr(args, "neg_lb", False) else "0",
                    "rand_formula": getattr(args, "rand_formula", None) or "",
                    "lme_relax_checks": "1" if getattr(args, "lme_relax_checks", False) else "0",
                    "ledger": ledger_val,
                })
            mpath = stage / f"_batch_imp_{c_idx}.tsv"
            p, outcomes = run_r_batch(rscript, SCRIPT, mpath, brows, subprocess.run)
            out = {}
            for m in idxs:
                if str(m) in outcomes:
                    st, msg = outcomes[str(m)]
                    if st != "ok":
                        raise StepError(f"ANCOM-BC2 failed on imputation {m + 1}: {msg.replace(str(stage), str(outdir))}")
                    out[m] = _collect_fit(m, stage / f"fit_{m + 1:03d}")
            missing = [m for m in idxs if m not in out]
            if missing:
                log.warning("da --imputations: batch %d (exit %d) left %d fit(s) unrecorded; retrying individually",
                            c_idx, p.returncode, len(missing))
            for m in missing:
                out[m] = _fit_one(m, r_threads, retry=True)
            return out

        if n_chunks == 1:
            slots_map = _fit_chunk(0, chunks[0])
            for m, val in slots_map.items():
                slots[m] = val
        else:
            with ThreadPoolExecutor(max_workers=n_chunks) as pool:
                futs = [pool.submit(_fit_chunk, i, ch) for i, ch in enumerate(chunks)]
                for fut in as_completed(futs):
                    try:
                        for m, val in fut.result().items():
                            slots[m] = val
                    except Exception:
                        for other in futs:
                            other.cancel()
                        raise
    else:
        workers = min(threads, n) if n else 1
        r_threads = max(1, threads // workers)

        if workers <= 1:
            for m in range(n):
                slots[m] = _fit_one(m, r_threads)
        else:
            log.info("da --imputations: fitting %d imputations across %d parallel workers (%d R thread(s) each)",
                     n, workers, r_threads)
            with ThreadPoolExecutor(max_workers=workers) as pool:
                futs = {pool.submit(_fit_one, m, r_threads): m for m in range(n)}
                for fut in as_completed(futs):
                    try:
                        slots[futs[fut]] = fut.result()
                    except Exception:
                        for other in futs:
                            other.cancel()
                        raise

    results, made, sz_frames = [], [], []
    for res, res_name, sz_df, sz_name, w_name in slots:
        results.append(res)
        made.append(res_name)
        if w_name is not None:
            made.append(w_name)
        if sz_name is not None:
            sz_frames.append(sz_df)
            made.append(sz_name)
    combined, terms = combine_imputations(results, float(args.alpha), args.p_adjust)
    if args.struc_zero:
        with open(stage / "mi_structural_zeros.tsv", "w") as fo:
            fo.write(f"# structural zeros (ANCOM-BC2's own rule: count != 0 is present) of each of the {n} fits, "
                     "per feature: a descriptive stability metric of the zero pattern over the imputations, not "
                     "pooled into any p-value or estimate; a feature left untested as a structural zero in a fit "
                     "is not pooled in mi_results.tsv (p = 1, no combined estimate); per-fit tables in "
                     "imputations/structural_zeros_NNN.tsv\n")
            combine_structural_zeros(sz_frames).to_csv(fo, sep="\t", index=False)
    with open(stage / "mi_results.tsv", "w") as fo:
        fo.write(f"# ANCOM-BC2 on {n} imputations of the ambiguous reads, combined with Rubin's rules "
                 f"(T = W + (1 + 1/M) B; t reference with Barnard-Rubin df from each feature's complete-data df); "
                 f"p adjusted with {args.p_adjust} per term, with p = 1 for a feature not estimated and tested in "
                 "every fit (status: pooled, untestable = ANCOM-BC2 p = 1 with W != 0 in every fit, "
                 "partly_untestable, not_estimated, incomplete); "
                 "fmi = lambda = (1 + 1/M) B / T, the share of the variance due to the read assignment; "
                 "diff_robust: diff and ANCOM-BC2's diff_robust in at least half of the fits\n")
        combined.to_csv(fo, sep="\t", index=False)
    for t in terms:
        log.info("da --imputations: %s: %d of %d features differ (q < %s), %d robust", t,
                 int(combined[f"diff_{t}"].sum()), len(combined), args.alpha, int(combined[f"diff_robust_{t}"].sum()))
    return made


def run_ancombc2(args, inputs=()) -> Path:
    """Run the R script into a private staging folder inside the output folder; only after it succeeded are its
    files checked against the inputs and moved into place, and the output folder is sealed with a manifest."""
    from . import manifest
    from .io_utils import make_staging_dir, refuse_overlap, remove_staging_dir
    if getattr(args, "imputations", False):
        check_p_adjust(args.p_adjust)            # before the previous result is unpublished and any fit runs
    check_formula(args.formula, "--formula")
    check_formula(getattr(args, "rand_formula", None), "--rand-formula")
    expected = verify_inputs(args.counts, args.features, getattr(args, "unsealed_input", False))
    rscript = find_rscript(args.rscript)
    if not has_ancombc(rscript):
        raise StepError(f"{rscript} has no ANCOMBC package; use the Rscript of the environment-r.yml environment")
    outdir = Path(args.outdir)
    if (outdir / "imputations").is_symlink():
        raise StepError(f"{outdir / 'imputations'} is a link; the per-imputation results must be written inside "
                        "the output folder itself")
    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "da")
    stage = make_staging_dir(outdir, "da")
    try:
        ledger = Path(args.counts).parent / "ledger.tsv"
        wanted = {**expected, str(args.metadata): None}
        if ledger.exists():
            wanted[str(ledger)] = (manifest.verify_file(ledger)["artifacts"].get("ledger.tsv")
                                   if expected[str(args.counts)] is not None else None)
        imp = imputation_inputs(args, expected) if getattr(args, "imputations", False) else {}
        wanted.update(imp)
        cp = manifest.private_copies(wanted, stage / "inputs")
        cmd = [rscript, str(SCRIPT), "--counts", cp[str(args.counts)], "--features", cp[str(args.features)],
               "--metadata", cp[str(args.metadata)], "--group", args.group, "--outdir", str(stage),
               "--prv-cut", str(args.prv_cut),
               "--lib-cut", str(args.lib_cut), "--alpha", str(args.alpha), "--p-adjust", args.p_adjust,
               "--threads", str(args.threads)]
        if ledger.exists():
            cmd += ["--ledger", str(cp[str(ledger)])]
        if args.formula:
            cmd += ["--formula", args.formula]
        if args.reference_level:
            cmd += ["--reference-level", args.reference_level]
        if args.struc_zero:
            cmd += ["--struc-zero"]
        if getattr(args, "neg_lb", False):
            cmd += ["--neg-lb"]
        if getattr(args, "rand_formula", None):
            cmd += ["--rand-formula", args.rand_formula]
        if getattr(args, "lme_relax_checks", False):
            cmd += ["--lme-relax-checks"]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.stderr.strip():
            # R writes into the staging folder, which is removed below; name the published files instead
            print(p.stderr.strip().replace(str(stage), str(outdir)))
        if p.returncode != 0:
            raise StepError(f"ANCOM-BC2 failed (exit {p.returncode}); see the messages above")
        made = sorted(f.name for f in stage.iterdir() if f.is_file() and f.name != ".owned_by_unclassified_meta")
        imp_made = []
        if getattr(args, "imputations", False):
            imp_made = _fit_imputations(args, cmd, cp, list(imp), stage, outdir)
            made.append("mi_results.tsv")
            if args.struc_zero:
                made.append("mi_structural_zeros.tsv")
        refuse_overlap([outdir / f for f in made], [*inputs, args.counts, args.features, args.metadata], "da")
        manifest.remove_stale(outdir, previous, imp_made + made)
        if imp_made:
            (outdir / "imputations").mkdir(exist_ok=True)
        for f in made + imp_made:
            os.replace(stage / f, outdir / f)
        # top-level outputs of the previous generation that this run did not write again (e.g. structural_zeros.tsv),
        # only while still exactly the sealed file: a file da never sealed, or one replaced since, is not ours
        for name in sorted(set(previous) - set(made)):
            f = outdir / name
            if "/" in name or manifest.STALE_NAME.fullmatch(name) or f.is_symlink() or not f.is_file():
                continue
            if manifest.sha256(f) == previous[name]:
                f.unlink()
        manifest.seal(outdir, made + imp_made, {"step": "da", "counts": str(Path(args.counts).resolve()),
                                                "inputs_sha256": {k: manifest.sha256(v) for k, v in cp.items()},
                                                "imputations": len(imp_made)})
    finally:
        remove_staging_dir(stage)
    return outdir / "ancombc2_results.tsv"
