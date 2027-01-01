"""da-robustness and da-resolutions: how far a differential-abundance call survives other methods, resampled read
tables, other prevalence filters, dropped samples and other clustering resolutions (docs/DESIGN_robustness.md, 3).

Statistics and limits
---------------------
* Methods. ANCOM-BC2 (r/ancombc2.R; bias-corrected natural-log fold change), ALDEx2 (r/aldex2.R; aldex.glm
  coefficient on the log2 CLR scale, mean over Dirichlet Monte-Carlo instances; counts rounded) and LinDA
  (r/linda.R; bias-corrected log2 CLR coefficient, fixed or mixed model). Every method sees the same samples,
  formula, reference level and the SAME features: one prevalence filter (--prv-cut, share of samples with a count
  > 0 in the primary table) is applied here, and the methods' own filters are off. Effects are on different
  scales; they are compared by direction and rank only, never averaged.
* Analyses. primary (EM expected counts, or --counts), unique-only, bootstrap tables (reads resampled within each
  sample, EM refitted), posterior realizations (integer draws of the read assignment), leave-one-sample-out (or
  leave-one-unit-out with --unit) and alternative prevalence cuts. In every analysis table a feature without a
  single read cannot be tested by any method and is left out of that fit for all methods alike.
* Inputs. --em-uncertainty (the panel's reads only: with a panel counted on the unclassified reads, the reads the
  classifier left unassigned), --taxa-table (all reads: counts.tsv, unique_counts.tsv and the imputations of a
  taxa-table / merged folder; no bootstrap tables, so nothing reaches high_confidence: TAXA_BOOTSTRAP_NOTE, docs/
  DESIGN_robustness.md section 4) or --counts (primary only).
* Resampling is not replication. Bootstrap and realization fits measure how much the call depends on which reads
  were sampled and where ambiguous reads were assigned. They are not biological replicates: they are summarized
  as the share of fits that reproduce the primary direction / significance, and their p-values are NEVER pooled
  (Rubin's rules stay with `da --imputations`, the one justified pooling, for ANCOM-BC2).
* Stability arithmetic. For a method, the denominator is the number of SUCCESSFUL fits of that kind; a feature not
  tested in a successful fit (no reads in that table, or dropped by the method) counts as neither same-direction
  nor significant. A failed fit is listed in fit_status.tsv and left out of every denominator.
* Agreement is not validation. The methods share the reads, the samples and the model; their agreement says the
  call does not hinge on one framework's assumptions. It is reported as "robust across three complementary
  differential abundance frameworks", never as validation by independent methods.
* Dimensions stay separate: assignment_confidence (em-uncertainty), abundance_stability (bootstrap CV),
  da_support, cross_method_agreement, replicate_consistency and resolution_stability are separate columns; the
  only combination is the printed rule behind `conclusion`.
* Power. With few samples per group a non-significant result is not evidence of no effect; mde_80 = (z(1 -
  alpha/2) + z(0.8)) x SE is the effect a single unadjusted two-sided test detects with 80 % power, on each
  method's own scale (optimistic: the multiple-testing adjustment raises the bar).
* Units. Every method's p-value treats the replicates of one unit (e.g. plant, --unit) as independent. With
  --unit, unit_level.tsv summarizes each feature per unit: the replicates of a unit and condition are averaged
  (log10(CPM + 1), CPM over the sample total of the table), the unit effect is the within-unit difference (paired:
  every unit has both conditions) or the difference of the condition means of the unit means (unpaired: every
  unit has one condition), and an exact two-sided sign-flip (paired) or label-permutation (unpaired) test over the
  units gives unit_exact_p with its minimum attainable value (3 paired units: 2/2^3 = 0.25; Monte Carlo beyond
  2^16 patterns, labelled in unit_p_method). A t test on the unit means is a descriptive extra. None of this enters the conclusion rule (a recorded user decision).
* Shares and depth. share = count / sample total of the table (after --feature-subset, so the subset total is the
  denominator). When one condition carries far more reads of the table per sample (more bacteria per host read),
  compositional methods with pseudo-counts can call features "up" whose share fell; share_check.tsv compares the
  sign of each method's primary effect with the share change. --rarefy-depth N refits the primary analysis on
  tables rarefied without replacement to N reads (of the tested features; counts integerized per sample with the
  total preserved) per sample, once per seed (--rarefy-seeds), samples below N left out, the primary reference
  level pinned (a term whose reference or tested level is lost is not assessed); rarefied_stability.tsv gives the
  share of seeds significant and the direction stability. Rarefied fits are resamples of the same samples, not
  replicates.
* One contrast. The reference level is resolved once (resolve_reference: --reference-level, else as R codes the
  column) and passed to every fit; the unit / share checks use it and the samples the fits keep (fitted_cohort).
"""
from __future__ import annotations

import itertools
import logging
import math
import os
import platform
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from . import da, em, manifest, uncertainty
from .io_utils import leading_comments, write_commented_tsv
from .runner import StepError

log = logging.getLogger("unclassified_meta")

METHODS = ("ancombc2", "aldex2", "linda")
OPTIONAL_METHODS = ("maaslin3",)
ALL_METHODS = METHODS + OPTIONAL_METHODS
R_DIR = Path(__file__).parent / "r"
SCRIPTS = {"ancombc2": R_DIR / "ancombc2.R", "aldex2": R_DIR / "aldex2.R", "linda": R_DIR / "linda.R",
           "maaslin3": R_DIR / "maaslin3.R"}
R_PACKAGES = {"ancombc2": "ANCOMBC", "aldex2": "ALDEx2", "linda": "MicrobiomeStat", "maaslin3": "maaslin3"}
METHOD_NAMES = {"ancombc2": "ANCOM-BC2", "aldex2": "ALDEx2", "linda": "LinDA", "maaslin3": "MaAsLin 3"}
SCALE = {"ancombc2": "ln", "aldex2": "log2 CLR", "linda": "log2 CLR", "maaslin3": "log2 TSS"}
ANCOMBC2_DEFINITION = "ANCOM-BC2 bias-corrected log fold change (natural log)"
STANDARD_COLUMNS = ("feature_id", "term", "effect", "se", "ci_low", "ci_high", "stat", "p", "q", "effect_definition")
from statistics import NormalDist


def z_mde80(alpha: float) -> float:
    """z(1 - alpha/2) + z(0.80): an unadjusted two-sided level-alpha test with 80 % power."""
    return NormalDist().inv_cdf(1 - alpha / 2) + NormalDist().inv_cdf(0.80)
DIRECTION_MIN, SIGNIFICANCE_MIN, LOO_DIRECTION_MIN = 0.9, 0.8, 0.9
CV_STABLE, CV_MODERATE = 0.2, 0.5
CONCORDANCE_CLASSES = ("all_significant_same_direction", "majority_significant_same_direction",
                       "partial_significant_same_direction", "single_method", "conflicting_direction", "none")

RESAMPLING_NOTE = ("bootstrap tables and posterior realizations resample the reads / read assignments of the SAME "
                   "samples: they measure read-sampling and assignment instability, not biological variation, are "
                   "never counted as replicates, and their p-values are not pooled")
NOT_TESTED_NOTE = ("a feature not tested in a successful fit (no reads in that table, or dropped by the method) "
                   "counts as not-same-direction and not-significant; failed fits (fit_status.tsv) are excluded from "
                   "the denominators")
AGREEMENT_NOTE = ("agreement between the methods is not independent validation: they analyse the same reads, "
                  "samples and model, so they share every upstream error (read assignment, contamination, design); "
                  "agreement shows only that the call does not hinge on one framework's assumptions")
MI_NOTE = "resampled fits summarized by shares, p-values not pooled (Rubin's rules: da --imputations, ANCOM-BC2)"
CONCLUSION_RULE = (
    "conclusion = high_confidence only when ALL hold: (1) q < alpha at the primary analysis in at least 2 methods, "
    "all with the same effect direction; (2) in each of those methods the bootstrap AND realization direction "
    f"stability >= {DIRECTION_MIN} and significance stability >= {SIGNIFICANCE_MIN} (not assessed = not met); "
    "(3) assignment_confidence is not low; (4) abundance_stability is not unstable; (5) replicate_consistency is "
    "true; (6) unique_zero_in_group is not true (no tested group relies solely on shared-read EM counts with zero "
    "unique reads); (7) when --struc-zero is enabled, ANCOM-BC2 does not flag the feature as a structural zero in "
    "a tested group. not_significant: q >= alpha in every method at the primary analysis. Otherwise exploratory.")
UNIT_PSEUDO_CPM = 1.0             # log10(CPM + 1) for the unit-level means
SHARE_SMALL_FOLD = 1.5            # share_change_lt_1.5x
EXACT_ENUM_MAX = 1 << 16          # sign patterns / labelings enumerated exactly; beyond: Monte Carlo
EXACT_MC_DRAWS = 20000
BOOTSTRAP_FITS_DEFAULT = 20
UNIT_NOTE = ("replicate-level p-values (every method) treat the replicates of one unit as independent "
             "observations; with few units they are descriptive. The unit-level exact test permutes whole units, "
             "so its p-value cannot go below the minimum attainable p printed with it")
SHARE_NOTE = ("share = feature count / sample total of the table (after --feature-subset: of the subset). A method "
              "effect whose sign differs from the share change is likely driven by total load or depth (one "
              "condition carries more reads of the table per sample), not by a change in the feature's share")


CANONICAL_WORDING = "Robust across three complementary differential abundance frameworks"


def preferred_wording(methods=3) -> str:
    """Return the cross-framework wording for the primary frameworks that actually ran.

    The canonical three-framework phrase is used only when all three primary complementary frameworks
    (ANCOM-BC2, ALDEx2, LinDA) were evaluated (or when called with integer count >= 3 / default).
    """
    if methods is None:
        return CANONICAL_WORDING
    if isinstance(methods, int) and not isinstance(methods, bool):
        if methods >= 3:
            return CANONICAL_WORDING
        if methods == 2:
            return ("Concordant across two evaluated differential abundance frameworks; "
                    "three-framework concordance requires ANCOM-BC2, ALDEx2 and LinDA")
        if methods == 1:
            return "Single differential abundance framework evaluated; three-framework concordance not assessed"
        return "No differential abundance frameworks evaluated; three-framework concordance not assessed"
    active = list(dict.fromkeys(str(m) for m in methods))
    if set(METHODS).issubset(active):
        return CANONICAL_WORDING
    if not active:
        return "No differential abundance frameworks evaluated; three-framework concordance not assessed"
    if len(active) == 1:
        name = METHOD_NAMES.get(active[0], active[0])
        return f"Single differential abundance framework evaluated ({name}); three-framework concordance not assessed"
    names = ", ".join(METHOD_NAMES.get(m, m) for m in active)
    count_word = {2: "two", 3: "three"}.get(len(active), str(len(active)))
    return (f"Concordant across {count_word} evaluated differential abundance frameworks ({names}); "
            "three-framework concordance requires ANCOM-BC2, ALDEx2 and LinDA")


def _maaslin3_note(active_methods) -> str:
    active = list(dict.fromkeys(str(m) for m in active_methods))
    if "maaslin3" not in active:
        return ""
    if set(METHODS).issubset(active):
        return "optional MaAsLin 3 abundance concordance is reported alongside the three core frameworks"
    others = [METHOD_NAMES.get(m, m) for m in active if m != "maaslin3"]
    if others:
        return (f"optional MaAsLin 3 abundance model is reported alongside {', '.join(others)} "
                "(not all three core frameworks ran)")
    return "optional MaAsLin 3 abundance model evaluated alone (none of the three core frameworks ran)"


# ------------------------------------------------------------------------------------------------ table I/O

def _read_tsv(path, str_cols=("feature_id",)) -> pd.DataFrame:
    """A TSV written by this program: leading '#' lines are notes; a '#' inside a row is data; identifiers stay
    text ("01" stays "01")."""
    skip = leading_comments(path)
    head = pd.read_csv(path, sep="\t", skiprows=skip, nrows=0, quoting=3).columns
    return pd.read_csv(path, sep="\t", skiprows=skip, quoting=3,
                       dtype={c: str for c in str_cols if c in head}, keep_default_na=False,
                       na_values=["", "NA", "NaN", "nan"])


def read_counts(path) -> pd.DataFrame:
    """feature x sample table (first column feature_id) as floats indexed by feature_id."""
    df = _read_tsv(path)
    if not len(df.columns) or df.columns[0] != "feature_id":
        raise StepError(f"{path}: the first column must be 'feature_id'")
    df = df.set_index("feature_id")
    if df.index.duplicated().any():
        raise StepError(f"{path}: duplicate feature_id {df.index[df.index.duplicated()][0]}")
    df.columns = [str(c) for c in df.columns]
    vals = df.apply(pd.to_numeric, errors="coerce")
    if vals.isna().any().any() or (vals < 0).any().any():
        raise StepError(f"{path}: counts must be finite, non-negative numbers")
    return vals.astype(float)


def write_tsv(path, df: pd.DataFrame, header=()) -> None:
    write_commented_tsv(path, df, [" ".join(str(h).split()) for h in header], na_rep="NA", float_format="%.6g")


def read_standard(path) -> pd.DataFrame:
    df = _read_tsv(path, ("feature_id", "term", "effect_definition"))
    missing = [c for c in STANDARD_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{path} lacks column(s) {', '.join(missing)}")
    for c in ("effect", "se", "ci_low", "ci_high", "stat", "p", "q"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df[list(STANDARD_COLUMNS)]


def is_group_term(term: str, group: str, levels) -> bool:
    """A model-matrix column of the group variable, or an interaction with it in any position: some ':'-separated
    part equals the group name (numeric group) or group + level (factor). A name prefix is not enough: with group
    'g', a covariate 'gender' gives the column 'genderM'."""
    names = {group} | {f"{group}{lv}" for lv in levels}
    return any(part in names for part in str(term).split(":"))


def ancombc2_to_standard(res: pd.DataFrame) -> pd.DataFrame:
    """ANCOM-BC2's wide table (lfc_/se_/W_/p_/q_<term>) as the standard long table; the intercept is left out.
    stat = W (lfc / se). ANCOM-BC2 tests W with a t reference whose df it does not report, so ci = lfc +- 1.96 se
    is a normal approximation (narrower than the t interval for small df; the p value is the reference).
    A fit ANCOM-BC2 could not test (p = 1 filled in for NA df, da._untestable) has no effect: effect, se, p and q
    are NaN, so it counts as not tested, never as a direction."""
    terms = [c[4:] for c in res.columns if c.startswith("lfc_") and c != "lfc_(Intercept)"]
    parts = []
    num = lambda c: pd.to_numeric(res[c], errors="coerce") if c in res.columns else pd.Series(np.nan, index=res.index)
    for t in terms:
        eff, se, w, p, q = num(f"lfc_{t}"), num(f"se_{t}"), num(f"W_{t}"), num(f"p_{t}"), num(f"q_{t}")
        bad = np.isfinite(p.to_numpy()) & da._untestable(p.to_numpy(), w.to_numpy(), eff.to_numpy(), se.to_numpy())
        eff, se, p, q = (s.mask(bad) for s in (eff, se, p, q))
        parts.append(pd.DataFrame({"feature_id": res["feature_id"].astype(str), "term": t, "effect": eff, "se": se,
                                   "ci_low": eff - 1.959964 * se, "ci_high": eff + 1.959964 * se,
                                   "stat": w, "p": p, "q": q,
                                   "effect_definition": ANCOMBC2_DEFINITION + "; 95 % interval normal approximation"}))
    if not parts:
        return pd.DataFrame(columns=list(STANDARD_COLUMNS))
    return pd.concat(parts, ignore_index=True)[list(STANDARD_COLUMNS)]


# ------------------------------------------------------------------------------------------------ inputs

@dataclass
class Inputs:
    primary: str
    features: str
    metadata: str
    unique: str | None = None
    bootstraps: list = field(default_factory=list)
    realizations: list = field(default_factory=list)
    support: str | None = None
    boot_abundance: str | None = None
    normalized: str | None = None
    resolution: str | None = None
    subset: str | None = None                           # --feature-subset: one feature_id per line
    expected: dict = field(default_factory=dict)        # path -> sha256 vouched for by a manifest (None: unsealed)
    em_record: dict = field(default_factory=dict)
    taxa_record: dict = field(default_factory=dict)     # --taxa-table: the sealed record of the folder

    def paths(self) -> list[str]:
        return [p for p in (self.primary, self.features, self.metadata, self.unique, self.support,
                            self.boot_abundance, self.normalized, self.resolution, self.subset, *self.bootstraps,
                            *self.realizations) if p]


def _sealed_sha(path, unsealed_ok: bool, what: str) -> str | None:
    """sha256 recorded for `path` by its folder's manifest; None for a hand-made table (only with --unsealed-input).
    The same rule as da.verify_inputs."""
    p = Path(path)
    root, rel = manifest.resolve_artifact(p)
    if any((root / n).exists() for n in ("provenance.json", manifest.NAME)):
        arts = manifest.verify_file(path, what=what)["artifacts"]
        sha = arts.get(rel) or arts.get(p.name) or next((v for k, v in arts.items() if k.endswith("/" + p.name)), None)
        if sha is None:
            raise StepError(f"{path}: verified manifest in {root} does not list {rel}")
        return sha
    if manifest.is_generated(root) or (root / "ledger.tsv").exists():
        raise StepError(f"{root} was written by this program but has no complete manifest; run that step again")
    if not unsealed_ok:
        raise StepError(f"{path} has no manifest; pass --unsealed-input to use a table made by hand as it is")
    log.warning("using %s without a manifest (--unsealed-input): no completeness or checksum check", path)
    return None


def verify_em_folder(folder) -> dict:
    """The sealed record of an em-uncertainty folder (uncertainty.verify_uncertainty: step, core tables and every
    numbered bootstrap/realization table are checked)."""
    return uncertainty.verify_uncertainty(folder)


TAXA_STEPS = ("taxa-table", "taxa-table --merge-panel", "taxa-uncertainty")
TAXA_BOOTSTRAP_NOTE = (
    "The read-resampling bootstrap was not assessed: taxa-table keeps the classifier's per-read candidate sets only "
    "in memory, so the EM cannot be refitted on resampled reads. Bootstrap direction and significance stability "
    "and the bootstrap abundance CV are therefore not assessed, and by the conclusion rule (not assessed = not met) "
    "a feature of a --taxa-table run cannot reach high_confidence: every significant call is exploratory.")


def verify_taxa_folder(folder) -> dict:
    """The sealed record of a taxa-table folder (`taxa-table --per-read --assign em`, `merged/`, or `taxa-uncertainty`)."""
    req = ("em_expected_counts.tsv", "features.tsv") if (Path(folder) / "em_expected_counts.tsv").exists() \
        else ("counts.tsv", "features.tsv")
    rec = manifest.verify(folder, required=req, what="taxa tables")
    if rec.get("step") not in TAXA_STEPS:
        raise StepError(f"{folder} is a '{rec.get('step')}' folder, not a taxa-table folder (give the taxa-table "
                        "output, its merged/ folder when the panel was merged, or a taxa-uncertainty folder)")
    return rec


def taxa_inputs(args, folder: Path) -> Inputs:
    """--taxa-table / --taxa-uncertainty: maps taxa-table, merged/, or taxa-uncertainty folders."""
    rec = verify_taxa_folder(folder)
    arts = rec["artifacts"]
    step = rec.get("step")
    if step == "taxa-uncertainty":
        opt = lambda n: str(folder / n) if n in arts else None
        boots, imps = _numbered(arts, "bootstrap"), _numbered(arts, "realizations")
        nb, nr = min(args.bootstrap_fits, len(boots)), min(args.realization_fits, len(imps))
        if nb < args.bootstrap_fits:
            log.warning("da-robustness: %d bootstrap table(s) in %s, %d requested", len(boots), folder,
                        args.bootstrap_fits)
        if nr < args.realization_fits:
            log.warning("da-robustness: %d realization table(s) in %s, %d requested", len(imps), folder,
                        args.realization_fits)
        inp = Inputs(primary=str(folder / "em_expected_counts.tsv"), features=str(folder / "features.tsv"),
                     metadata=str(args.metadata), unique=opt("unique_counts.tsv"),
                     bootstraps=[str(folder / k) for k in boots[:nb]],
                     realizations=[str(folder / k) for k in imps[:nr]],
                     support=opt("assignment_support.tsv"), boot_abundance=opt("em_bootstrap_abundance.tsv"),
                     normalized=opt("normalized_abundance.tsv"),
                     taxa_record={"folder": str(folder), "step": step, "imputations": len(imps),
                                  "reads_scope": rec.get("reads_scope"), "assignment": rec.get("assignment"),
                                  "unique_counts": "unique_counts.tsv" in arts, "bootstraps": nb,
                                  "available_bootstraps": len(boots), "seed": rec.get("seed")})
        for p in inp.paths():
            if p != inp.metadata:
                inp.expected[p] = arts[str(Path(p).relative_to(folder))]
        return inp

    imps = _numbered(arts, "imputations")
    nr = min(args.realization_fits, len(imps))
    if nr < args.realization_fits:
        log.warning("da-robustness: %d imputation table(s) in %s, %d realization fit(s) requested", len(imps), folder,
                    args.realization_fits)
    if "unique_counts.tsv" not in arts:
        log.warning("da-robustness: %s has no unique_counts.tsv (made with --assign lca, or by an older version); "
                    "no unique-only analysis and no assignment confidence", folder)
    if args.bootstrap_fits:                 # a warning only when the user asked for bootstrap fits
        (log.warning if getattr(args, "bootstrap_fits_set", True) else log.info)(
            "da-robustness: --taxa-table has no read-bootstrap tables; bootstrap stabilities are not assessed")
    inp = Inputs(primary=str(folder / "counts.tsv"), features=str(folder / "features.tsv"),
                 metadata=str(args.metadata),
                 unique=str(folder / "unique_counts.tsv") if "unique_counts.tsv" in arts else None,
                 realizations=[str(folder / k) for k in imps[:nr]],
                 taxa_record={"folder": str(folder), "step": step, "imputations": len(imps),
                              "reads_scope": rec.get("reads_scope"), "assignment": rec.get("assignment"),
                              "unique_counts": "unique_counts.tsv" in arts, "bootstraps": 0})
    for p in inp.paths():
        if p != inp.metadata:
            inp.expected[p] = arts[str(Path(p).relative_to(folder))]
    return inp


def taxa_assignment_support(primary: pd.DataFrame, unique: pd.DataFrame, feats: pd.DataFrame, samples: list,
                            cut: float = 0.5) -> pd.DataFrame:
    """assignment_confidence of each feature from its unique reads and EM expected reads summed over the analysed
    samples, by em-uncertainty's rule (uncertainty.classify) with the bootstrap CV undefined: low / moderate,
    never high (high needs a bootstrap CV)."""
    from .uncertainty import classify
    fi = feats.drop_duplicates("feature_id").set_index("feature_id")
    rows = []
    for f in primary.index:
        e = float(primary.loc[f, samples].sum())
        u = float(unique.loc[f, samples].sum()) if f in unique.index else 0.0
        ufrac = u / e if e > 0 else float("nan")
        ident = str(fi.at[f, "identity_class"]) if f in fi.index and "identity_class" in fi.columns else ""
        mixed = (str(fi.at[f, "mixed_identity"]).strip().lower() in ("true", "1", "yes")
                 if f in fi.index and "mixed_identity" in fi.columns else False)
        driven, conf = classify(ufrac, u, e, float("nan"), ident, mixed, cut)
        rows.append({"feature_id": f, "identity_class": ident, "unique_total": u, "em_total": e,
                     "unique_fraction": ufrac, "em_driven": driven, "boot_cv_median": float("nan"),
                     "assignment_confidence": conf})
    return pd.DataFrame(rows)


def _numbered(arts: dict, sub: str) -> list[str]:
    pat = re.compile(rf"{sub}/counts_(\d+)\.tsv")
    found = [(int(m.group(1)), k) for k in arts if (m := pat.fullmatch(k))]
    return [k for _, k in sorted(found)]


def _bootstrap_default(args) -> None:
    """--bootstrap-fits left out: the default, and remember that the user did not set it (bootstrap_fits_set)."""
    if not hasattr(args, "bootstrap_fits_set"):
        args.bootstrap_fits_set = args.bootstrap_fits is not None
    if args.bootstrap_fits is None:
        args.bootstrap_fits = BOOTSTRAP_FITS_DEFAULT


def collect_inputs(args) -> Inputs:
    _bootstrap_default(args)
    unsealed = bool(getattr(args, "unsealed_input", False))
    taxa_dir = getattr(args, "taxa_uncertainty", None) or getattr(args, "taxa_table", None)
    if sum(bool(x) for x in (args.em_uncertainty, args.counts, getattr(args, "taxa_table", None),
                             getattr(args, "taxa_uncertainty", None))) != 1:
        raise StepError("give exactly one of --em-uncertainty DIR, --taxa-uncertainty DIR, --taxa-table DIR or --counts FILE")
    if taxa_dir and args.features:
        raise StepError("--taxa-table / --taxa-uncertainty take features from the folder's features.tsv; leave out --features")
    if not taxa_dir and not args.features:
        raise StepError("--em-uncertainty and --counts need --features (features.tsv of the panel)")
    if taxa_dir:
        inp = taxa_inputs(args, Path(taxa_dir))
    elif args.em_uncertainty:
        folder = Path(args.em_uncertainty)
        rec = verify_em_folder(folder)
        arts = rec["artifacts"]
        opt = lambda n: str(folder / n) if n in arts else None
        boots, reals = _numbered(arts, "bootstrap"), _numbered(arts, "realizations")
        nb, nr = min(args.bootstrap_fits, len(boots)), min(args.realization_fits, len(reals))
        if nb < args.bootstrap_fits:
            log.warning("da-robustness: %d bootstrap table(s) available, %d requested", len(boots), args.bootstrap_fits)
        if nr < args.realization_fits:
            log.warning("da-robustness: %d realization table(s) available, %d requested", len(reals),
                        args.realization_fits)
        inp = Inputs(primary=str(folder / "em_expected_counts.tsv"), features=str(args.features),
                     metadata=str(args.metadata), unique=opt("unique_counts.tsv"),
                     bootstraps=[str(folder / k) for k in boots[:nb]], realizations=[str(folder / k) for k in reals[:nr]],
                     support=opt("viral_unique_read_support.tsv"), boot_abundance=opt("em_bootstrap_abundance.tsv"),
                     normalized=opt("normalized_abundance.tsv"), em_record=rec)
        for p in inp.paths():
            if Path(p).parent == folder or folder in Path(p).parents:
                inp.expected[p] = arts[str(Path(p).relative_to(folder))]
    else:
        inp = Inputs(primary=str(args.counts), features=str(args.features), metadata=str(args.metadata))
        inp.expected[inp.primary] = _sealed_sha(inp.primary, unsealed, "count tables")
        if args.bootstrap_fits or args.realization_fits:
            log.info("da-robustness: --counts has no bootstrap or realization tables; give --em-uncertainty for "
                     "the read-resampling analyses")
    if not taxa_dir:
        inp.expected[inp.features] = _sealed_sha(inp.features, unsealed, "feature tables")
    inp.expected[inp.metadata] = None
    if getattr(args, "resolution_table", None):
        inp.resolution = str(args.resolution_table)
        inp.expected[inp.resolution] = _sealed_sha(inp.resolution, True, "resolution tables")
    if getattr(args, "feature_subset", None):
        inp.subset = str(args.feature_subset)
        inp.expected[inp.subset] = subset_sha(inp.subset)
    return inp


def subset_sha(path) -> str | None:
    """--feature-subset: a list inside a folder this program wrote (a manifest, or a producer marker) is used only
    as sealed there (the manifest must list it with an unchanged checksum); a hand-made list elsewhere is accepted
    as it is, like the metadata (its sha256 is recorded in inputs_sha256 either way)."""
    root, _ = manifest.resolve_artifact(Path(path))
    if any((root / n).exists() for n in ("provenance.json", manifest.NAME)) or manifest.is_generated(root):
        return _sealed_sha(path, False, "feature lists")
    return None


def read_feature_subset(path) -> list[str]:
    """--feature-subset: one feature_id per line (first tab-separated field); blank and '#' lines are skipped."""
    ids = []
    with open(path) as fh:
        for line in fh:
            s = line.rstrip("\n").split("\t")[0].strip()
            if s and not s.startswith("#"):
                ids.append(s)
    return list(dict.fromkeys(ids))


# ------------------------------------------------------------------------------------------------ design

def prevalence_filter(counts: pd.DataFrame, cut: float) -> list[str]:
    """Features present (count > 0) in at least `cut` of the samples - applied ONCE, then given to every method."""
    prev = (counts > 0).mean(axis=1)
    return list(counts.index[prev >= cut - 1e-12])


def analysis_table(table: pd.DataFrame, features: list, samples: list, what: str) -> pd.DataFrame:
    """The analysis' table on the shared feature set; a feature without a read in it cannot be tested by any
    method and is left out for all of them."""
    miss_f = [f for f in features if f not in table.index]
    miss_s = [s for s in samples if s not in table.columns]
    if miss_f or miss_s:
        raise StepError(f"{what}: missing {'features ' + ', '.join(miss_f[:3]) if miss_f else ''}"
                        f"{' samples ' + ', '.join(miss_s[:3]) if miss_s else ''} of the primary table")
    t = table.loc[features, samples]
    return t[(t > 0).any(axis=1)]


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", str(name)) or "_"


@dataclass(frozen=True)
class Analysis:
    name: str
    kind: str                     # primary, unique, boot, real, loo, prv
    counts: Path
    metadata: Path
    left_out: str = ""
    n_features: int = 0


@dataclass(frozen=True)
class Job:
    method: str
    analysis: Analysis
    outdir: Path


def group_sizes(meta: pd.DataFrame, group: str) -> dict:
    g = meta[group].astype(str)
    g = g[~g.str.strip().isin(["", "NA"])]
    return {k: int(v) for k, v in g.value_counts().sort_index().items()}


def _command(rscript: str, job: Job, features: Path, args, reference: str | None = None) -> list[str]:
    """The R call of one fit. reference: the resolved reference level (resolve_reference), passed to EVERY fit so
    that all analyses estimate the same contrast (default: --reference-level)."""
    m, a = job.method, job.analysis
    reference = reference if reference is not None else args.reference_level
    cmd = [rscript, str(SCRIPTS[m]), "--counts", str(a.counts), "--metadata", str(a.metadata), "--group", args.group,
           "--outdir", str(job.outdir), "--alpha", str(args.alpha), "--p-adjust", args.p_adjust, "--threads", "1"]
    if m == "ancombc2":           # the shared filter is done; ANCOM-BC2's own prevalence / library filters are off
        cmd += ["--features", str(features), "--prv-cut", "0", "--lib-cut", "0", "--no-plots"]
        if getattr(args, "struc_zero", False):
            cmd.append("--struc-zero")
    else:
        cmd += ["--seed", str(args.seed)]
    if m == "aldex2":
        cmd += ["--mc-samples", str(args.mc_samples)]
    elif m == "maaslin3":
        cmd += ["--zero-threshold", str(getattr(args, "maaslin3_zero_threshold", 0.0))]
    if args.formula:
        cmd += ["--formula", args.formula]
    if reference:
        cmd += ["--reference-level", str(reference)]
    if args.rand_formula:         # aldex2.R notes that it ignores it (fixed effects only)
        cmd += ["--rand-formula", args.rand_formula]
    return cmd


def _new_status(job: Job) -> dict:
    return {"method": job.method, "analysis": job.analysis.name, "kind": job.analysis.kind,
            "left_out": job.analysis.left_out, "features_in": job.analysis.n_features, "status": "failed",
            "rows": 0, "message": ""}


def _finalize_job_result(job: Job, status: dict, stage: Path, outdir: Path) -> tuple[dict, pd.DataFrame | None]:
    try:
        if job.method == "ancombc2":
            res = ancombc2_to_standard(da.read_results(job.outdir / "ancombc2_results.tsv"))
        else:
            res = read_standard(job.outdir / "results.tsv")
    except (OSError, ValueError, KeyError) as e:
        status["message"] = f"unreadable result: {e}".replace(str(stage), str(outdir))
        return status, None
    write_tsv(job.outdir / "results.tsv", res)
    if not (job.outdir / "warnings.txt").exists():
        (job.outdir / "warnings.txt").write_text("none\n")
    status.update(status="ok", rows=len(res))
    return status, res


def _batch_row(job: Job, features: Path, args, reference: str | None = None) -> dict:
    m, a = job.method, job.analysis
    reference = reference if reference is not None else args.reference_level
    row = {
        "job_id": f"{m}__{a.name}",
        "outdir": str(job.outdir),
        "counts": str(a.counts),
        "metadata": str(a.metadata),
        "group": args.group,
        "formula": args.formula or "",
        "reference_level": str(reference) if reference else "",
        "rand_formula": args.rand_formula or "",
        "alpha": str(args.alpha),
        "p_adjust": args.p_adjust,
        "threads": "1",
    }
    if m == "ancombc2":
        row.update({"features": str(features), "prv_cut": "0", "lib_cut": "0", "no_plots": "1",
                    "struc_zero": "1" if getattr(args, "struc_zero", False) else "0"})
    else:
        row["seed"] = str(args.seed)
    if m == "aldex2":
        row["mc_samples"] = str(args.mc_samples)
    elif m == "maaslin3":
        row["zero_threshold"] = str(getattr(args, "maaslin3_zero_threshold", 0.0))
    return row


def _worker_error(proc: subprocess.CompletedProcess, stage: Path, outdir: Path) -> str:
    # The last lines of distinct R errors often contain the same "Execution halted" footer.
    lines = [line.strip() for line in (proc.stderr or "").splitlines() if line.strip()]
    return (f"exit {proc.returncode}: " + " | ".join(lines)).replace(str(stage), str(outdir))


def run_job(job: Job, rscript: str, features: Path, args, stage: Path, outdir: Path,
            reference: str | None = None) -> tuple[dict, pd.DataFrame | None]:
    """One method on one analysis table. Returns its fit_status row and its standard table (None when it failed)."""
    job.outdir.mkdir(parents=True, exist_ok=True)
    status = _new_status(job)
    try:
        p = subprocess.run(_command(rscript, job, features, args, reference), capture_output=True, text=True)
    except OSError as e:
        status["message"] = f"could not start Rscript: {e}"
        return status, None
    if p.returncode != 0:
        status["message"] = _worker_error(p, stage, outdir)
        log.warning("da-robustness: %s on %s failed (%s)", job.method, job.analysis.name, status["message"])
        return status, None
    return _finalize_job_result(job, status, stage, outdir)


def _run_batch(method: str, chunk: list[Job], batch_id: int | str, rscript: str, features: Path, args,
               stage: Path, outdir: Path, reference: str | None = None) -> list[tuple[Job, tuple[dict, pd.DataFrame | None]]]:
    """Run multiple analyses for one R method inside a single persistent R process."""
    import shutil

    for j in chunk:
        j.outdir.mkdir(parents=True, exist_ok=True)
    mpath = stage / "fits" / f"_batch_{method}_{batch_id}.tsv"
    rows = [_batch_row(j, features, args, reference) for j in chunk]
    try:
        proc, outcomes = da.run_r_batch(rscript, SCRIPTS[method], mpath, rows, subprocess.run)
    except OSError as e:
        out = []
        for j in chunk:
            st = _new_status(j)
            st["message"] = f"could not start Rscript: {e}"
            out.append((j, (st, None)))
        return out

    by_job: dict[int, tuple[dict, pd.DataFrame | None]] = {}
    missing_jobs: list[Job] = []
    for j in chunk:
        jid = f"{j.method}__{j.analysis.name}"
        if jid not in outcomes:
            missing_jobs.append(j)
            continue
        status = _new_status(j)
        r_status, r_msg = outcomes[jid]
        if r_status == "ok":
            by_job[id(j)] = _finalize_job_result(j, status, stage, outdir)
        else:
            status["message"] = f"exit 1: {r_msg}".replace(str(stage), str(outdir))
            log.warning("da-robustness: %s on %s failed (%s)", j.method, j.analysis.name, status["message"])
            by_job[id(j)] = (status, None)

    if missing_jobs:
        # The worker runs its rows in order, so the first unrecorded job is the one it died on: rerun that one
        # alone (its own error message), then the never-started rest in a fresh batch worker.
        proc_err = _worker_error(proc, stage, outdir)
        log.warning("da-robustness: %s batch %s left %d/%d job(s) unrecorded (%s); rerunning the first alone and "
                    "the rest as a new batch", method, batch_id, len(missing_jobs), len(chunk), proc_err)
        package_startup_failed = proc.returncode == 78 and any(
            line.startswith("R package initialization failed: ") for line in (proc.stderr or "").splitlines()
        )
        for j in missing_jobs:
            shutil.rmtree(j.outdir, ignore_errors=True)
        first, rest = missing_jobs[0], missing_jobs[1:]
        first.outdir.mkdir(parents=True, exist_ok=True)
        by_job[id(first)] = status, _ = run_job(first, rscript, features, args, stage, outdir, reference)
        if (not outcomes and package_startup_failed
                and status["status"] == "failed" and status["message"] == proc_err):
            for unrun in rest:
                failed = _new_status(unrun)
                failed["message"] = proc_err
                by_job[id(unrun)] = (failed, None)
        elif rest:
            for j, outcome in _run_batch(method, rest, f"{batch_id}r", rscript, features, args, stage, outdir,
                                         reference):
                by_job[id(j)] = outcome

    return [(j, by_job[id(j)]) for j in chunk]


def _execute_jobs(jobs: list[Job], rscript: str, features_path: Path, args, stage: Path,
                  outdir: Path, ref: str) -> list[tuple[dict, pd.DataFrame | None]]:
    """Run all DA jobs, using per-method persistent R batch workers when supported."""
    threads = max(1, int(args.threads))
    by_method: dict[str, list[Job]] = {}
    for j in jobs:
        by_method.setdefault(j.method, []).append(j)

    batch_tasks: list[tuple[str, list[Job], int]] = []
    single_jobs: list[Job] = []
    bid = 0
    for m, m_jobs in by_method.items():
        if len(m_jobs) >= 2 and da.supports_batch(rscript, SCRIPTS[m], subprocess.run):
            one = m == "linda" and len(m_jobs) <= 60 and not getattr(args, "rand_formula", None)
            n_chunks = 1 if one else max(1, min(len(m_jobs) // 2, threads))
            for i in range(n_chunks):
                chunk = m_jobs[i::n_chunks]
                if chunk:
                    batch_tasks.append((m, chunk, bid))
                    bid += 1
        else:
            single_jobs.extend(m_jobs)

    done_map: dict[int, tuple[dict, pd.DataFrame | None]] = {}
    with ThreadPoolExecutor(max_workers=threads) as ex:
        batch_futs = [
            ex.submit(_run_batch, m, ch, b, rscript, features_path, args, stage, outdir, ref)
            for m, ch, b in batch_tasks
        ]
        single_futs = {
            ex.submit(run_job, j, rscript, features_path, args, stage, outdir, ref): j
            for j in single_jobs
        }
        for fut in batch_futs:
            for j, outcome in fut.result():
                done_map[id(j)] = outcome
        for fut, j in single_futs.items():
            done_map[id(j)] = fut.result()
    return [done_map[id(j)] for j in jobs]


def missing_r_packages(rscript: str, methods) -> list[str]:
    pk = ", ".join(f'"{R_PACKAGES[m]}"' for m in methods)
    expr = f"x <- c({pk}); cat(x[!vapply(x, requireNamespace, logical(1), quietly = TRUE)], sep = '\\n')"
    p = subprocess.run([rscript, "-e", expr], capture_output=True, text=True)
    if p.returncode != 0:
        raise StepError(f"{rscript} could not check the R packages: {p.stderr.strip()[-300:]}")
    return [x for x in p.stdout.split() if x]


# ------------------------------------------------------------------------------------------------ statistics

def _index(df: pd.DataFrame) -> pd.DataFrame:
    return df.drop_duplicates(["feature_id", "term"]).set_index(["feature_id", "term"])


def resample_stability(primary: pd.DataFrame, fits: list, alpha: float, requested: int | None = None) -> pd.DataFrame:
    """Per (feature, term) of `primary`: n successful fits, median and 2.5/97.5 % of their effects, direction
    stability (share of fits whose effect has the primary's sign) and significance stability (share with
    q < alpha and the primary's sign). Not tested in a fit = neither. `fits` holds the standard tables of the
    SUCCESSFUL fits only; when fewer than half of the `requested` fits succeeded both stabilities are NaN (not
    assessed)."""
    idx = primary.index
    n = len(fits)
    out = pd.DataFrame(index=idx)
    out["n"] = n
    if n == 0:
        for c in ("effect_median", "effect_p2_5", "effect_p97_5", "direction_stability", "significance_stability"):
            out[c] = np.nan
        return out
    eff = pd.concat([_index(f)["effect"].rename(i) for i, f in enumerate(fits)], axis=1).reindex(idx)
    q = pd.concat([_index(f)["q"].rename(i) for i, f in enumerate(fits)], axis=1).reindex(idx)
    s0 = np.sign(primary["effect"])
    same = np.sign(eff).eq(s0, axis=0) & eff.notna() & (s0 != 0).to_numpy()[:, None]
    sig = q.lt(alpha) & q.notna() & same
    known = primary["effect"].notna()
    out["effect_median"] = eff.median(axis=1)
    out["effect_p2_5"] = eff.quantile(0.025, axis=1)
    out["effect_p97_5"] = eff.quantile(0.975, axis=1)
    out["direction_stability"] = (same.sum(axis=1) / n).where(known)
    out["significance_stability"] = sig.sum(axis=1) / n
    if requested is not None and 2 * n < requested:      # mostly failed fits: not assessed, never a pass
        out[["direction_stability", "significance_stability"]] = np.nan
    return out


def classify_concordance(signs: dict, significant: set, n_methods: int) -> str:
    """signs: {method: sign of its primary effect} of the methods that tested the feature; significant: methods
    with q < alpha. all_* = significant in every requested method."""
    if not significant:
        return "none"
    if len({signs[m] for m in significant}) > 1:
        return "conflicting_direction"
    if len(significant) == 1:
        return "single_method"
    if len(significant) >= n_methods:
        return "all_significant_same_direction"
    if 2 * len(significant) > n_methods:
        return "majority_significant_same_direction"
    return "partial_significant_same_direction"


def spearman(a: pd.Series, b: pd.Series) -> tuple[float, int]:
    both = a.notna() & b.notna()
    n = int(both.sum())
    if n < 3:
        return float("nan"), n
    ra, rb = a[both].rank().to_numpy(), b[both].rank().to_numpy()
    if ra.std() == 0 or rb.std() == 0:
        return float("nan"), n
    return float(np.corrcoef(ra, rb)[0, 1]), n


def concordance_table(primary: dict, methods: list, alpha: float, labels: dict) -> tuple[pd.DataFrame, list]:
    """cross_method_concordance.tsv rows and the pairwise Spearman header lines. primary: {method: standard table
    of its primary fit} (methods whose primary fit failed are absent: not tested)."""
    keys = list(dict.fromkeys(k for m in methods if m in primary for k in _index(primary[m]).index))
    idx = pd.MultiIndex.from_tuples(keys, names=["feature_id", "term"]) if keys else \
        pd.MultiIndex.from_tuples([], names=["feature_id", "term"])
    eff = {m: (_index(primary[m])["effect"].reindex(idx) if m in primary else pd.Series(np.nan, index=idx))
           for m in methods}
    qv = {m: (_index(primary[m])["q"].reindex(idx) if m in primary else pd.Series(np.nan, index=idx))
          for m in methods}
    rows = []
    for k in idx:
        signs = {m: float(np.sign(eff[m][k])) for m in methods if np.isfinite(eff[m][k])}
        sig = {m for m in signs if np.isfinite(qv[m][k]) and qv[m][k] < alpha}
        row = {"feature_id": k[0], "label": labels.get(k[0], k[0]), "term": k[1], "n_methods_tested": len(signs),
               "n_methods_significant": len(sig), "methods_significant": ",".join(m for m in methods if m in sig)}
        for m in methods:
            row[f"sign_{m}"] = signs.get(m, np.nan)
            row[f"effect_{m}"] = eff[m][k]
            row[f"q_{m}"] = qv[m][k]
        row["direction_agreement"] = bool(signs) and len(set(signs.values())) == 1 and 0.0 not in signs.values()
        row["concordance"] = classify_concordance(signs, sig, len(methods))
        rows.append(row)
    cols = ["feature_id", "label", "term", "n_methods_tested", "n_methods_significant", "methods_significant",
            *[f"{p}_{m}" for m in methods for p in ("sign", "effect", "q")], "direction_agreement", "concordance"]
    table = pd.DataFrame(rows, columns=cols)
    header = []
    for i, a in enumerate(methods):
        for b in methods[i + 1:]:
            r, n = spearman(eff[a], eff[b])
            header.append(f"Spearman rank correlation of primary effects, {a} vs {b}: "
                          f"{'NA' if np.isnan(r) else f'{r:.3f}'} over {n} feature x term pairs tested by both")
    return table, header


def max_single_sample_share(abund: pd.DataFrame, groups: pd.Series) -> pd.Series:
    """Per feature: the largest share of one group's total (normalized) abundance contributed by a single sample
    (1.0 = everything in that group comes from one sample)."""
    out = pd.Series(np.nan, index=abund.index)
    for g in groups.unique():
        cols = [s for s in groups.index[groups == g] if s in abund.columns]
        if not cols:
            continue
        sub = abund[cols]
        tot = sub.sum(axis=1)
        share = (sub.max(axis=1) / tot).where(tot > 0)
        out = pd.concat([out, share], axis=1).max(axis=1)
    return out


def zero_group_after_leaving_out(counts: pd.DataFrame, groups: pd.Series, ref: str, term_levels: dict,
                                 gone) -> pd.Series:
    """Per (feature, term): True when one group of the term (the reference or the term's level) has reads of the
    feature in `counts` but none once the samples `gone` are left out, i.e. the left-out samples held every
    non-zero count of that group. counts: feature x sample (the fitted samples); groups: sample -> level;
    term_levels: {term: level}."""
    gone = set(gone)
    keys, vals = [], []
    for term, lv in term_levels.items():
        z = pd.Series(False, index=counts.index)
        for g in (ref, lv):
            ss = [s for s in counts.columns if groups.get(s) == g]
            rest = [s for s in ss if s not in gone]
            before = counts[ss].sum(axis=1) > 0
            after = counts[rest].sum(axis=1) > 0 if rest else pd.Series(False, index=counts.index)
            z |= before & ~after
        keys += [(f, term) for f in counts.index]
        vals += z.tolist()
    return pd.Series(vals, index=pd.MultiIndex.from_tuples(keys, names=["feature_id", "term"]), dtype=bool)


def _flags(values: pd.Series, assessed: pd.Series) -> list:
    """True / False where assessed, None (written NA) elsewhere: an object column, never 1.0 / 0.0."""
    return [bool(v) if a else None for v, a in zip(values, assessed)]


def replicate_rows(method: str, primary: pd.DataFrame, loo: list, alpha: float, labels: dict,
                   zero_group: dict | None = None) -> pd.DataFrame:
    """Long leave-one-out rows plus one SUMMARY row per (feature, term). loo: [(left_out, standard table)] of the
    successful leave-one-out fits; zero_group: {left_out: bool Series by (feature_id, term)} from
    zero_group_after_leaving_out.

    A fit with no effect for a feature whose left-out sample/unit held every non-zero count of one group of the
    term (zero_group) is that unit DRIVING the call: it is listed in drivers and loo_zero_group, counts as not same
    direction and not significant, and makes single_sample_driven true when the primary is significant. A fit with
    no effect for any other reason is untestable, not assessed: listed in loo_untestable and left out of the
    stabilities and drivers. Direction is assessed where the fit has an effect, significance where it has a q
    (each stability over its own eligible fits); a stability needs at least half of the leave-one-out fits
    eligible, else it is NaN (and replicate_consistency false). Untestable rows export significant and
    same_direction as NA."""
    p = _index(primary)
    s0 = np.sign(p["effect"])
    psig = p["q"].lt(alpha) & p["q"].notna()
    no = pd.Series(False, index=p.index)
    long, cols = [], {k: [] for k in ("same", "sig", "dir_ok", "sig_ok", "zero", "untest")}
    for left, res in loo:
        r = _index(res).reindex(p.index)
        eff_ok, q_ok = r["effect"].notna(), r["q"].notna()
        z = (zero_group or {}).get(left)
        zero = (z.reindex(p.index, fill_value=False).astype(bool) if z is not None else no) & ~eff_ok
        same = (np.sign(r["effect"]) == s0) & eff_ok & (s0 != 0)
        sig = r["q"].lt(alpha) & q_ok & same
        dir_ok, sig_ok = eff_ok | zero, q_ok | zero
        for k, v in (("same", same), ("sig", sig), ("dir_ok", dir_ok), ("sig_ok", sig_ok), ("zero", zero),
                     ("untest", ~eff_ok & ~zero)):
            cols[k].append(v.rename(left))
        long.append(pd.DataFrame({"method": method, "feature_id": p.index.get_level_values(0),
                                  "term": p.index.get_level_values(1), "left_out": left,
                                  "effect": r["effect"].to_numpy(), "q": r["q"].to_numpy(),
                                  "significant": _flags(sig, sig_ok), "same_direction": _flags(same, dir_ok)}))
    n = len(loo)
    summ = pd.DataFrame({"method": method, "feature_id": p.index.get_level_values(0),
                         "term": p.index.get_level_values(1), "left_out": "SUMMARY",
                         "effect": p["effect"].to_numpy(), "q": p["q"].to_numpy(),
                         "significant": _flags(psig, p["q"].notna()), "same_direction": None, "loo_n": n})
    if n:
        m = {k: pd.concat(v, axis=1) for k, v in cols.items()}
        n_dir, n_sig = m["dir_ok"].sum(axis=1), m["sig_ok"].sum(axis=1)
        enough = lambda k: k.where((k > 0) & (2 * k >= n))                 # at least half of the fits eligible
        listed = lambda frame: [",".join(frame.columns[row]) for row in frame.to_numpy(dtype=bool)]
        summ["loo_n_untestable"] = m["untest"].sum(axis=1).to_numpy()
        summ["loo_untestable"] = listed(m["untest"])
        summ["loo_zero_group"] = listed(m["zero"])
        summ["loo_direction_stability"] = (m["same"].sum(axis=1) / enough(n_dir)).where(p["effect"].notna()).to_numpy()
        summ["loo_significance_stability"] = (m["sig"].sum(axis=1) / enough(n_sig)).to_numpy()
        lost = (m["sig_ok"] & ~m["sig"]) | m["zero"]
        drivers = [d if s else "" for d, s in zip(listed(lost), psig.to_numpy())]
        summ["single_sample_driven"] = [bool(psig[k]) and bool(d) for k, d in zip(p.index, drivers)]
        summ["drivers"] = drivers
    else:
        summ["loo_n_untestable"] = 0
        summ["loo_untestable"] = ""
        summ["loo_zero_group"] = ""
        summ["loo_direction_stability"] = np.nan
        summ["loo_significance_stability"] = np.nan
        summ["single_sample_driven"] = False
        summ["drivers"] = ""
    summ["mde_80"] = (z_mde80(alpha) * p["se"]).to_numpy()
    out = pd.concat([*long, summ], ignore_index=True)
    out.insert(2, "label", out["feature_id"].map(lambda f: labels.get(f, f)))
    return out


def classify_cv(cv: float) -> str:
    if cv is None or not np.isfinite(cv):
        return "not_assessed"
    return "stable" if cv <= CV_STABLE else ("moderate" if cv <= CV_MODERATE else "unstable")


@dataclass(frozen=True)
class GroupUniqueSupport:
    """Per-(feature_id, term) and per-level unique-vs-EM support without string-sentinel keys."""
    by_term: dict[tuple[str, str], tuple[bool, str, str]] = field(default_factory=dict)
    u_zero: dict[str, pd.Series] = field(default_factory=dict)
    em_only: dict[str, pd.Series] = field(default_factory=dict)
    all_levels: list[str] = field(default_factory=list)

    def __bool__(self) -> bool:
        return bool(self.all_levels) or bool(self.by_term)

    def __contains__(self, key: object) -> bool:
        return key in self.by_term

    def __getitem__(self, key: tuple[str, str]) -> tuple[bool, str, str]:
        return self.by_term[key]

    def __iter__(self):
        return iter(self.by_term)

    def __len__(self) -> int:
        return len(self.by_term)

    def get(self, key: tuple[str, str], default=None):
        return self.by_term.get(key, default)

    def keys(self):
        return self.by_term.keys()

    def items(self):
        return self.by_term.items()

    def values(self):
        return self.by_term.values()


def group_unique_support(primary: pd.DataFrame, unique: pd.DataFrame | None, selected: list,
                         cohort: list, cgroups: pd.Series, ref: str, level_terms: dict) -> GroupUniqueSupport:
    """Per (feature_id, term): whether any tested group has zero observed unique reads while EM primary is nonzero.

    Returns a `GroupUniqueSupport` container (falsy when `unique` is None / not assessed).
    """
    if unique is None or not len(cohort):
        return GroupUniqueSupport()
    p = primary.reindex(index=selected, columns=cohort, fill_value=0.0)
    u = unique.reindex(index=selected, columns=cohort, fill_value=0.0)
    all_levels = [str(lv) for lv in dict.fromkeys(cgroups.reindex(cohort).astype(str).str.strip()) if lv]
    u_zero, em_only = {}, {}
    for lv in all_levels:
        s_lv = [s for s in cohort if str(cgroups.at[s]).strip() == lv]
        uz = (u[s_lv] == 0).all(axis=1) if s_lv else pd.Series(True, index=selected)
        pnz = (p[s_lv] != 0).any(axis=1) if s_lv else pd.Series(False, index=selected)
        u_zero[lv] = uz
        em_only[lv] = uz & pnz
    by_term: dict[tuple[str, str], tuple[bool, str, str]] = {}
    for t in list(level_terms):
        lvs = [lv for lv in (ref, level_terms[t]) if lv in u_zero]
        for f in selected:
            uz_g = [lv for lv in lvs if bool(u_zero[lv].at[f])]
            eo_g = [lv for lv in lvs if bool(em_only[lv].at[f])]
            by_term[(f, t)] = (bool(eo_g), ",".join(uz_g), ",".join(eo_g))
    return GroupUniqueSupport(by_term=by_term, u_zero=u_zero, em_only=em_only, all_levels=all_levels)


def _lookup_group_unique(info: GroupUniqueSupport, feature_id: str, term: str) -> tuple[bool | str, str, str]:
    """Look up `(unique_zero_in_group, unique_zero_groups, em_only_groups)` for one (feature_id, term)."""
    if not info:
        return "not_assessed", "not_assessed", "not_assessed"
    if (feature_id, term) in info:
        return info[(feature_id, term)]
    uz_g = [lv for lv in info.all_levels if feature_id in info.u_zero[lv].index and bool(info.u_zero[lv].at[feature_id])]
    eo_g = [lv for lv in info.all_levels if feature_id in info.em_only[lv].index and bool(info.em_only[lv].at[feature_id])]
    return bool(eo_g), ",".join(uz_g), ",".join(eo_g)


def ancombc2_structural_zero_lookup(sz_path: Path, group: str, ref: str, level_terms: dict,
                                    selected: list) -> dict[tuple[str, str], bool]:
    """Per (feature_id, term): whether ANCOM-BC2 --struc-zero flagged the feature in a tested group."""
    if not sz_path.is_file():
        return {}
    sz = _read_tsv(sz_path)
    if "feature_id" not in sz or sz.empty:
        return {}
    sz = sz[sz["feature_id"].isin(selected)].drop_duplicates("feature_id").set_index("feature_id")
    unknown = pd.Series(pd.NA, index=sz.index, dtype="boolean")

    def flags(column):
        if column not in sz:
            return unknown
        logicals = {"TRUE": True, "FALSE": False, "1": True, "0": False}
        return sz[column].astype(str).str.strip().str.upper().map(logicals).astype("boolean")

    levels = {ref, *level_terms.values()}
    level_flags = {lv: flags(f"structural_zero ({group} = {lv})") for lv in levels}
    any_flag = flags("flagged_by_ancombc2")
    # With >2 levels a global positive flag does not identify the affected contrast.
    fallback = any_flag if len(levels) == 2 else any_flag.where(~any_flag)
    out = {}
    for term, lv in level_terms.items():
        contrast = (level_flags[ref] | level_flags[lv]).fillna(fallback)
        out.update({(f, term): bool(value) for f, value in contrast.dropna().items()})
    return out


def conclude(sig_signs: dict, stability: dict, assignment: str, abundance: str,
             replicate_consistent: bool, unique_zero_in_group: bool = False,
             em_only_groups: str = "", ancombc2_structural_zero: bool = False,
             core_methods: tuple | set | None = None) -> tuple[str, list]:
    """The printed rule (CONCLUSION_RULE). sig_signs: {method: sign} of the methods with q < alpha at the primary
    analysis; stability: {method: {boot_direction_stability, real_direction_stability,
    boot_significance_stability, real_significance_stability}}. When core_methods is given (e.g. when optional
    maaslin3 is added alongside ANCOM-BC2/ALDEx2/LinDA), high_confidence gates on core_methods while still recording
    non-core support in cross_method_concordance. Returns (conclusion, unmet conditions)."""
    if not sig_signs:
        return "not_significant", ["no method has q < alpha at the primary analysis"]
    if core_methods is not None:
        core_set = set(core_methods)
        sig_eval = {m: s for m, s in sig_signs.items() if m in core_set}
    else:
        sig_eval = sig_signs
    why = []
    if core_methods is not None and not sig_eval:
        why.append("significant only in optional non-core method(s): " + ", ".join(sorted(sig_signs)))
    elif len(sig_eval) < 2:
        why.append("significant in fewer than 2 methods")
    if len(set(sig_eval.values())) > 1:
        why.append("the significant methods disagree in direction")
    for m in sig_eval:
        st = stability.get(m, {})
        for key, lim in (("boot_direction_stability", DIRECTION_MIN), ("real_direction_stability", DIRECTION_MIN),
                         ("boot_significance_stability", SIGNIFICANCE_MIN),
                         ("real_significance_stability", SIGNIFICANCE_MIN)):
            v = st.get(key, np.nan)
            if v is None or not np.isfinite(v):
                why.append(f"{m} {key} not assessed")
            elif v < lim:
                why.append(f"{m} {key} {v:.2f} < {lim}")
    if assignment == "low":
        why.append("assignment_confidence low")
    if abundance == "unstable":
        why.append("abundance_stability unstable")
    if not replicate_consistent:
        why.append("replicate_consistency false")
    if unique_zero_in_group:
        where = f" ({em_only_groups})" if em_only_groups else ""
        why.append(f"unique_zero_in_group{where}: no unique reads in a tested group; EM count relies on shared reads")
    if ancombc2_structural_zero:
        why.append("structural_zero: absent in a tested group (flagged by ANCOM-BC2 --struc-zero)")
    return ("high_confidence" if not why else "exploratory"), why


# ------------------------------------------------------------------------------------------------ unit level, shares

@lru_cache(maxsize=32)
def _sign_patterns(n: int) -> np.ndarray:
    """All 2^n sign vectors (rows) of length n."""
    bits = (np.arange(1 << n)[:, None] >> np.arange(n)) & 1
    return (1 - 2 * bits).astype(float)


@lru_cache(maxsize=32)
def _labelings(n: int, n1: int) -> np.ndarray:
    """Every choice of n1 of n units as the second condition (rows of indices)."""
    return np.array(list(itertools.combinations(range(n), n1)), dtype=int).reshape(-1, n1)


def unit_exact_test_detail(values, paired: bool, labels=None, seed: int = 1) -> tuple[float, float, str]:
    """Two-sided permutation test over units. Returns (p, minimum attainable p, 'exact' / 'monte_carlo' / '').
    Units whose value is not finite are left out (the finite pairs / unit means only).

    paired: values = per-unit differences (condition - reference); statistic |mean|; every one of the 2^n sign
    flips is equally likely under H0 (no effect within units); minimum p = 2 / 2^n (the all-flipped pattern is as
    extreme as the observed one). Unpaired: values = unit means, labels 1 = condition, 0 = reference; statistic
    |mean(1) - mean(0)| over all C(n, n1) relabelings; minimum p = 2 / C(n, n1) for equal groups (the mirror
    labeling ties), else 1 / C(n, n1). Beyond EXACT_ENUM_MAX patterns: Monte Carlo with EXACT_MC_DRAWS draws,
    p = (1 + k) / (1 + draws), whose minimum is max(design minimum, 1 / (draws + 1))."""
    v = np.asarray(values, dtype=float)
    ok = np.isfinite(v)
    lab = np.asarray(labels).astype(bool)[ok] if labels is not None else None
    v = v[ok]
    n = len(v)
    if n == 0:
        return float("nan"), float("nan"), ""
    tol = 1e-9 * max(1.0, float(np.abs(v).max()))
    rng = np.random.default_rng([seed, 23, n])
    mc_min = 1.0 / (EXACT_MC_DRAWS + 1)
    if paired:
        total = 2.0 ** n
        obs = abs(v.mean())
        p_min = min(1.0, 2.0 / total)
        if total <= EXACT_ENUM_MAX:
            return float(np.mean(np.abs(_sign_patterns(n) @ v) / n >= obs - tol)), p_min, "exact"
        s = rng.choice((1.0, -1.0), size=(EXACT_MC_DRAWS, n))
        p = (1 + int(np.sum(np.abs(s @ v) / n >= obs - tol))) / (1 + EXACT_MC_DRAWS)
        return p, max(p_min, mc_min), "monte_carlo"
    n1 = int(lab.sum())
    n0 = n - n1
    if n1 == 0 or n0 == 0:
        return float("nan"), float("nan"), ""
    obs = abs(v[lab].mean() - v[~lab].mean())
    total = math.comb(n, n1)
    tot = v.sum()
    p_min = min(1.0, (2.0 if n1 == n0 else 1.0) / total)
    if total <= EXACT_ENUM_MAX:
        s1 = v[_labelings(n, n1)].sum(axis=1)
        return float(np.mean(np.abs(s1 / n1 - (tot - s1) / n0) >= obs - tol)), p_min, "exact"
    idx = np.argsort(rng.random((EXACT_MC_DRAWS, n)), axis=1)[:, :n1]
    s1 = v[idx].sum(axis=1)
    p = (1 + int(np.sum(np.abs(s1 / n1 - (tot - s1) / n0) >= obs - tol))) / (1 + EXACT_MC_DRAWS)
    return p, max(p_min, mc_min), "monte_carlo"


def _blank(x) -> bool:
    return str(x).strip() in ("", "NA", "nan")


R_LOGICAL = {"T", "F", "TRUE", "FALSE", "true", "false", "True", "False"}
_R_NUMBER = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?")


def _r_missing(x) -> bool:
    """The R scripts' is_missing(): NA or, after trimming, '' / 'NA'."""
    return x is None or (isinstance(x, float) and np.isnan(x)) or str(x).strip() in ("", "NA")


def _r_number_label(text: str) -> str:
    """as.character() of the number R's read.delim makes of `text` (15 significant digits)."""
    v = float(text)
    return str(int(v)) if v.is_integer() and abs(v) < 1e15 else format(v, ".15g")


def resolve_reference(values, reference_level: str | None = None, column_values=None) -> tuple[str, list]:
    """(reference level, other levels) as the R scripts code the group: read.delim converts a column whose
    non-blank values are all numbers to numeric (levels ordered numerically) and one of T/F/TRUE/FALSE values to
    logical; any other column stays text and factor() orders it by the locale's collation, which Python cannot
    know. values: the group values of the fitted samples; column_values: the whole column as R reads it (type
    conversion looks at every row; default `values`). Raises when R would rename the labels (the model terms would
    not match), when reference_level is not a level, and when no reference_level is given and the collations
    disagree on the first text level."""
    levels = list(dict.fromkeys(str(x).strip() for x in values if not _r_missing(x)))
    if len(levels) < 2:
        raise StepError(f"the group column has {len(levels)} level(s) in the fitted samples; it needs at least two")
    col = [str(x).strip() for x in (values if column_values is None else column_values) if str(x).strip()]
    if col and all(v in R_LOGICAL for v in col):
        if not set(levels) <= {"TRUE", "FALSE"}:
            raise StepError(f"R reads the group labels {', '.join(levels)} as logical TRUE / FALSE, so its model terms "
                            "would not match them; relabel the groups (e.g. 'yes' / 'no')")
        order = sorted(levels)                                         # FALSE < TRUE, as R's factor of a logical
    elif col and all(_R_NUMBER.fullmatch(v) for v in col):
        bad = [v for v in levels if _r_number_label(v) != v]
        if bad:
            raise StepError(f"R reads the group column as numbers, so the label(s) {', '.join(bad[:3])} become "
                            f"{', '.join(_r_number_label(v) for v in bad[:3])} and the model terms would not match; "
                            "relabel the groups (e.g. with a letter prefix)")
        order = sorted(levels, key=float)
    else:
        order = sorted(levels)
        if reference_level is None:
            firsts = {min(levels),                                                   # C / codepoint collation
                      min(levels, key=lambda s: (s.casefold(), s.swapcase())),       # case-insensitive (en_US)
                      min(levels, key=lambda s: (re.sub(r"[^0-9A-Za-z]", "", s).casefold(), s.swapcase(), s))}
            if len(firsts) > 1:
                raise StepError(f"R orders the text group labels ({', '.join(levels)}) by the locale's collation, "
                                f"which may put {' or '.join(sorted(firsts))} first; give --reference-level so that "
                                "every fit and the unit / share checks use the same contrast")
    if reference_level is None:
        ref = order[0]
    else:
        ref = str(reference_level).strip()
        if ref not in levels:
            raise StepError(f"--reference-level {reference_level} is not a level of the group column in the fitted "
                            f"samples ({', '.join(order)})")
    return ref, [lv for lv in order if lv != ref]


def model_variables(columns, group: str, formula: str | None, rand_formula: str | None) -> list[str]:
    """Metadata columns named in --formula (default: the group) and --rand-formula, as R's all.vars() finds them:
    identifiers or `backquoted` names that are metadata columns."""
    cols = set(columns)
    found = [group]
    for text in (formula or group, rand_formula or ""):
        for quoted, name in re.findall(r"`([^`]+)`|([A-Za-z.][A-Za-z0-9._]*)", str(text)):
            v = quoted or name
            if v in cols:
                found.append(v)
    return list(dict.fromkeys(found))


def fitted_cohort(meta: pd.DataFrame, variables) -> list[str]:
    """Samples the R scripts keep: every model variable non-missing (ALDEx2 ignores --rand-formula and may keep a
    sample with a missing random-effect variable; the unit / share checks follow ANCOM-BC2 and LinDA)."""
    keep = pd.Series(True, index=meta.index)
    for v in variables:
        if v in meta.columns:
            keep &= ~meta[v].map(_r_missing)
    return list(meta["sample"][keep])


def unit_design(meta: pd.DataFrame, group: str, unit: str, ref: str, level: str) -> str:
    """paired (every unit has samples of both conditions), unpaired (every unit has one condition, both conditions
    present) or mixed / none (no unit-level test)."""
    sub = meta[meta[group].isin([ref, level]) & ~meta[unit].map(_blank)]
    if sub.empty:
        return "none"
    has = sub.groupby(unit)[group].agg(lambda x: frozenset(x))
    both = sum(1 for s in has if len(s) == 2)
    if both == len(has):
        return "paired"
    if both == 0 and len({next(iter(s)) for s in has}) == 2:
        return "unpaired"
    return "mixed"


def sample_shares(counts: pd.DataFrame) -> pd.DataFrame:
    """feature x sample: count / sample total of the table (NaN for a sample without reads)."""
    tot = counts.sum(axis=0)
    return counts / tot.where(tot > 0)


def _log2_ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log2(np.asarray(a, dtype=float) / np.asarray(b, dtype=float))


def _welch(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """Welch t of mean(y) - mean(x), its df and two-sided p (NaN with < 2 per side or no spread)."""
    if len(x) < 2 or len(y) < 2:
        return (float("nan"),) * 3
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    if vx + vy <= 0:
        return (float("nan"),) * 3
    t = (y.mean() - x.mean()) / math.sqrt(vx + vy)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    return t, df, em.two_sided_p(t, df)


def unit_level(counts: pd.DataFrame, selected: list, meta: pd.DataFrame, group: str, unit: str, ref: str,
               levels: list, labels: dict, seed: int = 1) -> tuple[pd.DataFrame, dict]:
    """unit_level.tsv rows (per feature x term x unit, plus one SUMMARY row) and per-term info (design, n_units,
    minimum attainable p, share change per feature for share_check). counts: the whole table (after
    --feature-subset) on the analysed samples; CPM and shares use its sample totals."""
    share_all = sample_shares(counts)
    share = share_all.loc[selected]
    lcpm = np.log10(share * 1e6 + UNIT_PSEUDO_CPM)
    parts, info = [], {}
    nan_s = pd.Series(np.nan, index=share.index)
    mean_of = lambda df, ss: df[ss].mean(axis=1) if ss else nan_s
    for lv in levels:
        term = f"{group}{lv}"
        design = unit_design(meta, group, unit, ref, lv)
        if design not in ("paired", "unpaired"):
            info[term] = {"design": design}
            log.warning("da-robustness: unit-level summary for %s not computed: the design by %s is %s", term, unit,
                        design)
            continue
        sub = meta[meta[group].isin([ref, lv]) & ~meta[unit].map(_blank)]
        units = list(dict.fromkeys(sub[unit]))
        per = {u: (list(sub["sample"][(sub[unit] == u) & (sub[group] == ref)]),
                   list(sub["sample"][(sub[unit] == u) & (sub[group] == lv)])) for u in units}
        Lr = pd.DataFrame({u: mean_of(lcpm, r) for u, (r, _) in per.items()})
        Ll = pd.DataFrame({u: mean_of(lcpm, l) for u, (_, l) in per.items()})
        Sr = pd.DataFrame({u: mean_of(share, r) for u, (r, _) in per.items()})
        Sl = pd.DataFrame({u: mean_of(share, l) for u, (_, l) in per.items()})
        n = len(units)
        summ = pd.DataFrame(index=share.index)
        if design == "paired":
            D = Ll - Lr
            SF = pd.DataFrame(_log2_ratio(Sl, Sr), index=share.index, columns=units)
            eff_mean = D.mean(axis=1)
            summ["unit_effect_median"] = D.median(axis=1)
            sign0 = np.sign(eff_mean)
            same = np.sign(D).eq(sign0, axis=0).sum(axis=1).where(sign0 != 0, 0)
            tests = [unit_exact_test_detail(D.loc[f].to_numpy(), True, seed=seed) for f in share.index]
            n_f = D.notna().sum(axis=1)                      # finite pairs: SD, t, df and denominators alike
            sd = D.std(axis=1, ddof=1)
            t = (eff_mean / (sd / np.sqrt(n_f.where(n_f > 1)))).where((sd > 0) & (n_f > 1))
            summ["unit_t"], summ["unit_t_df"] = t, (n_f - 1).where(n_f > 1).astype(float)
            summ["unit_t_p"] = [em.two_sided_p(x, k - 1) if np.isfinite(x) else np.nan for x, k in zip(t, n_f)]
            test_name = "sign-flip over units (paired)"
            share_lfc = SF.median(axis=1)
            share_basis = f"median over {unit} of the per-{unit} log2 share change (paired)"
            unit_share = {f: ";".join(f"{u}={_fmt(SF.loc[f, u], 3)}" for u in units) for f in share.index}
            unit_effect, unit_slfc = D, SF
        else:
            ru = [u for u, (r, _) in per.items() if r]
            lu = [u for u, (_, l) in per.items() if l]
            mr, ml = Lr[ru].mean(axis=1), Ll[lu].mean(axis=1)
            eff_mean = ml - mr
            summ["unit_effect_median"] = eff_mean
            sign0 = np.sign(eff_mean)
            up_l = np.sign(Ll[lu].sub(mr, axis=0)).eq(sign0, axis=0).sum(axis=1)
            up_r = np.sign(-Lr[ru].sub(ml, axis=0)).eq(sign0, axis=0).sum(axis=1)
            same = (up_l + up_r).where(sign0 != 0, 0)
            lab = np.array([0] * len(ru) + [1] * len(lu))
            tests = [unit_exact_test_detail(np.r_[Lr.loc[f, ru].to_numpy(), Ll.loc[f, lu].to_numpy()], False, lab,
                                            seed) for f in share.index]
            n_f = Lr[ru].notna().sum(axis=1) + Ll[lu].notna().sum(axis=1)
            fin = lambda a: a[np.isfinite(a)]
            w = [_welch(fin(Lr.loc[f, ru].to_numpy()), fin(Ll.loc[f, lu].to_numpy())) for f in share.index]
            summ["unit_t"], summ["unit_t_df"], summ["unit_t_p"] = ([x[i] for x in w] for i in range(3))
            test_name = "label permutation over units (unpaired)"
            share_lfc = pd.Series(_log2_ratio(Sl[lu].mean(axis=1), Sr[ru].mean(axis=1)), index=share.index)
            share_basis = f"condition means of the {unit} mean shares (unpaired)"
            unit_share = {f: "" for f in share.index}
            unit_effect = pd.DataFrame(np.nan, index=share.index, columns=units)
            unit_slfc = unit_effect
        summ["unit_effect_mean"] = eff_mean
        summ["n_units_same_direction"] = same.astype(int)
        summ["n_units"] = n_f.astype(int)
        summ["units_same_direction"] = [f"{k}/{m}" for k, m in zip(summ["n_units_same_direction"], summ["n_units"])]
        summ["unit_exact_p"] = [p for p, _, _ in tests]
        summ["unit_exact_p_min"] = [m for _, m, _ in tests]
        summ["unit_p_method"] = [k for _, _, k in tests]
        summ["exact_test"] = [test_name + ("; Monte Carlo, %d draws (not exact)" % EXACT_MC_DRAWS
                                           if k == "monte_carlo" else "; exact enumeration" if k == "exact" else "")
                              for _, _, k in tests]
        base = lambda u: {"feature_id": list(share.index), "label": [labels.get(f, f) for f in share.index],
                          "term": term, "design": design, "unit": u}
        for u, (r, l) in per.items():
            parts.append(pd.DataFrame({**base(u), "n_ref": len(r), "n_level": len(l),
                                       "log10cpm_ref": Lr[u].to_numpy(), "log10cpm_level": Ll[u].to_numpy(),
                                       "share_ref": Sr[u].to_numpy(), "share_level": Sl[u].to_numpy(),
                                       "unit_effect": unit_effect[u].to_numpy(),
                                       "share_log2fc": unit_slfc[u].to_numpy()}))
        parts.append(pd.DataFrame({**base("SUMMARY"), "n_ref": sum(len(r) for r, _ in per.values()),
                                   "n_level": sum(len(l) for _, l in per.values()),
                                   "share_log2fc": share_lfc.to_numpy(),
                                   **{c: summ[c].to_numpy() for c in summ.columns}}))
        mc = bool((summ["unit_p_method"] == "monte_carlo").any())
        info[term] = {"design": design, "n_units": n, "p_min": float(np.nanmin(summ["unit_exact_p_min"]))
                      if summ["unit_exact_p_min"].notna().any() else float("nan"),
                      "test": test_name + (f"; Monte Carlo ({EXACT_MC_DRAWS} draws) where the patterns exceed "
                                           f"{EXACT_ENUM_MAX}" if mc else "; exact enumeration"),
                      "monte_carlo": mc, "share_log2fc": share_lfc,
                      "share_basis": share_basis, "unit_share": unit_share}
    if not parts:
        return pd.DataFrame(), info
    out = pd.concat(parts, ignore_index=True)
    order = {f: i for i, f in enumerate(selected)}
    out["_o"] = out["feature_id"].map(order)
    out = out.sort_values(["term", "_o"], kind="stable").drop(columns="_o").reset_index(drop=True)
    return out, info


def _agrees(effect, direction):
    if not (np.isfinite(effect) and np.isfinite(direction)) or effect == 0 or direction == 0:
        return None
    return bool(np.sign(effect) == direction)


def share_check(counts: pd.DataFrame, selected: list, meta: pd.DataFrame, group: str, ref: str, levels: list,
                unit_info: dict, prim: dict, methods: list, alpha: float, labels: dict) -> pd.DataFrame:
    """share_check.tsv: per feature x term the share change between the conditions and whether each method's
    primary effect has its sign. The share change is the per-unit median (paired units), the change of the
    condition means of unit means (unpaired units), else of the sample means."""
    share = sample_shares(counts).loc[selected]
    g = meta.set_index("sample")[group].astype(str)
    small = math.log2(SHARE_SMALL_FOLD)
    pidx = {m: _index(prim[m]) for m in methods if m in prim}
    rows = []
    for lv in levels:
        term = f"{group}{lv}"
        m_ref = share[[s for s in share.columns if g.get(s) == ref]].mean(axis=1)
        m_lv = share[[s for s in share.columns if g.get(s) == lv]].mean(axis=1)
        ui = unit_info.get(term, {})
        if "share_log2fc" in ui:
            lfc, basis, per_unit = ui["share_log2fc"], ui["share_basis"], ui["unit_share"]
        else:
            lfc = pd.Series(_log2_ratio(m_lv, m_ref), index=share.index)
            basis, per_unit = "condition means of the sample shares", {}
        for f in selected:
            x = float(lfc[f])
            direction = float(np.sign(x)) if not np.isnan(x) else np.nan
            row = {"feature_id": f, "label": labels.get(f, f), "term": term, "share_basis": basis,
                   "mean_share_ref": m_ref[f], "mean_share_level": m_lv[f], "share_log2fc": x,
                   "share_fold_change": 2.0 ** x if np.isfinite(x) else (np.inf if x > 0 else
                                                                         (0.0 if x < 0 else np.nan)),
                   "unit_share_log2fc": per_unit.get(f, ""), "share_direction": direction,
                   "share_change_lt_1.5x": (bool(abs(x) < small) if not np.isnan(x) else None)}
            sig, agree = [], {}
            for m in methods:
                k = (f, term)
                eff = float(pidx[m].loc[k, "effect"]) if m in pidx and k in pidx[m].index else np.nan
                q = float(pidx[m].loc[k, "q"]) if m in pidx and k in pidx[m].index else np.nan
                row[f"effect_{m}"], row[f"q_{m}"] = eff, q
                row[f"share_direction_agrees_{m}"] = agree[m] = _agrees(eff, direction)
                if np.isfinite(q) and q < alpha and np.isfinite(eff):
                    sig.append(m)
            considered = [agree[m] for m in (sig or methods) if agree[m] is not None]
            row["methods_significant"] = ",".join(sig)
            row["share_direction_agrees"] = all(considered) if considered else None
            rows.append(row)
    return pd.DataFrame(rows)


def integer_totals(table: pd.DataFrame) -> pd.Series:
    """Per sample the read total integerize_counts keeps: the column sum rounded half up."""
    return np.floor(table.sum(axis=0) + 0.5)


def integerize_counts(table: pd.DataFrame, seed: int, stream: int = 0) -> pd.DataFrame:
    """Integer counts with each sample's total preserved (integer_totals): every count is floored, and the reads
    left over go one each to the cells with the largest fractional parts, ties broken at random with
    numpy.random.default_rng([seed, 19, stream, column index]). Integer tables come back unchanged. Unlike
    cell-wise rounding, many small EM shares (four cells of 0.5) keep their reads (two)."""
    out = {}
    target = integer_totals(table)
    for j, s in enumerate(table.columns):
        x = table[s].to_numpy(dtype=float)
        fl = np.floor(x)
        r = int(target[s] - fl.sum())
        if r > 0:
            rng = np.random.default_rng([int(seed), 19, int(stream), j])
            order = np.lexsort((rng.random(len(x)), -(x - fl)))
            fl[order[:r]] += 1
        out[s] = fl
    return pd.DataFrame(out, index=table.index)


def rarefy(table: pd.DataFrame, depth: int, rng: np.random.Generator) -> pd.DataFrame:
    """Every column (sample) drawn without replacement down to `depth` reads (integer counts, total >= depth)."""
    out = {}
    for s in table.columns:
        c = table[s].to_numpy().astype(np.int64)
        out[s] = rng.multivariate_hypergeometric(c, depth) if c.sum() > depth else c
    return pd.DataFrame(out, index=table.index).astype(float)


def _fmt(x, nd=3) -> str:
    try:
        x = float(x)
    except (TypeError, ValueError):
        return str(x)
    return f"{x:.{nd}g}" if np.isfinite(x) else "NA"


# ------------------------------------------------------------------------------------------------ CLI

def add_arguments_robustness(p) -> None:
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--em-uncertainty", metavar="DIR",
                     help="sealed em-uncertainty folder: primary = em_expected_counts.tsv, plus unique-only, "
                          "bootstrap and realization tables")
    src.add_argument("--taxa-table", metavar="DIR",
                     help="sealed taxa-table folder made with --per-read --assign em (or its merged/ folder after "
                          "--merge-panel, or a taxa-uncertainty folder): primary = counts.tsv over ALL reads "
                          "(classified + panel), plus unique_counts.tsv and imputations; bootstrap tables when "
                          "given a taxa-uncertainty folder")
    src.add_argument("--taxa-uncertainty", metavar="DIR",
                     help="sealed taxa-uncertainty folder (full-sample read bootstrap and realizations)")
    src.add_argument("--counts", help="a single count table (primary only; no read-resampling analyses)")
    p.add_argument("--features", help="features.tsv of the panel (feature_id, label, parent_feature); needed with "
                                      "--em-uncertainty / --counts, taken from the folder with --taxa-table")
    p.add_argument("--metadata", required=True, help="TSV with a 'sample' column, the group column and covariates")
    p.add_argument("--group", required=True, help="metadata column that holds the groups to compare")
    p.add_argument("--formula", help="fixed-effects formula, e.g. 'group + batch' (default: the group column)")
    p.add_argument("--reference-level", help="group used as the baseline")
    p.add_argument("--rand-formula", metavar="'(1|unit)'",
                   help="random effects (ANCOM-BC2 and LinDA; ALDEx2 has none and fits the fixed effects only)")
    p.add_argument("--unit", help="metadata column (e.g. plant): leave out one unit at a time instead of one sample")
    p.add_argument("--methods", default=",".join(METHODS),
                   help="comma list of ancombc2, aldex2, linda, maaslin3 (default: ancombc2,aldex2,linda)")
    p.add_argument("--maaslin3-zero-threshold", type=float, default=0.0,
                   help="counts <= threshold are treated as absent in MaAsLin 3 TSS/LOG and prevalence models "
                        "(default 0.0: count > 0; set e.g. 0.999999 to require >= 1 read)")
    p.add_argument("--maaslin3-in-conclusion", action="store_true",
                   help="include optional MaAsLin 3 inside the high_confidence gate (default: abundance goes into "
                        "concordance while high_confidence stays anchored to ANCOM-BC2/ALDEx2/LinDA)")
    p.add_argument("--prv-cut", type=float, default=0.10,
                   help="shared prevalence filter: keep features with a count > 0 in at least this share of samples "
                        "of the primary table (the methods' own filters are off)")
    p.add_argument("--prv-cuts", default="0.25,0.5", help="alternative prevalence cuts refitted on the primary table "
                                                          "('' for none)")
    p.add_argument("--bootstrap-fits", type=int, default=None,
                   help=f"bootstrap tables refitted (<= available; default {BOOTSTRAP_FITS_DEFAULT})")
    p.add_argument("--realization-fits", type=int, default=10, help="posterior realizations refitted (<= available)")
    p.add_argument("--resolution-table", help="multi_resolution_robustness.tsv from da-resolutions")
    p.add_argument("--feature-subset", metavar="FILE",
                   help="one feature_id per line: restrict the table to these features before everything else "
                        "(e.g. bacteria only), so shares and rarefaction use the subset total")
    p.add_argument("--rarefy-depth", type=int, default=0, metavar="N",
                   help="also refit the primary analysis on tables rarefied without replacement to N reads of the "
                        "tested features per sample (counts rounded; samples below N left out); 0 = off (default)")
    p.add_argument("--rarefy-seeds", type=int, default=20, help="rarefied tables (one per seed) with --rarefy-depth")
    p.add_argument("--struc-zero", action="store_true",
                   help="with ANCOM-BC2: pass --struc-zero to ancombc2.R (off by default)")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--p-adjust", default="BH", help="multiple-testing adjustment of every method (per term; default BH, as `da`)")
    p.add_argument("--mc-samples", type=int, default=128, help="ALDEx2 Monte-Carlo Dirichlet instances")
    p.add_argument("--seed", type=int, default=1, help="seed of ALDEx2 and LinDA (ANCOM-BC2 uses its fixed seed)")
    p.add_argument("-t", "--threads", type=int, default=1, help="fits run in parallel (one R process each)")
    p.add_argument("-o", "--outdir", default="da_robustness")
    p.add_argument("--rscript", help="Rscript of the R environment (default: $UNCLASSIFIED_META_RSCRIPT, then PATH)")
    p.add_argument("--unsealed-input", action="store_true",
                   help="use tables that carry no manifest (made by hand) as they are")


def add_arguments_resolutions(p) -> None:
    p.add_argument("--run", action="append", required=True, metavar="LABEL=DIR",
                   help="a da-robustness output folder at one clustering resolution, e.g. 98=da_rob_98 (repeat)")
    p.add_argument("--parent-column", default="parent_feature",
                   help="column of each run's features.used.tsv that names the parent (feature_id when empty)")
    p.add_argument("-o", "--outdir", default="da_resolutions")


def _parse_methods(text: str) -> list[str]:
    ms = [m.strip().lower() for m in str(text).split(",") if m.strip()]
    bad = [m for m in ms if m not in ALL_METHODS]
    if bad or not ms:
        raise StepError(f"--methods: unknown {', '.join(bad) or '(none)'}; choose from {', '.join(ALL_METHODS)}")
    return list(dict.fromkeys(ms))


def _parse_cuts(text: str) -> list[float]:
    out = []
    for x in str(text or "").split(","):
        if x.strip():
            v = float(x)
            if not 0 <= v <= 1:
                raise StepError(f"--prv-cuts: {v} is not a share between 0 and 1")
            out.append(v)
    return list(dict.fromkeys(out))


def _guard(outdir: Path, inputs, command: str):
    from .io_utils import folder_lock, preflight
    preflight(command, inputs, owned_dirs=[outdir])
    for sub in ("fits", "figures"):
        if (outdir / sub).is_symlink():
            raise StepError(f"{outdir / sub} is a link; {command} writes its files inside the output folder itself")
    return folder_lock(outdir, command)


def main_robustness(args) -> int:
    """`da-robustness`: checks the output folder against the inputs, locks it, runs everything, seals it."""
    outdir = Path(args.outdir)
    ins = [x for x in (args.em_uncertainty, getattr(args, "taxa_table", None), args.counts, args.features,
                       args.metadata, getattr(args, "resolution_table", None),
                       getattr(args, "feature_subset", None)) if x]
    with _guard(outdir, ins, "da-robustness"):
        run_robustness(args)
    return 0


def main_resolutions(args) -> int:
    outdir = Path(args.outdir)
    runs = _parse_runs(args.run)
    with _guard(outdir, [d for _, d in runs], "da-resolutions"):
        run_resolutions(args)
    return 0


# ------------------------------------------------------------------------------------------------ da-robustness

def run_robustness(args) -> Path:
    from .io_utils import make_staging_dir, remove_staging_dir
    methods = _parse_methods(args.methods)
    cuts = _parse_cuts(args.prv_cuts)
    if not 0 <= args.prv_cut <= 1:
        raise StepError("--prv-cut must be a share between 0 and 1")
    da.check_formula(args.formula, "--formula")
    da.check_formula(args.rand_formula, "--rand-formula")
    _bootstrap_default(args)
    if args.threads < 1 or args.mc_samples < 1 or args.bootstrap_fits < 0 or args.realization_fits < 0:
        raise StepError("--threads and --mc-samples must be >= 1; --bootstrap-fits / --realization-fits >= 0")
    if getattr(args, "rarefy_depth", 0) < 0 or (getattr(args, "rarefy_depth", 0) > 0
                                                and getattr(args, "rarefy_seeds", 20) < 1):
        raise StepError("--rarefy-depth must be >= 0 (0 = off) and --rarefy-seeds >= 1")
    zthr = float(getattr(args, "maaslin3_zero_threshold", 0.0))
    if not math.isfinite(zthr) or zthr < 0:
        raise StepError("--maaslin3-zero-threshold must be a finite number >= 0")
    inp = collect_inputs(args)
    rscript = da.find_rscript(args.rscript)
    missing = missing_r_packages(rscript, methods)
    if missing:
        raise StepError(f"{rscript} lacks the R package(s) {', '.join(missing)}; install environment-r.yml or "
                        "drop the method from --methods")
    outdir = Path(args.outdir)
    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "da-robustness")
    stage = make_staging_dir(outdir, "da-robustness")
    try:
        cp = manifest.private_copies({p: inp.expected.get(p) for p in inp.paths()}, stage / "inputs")
        made, record = _analyse(args, inp, cp, methods, cuts, rscript, stage, outdir)
        _publish(stage, outdir, made, previous, record, inp.paths(), "da-robustness")
    finally:
        remove_staging_dir(stage)
    return outdir / "robustness_summary.tsv"


def _analyse(args, inp: Inputs, cp: dict, methods: list, cuts: list, rscript: str, stage: Path, outdir: Path):
    alpha = float(args.alpha)
    work = stage / "work"
    work.mkdir()
    primary = read_counts(cp[inp.primary])
    n_subset = None
    if inp.subset:                     # before everything: prevalence, shares and rarefaction see the subset only
        ids = read_feature_subset(cp[inp.subset])
        keep = [f for f in primary.index if f in set(ids)]
        absent = [f for f in ids if f not in set(primary.index)]
        if absent:
            log.warning("da-robustness: %d --feature-subset id(s) not in the primary table: %s", len(absent),
                        ", ".join(absent[:5]))
        if len(keep) < 2:
            raise StepError(f"--feature-subset keeps {len(keep)} feature(s) of the primary table; nothing to test")
        primary = primary.loc[keep]
        n_subset = len(keep)
        log.info("da-robustness: --feature-subset keeps %d of %d listed feature(s)", len(keep), len(ids))
    feats = _read_tsv(cp[inp.features], ("feature_id", "label", "parent_feature"))
    if "feature_id" not in feats.columns:
        raise StepError(f"{inp.features} has no feature_id column")
    meta = pd.read_csv(cp[inp.metadata], sep="\t", dtype=str, keep_default_na=False)   # every column as text
    for col in ("sample", args.group, *([args.unit] if args.unit else [])):
        if col not in meta.columns:
            raise StepError(f"{inp.metadata} has no column '{col}'")
    if meta["sample"].duplicated().any():
        raise StepError(f"{inp.metadata}: duplicate sample names")
    no_counts = [s for s in meta["sample"] if s not in primary.columns]
    if no_counts:
        log.warning("da-robustness: metadata samples without counts left out: %s", ", ".join(no_counts))
    meta = meta[meta["sample"].isin(primary.columns)].reset_index(drop=True)
    samples = list(meta["sample"])
    if len(samples) < 4:
        raise StepError(f"{len(samples)} sample(s) with counts and metadata; differential abundance needs more")
    extra = [s for s in primary.columns if s not in set(samples)]
    if extra:
        log.warning("da-robustness: samples with counts but not in the metadata left out: %s", ", ".join(extra))
    sizes = group_sizes(meta, args.group)
    # the samples the R fits keep (no missing model variable) and ONE reference level, passed to every fit
    model_vars = model_variables(meta.columns, args.group, args.formula, args.rand_formula)
    cohort = fitted_cohort(meta, model_vars)
    if len(cohort) < len(samples):
        log.warning("da-robustness: the fits leave out %d sample(s) with a missing value in %s: %s; the unit-level "
                    "and share checks use the fitted samples only", len(samples) - len(cohort), ", ".join(model_vars),
                    ", ".join(s for s in samples if s not in set(cohort)))
    cmeta = meta[meta["sample"].isin(cohort)].reset_index(drop=True)
    ref, other_levels = resolve_reference(cmeta[args.group], args.reference_level, meta[args.group])
    log.info("da-robustness: reference level %s for every fit (%s)", ref,
             ", ".join(f"{args.group}{lv}" for lv in other_levels))
    selected = prevalence_filter(primary[samples], args.prv_cut)
    if len(selected) < 2:
        raise StepError(f"{len(selected)} feature(s) pass --prv-cut {args.prv_cut}; nothing to test")
    log.info("da-robustness: %d of %d features pass the shared prevalence filter (%s)", len(selected), len(primary),
             args.prv_cut)
    fi = feats.drop_duplicates("feature_id").set_index("feature_id")
    unknown = [f for f in selected if f not in fi.index]
    if unknown:
        log.warning("da-robustness: %d tested feature(s) are not in %s (no label): %s", len(unknown), inp.features,
                    ", ".join(unknown[:5]))
    used = fi.reindex(selected).reset_index()
    if "label" not in used.columns:
        used["label"] = np.nan
    used["label"] = used["label"].where(used["label"].notna() & (used["label"].astype(str) != ""), used["feature_id"])
    write_tsv(stage / "features.used.tsv", used)
    labels = dict(zip(used["feature_id"], used["label"].astype(str)))
    meta_path = stage / "metadata.used.tsv"
    meta.to_csv(meta_path, sep="\t", index=False)

    # ---- analysis tables (all on the shared feature set)
    analyses: list[Analysis] = []

    def add(name, kind, table, mpath=meta_path, smp=samples, left=""):
        t = analysis_table(table, selected, smp, name)
        f = work / f"{name}.tsv"
        t.reset_index().to_csv(f, sep="\t", index=False, float_format="%.6f")
        analyses.append(Analysis(name, kind, f, mpath, left, len(t)))

    add("primary", "primary", primary)
    unique_counts_df = read_counts(cp[inp.unique]) if inp.unique else None
    if unique_counts_df is not None:
        add("unique", "unique", unique_counts_df)
    for i, b in enumerate(inp.bootstraps, 1):
        add(f"boot_{i:03d}", "boot", read_counts(cp[b]))
    for i, r in enumerate(inp.realizations, 1):
        add(f"real_{i:03d}", "real", read_counts(cp[r]))
    if args.unit:
        units = [u for u in dict.fromkeys(meta[args.unit]) if u.strip() not in ("", "NA")]
        drop = [(u, list(meta["sample"][meta[args.unit] == u])) for u in units]
    else:
        drop = [(s, [s]) for s in samples]
    seen, loo_gone = set(), {}
    for left, gone in drop:
        loo_gone[left] = gone
        name = f"loo_{_safe(left)}"
        while name in seen:
            name += "_"
        seen.add(name)
        keep = meta[~meta["sample"].isin(gone)]
        mp = work / f"{name}.metadata.tsv"
        keep.to_csv(mp, sep="\t", index=False)
        add(name, "loo", primary, mp, list(keep["sample"]), left)
    for c in cuts:
        if c <= args.prv_cut:
            log.warning("da-robustness: --prv-cuts %s is not above --prv-cut %s (same features as primary)", c,
                        args.prv_cut)
        keep_f = [f for f in prevalence_filter(primary[samples], c) if f in set(selected)]
        if len(keep_f) < 2:
            log.warning("da-robustness: prevalence cut %s leaves %d feature(s); not fitted", c, len(keep_f))
            continue
        t = primary.loc[keep_f, samples]
        f = work / f"prv_{c:g}.tsv"
        t.reset_index().to_csv(f, sep="\t", index=False, float_format="%.6f")
        analyses.append(Analysis(f"prv_{c:g}", "prv", f, meta_path, "", len(t)))
    rare_record = None
    depth = int(getattr(args, "rarefy_depth", 0) or 0)
    if depth > 0:                      # depth-robust check: the primary fit on rarefied tables, one per seed
        base = primary.loc[selected, samples]
        tot = integer_totals(base)     # integerize_counts keeps these totals, so the check does not depend on k
        dropped = [s for s in samples if tot[s] < depth]
        if dropped:
            log.warning("da-robustness: --rarefy-depth %d leaves out %d sample(s) with fewer reads of the tested "
                        "features: %s", depth, len(dropped), ", ".join(dropped))
        rkeep = meta[~meta["sample"].isin(dropped)]
        rsizes = group_sizes(rkeep[rkeep["sample"].isin(cohort)], args.group)
        # the primary contrast is pinned (reference passed to every fit): a level left with < 2 samples is
        # dropped from the rarefied fits and its term is not assessed; without the reference none is
        lost = [lv for lv in [ref, *other_levels] if rsizes.get(lv, 0) < 2]
        lost_terms = {}
        for lv in lost:
            why = (f"reference level {ref} lost to rarefaction" if lv == ref else f"level {lv} lost to rarefaction")
            for t in ([f"{args.group}{x}" for x in other_levels] if lv == ref else [f"{args.group}{lv}"]):
                lost_terms.setdefault(t, why)
        if lost:
            log.warning("da-robustness: --rarefy-depth %d leaves fewer than 2 samples in %s; not assessed: %s", depth,
                        ", ".join(lost), ", ".join(f"{t} ({w})" for t, w in lost_terms.items()))
        rkeep = rkeep[~rkeep[args.group].astype(str).str.strip().isin(lost)]
        n_seeds = int(args.rarefy_seeds)
        fitted = ref not in lost and len(lost_terms) < len(other_levels) and len(rkeep) >= 4
        if not fitted:
            lost_terms = {f"{args.group}{x}": lost_terms.get(f"{args.group}{x}", f"{len(rkeep)} sample(s) left at the "
                                                             "depth") for x in other_levels}
        else:
            rmeta = work / "rare.metadata.tsv"
            rkeep.to_csv(rmeta, sep="\t", index=False)
            for k in range(1, n_seeds + 1):
                rng = np.random.default_rng([int(args.seed), 17, k])
                cols = list(rkeep["sample"])
                add(f"rare_{k:03d}", "rare", rarefy(integerize_counts(base[cols], int(args.seed), k), depth, rng),
                    rmeta, cols)
        rare_record = {"depth": depth, "seeds": n_seeds if fitted else 0, "dropped_samples": dropped,
                       "seed_rule": "numpy.random.default_rng([seed, 17, k]) for rarefied table k",
                       "integerization": "per sample: floor, then the remaining reads (column total rounded half up) "
                                         "to the largest fractional parts, ties by numpy.random.default_rng([seed, "
                                         "19, k, sample index])",
                       "samples_per_group": group_sizes(rkeep, args.group), "levels_dropped": lost,
                       "not_assessed_terms": lost_terms}

    # ---- fits
    jobs = [Job(m, a, stage / "fits" / f"{m}__{a.name}") for m in methods for a in analyses]
    log.info("da-robustness: %d fits (%d methods x %d analyses) on %d thread(s)", len(jobs), len(methods),
             len(analyses), args.threads)
    features_path = stage / "features.used.tsv"
    done = _execute_jobs(jobs, rscript, features_path, args, stage, outdir, ref)
    status = pd.DataFrame([s for s, _ in done])
    results = {(j.method, j.analysis.name): r for j, (s, r) in zip(jobs, done) if r is not None}
    levels = [str(x) for x in meta[args.group].dropna().unique()]
    terms_of = lambda r: r[r["term"].astype(str).map(lambda t: is_group_term(t, args.group, levels))]
    results = {k: terms_of(v) for k, v in results.items()}
    by_kind = {}
    for a in analyses:
        by_kind.setdefault(a.kind, []).append(a)
    prim = {m: results[(m, "primary")] for m in methods if (m, "primary") in results}
    if not prim:
        raise StepError("every method failed on the primary table; see the warnings above")
    level_terms = {f"{args.group}{lv}": lv for lv in other_levels}
    for m, r in prim.items():          # the unit / share checks name the terms the same way as the fits
        missing_t = [t for t in level_terms if t not in set(r["term"].astype(str))]
        if missing_t:
            raise StepError(f"{m}: the primary results have no term {', '.join(missing_t)} (reference level {ref}; "
                            f"terms fitted: {', '.join(sorted(set(r['term'].astype(str)))) or 'none'}); the group "
                            "levels in R differ from the metadata, so the contrasts cannot be matched")

    # ---- per-method stability
    stab_rows, rare_rows = [], []
    stability_lookup = {}
    for m in methods:
        if m not in prim:
            continue
        p = _index(prim[m])
        ok = lambda kind: [results[(m, a.name)] for a in by_kind.get(kind, []) if (m, a.name) in results]
        bs = resample_stability(p, ok("boot"), alpha, len(by_kind.get("boot", [])))
        rs = resample_stability(p, ok("real"), alpha, len(by_kind.get("real", [])))
        un = _index(results[(m, "unique")]).reindex(p.index) if (m, "unique") in results else None
        prv_ok = [_index(results[(m, a.name)]).reindex(p.index) for a in by_kind.get("prv", [])
                  if (m, a.name) in results]
        if prv_ok:
            filt = pd.concat([(r["q"] < alpha).rename(i) for i, r in enumerate(prv_ok)], axis=1).all(axis=1)
        else:
            filt = pd.Series(np.nan, index=p.index, dtype=object)
        defn = p["effect_definition"]
        df = pd.DataFrame({
            "method": m, "feature_id": p.index.get_level_values(0),
            "label": [labels.get(f, f) for f in p.index.get_level_values(0)], "term": p.index.get_level_values(1),
            "effect_definition": defn.to_numpy(), "primary_effect": p["effect"].to_numpy(),
            "primary_se": p["se"].to_numpy(), "primary_q": p["q"].to_numpy(),
            "primary_significant": (p["q"] < alpha).to_numpy(),
            "boot_n": bs["n"].to_numpy(), "boot_effect_median": bs["effect_median"].to_numpy(),
            "boot_effect_p2_5": bs["effect_p2_5"].to_numpy(), "boot_effect_p97_5": bs["effect_p97_5"].to_numpy(),
            "boot_direction_stability": bs["direction_stability"].to_numpy(),
            "boot_significance_stability": bs["significance_stability"].to_numpy(),
            "real_n": rs["n"].to_numpy(), "real_direction_stability": rs["direction_stability"].to_numpy(),
            "real_significance_stability": rs["significance_stability"].to_numpy(),
            "unique_effect": un["effect"].to_numpy() if un is not None else np.nan,
            "unique_q": un["q"].to_numpy() if un is not None else np.nan,
            "filter_significant_all": filt.to_numpy(), "mi_note": MI_NOTE})
        stab_rows.append(df)
        for _, r in df.iterrows():
            stability_lookup[(m, r["feature_id"], r["term"])] = r
        if rare_record:
            ra = resample_stability(p, ok("rare"), alpha, len(by_kind.get("rare", [])))
            na_terms = rare_record["not_assessed_terms"]
            gone_t = p.index.get_level_values(1).isin(list(na_terms))
            for c in ("effect_median", "effect_p2_5", "effect_p97_5", "direction_stability", "significance_stability"):
                ra.loc[gone_t, c] = np.nan     # the contrast was not estimated: not assessed, never 'not tested'
            rare_rows.append(pd.DataFrame({
                "method": m, "feature_id": p.index.get_level_values(0),
                "label": [labels.get(f, f) for f in p.index.get_level_values(0)],
                "term": p.index.get_level_values(1), "primary_effect": p["effect"].to_numpy(),
                "primary_q": p["q"].to_numpy(), "primary_significant": (p["q"] < alpha).to_numpy(),
                "rare_n": ra["n"].to_numpy(), "rare_effect_median": ra["effect_median"].to_numpy(),
                "rare_effect_p2_5": ra["effect_p2_5"].to_numpy(), "rare_effect_p97_5": ra["effect_p97_5"].to_numpy(),
                "rare_direction_stability": ra["direction_stability"].to_numpy(),
                "rare_significance_stability": ra["significance_stability"].to_numpy(),
                "rare_not_assessed": [na_terms.get(t, "") for t in p.index.get_level_values(1)]}))
    stability = pd.concat(stab_rows, ignore_index=True)
    rarefied = pd.concat(rare_rows, ignore_index=True) if rare_rows else None
    rare_lookup = ({(r["method"], r["feature_id"], r["term"]): r for _, r in rarefied.iterrows()}
                   if rarefied is not None else {})

    concord, rho = concordance_table(prim, methods, alpha, labels)

    # ---- replicate sensitivity
    groups = meta.set_index("sample")[args.group]
    abund = (read_counts(cp[inp.normalized]) if inp.normalized else primary / primary.sum(axis=0) * 1e6)
    abund = abund.reindex(index=selected, columns=[s for s in samples if s in abund.columns])
    share = max_single_sample_share(abund, groups)
    n_per_group = ";".join(f"{k}={v}" for k, v in sizes.items())
    cgroups = cmeta.set_index("sample")[args.group].astype(str).str.strip()
    zero_group = {left: zero_group_after_leaving_out(primary.loc[selected, cohort], cgroups, ref, level_terms, gone)
                  for left, gone in loo_gone.items()}
    rep_parts = []
    for m in methods:
        if m not in prim:
            continue
        loo = [(a.left_out, results[(m, a.name)]) for a in by_kind.get("loo", []) if (m, a.name) in results]
        rep_parts.append(replicate_rows(m, prim[m], loo, alpha, labels, zero_group))
    replicate = pd.concat(rep_parts, ignore_index=True)
    replicate["n_per_group"] = np.where(replicate["left_out"] == "SUMMARY", n_per_group, "")
    replicate["max_single_sample_share"] = np.where(replicate["left_out"] == "SUMMARY",
                                                    replicate["feature_id"].map(share), np.nan)
    summ_rep = replicate[replicate["left_out"] == "SUMMARY"].set_index(["method", "feature_id", "term"])

    # ---- unit-level evidence and the share (load / depth) check; neither enters the conclusion rule
    # on the fitted samples (cohort), with the reference level every fit used
    table = primary[cohort]
    umeta = cmeta.assign(**{args.group: cgroups.reindex(cmeta["sample"]).to_numpy()})
    unit_long, unit_info = (unit_level(table, selected, umeta, args.group, args.unit, ref, other_levels, labels,
                                       int(args.seed)) if args.unit else (pd.DataFrame(), {}))
    unit_summary = ({(r["feature_id"], r["term"]): r for _, r in unit_long[unit_long["unit"] == "SUMMARY"].iterrows()}
                    if len(unit_long) else {})
    shares = sample_shares(table)
    share_tab = share_check(table, selected, umeta, args.group, ref, other_levels, unit_info, prim, methods, alpha,
                            labels)
    share_lookup = ({(r["feature_id"], r["term"]): r for _, r in share_tab.iterrows()} if len(share_tab) else {})

    # ---- the separate dimensions and the rule
    conf = {}
    if inp.support:
        sup = _read_tsv(cp[inp.support])
        if "assignment_confidence" in sup.columns:
            conf = dict(zip(sup["feature_id"], sup["assignment_confidence"].astype(str)))
    taxa_support = None
    if inp.taxa_record and unique_counts_df is not None and not inp.support:          # --taxa-table without taxa-uncertainty
        taxa_support = taxa_assignment_support(primary.loc[selected], unique_counts_df, feats, samples)
        conf = dict(zip(taxa_support["feature_id"], taxa_support["assignment_confidence"]))
    group_uniq_info = group_unique_support(primary, unique_counts_df, selected, cohort, cgroups, ref, level_terms)
    sz_path = stage / "fits" / "ancombc2__primary" / "structural_zeros.tsv"
    use_sz = getattr(args, "struc_zero", False) and "ancombc2" in prim and sz_path.is_file()
    sz_info = ancombc2_structural_zero_lookup(sz_path, args.group, ref, level_terms, selected) if use_sz else {}
    cv = {}
    if inp.boot_abundance:
        ba = _read_tsv(cp[inp.boot_abundance], ("feature_id", "sample"))
        if {"boot_cv", "sample"} <= set(ba.columns):
            ba = ba[ba["sample"].isin(samples)]
            cv = pd.to_numeric(ba["boot_cv"], errors="coerce").groupby(ba["feature_id"]).median().to_dict()
    res_stab = {}
    if inp.resolution:
        rt = _read_tsv(cp[inp.resolution], ("parent", "term"))
        if {"parent", "term", "resolution_stability"} <= set(rt.columns):
            res_stab = {(a, b): c for a, b, c in zip(rt["parent"], rt["term"], rt["resolution_stability"])}
    parent = _parents(used)
    core_only = ("maaslin3" in methods and any(m in METHODS for m in methods)
                 and not getattr(args, "maaslin3_in_conclusion", False))
    core_gate = METHODS if core_only else None
    summary_rows = []
    for _, c in concord.iterrows():
        f, t = c["feature_id"], c["term"]
        sig = {m: c[f"sign_{m}"] for m in methods if isinstance(c["methods_significant"], str)
               and m in c["methods_significant"].split(",")}
        sig_for_gate = ({m: s for m, s in sig.items() if m in METHODS} if core_only else sig)
        stab = {m: stability_lookup[(m, f, t)] for m in methods if (m, f, t) in stability_lookup}
        stab_d = {m: {k: s[k] for k in ("boot_direction_stability", "real_direction_stability",
                                         "boot_significance_stability", "real_significance_stability")}
                  for m, s in stab.items()}
        stab_for_rep = ({m: v for m, v in stab.items() if m in METHODS} if core_only else stab)
        reps = [summ_rep.loc[(m, f, t)] for m in (sig_for_gate or stab_for_rep or stab)
                if (m, f, t) in summ_rep.index]
        rep_ok = bool(reps) and all(r["loo_n"] == len(loo_gone)            # a failed leave-one-out fit is no pass
                                    and not bool(r["single_sample_driven"]) and np.isfinite(r["loo_direction_stability"])
                                    and r["loo_direction_stability"] >= LOO_DIRECTION_MIN for r in reps)
        assign = conf.get(f, "not_assessed")
        med_cv = cv.get(f, np.nan)
        ab = classify_cv(med_cv)
        rs = res_stab.get((parent.get(f, f), t), "not_assessed")
        uz_flag, uz_groups, eo_groups = _lookup_group_unique(group_uniq_info, f, t)
        uz_guard = uz_flag is True
        group_term = next((part for part in t.split(":") if part in level_terms), t)
        sz_flag = sz_info.get((f, group_term), "not_assessed")
        sz_guard = sz_flag is True
        conclusion, why = conclude(sig, stab_d, assign, ab, rep_ok, unique_zero_in_group=uz_guard,
                                   em_only_groups=eo_groups, ancombc2_structural_zero=sz_guard,
                                   core_methods=core_gate)
        basis = []
        if c["concordance"] in CONCORDANCE_CLASSES[:3]:
            basis.append("method agreement")
        if (sig_for_gate and all(np.isfinite(stab_d.get(m, {}).get(k, np.nan)) and stab_d[m][k] >= DIRECTION_MIN
                                 for m in sig_for_gate for k in ("boot_direction_stability", "real_direction_stability"))):
            basis.append("effect-direction stability")
        if assign in ("high", "moderate"):
            basis.append("read-assignment stability")
        if rs == "stable":
            basis.append("clustering-resolution stability")
        if rep_ok:
            basis.append("biological replicate consistency")
        support = "; ".join(f"{m}: effect={_fmt(c[f'effect_{m}'])} ({SCALE[m]}) q={_fmt(c[f'q_{m}'], 2)}"
                            for m in sig) or "none"
        u = unit_summary.get((f, t))
        sc = share_lookup.get((f, t))
        if rare_record and t in rare_record["not_assessed_terms"]:
            rare_support = f"not_assessed ({rare_record['not_assessed_terms'][t]})"
        elif rare_record:
            share2 = lambda x: f"{x:.2f}" if np.isfinite(x) else "NA"
            rare_support = "; ".join(
                f"{m}: sig {share2(rare_lookup[(m, f, t)]['rare_significance_stability'])}, "
                f"dir {share2(rare_lookup[(m, f, t)]['rare_direction_stability'])}"
                for m in (sig or stab) if (m, f, t) in rare_lookup) or "not_tested"
        else:
            rare_support = "not_assessed"
        unit_cols = {"unit_effect_median": u["unit_effect_median"] if u is not None else np.nan,
                     "units_same_direction": u["units_same_direction"] if u is not None else "",
                     "unit_exact_p": u["unit_exact_p"] if u is not None else np.nan,
                     "unit_exact_p_min": u["unit_exact_p_min"] if u is not None else np.nan,
                     "unit_p_method": u["unit_p_method"] if u is not None else "",
                     "share_direction_agrees": sc["share_direction_agrees"] if sc is not None else None,
                     "share_change_lt_1.5x": sc["share_change_lt_1.5x"] if sc is not None else None,
                     "rarefied_support": rare_support}
        summary_rows.append({"feature_id": f, "label": c["label"], "term": t, "assignment_confidence": assign,
                             "unique_zero_in_group": uz_flag, "unique_zero_groups": uz_groups,
                             "em_only_groups": eo_groups, "ancombc2_structural_zero": sz_flag,
                             "abundance_stability": ab, "abundance_boot_cv_median": med_cv, "da_support": support,
                             "n_methods_significant": len(sig), "cross_method_agreement": c["concordance"],
                             "replicate_consistency": rep_ok,
                             "loo_n_untestable": (max(int(r["loo_n_untestable"]) for r in reps) if reps else np.nan),
                             "resolution_stability": rs,
                             "robustness_basis": ";".join(basis), "conclusion": conclusion,
                             "unmet_conditions": "; ".join(why) if conclusion == "exploratory" else "",
                             **unit_cols})
    summary = pd.DataFrame(summary_rows)

    # ---- write
    write_tsv(stage / "fit_status.tsv", status, ["one row per method x analysis; failed fits are excluded from "
                                                 "every stability denominator"])
    write_tsv(stage / "differential_abundance_stability.tsv", stability, [
        "method x feature x term; effects stay on each method's own scale (effect_definition)",
        f"direction stability = share of successful fits with the primary's sign; significance stability = share "
        f"with the primary's sign and q < {alpha}; {NOT_TESTED_NOTE}", RESAMPLING_NOTE,
        f"filter_significant_all: q < {alpha} at every alternative prevalence cut ({','.join(map(str, cuts)) or 'none'})"])
    active_primary = [m for m in methods if m in prim]
    m3_header_note = _maaslin3_note(active_primary)
    write_tsv(stage / "cross_method_concordance.tsv", concord, [
        f"methods: {', '.join(methods)}; significant = q < {alpha} at the primary analysis; no p-value pooling",
        "concordance: all_significant_same_direction (every method) / majority_significant_same_direction (> half) / "
        "partial_significant_same_direction (2..half) / single_method / "
        "conflicting_direction (significant methods disagree) / none", *rho, AGREEMENT_NOTE,
        f"wording: '{preferred_wording(active_primary)}', not validation by independent methods",
        *([m3_header_note] if m3_header_note else [])])
    write_tsv(stage / "replicate_sensitivity.tsv", replicate, [
        f"left-out {'unit (' + args.unit + ')' if args.unit else 'sample'} per row; SUMMARY rows: leave-one-out "
        "direction / significance stability over the successful fits, single_sample_driven = significant at the "
        "primary analysis but not after leaving out some single sample/unit (listed in drivers)",
        "loo_zero_group = left-out samples/units that held every non-zero count of one group of the term for the "
        "feature (that group is all zero without them) and whose fit returned no effect: the unit DRIVES the call, "
        "so it is listed in drivers, counts as not same direction and not significant, and makes "
        "single_sample_driven true when the primary is significant",
        "loo_untestable / loo_n_untestable = other left-out samples/units whose fit returned no effect for the "
        "feature: not assessed (excluded from both stabilities and from drivers); significant / same_direction are "
        "NA in their rows. Direction stability is computed over the fits with an effect, significance stability "
        "over the fits with a q (plus loo_zero_group in both); each needs at least half of the leave-one-out fits, "
        "else it is NaN and replicate_consistency is false",
        "max_single_sample_share = largest share of one group's normalized abundance contributed by one sample; "
        f"mde_80 = (z(1 - alpha/2) + z(0.80)) x primary SE = {z_mde80(alpha):.3f} x SE: the effect a single "
        f"two-sided test at UNADJUSTED alpha {alpha} detects with 80 % power, on the method's own scale; after "
        f"multiple-testing adjustment ({args.p_adjust}) a larger effect is needed"])
    write_tsv(stage / "robustness_summary.tsv", summary, [
        "one row per feature x term; the dimensions are separate columns", CONCLUSION_RULE,
        f"replicate_consistency: no method single_sample_driven and leave-one-out direction stability >= "
        f"{LOO_DIRECTION_MIN} in the significant methods (all tested methods when none is significant); a unit "
        "that held every non-zero count of one group counts as a driver; the stability is NaN (not met) when fewer "
        "than half of the leave-one-out fits are testable. loo_n_untestable: the largest number of not-assessed "
        "leave-one-out fits over those methods (replicate_sensitivity.tsv)",
        f"abundance_stability: median bootstrap CV over samples <= {CV_STABLE} stable, <= {CV_MODERATE} moderate, "
        "else unstable", AGREEMENT_NOTE,
        "unit_effect_median, units_same_direction, unit_exact_p, unit_exact_p_min, unit_p_method: unit_level.tsv "
        "(with --unit; NA without); unit_p_method exact = full enumeration, monte_carlo = "
        f"{EXACT_MC_DRAWS} random draws (p not exact; unit_exact_p_min >= 1 / {EXACT_MC_DRAWS + 1}). " + UNIT_NOTE
        + "; they do not enter the conclusion rule",
        "share_direction_agrees: the primary effect sign of the significant methods (all tested methods when none "
        f"is significant) equals the sign of the share change (share_check.tsv); share_change_lt_1.5x: the share "
        f"changed by less than {SHARE_SMALL_FOLD}-fold. " + SHARE_NOTE,
        "rarefied_support: per significant method (all tested when none), share of rarefied fits with q < alpha "
        "(sig) and with the primary direction (dir); not_assessed without --rarefy-depth, or (reason) when the "
        "reference level or the term's level kept fewer than 2 samples at the depth (the contrast is pinned to the "
        f"primary reference level {ref})",
        "unique_zero_in_group: True when unique_counts == 0 across a tested group while EM expected count > 0 in that "
        "group (demoted from high_confidence to exploratory); unique_zero_groups: tested group(s) with zero unique "
        "reads; em_only_groups: tested group(s) where presence relies solely on shared-read EM counts; "
        "ancombc2_structural_zero: True when ANCOM-BC2 --struc-zero flagged the feature in a tested group "
        "(demoted from high_confidence to exploratory); not_assessed when disabled or unavailable"])
    left_out_fit = [x for x in samples if x not in set(cohort)]
    cohort_note = (f"computed on the {len(cohort)} samples the fits keep (no missing value in "
                   f"{', '.join(model_vars)}); left out: {', '.join(left_out_fit) or 'none'}; reference level {ref}")
    made_extra = ["share_check.tsv", "sample_shares.tsv"]
    write_tsv(stage / "share_check.tsv", share_tab, [
        "one row per feature x term; " + SHARE_NOTE, cohort_note,
        f"share_log2fc = log2 share change, condition vs reference ({ref}); basis in share_basis; "
        f"share_change_lt_1.5x = |share change| < {SHARE_SMALL_FOLD}-fold",
        "share_direction_agrees_<method> = sign of that method's primary effect equals the share direction (NA when "
        "either is missing or zero); share_direction_agrees uses the significant methods (all tested when none)"])
    write_tsv(stage / "sample_shares.tsv", shares.reset_index(), [
        "feature x sample: count / sample total of the table" + (" (the --feature-subset)" if n_subset else ""),
        cohort_note])
    if len(unit_long):
        write_tsv(stage / "unit_level.tsv", unit_long, [
            f"per feature x term x unit ({args.unit}): replicates averaged as log10(CPM + {UNIT_PSEUDO_CPM:g}) and as "
            "share (CPM over the sample total of the table); unit_effect = condition - reference within the unit "
            "(paired); SUMMARY rows: unit_effect_median (paired: median of the unit effects; unpaired: difference of "
            "the condition means of the unit means), units_same_direction = units on the side of the mean unit "
            "effect / units", "unit_exact_p: exact two-sided sign-flip (paired) or label-permutation (unpaired) test "
            "over units (unit_p_method exact: every pattern enumerated; monte_carlo: more than "
            f"{EXACT_ENUM_MAX} patterns, {EXACT_MC_DRAWS} random draws, p = (1 + k) / (1 + draws)); unit_exact_p_min "
            "= the smallest p the test can reach with these units (Monte Carlo: at least 1 / (draws + 1)); unit_t / "
            "unit_t_p: paired t (paired) or Welch t (unpaired) on the unit means, descriptive; units without a "
            "finite mean (e.g. no reads of the table) are left out of n_units, the t, its df and the exact test",
            cohort_note, UNIT_NOTE])
        made_extra.append("unit_level.tsv")
    if rarefied is not None:
        write_tsv(stage / "rarefied_stability.tsv", rarefied, [
            f"primary analysis refitted on {rare_record['seeds']} tables rarefied without replacement to "
            f"{rare_record['depth']} reads of the tested features per sample (counts integerized first, sample "
            f"totals preserved: {rare_record['integerization']}; {rare_record['seed_rule']})",
            "left-out samples (fewer reads than the depth): " + (", ".join(rare_record["dropped_samples"]) or "none"),
            f"every rarefied fit uses the primary reference level {ref}; levels left with fewer than 2 samples are "
            "dropped from the rarefied fits and their terms are not assessed (NaN, reason in rare_not_assessed): "
            + ("; ".join(f"{t}: {w}" for t, w in rare_record["not_assessed_terms"].items()) or "none"),
            f"rare_significance_stability = share of rarefied fits with q < {alpha}; rare_direction_stability = share "
            f"with the primary's sign; {NOT_TESTED_NOTE}",
            "rarefied tables subsample the same samples: they show whether a call survives equal depth, they are "
            "not replicates and their p-values are not pooled"])
        made_extra.append("rarefied_stability.tsv")
    if taxa_support is not None:
        from .uncertainty import confidence_rule
        write_tsv(stage / "assignment_support.tsv", taxa_support, [
            "--taxa-table: per tested feature, unique reads and EM expected reads summed over the analysed samples; "
            "unique_fraction = unique_total / em_total", confidence_rule(0.5),
            "boot_cv_median is undefined here (no read bootstrap of the taxa table), so no feature can be high"])
    figs = make_figures(stage / "figures", stability, concord, summary, results, by_kind, methods, abund, groups,
                        alpha)
    versions = software_versions(stage, methods)
    record = {"step": "da-robustness", "methods": methods, "seed": args.seed, "mc_samples": args.mc_samples,
              "parameters": {k: (v if isinstance(v, (int, float, str, bool, type(None))) else str(v))
                             for k, v in sorted(vars(args).items()) if not callable(v)},
              "inputs_sha256": {k: manifest.sha256(v) for k, v in cp.items()},
              "em_uncertainty": ({k: inp.em_record.get(k) for k in ("bootstraps", "realizations", "seed")}
                                 if inp.em_record else None),
              "taxa_table": inp.taxa_record or None,
              "struc_zero": bool(getattr(args, "struc_zero", False)),
              "unique_zero_in_group_flagged": int(sum(summary["unique_zero_in_group"] == True)) if len(summary) else 0,
              "structural_zero_flagged": int(sum(summary["ancombc2_structural_zero"] == True)) if len(summary) else 0,
              "versions": versions, "features_tested": len(selected), "samples": len(samples),
              "fits": status[["method", "analysis", "status"]].to_dict("records"),
              "feature_subset": n_subset, "rarefaction": rare_record, "reference_level": ref,
              "fitted_samples": cohort, "model_variables": model_vars,
              "unit_level": {t: {k: v for k, v in i.items() if k in ("design", "n_units", "p_min", "test",
                                                                      "monte_carlo")}
                             for t, i in unit_info.items()}}
    extra = {"unit_info": unit_info, "unit_long": unit_long, "share": share_tab, "rare": rare_record, "ref": ref}
    (stage / "robustness_report.md").write_text(
        render_report(args, methods, sizes, selected, primary, analyses, status, stability, concord, summary,
                      replicate, rho, versions, record, cuts, extra))
    made = ["features.used.tsv", "metadata.used.tsv", "fit_status.tsv", "differential_abundance_stability.tsv",
            "cross_method_concordance.tsv", "replicate_sensitivity.tsv", "robustness_summary.tsv",
            "robustness_report.md", *made_extra,
            *(["assignment_support.tsv"] if taxa_support is not None else []), *figs]
    if use_sz:
        made.append(str(sz_path.relative_to(stage)))
    for j, (s, r) in zip(jobs, done):
        rel = Path("fits") / j.outdir.name
        for name in ("results.tsv", "maaslin3_all_results.tsv", "warnings.txt") + (
                ("session_info.txt",) if j.analysis.kind == "primary" else ()):
            if (j.outdir / name).is_file() and (name != "results.tsv" or r is not None):
                made.append(str(rel / name))
    n_ok = int((status["status"] == "ok").sum())
    log.info("da-robustness: %d of %d fits succeeded; %d high-confidence, %d exploratory feature x term",
             n_ok, len(status), int((summary["conclusion"] == "high_confidence").sum()),
             int((summary["conclusion"] == "exploratory").sum()))
    return made, record


def _parents(used: pd.DataFrame, column: str = "parent_feature") -> dict:
    if column not in used.columns:
        return dict(zip(used["feature_id"], used["feature_id"]))
    par = used[column].astype(str).where(used[column].notna() & ~used[column].astype(str).isin(["", "NA", "nan"]),
                                         used["feature_id"])
    return dict(zip(used["feature_id"], par))


def software_versions(stage: Path, methods: list) -> dict:
    import matplotlib
    from . import __version__
    v = {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
         "matplotlib": matplotlib.__version__, "unclassified_meta": __version__}
    pat = re.compile(r"\b(ANCOMBC|ALDEx2|MicrobiomeStat|maaslin3|lme4|lmerTest)_([0-9][0-9.\-]*)")
    for m in methods:
        f = stage / "fits" / f"{m}__primary" / "session_info.txt"
        if not f.is_file():
            continue
        txt = f.read_text(errors="replace")
        r = re.search(r"R version ([0-9.]+)", txt)
        pk = dict(pat.findall(txt))
        v[f"R ({m})"] = ", ".join(([f"R {r.group(1)}"] if r else []) + [f"{k} {x}" for k, x in sorted(pk.items())])
    return v


# ------------------------------------------------------------------------------------------------ figures

def make_figures(figdir: Path, stability, concord, summary, results, by_kind, methods, abund, groups,
                 alpha) -> list[str]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figdir.mkdir(parents=True, exist_ok=True)
    made = []
    # top features: the smallest primary q over the methods
    best = stability.groupby(["feature_id", "term"])["primary_q"].min().sort_values()
    top = list(best.index[:12])
    lab = dict(zip(zip(stability["feature_id"], stability["term"]), stability["label"]))
    colors = {"ancombc2": "#1f77b4", "aldex2": "#ff7f0e", "linda": "#2ca02c", "maaslin3": "#9467bd"}

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(figdir / name, dpi=150)
        plt.close(fig)
        made.append(f"figures/{name}")

    # 1. bootstrap effect distributions
    n = max(len(top), 1)
    ncol = min(4, n)
    fig, axes = plt.subplots(int(np.ceil(n / ncol)), ncol, figsize=(3.2 * ncol, 2.6 * np.ceil(n / ncol)),
                             squeeze=False)
    boot_eff = {m: [_index(results[(m, a.name)])["effect"] for a in by_kind.get("boot", []) if (m, a.name) in results]
                for m in methods}
    prim_eff = {m: _index(results[(m, "primary")])["effect"] for m in methods if (m, "primary") in results}
    for ax, k in zip(axes.flat, top):
        data, pos, prim_pts = [], [], []
        for i, m in enumerate(methods):
            effs = [e for e in (b.get(k, np.nan) for b in boot_eff[m]) if np.isfinite(e)]
            if effs:
                data.append(effs)
                pos.append(i)
            if m in prim_eff:
                prim_pts.append((i, prim_eff[m].get(k, np.nan)))
        if data:
            ax.boxplot(data, positions=pos, widths=0.5, showfliers=False)
        for i, e in prim_pts:
            ax.plot(i, e, "D", color=colors.get(methods[i], "k"), ms=5)
        ax.axhline(0, color="grey", lw=0.6)
        ax.set_xticks(range(len(methods)), methods, fontsize=7)
        ax.set_title(f"{lab.get(k, k[0])}\n{k[1]}", fontsize=7)
    for ax in list(axes.flat)[len(top):]:
        ax.axis("off")
    if not by_kind.get("boot"):
        axes.flat[0].text(0.5, 0.5, "no bootstrap fits", ha="center", transform=axes.flat[0].transAxes)
    fig.suptitle("bootstrap effects per method (box) and primary effect (diamond); scales differ per method",
                 fontsize=8)
    save(fig, "bootstrap_effects.png")

    # 2. direction-stability heatmap: features x method/analysis
    keys = list(best.index[:30])
    cols = [(m, c) for m in methods for c in ("boot_direction_stability", "real_direction_stability")]
    mat = np.full((len(keys), len(cols)), np.nan)
    st = stability.set_index(["method", "feature_id", "term"])
    for i, k in enumerate(keys):
        for j, (m, c) in enumerate(cols):
            if (m, *k) in st.index:
                mat[i, j] = st.loc[(m, *k), c]
    fig, ax = plt.subplots(figsize=(1.0 + 0.6 * len(cols), 1.2 + 0.25 * max(len(keys), 1)))
    im = ax.imshow(mat if len(keys) else np.full((1, len(cols)), np.nan), vmin=0, vmax=1, cmap="viridis",
                   aspect="auto")
    ax.set_xticks(range(len(cols)), [f"{m}\n{c.split('_')[0]}" for m, c in cols], fontsize=6)
    ax.set_yticks(range(len(keys)), [f"{lab.get(k, k[0])} [{k[1]}]" for k in keys], fontsize=6)
    fig.colorbar(im, ax=ax, label="direction stability")
    ax.set_title("share of resampled fits with the primary direction", fontsize=8)
    save(fig, "direction_stability_heatmap.png")

    # 3. pairwise concordance of primary effects
    pairs = [(a, b) for i, a in enumerate(methods) for b in methods[i + 1:]]
    fig, axes = plt.subplots(1, max(len(pairs), 1), figsize=(3.6 * max(len(pairs), 1), 3.4), squeeze=False)
    for ax, (a, b) in zip(axes.flat, pairs):
        x, y = concord[f"effect_{a}"].astype(float), concord[f"effect_{b}"].astype(float)
        sa = concord[f"q_{a}"].astype(float) < alpha
        sb = concord[f"q_{b}"].astype(float) < alpha
        for mask, col, name in ((sa & sb, "#d62728", "both"), (sa ^ sb, "#ff9896", "one"),
                                (~sa & ~sb, "#bbbbbb", "neither")):
            ax.scatter(x[mask], y[mask], s=12, c=col, label=f"significant in {name}")
        ax.axhline(0, color="grey", lw=0.5)
        ax.axvline(0, color="grey", lw=0.5)
        ax.set_xlabel(f"{a} effect ({SCALE[a]})", fontsize=8)
        ax.set_ylabel(f"{b} effect ({SCALE[b]})", fontsize=8)
        ax.legend(fontsize=6)
    if not pairs:
        axes.flat[0].text(0.5, 0.5, "one method only", ha="center", transform=axes.flat[0].transAxes)
    save(fig, "concordance.png")

    # 4. per-sample normalized abundance by group for the top features
    feats = list(dict.fromkeys(k[0] for k in top))[:12]
    n = max(len(feats), 1)
    ncol = min(4, n)
    fig, axes = plt.subplots(int(np.ceil(n / ncol)), ncol, figsize=(3.0 * ncol, 2.5 * np.ceil(n / ncol)),
                             squeeze=False)
    levels = list(dict.fromkeys(groups.astype(str)))
    for ax, f in zip(axes.flat, feats):
        for i, g in enumerate(levels):
            smp = [s for s in groups.index[groups.astype(str) == g] if s in abund.columns]
            v = abund.loc[f, smp].to_numpy(dtype=float) if f in abund.index else np.array([])
            v = np.log10(v + 1)              # log10(x + 1) on a linear axis (no mathtext tick labels: fast)
            ax.scatter(np.full(len(v), i) + np.linspace(-0.12, 0.12, max(len(v), 1))[:len(v)], v, s=12)
            if len(v) > 1:                   # name the largest sample of each group: the one a call may rest on
                ax.annotate(smp[int(np.argmax(v))], (i, v.max()), fontsize=5)
        ax.set_ylabel("log10(abundance + 1)", fontsize=6)
        ax.set_xticks(range(len(levels)), levels, fontsize=7)
        ax.set_title(str(lab.get(next((k for k in top if k[0] == f), (f, "")), f)), fontsize=7)
    for ax in list(axes.flat)[len(feats):]:
        ax.axis("off")
    fig.suptitle("per-sample normalized abundance (each point is one biological sample)", fontsize=8)
    save(fig, "replicate_abundance.png")
    return made


# ------------------------------------------------------------------------------------------------ report

def _md_table(df: pd.DataFrame) -> str:
    if df.empty:
        return "_none_\n"
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]).replace("|", "/") for c in cols) + " |")
    return "\n".join(lines) + "\n"


def _unit_section(args, summary, extra) -> list:
    out = ["## Unit-level evidence", ""]
    if not args.unit:
        return out + ["No --unit given: no unit-level summary. Every method's p-value treats each sample as an "
                      "independent unit; if several samples come from one plant (or another unit), give --unit, "
                      "otherwise the replicate-level p-values are descriptive.", ""]
    info, ul = extra["unit_info"], extra["unit_long"]
    out += [f"Unit: {args.unit}. " + UNIT_NOTE[0].upper() + UNIT_NOTE[1:] + ".", ""]
    for term, i in info.items():
        if i.get("design") not in ("paired", "unpaired"):
            out.append(f"- {term}: not computed (design by {args.unit} is {i.get('design')}: an exact unit-level "
                       "test needs every unit to carry both conditions, or every unit one condition)")
            continue
        kind = "Monte Carlo" if i.get("monte_carlo") else "exact"
        out.append(f"- {term}: {i['design']} design, {i['n_units']} units, {i['test']}; "
                   f"minimum attainable {kind} p = {_fmt(i['p_min'])}. With {i['n_units']} units no unit-level test "
                   f"can give a smaller p, whatever the replicate-level q values say.")
    out.append("")
    if len(ul):
        tp = {(r["feature_id"], r["term"]): r["unit_t_p"] for _, r in ul[ul["unit"] == "SUMMARY"].iterrows()}
        sig = summary[summary["n_methods_significant"] > 0]
        tab = pd.DataFrame([{"feature": s["label"], "term": s["term"], "methods significant": s["n_methods_significant"],
                             "units same direction": s["units_same_direction"],
                             "unit effect (log10 CPM)": _fmt(s["unit_effect_median"]),
                             "unit permutation p": _fmt(s["unit_exact_p"]),
                             "p method": str(s["unit_p_method"]).replace("_", " "),
                             "unit t p (descriptive)": _fmt(tp.get((s["feature_id"], s["term"])))}
                            for _, s in sig.iterrows()])
        out += ["Features significant in at least one method (replicate level), at the unit level:", "",
                _md_table(tab)]
    return out


def _share_section(args, summary, extra) -> list:
    out = ["## Share direction check", "", SHARE_NOTE + ".", ""]
    sh = extra["share"]
    if not len(sh):
        return out + ["_not computed_", ""]
    out.append(f"Share change basis: {'; '.join(dict.fromkeys(sh['share_basis']))}"
               + (" (shares of the --feature-subset)" if getattr(args, "feature_subset", None) else "") + ".")
    out.append("")
    sig = sh[sh["methods_significant"].astype(str) != ""]
    rec = lambda s: {"feature": s["label"], "term": s["term"], "methods significant": s["methods_significant"],
                     "share change (fold)": _fmt(s["share_fold_change"]), "share basis": s["share_basis"]}
    bad = sig[sig["share_direction_agrees"].map(lambda x: x is False or str(x) == "False")]
    out += [f"{len(bad)} significant feature x term whose DA direction disagrees with the share direction "
            "(call likely driven by total load / depth):", "", _md_table(pd.DataFrame([rec(s) for _, s in bad.iterrows()]))]
    small = sig[sig["share_change_lt_1.5x"].map(lambda x: x is True or str(x) == "True")]
    out += [f"{len(small)} significant feature x term whose share changed by less than {SHARE_SMALL_FOLD}-fold:", "",
            _md_table(pd.DataFrame([rec(s) for _, s in small.iterrows()]))]
    return out


def _rare_section(args, summary, extra) -> list:
    r = extra["rare"]
    if not r:
        return []
    sig = summary[summary["n_methods_significant"] > 0]
    tab = pd.DataFrame([{"feature": s["label"], "term": s["term"], "rarefied support": s["rarefied_support"]}
                        for _, s in sig.iterrows()])
    return ["## Rarefied (equal-depth) fits", "",
            f"The primary analysis was refitted on {r['seeds']} tables rarefied without replacement to {r['depth']} "
            "reads of the tested features per sample (counts integerized first with the sample totals preserved), "
            f"with the primary reference level {extra.get('ref')}. Left-out samples: "
            f"{', '.join(r['dropped_samples']) or 'none'}. Not assessed: "
            f"{'; '.join(f'{t} ({w})' for t, w in r['not_assessed_terms'].items()) or 'none'}. Rarefied tables "
            "subsample the same samples; they are not replicates. sig = share of rarefied fits with q < alpha, dir = "
            "share with the primary direction.", "",
            _md_table(tab)]


def render_report(args, methods, sizes, selected, primary, analyses, status, stability, concord, summary,
                  replicate, rho, versions, record, cuts, extra=None) -> str:
    extra = extra or {"unit_info": {}, "unit_long": pd.DataFrame(), "share": pd.DataFrame(), "rare": None}
    alpha = float(args.alpha)
    nm = len(methods)
    low = {g: n for g, n in sizes.items() if n <= 4}
    ok = status[status["status"] == "ok"]
    st = stability.set_index(["method", "feature_id", "term"])
    rep = replicate[replicate["left_out"] == "SUMMARY"].set_index(["method", "feature_id", "term"])
    out = ["# Differential-abundance robustness", ""]
    out += ["## Design", "",
            f"- samples per group ({args.group}): " + ", ".join(f"{g} = {n}" for g, n in sizes.items()),
            f"- formula: ~ {args.formula or args.group}; reference level: {args.reference_level or 'first level'}; "
            f"random effects: {args.rand_formula or 'none'} (ANCOM-BC2 and LinDA"
            f"{'; ALDEx2 fits the fixed effects only and treats repeated samples of one unit as independent' if args.rand_formula and 'aldex2' in methods else ''})",
            f"- leave-one-out unit: {args.unit or 'sample'}",
            f"- methods: {', '.join(METHOD_NAMES[m] for m in methods)}",
            f"- features tested: {len(selected)} of {len(primary)} (one shared prevalence filter, count > 0 in >= "
            f"{args.prv_cut} of the samples; the methods' own filters off)",
            "- analyses: " + ", ".join(f"{k} {sum(1 for a in analyses if a.kind == k)}"
                                       for k in ("primary", "unique", "boot", "real", "loo", "prv", "rare")
                                       if any(a.kind == k for a in analyses)),
            f"- fits: {len(ok)} of {len(status)} succeeded", ""]
    tt = record.get("taxa_table")
    if tt:
        if tt.get("bootstraps"):
            out += ["## Input: the full taxa table (with full-sample read bootstrap)", "",
                    f"Counts from the {tt['step']} folder {tt['folder']} ({tt.get('reads_scope', 'taxa')}): every "
                    f"read of the samples, with EM expected counts as primary, {tt['bootstraps']} of "
                    f"{tt.get('available_bootstraps', tt['bootstraps'])} full-sample read-bootstrap refits and "
                    f"{sum(1 for a in analyses if a.kind == 'real')} of {tt['imputations']} posterior realizations. "
                    "assignment_confidence and boot_cv_median come from assignment_support.tsv / "
                    "em_bootstrap_abundance.tsv.", ""]
        else:
            out += ["## Input: the full taxa table", "",
                    f"Counts from the taxa-table folder {tt['folder']} ({tt['step']}): every read of the samples, the "
                    "classifier's assigned reads and the panel's unclassified reads, with EM expected counts as the primary "
                    f"table and {sum(1 for a in analyses if a.kind == 'real')} of its {tt['imputations']} imputations as "
                    "posterior realizations.",
                    ("assignment_confidence comes from the unique share of the EM expected reads (assignment_support.tsv); "
                     "without a bootstrap CV it is at most moderate." if tt["unique_counts"] else
                     "The folder has no unique_counts.tsv: no unique-only analysis, assignment_confidence not assessed."),
                    "", TAXA_BOOTSTRAP_NOTE, ""]
    if low:
        mde = st["primary_se"].groupby(level=0).median() * z_mde80(alpha)
        out += ["## Low replication", "",
                f"At least one group has 4 or fewer samples ({', '.join(f'{g} = {n}' for g, n in low.items())}). "
                "With so few biological replicates the tests have little power: only large effects can reach "
                f"q < {alpha}, variance estimates are unstable, and one sample can carry a result "
                "(see replicate_sensitivity.tsv).",
                "",
                "- A non-significant result is not evidence of no effect.",
                f"- Minimal detectable effect at 80 % power (median over features, {z_mde80(alpha):.3f} x SE for an "
                f"unadjusted two-sided alpha {alpha}; after {args.p_adjust} adjustment a larger effect is needed; each "
                "method's own scale): " + ", ".join(f"{m} {_fmt(v)} ({SCALE[m]})" for m, v in mde.items()),
                "- Bootstrap tables and posterior realizations are resamples of the same samples, not "
                "replicates; they cannot add power.", ""]
    if "analysis" in ok.columns and len(ok):
        active_primary = [m for m in methods if ((ok["method"] == m) & (ok["analysis"] == "primary")).any()]
    else:
        active_primary = list(methods)
    m3_raw = _maaslin3_note(active_primary)
    maaslin3_note = f" {m3_raw[0].upper()}{m3_raw[1:]}." if m3_raw else ""
    if len(active_primary) <= 1:
        wording_body = (f"Status is reported as \"{preferred_wording(active_primary)}\". "
                        "Cross-framework agreement was not evaluated because only one framework ran.")
    else:
        wording_body = (f"Agreement is reported as \"{preferred_wording(active_primary)}\". The methods analyse the "
                        "same reads, samples and model, so agreement is not independent validation and must not be "
                        "described as such.")
    out += ["## Wording", "",
            wording_body + maaslin3_note, "",
            "## Conclusion rule", "", CONCLUSION_RULE, ""]

    def rows(kind):
        sub = summary[summary["conclusion"] == kind]
        recs = []
        for _, s in sub.iterrows():
            k = (s["feature_id"], s["term"])
            per = []
            for m in methods:
                if (m, *k) not in st.index:
                    continue
                r = st.loc[(m, *k)]
                per.append(f"{m}: {_fmt(r['primary_effect'])} {SCALE[m]}, q={_fmt(r['primary_q'], 2)}, "
                           f"dir boot/real {_fmt(r['boot_direction_stability'], 2)}/"
                           f"{_fmt(r['real_direction_stability'], 2)}")
            reps = [f"{m} loo dir {_fmt(rep.loc[(m, *k), 'loo_direction_stability'], 2)}"
                    + (f" (drivers {rep.loc[(m, *k), 'drivers']})" if rep.loc[(m, *k), "drivers"] else "")
                    for m in methods if (m, *k) in rep.index]
            recs.append({"feature": s["label"], "term": s["term"], "methods": "<br>".join(per),
                         "abundance": f"{s['abundance_stability']} (CV {_fmt(s['abundance_boot_cv_median'], 2)})",
                         "assignment": s["assignment_confidence"], "replicates": "; ".join(reps),
                         "agreement": s["cross_method_agreement"],
                         **({"unmet": s["unmet_conditions"]} if kind == "exploratory" else {})})
        return pd.DataFrame(recs)

    hc, ex = rows("high_confidence"), rows("exploratory")
    ex_note = f"{len(ex)} feature x term significant in at least one method but not meeting the rule above."
    if len(summary) and "unique_zero_in_group" in summary.columns:
        n_uz = int(((summary["unique_zero_in_group"] == True) & (summary["conclusion"] == "exploratory")).sum())
        if n_uz:
            ex_note += f" ({n_uz} demoted due to unique_zero_in_group: zero unique reads in a tested group with EM > 0.)"
    if len(summary) and "ancombc2_structural_zero" in summary.columns:
        n_sz = int(((summary["ancombc2_structural_zero"] == True) & (summary["conclusion"] == "exploratory")).sum())
        if n_sz:
            ex_note += f" ({n_sz} demoted due to structural_zero flagged by ANCOM-BC2 --struc-zero.)"
    out += ["## High-confidence findings", "",
            f"{len(hc)} feature x term. These are \"{preferred_wording(active_primary)}\" and stable to read resampling, "
            "read assignment and leaving out single samples."
            if set(METHODS).issubset(active_primary) else f"{len(hc)} feature x term.", "",
            _md_table(hc), "## Exploratory findings", "",
            ex_note, "",
            _md_table(ex),
            f"{int((summary['conclusion'] == 'not_significant').sum())} feature x term were not significant in any "
            "method.", ""]
    out += _unit_section(args, summary, extra) + _share_section(args, summary, extra) + \
        _rare_section(args, summary, extra)
    out += ["## What each robustness claim refers to", "",
            "- **method agreement**: q < alpha in at least two methods, same direction, on the same data; not "
            "independent validation.",
            "- **effect-direction stability**: share of bootstrap (reads resampled within samples, EM refitted) and "
            "posterior-realization (ambiguous reads re-drawn) fits with the primary direction. "
            + RESAMPLING_NOTE + ".",
            "- **read-assignment stability**: assignment_confidence of em-uncertainty (unique-read support, "
            "bootstrap CV, agreement of the mapping criteria).",
            "- **clustering-resolution stability**: the same parent feature significant in the same direction at "
            "every clustering resolution (da-resolutions).",
            "- **biological replicate consistency**: no single sample (or unit) carries the call, judged by "
            "leave-one-out refits.", "",
            "## Cross-method rank correlation", "", *[f"- {x}" for x in rho], "", AGREEMENT_NOTE + ".", ""]
    failed = status[status["status"] != "ok"]
    out += ["## Failed fits", "", "Failed fits are excluded from every stability denominator.", "",
            _md_table(failed[["method", "analysis", "message"]]) if len(failed) else "_none_\n"]
    out += ["## Software versions", "", *[f"- {k}: {v}" for k, v in versions.items()], ""]
    p = record["parameters"]
    out += ["## Parameters and seeds", "",
            *[f"- {k}: {p[k]}" for k in ("alpha", "p_adjust", "prv_cut", "prv_cuts", "bootstrap_fits",
                                         "realization_fits", "mc_samples", "seed", "feature_subset", "rarefy_depth",
                                         "rarefy_seeds", "maaslin3_zero_threshold", "maaslin3_in_conclusion")
              if k in p],
            "- ANCOM-BC2 seed: fixed in r/ancombc2.R (set.seed(11))",
            f"- em-uncertainty: {record['em_uncertainty'] or 'not used'}",
            f"- taxa-table: {record.get('taxa_table') or 'not used'}", ""]
    text = "\n".join(out)
    if "validated by" in text.lower():          # the wording rule (docs/DESIGN_robustness.md, principle 4)
        raise StepError("internal: the report text would describe method agreement as validation")
    return text


# ------------------------------------------------------------------------------------------------ publishing

def _publish(stage: Path, outdir: Path, made: list, previous: dict, record: dict, inputs, command: str) -> None:
    from .io_utils import refuse_overlap
    refuse_overlap([outdir / f for f in made], inputs, command)
    manifest.remove_stale(outdir, previous, made)
    for f in made:
        dst = outdir / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        os.replace(stage / f, dst)
    # top-level files of the previous generation that this one did not write again (unchanged ones only)
    for name in sorted(set(previous) - set(made)):
        f = outdir / name
        if "/" in name or manifest.STALE_NAME.fullmatch(name) or f.is_symlink() or not f.is_file():
            continue
        if manifest.sha256(f) == previous[name]:
            f.unlink()
    fits = outdir / "fits"
    if fits.is_dir() and not fits.is_symlink():
        for d in fits.iterdir():
            if d.is_dir() and not d.is_symlink() and not any(d.iterdir()):
                d.rmdir()
    manifest.seal(outdir, made, record)


# ------------------------------------------------------------------------------------------------ da-resolutions

def _parse_runs(values) -> list[tuple[str, str]]:
    runs = []
    for v in values or []:
        if "=" not in v:
            raise StepError(f"--run {v}: give LABEL=DIR, e.g. 98=da_rob_98")
        lab, d = v.split("=", 1)
        if not lab.strip() or not d.strip():
            raise StepError(f"--run {v}: give LABEL=DIR")
        runs.append((lab.strip(), d.strip()))
    labs = [r[0] for r in runs]
    if len(set(labs)) != len(labs):
        raise StepError("--run: duplicate labels")
    if len(runs) < 2:
        raise StepError("da-resolutions needs at least two --run LABEL=DIR")
    return runs


def _feature_sign(row, methods) -> str:
    sig = [m for m in str(row.get("methods_significant") or "").split(",") if m]
    s = {float(row.get(f"sign_{m}")) for m in sig if pd.notna(row.get(f"sign_{m}"))}
    if not s:
        return ""
    return "+" if s == {1.0} else "-" if s == {-1.0} else "+-"


def resolution_table(runs: dict, parent_column: str = "parent_feature") -> pd.DataFrame:
    """runs: {label: (cross_method_concordance DataFrame, features.used DataFrame)} -> one row per parent x term."""
    order = {c: i for i, c in enumerate(CONCORDANCE_CLASSES)}
    per = {}
    for lab, (conc, used) in runs.items():
        parent = _parents(used, parent_column)
        methods = [c[5:] for c in conc.columns if c.startswith("sign_")]
        conc = conc.assign(parent=conc["feature_id"].map(lambda f: parent.get(f, f)),
                           sign=[_feature_sign(r, methods) for _, r in conc.iterrows()])
        for (par, term), g in conc.groupby(["parent", "term"], sort=False):
            best = min(g["concordance"], key=lambda c: order.get(c, len(order)))
            signs = sorted(set("".join(g.loc[g["n_methods_significant"] > 0, "sign"])))
            per.setdefault((par, term), {})[lab] = {
                "n": len(g), "concordance": best, "significant": bool((g["n_methods_significant"] > 0).any()),
                "signs": "".join(signs)}
    labels = list(runs)
    rows = []
    for (par, term), d in per.items():
        row = {"parent": par, "term": term}
        for lab in labels:
            x = d.get(lab, {"n": 0, "concordance": "not_present", "significant": False, "signs": ""})
            row[f"n_features_{lab}"] = x["n"]
            row[f"concordance_{lab}"] = x["concordance"]
            row[f"significant_{lab}"] = x["significant"]
            row[f"signs_{lab}"] = x["signs"]
        sig_at = [lab for lab in labels if d.get(lab, {}).get("significant")]
        all_signs = {c for lab in sig_at for c in d[lab]["signs"]}
        row["consistent_direction"] = bool(sig_at) and len(all_signs) == 1
        row["significant_at"] = ",".join(sig_at)
        row["resolution_stability"] = ("not_significant" if not sig_at else
                                       "stable" if len(sig_at) == len(labels) and row["consistent_direction"]
                                       else "resolution_dependent")
        rows.append(row)
    return pd.DataFrame(rows)


def run_resolutions(args) -> Path:
    from .io_utils import make_staging_dir, remove_staging_dir
    runs = _parse_runs(args.run)
    tables, shas = {}, {}
    for lab, d in runs:
        rec = manifest.verify(d, what="da-robustness results")
        if rec.get("step") != "da-robustness":
            raise StepError(f"--run {lab}={d}: not a da-robustness folder (step {rec.get('step')})")
        for n in ("cross_method_concordance.tsv", "features.used.tsv"):
            if n not in rec["artifacts"]:
                raise StepError(f"{d}: the manifest does not seal {n}")
            shas[str(Path(d) / n)] = rec["artifacts"][n]
    outdir = Path(args.outdir)
    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "da-resolutions")
    stage = make_staging_dir(outdir, "da-resolutions")
    try:
        cp = manifest.private_copies(shas, stage / "inputs")
        for lab, d in runs:
            conc = _read_tsv(cp[str(Path(d) / "cross_method_concordance.tsv")], ("feature_id", "term"))
            used = _read_tsv(cp[str(Path(d) / "features.used.tsv")], ("feature_id", args.parent_column))
            tables[lab] = (conc, used)
        out = resolution_table(tables, args.parent_column)
        write_tsv(stage / "multi_resolution_robustness.tsv", out, [
            "one row per parent feature x term; per resolution: features of that parent, their best cross-method "
            "concordance, whether any is significant (q < alpha in at least one method), and the directions of "
            "the significant ones",
            "resolution_stability: stable = significant at every resolution in one direction; resolution_dependent "
            "= significant at some resolutions only, or in different directions; not_significant = at none",
            f"parent column: {args.parent_column} of each run's features.used.tsv (feature_id when empty)"])
        record = {"step": "da-resolutions", "runs": {lab: str(Path(d).resolve()) for lab, d in runs},
                  "parent_column": args.parent_column,
                  "inputs_sha256": {k: manifest.sha256(v) for k, v in cp.items()}}
        _publish(stage, outdir, ["multi_resolution_robustness.tsv"], previous, record, list(shas), "da-resolutions")
    finally:
        remove_staging_dir(stage)
    return outdir / "multi_resolution_robustness.tsv"
