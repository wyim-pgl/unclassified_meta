#!/usr/bin/env python3
"""Evaluate shotgun detections and newly recovered candidates against paired 16S/ITS2 marker data.

Implements the anti-circular protocol:
  1. Freeze shotgun-only baseline detections and newly assembly-recovered candidates BEFORE inspecting markers.
  2. Keep unresolved / sequence-only panel features separate from named-taxon concordance denominators.
  3. Enforce marker assay biological scope (ITS2 -> Fungi; 16S -> Bacteria/Archaea) and flag genus-only /
     multi-species amplicon rows at species rank as `unresolvable_at_rank`.
  4. Track participant/plot identity and longitudinal repeat visits, and avoid equating marker absence with FP.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import math
from pathlib import Path
import re
import sys
from typing import Any, NamedTuple

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC_DIR = REPO_ROOT / "src"
for p in (REPO_ROOT, SRC_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from benchmarks.metagenomics_eval import adapters  # noqa: E402
from unclassified_meta import manifest, taxa  # noqa: E402
from unclassified_meta.io_utils import open_text, staged  # noqa: E402

DEFAULT_PAIRS_TSV = Path(__file__).resolve().parent / "paired_marker_shotgun_runs.tsv"
UNRESOLVED_CLASSES = frozenset({"unmatched", "like", "protein_like"})
UNSPECIFIED_TOKENS = frozenset({
    "other", "unclassified", "unassigned", "unknown", "unidentified",
    "uncultured", "ambiguous", "na", "sp", "sp.", "spp", "spp.",
    "incertae sedis", "metagenome",
})
MARKER_HEADER_FIRST_COLS = frozenset({
    "otu id", "otu_id", "feature id", "feature_id", "featureid",
    "taxon", "taxon_name", "species", "feature", "lineage",
    "marker_run", "sample", "sample_id", "clade_name",
})
MARKER_UNITS = ("auto", "count", "proportion", "percent")
EMPTY_CELL_TOKENS = frozenset({"", "NA", "N/A", "NAN", "NONE", "NULL"})
REPORT_SUFFIXES = (
    ".quant.kreport",
    ".quant.report",
    ".quant.tsv",
    ".kraken2.kreport",
    ".kraken2.report",
    ".kraken2.tsv",
    ".cfr.quant.tsv",
    ".cfr.kreport",
    ".cfr.report",
    ".cfr.tsv",
    ".kreport.tsv",
    ".kreport.txt",
    ".report.tsv",
    ".report.txt",
    ".kreport",
    ".report",
    ".kraken2",
    ".cfr",
    ".tsv",
    ".txt",
)
FUNGAL_CLADES = frozenset({
    "fungi", "dikarya", "ascomycota", "basidiomycota", "mucoromycota",
    "chytridiomycota", "blastocladiomycota", "zoopagomycota", "microsporidia",
    "cryptomycota", "rozellomycota", "neocallimastigomycota", "glomeromycota",
    "entomophthoromycota", "kickxellomycota", "monoblepharidomycota",
    "olpidiomycota", "sanchytriomycota",
})
VIRAL_CLADES = frozenset({
    "viruses", "viroid", "viroids", "ribozyviria", "riboviria",
    "duplodnaviria", "monodnaviria", "varidnaviria", "adnaviria",
})
ARCHAEAL_CLADES = frozenset({
    "archaea", "euryarchaeota", "thaumarchaeota", "nitrososphaerota",
    "thermoplasmatota", "thermoproteota", "asgardarchaeota",
    "halobacteriota", "methanobacteriota", "nanobdellota",
})
BACTERIAL_CLADES = frozenset({
    "bacteria", "pseudomonadota", "proteobacteria", "bacillota", "firmicutes",
    "actinomycetota", "actinobacteria", "bacteroidota", "bacteroidetes",
    "cyanobacteriota", "campylobacterota", "verrucomicrobiota", "spirochaetota",
    "acidobacteriota", "planctomycetota", "chloroflexota", "myxococcota",
    "gemmatimonadota", "fusobacteriota", "deinococcota", "thermotogota",
    "aquificota", "chlamydiota", "synergistota", "desulfobacterota",
    "nitrospirota", "patescibacteria", "mycoplasmatota", "tenericutes",
})
NONFUNGAL_EUKARYOTE_CLADES = frozenset({
    "viridiplantae", "plantae", "streptophyta", "chlorophyta", "rhodophyta",
    "glaucocystophyceae", "metazoa", "animalia", "chordata", "arthropoda",
    "nematoda", "mollusca", "annelida", "platyhelminthes", "cnidaria",
    "echinodermata", "porifera", "sar", "stramenopiles", "heterokonta",
    "oomycota", "bacillariophyta", "ochrophyta", "alveolata", "apicomplexa",
    "ciliophora", "dinoflagellata", "dinophyceae", "rhizaria", "cercozoa",
    "foraminifera", "retaria", "amoebozoa", "evosea", "tubulinea", "discosea",
    "mycetozoa", "excavata", "discoba", "euglenozoa", "heterolobosea",
    "metamonada", "parabasalia", "fornicata", "haptista", "haptophyta",
    "cryptophyceae", "cryptophyta", "choanoflagellata", "ichthyosporea",
    "filasterea", "nucleariidae",
})
EUKARYOTE_ANCESTOR_CLADES = frozenset({"eukaryota", "eukarya", "opisthokonta"})
CELLULAR_ANCESTOR_CLADES = frozenset({"cellular organisms", "root"})
PAIRED_MARKER_ARTIFACTS = frozenset({
    "paired_marker_candidates.tsv",
    "paired_marker_by_sample.tsv",
    "paired_marker_summary.tsv",
    "paired_marker_sequence_only.tsv",
    "paired_marker_report.md",
})


def _verify_generated_folder(folder: Path, what: str) -> None:
    """Verify `folder` whenever `manifest.is_generated` holds."""
    if folder.is_dir() and manifest.is_generated(folder):
        seal_name = (
            "provenance.json"
            if (folder / "provenance.json").exists() and not (folder / manifest.NAME).exists()
            else manifest.NAME
        )
        manifest.verify(folder, name=seal_name, what=what)


def _norm_taxon(name: str, rank: str = "S") -> str:
    s = str(name or "").strip()
    s = re.sub(r"^(?:d_\d+|[dkpcofgst])__", "", s, flags=re.IGNORECASE)
    s = re.sub(r"\s+", " ", s.replace("_", " ").strip())
    return s


def _is_unspecified_species_token(raw_label: str) -> bool:
    cleaned = _norm_taxon(str(raw_label or "").strip(), "S").lower()
    if not cleaned or cleaned in UNSPECIFIED_TOKENS:
        return True
    if cleaned.endswith((" sp", " sp.", " spp", " spp.")):
        return True
    if cleaned.startswith(("uncultured ", "unidentified ", "unknown ", "unclassified ", "unassigned ")):
        return True
    if "/" in cleaned or " or " in cleaned or "group" in cleaned or "incertae sedis" in cleaned:
        return True
    return False


def _is_ambiguous_species_label(raw_label: str) -> bool:
    if _is_unspecified_species_token(raw_label):
        return True
    return len(_norm_taxon(raw_label, "S").split()) < 2


def _genus_from_taxon(name: str) -> str:
    norm = _norm_taxon(name, "S")
    return norm.split()[0].lower() if norm else ""


def _infer_kingdom(lineage: str, label: str = "") -> str:
    lin_parts = [p.strip() for p in re.split(r"[;|]+", str(lineage or "")) if p.strip()]
    lbl_parts = [p.strip() for p in re.split(r"[;|]+", str(label or "")) if p.strip()]
    lin_tokens = {_norm_taxon(p, "K").lower() for p in lin_parts}
    all_tokens = lin_tokens | ({_norm_taxon(p, "K").lower() for p in lbl_parts} if not lin_tokens else set())
    if all_tokens & FUNGAL_CLADES:
        return "Fungi"
    if (all_tokens & VIRAL_CLADES) or any(
        t.endswith(("viridae", "virales", "viricetes", "viricotina", "viricota")) or "viroid" in t for t in lin_tokens
    ):
        return "Viruses"
    if all_tokens & ARCHAEAL_CLADES:
        return "Archaea"
    if all_tokens & BACTERIAL_CLADES:
        return "Bacteria"
    if all_tokens & NONFUNGAL_EUKARYOTE_CLADES:
        return "Eukaryota_nonfungal"
    if all_tokens & EUKARYOTE_ANCESTOR_CLADES:
        return "Eukaryota_unresolved"
    if all_tokens & CELLULAR_ANCESTOR_CLADES:
        return "cellular_unresolved"
    return "Unknown"


def _is_kingdom_indeterminate_for_assay(assay: str, kingdom: str) -> bool:
    a = str(assay or "").strip().upper()
    if "ITS" in a:
        return kingdom in {"Unknown", "cellular_unresolved", "Eukaryota_unresolved"}
    if "16S" in a:
        return kingdom in {"Unknown", "cellular_unresolved"}
    return False


def _in_assay_scope(assay: str, kingdom: str, *, include_archaea_16s: bool = True) -> bool:
    a = str(assay or "").strip().upper()
    if "ITS" in a:
        return kingdom == "Fungi"
    if "16S" in a:
        allowed = {"Bacteria"} | ({"Archaea"} if include_archaea_16s else set())
        return kingdom in allowed
    return True


def _assay_has_kingdom_scope(assay: str) -> bool:
    a = str(assay or "").strip().upper()
    return "ITS" in a or "16S" in a


def _sample_id_from_report_path(fp: Path) -> str:
    name = fp.name
    for comp in (".gz", ".bz2"):
        if name.endswith(comp):
            name = name[: -len(comp)]
            break
    for suf in REPORT_SUFFIXES:
        if name.endswith(suf):
            name = name[: -len(suf)]
            break
    if not name:
        raise ValueError(f"{fp}: cannot derive sample ID from filename {fp.name!r}")
    return name


def _try_read_sample_path_manifest(fp: Path, method_name: str) -> dict[str, Path] | None:
    first_line = ""
    with open_text(fp) as fh:
        for raw in fh:
            stripped = raw.strip()
            if stripped and not stripped.startswith("#"):
                first_line = raw.rstrip("\r\n")
                break
    if "\t" not in first_line:
        return None
    cols = [c.strip() for c in first_line.split("\t")]
    low_hdr = {c.lower(): c for c in cols}
    s_col = next((low_hdr[k] for k in ("shotgun_run", "sample_id", "sample", "run") if k in low_hdr), None)
    p_col = next((low_hdr[k] for k in ("path", "report_path", "report", "file", "filepath") if k in low_hdr), None)
    if not (s_col and p_col):
        return None

    mdf = pd.read_csv(fp, sep="\t", dtype=str, keep_default_na=False)
    out: dict[str, Path] = {}
    for row in mdf.to_dict("records"):
        sid = str(row.get(s_col, "")).strip()
        raw_p = str(row.get(p_col, "")).strip()
        if not sid or not raw_p:
            raise ValueError(f"{fp}: empty sample ID or path in {method_name} mapping manifest")
        if sid in out:
            raise ValueError(f"{fp}: duplicate sample ID {sid!r} in {method_name} mapping manifest")
        resolved = Path(raw_p) if Path(raw_p).is_absolute() else (fp.parent / raw_p)
        if not resolved.is_file():
            raise FileNotFoundError(f"{fp}: report file for sample {sid!r} not found: {resolved}")
        out[sid] = resolved
    if not out:
        raise ValueError(f"{fp}: empty {method_name} mapping manifest")
    return out


def _resolve_report_mapping(
    path: str | Path | dict[str, str | Path],
    fmt: str,
    method_name: str,
    sample_names: list[str] | None,
) -> tuple[dict[str, Path], list[Path]]:
    expected = set(sample_names) if sample_names else None
    if isinstance(path, dict):
        reps: dict[str, Path] = {}
        for k, v in path.items():
            sid = str(k).strip()
            fp = Path(v)
            if not sid:
                raise ValueError(f"{method_name}: empty sample ID in mapping")
            if not fp.is_file():
                raise FileNotFoundError(f"{method_name}: report file for {sid!r} not found: {fp}")
            reps[sid] = fp
        if expected is not None and not (set(reps) & expected):
            raise ValueError(
                f"{method_name}: mapped sample ID(s) {sorted(reps)} do not match paired shotgun_run IDs {sample_names[:5]}"
            )
        return reps, [fp.parent for fp in reps.values()]

    if isinstance(path, str) and "=" in path and not Path(path).exists():
        sid_raw, fp_raw = path.split("=", 1)
        sid = sid_raw.strip()
        fp = Path(fp_raw.strip())
        if not sid:
            raise ValueError(f"{method_name}: empty sample ID in mapping {path!r}")
        if not fp.is_file():
            raise FileNotFoundError(f"{method_name}: report file for {sid!r} not found: {fp}")
        if expected is not None and sid not in expected:
            raise ValueError(
                f"{method_name}: mapped sample ID {sid!r} does not match paired shotgun_run IDs {sample_names[:5]}"
            )
        return {sid: fp}, [fp.parent]

    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"{method_name}: path does not exist: {p}")

    if p.is_dir():
        patterns = (
            ("*.kreport", "*.report", "*.kraken2.report", "*.kraken2.kreport", "*.kraken2", "*.report.tsv", "*.kreport.tsv")
            if fmt == "kraken2"
            else ("*.quant.tsv", "*.cfr.quant.tsv", "*.cfr.tsv", "*.tsv")
        )
        reps = {}
        for pat in patterns:
            files = sorted(f for f in p.glob(pat) if f.is_file())
            if files:
                for f in files:
                    sid = _sample_id_from_report_path(f)
                    if sid in reps:
                        raise ValueError(f"{p}: duplicate sample ID {sid!r} from {reps[sid].name} and {f.name}")
                    reps[sid] = f
                break
        if not reps:
            label = "*.kreport or *.report" if fmt == "kraken2" else "*.quant.tsv or *.tsv"
            raise FileNotFoundError(f"{p}: no {label} files found")
        return reps, [p]

    mapped = _try_read_sample_path_manifest(p, method_name)
    if mapped is not None:
        if expected is not None and not (set(mapped) & expected):
            raise ValueError(
                f"{method_name}: mapped sample ID(s) {sorted(mapped)} in {p} do not match paired shotgun_run IDs {sample_names[:5]}"
            )
        return mapped, [p.parent, *(fp.parent for fp in mapped.values())]

    stem = _sample_id_from_report_path(p)
    if expected is not None and stem not in expected:
        raise ValueError(
            f"{method_name}: single report file {p.name!r} derived sample ID {stem!r}, which does not match "
            f"paired shotgun_run IDs {sample_names[:5]}; rename the file to match the run ID or pass '<shotgun_run>={p}'"
        )
    return {stem: p}, [p.parent]


def _load_shotgun_table(
    path: str | Path | dict[str, str | Path],
    fmt: str,
    rank: str,
    method_name: str,
    sample_names: list[str] | None = None,
    verify_manifests: bool = True,
) -> tuple[adapters.MethodProfile, dict[str, str], dict[str, dict[str, float]]]:
    lineages: dict[str, str] = {}
    uniq_map: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))

    if fmt == "unclassified_meta":
        if isinstance(path, dict):
            raise ValueError(f"{method_name}: unclassified_meta format expects a directory path, not a mapping")
        p = Path(path)
        tdir = p
        if (p / f"04_taxa_{rank}_em" / "merged" / "features.tsv").exists() or (p / f"04_taxa_{rank}_em" / "merged" / "counts.tsv").exists():
            tdir = p / f"04_taxa_{rank}_em" / "merged"
        elif (p / "merged" / "features.tsv").exists() or (p / "merged" / "counts.tsv").exists():
            tdir = p / "merged"
        upath = tdir / "unique_counts.tsv"
        if verify_manifests:
            _verify_generated_folder(p, f"{method_name} outputs")
            if tdir != p:
                _verify_generated_folder(tdir.parent, f"{method_name} outputs")
                _verify_generated_folder(tdir, f"{method_name} outputs")
            _verify_generated_folder(p / "04_panel", f"{method_name} panel outputs")
            consumed = [f for f in (tdir / "counts.tsv", tdir / "features.tsv", upath) if f.is_file()]
            manifest.verify_consumed(consumed, what=f"{method_name} outputs")
        prof = adapters.parse_unclassified_meta(
            p, rank=rank, method_name=method_name, verify_manifests=verify_manifests,
        )
        feats = pd.read_csv(tdir / "features.tsv", sep="\t", dtype=str, keep_default_na=False)
        for r in feats.itertuples(index=False):
            lin = getattr(r, "lineage", "")
            lab = _norm_taxon(getattr(r, "label", r.feature_id), rank).lower()
            if lin:
                lineages[str(r.feature_id)] = lin
                lineages[lab] = lin
        if upath.is_file():
            udf = pd.read_csv(upath, sep="\t", dtype={"feature_id": str}).set_index("feature_id")
            lab_of = dict(zip(feats["feature_id"], feats.get("label", feats["feature_id"])))
            icls_of = dict(zip(feats["feature_id"], feats.get("identity_class", "")))
            for fid in udf.index:
                if icls_of.get(fid, "") in UNRESOLVED_CLASSES:
                    continue
                tnorm = _norm_taxon(lab_of.get(fid, fid), rank).lower()
                for s in prof.samples:
                    if s in udf.columns:
                        uniq_map[s][tnorm] += float(udf.at[fid, s])
        return prof, lineages, uniq_map

    if fmt == "kraken2":
        reps, check_dirs = _resolve_report_mapping(path, fmt, method_name, sample_names)
        if verify_manifests:
            seen_dirs: set[Path] = set()
            for d in check_dirs:
                rd = d.resolve()
                if rd not in seen_dirs:
                    _verify_generated_folder(d, f"{method_name} outputs")
                    seen_dirs.add(rd)
            manifest.verify_consumed(list(reps.values()), what=f"{method_name} outputs")
        prof = adapters.parse_kraken2_reports(reps, rank=rank, method_name=method_name)
        for rep_p in reps.values():
            rep = taxa.parse_report(Path(rep_p), rank=rank, report_format="kraken2")
            for tid, lin in rep.lineages.items():
                if lin:
                    lineages[str(tid)] = lin
                    nm = _norm_taxon(rep.names.get(tid, ""), rank).lower()
                    if nm:
                        lineages[nm] = lin
        return prof, lineages, uniq_map

    if fmt == "centrifuger_quant":
        qfiles, check_dirs = _resolve_report_mapping(path, fmt, method_name, sample_names)
        if verify_manifests:
            seen_dirs = set()
            for d in check_dirs:
                rd = d.resolve()
                if rd not in seen_dirs:
                    _verify_generated_folder(d, f"{method_name} outputs")
                    seen_dirs.add(rd)
            manifest.verify_consumed(list(qfiles.values()), what=f"{method_name} outputs")
        prof = adapters.parse_centrifuger_quant(qfiles, rank=rank, output_format=0, method_name=method_name)
        return prof, lineages, uniq_map

    raise ValueError(f"Unsupported shotgun format {fmt!r}")


def _read_marker_dataframe(path: Path) -> pd.DataFrame:
    """Read a TSV/BIOM-exported marker table, skipping banner comments while keeping `#OTU ID` headers."""
    header: list[str] | None = None
    rows: list[list[str]] = []
    with open_text(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if header is None:
                cols = line.split("\t")
                c0 = cols[0].strip().lower()
                c0_clean = c0.lstrip("#").strip()
                if line.startswith("#"):
                    is_banner = c0.startswith(("# constructed from", "# generated", "# created", "# biom", "# qiime"))
                    is_known_hdr = c0_clean in MARKER_HEADER_FIRST_COLS
                    has_multi_cols = len(cols) >= 2 and any(c.strip() for c in cols[1:])
                    if is_banner or not (is_known_hdr or (has_multi_cols and all(c.strip() for c in cols))):
                        continue
                header = [c.strip() for c in cols]
                continue
            if line.startswith("#") and "\t" not in line:
                continue
            parts = line.split("\t")
            if len(parts) > len(header):
                raise ValueError(
                    f"{path}: data row has {len(parts)} columns but header has {len(header)}: {line[:120]!r}"
                )
            if len(parts) < len(header):
                parts.extend([""] * (len(header) - len(parts)))
            rows.append(parts)
    if header is None or len(header) < 2:
        raise ValueError(f"{path}: could not find a multi-column tab-delimited marker header")
    return pd.DataFrame(rows, columns=header)


class _MarkerTableDetails(NamedTuple):
    exact: dict[str, dict[str, float]]
    unresolved_genus: dict[str, dict[str, float]]
    totals: dict[str, float]
    detected_unit: str
    present_runs: set[str]
    observed_runs: set[str]
    missing_exact: dict[str, set[str]]
    missing_genus: dict[str, set[str]]


def _parse_marker_value(raw: Any, path: Path, col: str) -> float | None:
    if raw is None:
        return None
    raw_v = str(raw).strip()
    if raw_v.upper() in EMPTY_CELL_TOKENS:
        return None
    try:
        val = float(raw_v)
    except ValueError as exc:
        raise ValueError(f"{path}: non-numeric marker value {raw_v!r} in column {col!r}") from exc
    if not math.isfinite(val):
        raise ValueError(f"{path}: non-finite marker value {raw_v!r} in column {col!r}")
    if val < 0.0:
        raise ValueError(f"{path}: negative marker value {raw_v!r} in column {col!r}")
    return 0.0 if val == 0.0 else val


def _classify_marker_taxon(
    tax_str: str,
    lin_str: str,
    row_rank: str,
    rank: str,
) -> tuple[str, tuple[str, ...]]:
    raw_source = (lin_str or tax_str).strip()
    parts = [x.strip() for x in raw_source.split(";") if x.strip()]
    genus = ""
    species_raw = ""
    has_rank_prefix = False
    has_species_token = False
    for part in parts:
        pl = part.lower()
        if re.match(r"^(?:d_\d+|[dkpcofgst])__", pl):
            has_rank_prefix = True
        if pl.startswith(("g__", "d_5__")):
            gclean = _norm_taxon(part, "G").lower()
            if gclean and gclean not in UNSPECIFIED_TOKENS:
                genus = gclean
        elif pl.startswith(("s__", "d_6__")):
            has_species_token = True
            species_raw = part

    eff_rank = row_rank.strip().upper() if row_rank else rank
    genus_label = genus or (_genus_from_taxon(tax_str) if not has_rank_prefix else "")
    # A named binomial species token (s__Escherichia coli) wins over a hyphenated genus (issue #139).
    named_species = (
        rank == "S" and has_species_token and not _is_unspecified_species_token(species_raw)
        and " " in _norm_taxon(species_raw, "S").strip()
    )
    if eff_rank in ("G", "S") and not named_species and re.fullmatch(r"[a-z]+(?:-[a-z]+)+", genus_label):
        return "unresolved_genus", tuple(sorted(set(genus_label.split("-"))))

    if rank == "G":
        if has_rank_prefix and ";" in raw_source:
            g = genus
            if not g and species_raw:
                sp_tmp = _norm_taxon(species_raw, "S").lower()
                if " " in sp_tmp and not _is_unspecified_species_token(sp_tmp):
                    g = _genus_from_taxon(sp_tmp)
        else:
            raw_lbl = species_raw or (parts[-1] if (parts and ";" in raw_source) else (tax_str or lin_str))
            g = genus or _genus_from_taxon(raw_lbl)
        if g and g not in UNSPECIFIED_TOKENS:
            return "exact", (g,)
        return "none", ()

    # Scoring at Species (S): reject rows above genus and avoid fabricating binomials from genus-only prefixes
    if eff_rank in ("D", "K", "P", "C", "O", "F"):
        return "none", ()
    if eff_rank == "G":
        g = genus or (_genus_from_taxon(tax_str or lin_str) if not has_rank_prefix else "")
        if g and g not in UNSPECIFIED_TOKENS:
            return "unresolved_genus", (g,)
        return "none", ()

    if has_rank_prefix and ";" in raw_source:
        if not has_species_token:
            # In long format with a separate specific taxon_name column alongside a genus-level lineage, allow tax_str
            if lin_str and tax_str and tax_str.strip() != lin_str.strip() and not _is_ambiguous_species_label(tax_str):
                raw_lbl = tax_str.strip()
            else:
                if genus and genus not in UNSPECIFIED_TOKENS:
                    return "unresolved_genus", (genus,)
                return "none", ()
        else:
            raw_lbl = species_raw
    else:
        raw_lbl = parts[-1] if (parts and ";" in raw_source) else (tax_str or lin_str)

    if _is_unspecified_species_token(raw_lbl):
        g = genus or (_genus_from_taxon(raw_lbl) if not has_rank_prefix else "")
        if g and g not in UNSPECIFIED_TOKENS:
            return "unresolved_genus", (g,)
        return "none", ()

    sp_clean = _norm_taxon(raw_lbl, "S").lower()
    if genus and sp_clean == genus:
        return "unresolved_genus", (genus,)
    sp_norm = f"{genus} {sp_clean}" if (" " not in sp_clean and genus) else sp_clean
    if _is_ambiguous_species_label(sp_norm):
        g = genus or _genus_from_taxon(sp_norm)
        if g and g not in UNSPECIFIED_TOKENS:
            return "unresolved_genus", (g,)
        return "none", ()
    return "exact", (sp_norm,)


def _parse_marker_table_details(
    path: str | Path,
    *,
    rank: str = "S",
    marker_unit: str = "auto",
) -> _MarkerTableDetails:
    """Parse long or wide (including BIOM/QIIME `#OTU ID`) marker tables and detect value units."""
    if marker_unit not in MARKER_UNITS:
        raise ValueError(f"marker_unit must be one of {MARKER_UNITS}, got {marker_unit!r}")
    p = Path(path)
    df = _read_marker_dataframe(p)
    if df.empty:
        raise ValueError(f"{p}: marker table has no data rows")
    low_cols = {c.strip().lower(): c for c in df.columns}
    exact: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    unresolved_genus: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    totals: dict[str, float] = defaultdict(float)
    present_runs: set[str] = set()
    observed_runs: set[str] = set()
    runs_with_na: set[str] = set()
    missing_exact: dict[str, set[str]] = defaultdict(set)
    missing_genus: dict[str, set[str]] = defaultdict(set)
    nonzero_vals: list[float] = []
    any_observed = False

    def _add_entry(mrun: str, tax_str: str, lin_str: str, row_rank: str, val: float | None) -> None:
        nonlocal any_observed
        if not mrun:
            return
        present_runs.add(mrun)
        kind, targets = _classify_marker_taxon(tax_str, lin_str, row_rank, rank)
        if val is None:
            runs_with_na.add(mrun)
            if kind == "exact":
                for t in targets:
                    missing_exact[mrun].add(t)
            elif kind == "unresolved_genus":
                for g in targets:
                    missing_genus[mrun].add(g)
            return
        any_observed = True
        observed_runs.add(mrun)
        totals.setdefault(mrun, 0.0)
        if val <= 0.0:
            return
        nonzero_vals.append(val)
        totals[mrun] += val
        if kind == "exact":
            for t in targets:
                exact[mrun][t] += val
        elif kind == "unresolved_genus":
            # A grouped genus annotation provides one observation compatible with each member
            # without adding to the run total again.
            for g in targets:
                unresolved_genus[mrun][g] += val

    # Detect long format vs wide matrix format
    run_col = low_cols.get("marker_run") or low_cols.get("sample")
    tax_col = (low_cols.get("taxon") or low_cols.get("taxon_name") or low_cols.get("species")
               or low_cols.get("feature") or low_cols.get("lineage") or low_cols.get("#otu id") or low_cols.get("otu id"))
    val_col = next((low_cols[key] for key in ("count", "reads", "proportion", "percent", "abundance", "value")
                    if key in low_cols), None)
    declared_unit = None

    if run_col and tax_col and val_col:
        declared_unit = {"count": "count", "reads": "count", "proportion": "proportion",
                         "percent": "percent"}.get(val_col.lower())
        lin_col = low_cols.get("lineage", "") or low_cols.get("taxonomy", "")
        rk_col = low_cols.get("rank", "")
        for r in df.itertuples(index=False):
            rd = dict(zip(df.columns, r))
            val = _parse_marker_value(rd[val_col], p, val_col)
            _add_entry(
                str(rd[run_col]).strip(),
                str(rd[tax_col]),
                str(rd[lin_col]) if (lin_col and lin_col != tax_col) else "",
                str(rd[rk_col]) if rk_col else "",
                val,
            )
    else:
        id_col = df.columns[0]
        lin_col = (low_cols.get("lineage") or low_cols.get("taxonomy")
                   or low_cols.get("consensus lineage") or low_cols.get("taxon") or "")
        rk_col = low_cols.get("rank", "")
        skip = {id_col, *(c for c in (lin_col, rk_col, low_cols.get("taxon_id", ""), low_cols.get("confidence", "")) if c)}
        run_cols = [c for c in df.columns if c not in skip]
        if not run_cols:
            raise ValueError(f"{p}: no sample/run columns found in wide marker table")
        for rc in run_cols:
            present_runs.add(str(rc))
        id_is_generic = id_col.strip().lower().lstrip("#").strip() in ("otu id", "otu_id", "feature id", "feature_id", "id")
        for r in df.itertuples(index=False):
            rd = dict(zip(df.columns, r))
            tstr = str(rd[id_col])
            lstr = str(rd[lin_col]) if (lin_col and lin_col != id_col) else (tstr if ";" in tstr else "")
            if id_is_generic and lin_col and lin_col != id_col:
                tstr = lstr
            rstr = str(rd[rk_col]) if rk_col else ""
            for rc in run_cols:
                val = _parse_marker_value(rd[rc], p, rc)
                _add_entry(str(rc), tstr, lstr, rstr, val)

    col_sums = [s for s in totals.values() if s > 0]
    complete_col_sums = [s for r, s in totals.items() if s > 0 and r not in runs_with_na]
    has_fraction = any(not v.is_integer() for v in nonzero_vals)
    if marker_unit != "auto":
        detected_unit = marker_unit
    elif declared_unit:
        detected_unit = declared_unit
    elif not any_observed:
        detected_unit = "count"
    elif nonzero_vals and all(v.is_integer() for v in nonzero_vals) and max(col_sums) > 100:
        detected_unit = "count"
    elif has_fraction and complete_col_sums and all(abs(s - 1) <= 1e-6 for s in complete_col_sums) and all(s <= 1.0 + 1e-6 for s in col_sums):
        detected_unit = "proportion"
    elif has_fraction and complete_col_sums and all(abs(s - 100) <= 1e-4 for s in complete_col_sums) and all(s <= 100.0 + 1e-4 for s in col_sums):
        detected_unit = "percent"
    else:
        raise ValueError(f"{p}: ambiguous marker values; specify --marker-unit count, proportion, or percent")

    return _MarkerTableDetails(
        exact=exact,
        unresolved_genus=unresolved_genus,
        totals=totals,
        detected_unit=detected_unit,
        present_runs=present_runs,
        observed_runs=observed_runs,
        missing_exact=missing_exact,
        missing_genus=missing_genus,
    )


def load_marker_table(
    path: str | Path,
    *,
    rank: str = "S",
    marker_unit: str = "auto",
) -> tuple[dict[str, dict[str, float]], dict[str, dict[str, float]], dict[str, float]]:
    """Parse either long or wide marker tables (including semicolon-delimited QIIME/OTU L7 formats).

    Returns:
      - `exact_counts[marker_run][taxon_norm_lower] -> value`
      - `unresolved_genus[marker_run][genus_lower] -> sum of ambiguous/genus-level values`
      - `total_reads[marker_run] -> total marker reads`
    """
    details = _parse_marker_table_details(path, rank=rank, marker_unit=marker_unit)
    return details.exact, details.unresolved_genus, details.totals


def evaluate_paired_markers(
    *,
    pairs_tsv: str | Path | None,
    shotgun_baseline: str | Path,
    shotgun_recovered: str | Path,
    marker_table: str | Path,
    outdir: str | Path,
    baseline_format: str = "unclassified_meta",
    recovered_format: str = "unclassified_meta",
    sample_metadata: str | Path | None = None,
    only_qc_pass: bool = False,
    rank: str = "S",
    min_shotgun_count: float = 1.0,
    min_marker_count: float | None = None,
    min_marker_reads: float = 0.0,
    marker_unit: str = "auto",
    include_archaea_16s: bool = True,
    verify_manifests: bool = True,
) -> dict[str, Any]:
    """Compare shotgun baseline & assembly-recovered candidates against paired marker data."""
    if marker_unit not in MARKER_UNITS:
        raise ValueError(f"marker_unit must be one of {MARKER_UNITS}, got {marker_unit!r}")
    if min_marker_count is not None and float(min_marker_count) <= 0.0:
        raise ValueError(f"min_marker_count must be > 0, got {min_marker_count!r}")

    pairs_path = Path(pairs_tsv) if pairs_tsv is not None else DEFAULT_PAIRS_TSV
    pairs = pd.read_csv(pairs_path, sep="\t", dtype=str, keep_default_na=False)
    req_cols = {"biosample", "shotgun_run", "marker_assay", "marker_run"}
    if not req_cols <= set(pairs.columns):
        raise ValueError(f"{pairs_path}: missing required columns {sorted(req_cols - set(pairs.columns))}")

    if sample_metadata is not None:
        meta = pd.read_csv(sample_metadata, sep="\t", dtype=str, keep_default_na=False).copy()
        join_keys = [k for k in ("biosample", "shotgun_run", "marker_run") if k in meta.columns and k in pairs.columns]
        if not join_keys:
            raise ValueError(f"{sample_metadata}: needs a 'biosample', 'shotgun_run', or 'marker_run' column")
        for jk in join_keys:
            meta[jk] = meta[jk].astype(str).str.strip()
            pairs[jk] = pairs[jk].astype(str).str.strip()
            if (meta[jk] == "").any():
                raise ValueError(f"{sample_metadata}: empty {jk!r} key in sample metadata")
        dup_mask = meta.duplicated(subset=join_keys, keep=False)
        if dup_mask.any():
            dup_preview = (
                sorted(set(meta.loc[dup_mask, join_keys[0]]))
                if len(join_keys) == 1
                else meta.loc[dup_mask, join_keys].drop_duplicates().to_dict("records")
            )
            raise ValueError(
                f"{sample_metadata}: duplicate join key(s) on {join_keys} in sample metadata: {dup_preview[:5]}"
            )
        orig_cols = set(pairs.columns)
        meta_non_key_cols = [c for c in meta.columns if c not in join_keys]
        pairs = pairs.merge(meta, on=join_keys, how="left", suffixes=("", "_meta"), validate="many_to_one")
        for c in meta_non_key_cols:
            if c in orig_cols:
                meta_c = f"{c}_meta"
                raw_meta = pairs[meta_c].fillna("").astype(str).str.strip()
                raw_orig = pairs[c].fillna("").astype(str).str.strip()
                has_meta = ~raw_meta.str.upper().isin(EMPTY_CELL_TOKENS)
                pairs[c] = raw_meta.where(has_meta, raw_orig)
                pairs = pairs.drop(columns=[meta_c])
            else:
                pairs[c] = pairs[c].fillna("").astype(str)
        if "qc_pass_both" in pairs.columns and "qc_pass" in pairs.columns:
            raw_both = pairs["qc_pass_both"].fillna("").astype(str).str.strip()
            raw_single = pairs["qc_pass"].fillna("").astype(str).str.strip()
            both_has_val = ~raw_both.str.upper().isin(EMPTY_CELL_TOKENS)
            pairs["qc_pass_both"] = raw_both.where(both_has_val, raw_single)

    n_pairs_initial = len(pairs)
    qc_summary_note = "QC filter: disabled (`--only-qc-pass` not set)"
    qc_counts = {"initial": n_pairs_initial, "passed": n_pairs_initial, "failed": 0, "unassessed": 0}
    if only_qc_pass:
        qc_col = next((c for c in ("qc_pass_both", "qc_pass") if c in pairs.columns), None)
        if qc_col is None:
            raise ValueError(
                "--only-qc-pass requires a 'qc_pass_both' (or 'qc_pass') column in pairs or --sample-metadata"
            )
        pass_vals = {"TRUE", "1", "YES"}
        fail_vals = {"FALSE", "0", "NO"}
        empty_vals = set(EMPTY_CELL_TOKENS)
        norm_qc = pairs[qc_col].astype(str).str.strip().str.upper()
        invalid_qc = sorted({v for v in norm_qc if v not in (pass_vals | fail_vals | empty_vals)})
        if invalid_qc:
            raise ValueError(
                f"--only-qc-pass: invalid {qc_col} value(s) {invalid_qc}; expected true/false/1/0/yes/no or empty/NA"
            )
        is_pass = norm_qc.isin(pass_vals)
        is_fail = norm_qc.isin(fail_vals)
        is_unassessed = norm_qc.isin(empty_vals)
        n_qc_passed = int(is_pass.sum())
        n_qc_failed = int(is_fail.sum())
        n_qc_unassessed = int(is_unassessed.sum())
        if n_qc_passed == 0:
            raise ValueError(
                f"--only-qc-pass: 0 pairs passed {qc_col} "
                f"(failed={n_qc_failed}, unassessed={n_qc_unassessed}, total={n_pairs_initial})"
            )
        pairs = pairs[is_pass].copy()
        qc_counts = {
            "initial": n_pairs_initial,
            "passed": n_qc_passed,
            "failed": n_qc_failed,
            "unassessed": n_qc_unassessed,
        }
        qc_summary_note = (
            f"QC filter (`--only-qc-pass`, `{qc_col}`): {n_qc_passed} passed, "
            f"{n_qc_failed} excluded (failed), {n_qc_unassessed} excluded (unassessed/empty) "
            f"out of {n_pairs_initial} pair(s)"
        )

    # Step 1 (marker-blind): freeze shotgun baseline and recovered profiles BEFORE inspecting marker table
    sg_runs = list(dict.fromkeys(pairs["shotgun_run"]))
    base_prof, base_lin, _ = _load_shotgun_table(
        shotgun_baseline, baseline_format, rank, "shotgun_baseline",
        sample_names=sg_runs, verify_manifests=verify_manifests,
    )
    rec_prof, rec_lin, rec_uniq = _load_shotgun_table(
        shotgun_recovered, recovered_format, rank, "shotgun_recovered",
        sample_names=sg_runs, verify_manifests=verify_manifests,
    )
    pair_sg = set(pairs["shotgun_run"])
    base_sg = set(base_prof.samples)
    rec_sg = set(rec_prof.samples)
    missing_in_base = sorted((pair_sg & rec_sg) - base_sg)
    if missing_in_base:
        raise ValueError(
            f"Shotgun baseline is missing run(s) present in shotgun_recovered and pairs: {missing_in_base}. "
            "Cannot distinguish baseline-absent taxa from uncompared samples."
        )
    missing_in_rec = sorted((pair_sg & base_sg) - rec_sg)
    active_sg = base_sg & rec_sg
    pairs = pairs[pairs["shotgun_run"].isin(active_sg)].copy()
    if pairs.empty:
        raise ValueError(
            f"{pairs_path}: none of the shotgun_run IDs are present in both baseline {base_prof.samples} "
            f"and recovered {rec_prof.samples}"
        )

    # Track participant repeat visits within the evaluated cohort without inflating independent individual counts
    subj_col = next((c for c in ("participant_id", "subject_id", "host_subject_id") if c in pairs.columns), None)
    plot_col = next((c for c in ("plot_id", "site_id") if c in pairs.columns), None)
    seen_subjects: set[tuple[str, str, str]] = set()
    repeat_flags = []
    for r in pairs.itertuples(index=False):
        rd = r._asdict()
        sid = str(rd.get(subj_col, "")).strip() if subj_col else ""
        if sid:
            # Participant IDs are only unique within a project, and one visit has one row per marker assay.
            key = (str(rd.get("bioproject", "")).strip(), sid, str(rd.get("marker_assay", "")).strip())
            repeat_flags.append(key in seen_subjects)
            seen_subjects.add(key)
        else:
            repeat_flags.append(False)
    pairs["is_repeat_visit"] = repeat_flags

    all_lineages = {**base_lin, **rec_lin}
    b_cnt = base_prof.counts if base_prof.counts is not None else base_prof.proportions
    b_shr = base_prof.proportions
    b_meta = base_prof.feature_meta.drop_duplicates("feature_key").set_index("feature_key").to_dict("index") if not base_prof.feature_meta.empty else {}
    r_cnt = rec_prof.counts if rec_prof.counts is not None else rec_prof.proportions
    r_shr = rec_prof.proportions
    r_meta = rec_prof.feature_meta.drop_duplicates("feature_key").set_index("feature_key").to_dict("index") if not rec_prof.feature_meta.empty else {}

    # Index baseline detections by (run, normalized_taxon_lower)
    base_by_run: dict[str, dict[str, float]] = {s: defaultdict(float) for s in base_prof.samples}
    base_shr_by_run: dict[str, dict[str, float]] = {s: defaultdict(float) for s in base_prof.samples}
    for fkey in b_cnt.index:
        fm = b_meta.get(fkey, {})
        if str(fm.get("identity_class", "")) in UNRESOLVED_CLASSES or str(fkey).startswith("unresolved:"):
            continue
        tnorm = _norm_taxon(str(fm.get("label", fkey)), rank).lower()
        for s in base_prof.samples:
            val = float(b_cnt.at[fkey, s])
            if val > 0:
                base_by_run[s][tnorm] += val
                base_shr_by_run[s][tnorm] += float(b_shr.at[fkey, s])

    # Freeze recovered candidates & unresolved sequence-only panel features per active shotgun run
    active_pair_runs = set(pairs["shotgun_run"])
    frozen_named: dict[str, list[dict[str, Any]]] = defaultdict(list)
    seq_only_rows: list[dict[str, Any]] = []
    for s in rec_prof.samples:
        if s not in active_pair_runs:
            continue
        grouped_counts: dict[str, float] = defaultdict(float)
        grouped_shares: dict[str, float] = defaultdict(float)
        grouped_meta: dict[str, dict[str, str]] = {}
        for fkey in r_cnt.index:
            val = float(r_cnt.at[fkey, s])
            if val < min_shotgun_count:
                continue
            fm = r_meta.get(fkey, {})
            icls = str(fm.get("identity_class", ""))
            label = str(fm.get("label", fkey))
            if icls in UNRESOLVED_CLASSES or str(fkey).startswith("unresolved:"):
                seq_only_rows.append({
                    "shotgun_run": s,
                    "feature_key": str(fm.get("raw_feature_ids") or str(fkey).removeprefix("unresolved:")),
                    "label": label,
                    "identity_class": icls,
                    "source": str(fm.get("source", "")),
                    "shotgun_count": round(val, 6),
                    "shotgun_share": round(float(r_shr.at[fkey, s]), 6),
                })
                continue
            tnorm = _norm_taxon(label, rank).lower()
            grouped_counts[tnorm] += val
            grouped_shares[tnorm] += float(r_shr.at[fkey, s])
            grouped_meta.setdefault(tnorm, {
                "display_label": _norm_taxon(label, rank),
                "taxon_id": str(fm.get("taxon_id", "")),
                "source": str(fm.get("source", "")),
                "lineage": all_lineages.get(str(fm.get("raw_feature_ids", fkey)), all_lineages.get(tnorm, "")),
            })

        # Ensure baseline taxa still tracked even if dropped in recovered (usually retained)
        for tnorm in sorted(set(grouped_counts) | {k for k, v in base_by_run.get(s, {}).items() if v >= min_shotgun_count}):
            bc = float(base_by_run.get(s, {}).get(tnorm, 0.0))
            rc = float(grouped_counts.get(tnorm, 0.0))
            if bc < min_shotgun_count and rc < min_shotgun_count:
                continue
            c_class = "baseline_detected" if bc >= min_shotgun_count else "assembly_recovered"
            gmeta = grouped_meta.get(tnorm, {
                "display_label": tnorm,
                "taxon_id": "",
                "source": "baseline",
                "lineage": all_lineages.get(tnorm, ""),
            })
            frozen_named[s].append({
                "taxon_norm": tnorm,
                "taxon_label": gmeta["display_label"],
                "taxon_id": gmeta["taxon_id"],
                "lineage": gmeta["lineage"],
                "kingdom": _infer_kingdom(gmeta["lineage"], gmeta["display_label"]),
                "candidate_class": c_class,
                "shotgun_source": gmeta["source"],
                "baseline_count": round(bc, 6),
                "recovered_count": round(rc, 6),
                "recovered_share": round(float(grouped_shares.get(tnorm, 0.0)), 6),
                "recovered_unique_count": round(float(rec_uniq.get(s, {}).get(tnorm, 0.0)), 6),
            })

    # Step 2: Inspect marker table ONLY against the frozen candidate lists
    marker_details = _parse_marker_table_details(
        marker_table, rank=rank, marker_unit=marker_unit,
    )
    marker_exact = marker_details.exact
    marker_unres_genus = marker_details.unresolved_genus
    marker_totals = marker_details.totals
    detected_unit = marker_details.detected_unit
    marker_present_runs = marker_details.present_runs
    marker_observed_runs = marker_details.observed_runs
    marker_missing_exact = marker_details.missing_exact
    marker_missing_genus = marker_details.missing_genus

    matched_marker_runs = set(pairs["marker_run"]) & marker_present_runs
    if not matched_marker_runs:
        raise ValueError(
            f"{marker_table}: no marker_run columns/entries match active pairs "
            f"(expected one of {sorted(set(pairs['marker_run']))[:5]})"
        )

    def _is_marker_positive(val: float) -> bool:
        if val <= 0.0:
            return False
        if min_marker_count is not None:
            return val >= float(min_marker_count)
        if detected_unit in ("proportion", "percent"):
            return True
        return val >= 1.0

    if min_marker_count is not None:
        marker_thresh_desc = f">= {float(min_marker_count)}"
    elif detected_unit in ("proportion", "percent"):
        marker_thresh_desc = "> 0 (positive relative abundance)"
    else:
        marker_thresh_desc = ">= 1.0"

    candidate_rows: list[dict[str, Any]] = []
    by_sample_rows: list[dict[str, Any]] = []

    for pair in pairs.itertuples(index=False):
        pd_dict = pair._asdict()
        srun = str(pd_dict["shotgun_run"])
        mrun = str(pd_dict["marker_run"])
        assay = str(pd_dict["marker_assay"])
        bios = str(pd_dict["biosample"])
        biop = str(pd_dict.get("bioproject", ""))
        dom = str(pd_dict.get("domain", ""))
        subj = str(pd_dict.get(subj_col, "")) if subj_col else ""
        plot = str(pd_dict.get(plot_col, "")) if plot_col else ""
        rep_visit = bool(pd_dict["is_repeat_visit"])

        m_tot = float(marker_totals.get(mrun, 0.0))
        has_marker_run = mrun in marker_observed_runs
        if min_marker_reads > 0 and has_marker_run:
            if detected_unit == "count":
                low_depth_note = "low_marker_depth" if m_tot < min_marker_reads else ""
            else:
                low_depth_note = "depth_unassessed_relative_unit"
        else:
            low_depth_note = ""

        cands = frozen_named.get(srun, [])
        n_seq_only_s = sum(1 for r in seq_only_rows if r["shotgun_run"] == srun)

        for cclass in ("baseline_detected", "assembly_recovered"):
            sub_cands = [c for c in cands if c["candidate_class"] == cclass]
            counts_st = defaultdict(int)
            for cand in sub_cands:
                tnorm = cand["taxon_norm"]
                kingdom = cand["kingdom"]
                genus = _genus_from_taxon(cand["taxon_label"])
                cand_note = low_depth_note

                if not has_marker_run:
                    m_status = "missing_marker_data"
                    m_val = float("nan")
                elif _is_kingdom_indeterminate_for_assay(assay, kingdom):
                    m_status = "unresolvable_at_rank"
                    m_val = float("nan")
                    note_tag = "unknown_kingdom_taxonomy" if kingdom == "Unknown" else "unresolved_ancestor_taxonomy"
                    cand_note = ";".join(x for x in (low_depth_note, note_tag) if x)
                elif not _in_assay_scope(assay, kingdom, include_archaea_16s=include_archaea_16s):
                    m_status = "out_of_assay_scope"
                    m_val = 0.0
                else:
                    exact_val = float(marker_exact.get(mrun, {}).get(tnorm, 0.0))
                    genus_val = float(marker_unres_genus.get(mrun, {}).get(genus, 0.0))
                    has_missing_exact = tnorm in marker_missing_exact.get(mrun, set())
                    has_missing_genus = (
                        (tnorm in marker_missing_genus.get(mrun, set()))
                        if rank == "G"
                        else (genus in marker_missing_genus.get(mrun, set()))
                    )
                    # A positive marker value is support even if another row of the taxon is NA (issue #135).
                    if _is_marker_positive(exact_val):
                        m_status = "supported"
                        m_val = exact_val
                    elif has_missing_exact:
                        m_status = "missing_marker_data"
                        m_val = float("nan")
                        cand_note = ";".join(x for x in (low_depth_note, "missing_marker_value") if x)
                    elif _is_marker_positive(genus_val):
                        m_status = "unresolvable_at_rank"
                        m_val = genus_val
                    elif has_missing_genus:
                        m_status = "missing_marker_data"
                        m_val = float("nan")
                        cand_note = ";".join(x for x in (low_depth_note, "missing_marker_value") if x)
                    else:
                        m_status = "unsupported"
                        m_val = exact_val

                counts_st[m_status] += 1
                candidate_rows.append({
                    "domain": dom,
                    "bioproject": biop,
                    "biosample": bios,
                    "shotgun_run": srun,
                    "marker_assay": assay,
                    "marker_run": mrun,
                    "participant_or_plot": subj or plot,
                    "is_repeat_visit": rep_visit,
                    "rank": rank,
                    "candidate_class": cclass,
                    "taxon_label": cand["taxon_label"],
                    "taxon_id": cand["taxon_id"],
                    "kingdom": kingdom,
                    "shotgun_source": cand["shotgun_source"],
                    "baseline_count": cand["baseline_count"],
                    "recovered_count": cand["recovered_count"],
                    "recovered_unique_count": cand["recovered_unique_count"],
                    "recovered_share": cand["recovered_share"],
                    "marker_status": m_status,
                    "marker_count": m_val,
                    "marker_unit": detected_unit,
                    "marker_qc_reads": m_tot if has_marker_run else float("nan"),
                    "quality_note": cand_note,
                })

            n_sup = counts_st["supported"]
            n_unsup = counts_st["unsupported"]
            n_res = n_sup + n_unsup
            by_sample_rows.append({
                "domain": dom,
                "bioproject": biop,
                "biosample": bios,
                "shotgun_run": srun,
                "marker_assay": assay,
                "marker_run": mrun,
                "participant_or_plot": subj or plot,
                "is_repeat_visit": rep_visit,
                "candidate_class": cclass,
                "n_candidates": len(sub_cands),
                "n_in_scope_resolvable": n_res,
                "n_supported": n_sup,
                "n_unsupported": n_unsup,
                "n_unresolvable_at_rank": counts_st["unresolvable_at_rank"],
                "n_out_of_assay_scope": counts_st["out_of_assay_scope"],
                "n_missing_marker": counts_st["missing_marker_data"],
                "support_rate_among_resolvable": round(n_sup / n_res, 6) if n_res else float("nan"),
                "n_sequence_only_unresolved": n_seq_only_s if cclass == "assembly_recovered" else 0,
                "marker_unit": detected_unit,
                "marker_qc_reads": m_tot if has_marker_run else float("nan"),
                "quality_note": low_depth_note,
            })

    cand_cols = [
        "domain", "bioproject", "biosample", "shotgun_run", "marker_assay", "marker_run",
        "participant_or_plot", "is_repeat_visit", "rank", "candidate_class", "taxon_label",
        "taxon_id", "kingdom", "shotgun_source", "baseline_count", "recovered_count",
        "recovered_unique_count", "recovered_share", "marker_status", "marker_count",
        "marker_unit", "marker_qc_reads", "quality_note",
    ]
    sample_cols = [
        "domain", "bioproject", "biosample", "shotgun_run", "marker_assay", "marker_run",
        "participant_or_plot", "is_repeat_visit", "candidate_class", "n_candidates",
        "n_in_scope_resolvable", "n_supported", "n_unsupported", "n_unresolvable_at_rank",
        "n_out_of_assay_scope", "n_missing_marker", "support_rate_among_resolvable",
        "n_sequence_only_unresolved", "marker_unit", "marker_qc_reads", "quality_note",
    ]
    cand_df = pd.DataFrame(candidate_rows, columns=cand_cols)
    sample_df = pd.DataFrame(by_sample_rows, columns=sample_cols)
    seq_df = pd.DataFrame(seq_only_rows, columns=[
        "shotgun_run", "feature_key", "label", "identity_class", "source", "shotgun_count", "shotgun_share",
    ])

    summary_rows = []
    if not sample_df.empty:
        for (dom, biop, assay, cclass), grp in sample_df.groupby(
            ["domain", "bioproject", "marker_assay", "candidate_class"], sort=False
        ):
            n_sup = int(grp["n_supported"].sum())
            n_unsup = int(grp["n_unsupported"].sum())
            n_res = n_sup + n_unsup
            n_tot = int(grp["n_candidates"].sum())
            units = {u for u in grp["participant_or_plot"] if str(u).strip()}
            summary_rows.append({
                "domain": dom,
                "bioproject": biop,
                "marker_assay": assay,
                "rank": rank,
                "candidate_class": cclass,
                "n_samples": len(grp),
                "n_unique_units": len(units) if units else len(grp),
                "n_repeat_visit_samples": int(grp["is_repeat_visit"].sum()),
                "n_candidates_total": n_tot,
                "n_in_scope_resolvable": n_res,
                "n_supported": n_sup,
                "n_unsupported": n_unsup,
                "n_unresolvable_at_rank": int(grp["n_unresolvable_at_rank"].sum()),
                "n_out_of_assay_scope": int(grp["n_out_of_assay_scope"].sum()),
                "n_missing_marker": int(grp["n_missing_marker"].sum()),
                "support_rate_among_resolvable": round(n_sup / n_res, 6) if n_res else float("nan"),
                "support_rate_all": round(n_sup / n_tot, 6) if n_tot else float("nan"),
            })
    summary_cols = [
        "domain", "bioproject", "marker_assay", "rank", "candidate_class", "n_samples",
        "n_unique_units", "n_repeat_visit_samples", "n_candidates_total", "n_in_scope_resolvable",
        "n_supported", "n_unsupported", "n_unresolvable_at_rank", "n_out_of_assay_scope",
        "n_missing_marker", "support_rate_among_resolvable", "support_rate_all",
    ]
    summary_df = pd.DataFrame(summary_rows, columns=summary_cols)

    md_lines = [
        "# Paired Shotgun vs Amplicon Marker Verification (Figure 5B / 5C)",
        "",
        f"- Pairing manifest: `{pairs_path}` ({len(pairs)} active run pair(s) matched across baseline & recovered)",
        f"- {qc_summary_note}",
        f"- Shotgun baseline/recovered overlap: {len(pairs)} evaluated"
        + (f"; {len(missing_in_rec)} pair(s) excluded (present in baseline only, missing in recovered)" if missing_in_rec else ""),
        f"- Rank evaluated: `{rank}`; min shotgun count `{min_shotgun_count}`; marker unit `{detected_unit}`; min marker threshold `{marker_thresh_desc}`",
        "- Anti-circularity rule: shotgun baseline detections (`baseline_detected`) and assembly recoveries "
        "(`assembly_recovered`) were frozen prior to marker lookup; `unresolved_at_rank` / sequence-only panel features "
        "remain separate in `paired_marker_sequence_only.tsv`.",
        "- Assay scope & interpretation: ITS2 evaluates Fungi only (`Bacteria`/`Viruses`/non-fungal eukaryotic clades -> `out_of_assay_scope`); "
        "16S evaluates Bacteria/Archaea only (`Fungi`/`Viruses`/`Eukaryota` -> `out_of_assay_scope`); candidates with `Unknown` or unresolved "
        "ancestor kingdom taxonomy (e.g. `Eukaryota`-only under ITS2, `cellular organisms`/`root`) are classified as `unresolvable_at_rank` "
        "(excluded from `n_in_scope_resolvable`). Marker absence alone never "
        "establishes a shotgun false positive (may reflect primer bias or amplicon depth); marker copy-normalized "
        "quantities (`gene_copies` / `genome_copies`) are not used as shotgun abundance truth.",
        "",
        "## Stratified Summary",
        "",
    ]
    if not summary_df.empty:
        md_lines.append("| " + " | ".join(summary_df.columns) + " |")
        md_lines.append("| " + " | ".join("---" for _ in summary_df.columns) + " |")
        for _, r in summary_df.iterrows():
            vals = ["NA" if pd.isna(v) else str(v) for v in r]
            md_lines.append("| " + " | ".join(vals) + " |")
    md_text = "\n".join(md_lines) + "\n"

    out_path = Path(outdir).resolve()
    cand_p = out_path / "paired_marker_candidates.tsv"
    samp_p = out_path / "paired_marker_by_sample.tsv"
    summ_p = out_path / "paired_marker_summary.tsv"
    seq_p = out_path / "paired_marker_sequence_only.tsv"
    rep_p = out_path / "paired_marker_report.md"
    sealed_files = [cand_p.name, samp_p.name, summ_p.name, seq_p.name, rep_p.name]

    previous = manifest.previous_artifacts(out_path)
    manifest.begin(out_path, "paired-marker-eval")

    with staged(cand_p) as tmp:
        cand_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(samp_p) as tmp:
        sample_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(summ_p) as tmp:
        summary_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(seq_p) as tmp:
        seq_df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
    with staged(rep_p) as tmp:
        tmp.write_text(md_text)

    manifest.remove_stale(out_path, previous, sealed_files, allowed_names=PAIRED_MARKER_ARTIFACTS)
    manifest.seal(
        out_path,
        sealed_files,
        {
            "step": "paired-marker-eval",
            "pairs": str(pairs_path),
            "rank": rank,
            "n_pairs": len(pairs),
            "marker_unit": detected_unit,
            "only_qc_pass": only_qc_pass,
            "qc_counts": qc_counts,
        },
    )
    return {
        "outdir": str(out_path),
        "candidates_tsv": str(cand_p),
        "by_sample_tsv": str(samp_p),
        "summary_tsv": str(summ_p),
        "sequence_only_tsv": str(seq_p),
        "report_md": str(rep_p),
        "candidates": cand_df,
        "by_sample": sample_df,
        "summary": summary_df,
        "sequence_only": seq_df,
        "marker_unit": detected_unit,
        "qc_counts": qc_counts,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs", default=None, help="Pairing TSV (default: benchmarks/domain_repro/paired_marker_shotgun_runs.tsv)")
    ap.add_argument("--sample-metadata", default=None, help="Optional metadata TSV with participant/plot/QC columns")
    ap.add_argument("--only-qc-pass", action="store_true", help="Filter to qc_pass_both == true rows (errors if column missing)")
    ap.add_argument("--shotgun-baseline", required=True, help="Baseline shotgun output path")
    ap.add_argument("--baseline-format", default="unclassified_meta",
                    choices=["unclassified_meta", "kraken2", "centrifuger_quant"])
    ap.add_argument("--shotgun-recovered", required=True, help="Recovered unclassified_meta output path")
    ap.add_argument("--recovered-format", default="unclassified_meta",
                    choices=["unclassified_meta", "kraken2", "centrifuger_quant"])
    ap.add_argument("--marker-table", required=True, help="Paired 16S/ITS2 abundance/count TSV")
    ap.add_argument("--marker-unit", default="auto", choices=list(MARKER_UNITS),
                    help="Marker value units. Set explicitly for partial relative-abundance tables or ambiguous counts")
    ap.add_argument("--rank", default="S", choices=["G", "S"])
    ap.add_argument("--min-shotgun-count", type=float, default=1.0)
    ap.add_argument("--min-marker-count", type=float, default=None,
                    help="Minimum marker value for support (default: 1.0 for counts, >0 for proportions)")
    ap.add_argument("--min-marker-reads", type=float, default=0.0)
    ap.add_argument("--no-archaea-16s", action="store_true")
    ap.add_argument("--no-verify-manifests", action="store_true")
    ap.add_argument("-o", "--outdir", required=True)
    args = ap.parse_args(argv)

    res = evaluate_paired_markers(
        pairs_tsv=args.pairs,
        shotgun_baseline=args.shotgun_baseline,
        shotgun_recovered=args.shotgun_recovered,
        marker_table=args.marker_table,
        outdir=args.outdir,
        baseline_format=args.baseline_format,
        recovered_format=args.recovered_format,
        sample_metadata=args.sample_metadata,
        only_qc_pass=args.only_qc_pass,
        rank=args.rank,
        min_shotgun_count=args.min_shotgun_count,
        min_marker_count=args.min_marker_count,
        min_marker_reads=args.min_marker_reads,
        marker_unit=args.marker_unit,
        include_archaea_16s=not args.no_archaea_16s,
        verify_manifests=not args.no_verify_manifests,
    )
    print(Path(res["report_md"]).read_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
