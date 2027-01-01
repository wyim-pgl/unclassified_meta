"""Download and prepare the required references (`unclassified-meta download-refs`).

Layout written under --outdir (default refs/):
  viral/refseq_viral.fna               RefSeq viral genomes (+ BLAST database with the same prefix)
  viral/refseq_viral_protein.dmnd      RefSeq viral proteins, DIAMOND database
  rrna/plant_rrna.fasta                SILVA 138.2 plant/plastid/mitochondrial SSU+LSU + Rfam 5.8S (+ BLAST db)
  protein/sprot_viridiplantae.dmnd     Swiss-Prot reviewed Viridiplantae proteins, DIAMOND database
  human/human_t2t_chm13v2.fna          (optional, --only human) prepared human decoy (official T2T or user-provided)
  REFS_VERSION.tsv                     what was fetched, from where, when, sizes and sequence counts
A folder is reused only as a sealed generation (MANIFEST.json), and a downloaded part only when its sidecar
(<part>.release.json) names the same URL and release and its checksum still matches, so an interrupted run
resumes without ever mixing releases. A folder prepared by hand or copied from elsewhere is adopted with
`unclassified-meta seal-refs <dir>` (see seal_refs).
"""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
import logging
import os
import re
import shutil
import urllib.request
from pathlib import Path

from . import manifest
from .io_utils import open_text, refuse_overlap, staged
from .runner import require, sh
from .taxa import _dmp_fields

log = logging.getLogger("unclassified_meta")

REFSEQ_VIRAL_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/"
REFSEQ_MITO_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/"
REFSEQ_PLASTID_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/release/plastid/"
REFSEQ_RELEASE_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/release/RELEASE_NUMBER"
# MD5 checksum <tab> file name of every file of release N (release-catalog/README)
REFSEQ_CHECKSUMS_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/release/release-catalog/release{}.files.installed"
REFSEQ_GENOMIC_RE = re.compile(r'href="(viral\.\d+\.1\.genomic\.fna\.gz)"')
REFSEQ_PROTEIN_RE = re.compile(r'href="(viral\.\d+\.protein\.faa\.gz)"')
REFSEQ_MITO_RE = re.compile(r'href="(mitochondrion\.\d+\.\d+\.genomic\.fna\.gz)"')
REFSEQ_PLASTID_RE = re.compile(r'href="(plastid\.\d+\.\d+\.genomic\.fna\.gz)"')
NCBI_TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
SILVA_URL = "https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/"
SILVA_FILES = ("SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz", "SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz")
SILVA_KEEP = (";Chloroplastida;", ";Chloroplast;", ";Mitochondria;")
SILVA_METAZOA_KEEP = (";Metazoa;", ";Animalia;", ";Mitochondria;")
SILVA_EUK_HOST_KEEP = (";Chloroplastida;", ";Metazoa;", ";Animalia;", ";Chloroplast;", ";Mitochondria;")
ORGANELLE_FILES = (
    "human_mitochondrion.fna",
    "mouse_mitochondrion.fna",
    "metazoa_mitochondrion.fna",
    "viridiplantae_organelle.fna",
    "host_dietary_organelle.fna",
    "microbial_organelle_ox.fna",
)
ORGANELLE_NAMES = (
    "human_mitochondrion",
    "mouse_mitochondrion",
    "metazoa_mitochondrion",
    "viridiplantae_organelle",
    "host_dietary_organelle",
    "microbial_organelle_ox",
)

# Model-organism organelle presets: key -> (species_taxids, scientific_label, domain_group)
MODEL_ORGANELLE_SPECIES: dict[str, tuple[tuple[str, ...], str, str]] = {
    # Human & Mammalian / Vertebrate models
    "human": (("9606",), "Homo sapiens", "human"),
    "mouse": (("10090",), "Mus musculus", "animal"),
    "rat": (("10116",), "Rattus norvegicus", "animal"),
    "macaque": (("9544",), "Macaca mulatta", "animal"),
    "pig": (("9823",), "Sus scrofa", "animal"),
    "cattle": (("9913",), "Bos taurus", "animal"),
    "sheep": (("9940",), "Ovis aries", "animal"),
    "dog": (("9615",), "Canis lupus familiaris", "animal"),
    "chicken": (("9031",), "Gallus gallus", "animal"),
    "xenopus": (("8364", "8355"), "Xenopus tropicalis / laevis", "animal"),
    "zebrafish": (("7955",), "Danio rerio", "animal"),
    # Invertebrate models
    "drosophila": (("7227",), "Drosophila melanogaster", "animal"),
    "celegans": (("6239",), "Caenorhabditis elegans", "animal"),
    "honeybee": (("7460",), "Apis mellifera", "animal"),
    "mosquito": (("7159", "7165"), "Aedes aegypti / Anopheles gambiae", "animal"),
    # Plant & Green Algal models (plastid + mitochondrion)
    "arabidopsis": (("3702",), "Arabidopsis thaliana", "plant"),
    "rice": (("4530",), "Oryza sativa", "plant"),
    "maize": (("4577",), "Zea mays", "plant"),
    "wheat": (("4565",), "Triticum aestivum", "plant"),
    "tomato": (("4081",), "Solanum lycopersicum", "plant"),
    "tobacco": (("4097", "4100"), "Nicotiana tabacum / benthamiana", "plant"),
    "soybean": (("3847",), "Glycine max", "plant"),
    "medicago": (("3880",), "Medicago truncatula", "plant"),
    "poplar": (("3694",), "Populus trichocarpa", "plant"),
    "physcomitrium": (("3218",), "Physcomitrium patens", "plant"),
    "chlamydomonas": (("3055",), "Chlamydomonas reinhardtii", "plant"),
    # Yeast / Fungal & Protist models (opt-in host/spike-in via --organelle-species)
    "yeast": (("4932",), "Saccharomyces cerevisiae", "fungi_model"),
    "fission_yeast": (("4896",), "Schizosaccharomyces pombe", "fungi_model"),
    "neurospora": (("5141",), "Neurospora crassa", "fungi_model"),
    "aspergillus_nidulans": (("162425",), "Aspergillus nidulans", "fungi_model"),
    "candida": (("5476",), "Candida albicans", "fungi_model"),
    "dictyostelium": (("44689",), "Dictyostelium discoideum", "protist_model"),
}

MODEL_ORGANELLE_ALIASES: dict[str, str] = {
    "homo_sapiens": "human",
    "mus_musculus": "mouse",
    "rattus_norvegicus": "rat",
    "macaca_mulatta": "macaque",
    "rhesus": "macaque",
    "sus_scrofa": "pig",
    "bos_taurus": "cattle",
    "cow": "cattle",
    "ovis_aries": "sheep",
    "canis_lupus": "dog",
    "gallus_gallus": "chicken",
    "danio_rerio": "zebrafish",
    "drosophila_melanogaster": "drosophila",
    "fly": "drosophila",
    "caenorhabditis_elegans": "celegans",
    "c_elegans": "celegans",
    "worm": "celegans",
    "apis_mellifera": "honeybee",
    "arabidopsis_thaliana": "arabidopsis",
    "ath": "arabidopsis",
    "oryza_sativa": "rice",
    "zea_mays": "maize",
    "corn": "maize",
    "triticum_aestivum": "wheat",
    "solanum_lycopersicum": "tomato",
    "nicotiana_tabacum": "tobacco",
    "nicotiana_benthamiana": "tobacco",
    "nicotiana": "tobacco",
    "glycine_max": "soybean",
    "medicago_truncatula": "medicago",
    "populus_trichocarpa": "poplar",
    "physcomitrium_patens": "physcomitrium",
    "chlamydomonas_reinhardtii": "chlamydomonas",
    "saccharomyces_cerevisiae": "yeast",
    "s_cerevisiae": "yeast",
    "scerevisiae": "yeast",
    "budding_yeast": "yeast",
    "schizosaccharomyces_pombe": "fission_yeast",
    "s_pombe": "fission_yeast",
    "spombe": "fission_yeast",
    "pombe": "fission_yeast",
    "neurospora_crassa": "neurospora",
    "candida_albicans": "candida",
    "dictyostelium_discoideum": "dictyostelium",
}


def parse_organelle_species(spec) -> list[str]:
    """Normalise comma-separated or list `--organelle-species` values to canonical model species keys."""
    if not spec:
        return []
    raw_items = [spec] if isinstance(spec, str) else list(spec)
    out: list[str] = []
    for item in raw_items:
        for tok in str(item).split(","):
            k = tok.strip().lower().replace("-", "_").replace(" ", "_")
            if not k or k in ("none", "false"):
                continue
            canon = MODEL_ORGANELLE_ALIASES.get(k, k)
            if canon not in MODEL_ORGANELLE_SPECIES:
                raise ValueError(
                    f"unknown organelle model species {tok!r}; available presets: "
                    f"{', '.join(sorted(MODEL_ORGANELLE_SPECIES))}"
                )
            if canon not in out:
                out.append(canon)
    return out


def model_organelle_paths(refs_dir: str | Path, species_keys: list[str]) -> list[Path]:
    """Resolve existing non-empty model-species organelle FASTAs inside `refs_dir/organelle/`."""
    base = Path(refs_dir) / "organelle"
    paths: list[Path] = []
    missing: list[str] = []
    for key in parse_organelle_species(species_keys):
        cands = [base / "models" / f"{key}_organelle.fna"]
        if key == "human":
            cands.append(base / "human_mitochondrion.fna")
        elif key == "mouse":
            cands.append(base / "mouse_mitochondrion.fna")
        hit = next((p for p in cands if p.is_file() and p.stat().st_size > 0), None)
        if hit is None:
            missing.append(key)
        else:
            paths.append(hit)
    if missing:
        raise FileNotFoundError(
            f"model organelle FASTA not found in {base} for: {', '.join(missing)} "
            f"(run `unclassified-meta download-refs --only organelle -o {refs_dir}`)"
        )
    return paths
RFAM_58S_URL = "https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/fasta_files/RF00002.fa.gz"
SPROT_PLANT_URL = ("https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true"
                   "&query=%28reviewed%3Atrue%29%20AND%20%28taxonomy_id%3A33090%29")
HUMAN_T2T_ACCESSION = "GCF_009914755.1"
HUMAN_T2T_URL = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/"
                 "GCF_009914755.1_T2T-CHM13v2.0/")
HUMAN_T2T_FILE = "GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz"
HUMAN_T2T_MD5_URL = HUMAN_T2T_URL + "md5checksums.txt"
HUMAN_T2T_REL = "human/human_t2t_chm13v2.fna"
KRAKEN2_INDEX_PAGE = "https://benlangmead.github.io/aws-indexes/k2"
USER_AGENT = "unclassified-meta/0.1 (reference downloader)"


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read().decode("utf-8", "replace")


def gzip_ok(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(1 << 20):
                pass
        return True
    except (OSError, EOFError):
        return False


def upstream_md5(url: str) -> str | None:
    """The md5 the provider publishes next to a file (<url>.md5, as SILVA does), or None when there is none."""
    try:
        m = re.search(r"\b([0-9a-f]{32})\b", fetch_text(url + ".md5"))
    except OSError:
        m = None
    if m is None:
        log.info("no upstream checksum for %s", url)
    return m.group(1) if m else None


def upstream_md5_from_manifest(checksum_url: str, filename: str) -> str | None:
    """Find `filename`'s MD5 checksum in an NCBI-style `md5checksums.txt` manifest, or None."""
    try:
        txt = fetch_text(checksum_url)
    except OSError:
        log.info("no upstream checksum manifest at %s", checksum_url)
        return None
    for line in txt.splitlines():
        m = re.match(r"^\s*([0-9a-fA-F]{32})\s+\.?/?(.+?)\s*$", line)
        if m and Path(m.group(2)).name == filename:
            return m.group(1).lower()
    log.info("checksum entry for %s missing from %s", filename, checksum_url)
    return None


def human_decoy_path(refs_dir: str | Path | None) -> Path | None:
    """Return the prepared human decoy FASTA inside `refs_dir`, if present and non-empty."""
    if not refs_dir:
        return None
    p = Path(refs_dir) / HUMAN_T2T_REL
    return p if p.is_file() and p.stat().st_size > 0 else None


def human_decoy_guidance(domain: str = "plant", has_human_host: bool = False,
                         refs_dir: str | Path | None = None, human_pct: float | None = None) -> str | None:
    """Actionable guidance recommending human T2T-CHM13v2.0 (`GCF_009914755.1`) host-decoy screening."""
    if has_human_host:
        return None
    if domain != "human" and (human_pct is None or human_pct < 5.0):
        return None
    existing = human_decoy_path(refs_dir)
    if existing is not None:
        return f"pass the prepared human reference via `--host human={existing}`"
    refs_arg = str(refs_dir) if refs_dir else "refs"
    return (f"download NCBI T2T-CHM13v2.0 ({HUMAN_T2T_ACCESSION}) with "
            f"`unclassified-meta download-refs --only human -o {refs_arg}` and pass "
            f"`--host human={Path(refs_arg) / HUMAN_T2T_REL}` (or `--host-index` in Stage 1 preprocess)")


def download(url: str, dest: Path, is_gzip: bool = True, release: str | None = None,
             md5: str | None = None) -> Path:
    """Download url to dest through a unique temporary file. A cached dest is reused only when its sidecar
    (dest.release.json) records the same URL and release and dest still has the recorded sha256; a source
    without a release number is identified by the day it was fetched. With `md5` (the provider's checksum)
    the download is verified against it."""
    dest = Path(dest)
    identity = {"url": url, "release": release or f"fetched {dt.date.today().isoformat()}"}
    if md5:
        identity["md5"] = md5           # a cached file is reused only if it was verified against this checksum
    side = dest.with_name(dest.name + ".release.json")
    if dest.exists() and side.exists():
        try:
            rec = json.loads(side.read_text())
        except ValueError:
            rec = {}
        if {k: rec.get(k) for k in identity} == identity and rec.get("sha256") == manifest.sha256(dest) and \
                (not is_gzip or gzip_ok(dest)):
            log.info("have %s (%s)", dest, identity["release"])
            return dest
        log.info("cached %s belongs to another release or changed; fetching again", dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    log.info("GET %s -> %s", url, dest)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    side.unlink(missing_ok=True)                       # the cache record goes first, the file follows
    with staged(dest) as part:
        with urllib.request.urlopen(req, timeout=600) as r, open(part, "wb") as fo:
            shutil.copyfileobj(r, fo, 1 << 22)
        if is_gzip and not gzip_ok(part):
            raise RuntimeError(f"downloaded file is not valid gzip: {url}")
        if md5:
            h = hashlib.md5()
            with open(part, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 22), b""):
                    h.update(chunk)
            if h.hexdigest() != md5:
                raise RuntimeError(f"checksum mismatch for {url}: md5 {h.hexdigest()}, provider says {md5}")
    # Rfam and the UniProt stream publish no checksum: record size and sha256 for later audit.
    sha, size = manifest.sha256(dest), dest.stat().st_size
    log.info("fetched %s: %d bytes, sha256 %s", dest, size, sha)
    with staged(side) as tmp:
        tmp.write_text(json.dumps({**identity, "sha256": sha, "bytes": size}) + "\n")
    return dest


def list_refseq_viral() -> tuple[list[str], list[str]]:
    html = fetch_text(REFSEQ_VIRAL_URL)
    genomic = sorted(set(REFSEQ_GENOMIC_RE.findall(html)))
    protein = sorted(set(REFSEQ_PROTEIN_RE.findall(html)))
    if not genomic or not protein:
        raise RuntimeError(f"no viral.*.1.genomic.fna.gz / viral.*.protein.faa.gz listed at {REFSEQ_VIRAL_URL}")
    return genomic, protein


def list_refseq_organelles() -> tuple[list[str], list[str]]:
    mito = sorted(set(REFSEQ_MITO_RE.findall(fetch_text(REFSEQ_MITO_URL))))
    plastid = sorted(set(REFSEQ_PLASTID_RE.findall(fetch_text(REFSEQ_PLASTID_URL))))
    if not mito or not plastid:
        raise RuntimeError(f"no mitochondrion/plastid genomic.fna.gz listed at {REFSEQ_MITO_URL} / {REFSEQ_PLASTID_URL}")
    return mito, plastid


def _load_organelle_taxmap(nodes_dmp: Path, names_dmp: Path) -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    sci: dict[str, str] = {}
    syn: dict[str, str] = {}
    parent: dict[str, str] = {}
    with open_text(nodes_dmp) as fh:
        for line in fh:
            p = [x.strip() for x in _dmp_fields(line)]
            if len(p) >= 2 and p[0]:
                parent[p[0]] = p[1]
    with open_text(names_dmp) as fh:
        for line in fh:
            p = [x.strip() for x in _dmp_fields(line)]
            if len(p) >= 4 and p[0] and p[1]:
                nm = p[1].lower()
                if p[3] == "scientific name":
                    sci[nm] = p[0]
                elif nm not in syn:
                    syn[nm] = p[0]
    return sci, syn, parent


def _resolve_organelle_taxid(header: str, sci: dict[str, str], syn: dict[str, str]) -> str | None:
    m = re.search(r"\bOX=(\d+)\b", header)
    if m:
        return m.group(1)
    rest = header.split(None, 1)[1] if " " in header else ""
    rest = rest.split(",")[0]
    words = [w.strip("[](),;") for w in rest.split() if w.strip("[](),;")]
    for k in (5, 4, 3, 2, 1):
        if len(words) >= k:
            cand = " ".join(words[:k]).lower()
            if cand in sci:
                return sci[cand]
            if cand in syn:
                return syn[cand]
    return None


def _organelle_lineage_tier(taxid: str | None, parent: dict[str, str]) -> str:
    """2-tier split: macro-host/dietary ('human', 'metazoa', 'viridiplantae') vs 'microbial_euk' (Fungi + Protists)."""
    if not taxid:
        return "other"
    cur, seen, is_euk = taxid, 0, False
    while cur in parent and seen < 200:
        if cur == "9606":
            return "human"
        if cur == "33208":
            return "metazoa"
        if cur == "33090":
            return "viridiplantae"
        if cur == "4751":
            return "microbial_euk"
        if cur == "2759":
            is_euk = True
        nxt = parent[cur]
        if nxt == cur:
            break
        cur, seen = nxt, seen + 1
    return "microbial_euk" if is_euk else "other"


def _model_species_for_taxid(
    taxid: str | None, parent: dict[str, str], taxid_to_model: dict[str, list[str]]
) -> list[str]:
    if not taxid:
        return []
    found: list[str] = []
    cur, seen = taxid, 0
    while cur in parent and seen < 200:
        for mk in taxid_to_model.get(cur, ()):
            if mk not in found:
                found.append(mk)
        nxt = parent[cur]
        if nxt == cur:
            break
        cur, seen = nxt, seen + 1
    for mk in taxid_to_model.get(taxid, ()):
        if mk not in found:
            found.append(mk)
    return found


def split_organelle_fastas(sources: list[Path], nodes_dmp: Path, names_dmp: Path, outdir: Path) -> dict[str, int]:
    """Split organelle FASTA(.gz) files into host/dietary tiers, OX-tagged microbial organelles, and model species."""
    sci, syn, parent = _load_organelle_taxmap(nodes_dmp, names_dmp)
    outdir.mkdir(parents=True, exist_ok=True)
    mdir = outdir / "models"
    mdir.mkdir(parents=True, exist_ok=True)
    targets = {fn: outdir / fn for fn in ORGANELLE_FILES}
    tmp_paths = {fn: targets[fn].with_name(f".{fn}.part") for fn in ORGANELLE_FILES}
    handles = {fn: open(tmp_paths[fn], "w", encoding="utf-8") for fn in ORGANELLE_FILES}
    counts = {fn: 0 for fn in ORGANELLE_FILES}

    taxid_to_model: dict[str, list[str]] = {}
    for mkey, (mtids, _, _) in MODEL_ORGANELLE_SPECIES.items():
        for mtid in mtids:
            taxid_to_model.setdefault(mtid, []).append(mkey)
    model_targets = {mk: mdir / f"{mk}_organelle.fna" for mk in MODEL_ORGANELLE_SPECIES}
    model_tmps = {mk: mdir / f".{mk}_organelle.fna.part" for mk in MODEL_ORGANELLE_SPECIES}
    model_handles = {mk: open(model_tmps[mk], "w", encoding="utf-8") for mk in MODEL_ORGANELLE_SPECIES}
    model_counts = {mk: 0 for mk in MODEL_ORGANELLE_SPECIES}
    model_junction_seed: dict[str, tuple[str, str, str]] = {}

    def flush(hdr: str, seq_lines: list[str]) -> None:
        if not hdr:
            return
        tid = _resolve_organelle_taxid(hdr, sci, syn)
        tier = _organelle_lineage_tier(tid, parent)
        mkeys = _model_species_for_taxid(tid, parent, taxid_to_model)
        body = "".join(seq_lines)
        if body and not body.endswith("\n"):
            body += "\n"
        rec = f">{hdr}\n{body}"
        raw_s = "".join(x.strip() for x in seq_lines) if mkeys else ""
        if tier == "human":
            for fn in ("human_mitochondrion.fna", "metazoa_mitochondrion.fna", "host_dietary_organelle.fna"):
                handles[fn].write(rec)
                counts[fn] += 1
        elif tier == "metazoa":
            if "mouse" in mkeys:
                handles["mouse_mitochondrion.fna"].write(rec)
                counts["mouse_mitochondrion.fna"] += 1
            for fn in ("metazoa_mitochondrion.fna", "host_dietary_organelle.fna"):
                handles[fn].write(rec)
                counts[fn] += 1
        elif tier == "viridiplantae":
            for fn in ("viridiplantae_organelle.fna", "host_dietary_organelle.fna"):
                handles[fn].write(rec)
                counts[fn] += 1
        elif tier == "microbial_euk" and tid:
            ox_hdr = hdr if re.search(r"\bOX=\d+\b", hdr) else f"{hdr} OX={tid}"
            handles["microbial_organelle_ox.fna"].write(f">{ox_hdr}\n{body}")
            counts["microbial_organelle_ox.fna"] += 1

        for mk in mkeys:
            ox_hdr = hdr if re.search(r"\bOX=\d+\b", hdr) else f"{hdr} OX={tid or MODEL_ORGANELLE_SPECIES[mk][0][0]}"
            model_handles[mk].write(f">{ox_hdr}\n{body}")
            model_counts[mk] += 1
            if mk not in model_junction_seed and len(raw_s) >= 200:
                model_junction_seed[mk] = (hdr.split()[0], raw_s, tid or MODEL_ORGANELLE_SPECIES[mk][0][0])

    try:
        for src in sources:
            opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if (
                str(src).endswith(".gz") or gzip_ok(src)
            ) else (lambda p: open(p, encoding="utf-8", errors="replace"))
            with opener(src) as fh:
                hdr = ""
                seq_lines: list[str] = []
                for line in fh:
                    if line.startswith(">"):
                        flush(hdr, seq_lines)
                        hdr = line[1:].strip()
                        seq_lines = []
                    else:
                        seq_lines.append(line)
                flush(hdr, seq_lines)
        for mk, (sid, raw_s, jtid) in model_junction_seed.items():
            flank = min(600, len(raw_s) // 2)
            junc = raw_s[-flank:] + raw_s[:flank]
            sci_lbl = MODEL_ORGANELLE_SPECIES[mk][1]
            jrec = f">{sid}_circular_junction {sci_lbl} organelle origin junction OX={jtid}\n{junc}\n"
            model_handles[mk].write(jrec)
            model_counts[mk] += 1
            if mk == "human":
                for fn in ("human_mitochondrion.fna", "metazoa_mitochondrion.fna", "host_dietary_organelle.fna"):
                    handles[fn].write(jrec)
                    counts[fn] += 1
            elif mk == "mouse":
                for fn in ("mouse_mitochondrion.fna", "metazoa_mitochondrion.fna", "host_dietary_organelle.fna"):
                    handles[fn].write(jrec)
                    counts[fn] += 1
    finally:
        for fh in (*handles.values(), *model_handles.values()):
            fh.close()
    for fn in ORGANELLE_FILES:
        os.replace(tmp_paths[fn], targets[fn])
    cat_rows = ["species_key\tscientific_name\ttaxids\tgroup\tfile\tn_sequences\tbytes"]
    for mk, (mtids, sci_lbl, mgrp) in MODEL_ORGANELLE_SPECIES.items():
        mp = model_targets[mk]
        if model_counts[mk] > 0:
            os.replace(model_tmps[mk], mp)
            cat_rows.append(
                f"{mk}\t{sci_lbl}\t{','.join(mtids)}\t{mgrp}\tmodels/{mp.name}\t{model_counts[mk]}\t{mp.stat().st_size}"
            )
        else:
            model_tmps[mk].unlink(missing_ok=True)
            mp.unlink(missing_ok=True)
    with staged(outdir / "MODEL_SPECIES.tsv") as tmp_cat:
        tmp_cat.write_text("\n".join(cat_rows) + "\n")
    return counts


def concat_gz(parts: list[Path], out: Path, transform=None) -> int:
    """Decompress and concatenate FASTA parts into out; return the number of sequences."""
    n = 0
    with staged(out) as tmp, open(tmp, "w") as fo:
        for p in parts:
            with gzip.open(p, "rt") as fh:
                for line in fh:
                    if line.startswith(">"):
                        n += 1
                    elif transform:
                        line = transform(line)
                    fo.write(line)
    return n


def filter_silva(src: Path, keep=SILVA_KEEP):
    """Yield FASTA lines of SILVA records whose taxonomy path contains one of `keep`, U -> T."""
    keep_rec = False
    with gzip.open(src, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                keep_rec = any(k in line for k in keep)
                if keep_rec:
                    yield line
            elif keep_rec:
                yield line.replace("U", "T").replace("u", "t")


def count_fasta(path: Path) -> int:
    with open(path) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def plan(outdir: Path, include_human: bool = False, include_organelle: bool = False) -> list[tuple[str, str, str]]:
    """(reference, url, destination) rows without downloading the data (dry run)."""
    genomic, protein = list_refseq_viral()
    rows = [("refseq_viral_genomic", REFSEQ_VIRAL_URL + f, str(outdir / "viral/src" / f)) for f in genomic]
    rows += [("refseq_viral_protein", REFSEQ_VIRAL_URL + f, str(outdir / "viral/src" / f)) for f in protein]
    rows += [("silva", SILVA_URL + f, str(outdir / "rrna/src" / f)) for f in SILVA_FILES]
    rows += [("rfam_5.8S", RFAM_58S_URL, str(outdir / "rrna/src/RF00002.fa.gz")),
             ("sprot_viridiplantae", SPROT_PLANT_URL, str(outdir / "protein/src/sprot_viridiplantae.faa.gz"))]
    if include_human:
        rows.append(("human_t2t_chm13v2", HUMAN_T2T_URL + HUMAN_T2T_FILE, str(outdir / "human/src" / HUMAN_T2T_FILE)))
    if include_organelle:
        mito, plastid = list_refseq_organelles()
        rows += [("organelle_mitochondrion", REFSEQ_MITO_URL + f, str(outdir / "organelle/src" / f)) for f in mito]
        rows += [("organelle_plastid", REFSEQ_PLASTID_URL + f, str(outdir / "organelle/src" / f)) for f in plastid]
    return rows


# Prepared disk use (uncompressed FASTA + BLAST/DIAMOND index) relative to the compressed download,
# measured on a full run (see README "References"); used only for the free-space check.
PREPARED_PER_DOWNLOAD = 2.5   # 1.3 GB prepared / 0.53 GB downloaded, 2026-11-17


def remote_size(url: str) -> int | None:
    """Content-Length from a HEAD request (None when the server streams without a length)."""
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=60) as r:
            n = r.headers.get("Content-Length")
            return int(n) if n and int(n) > 0 else None   # streamed responses report 0 or nothing
    except OSError:
        return None


def size_check(outdir: Path, rows: list[tuple[str, str, str]]) -> tuple[int, int, int]:
    """Print download and prepared-size estimates and warn when free disk space is short.

    Returns (known download bytes, estimated prepared bytes, free bytes)."""
    total, unknown = 0, []
    for name, url, _ in rows:
        n = remote_size(url)
        if n is None:
            unknown.append(name)
        else:
            total += n
    prepared = int(total * PREPARED_PER_DOWNLOAD)
    outdir.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(outdir).free
    gb = 1024 ** 3
    msg = (f"download about {total / gb:.2f} GB"
           + (f" (+ {', '.join(sorted(set(unknown)))} without a size header)" if unknown else "")
           + f"; prepared references about {prepared / gb:.1f} GB; free in {outdir}: {free / gb:.1f} GB")
    log.info(msg)
    print(msg)
    if free < total + prepared:
        warn = (f"WARNING: free space in {outdir} ({free / gb:.1f} GB) is below the expected need "
                f"({(total + prepared) / gb:.1f} GB including temporary downloads).")
        log.warning(warn)
        print(warn)
    return total, prepared, free


def bind_blast_db(fasta: Path) -> None:
    """The BLAST database next to a FASTA, bound to its content by a sidecar (see classify.build_blast_db)."""
    from .classify import blast_db_complete, build_blast_db, sidecar_matches
    if not (blast_db_complete(fasta) and sidecar_matches(fasta, [fasta])):
        build_blast_db(fasta, fasta)


def db_files(fasta: Path) -> list[str]:
    return sorted(f.name for f in fasta.parent.glob(fasta.name + ".n*")) + [fasta.name + ".source.json"]


def _makedb_diamond(faa: Path, dmnd: Path, threads: int) -> None:
    """DIAMOND database built under a unique temporary stem and renamed into place."""
    import tempfile
    stem = Path(tempfile.mkdtemp(prefix=".diamond-", dir=dmnd.parent)) / dmnd.stem
    try:
        sh(["diamond", "makedb", "--in", str(faa), "-d", str(stem), "-p", str(threads)])
        os.replace(str(stem) + ".dmnd", dmnd)
    finally:
        shutil.rmtree(stem.parent, ignore_errors=True)


def write_versions(
    outdir: Path,
    rows,
    fresh: set,
    today: str,
    adopted: dict | None = None,
    expected: dict[str, tuple[str | None, str | None, str | None]] | None = None,
) -> Path:
    """REFS_VERSION.tsv: fresh rows get today's date; reused ones keep their record only when it matches the
    current verified artifact and source metadata, or 'unknown' without a valid record.
    `adopted` (seal-refs) maps a reference name to the version the user gave, or 'unknown'."""
    vt = outdir / "REFS_VERSION.tsv"
    old = {}
    if vt.exists():
        for line in open(vt).read().splitlines()[1:]:
            if line.strip():
                old[line.split("\t")[0]] = line
    for r in rows:
        name, ver, src, file_s, n_seq, size = r
        exp_ver, exp_src, exp_date = (expected or {}).get(name, (None, None, None))
        if adopted is not None:
            old[name] = "\t".join(map(str, (name, adopted.get(name, "unknown"), "adopted with seal-refs", file_s, n_seq,
                                            size, "unknown")))
        elif name in fresh:
            old[name] = "\t".join(map(str, (name, ver, src, file_s, n_seq, size, today)))
        else:
            can_reuse = False
            if name in old:
                parts = old[name].split("\t")
                can_reuse = (
                    len(parts) == 7
                    and parts[3] == str(file_s)
                    and parts[5] == str(size)
                    and (str(n_seq) == "" or parts[4] == str(n_seq))
                    and (exp_ver is None or parts[1] == exp_ver)
                    and (exp_src is None or parts[2] == exp_src)
                )
            if not can_reuse:
                if exp_ver is not None:
                    old[name] = "\t".join(map(str, (name, exp_ver, exp_src if exp_src is not None else src,
                                                    file_s, n_seq, size, exp_date or today)))
                else:
                    # reused, but nothing records where and when it was fetched: say so instead of guessing
                    old[name] = "\t".join(map(str, (name, "unknown", src, file_s, n_seq, size, "unknown")))
    with staged(vt) as tmp:
        tmp.write_text("reference\tversion\tsource\tfile\tn_sequences\tbytes\tdate\n" + "\n".join(old.values()) + "\n")
    return vt


SEAL_LAYOUT = {   # folder -> (FASTA files that must hold sequences, DIAMOND db and the FASTA it is built from)
    "viral": (("refseq_viral.fna",), ("refseq_viral_protein.dmnd", "refseq_viral_protein.faa")),
    "rrna": (("plant_rrna.fasta",), None),
    "protein": ((), ("sprot_viridiplantae.dmnd", "sprot_viridiplantae.faa")),
}
SEAL_NAMES = {"viral": ("refseq_viral_genomic", "refseq_viral_protein"), "rrna": ("plant_rrna",),
              "protein": ("sprot_viridiplantae",)}


def seal_refs(refs_dir: Path, versions: dict | None = None, threads: int = 4) -> Path:
    """Adopt a reference folder made by hand or copied from another machine (the download-refs layout): check
    that every expected FASTA holds sequences, build missing BLAST / DIAMOND databases, and write the manifest
    of each folder last. Versions are 'unknown' unless given (NAME=VERSION)."""
    refs_dir, versions = Path(refs_dir), dict(versions or {})
    allowed_ver = (
        {n for v in SEAL_NAMES.values() for n in v}
        | {"human_t2t_chm13v2", "metazoa_rrna", "eukaryote_rrna"}
        | set(ORGANELLE_NAMES)
    )
    unknown = set(versions) - allowed_ver
    if unknown:
        raise ValueError(f"unknown reference name(s) {', '.join(sorted(unknown))}; use "
                         f"{', '.join(sorted(allowed_ver))}")
    rows = []
    for sub, (fastas, dia) in SEAL_LAYOUT.items():
        d = refs_dir / sub
        if not d.is_dir():
            raise FileNotFoundError(f"{d} not found: seal-refs expects the download-refs layout (viral/, rrna/, protein/)")
        manifest.begin(d, f"seal-refs {sub}")
        files = []
        extra_rrna: list[tuple[str, Path]] = []
        for name in fastas:
            f = d / name
            if not f.is_file() or count_fasta(f) == 0:
                raise ValueError(f"{f} is missing or holds no FASTA sequence")
            bind_blast_db(f)
            files += [name] + db_files(f)
        if sub == "rrna":
            for rname, rfn in (("metazoa_rrna", "metazoa_rrna.fasta"), ("eukaryote_rrna", "eukaryote_rrna.fasta")):
                rf = d / rfn
                if rf.is_file() and count_fasta(rf) > 0:
                    bind_blast_db(rf)
                    files += [rfn] + db_files(rf)
                    extra_rrna.append((rname, rf))
        if dia:
            dmnd, faa = d / dia[0], d / dia[1]
            if not dmnd.exists():
                if not faa.is_file() or count_fasta(faa) == 0:
                    raise ValueError(f"{dmnd} is missing and {faa} holds no protein sequence to build it from")
                require("diamond")
                _makedb_diamond(faa, dmnd, threads)
            files.append(dmnd.name)
        ver_names = list(SEAL_NAMES[sub]) + [rn for rn, _ in extra_rrna]
        manifest.seal(d, files, {"step": "seal-refs", "versions": {n: versions.get(n, "unknown") for n in ver_names}})
        # one row per reference: (file it is used from, FASTA its sequences are counted in)
        used = [(d / n, d / n) for n in fastas] + ([(d / dia[0], d / dia[1])] if dia else [])
        for name, (f, src) in zip(SEAL_NAMES[sub], used):
            rows.append((name, "", "", str(f), count_fasta(src) if src.exists() else "", f.stat().st_size))
        for rname, rf in extra_rrna:
            rows.append((rname, "", "", str(rf), count_fasta(rf), rf.stat().st_size))
    odir = refs_dir / "organelle"
    if odir.is_dir():
        present_org = [(oname, odir / ofn) for oname, ofn in zip(ORGANELLE_NAMES, ORGANELLE_FILES)
                       if (odir / ofn).is_file()]
        if present_org:
            manifest.begin(odir, "seal-refs organelle")
            ofiles: list[str] = []
            for oname, of in present_org:
                if count_fasta(of) == 0:
                    raise ValueError(f"{of} holds no FASTA sequence")
                bind_blast_db(of)
                ofiles += [of.name] + db_files(of)
            if (odir / "MODEL_SPECIES.tsv").is_file():
                ofiles.append("MODEL_SPECIES.tsv")
            if (odir / "models").is_dir():
                for mf in sorted((odir / "models").glob("*_organelle.fna")):
                    if count_fasta(mf) > 0:
                        ofiles.append(f"models/{mf.name}")
            manifest.seal(odir, ofiles, {
                "step": "seal-refs",
                "versions": {oname: versions.get(oname, "unknown") for oname, _ in present_org},
            })
            for oname, of in present_org:
                rows.append((oname, "", "", str(of), count_fasta(of), of.stat().st_size))
    human_f = refs_dir / HUMAN_T2T_REL
    if human_f.is_file():
        if count_fasta(human_f) == 0:
            raise ValueError(f"{human_f} holds no FASTA sequence")
        manifest.begin(human_f.parent, "seal-refs human")
        manifest.seal(human_f.parent, [human_f.name], {
            "step": "seal-refs",
            "versions": {"human_t2t_chm13v2": versions.get("human_t2t_chm13v2", "unknown")},
        })
        rows.append(("human_t2t_chm13v2", "", "", str(human_f), count_fasta(human_f), human_f.stat().st_size))
    return write_versions(refs_dir, rows, set(), "", adopted=versions)


def download_refs(outdir: Path, threads: int = 4, rrna_fasta: Path | None = None,
                  keep_sources: bool = False, only: tuple[str, ...] = ("viral", "rrna", "protein"),
                  allow_unverified_silva: bool = False, human_fasta: Path | None = None,
                  taxonomy_dir: Path | None = None, organelle_fastas: list[Path] | None = None) -> Path:
    outdir = Path(outdir)
    user_inputs: list[Path] = []
    if rrna_fasta is not None:
        src_r = Path(rrna_fasta)
        if "rrna" in only and not src_r.is_file():
            raise FileNotFoundError(f"--rrna-fasta not found: {src_r}")
        if src_r.exists() or "rrna" in only:
            user_inputs.append(src_r)
    if human_fasta is not None:
        src_h = Path(human_fasta)
        if "human" in only and not src_h.is_file():
            raise FileNotFoundError(f"--human-fasta not found: {src_h}")
        if src_h.exists() or "human" in only:
            user_inputs.append(src_h)
    org_srcs = [Path(p) for p in (organelle_fastas or [])]
    for p in org_srcs:
        if "organelle" in only and not p.is_file():
            raise FileNotFoundError(f"--organelle-fasta not found: {p}")
        if p.exists() or "organelle" in only:
            user_inputs.append(p)
    if taxonomy_dir is not None:
        td = Path(taxonomy_dir)
        if "organelle" in only and (not (td / "nodes.dmp").is_file() or not (td / "names.dmp").is_file()):
            raise FileNotFoundError(f"--taxonomy must hold nodes.dmp and names.dmp: {td}")
    if user_inputs:
        manifest.verify_consumed(user_inputs, "reference FASTA")
    if "rrna" in only and rrna_fasta is not None:
        refuse_overlap([outdir / "rrna" / "plant_rrna.fasta"], [rrna_fasta], "download-refs")
    if "human" in only and human_fasta is not None:
        refuse_overlap([outdir / HUMAN_T2T_REL], [human_fasta], "download-refs")
    if "organelle" in only and org_srcs:
        refuse_overlap([outdir / "organelle" / fn for fn in ORGANELLE_FILES], org_srcs, "download-refs")

    if any(k in only for k in ("viral", "rrna", "organelle")):
        require("makeblastdb")
    if any(k in only for k in ("viral", "protein")):
        require("diamond")
    outdir.mkdir(parents=True, exist_ok=True)
    prefixes = {"viral": ("refseq",), "rrna": () if rrna_fasta else ("silva", "rfam"),
                "protein": ("sprot",), "human": () if human_fasta else ("human",),
                "organelle": () if org_srcs else ("organelle_",)}
    wanted = tuple(p for k in only for p in prefixes[k])
    try:
        size_rows = plan(outdir, include_human=("human" in only), include_organelle=("organelle" in only)) if wanted else []
        size_check(outdir, [r for r in size_rows if r[0].startswith(wanted)] if wanted else [])
    except OSError as e:
        log.warning("could not check remote sizes: %s", e)
    today = dt.date.today().isoformat()
    rows = []
    fresh: set[str] = set()          # references (re)built in this call; the others keep their recorded version
    expected: dict[str, tuple[str | None, str | None, str | None]] = {}
    pending_seals: list[tuple[Path, list[str], dict]] = []

    def complete(folder: Path, files: list[str]) -> bool:
        """A folder is reused only as a complete, sealed generation (manifest written after its last file)."""
        try:
            manifest.verify(folder, required=files, what="reference files")
            return True
        except manifest.ManifestError as e:
            if (folder / manifest.NAME).exists() or any((folder / f).exists() for f in files):
                log.warning("%s; rebuilding", e)
            return False

    def makedb_diamond(faa: Path, dmnd: Path) -> None:
        _makedb_diamond(faa, dmnd, threads)

    if "viral" in only:
        vdir = outdir / "viral"
        vdir.mkdir(parents=True, exist_ok=True)
        fna, faa, dmnd = vdir / "refseq_viral.fna", vdir / "refseq_viral_protein.faa", vdir / "refseq_viral_protein.dmnd"
        src_genomic = REFSEQ_VIRAL_URL + "viral.*.1.genomic.fna.gz"
        src_protein = REFSEQ_VIRAL_URL + "viral.*.protein.faa.gz"
        release = None
        cached_v = complete(vdir, [fna.name, dmnd.name])
        if not cached_v:
            manifest.begin(vdir, "download-refs viral")
            try:
                release = fetch_text(REFSEQ_RELEASE_URL).strip()
            except OSError:
                release = "unknown"
            # cached parts are reused only for the same release (an unknown release: only on the same day)
            rel = None if release == "unknown" else f"RefSeq {release}"
            genomic, protein = list_refseq_viral()

            def get(f):                   # verified against the release catalog's MD5 when the release is known
                md5 = rel and upstream_md5_from_manifest(REFSEQ_CHECKSUMS_URL.format(release), f)
                return download(REFSEQ_VIRAL_URL + f, vdir / "src" / f, release=rel, md5=md5 or None)
            concat_gz([get(f) for f in genomic], fna)
            concat_gz([get(f) for f in protein], faa)
            makedb_diamond(faa, dmnd)
            fresh |= {"refseq_viral_genomic", "refseq_viral_protein"}
            v_ver = f"RefSeq release {release}"
            v_meta = {"step": "download-refs viral", "version": v_ver, "date": today}
        else:
            try:
                rec_v = json.loads((vdir / manifest.NAME).read_text())
            except (OSError, ValueError):
                rec_v = {}
            v_ver = rec_v.get("version")
            v_date = rec_v.get("date")
            expected["refseq_viral_genomic"] = (v_ver, src_genomic if v_ver else None, v_date)
            expected["refseq_viral_protein"] = (v_ver, src_protein if v_ver else None, v_date)
            v_meta = {k: v for k, v in rec_v.items() if k not in ("sealed", "artifacts")} or {"step": "download-refs viral"}
        bind_blast_db(fna)
        pending_seals.append((vdir, [fna.name, dmnd.name] + db_files(fna), v_meta))
        rows.append(("refseq_viral_genomic", v_ver or f"RefSeq release {release}", src_genomic,
                     str(fna), count_fasta(fna), fna.stat().st_size))
        rows.append(("refseq_viral_protein", v_ver or f"RefSeq release {release}", src_protein,
                     str(dmnd), count_fasta(faa) if faa.exists() else "", dmnd.stat().st_size))

    if "rrna" in only:
        rdir = outdir / "rrna"
        rdir.mkdir(parents=True, exist_ok=True)
        out = rdir / "plant_rrna.fasta"
        if rrna_fasta:
            src_r = Path(rrna_fasta)
            rrna_sha = manifest.sha256(src_r)
            source = f"copied from {src_r}"
        else:
            src_r = None
            rrna_sha = None
            source = SILVA_URL + " + " + RFAM_58S_URL
        out_met = rdir / "metazoa_rrna.fasta"
        out_euk = rdir / "eukaryote_rrna.fasta"
        req_rrna = [out.name] if rrna_fasta else [out.name, out_met.name, out_euk.name]
        # SILVA verification status travels with the generation: a cached folder keeps the status its manifest
        # records; it becomes "verified" only by a rebuild from downloads checked against the published MD5
        cached = complete(rdir, req_rrna)
        status = None
        rec = {}
        if cached:
            try:
                rec = json.loads((rdir / manifest.NAME).read_text())
            except (OSError, ValueError):
                rec = {}
            status = rec.get("silva_md5", "unknown")
            if rrna_fasta:
                if not (
                    rec.get("source_mode") == "local_fasta"
                    and rec.get("input_sha256") == rrna_sha
                    and rec.get("input_filename") == src_r.name
                ):
                    cached = False
            elif rec.get("source_mode") == "local_fasta":
                cached = False
            elif status not in ("verified", "not applicable") and not allow_unverified_silva:
                missing = [f for f in SILVA_FILES if upstream_md5(SILVA_URL + f) is None]
                if missing:
                    raise RuntimeError(f"the SILVA files in {rdir} are recorded as {status} (not checked against "
                                       "the checksum SILVA publishes), and the checksum still cannot be fetched "
                                       f"({SILVA_URL}<file>.md5). Retry when arb-silva.de is reachable (the files "
                                       "are then downloaded again and checked), or pass --allow-unverified-silva "
                                       "to keep using them as unverified")
                log.warning("SILVA files in %s are %s: downloading them again and checking the MD5", rdir, status)
                cached = False
        if not cached:
            status = "not applicable" if rrna_fasta else "verified"
            if not rrna_fasta:
                # SILVA publishes an MD5 next to every file; without it a download cannot be verified
                silva_md5 = {f: upstream_md5(SILVA_URL + f) for f in SILVA_FILES}
                missing = [f for f, m in silva_md5.items() if m is None]
                if missing and not allow_unverified_silva:
                    raise RuntimeError(f"could not fetch the SILVA checksum(s) for {', '.join(missing)} "
                                       f"({SILVA_URL}<file>.md5), so the download cannot be verified. Retry when "
                                       "arb-silva.de is reachable, or pass --allow-unverified-silva to use the files "
                                       "without a checksum (recorded as unverified in REFS_VERSION.tsv)")
                if missing:
                    status = "unverified"
            manifest.begin(rdir, "download-refs rrna")
            if rrna_fasta:
                with staged(out) as tmp:
                    shutil.copyfile(rrna_fasta, tmp)
                fresh.add("plant_rrna")
            else:
                srcs = [download(SILVA_URL + f, rdir / "src" / f, release="SILVA 138.2", md5=silva_md5[f])
                        for f in SILVA_FILES]
                rfam = download(RFAM_58S_URL, rdir / "src" / "RF00002.fa.gz")
                rfam_lines: list[str] = []
                with gzip.open(rfam, "rt") as fh:
                    for line in fh:
                        rfam_lines.append(line if line.startswith(">") else line.replace("U", "T").replace("u", "t"))
                for dest_fa, keep_toks, rkey in (
                    (out, SILVA_KEEP, "plant_rrna"),
                    (out_met, SILVA_METAZOA_KEEP, "metazoa_rrna"),
                    (out_euk, SILVA_EUK_HOST_KEEP, "eukaryote_rrna"),
                ):
                    with staged(dest_fa) as tmp, open(tmp, "w") as fo:
                        for s_ in srcs:
                            fo.writelines(filter_silva(s_, keep=keep_toks))
                        fo.writelines(rfam_lines)
                    fresh.add(rkey)
        if rrna_fasta:
            version_r = f"user-provided FASTA ({src_r.name}, sha256:{rrna_sha[:12]})"
            rrna_meta = {
                "step": "download-refs rrna",
                "silva_md5": "not applicable",
                "source_mode": "local_fasta",
                "source": source,
                "version": version_r,
                "input_fasta": str(src_r),
                "input_filename": src_r.name,
                "input_sha256": rrna_sha,
                "date": rec.get("date", today) if cached else today,
            }
            expected["plant_rrna"] = (version_r, source, rrna_meta["date"])
            bind_blast_db(out)
            pending_seals.append((rdir, [out.name] + db_files(out), rrna_meta))
            rows.append(("plant_rrna", version_r, source, str(out), count_fasta(out), out.stat().st_size))
        else:
            unv_tag = " (SILVA MD5 unverified: --allow-unverified-silva)" if status == "unverified" else ""
            version_r = "SILVA 138.2 NR99 (Chloroplastida, Chloroplast, Mitochondria) + Rfam RF00002" + unv_tag
            version_met = "SILVA 138.2 NR99 (Metazoa, Mitochondria) + Rfam RF00002" + unv_tag
            version_euk = "SILVA 138.2 NR99 (Chloroplastida, Metazoa, Chloroplast, Mitochondria) + Rfam RF00002" + unv_tag
            rrna_meta = {
                "step": "download-refs rrna",
                "silva_md5": status,
                "source_mode": "silva_rfam",
                "source": source,
                "version": version_r,
                "date": rec.get("date", today) if cached else today,
            }
            seal_rfiles: list[str] = []
            for rkey, rfa, rver in (
                ("plant_rrna", out, version_r),
                ("metazoa_rrna", out_met, version_met),
                ("eukaryote_rrna", out_euk, version_euk),
            ):
                expected[rkey] = (rver, source, rrna_meta["date"])
                bind_blast_db(rfa)
                seal_rfiles += [rfa.name] + db_files(rfa)
                rows.append((rkey, rver, source, str(rfa), count_fasta(rfa), rfa.stat().st_size))
            pending_seals.append((rdir, seal_rfiles, rrna_meta))

    if "protein" in only:
        pdir = outdir / "protein"
        pdir.mkdir(parents=True, exist_ok=True)
        faa, dmnd = pdir / "sprot_viridiplantae.faa", pdir / "sprot_viridiplantae.dmnd"
        cached_p = complete(pdir, [dmnd.name])
        if not cached_p:
            manifest.begin(pdir, "download-refs protein")
            gz = download(SPROT_PLANT_URL, pdir / "src" / "sprot_viridiplantae.faa.gz")
            concat_gz([gz], faa)
            makedb_diamond(faa, dmnd)
            fresh.add("sprot_viridiplantae")
            p_ver = f"UniProtKB reviewed, taxonomy 33090, fetched {today}"
            p_meta = {"step": "download-refs protein", "version": p_ver, "source": SPROT_PLANT_URL, "date": today}
        else:
            try:
                rec_p = json.loads((pdir / manifest.NAME).read_text())
            except (OSError, ValueError):
                rec_p = {}
            p_ver = rec_p.get("version")
            expected["sprot_viridiplantae"] = (p_ver, rec_p.get("source") if p_ver else None, rec_p.get("date"))
            p_meta = {k: v for k, v in rec_p.items() if k not in ("sealed", "artifacts")} or {"step": "download-refs protein"}
        pending_seals.append((pdir, [dmnd.name], p_meta))
        rows.append(("sprot_viridiplantae", p_ver or f"UniProtKB reviewed, taxonomy 33090, fetched {today}",
                     SPROT_PLANT_URL, str(dmnd), count_fasta(faa) if faa.exists() else "", dmnd.stat().st_size))

    if "human" in only:
        hdir = outdir / "human"
        hdir.mkdir(parents=True, exist_ok=True)
        out_h = hdir / "human_t2t_chm13v2.fna"
        if human_fasta:
            src_p = Path(human_fasta)
            input_sha = manifest.sha256(src_p)
            version_h = f"user-provided FASTA ({src_p.name}, sha256:{input_sha[:12]})"
            source_h = f"copied from {src_p}"
            human_meta = {
                "step": "download-refs human",
                "source_mode": "local_fasta",
                "source": "user-provided FASTA",
                "version": version_h,
                "source_origin": source_h,
                "input_fasta": str(src_p),
                "input_filename": src_p.name,
                "input_sha256": input_sha,
            }
        else:
            version_h = f"T2T-CHM13v2.0 ({HUMAN_T2T_ACCESSION})"
            source_h = HUMAN_T2T_URL + HUMAN_T2T_FILE
            human_meta = {
                "step": "download-refs human",
                "source_mode": "ncbi",
                "accession": HUMAN_T2T_ACCESSION,
                "source_url": source_h,
                "version": version_h,
                "source_origin": source_h,
            }

        cached = complete(hdir, [out_h.name])
        rec_h = {}
        if cached:
            try:
                rec_h = json.loads((hdir / manifest.NAME).read_text())
            except (OSError, ValueError):
                rec_h = {}
            if human_fasta:
                matches = (
                    rec_h.get("source_mode") == "local_fasta"
                    and rec_h.get("input_sha256") == input_sha
                    and rec_h.get("input_filename") == src_p.name
                )
            else:
                matches = (
                    rec_h.get("source_mode") == "ncbi"
                    and rec_h.get("accession") == HUMAN_T2T_ACCESSION
                )
            if not human_fasta and not rec_h.get("source_mode"):
                log.warning("Legacy human reference seal lacks source_mode. The old accession alone does not "
                            "authenticate the FASTA. The official reference will be downloaded if needed; "
                            "to keep a known custom reference, pass its source with --human-fasta.")
            if not matches:
                log.info("human reference in %s does not match requested source (%s); rebuilding",
                         hdir, human_meta["source_mode"])
                cached = False

        if not cached:
            manifest.begin(hdir, "download-refs human")
            if human_fasta:
                with staged(out_h) as tmp:
                    if src_p.suffix == ".gz" or gzip_ok(src_p):
                        with gzip.open(src_p, "rt") as fh, open(tmp, "w") as fo:
                            shutil.copyfileobj(fh, fo, 1 << 22)
                    else:
                        shutil.copyfile(src_p, tmp)
            else:
                md5 = upstream_md5_from_manifest(HUMAN_T2T_MD5_URL, HUMAN_T2T_FILE)
                gz = download(HUMAN_T2T_URL + HUMAN_T2T_FILE, hdir / "src" / HUMAN_T2T_FILE,
                              release=HUMAN_T2T_ACCESSION, md5=md5)
                concat_gz([gz], out_h)
            fresh.add("human_t2t_chm13v2")
        human_meta["date"] = rec_h.get("date", today) if cached else today
        expected["human_t2t_chm13v2"] = (version_h, source_h, human_meta["date"])
        pending_seals.append((hdir, [out_h.name], human_meta))
        rows.append(("human_t2t_chm13v2", version_h, source_h,
                     str(out_h), count_fasta(out_h), out_h.stat().st_size))

    if "organelle" in only:
        import tarfile
        odir = outdir / "organelle"
        odir.mkdir(parents=True, exist_ok=True)
        org_source = (
            "copied from " + ", ".join(str(p) for p in org_srcs)
            if org_srcs else f"{REFSEQ_MITO_URL} + {REFSEQ_PLASTID_URL}"
        )
        org_shas = [manifest.sha256(p) for p in org_srcs]
        cached_o = complete(odir, list(ORGANELLE_FILES))
        rec_o: dict = {}
        if cached_o:
            try:
                rec_o = json.loads((odir / manifest.NAME).read_text())
            except (OSError, ValueError):
                rec_o = {}
            if org_srcs:
                if not (rec_o.get("source_mode") == "local_fasta" and rec_o.get("input_sha256s") == org_shas):
                    cached_o = False
            elif rec_o.get("source_mode") != "ncbi_refseq":
                cached_o = False
        if not cached_o:
            manifest.begin(odir, "download-refs organelle")
            if taxonomy_dir is not None:
                nodes_p, names_p = Path(taxonomy_dir) / "nodes.dmp", Path(taxonomy_dir) / "names.dmp"
            else:
                tx_dir = odir / "src" / "taxdump"
                tx_dir.mkdir(parents=True, exist_ok=True)
                tx_tgz = download(NCBI_TAXDUMP_URL, odir / "src" / "taxdump.tar.gz", md5=upstream_md5(NCBI_TAXDUMP_URL))
                with tarfile.open(tx_tgz, "r:gz") as tf:
                    for m_name in ("nodes.dmp", "names.dmp"):
                        src_f = tf.extractfile(m_name)
                        if src_f is None:
                            raise RuntimeError(f"{m_name} missing from {tx_tgz}")
                        with src_f, staged(tx_dir / m_name) as tmp_out, open(tmp_out, "wb") as fo:
                            shutil.copyfileobj(src_f, fo, 1 << 20)
                nodes_p, names_p = tx_dir / "nodes.dmp", tx_dir / "names.dmp"
            if org_srcs:
                parts = org_srcs
                o_ver = f"user-provided organelle FASTA ({len(org_srcs)} file(s), sha256:{org_shas[0][:12]})"
                o_meta = {
                    "step": "download-refs organelle",
                    "source_mode": "local_fasta",
                    "source": org_source,
                    "version": o_ver,
                    "input_sha256s": org_shas,
                    "date": today,
                }
            else:
                try:
                    release_o = fetch_text(REFSEQ_RELEASE_URL).strip()
                except OSError:
                    release_o = "unknown"
                rel_o = None if release_o == "unknown" else f"RefSeq {release_o}"
                mito_files, plastid_files = list_refseq_organelles()

                def get_org(base_url: str, fname: str) -> Path:
                    md5 = rel_o and upstream_md5_from_manifest(REFSEQ_CHECKSUMS_URL.format(release_o), fname)
                    return download(base_url + fname, odir / "src" / fname, release=rel_o, md5=md5 or None)

                parts = [get_org(REFSEQ_MITO_URL, f) for f in mito_files] + [
                    get_org(REFSEQ_PLASTID_URL, f) for f in plastid_files
                ]
                o_ver = f"RefSeq release {release_o} (2-tier organelle split)"
                o_meta = {
                    "step": "download-refs organelle",
                    "source_mode": "ncbi_refseq",
                    "source": org_source,
                    "version": o_ver,
                    "date": today,
                }
            split_organelle_fastas(parts, nodes_p, names_p, odir)
            fresh |= set(ORGANELLE_NAMES)
        else:
            o_ver = rec_o.get("version")
            o_meta = {k: v for k, v in rec_o.items() if k not in ("sealed", "artifacts")} or {
                "step": "download-refs organelle"
            }
        seal_ofiles: list[str] = []
        for oname, ofn in zip(ORGANELLE_NAMES, ORGANELLE_FILES):
            of = odir / ofn
            expected[oname] = (o_ver, org_source if o_ver else None, o_meta.get("date"))
            if count_fasta(of) > 0:
                bind_blast_db(of)
                seal_ofiles += [ofn] + db_files(of)
            else:
                seal_ofiles.append(ofn)
            rows.append((oname, o_ver or "unknown", org_source, str(of), count_fasta(of), of.stat().st_size))
        if (odir / "MODEL_SPECIES.tsv").is_file():
            seal_ofiles.append("MODEL_SPECIES.tsv")
        if (odir / "models").is_dir():
            for mf in sorted((odir / "models").glob("*_organelle.fna")):
                if count_fasta(mf) > 0:
                    seal_ofiles.append(f"models/{mf.name}")
        pending_seals.append((odir, seal_ofiles, o_meta))

    vt = write_versions(outdir, rows, fresh, today, expected=expected)
    for folder, seal_files, seal_meta in pending_seals:
        manifest.seal(folder, seal_files, seal_meta)

    if not keep_sources:
        for sub in ("viral/src", "rrna/src", "protein/src", "human/src", "organelle/src"):
            shutil.rmtree(outdir / sub, ignore_errors=True)

    return vt
