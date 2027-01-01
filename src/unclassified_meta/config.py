"""Configuration defaults, YAML loading, sample sheets and input-folder detection."""
from __future__ import annotations

import copy
import re
from dataclasses import dataclass
from pathlib import Path

import yaml

from .io_utils import open_text

CLASSIFIERS = ("kraken2", "centrifuge", "centrifuger", "none")
MICROBIAL_CATEGORIES = ("virus", "bacteria", "archaea", "fungi", "protozoa")
LAYERS = (
    "rrna",
    "organelle",
    "host",
    "virus",
    "centrifuger",
    "kraken2",
    "microbial_organelle",
    "its",
    "euk_markers",
    "protein",
)


def centrifuger_dbs(refs: dict) -> list[str]:
    """Configured Centrifuger index prefixes (normalises a single string or a list)."""
    v = refs.get("centrifuger_db")
    if not v:
        return []
    items = [v] if isinstance(v, (str, Path)) else list(v)
    return [str(x) for x in items if x]


def extra_protein_dbs(refs: dict) -> list[str]:
    """Configured extra competitive protein FASTA / DIAMOND `.dmnd` paths."""
    v = refs.get("extra_protein")
    if not v:
        return []
    items = [v] if isinstance(v, (str, Path)) else list(v)
    return [str(x) for x in items if x]


def organelle_fastas(refs: dict) -> list[str]:
    """Configured host/dietary/model organelle FASTA path(s) (normalises a single string or a list)."""
    v = refs.get("organelle")
    if not v:
        return []
    items = [v] if isinstance(v, (str, Path)) else list(v)
    return [str(x) for x in items if x]


def centrifuger_taxonomy_files(spec) -> tuple[Path, Path] | None:
    """Resolve Centrifuger nodes.dmp and names.dmp from a directory or a {nodes, names} mapping."""
    if not spec:
        return None
    if isinstance(spec, dict):
        nodes, names = spec.get("nodes"), spec.get("names")
        if not nodes or not names:
            raise ValueError("references.centrifuger_taxonomy mapping must set both 'nodes' and 'names'")
        return Path(nodes), Path(names)
    d = Path(spec)
    return d / "nodes.dmp", d / "names.dmp"


def protein_taxonomy_nodes(spec) -> Path | None:
    """Resolve nodes.dmp from a taxonomy directory, a {nodes: ...} mapping, or a nodes file path."""
    if not spec:
        return None
    if isinstance(spec, dict):
        nodes = spec.get("nodes")
        if not nodes:
            raise ValueError("references.protein_taxonomy mapping must set 'nodes'")
        return Path(nodes)
    p = Path(spec)
    return p if p.suffix == ".dmp" else p / "nodes.dmp"

DOMAINS = ("plant", "human", "animal", "environment")
DOMAIN_DROP_LINEAGE: dict[str, str] = {
    "plant": "Viridiplantae,Metazoa",
    "human": "Metazoa",
    "animal": "Metazoa",
    "environment": "",
}

DEFAULTS: dict = {
    "mode": "rna",                 # rna | dna
    "domain": "plant",             # plant | human | animal | environment (environment allows host-free samples)
    "outdir": "results",
    "threads": 8,
    "memory_gb": 32,               # memory available to the assembler
    "subsample": 1_000_000,        # read pairs (or single reads) per sample; "all" keeps every read
    "seed": 11,
    "min_contig_len": 300,
    "min_score": 0,                # Centrifuge(r) only: assignments with a lower score count as unclassified
    "min_hitlen": 0,               # Centrifuge(r) only: assignments with a shorter hit count as unclassified
    "assembler": "auto",           # auto (rna: rnaspades, dna: penguin or megahit above large_pool_reads) | penguin | rnaspades | rnaviralspades | rnaspades+rnaviralspades | megahit | metaspades
    "large_pool_reads": 50_000_000,  # DNA auto-assembler threshold (pairs/reads): >50M switches auto to megahit (0 disables)
    "blast_task": "auto",          # auto (dc-megablast, or megablast on >=2 GB DB / >=150 MB query) | megablast | dc-megablast | blastn
    "megahit_preset": None,        # optional MEGAHIT --presets: meta-large | meta-sensitive
    "megahit_k_list": None,        # optional MEGAHIT --k-list: odd k in 15..255, increment <= 28
    "megahit_min_count": None,     # optional MEGAHIT --min-count (>= 1)
    "references": {
        # REQUIRED (made by `unclassified-meta download-refs --outdir refs`; point refs_dir at that folder)
        "refs_dir": None,
        "rrna": None,              # plant rRNA FASTA (SILVA 138.2 Chloroplastida/Chloroplast/Mitochondria + Rfam 5.8S)
        "virus": None,             # RefSeq viral genomes FASTA (BLASTN)
        "virus_protein": None,     # RefSeq viral proteins, DIAMOND .dmnd or protein FASTA (blastx)
        "protein": None,           # Swiss-Prot Viridiplantae, DIAMOND .dmnd or protein FASTA (blastx)
        "host": [],                # REQUIRED, list of {name: ..., fasta: ...}, checked in list order
        # OPTIONAL
        "organelle": None,         # host / dietary plastid & mitochondrial genomes FASTA(s) (BLASTN -> 'organelle')
        "organelle_species": [],   # model-species organelle presets (e.g. human, mouse, yeast, arabidopsis)
        "microbial_organelle": None,  # Fungal / Protist organelle genomes FASTA with OX=<taxid> (BLASTN -> fungi/protozoa)
        "its_fasta": None,         # UNITE all-eukaryote ITS FASTA with OX=<taxid> (BLASTN + marker cross-check)
        "euk_markers": None,       # EukDetect2 single-copy eukaryotic marker FASTA with OX=<taxid> (BLASTN + cross-check)
        "extra_protein": [],       # extra competitive protein FASTA / .dmnd added to the protein layer
        "extra_virus_fasta": None, # small custom virus genome FASTA (BLASTN, and TBLASTX when enabled)
        "viroid": None,            # curated viroid / small circular-RNA nucleotide FASTA (BLASTN)
        "host_proteome": None,     # host protein FASTA, added to the protein layer
        "kraken2_db": None,        # Kraken2 database directory (classifies contigs)
        "kraken2_taxonomy": None,  # ktaxonomy.tsv; default <kraken2_db>/ktaxonomy.tsv
        "centrifuger_db": [],      # Centrifuger index prefix(es) to classify contigs
        "centrifuger_taxonomy": None,  # taxonomy dir (nodes.dmp, names.dmp) or {nodes, names}
        "protein_taxonomy": None,  # optional taxonomy dir (nodes.dmp [+ merged.dmp]) for --protein-ox-taxonomy
    },
    "priority": list(LAYERS),
    "thresholds": {
        "rrna": {"min_identity": 85.0, "min_cover": 0.5, "evalue": 1e-20},
        "organelle": {"min_identity": 85.0, "min_cover": 0.5, "evalue": 1e-10},
        "host": {"min_cover": 0.5, "preset": "asm20"},
        "virus": {"blastn_min_len": 100, "evalue": 1e-10, "tblastx_extra": False},
        "centrifuger": {"min_hitlen": 60, "min_score": 0, "k": 5, "hitk_factor": 40},
        "kraken2": {"dust_mask": True, "min_hit_groups": 3, "confidence": 0.0},
        "microbial_organelle": {
            "min_identity": 80.0,
            "min_len": 150,
            "min_cover": 0.4,
            "evalue": 1e-10,
            "top_fraction": 0.95,
        },
        "its": {"min_identity": 80.0, "min_len": 150, "min_cover": 0.0, "evalue": 1e-10, "top_fraction": 0.95},
        "euk_markers": {"min_identity": 70.0, "min_len": 150, "min_cover": 0.0, "evalue": 1e-10, "top_fraction": 0.95},
        "protein": {"evalue": 1e-10, "assign_ox_category": False, "min_cover": 0.0, "top_fraction": 0.95},
    },
    "readback_preset": "--very-fast",
}


@dataclass
class Sample:
    name: str
    r1: Path
    r2: Path | None = None
    classifier_output: Path | None = None
    classifier: str = "none"

    @property
    def paired(self) -> bool:
        return self.r2 is not None


def _merge(base: dict, extra: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (extra or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def parse_subsample(value) -> int | None:
    """'all'/None/0 -> None (keep every read); otherwise a positive integer."""
    if value is None or (isinstance(value, str) and value.strip().lower() in ("all", "none", "0", "")):
        return None
    n = int(float(value))
    if n < 0:
        raise ValueError("subsample must be a positive number of reads or 'all'")
    return n or None


def load_config(path: str | Path | None, overrides: dict | None = None) -> dict:
    cfg = copy.deepcopy(DEFAULTS)
    if path:
        with open(path) as fh:
            cfg = _merge(cfg, yaml.safe_load(fh) or {})
    cfg = _merge(cfg, {k: v for k, v in (overrides or {}).items() if v is not None})
    if cfg["mode"] not in ("rna", "dna"):
        raise ValueError(f"mode must be rna or dna, not {cfg['mode']!r}")
    from . import assemble as asm
    resolved_asm = asm.choose_assembler(cfg)
    mh_opts = asm.megahit_options(cfg)
    if mh_opts and resolved_asm != "megahit":
        raise ValueError(f"MEGAHIT options ({', '.join(sorted(mh_opts))}) require the megahit assembler, "
                         f"not {resolved_asm!r} (mode={cfg['mode']!r}; pass --assembler megahit explicitly)")
    cfg["megahit_preset"] = mh_opts.get("preset")
    cfg["megahit_k_list"] = mh_opts.get("k_list")
    cfg["megahit_min_count"] = mh_opts.get("min_count")
    lpr = cfg.get("large_pool_reads", 50_000_000)
    cfg["large_pool_reads"] = 50_000_000 if lpr is None else int(lpr)
    if cfg["large_pool_reads"] < 0:
        raise ValueError(f"large_pool_reads must be >= 0, got {cfg['large_pool_reads']!r}")
    btask = str(cfg.get("blast_task") or "auto").strip()
    if btask not in ("auto", "megablast", "dc-megablast", "blastn"):
        raise ValueError(f"blast_task must be auto, megablast, dc-megablast, or blastn, got {btask!r}")
    cfg["blast_task"] = btask
    cfg["subsample"] = parse_subsample(cfg["subsample"])
    bad = [x for x in cfg["priority"] if x not in LAYERS]
    if bad:
        raise ValueError(f"unknown priority layer(s) {bad}; allowed: {LAYERS}")
    apply_refs_dir(cfg)
    hosts = cfg["references"].get("host") or []
    if isinstance(hosts, (str, dict)):
        hosts = [hosts]
    cfg["references"]["host"] = [h if isinstance(h, dict) else {"name": Path(h).stem, "fasta": h}
                                 for h in hosts]
    return cfg


REFS_LAYOUT = {
    "rrna": "rrna/plant_rrna.fasta",
    "virus": "viral/refseq_viral.fna",
    "virus_protein": "viral/refseq_viral_protein.dmnd",
    "protein": "protein/sprot_viridiplantae.dmnd",
}
REQUIRED_REFS = ("rrna", "virus", "virus_protein", "protein")


DOMAIN_RRNA_PREFERENCE: dict[str, tuple[str, ...]] = {
    "plant": ("rrna/plant_rrna.fasta",),
    "human": ("rrna/metazoa_rrna.fasta", "rrna/plant_rrna.fasta"),
    "animal": ("rrna/metazoa_rrna.fasta", "rrna/plant_rrna.fasta"),
    "environment": ("rrna/eukaryote_rrna.fasta", "rrna/plant_rrna.fasta"),
}
DOMAIN_ORGANELLE_PREFERENCE: dict[str, tuple[str, ...]] = {
    "plant": ("organelle/viridiplantae_organelle.fna",),
    "human": (
        "organelle/host_dietary_organelle.fna",
        "organelle/metazoa_mitochondrion.fna",
        "organelle/human_mitochondrion.fna",
    ),
    "animal": (
        "organelle/host_dietary_organelle.fna",
        "organelle/metazoa_mitochondrion.fna",
    ),
    "environment": (),
}


def _has_ox_taxonomy(refs: dict) -> bool:
    k2_tax = refs.get("kraken2_taxonomy") or (
        str(Path(refs["kraken2_db"]) / "ktaxonomy.tsv") if refs.get("kraken2_db") else None
    )
    return (
        bool(refs.get("protein_taxonomy"))
        or bool(refs.get("centrifuger_taxonomy"))
        or (bool(k2_tax) and Path(k2_tax).exists())
    )


def apply_refs_dir(cfg: dict) -> None:
    """Fill unset required (and domain-matched optional) references from the download-refs folder layout."""
    refs = cfg["references"]
    d = refs.get("refs_dir")
    if not d:
        return
    base = Path(d)
    domain = cfg.get("domain", "plant")
    if not refs.get("rrna"):
        prefs = DOMAIN_RRNA_PREFERENCE.get(domain, ("rrna/plant_rrna.fasta",))
        picked_rrna = next((base / rel for rel in prefs if (base / rel).is_file()), base / REFS_LAYOUT["rrna"])
        refs["rrna"] = str(picked_rrna)
    for key, rel in REFS_LAYOUT.items():
        if key == "rrna":
            continue
        if not refs.get(key):
            path = base / rel
            if path.suffix == ".dmnd" and not path.exists() and path.with_suffix(".faa").exists():
                path = path.with_suffix(".faa")   # protein FASTA without a prebuilt DIAMOND database
            refs[key] = str(path)
    if not refs.get("organelle"):
        for rel in DOMAIN_ORGANELLE_PREFERENCE.get(domain, ()):
            cand = base / rel
            if cand.is_file() and cand.stat().st_size > 0:
                refs["organelle"] = str(cand)
                break
    if refs.get("organelle_species"):
        from . import refs as refs_mod
        sp_keys = refs_mod.parse_organelle_species(refs["organelle_species"])
        refs["organelle_species"] = sp_keys
        if d:
            sp_paths = [str(p) for p in refs_mod.model_organelle_paths(base, sp_keys)]
            cur_org = organelle_fastas(refs)
            merged_org = list(cur_org)
            for p in sp_paths:
                if p not in merged_org:
                    merged_org.append(p)
            refs["organelle"] = merged_org[0] if len(merged_org) == 1 else merged_org
    if not refs.get("microbial_organelle") and _has_ox_taxonomy(refs):
        mic_cand = base / "organelle/microbial_organelle_ox.fna"
        if mic_cand.is_file() and mic_cand.stat().st_size > 0:
            refs["microbial_organelle"] = str(mic_cand)
    if domain == "human" and not refs.get("host"):
        from . import refs as refs_mod
        h = refs_mod.human_decoy_path(d)
        if h is not None:
            refs["host"] = [{"name": "human", "fasta": str(h)}]


def check_references(cfg: dict) -> None:
    """Fail early with one message listing every missing required reference."""
    refs, problems = cfg["references"], []
    cfr_dbs = centrifuger_dbs(refs)
    layers = cfg.get("priority", LAYERS)
    has_contig_index = (("centrifuger" in layers and bool(cfr_dbs))
                        or ("kraken2" in layers and bool(refs.get("kraken2_db"))))
    for key in REQUIRED_REFS:
        v = refs.get(key)
        if not v and not has_contig_index:
            problems.append(f"references.{key} is not set")
        elif v and not Path(v).exists():
            problems.append(f"references.{key}: file not found: {v}")
    domain = cfg.get("domain", "plant")
    if domain not in DOMAINS:
        problems.append(f"domain must be one of {DOMAINS}, got {domain!r}")
    if not refs.get("host") and domain != "environment":
        msg = ("references.host: at least one host genome is required (--host NAME=genome.fa; "
               "use --domain environment for host-free samples)")
        if domain == "human":
            from . import refs as refs_mod
            guide = refs_mod.human_decoy_guidance("human", False, refs.get("refs_dir"))
            if guide:
                msg += f" — tip: {guide}"
        problems.append(msg)
    for h in refs.get("host") or []:
        if not Path(h["fasta"]).exists():
            problems.append(f"host genome {h['name']}: file not found: {h['fasta']}")
    if refs.get("organelle_species"):
        from . import refs as refs_mod
        try:
            sp_keys = refs_mod.parse_organelle_species(refs["organelle_species"])
        except ValueError as exc:
            problems.append(str(exc))
            sp_keys = []
        if sp_keys and not refs.get("refs_dir"):
            problems.append("references.organelle_species (--organelle-species) requires --refs (references.refs_dir)")
    for ofa in organelle_fastas(refs):
        if not Path(ofa).exists():
            problems.append(f"references.organelle: file not found: {ofa}")
    for key in (
        "microbial_organelle",
        "its_fasta",
        "euk_markers",
        "extra_virus_fasta",
        "viroid",
        "host_proteome",
    ):
        if refs.get(key) and not Path(refs[key]).exists():
            problems.append(f"references.{key}: file not found: {refs[key]}")
    for ep in extra_protein_dbs(refs):
        if not Path(ep).exists():
            problems.append(f"references.extra_protein: file not found: {ep}")
    if refs.get("kraken2_db") and not Path(refs["kraken2_db"]).is_dir():
        problems.append(f"references.kraken2_db: directory not found: {refs['kraken2_db']}")
    for prefix in cfr_dbs:
        if not Path(f"{prefix}.1.cfr").exists():
            problems.append(f"references.centrifuger_db: index not found ({prefix}.1.cfr missing)")
    if cfr_dbs or refs.get("centrifuger_taxonomy"):
        try:
            tax = centrifuger_taxonomy_files(refs.get("centrifuger_taxonomy"))
        except ValueError as e:
            problems.append(str(e))
            tax = None
        if cfr_dbs and tax is None:
            problems.append("references.centrifuger_taxonomy: required when references.centrifuger_db is set")
        elif tax is not None:
            nodes, names = tax
            if not nodes.exists():
                problems.append(f"references.centrifuger_taxonomy: nodes file not found: {nodes}")
            if not names.exists():
                problems.append(f"references.centrifuger_taxonomy: names file not found: {names}")
    pt_nodes = None
    if refs.get("protein_taxonomy"):
        try:
            pt_nodes = protein_taxonomy_nodes(refs.get("protein_taxonomy"))
        except ValueError as e:
            problems.append(str(e))
        else:
            if pt_nodes is not None and not pt_nodes.exists():
                problems.append(f"references.protein_taxonomy: nodes file not found: {pt_nodes}")
    needs_ox_tax = bool(
        (cfg.get("thresholds") or {}).get("protein", {}).get("assign_ox_category")
        or refs.get("microbial_organelle")
        or refs.get("its_fasta")
        or refs.get("euk_markers")
    )
    if needs_ox_tax and not _has_ox_taxonomy(refs):
        problems.append(
            "thresholds.protein.assign_ox_category (--protein-ox-taxonomy) and OX=<taxid> layers "
            "(--microbial-organelle, --its-fasta, --euk-markers) require --protein-taxonomy, "
            "--centrifuger-taxonomy, or Kraken2 taxonomy"
        )
    if problems:
        raise ValueError("missing references:\n  - " + "\n  - ".join(problems) +
                         "\nRun `unclassified-meta download-refs --outdir refs` first and pass --refs refs "
                         "(or set the paths in the config file).")


def read_samplesheet(path: str | Path) -> list[Sample]:
    """TSV with header: sample, r1, [r2], [classifier_output], [classifier]."""
    path = Path(path)
    lines = [l.rstrip("\n") for l in open(path) if l.strip() and not l.startswith("#")]
    header = lines[0].split("\t")
    if "sample" not in header or "r1" not in header:
        raise ValueError(f"{path}: header needs at least 'sample' and 'r1' columns, got {header}")
    base = path.parent
    samples, seen = [], set()
    for line in lines[1:]:
        row = dict(zip(header, line.split("\t")))

        def p(key):
            v = (row.get(key) or "").strip()
            if not v or v in (".", "NA", "-"):
                return None
            q = Path(v)
            return q if q.is_absolute() else (base / q)
        clf = (row.get("classifier") or "").strip().lower() or ("kraken2" if p("classifier_output") else "none")
        if clf not in CLASSIFIERS:
            raise ValueError(f"{path}: classifier {clf!r} not in {CLASSIFIERS}")
        s = Sample(row["sample"].strip(), p("r1"), p("r2"), p("classifier_output"), clf)
        if s.classifier != "none" and s.classifier_output is None:
            raise ValueError(f"{path}: sample {s.name} has classifier {clf} but no classifier_output")
        if s.name in seen:
            raise ValueError(f"{path}: duplicate sample name {s.name}")
        seen.add(s.name)
        samples.append(s)
    validate_samples(samples)
    return samples


# column names of the output tables; a sample with one of these names would overwrite a column
RESERVED_SAMPLE_NAMES = frozenset({
    "feature_id", "label", "namespace", "accession", "identity_class", "n_sequences", "total_length", "evidence",
    "n_contigs", "weighted_identity", "identity_min", "identity_max", "mixed_identity", "reference_included",
    "best_hit_title", "parent_feature", "rank", "lineage", "source", "contig", "sample", "category"})


def check_sample_names(names, where: str = "samples") -> None:
    """Refuse duplicate sample names and names that are column names of the output tables."""
    names = [str(n) for n in names]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        raise ValueError(f"{where}: duplicate sample name(s): {', '.join(dup)}")
    bad = sorted(n for n in names if n.lower() in RESERVED_SAMPLE_NAMES)
    if bad:
        raise ValueError(f"{where}: sample name(s) {', '.join(bad)} are reserved (column names of the output "
                         "tables); rename the sample(s)")


# fixed columns of tables/reference_by_sample.tsv; a sample adds the column pct_<sample>
REFERENCE_TABLE_COLUMNS = frozenset({
    "category", "best_hit", "best_hit_title", "n_contigs", "reads_pooled", "pct_of_reads_used_pooled",
    "blastn_identity", "tblastx_identity", "diamond_identity", "minimap2_identity"})


def output_read_names(s: "Sample") -> list[str]:
    """File names `extract` writes for a sample under unclassified_reads/."""
    return [f"{s.name}_R1.fastq.gz", f"{s.name}_R2.fastq.gz"] if s.paired else [f"{s.name}.fastq.gz"]


def check_generated_names(samples: list["Sample"]) -> None:
    """Names made from sample names must not collide: output read files (paired A -> A_R1.fastq.gz, single
    A_R1 -> A_R1.fastq.gz) and the per-sample columns of the reference table (pct_<sample>)."""
    owner: dict[str, str] = {}
    for s in samples:
        for f in output_read_names(s):
            if f.lower() in owner:
                raise ValueError(f"samples {owner[f.lower()]} and {s.name} would write the same output file "
                                 f"unclassified_reads/{f}; rename one of them")
            owner[f.lower()] = s.name
        col = f"pct_{s.name}"
        if col in REFERENCE_TABLE_COLUMNS:
            raise ValueError(f"sample {s.name}: its column {col} would overwrite a column of the reference table; "
                             "rename the sample")


def validate_samples(samples: list[Sample]) -> None:
    if not samples:
        raise ValueError("no samples given")
    for s in samples:
        for f in (s.r1, s.r2, s.classifier_output):
            if f is not None and not Path(f).exists():
                raise FileNotFoundError(f"sample {s.name}: file not found: {f}")
        if not re.fullmatch(r"(?!\.+$)[A-Za-z0-9._-]+", s.name):   # "..": work/tmp/<name> is a folder
            raise ValueError(f"sample name {s.name!r}: use letters, digits, '.', '_' or '-' only, and not dots only")
    check_sample_names([s.name for s in samples])
    check_generated_names(samples)


# paired read files; the sample is the part before the mate token. Tried in this order:
PAIRED_RES = (
    # STAR --outReadsUnmapped Fastx: <sample>.Unmapped.out.mate1 / .mate2 (optionally gzipped)
    re.compile(r"^(?P<sample>.+)\.Unmapped\.out\.mate(?P<mate>[12])(?:\.gz)?$"),
    # <sample>[_clean]_R1.fastq.gz, <sample>_1.fq.gz, <sample>.R2.fastq, <sample>_R1_001.fastq.gz ...
    re.compile(r"^(?P<sample>.+?)(?:[._-]clean)?[._-]R?(?P<mate>[12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$"),
)
SINGLE_RE = re.compile(r"^(?P<sample>.+?)\.(?:fastq|fq)(?:\.gz)?$")
CLASSIFIER_EXT = {
    ".kraken": "kraken2", ".kraken2": "kraken2", ".kraken.out": "kraken2", ".kraken2.out": "kraken2",
    ".k2": "kraken2", ".centrifuge": "centrifuge", ".centrifuge.out": "centrifuge", ".centrifuge.tsv": "centrifuge",
    ".cfr": "centrifuger", ".cfr.tsv": "centrifuger", ".centrifuger": "centrifuger", ".centrifuger.out": "centrifuger",
    ".centrifuger.tsv": "centrifuger",
}


def _is_int(x: str) -> bool:
    return re.fullmatch(r"-?\d+", x.strip()) is not None


def _is_num(x: str) -> bool:
    try:
        float(x)
        return True
    except ValueError:
        return False


def _line_kind(f: list[str]) -> str | None:
    """What one tab-separated line looks like: a Kraken2 per-read line, a Centrifuge(r) per-read line, or a
    Kraken-style report row."""
    if len(f) >= 5 and f[0] in ("C", "U") and (_is_int(f[2]) or "(taxid" in f[2]):
        return "kraken2"
    if len(f) >= 8 and _is_int(f[2]) and all(_is_num(x) for x in f[3:8]):
        return "centrifuge"
    if len(f) in (6, 8) and _is_num(f[0]) and _is_int(f[1]) and _is_int(f[2]) \
            and re.fullmatch(r"[A-Z]\d*|-", f[-3].strip()):
        return "report"
    return None


def sniff_classifier(path: str | Path, n_lines: int = 20) -> str | None:
    """Kind of a classifier file from its content (gzip or plain), never from its name: 'kraken2', 'centrifuge'
    (also Centrifuger), 'report', or None when the first lines do not all agree on one kind."""
    kinds, n = set(), 0
    with open_text(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if n == 0 and f[0] == "readID":
                continue                              # Centrifuge(r) header
            kinds.add(_line_kind(f))
            n += 1
            if n >= n_lines:
                break
    if n == 0:
        return "empty"                                # no records (a header at most): valid output of no reads
    return kinds.pop() if len(kinds) == 1 and None not in kinds else None


def _classifier_ext(name: str) -> tuple[str, str] | None:
    """(extension incl. a trailing .gz, classifier) of a classifier file name, longest extension first."""
    gz = name.endswith(".gz")
    base = name[:-3] if gz else name
    for ext in sorted(CLASSIFIER_EXT, key=len, reverse=True):
        if base.endswith(ext) and len(base) > len(ext):
            return ext + (".gz" if gz else ""), CLASSIFIER_EXT[ext]
    return None


def detect_samples(folder: str | Path) -> list[Sample]:
    """Find read files and their per-read classifier outputs in one folder.

    Reads: paired files (`<s>_R1/_R2`, `<s>_1/_2`, `<s>_clean_R1/_R2`, STAR `<s>.Unmapped.out.mate1/2`) or single
    files (`<s>.fastq.gz`). Classifier outputs (`<s>.kraken2`, `<s>.cfr`, `<s>.cfr.tsv`, ... see CLASSIFIER_EXT) are
    matched to a sample by the exact sample name. A sample with two candidate outputs, or an output whose name
    matches no sample, is an error rather than a silent choice. Kraken-style reports are ignored.
    """
    folder = Path(folder)
    files = sorted(p for p in folder.iterdir() if p.is_file())
    pairs: dict[str, dict] = {}
    singles: dict[str, Path] = {}
    outputs: list[tuple[str, Path, str]] = []
    for p in files:
        hit = _classifier_ext(p.name)
        if hit:
            kind = sniff_classifier(p)
            if kind == "report":
                continue                              # a Kraken-style report, not per-read output: not used here
            fam = "kraken2" if hit[1] == "kraken2" else "centrifuge"
            if kind is None:
                raise ValueError(f"{folder}: {p.name} is named like {hit[1]} output, but its lines are not per-read "
                                 "classifier output (Kraken2: C/U, read ID, taxID ...; Centrifuge(r): read ID, seq ID, "
                                 "taxID, score, 2nd score, hit length, query length, matches)")
            if kind not in (fam, "empty"):
                raise ValueError(f"{folder}: {p.name} is named like {hit[1]} output but holds {kind} output")
            outputs.append((p.name[: -len(hit[0])], p, hit[1]))
            continue
        for rx in PAIRED_RES:
            m = rx.match(p.name)
            if m:
                mates = pairs.setdefault(m["sample"], {})
                if m["mate"] in mates:
                    raise ValueError(f"{folder}: two mate-{m['mate']} files for sample {m['sample']}: "
                                     f"{mates[m['mate']].name} and {p.name}")
                mates[m["mate"]] = p
                break
        else:
            m = SINGLE_RE.match(p.name)
            if m:
                if m["sample"] in singles:
                    raise ValueError(f"{folder}: two read files for sample {m['sample']}: {singles[m['sample']].name} "
                                     f"and {p.name}; keep one")
                singles[m["sample"]] = p
    samples: dict[str, Sample] = {}
    for name, mates in pairs.items():
        if "1" not in mates:
            raise ValueError(f"{folder}: sample {name} has a mate-2 file but no mate-1 file ({mates['2'].name})")
        samples[name] = Sample(name, mates["1"], mates.get("2"))          # mate 1 alone: single-end
    for name, p in singles.items():
        if name in samples:
            raise ValueError(f"{folder}: sample {name} has both paired files and a single file {p.name}")
        samples[name] = Sample(name, p)
    by_sample: dict[str, list] = {}
    for name, p, clf in outputs:
        if name not in samples:
            raise ValueError(f"{folder}: classifier output {p.name} matches no read files (no reads for sample "
                             f"{name!r}); rename it to <sample> + extension, or use a sample sheet")
        by_sample.setdefault(name, []).append((p, clf))
    for name, cands in by_sample.items():
        if len(cands) > 1:
            raise ValueError(f"{folder}: sample {name} has more than one classifier output: "
                             f"{', '.join(c[0].name for c in cands)}; keep one or use a sample sheet")
        samples[name].classifier_output, samples[name].classifier = cands[0]
    out = sorted(samples.values(), key=lambda s: s.name)
    validate_samples(out)
    return out


def detection_table(samples: list[Sample]) -> str:
    """The sample-to-file matching, one line per sample (printed by `detect` and logged by `run`)."""
    rows = [("sample", "R1", "R2", "classifier output", "classifier")]
    for s in samples:
        rows.append((s.name, Path(s.r1).name, Path(s.r2).name if s.r2 else "-",
                     Path(s.classifier_output).name if s.classifier_output else "-", s.classifier))
    width = [max(len(r[i]) for r in rows) for i in range(5)]
    return "\n".join("  ".join(c.ljust(w) for c, w in zip(r, width)).rstrip() for r in rows)


def write_samplesheet(samples: list[Sample], path: str | Path) -> None:
    """Written through a unique temporary file and renamed into place: a link at `path` is replaced, never
    followed, so the sheet can never overwrite an input."""
    from .io_utils import staged
    with staged(path) as tmp, open(tmp, "w") as fo:
        fo.write("sample\tr1\tr2\tclassifier_output\tclassifier\n")
        for s in samples:
            fo.write(f"{s.name}\t{Path(s.r1).resolve()}\t{Path(s.r2).resolve() if s.r2 else '.'}\t"
                     f"{Path(s.classifier_output).resolve() if s.classifier_output else '.'}\t{s.classifier}\n")
