"""Command-line interface: full-pipeline, preprocess, classify-reads, run, extract, detect, download-refs, config,
panel-build, panel-quant, taxa-table, control-reads, control-summary, classify-audit, contig-bin, effective-abundance,
da, detection, bleed-floor, seal-refs, verify-taxon, strain-evidence, em-uncertainty, taxa-uncertainty,
da-robustness, da-resolutions.

Every command that writes runs `_guard` before its first write (log file and sample sheet included): it refuses
an output folder that holds, or lies inside, an input, and takes an exclusive lock on the output folder so a
second command on the same folder stops at once."""
from __future__ import annotations

import argparse
import contextlib
import sys
from pathlib import Path

import yaml

from . import __version__, manifest
from .config import MICROBIAL_CATEGORIES, detect_samples, detection_table, load_config, read_samplesheet, write_samplesheet
from .io_utils import folder_lock, preflight
from .runner import StepError, logging_scope, setup_logging

# arguments that never name an input file
_NOT_INPUTS = {"cmd", "outdir", "group", "formula", "reference_level", "rand_formula", "p_adjust", "categories",
               "suffix", "rank", "ranks", "namespace", "taxonomy_name", "drop_lineage", "panel_lineage",
               "report_format", "preset", "reads_scope", "prefix", "classifier", "n_reads", "mode", "subsample",
               "only", "feature", "lane", "unit", "markers", "min_marker_reads", "quantile", "k", "min_markers",
               "poisson_level", "max_rate", "centrifuger_min_hitlen", "centrifuger_min_score",
               "centrifuger_hitk_factor", "bowtie2_mode", "fastp_args", "bbduk_args", "star_args",
               "from_stage", "to_stage", "hitk_factor", "max_assignments", "domain", "assign",
               "methods", "prv_cuts", "aggregate_by", "identity", "min_score_grid", "min_hitlen_grid",
               "min_cover", "maaslin3_zero_threshold", "maaslin3_in_conclusion", "min_identity", "min_aligned_bp",
               "min_bitscore_diff", "evalue", "task", "megahit_preset", "megahit_k_list", "megahit_min_count",
               "min_hitlen", "min_score", "fallback_taxid", "max_real_reads_per_file", "centrifuger_quant_bin",
               "target_fdr_pct", "auto_target_pct", "auto_target_fdr_pct",
               "merge_mode", "taxid_agg", "fragment_length", "allow_fallback_median", "min_bin_contig_len",
               "include_protein_like", "max_gc_diff", "min_tnf_sim", "min_tnf_sim_mate", "min_cov_corr",
               "min_cov_cosine", "min_samples_coabundance", "min_total_reads", "min_mate_links", "min_mapq",
               "max_end_dist", "strain_resolution", "same_identity",
               "protein_min_cover", "complexity_threshold", "organelle_species",
               "kraken2_min_hit_groups", "kraken2_confidence", "large_pool_reads", "blast_task"}


def _samples(args):
    if bool(args.samples) == bool(args.input_dir):
        raise SystemExit("give exactly one of --samples SHEET.tsv or --input-dir FOLDER")
    if args.samples:
        manifest.verify_consumed([args.samples], "sample sheet")
        samples = read_samplesheet(args.samples)
    else:
        samples = detect_samples(args.input_dir)
    manifest.verify_consumed([f for s in samples for f in (s.r1, s.r2, s.classifier_output) if f], "sample inputs")
    return samples


_NON_PATH_DICT_KEYS = {"organelle_species"}


def _paths_in(value):
    """Existing paths named by an argument value (lists and NAME=PATH host entries included)."""
    if isinstance(value, (list, tuple)):
        return [x for v in value for x in _paths_in(v)]
    if isinstance(value, dict):
        return [x for k, v in value.items() if k not in _NON_PATH_DICT_KEYS for x in _paths_in(v)]
    if not isinstance(value, (str, Path)) or not str(value):
        return []
    out = [p for p in {str(value), str(value).partition("=")[2]} if p and Path(p).exists()]
    return out


def _inputs(args, samples=(), extra=()) -> list:
    """Every input of a command: the files and folders its arguments name, and every sample's files."""
    ins = [x for k, v in vars(args).items() if k not in _NOT_INPUTS for x in _paths_in(v)]
    ins += [x for s in samples for x in (s.r1, s.r2, s.classifier_output) if x]
    return ins + [x for v in extra for x in _paths_in(v)]


def _run_references(run_dir) -> dict:
    """References a finished run recorded (config.used.yaml): panel-build inherits them, so they are inputs."""
    f = Path(run_dir) / "config.used.yaml"
    try:
        return (yaml.safe_load(f.read_text()) or {}).get("references", {}) if f.exists() else {}
    except yaml.YAMLError:
        return {}


def _guard(stack, command: str, outdir, inputs) -> Path:
    """Before the first write: refuse overlap of the output folder with any input, then lock the folder."""
    outdir = Path(outdir)
    preflight(command, inputs, owned_dirs=[outdir])
    stack.enter_context(folder_lock(outdir, command))
    return outdir


def _hosts(values):
    out = []
    for v in values or []:
        name, _, path = v.partition("=")
        if not path:
            name, path = Path(v).name.split(".")[0], v
        out.append({"name": name, "fasta": path})
    return out


def _cfg(args) -> dict:
    refs = {}
    for key, attr in (("refs_dir", "refs"), ("rrna", "rrna"), ("virus", "virus"), ("virus_protein", "virus_protein"),
                      ("protein", "protein"), ("extra_protein", "extra_protein"),
                      ("protein_taxonomy", "protein_taxonomy"),
                      ("organelle", "organelle"), ("organelle_species", "organelle_species"),
                      ("microbial_organelle", "microbial_organelle"),
                      ("its_fasta", "its_fasta"), ("euk_markers", "euk_markers"),
                      ("extra_virus_fasta", "extra_virus_fasta"),
                      ("viroid", "viroid"), ("host_proteome", "host_proteome"), ("kraken2_db", "kraken2_db"),
                      ("centrifuger_db", "centrifuger_db"), ("centrifuger_taxonomy", "centrifuger_taxonomy")):
        v = getattr(args, attr, None)
        if v:
            if key == "organelle" and isinstance(v, list):
                v = v[0] if len(v) == 1 else v
            refs[key] = v
    if getattr(args, "centrifuger_taxonomy_files", None):
        nodes, names = args.centrifuger_taxonomy_files
        refs["centrifuger_taxonomy"] = {"nodes": nodes, "names": names}
    if getattr(args, "host", None):
        refs["host"] = _hosts(args.host)
    over = {"mode": getattr(args, "mode", None), "domain": getattr(args, "domain", None),
            "outdir": args.outdir, "threads": getattr(args, "threads", None),
            "memory_gb": getattr(args, "memory", None), "subsample": getattr(args, "subsample", None),
            "seed": getattr(args, "seed", None), "min_contig_len": getattr(args, "min_contig_len", None),
            "assembler": getattr(args, "assembler", None), "keep_work": getattr(args, "keep_work", None) or None,
            "large_pool_reads": getattr(args, "large_pool_reads", None),
            "blast_task": getattr(args, "blast_task", None),
            "megahit_preset": getattr(args, "megahit_preset", None),
            "megahit_k_list": getattr(args, "megahit_k_list", None),
            "megahit_min_count": getattr(args, "megahit_min_count", None),
            "min_score": getattr(args, "min_score", None), "min_hitlen": getattr(args, "min_hitlen", None)}
    if refs:
        over["references"] = refs
    if getattr(args, "tblastx", False):
        over.setdefault("thresholds", {})["virus"] = {"tblastx_extra": True}
    prot_th: dict = {}
    if getattr(args, "protein_ox_taxonomy", False):
        prot_th["assign_ox_category"] = True
    if getattr(args, "protein_min_cover", None) is not None:
        prot_th["min_cover"] = float(args.protein_min_cover)
    if prot_th:
        over.setdefault("thresholds", {})["protein"] = prot_th
    cfr_th = {k: v for k, v in (
        ("min_hitlen", getattr(args, "centrifuger_min_hitlen", None)),
        ("min_score", getattr(args, "centrifuger_min_score", None)),
        ("hitk_factor", getattr(args, "centrifuger_hitk_factor", None)),
    ) if v is not None}
    if cfr_th:
        over.setdefault("thresholds", {})["centrifuger"] = cfr_th
    k2_th: dict = {}
    if getattr(args, "kraken2_dust", None) is not None:
        k2_th["dust_mask"] = bool(args.kraken2_dust)
    if getattr(args, "kraken2_min_hit_groups", None) is not None:
        k2_th["min_hit_groups"] = int(args.kraken2_min_hit_groups)
    if getattr(args, "kraken2_confidence", None) is not None:
        k2_th["confidence"] = float(args.kraken2_confidence)
    if k2_th:
        over.setdefault("thresholds", {})["kraken2"] = k2_th
    return load_config(getattr(args, "config", None), over)


def _input_args(p):
    g = p.add_argument_group("input (choose one)")
    g.add_argument("--samples", help="sample sheet TSV: sample, r1, [r2], [classifier_output], [classifier]")
    g.add_argument("--input-dir", help="folder with FASTQ files (+ per-read classifier outputs); samples are detected")
    p.add_argument("-o", "--outdir", default=None, help="output folder (default: results)")


def _threshold_args(p):
    from .control import parse_min_hitlen_arg
    g = p.add_argument_group("Centrifuge / Centrifuger thresholds (not for Kraken2)")
    g.add_argument("--min-score", type=int, default=None,
                   help="assignments with a score below this count as unclassified (same rule as centrifuger-quant --min-score)")
    g.add_argument("--min-hitlen", type=parse_min_hitlen_arg, default=None,
                   help="assignments with a hit length below this count as unclassified, or 'auto' with --control-summary "
                        "(centrifuger-quant --min-length)")
    g.add_argument("--control-summary", default=None, metavar="DIR_OR_TSV",
                   help="sealed control-summary folder or control_summary.tsv for --min-hitlen auto")
    g.add_argument("--auto-target-pct", type=float, default=1.0,
                   help="accepted control chance-hit rate in %% for --min-hitlen auto (default: 1.0)")
    g.add_argument("--auto-target-fdr-pct", type=float, default=1.0,
                   help="accepted empirical read-level FDR upper bound in %% for --min-hitlen auto (default: 1.0)")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="unclassified-meta", description=__doc__)
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="full pipeline")
    _input_args(r)
    r.add_argument("-c", "--config", help="YAML config (command-line options override it)")
    r.add_argument("--mode", choices=["rna", "dna"], help="RNA-seq (rnaSPAdes) or DNA shotgun (PenguiN); default rna")
    r.add_argument("--domain", choices=["plant", "human", "animal", "environment"],
                   help="omics domain preset (default: plant; use 'environment' for host-free samples without --host)")
    r.add_argument("--refs", help="folder made by `download-refs` (fills --rrna/--virus/--virus-protein/--protein)")
    r.add_argument("--host", action="append", metavar="NAME=GENOME.fa",
                   help="host genome; repeat for several hosts, checked in the given order (required)")
    r.add_argument("--rrna", help="rRNA FASTA (default from --refs)")
    r.add_argument("--virus", help="virus genome FASTA (default from --refs: RefSeq viral)")
    r.add_argument("--virus-protein", help="virus protein .dmnd/FASTA (default from --refs)")
    r.add_argument("--protein", help="cellular protein .dmnd/FASTA (default from --refs)")
    r.add_argument("--extra-protein", action="append", metavar="DB_OR_FASTA",
                   help="extra competitive protein .dmnd or FASTA added to the protein layer (repeatable)")
    r.add_argument("--protein-ox-taxonomy", action="store_true",
                   help="classify protein-layer DIAMOND hits by OX=<taxid> top-5%% bitscore LCA "
                        "(default: keep 'protein')")
    r.add_argument("--protein-min-cover", type=float, default=None,
                   help="minimum contig query coverage fraction (0..1) for protein-layer calls (default: 0.0)")
    r.add_argument("--protein-taxonomy", metavar="DIR",
                   help="optional taxonomy folder (nodes.dmp, optional merged.dmp) for OX=<taxid> classification; "
                        "defaults to --centrifuger-taxonomy or Kraken2 taxonomy")
    r.add_argument("--host-proteome", help="optional host protein FASTA added to the protein layer")
    r.add_argument("--organelle", action="append", metavar="FASTA",
                   help="optional host/dietary plastid & mitochondrial genome FASTA (repeatable)")
    r.add_argument("--organelle-species", action="append", metavar="SPECIES",
                   help="model-species organelle preset(s) from --refs (e.g. human,mouse,yeast,arabidopsis,drosophila; "
                        "comma-separated or repeatable)")
    r.add_argument("--microbial-organelle",
                   help="optional Fungal/Protist organelle genome FASTA with OX=<taxid> (recovers fungi/protozoa)")
    r.add_argument("--its-fasta",
                   help="optional UNITE all-eukaryote ITS FASTA with OX=<taxid> (classifies + writes marker_cross_check.tsv)")
    r.add_argument("--euk-markers",
                   help="optional EukDetect2 single-copy eukaryotic marker FASTA with OX=<taxid> "
                        "(classifies + writes marker_cross_check.tsv)")
    r.add_argument("--extra-virus-fasta", help="optional small custom virus genome FASTA (BLASTN)")
    r.add_argument("--viroid", help="optional curated viroid / circular small-RNA nucleotide FASTA (BLASTN)")
    r.add_argument("--tblastx", action="store_true", help="also run TBLASTX against --extra-virus-fasta")
    r.add_argument("--kraken2-db", help="optional Kraken2 database to classify contigs")
    r.add_argument("--no-kraken2-dust", dest="kraken2_dust", action="store_false", default=None,
                   help="disable sdust/dustmasker low-complexity query masking before Kraken2 contig classification")
    r.add_argument("--kraken2-min-hit-groups", type=int, default=None,
                   help="Kraken2 --minimum-hit-groups for contig classification (default: 3)")
    r.add_argument("--kraken2-confidence", type=float, default=None,
                   help="Kraken2 --confidence threshold in 0..1 for contig classification (default: 0.0)")
    r.add_argument("--centrifuger-db", action="append", metavar="PREFIX",
                   help="optional Centrifuger index prefix to classify contigs (repeatable)")
    tax = r.add_mutually_exclusive_group()
    tax.add_argument("--centrifuger-taxonomy", metavar="DIR",
                     help="folder with nodes.dmp and names.dmp for --centrifuger-db")
    tax.add_argument("--centrifuger-taxonomy-files", nargs=2, metavar=("NODES", "NAMES"),
                     help="separate nodes and names files for the contig index")
    r.add_argument("--centrifuger-min-hitlen", type=int, default=None,
                   help="minimum hit length for Centrifuger contig classification (default 60)")
    r.add_argument("--centrifuger-min-score", type=int, default=None,
                   help="minimum score for Centrifuger contig classification (default 0)")
    r.add_argument("--centrifuger-hitk-factor", type=int, default=None,
                   help="centrifuger --hitk-factor for contig classification (default 40; 0 = unrestricted)")
    r.add_argument("--subsample", help="reads (pairs) per sample: a number (default 1000000) or 'all'")
    r.add_argument("--seed", type=int, help="subsampling seed (default 11)")
    r.add_argument("--memory", type=float, help="memory for the assembler in GB (default 32)")
    r.add_argument("-t", "--threads", type=int, help="threads (default 8)")
    r.add_argument("--assembler", choices=["auto", "penguin", "rnaspades", "rnaviralspades",
                                            "rnaspades+rnaviralspades", "megahit", "metaspades"])
    r.add_argument("--large-pool-reads", type=int, default=None, metavar="N",
                   help="DNA auto-assembler threshold: pooled read pairs/reads above N switch auto to megahit "
                        "(default: 50000000; 0 disables)")
    r.add_argument("--blast-task", choices=["auto", "megablast", "dc-megablast", "blastn"], default=None,
                   help="BLASTN -task policy (default: auto = megablast on >=2 GB DB or >=150 MB query, else dc-megablast)")
    r.add_argument("--megahit-preset", choices=["meta-large", "meta-sensitive"], default=None,
                   help="optional MEGAHIT --presets (mutually exclusive with --megahit-k-list)")
    r.add_argument("--megahit-k-list", default=None, metavar="K1,K2,...",
                   help="optional MEGAHIT --k-list (odd integers in 15..255, increment <= 28)")
    r.add_argument("--megahit-min-count", type=int, default=None, metavar="N",
                   help="optional MEGAHIT --min-count (>= 1, e.g. 3 for large pooled libraries)")
    r.add_argument("--min-contig-len", type=int, help="minimum contig length (default 300)")
    r.add_argument("--keep-work", action="store_true", help="keep pooled reads in work/")
    _threshold_args(r)

    e = sub.add_parser("extract", help="only write each sample's unclassified reads (FASTQ.gz)")
    _input_args(e)
    e.add_argument("-t", "--threads", type=int, default=1, help="worker processes across samples (default: 1)")
    _threshold_args(e)

    d = sub.add_parser("detect", help="show the samples found in --input-dir and write the sample sheet")
    d.add_argument("--input-dir", required=True)
    d.add_argument("-o", "--outdir", default=".")

    dl = sub.add_parser("download-refs", help="download and index the required references")
    dl.add_argument("-o", "--outdir", default="refs")
    dl.add_argument("-t", "--threads", type=int, default=4)
    dl.add_argument("--rrna-fasta", help="use an existing plant rRNA FASTA instead of downloading SILVA/Rfam")
    dl.add_argument("--human-fasta",
                    help="use an existing human genome FASTA (e.g. T2T-CHM13v2.0 GCF_009914755.1) for --only human")
    dl.add_argument("--organelle-fasta", action="append",
                    help="use existing organelle genome FASTA(.gz) file(s) instead of fetching RefSeq for --only organelle")
    dl.add_argument("--taxonomy", metavar="DIR",
                    help="optional taxonomy folder (nodes.dmp + names.dmp) for --only organelle 2-tier split")
    dl.add_argument("--only", nargs="+", choices=["viral", "rrna", "protein", "human", "organelle"],
                    default=["viral", "rrna", "protein"])
    dl.add_argument("--keep-sources", action="store_true", help="keep the downloaded .gz files")
    dl.add_argument("--dry-run", action="store_true", help="list the files and sizes, download nothing")
    dl.add_argument("--allow-unverified-silva", action="store_true",
                    help="use SILVA files even when their published MD5 cannot be fetched (recorded as unverified)")

    c = sub.add_parser("config", help="print the default configuration as YAML")
    c.add_argument("--full", action="store_true", help="print the full 5-stage pipeline YAML template")
    c.add_argument("--domain", choices=["plant", "human", "animal", "environment"], default="plant",
                   help="omics domain preset for --full (plant, human, animal, environment; default: plant)")
    c.add_argument("-o", "--outdir", default=None)

    pp = sub.add_parser("preprocess", help="Stage 1: read QC (fastp), RNA rRNA filter (BBDuk+SortMeRNA), "
                                           "and host depletion (DNA: Bowtie2 --local; RNA: STAR)")
    _input_args(pp)
    pp.add_argument("--mode", choices=["dna", "rna"], required=True, help="DNA shotgun or RNA-seq preprocessing")
    pp.add_argument("--domain", choices=["plant", "human", "animal", "environment"], default="plant",
                    help="omics domain (default: plant; 'environment' allows omitting --host-index)")
    pp.add_argument("--host-index", default=None,
                    help="host Bowtie2 index prefix or FASTA (dna), or STAR genomeDir or FASTA (rna); "
                         "optional for --domain environment")
    pp.add_argument("--organelle-index", default=None,
                    help="optional host species organelle Bowtie2 index prefix or FASTA (e.g. human_mitochondrion.fna)")
    pp.add_argument("--refs", default=None,
                    help="download-refs folder (resolves --organelle-species presets)")
    pp.add_argument("--organelle-species", action="append", metavar="SPECIES",
                    help="model-species organelle preset(s) from --refs (e.g. human,mouse,yeast,arabidopsis,drosophila; "
                         "comma-separated or repeatable)")
    pp.add_argument("--rrna", help="host/domain rRNA FASTA for RNA BBDuk + SortMeRNA filtering")
    pp.add_argument("--skip-fastp", action="store_true", help="skip fastp QC trimming")
    pp.add_argument("--skip-bbduk", action="store_true", help="RNA: skip BBDuk rRNA filter")
    pp.add_argument("--skip-sortmerna", action="store_true", help="RNA: skip SortMeRNA rRNA filter")
    pp.add_argument("--low-complexity-filter", dest="low_complexity_filter", action="store_true", default=True,
                    help="enable fastp low-complexity read removal (-y; default: on)")
    pp.add_argument("--no-low-complexity-filter", dest="low_complexity_filter", action="store_false",
                    help="disable fastp low-complexity read removal")
    pp.add_argument("--complexity-threshold", type=int, default=30,
                    help="fastp minimum sequence complexity %% (-Y 1..100; default: 30)")
    pp.add_argument("--trim-poly-g", dest="trim_poly_g", action="store_true", default=True,
                    help="trim NovaSeq/NextSeq 3' poly-G dark-cycle tails before complexity check (-g; default: on)")
    pp.add_argument("--no-trim-poly-g", dest="trim_poly_g", action="store_false",
                    help="disable fastp 3' poly-G trimming")
    pp.add_argument("--bowtie2-mode", default="--local", help="DNA Bowtie2 alignment mode (default --local)")
    pp.add_argument("--fastp-args", default="", help="extra flags passed to fastp")
    pp.add_argument("--bbduk-args", default="", help="extra flags passed to bbduk.sh")
    pp.add_argument("--star-args", default="", help="extra flags passed to STAR")
    pp.add_argument("--keep-work", action="store_true", help="keep intermediate trimmed/rRNA-filtered FASTQ files")
    pp.add_argument("-t", "--threads", type=int, default=8)

    cr2 = sub.add_parser("classify-reads", help="Stage 2: Centrifuger per-read classification against a core index")
    _input_args(cr2)
    cr2.add_argument("--centrifuger-db", required=True, metavar="PREFIX",
                     help="Centrifuger index prefix (e.g. cfr_core_nt)")
    cr2.add_argument("-k", "--max-assignments", type=int, default=5,
                     help="maximum distinct assignments per read (centrifuger -k; default 5)")
    cr2.add_argument("--hitk-factor", type=int, default=40,
                     help="centrifuger --hitk-factor (default 40; 0 = unrestricted)")
    cr2.add_argument("--min-score", type=int, default=0,
                     help="minimum score counted as classified in classify_summary.tsv (default 0)")
    cr2.add_argument("--min-hitlen", type=int, default=25,
                     help="minimum hit length counted as classified in classify_summary.tsv (default 25)")
    cr2.add_argument("-t", "--threads", type=int, default=8)

    fp = sub.add_parser("full-pipeline", help="End-to-end 5-stage pipeline (preprocess -> classify -> assemble -> "
                                              "panel/EM/merge -> bleed/DA/robustness)")
    fp.add_argument("-c", "--config", help="full-pipeline YAML config (generate a template with `config --full`)")
    _engine_argument(fp)
    fp.add_argument("--samples", help="sample sheet TSV (raw reads for Stage 1, clean for Stage 2, classified for Stage 3)")
    fp.add_argument("--input-dir", help="folder with FASTQ files (alternative to --samples)")
    fp.add_argument("--reports", help="per-read classifier reports TSV (sample, report) when starting at Stage 4")
    fp.add_argument("--mode", choices=["dna", "rna"], help="DNA shotgun or RNA-seq")
    fp.add_argument("--domain", choices=["plant", "human", "animal", "environment"],
                    help="omics domain preset (plant, human, animal, environment; sets default drop_lineage "
                         "and makes host optional for environment)")
    fp.add_argument("--from-stage", choices=["preprocess", "classify", "assemble", "panel", "stats"],
                    help="first stage to run (default: preprocess)")
    fp.add_argument("--to-stage", choices=["preprocess", "classify", "assemble", "panel", "stats"],
                    help="last stage to run (default: stats)")
    from .control import parse_min_hitlen_arg
    fp.add_argument("--host-index", help="Stage 1 host Bowtie2 index/FASTA (dna) or STAR genomeDir/FASTA (rna)")
    fp.add_argument("--organelle-index",
                    help="Stage 1 species organelle Bowtie2 index/FASTA (auto-uses human_mitochondrion.fna for human)")
    fp.add_argument("--organelle-species", action="append", metavar="SPECIES",
                    help="Stage 1 & 3 model-species organelle preset(s) from refs_dir "
                         "(e.g. human,mouse,yeast,arabidopsis,drosophila)")
    fp.add_argument("--low-complexity-filter", dest="low_complexity_filter", action="store_true", default=None,
                    help="Stage 1: enable fastp low-complexity filter (default: on)")
    fp.add_argument("--no-low-complexity-filter", dest="low_complexity_filter", action="store_false",
                    help="Stage 1: disable fastp low-complexity filter")
    fp.add_argument("--complexity-threshold", type=int, default=None,
                    help="Stage 1: fastp minimum complexity %% (default: 30)")
    fp.add_argument("--trim-poly-g", dest="trim_poly_g", action="store_true", default=None,
                    help="Stage 1: enable fastp poly-G tail trimming (default: on)")
    fp.add_argument("--no-trim-poly-g", dest="trim_poly_g", action="store_false",
                    help="Stage 1: disable fastp poly-G tail trimming")
    fp.add_argument("--core-centrifuger-db", metavar="PREFIX", help="read index, also used for contigs by default")
    fp.add_argument("--contig-centrifuger-db", action="append", metavar="PREFIX",
                    help="use these index prefixes for assembled contigs; repeat for multiple indexes "
                         "sharing a taxonomy (default: the core index)")
    fp.add_argument("--microbial-organelle", help="Stage 3 Fungal/Protist organelle FASTA with OX=<taxid>")
    fp.add_argument("--its-fasta", help="Stage 3 UNITE all-eukaryote ITS FASTA with OX=<taxid>")
    fp.add_argument("--euk-markers", help="Stage 3 EukDetect2 single-copy eukaryotic marker FASTA with OX=<taxid>")
    fp.add_argument("--extra-protein", action="append", metavar="DB_OR_FASTA",
                    help="Stage 3 extra competitive protein .dmnd/FASTA (repeatable)")
    fp.add_argument("--protein-ox-taxonomy", action="store_true", default=None,
                    help="Stage 3: classify protein hits by OX=<taxid> top-5%% bitscore LCA")
    fp.add_argument("--protein-min-cover", type=float, default=None,
                    help="Stage 3: minimum contig query coverage fraction for protein-layer hits")
    fp.add_argument("--large-pool-reads", type=int, default=None, metavar="N",
                    help="Stage 3: pooled DNA reads above N switch auto assembler to megahit (default: 50000000; 0 disables)")
    fp.add_argument("--blast-task", choices=["auto", "megablast", "dc-megablast", "blastn"], default=None,
                    help="Stage 3: BLASTN -task policy (default: auto)")
    fp.add_argument("--min-hitlen", type=parse_min_hitlen_arg, default=None,
                    help="Stage 2-4 minimum hit length, or 'auto' for control-calibrated threshold")
    fp.add_argument("--min-score", type=int, default=None,
                    help="Stage 2-4 minimum score (default: 0, or auto-calibrated with --min-hitlen auto)")
    fp.add_argument("--control-summary", default=None, metavar="DIR_OR_TSV",
                    help="precomputed control-summary folder or control_summary.tsv for --min-hitlen auto")
    fp.add_argument("--nodes", help="nodes.dmp of the core Centrifuger index taxonomy")
    fp.add_argument("--names", help="names.dmp of the core Centrifuger index taxonomy")
    fp.add_argument("--taxonomy-name", help="short namespace for the core taxonomy (default: ncbi_core_nt)")
    fp.add_argument("--ranks", help="comma-separated taxonomic ranks for Stages 4-5 (default: G,S)")
    fp.add_argument("--metadata", help="Stage 5 sample metadata TSV")
    fp.add_argument("--group", help="Stage 5 metadata group column")
    fp.add_argument("--formula", help="Stage 5 fixed-effects formula (e.g. 'condition + plant')")
    fp.add_argument("--reference-level", help="Stage 5 reference group")
    fp.add_argument("--unit", help="Stage 5 biological unit column for LOO / unit-level checks (e.g. plant)")
    fp.add_argument("--lane", help="Stage 5 sequencing lane column for bleed-floor")
    fp.add_argument("--rscript", help="Stage 5 Rscript path (default: $UNCLASSIFIED_META_RSCRIPT or PATH)")
    fp.add_argument("--skip-robustness", action="store_true", help="Stage 5: skip da-robustness")
    fp.add_argument("--memory", type=float, help="assembler memory in GB")
    fp.add_argument("-t", "--threads", type=int, help="threads")
    fp.add_argument("-o", "--outdir", default=None, help="output folder (default: full_results)")

    pb = sub.add_parser("panel-build", help="build a quantification panel (features + decoys) from a finished run")
    pb.add_argument("--run", required=True, help="output folder of a finished `unclassified-meta run`")
    pb.add_argument("-o", "--outdir", default="panel")
    pb.add_argument("--categories", default=",".join(MICROBIAL_CATEGORIES),
                    help="comma-separated contig categories that become features (default: %(default)s)")
    pb.add_argument("--contigs", help="file with contig names to use as features instead of --categories")
    pb.add_argument("--refs", help="download-refs folder (default: the one the run used)")
    pb.add_argument("--virus", help="virus genome FASTA to pull reference genomes from (default: from the run)")
    pb.add_argument("--viroid", help="viroid FASTA to pull reference genomes from (default: from the run)")
    pb.add_argument("--rrna", help="rRNA FASTA used as decoy (default: from the run)")
    pb.add_argument("--host", action="append", metavar="NAME=GENOME.fa",
                    help="host genome(s) used as decoy (default: from the run)")
    pb.add_argument("--extra-targets", help="FASTA of extra target sequences; each sequence becomes one feature")
    pb.add_argument("--same-identity", type=float, default=95.0,
                    help="read-weighted nucleotide identity from which a bin is called X instead of X-like (default 95)")
    pb.add_argument("--no-reference-genomes", action="store_true", help="do not add the reference genomes that were hit")
    pb.add_argument("--no-host-decoy", action="store_true")
    pb.add_argument("--no-rrna-decoy", action="store_true")
    pb.add_argument("--no-other-contig-decoy", action="store_true",
                    help="do not add the run's other contigs as decoys")
    pb.add_argument("--strain-clusters", metavar="FILE",
                    help="viral_strain_clusters.tsv of strain-evidence: one feature per operational cluster")
    pb.add_argument("--strain-resolution", type=float, default=98.0,
                    help="cluster resolution (%% identity) used with --strain-clusters, e.g. 97, 98, 99 (default: 98)")
    pb.add_argument("--contig-bins", metavar="FILE",
                    help="contig_bins.tsv (or folder) of contig-bin: group unmatched contigs into unsupervised "
                         "multi-evidence bins")
    pb.add_argument("-t", "--threads", type=int, default=8)

    pq = sub.add_parser("panel-quant", help="count all reads of every sample against a panel (one fragment policy)")
    pq.add_argument("--panel", required=True, help="folder made by panel-build")
    _input_args(pq)
    pq.add_argument("-k", "--max-alignments", type=int, default=10, help="alignments reported per read (bowtie2 -k, default 10)")
    pq.add_argument("--preset", default="--sensitive", help="bowtie2 preset (default --sensitive)")
    pq.add_argument("--reads-scope", choices=["auto", "all", "unclassified"], default="auto",
                    help="what the input reads are: all reads of the samples, or the unclassified_reads/ written by "
                         "`extract`/`run` (auto: recognised from the folder). Recorded for `taxa-table --merge-panel`.")
    pq.add_argument("--input-summary", help="tables/input_summary.tsv of the extract run (found automatically "
                                            "when --input-dir is its unclassified_reads/ folder)")
    pq.add_argument("--ambiguous", choices=["ledger", "em"], default="ledger",
                    help="fragments whose best alignments fall in several features: 'ledger' books them as ambiguous "
                         "and counts them for none (default); 'em' shares them by the features' estimated abundance")
    pq.add_argument("--imputations", type=int, default=0,
                    help="with --ambiguous em: also write this many tables with every ambiguous fragment drawn to one "
                         "candidate (for `da --imputations`)")
    pq.add_argument("--seed", type=int, default=1, help="random seed of the imputations (default 1)")
    pq.add_argument("-t", "--threads", type=int, default=8)
    _engine_argument(pq)

    tt = sub.add_parser("taxa-table", help="single-rank taxon x sample counts from Kraken-style reports, or from "
                                           "Centrifuge(r) per-read output with --per-read (for `da`)")
    _engine_argument(tt)
    g = tt.add_argument_group("input (choose one)")
    g.add_argument("--input-dir", help="folder with one file per sample (use with --suffix)")
    g.add_argument("--reports", help="TSV with the columns sample and report (the report, or the per-read file)")
    tt.add_argument("--suffix", help="file-name ending of the files in --input-dir, e.g. .quant.kreport or "
                                     ".cfr.tsv; the sample name is the file name without it")
    tt.add_argument("--report-format", choices=["kraken2", "centrifuger-kreport", "centrifuger-quant"],
                    help="required for reports: kraken2 (Kraken2 --report), centrifuger-kreport, or centrifuger-quant "
                         "(--output-format 3, rows rounded one by one); it decides how exactly the tree must add up")
    pr = tt.add_argument_group("Centrifuge / Centrifuger per-read output instead of reports")
    pr.add_argument("--per-read", action="store_true",
                    help="the files are per-read classifier outputs (readID seqID taxID score ...), not reports")
    pr.add_argument("--nodes", help="nodes.dmp of the taxonomy the index was built with "
                                    "(or: centrifuger-inspect -x INDEX --taxonomy-tree > nodes.dmp)")
    pr.add_argument("--names", help="names.dmp of that taxonomy (or: centrifuger-inspect -x INDEX --name-table)")
    pr.add_argument("--min-score", type=int, default=None,
                    help="same value as for `extract` / `run` (default 0, or auto-calibrated with --min-hitlen auto)")
    pr.add_argument("--min-hitlen", type=parse_min_hitlen_arg, default=None,
                    help="same value as for `extract` / `run`, or 'auto' with --control-summary (default 0)")
    pr.add_argument("--control-summary", default=None, metavar="DIR_OR_TSV",
                    help="sealed control-summary folder or control_summary.tsv for --min-hitlen auto")
    pr.add_argument("--auto-target-pct", type=float, default=1.0,
                    help="accepted control chance-hit rate in %% for --min-hitlen auto (default: 1.0)")
    pr.add_argument("--auto-target-fdr-pct", type=float, default=1.0,
                    help="accepted empirical read-level FDR upper bound in %% for --min-hitlen auto (default: 1.0)")
    pr.add_argument("--assign", choices=["lca", "em"], default="lca",
                    help="reads with several accepted taxIDs (Centrifuger -k > 1): 'lca' gives their lowest common "
                         "ancestor (default); 'em' shares them among the candidates by their estimated abundance "
                         "(expected counts)")
    pr.add_argument("--imputations", type=int, default=0,
                    help="with --assign em: also write this many count tables with every ambiguous read drawn to one "
                         "candidate (for `da --imputations`; 10-20 is usual)")
    pr.add_argument("--seed", type=int, default=1, help="random seed of the imputations (default 1)")
    tt.add_argument("--rank", default="S", choices=["D", "K", "P", "C", "O", "F", "G", "S"],
                    help="Kraken rank code of the taxa (default S = species); one rank only")
    tt.add_argument("--drop-lineage", default="", help="comma-separated names or taxIDs; these rows and everything "
                                                       "below them are left out (e.g. Viridiplantae,Metazoa)")
    tt.add_argument("--namespace", "--taxonomy-name", dest="namespace", default=None,
                    help="prefix of the feature IDs; name the index/taxonomy used, e.g. ncbi_core_nt_2025 "
                         "(default taxid; required with --per-read)")
    tt.add_argument("-o", "--outdir", default="taxa")
    from .joint_em import MERGE_MODES
    m = tt.add_argument_group("merge with a panel table (background features for `da`)")
    m.add_argument("--merge-panel", metavar="QUANT/counts.tsv", help="counts.tsv of panel-quant for the same samples")
    m.add_argument("--merge-panel-features", help="features.tsv of the panel (default: next to the counts)")
    m.add_argument("--panel-taxonomy", metavar="TSV",
                   help="feature_id -> taxid of the panel features (from `panel-taxonomy`): a feature assigned to a "
                        "taxon at or below --rank is added to that taxon's row, so one organism is one feature "
                        "(needs --nodes/--names)")
    m.add_argument("--panel-lineage", help="lineage(s) the panel covers, e.g. Viruses; dropped from the reports. "
                                           "Required when panel-quant counted ALL reads; 'none' to state that the "
                                           "classifier database does not hold the panel's organisms")
    m.add_argument("--merge-mode", choices=list(MERGE_MODES), default="posthoc",
                   help="how background and panel tables are merged: 'posthoc' sums separately fitted tables "
                        "(default); 'joint-em' fits one unified equivalence-class EM + imputations across both sides")

    cr = sub.add_parser("control-reads", help="write reversed (not complemented) control reads for a chance-hit test")
    _input_args(cr)
    cr.add_argument("--n-reads", default="100000", help="reads (pairs) per sample, or 'all' (default 100000)")
    cr.add_argument("--seed", type=int, default=11)
    cr.add_argument("--prefix", default="CTRL_", help="prefix put in front of the read IDs (default CTRL_)")

    cs = sub.add_parser("control-summary", help="chance-hit rate of control reads over a grid of thresholds")
    cs.add_argument("per_read", nargs="*", help="per-read classifier output(s) of the control reads; files may also "
                                                "hold real reads (IDs without the prefix)")
    cs.add_argument("--control-reports", default=None, metavar="SHEET.tsv",
                    help="optional TSV (sample, report) of control per-read classifier outputs")
    cs.add_argument("--real-per-read", action="append", default=[], metavar="FILE",
                    help="optional separate per-read classifier output(s) of real reads (repeatable)")
    cs.add_argument("--real-reports", default=None, metavar="SHEET.tsv",
                    help="optional TSV (sample, report) of separate real per-read classifier outputs")
    cs.add_argument("--max-real-reads-per-file", type=int, default=None, metavar="N",
                    help="optional: use a uniform random subsample of N real reads per --real-per-read / "
                         "--real-reports file (fixed --seed) instead of all of them; the depth weights keep each "
                         "file's true read count. Default: count every real read")
    cs.add_argument("--seed", type=int, default=11,
                    help="random seed of the --max-real-reads-per-file subsample (default 11)")
    cs.add_argument("--classifier", choices=["centrifuger", "centrifuge", "kraken2"], default="centrifuger")
    cs.add_argument("--min-score-grid", default="0,16,25,36,49,64,81,100,150,200,300")
    cs.add_argument("--min-hitlen-grid", default="0")
    cs.add_argument("--target-pct", type=float, default=1.0, help="accepted chance-hit rate in %% (default 1)")
    cs.add_argument("--target-fdr-pct", type=float, default=1.0,
                    help="accepted empirical read-level FDR upper bound in %% when real reads are included (default 1)")
    cs.add_argument("--prefix", default="CTRL_")
    cs.add_argument("--all-control", action="store_true", help="every read in the files is a control read")
    cs.add_argument("-t", "--threads", type=int, default=1, help="per-read files read in parallel (default 1)")
    cs.add_argument("-o", "--outdir", default="control")

    from . import classify_audit, contig_bins, effective_abundance
    ca = sub.add_parser("classify-audit", help="threshold-enforced per-read classification accounting, control "
                                               "chance-hit linkage, and filtered centrifuger-quant kreports")
    classify_audit.add_arguments(ca)
    cb = sub.add_parser("contig-bin", help="unsupervised multi-evidence binning of unanchored contigs "
                                           "(TNF/GC + multi-sample co-abundance + PE mate bridges)")
    contig_bins.add_arguments(cb)
    ea = sub.add_parser("effective-abundance", help="reparameterize sealed count tables by effective observable "
                                                    "length without modifying DA count inputs")
    effective_abundance.add_arguments(ea)

    da = sub.add_parser("da", help="differential abundance with ANCOM-BC2 (needs the R environment)")
    da.add_argument("--counts", required=True, help="counts.tsv from panel-quant")
    da.add_argument("--features", required=True, help="features.tsv from panel-quant")
    da.add_argument("--metadata", required=True, help="TSV with a 'sample' column, the group column and covariates")
    da.add_argument("--group", required=True, help="metadata column that holds the groups to compare")
    da.add_argument("--formula", help="fixed-effects formula, e.g. 'group + batch' (default: the group column)")
    da.add_argument("--reference-level", help="group used as the baseline (default: first in alphabetical order)")
    da.add_argument("--rand-formula", metavar="'(1|unit)'",
                    help="random effects for repeated measures, e.g. '(1|unit)' when several samples come from "
                         "the same plant, plot or animal ('unit' is a metadata column)")
    da.add_argument("--lme-relax-checks", action="store_true",
                    help="with --rand-formula: switch off lme4's checks on observations per unit (sparse features)")
    da.add_argument("--prv-cut", type=float, default=0.10, help="drop features present in fewer than this share of samples")
    da.add_argument("--lib-cut", type=float, default=0, help="drop samples with fewer assigned fragments than this")
    da.add_argument("--struc-zero", action="store_true",
                    help="treat a feature absent from a whole group as a structural zero (off by default)")
    da.add_argument("--neg-lb", action="store_true",
                    help="with --struc-zero: also treat features whose abundance in a group has a negative lower "
                         "confidence bound (rare but present) as structural zeros (ANCOM-BC2 neg_lb; off by default)")
    da.add_argument("--imputations", action="store_true",
                    help="also fit every imputation table sealed next to --counts (ambiguous reads drawn by "
                         "taxa-table/panel-quant --imputations) and combine the fits with Rubin's rules "
                         "(mi_results.tsv), so that the test includes the uncertainty of the read assignment")
    da.add_argument("--alpha", type=float, default=0.05)
    da.add_argument("--p-adjust", default="BH",
                    help="multiple-testing adjustment per term (R p.adjust method; default BH, the false discovery rate; holm controls the family-wise error rate as ANCOM-BC2's own default does)")
    da.add_argument("-t", "--threads", type=int, default=1)
    da.add_argument("-o", "--outdir", default="da")
    da.add_argument("--rscript", help="Rscript of the R environment (default: $UNCLASSIFIED_META_RSCRIPT, then PATH)")
    da.add_argument("--unsealed-input", action="store_true",
                    help="use count tables that were not made by panel-quant / taxa-table (no manifest); they are "
                         "used as they are, without the completeness and checksum checks")

    dt = sub.add_parser("detection", help="read evidence per feature and group (unique reads, LCA, EM expected counts, "
                                          "imputations) behind presence and structural zeros")
    dt.add_argument("--em", required=True, metavar="DIR", help="folder of taxa-table --per-read --assign em (its "
                                                              "counts.tsv, unique_counts.tsv and imputations)")
    dt.add_argument("--lca", metavar="DIR", help="folder of taxa-table --assign lca for the same reads (optional)")
    dt.add_argument("--metadata", required=True, help="TSV with a 'sample' column and the group column")
    dt.add_argument("--group", required=True, help="metadata column that holds the groups")
    dt.add_argument("--feature", action="append", default=[],
                    help="feature ID or label to report (repeatable; default: every feature)")
    dt.add_argument("--bleed-floor", metavar="DIR",
                    help="folder of bleed-floor made from the --em (or --lca) counts.tsv: add each cell's "
                         "cross-sample contamination floor and the bleed-aware structural-zero columns (evidence "
                         "only; off by default, and without it the outputs are unchanged)")
    dt.add_argument("-o", "--outdir", default="detection")

    bf = sub.add_parser("bleed-floor", help="cross-sample contamination (index hopping, carry-over) floor per "
                                            "sample and cell, and bleed-aware structural-zero evidence")
    bf.add_argument("--counts", required=True, help="sealed counts.tsv of taxa-table or panel-quant")
    bf.add_argument("--metadata", required=True, help="TSV with a 'sample' column and the group column")
    bf.add_argument("--group", required=True, help="metadata column that holds the groups")
    bf.add_argument("--lane", help="metadata column naming the sequencing lane (default: every sample on one lane)")
    bf.add_argument("--markers", type=int, default=50,
                    help="number of taxa with the most reads on a lane used as that lane's markers (default 50)")
    bf.add_argument("--min-marker-reads", type=float, default=100_000,
                    help="a marker needs at least this many reads on the lane, and is used in a sample only when "
                         "the other samples of its lane hold at least this many (default 100000), so that a leak "
                         "is expected to leave a read")
    bf.add_argument("--quantile", type=float, default=0.10,
                    help="quantile of the exposed markers' (count + 0.5) / pooled_other, zeros included, taken as "
                         "the sample's leak rate (default 0.10; strictly between 0 and 1)")
    bf.add_argument("--min-markers", type=int, default=3,
                    help="exposed markers a sample needs for a rate (default 3)")
    bf.add_argument("--k", type=float, default=3.0,
                    help="floor = max(k x lambda, Poisson quantile of lambda), lambda = rate x reads in the other "
                         "samples (default 3)")
    bf.add_argument("--poisson-level", type=float, default=0.999,
                    help="level of the Poisson upper quantile of the expected leak in the floor (default 0.999)")
    bf.add_argument("--max-rate", type=float, default=0.05,
                    help="a marker quantile above this is a rate of real reads, not leakage: the sample is left "
                         "unassessed (default 0.05)")
    bf.add_argument("--absent-markers", metavar="TSV",
                    help="TSV with columns feature_id and sample: pairs known to be absent; the rate of a sample "
                         "with such pairs is estimated from them directly")
    bf.add_argument("-o", "--outdir", default="bleed_floor")

    ptx = sub.add_parser("panel-taxonomy", help="taxID of each panel feature from the classifier's own taxonomy "
                                               "(for taxa-table --merge-panel --panel-taxonomy)")
    ptx.add_argument("--panel", required=True, help="folder made by panel-build")
    ptx.add_argument("--write-fasta", metavar="OUT.fa", help="write the panel's target sequences (step 1), then "
                                                            "classify them with the index used for the reads")
    ptx.add_argument("--classified", help="per-read classifier output of those sequences (step 3)")
    ptx.add_argument("--centrifuger-db", metavar="PREFIX",
                     help="one-shot mode: write panel target FASTA, run `centrifuger -x PREFIX -u`, and build "
                          "panel_taxonomy.tsv in one command (needs --nodes and --names)")
    ptx.add_argument("-k", "--max-assignments", type=int, default=5,
                     help="with --centrifuger-db: centrifuger -k (default 5)")
    ptx.add_argument("--hitk-factor", type=int, default=40,
                     help="with --centrifuger-db: centrifuger --hitk-factor (default 40)")
    ptx.add_argument("-t", "--threads", type=int, default=8, help="with --centrifuger-db: threads (default 8)")
    ptx.add_argument("--nodes", help="nodes.dmp of the index taxonomy")
    ptx.add_argument("--names", help="names.dmp of the index taxonomy")
    ptx.add_argument("--min-score", type=int, default=None,
                     help="minimum score (default 0, or auto-calibrated with --min-hitlen auto)")
    ptx.add_argument("--min-hitlen", type=parse_min_hitlen_arg, default=None,
                     help="minimum hit length, or 'auto' with --control-summary (default 0)")
    ptx.add_argument("--control-summary", default=None, metavar="DIR_OR_TSV",
                     help="sealed control-summary folder or control_summary.tsv for --min-hitlen auto")
    ptx.add_argument("--auto-target-pct", type=float, default=1.0,
                     help="accepted control chance-hit rate in %% for --min-hitlen auto (default: 1.0)")
    ptx.add_argument("--auto-target-fdr-pct", type=float, default=1.0,
                     help="accepted empirical read-level FDR upper bound in %% for --min-hitlen auto (default: 1.0)")
    ptx.add_argument("--min-support", type=float, default=0.8,
                     help="share of a feature's classified length its taxon must hold (default 0.8)")
    ptx.add_argument("--min-classified", type=float, default=0.5,
                     help="share of a feature's length that must be classified at all (default 0.5)")
    ptx.add_argument("--min-cover", type=float, default=0.0,
                     help="minimum contig alignment coverage (hitLength / contig_length) for a classifier hit to count "
                          "(default 0.0; raise e.g. to 0.25-0.5 to avoid collapsing novel contigs on short islands)")
    ptx.add_argument("--window-bp", type=int, default=0,
                     help="optional sliding-window length in bp for tiling long contigs before classification "
                          "(default 0: classify whole contigs; e.g. 300 enables physical coverage + consensus)")
    ptx.add_argument("--window-step", type=int, default=0,
                     help="sliding-window step size in bp when --window-bp > 0 (default 0: window_bp // 2)")
    ptx.add_argument("-o", "--outdir", default="panel_taxonomy")

    sr = sub.add_parser("seal-refs", help="adopt a reference folder prepared by hand or copied from another "
                                          "machine: check its files and write the manifests that `run` requires")
    sr.add_argument("refs_dir", help="the folder with viral/, rrna/, protein/ (the layout of download-refs)")
    sr.add_argument("--version", dest="versions", action="append", default=[], metavar="NAME=VERSION",
                    help="release of a reference, e.g. refseq_viral=230 (repeatable; unrecorded ones are 'unknown')")

    # robustness extension (docs/DESIGN_robustness.md); the modules own their options
    from . import robustness, strains, taxa_uncertainty, uncertainty, verify_taxon
    vt = sub.add_parser("verify-taxon", help="competitive BLASTN re-verification of target queries against "
                                             "chloroplast, mitochondrial or near-neighbor decoys")
    verify_taxon.add_arguments(vt)
    se = sub.add_parser("strain-evidence", help="viral contig overlap, operational 97/98/99 %% clusters, chimera flags "
                                                "and local read-based haplotypes (clusters are not haplotypes)")
    strains.add_arguments(se)
    eu = sub.add_parser("em-uncertainty", help="unique vs EM-shared support, read bootstrap and posterior "
                                               "realizations of a panel-quant table")
    uncertainty.add_arguments(eu)
    tu = sub.add_parser("taxa-uncertainty", help="full-sample read bootstrap and posterior realizations for "
                                                 "taxa-table (--per-read --assign em) or merged panel tables")
    taxa_uncertainty.add_arguments(tu)
    dr = sub.add_parser("da-robustness", help="ANCOM-BC2, ALDEx2, LinDA (and optional MaAsLin 3) on matched designs: "
                                              "bootstrap, realization, leave-one-out and filter stability, concordance")
    robustness.add_arguments_robustness(dr)
    dres = sub.add_parser("da-resolutions", help="consistency of da-robustness results across clustering resolutions")
    robustness.add_arguments_resolutions(dres)
    return ap


def _engine_argument(p: argparse.ArgumentParser) -> None:
    from . import em
    em.add_engine_argument(p)


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        with contextlib.ExitStack() as stack, logging_scope():
            if getattr(args, "engine", None):          # the EM engine of this command and of the steps it runs
                from . import em
                stack.enter_context(em.use_engine(args.engine, getattr(args, "threads", None)))
            return _dispatch(args, stack)
    except (StepError, ValueError, FileNotFoundError, RuntimeError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1


def _dispatch(args, stack) -> int:
    if True:
        if args.cmd == "config":
            if getattr(args, "full", False):
                from .full_pipeline import default_full_config
                print(yaml.safe_dump(default_full_config(args.domain), sort_keys=False))
            else:
                print(yaml.safe_dump(load_config(None), sort_keys=False))
        elif args.cmd == "preprocess":
            from . import preprocess
            samples = _samples(args)
            outdir = _guard(stack, "preprocess", args.outdir or "preprocessed", _inputs(args, samples))
            setup_logging(outdir / "logs" / "preprocess.log")
            sheet = preprocess.preprocess_samples(
                samples, outdir, args.mode, args.host_index, rrna=args.rrna, domain=args.domain,
                threads=args.threads, skip_fastp=args.skip_fastp, skip_bbduk=args.skip_bbduk,
                skip_sortmerna=args.skip_sortmerna, bowtie2_mode=args.bowtie2_mode, fastp_args=args.fastp_args,
                bbduk_args=args.bbduk_args, star_args=args.star_args, keep_work=args.keep_work,
                organelle_index=args.organelle_index, low_complexity_filter=args.low_complexity_filter,
                complexity_threshold=args.complexity_threshold, trim_poly_g=args.trim_poly_g,
                organelle_species=args.organelle_species, refs_dir=args.refs)
            print(open(outdir / "preprocess_summary.tsv").read())
            print(f"clean samplesheet: {sheet}")
        elif args.cmd == "classify-reads":
            from . import classify_reads
            samples = _samples(args)
            outdir = _guard(stack, "classify-reads", args.outdir or "classified_reads", _inputs(args, samples))
            setup_logging(outdir / "logs" / "classify_reads.log")
            sheet, rep_tsv = classify_reads.classify_reads(
                samples, outdir, args.centrifuger_db, threads=args.threads,
                max_assignments=args.max_assignments, hitk_factor=args.hitk_factor,
                min_score=args.min_score, min_hitlen=args.min_hitlen)
            print(open(outdir / "classify_summary.tsv").read())
            print(f"classified samplesheet: {sheet}")
            print(f"reports table: {rep_tsv}")
        elif args.cmd == "full-pipeline":
            from . import full_pipeline
            over: dict = {}
            for k in ("mode", "domain", "outdir", "threads", "from_stage", "to_stage"):
                v = getattr(args, k, None)
                if v is not None:
                    over[k] = v
            if args.memory is not None:
                over["memory_gb"] = args.memory
            if args.host_index:
                over.setdefault("preprocess", {})["host_index"] = args.host_index
            if args.organelle_index:
                over.setdefault("preprocess", {})["organelle_index"] = args.organelle_index
            if args.organelle_species:
                over.setdefault("preprocess", {})["organelle_species"] = args.organelle_species
            for pp_key in ("low_complexity_filter", "complexity_threshold", "trim_poly_g"):
                pv = getattr(args, pp_key, None)
                if pv is not None:
                    over.setdefault("preprocess", {})[pp_key] = pv
            if args.core_centrifuger_db:
                over.setdefault("classify", {})["centrifuger_db"] = args.core_centrifuger_db
            asm_over: dict = {}
            asm_refs: dict = {}
            if args.contig_centrifuger_db:
                asm_refs["centrifuger_db"] = args.contig_centrifuger_db
            for r_key in ("organelle_species", "microbial_organelle", "its_fasta", "euk_markers", "extra_protein"):
                rv = getattr(args, r_key, None)
                if rv:
                    asm_refs[r_key] = rv
            if asm_refs:
                asm_over["references"] = asm_refs
            if args.protein_ox_taxonomy:
                asm_over["protein_ox_taxonomy"] = True
            if args.protein_min_cover is not None:
                asm_over["protein_min_cover"] = float(args.protein_min_cover)
            if args.large_pool_reads is not None:
                asm_over["large_pool_reads"] = int(args.large_pool_reads)
            if args.blast_task is not None:
                asm_over["blast_task"] = str(args.blast_task)
            if asm_over:
                over["assemble"] = asm_over
            if args.min_hitlen is not None:
                over.setdefault("classify", {})["min_hitlen"] = args.min_hitlen
            if args.min_score is not None:
                over.setdefault("classify", {})["min_score"] = args.min_score
            if args.control_summary:
                over.setdefault("classify", {})["control_summary"] = args.control_summary
            if args.nodes:
                over.setdefault("classify", {})["nodes"] = args.nodes
            if args.names:
                over.setdefault("classify", {})["names"] = args.names
            if args.taxonomy_name:
                over.setdefault("classify", {})["taxonomy_name"] = args.taxonomy_name
            if args.ranks:
                over.setdefault("panel", {})["ranks"] = [r.strip().upper() for r in args.ranks.split(",") if r.strip()]
            for k in ("metadata", "group", "formula", "reference_level", "unit", "lane", "rscript"):
                v = getattr(args, k, None)
                if v is not None:
                    over.setdefault("stats", {})[k] = v
            if args.skip_robustness:
                over.setdefault("stats", {})["skip_robustness"] = True
            cfg = full_pipeline.load_full_config(args.config, over)
            extra = full_pipeline._expand_pipeline_inputs(cfg, samples_path=args.samples, reports_path=args.reports)
            ins = full_pipeline.filter_external_pipeline_inputs(cfg, _inputs(args, extra=extra))
            preflight("full-pipeline", ins, owned_dirs=[Path(cfg["outdir"])])
            full_pipeline._validate_full_config(
                cfg, samples_path=args.samples, input_dir=args.input_dir, reports_path=args.reports
            )
            _guard(stack, "full-pipeline", cfg["outdir"], ins)
            summary = full_pipeline.run_full_pipeline(
                cfg, samples_path=args.samples, input_dir=args.input_dir, reports_path=args.reports)
            print(summary.read_text())
            print(f"full-pipeline summary: {summary}")
            print(f"full-pipeline report: {summary.parent / 'full_pipeline_report.html'}")
        elif args.cmd == "detect":
            samples = detect_samples(args.input_dir)
            # detect writes one file and owns no folder (its default folder is the current one): check that file
            out = Path(args.outdir) / "samplesheet.detected.tsv"
            preflight("detect", _inputs(args, samples), files=[out])
            write_samplesheet(samples, out)
            print(detection_table(samples))
            print(f"wrote {out}")
        elif args.cmd == "extract":
            from . import control
            from .pipeline import extract_all
            samples = _samples(args)
            eff_hitlen, eff_score, cal = control.resolve_cli_thresholds(
                args.min_hitlen, args.min_score, args.control_summary,
                target_pct=args.auto_target_pct, target_fdr_pct=args.auto_target_fdr_pct,
                default_min_hitlen=0, default_min_score=0,
            )
            extra = [cal["control_summary_tsv"]] if cal else ()
            outdir = _guard(stack, "extract", args.outdir or "results", _inputs(args, samples, extra=extra))
            setup_logging(outdir / "logs" / "pipeline.log")
            if cal is not None:
                control.log_calibration(cal)
            write_samplesheet(samples, outdir / "samplesheet.used.tsv")
            df = extract_all(samples, outdir, eff_score, eff_hitlen, threads=args.threads)
            print(df.to_string(index=False))
            print(f"unclassified reads written to {outdir / 'unclassified_reads'}")
        elif args.cmd == "download-refs":
            from . import refs
            outdir = _guard(stack, "download-refs", args.outdir, _inputs(args))
            setup_logging(outdir / "download-refs.log")
            if args.dry_run:
                rows = refs.plan(outdir, include_human=("human" in args.only),
                                 include_organelle=("organelle" in args.only))
                for name, url, dest in rows:
                    n = refs.remote_size(url)
                    print(f"{name}\t{'?' if n is None else f'{n / 1e6:.1f} MB'}\t{url}\t{dest}")
                refs.size_check(outdir, rows)
            else:
                vt = refs.download_refs(
                    outdir,
                    args.threads,
                    Path(args.rrna_fasta) if args.rrna_fasta else None,
                    args.keep_sources,
                    tuple(args.only),
                    args.allow_unverified_silva,
                    Path(args.human_fasta) if args.human_fasta else None,
                    taxonomy_dir=Path(args.taxonomy) if args.taxonomy else None,
                    organelle_fastas=[Path(p) for p in (args.organelle_fasta or [])] or None,
                )
                print(open(vt).read())
        elif args.cmd == "panel-build":
            from . import panel
            pb_extra = [_run_references(args.run)]
            if args.contig_bins and Path(args.contig_bins).is_dir():
                pb_extra.append(Path(args.contig_bins) / "contig_bins.tsv")
            _guard(stack, "panel-build", args.outdir, _inputs(args, extra=pb_extra))
            setup_logging(Path(args.outdir) / "panel-build.log")
            out = panel.build_panel(
                Path(args.run), Path(args.outdir), [c.strip() for c in args.categories.split(",") if c.strip()],
                [] if args.no_host_decoy else _hosts(args.host), None if args.no_rrna_decoy else args.rrna,
                args.virus, args.refs, args.extra_targets, args.contigs, args.same_identity,
                not args.no_reference_genomes, not args.no_other_contig_decoy, args.threads,
                use_run_hosts=not args.no_host_decoy, use_run_rrna=not args.no_rrna_decoy,
                strain_clusters=args.strain_clusters, strain_resolution=args.strain_resolution, viroid=args.viroid,
                contig_bins=args.contig_bins)
            print(open(out / "features.tsv").read())
            print(f"panel: {out}")
        elif args.cmd in ("panel-quant", "taxa-table") and getattr(args, "seed", 0) < 0:
            raise SystemExit("--seed must be 0 or a positive whole number; nothing was written")
        elif args.cmd == "panel-quant":
            from . import panel
            samples = _samples(args)
            outdir = _guard(stack, "panel-quant", args.outdir or "quant", _inputs(args, samples))
            setup_logging(outdir / "panel-quant.log")
            write_samplesheet(samples, outdir / "samplesheet.used.tsv")
            out = panel.quantify(Path(args.panel), samples, outdir, args.threads, args.max_alignments, args.preset,
                                 args.reads_scope, args.input_summary, args.ambiguous, args.imputations, args.seed)
            print(open(outdir / "ledger.tsv").read())
            print(f"counts: {out}")
        elif args.cmd == "taxa-table":
            from . import taxa
            if bool(args.input_dir) == bool(args.reports):
                raise SystemExit("give exactly one of --input-dir FOLDER (with --suffix) or --reports SHEET.tsv")
            # every indirect input is resolved before the guard: the reports a sheet lists, the panel's tables and
            # the extract summary its provenance names
            if args.reports:
                manifest.verify_consumed([args.reports], "report sheet")
            reports = taxa.find_reports(args.input_dir, args.suffix) if args.input_dir else taxa.read_report_sheet(args.reports)
            manifest.verify_consumed(reports.values(), "classifier reports")
            extra = list(reports.values())
            if args.merge_panel:
                from .panel import CLASS_ARTIFACTS
                mp = Path(args.merge_panel)
                extra += [mp.parent / "features.tsv", taxa.panel_scope(mp)[1]]
                extra += [mp.parent / n for n in CLASS_ARTIFACTS if (mp.parent / n).exists()]
                if args.panel_taxonomy:
                    extra.append(Path(args.panel_taxonomy))
                # the panel's imputation draws are inputs too (a linked folder must not be written over)
                extra += sorted((mp.parent / "imputations").glob("*.tsv")) if (mp.parent / "imputations").is_dir() else []
            elif args.panel_taxonomy:
                raise SystemExit("--panel-taxonomy is used together with --merge-panel")
            elif args.merge_mode != "posthoc":
                raise SystemExit("--merge-mode is used together with --merge-panel")
            if args.merge_mode == "joint-em":
                if not args.per_read or args.assign != "em":
                    raise SystemExit("--merge-mode joint-em needs --per-read --assign em; nothing was written")
                if taxa.panel_scope(args.merge_panel)[0] != "unclassified":
                    raise SystemExit("--merge-mode joint-em needs a panel counted on the unclassified reads "
                                     "(panel-quant on the unclassified_reads/ of `run`/`extract`); nothing was written")
            if args.panel_taxonomy and not args.per_read:
                raise SystemExit("--panel-taxonomy needs --per-read (the taxa table must record the taxonomy it was "
                                 "made with); nothing was written")
            if args.panel_taxonomy and taxa.panel_scope(args.merge_panel)[0] != "unclassified":
                raise SystemExit("--panel-taxonomy needs a panel counted on the unclassified reads (panel-quant on "
                                 "the unclassified_reads/ of `run`/`extract`); nothing was written")
            from . import control
            cal_tt = None
            eff_tt_hitlen, eff_tt_score = 0, 0
            if args.per_read:
                eff_tt_hitlen, eff_tt_score, cal_tt = control.resolve_cli_thresholds(
                    args.min_hitlen, args.min_score, args.control_summary,
                    target_pct=args.auto_target_pct, target_fdr_pct=args.auto_target_fdr_pct,
                    default_min_hitlen=0, default_min_score=0,
                )
                if cal_tt is not None:
                    extra.append(Path(cal_tt["control_summary_tsv"]))
            outdir = _guard(stack, "taxa-table", args.outdir, _inputs(args, extra=extra))
            setup_logging(outdir / "taxa-table.log")
            if cal_tt is not None:
                control.log_calibration(cal_tt)
            drop = [x.strip() for x in args.drop_lineage.split(",") if x.strip()]
            strict = []          # panel lineages of a panel counted on all reads: dropped, and checked against --rank
            if args.merge_panel:
                lineages = taxa.check_merge_mode(args.merge_panel, args.panel_lineage)
                if taxa.panel_scope(args.merge_panel)[0] == "all":
                    strict = list(lineages)             # checked even when also given in --drop-lineage
                    drop = [x for x in drop if x.lower() not in {y.lower() for y in strict}]
                else:
                    drop += [x for x in lineages if x not in drop]
            elif args.panel_lineage:
                raise SystemExit("--panel-lineage is used together with --merge-panel")
            if args.per_read:
                if not (args.nodes and args.names):
                    raise SystemExit("--per-read needs --nodes nodes.dmp and --names names.dmp (the taxonomy of the index)")
                if not args.namespace:
                    raise SystemExit("--per-read needs --taxonomy-name (a short name of the index taxonomy, "
                                     "e.g. ncbi_core_nt_2025); it becomes part of the feature IDs")
                taxa.build_table_from_per_read(reports, outdir, args.nodes, args.names, args.rank, tuple(drop),
                                               args.namespace, eff_tt_score, eff_tt_hitlen, tuple(strict),
                                               args.assign, args.imputations, args.seed)
            else:
                if args.assign != "lca" or args.imputations:
                    raise SystemExit("--assign em and --imputations need --per-read: a report has already resolved "
                                     "each read to one taxon")
                if (args.min_score is not None or args.min_hitlen is not None or args.control_summary
                        or ((args.nodes or args.names) and not args.panel_taxonomy)):
                    raise SystemExit("--min-score, --min-hitlen, --control-summary, --nodes and --names belong to "
                                     "--per-read; a report already has its thresholds applied "
                                     "(centrifuger-quant --min-score/--min-length)")
                if not args.report_format:
                    raise SystemExit("give --report-format kraken2, centrifuger-kreport or centrifuger-quant "
                                     "(the format is not guessed)")
                taxa.build_table(reports, outdir, args.rank, tuple(drop), args.namespace or "taxid", tuple(strict),
                                 report_format=args.report_format)
            print(open(outdir / "ledger.tsv").read())
            print(f"taxa table: {outdir / 'counts.tsv'}")
            if args.merge_panel:
                out = taxa.merge_with_panel(outdir, args.merge_panel, args.merge_panel_features, outdir / "merged",
                                            args.panel_taxonomy, args.nodes, args.names, tuple(drop) + tuple(strict),
                                            merge_mode=args.merge_mode, seed=args.seed)
                print(open(outdir / "merged" / "reconciliation.tsv").read())
                print(f"merged table for `da`: {out}")
        elif args.cmd == "control-reads":
            from . import control
            from .config import parse_subsample
            samples = _samples(args)
            outdir = _guard(stack, "control-reads", args.outdir or "control", _inputs(args, samples))
            setup_logging(outdir / "control-reads.log")
            df = control.make_controls(samples, outdir, parse_subsample(args.n_reads), args.seed, args.prefix)
            print(df.to_string(index=False))
            print(f"control reads: {outdir / 'control_reads'}; classify them with the same index and options as the "
                  "real reads, then run `unclassified-meta control-summary` on the per-read output")
        elif args.cmd == "control-summary":
            from . import control
            ctrl_files = [Path(p) for p in (args.per_read or [])]
            if args.control_reports:
                ctrl_files.extend(control.read_real_reports(args.control_reports))
            if not ctrl_files:
                raise ValueError("control-summary requires at least one per-read control file or --control-reports SHEET.tsv")
            extra_real = [Path(p) for p in (args.real_per_read or [])]
            if args.real_reports:
                extra_real.extend(control.read_real_reports(args.real_reports))
            _guard(stack, "control-summary", args.outdir, _inputs(args, extra=[*ctrl_files, *extra_real]))
            setup_logging(Path(args.outdir) / "control-summary.log")
            grid = lambda t: tuple(int(x) for x in t.split(",") if x.strip())  # noqa: E731
            hitlen_grid = (
                control.HITLEN_AUTO_GRID
                if str(args.min_hitlen_grid).strip().lower() == "auto"
                else grid(args.min_hitlen_grid)
            )
            df = control.summarise(
                ctrl_files, args.outdir, args.classifier, grid(args.min_score_grid),
                hitlen_grid, args.target_pct, args.prefix, args.all_control,
                real_per_read=extra_real or None, max_real_reads_per_file=args.max_real_reads_per_file,
                target_fdr_pct=args.target_fdr_pct, seed=args.seed, threads=args.threads,
            )
            print(df.to_string(index=False))
            best = df[df["recommended"]]
            if len(best):
                b = best.iloc[0]
                if "real_classified_pct" in df.columns:
                    print(f"recommended thresholds (chance-hit <= {args.target_pct} %, "
                          f"empirical FDR upper <= {args.target_fdr_pct} %): "
                          f"--min-score {int(b.min_score)} --min-hitlen {int(b.min_hitlen)} "
                          f"(control: {b.control_classified_pct} %, real beyond chance: {b.real_beyond_chance_pct} %, "
                          f"FDR upper: {b.empirical_fdr_upper_pct} %)")
                else:
                    print(f"least strict thresholds with a chance-hit rate <= {args.target_pct} %: "
                          f"--min-score {int(b.min_score)} --min-hitlen {int(b.min_hitlen)} "
                          f"(control reads classified: {b.control_classified_pct} %)")
            else:
                print(f"no threshold in the grid reaches a chance-hit rate <= {args.target_pct} %; extend the grids")
        elif args.cmd == "classify-audit":
            from . import classify_audit
            entries = classify_audit.parse_report_entries(args.reports)
            _, ctrl_ins = classify_audit._resolve_control_summaries(list(args.control_summary or []))
            ins = [*_inputs(args), *(e["report"] for e in entries), *ctrl_ins]
            outdir = _guard(stack, "classify-audit", args.outdir, ins)
            setup_logging(outdir / "classify-audit.log")
            out = classify_audit.run_classify_audit(
                args.reports, outdir,
                min_hitlen=args.min_hitlen, min_score=args.min_score,
                fallback_taxids=args.fallback_taxid, control_summaries=args.control_summary,
                centrifuger_quant_bin=args.centrifuger_quant_bin,
                nodes=args.nodes, names=args.names, size_table=args.size_table,
                write_centrifuge_report=args.write_centrifuge_report,
                threads=args.threads,
                quant_jobs=args.quant_jobs,
                auto_target_pct=args.auto_target_pct,
                auto_target_fdr_pct=args.auto_target_fdr_pct,
            )
            print(open(out).read())
            print(f"classification audit: {out}")
        elif args.cmd == "contig-bin":
            from . import contig_bins
            run_p = Path(args.run)
            cb_extra = [
                run_p / "contigs" / "contigs.fa",
                run_p / "tables" / "contig_category.tsv",
                run_p / "tables" / "contig_counts.tsv",
            ]
            outdir = _guard(stack, "contig-bin", args.outdir, _inputs(args, extra=cb_extra))
            setup_logging(outdir / "contig-bin.log")
            out = contig_bins.run_contig_bin(
                args.run, outdir, bam=args.bam,
                min_bin_contig_len=args.min_bin_contig_len,
                include_protein_like=args.include_protein_like,
                max_gc_diff=args.max_gc_diff,
                min_tnf_sim=args.min_tnf_sim,
                min_tnf_sim_mate=args.min_tnf_sim_mate,
                min_cov_corr=args.min_cov_corr,
                min_cov_cosine=args.min_cov_cosine,
                min_samples_coabundance=args.min_samples_coabundance,
                min_total_reads=args.min_total_reads,
                min_mate_links=args.min_mate_links,
                min_mapq=args.min_mapq,
                max_end_dist=args.max_end_dist,
            )
            print(open(outdir / "bin_summary.tsv").read())
            print(f"contig bins: {out}")
        elif args.cmd == "effective-abundance":
            import os
            from . import effective_abundance
            ea_extra: list[Path] = []
            for d in (args.table, args.panel):
                if d and Path(d).is_dir():
                    ea_extra.extend(Path(r) / f for r, _, fs in os.walk(d, followlinks=True) for f in fs)
            outdir = _guard(stack, "effective-abundance", args.outdir, _inputs(args, extra=ea_extra))
            setup_logging(outdir / "effective-abundance.log")
            out = effective_abundance.run_effective_abundance(
                args.table, outdir,
                size_table=args.size_table,
                seqid2taxid=args.seqid2taxid,
                nodes=args.nodes,
                taxid_agg=args.taxid_agg,
                panel=args.panel,
                fragment_length=args.fragment_length,
                allow_fallback_median=args.allow_fallback_median,
            )
            print(open(outdir / "effective_lengths.tsv").read())
            print(f"effective abundance: {out}")
        elif args.cmd == "da":
            from . import da
            ins = _inputs(args)
            if getattr(args, "imputations", False):     # the imputation tables are inputs too
                imp = Path(args.counts).parent / "imputations"
                ins += sorted(imp.glob("*.tsv")) if imp.is_dir() else []
            ins = [x for x in ins if str(x) != str(args.rscript)] if args.rscript else ins
            _guard(stack, "da", args.outdir, ins)
            da.run_ancombc2(args, ins)
        elif args.cmd == "detection":
            from . import detection
            outdir = _guard(stack, "detection", args.outdir, _inputs(args))
            setup_logging(outdir / "detection.log")
            out = detection.run(args.em, args.metadata, args.group, outdir, args.lca, args.feature, args.bleed_floor)
            print(f"detection: {out} (per group: {outdir / 'detection_by_group.tsv'}, per sample: "
                  f"{outdir / 'detection_by_sample.tsv'})")
        elif args.cmd == "bleed-floor":
            from . import bleed
            bleed.check_options(args.markers, args.min_marker_reads, args.quantile, args.k, args.min_markers,
                                args.poisson_level, args.max_rate)          # before anything is written
            outdir = _guard(stack, "bleed-floor", args.outdir, _inputs(args))
            setup_logging(outdir / "bleed-floor.log")
            out = bleed.run(args.counts, args.metadata, args.group, outdir, args.lane, args.markers,
                            args.min_marker_reads, args.quantile, args.k, args.min_markers, args.absent_markers,
                            args.poisson_level, args.max_rate)
            print(f"bleed-floor: {out} (rates: {outdir / 'bleed_rates.tsv'}, cells: {outdir / 'bleed_flags.tsv'})")
        elif args.cmd == "panel-taxonomy":
            from . import control
            from . import panel_taxonomy as ptx
            modes = sum(bool(x) for x in (args.write_fasta, args.classified, args.centrifuger_db))
            if modes != 1:
                raise SystemExit("give exactly one of --write-fasta OUT.fa, --classified FILE, "
                                 "or --centrifuger-db PREFIX (with --nodes/--names)")
            if args.write_fasta:
                print(f"target sequences: {ptx.write_fasta(args.panel, args.write_fasta, window_bp=args.window_bp, window_step=args.window_step)}")
            elif args.centrifuger_db:
                if not (args.nodes and args.names):
                    raise SystemExit("--centrifuger-db needs --nodes and --names (the taxonomy of the index)")
                eff_ptx_hitlen, eff_ptx_score, cal_ptx = control.resolve_cli_thresholds(
                    args.min_hitlen, args.min_score, args.control_summary,
                    target_pct=args.auto_target_pct, target_fdr_pct=args.auto_target_fdr_pct,
                    default_min_hitlen=0, default_min_score=0,
                )
                import os
                db_prefix = Path(args.centrifuger_db)
                shards = sorted(db_prefix.parent.glob(f"{db_prefix.name}.*.cfr")) if db_prefix.parent.exists() else []
                panel_files = [Path(r) / f for r, _, fs in os.walk(args.panel, followlinks=True) for f in fs]
                ctrl_ins = [Path(args.control_summary), Path(cal_ptx["control_summary_tsv"])] if cal_ptx else (
                    [Path(args.control_summary)] if args.control_summary else []
                )
                ins = [*panel_files, *shards, Path(args.nodes), Path(args.names), *ctrl_ins]
                outdir = _guard(stack, "panel-taxonomy", args.outdir, ins)
                setup_logging(outdir / "panel-taxonomy.log")
                if cal_ptx is not None:
                    control.log_calibration(cal_ptx)
                out = ptx.classify_and_build(
                    args.panel, args.centrifuger_db, args.nodes, args.names, outdir,
                    threads=args.threads, max_assignments=args.max_assignments, hitk_factor=args.hitk_factor,
                    min_score=eff_ptx_score, min_hitlen=eff_ptx_hitlen,
                    min_support=args.min_support, min_classified=args.min_classified, min_cover=args.min_cover,
                    window_bp=args.window_bp, window_step=args.window_step)
                print(open(out).read())
                print(f"panel taxonomy: {out}")
            else:
                if not (args.nodes and args.names):
                    raise SystemExit("--classified needs --nodes and --names (the taxonomy of the index)")
                eff_ptx_hitlen, eff_ptx_score, cal_ptx = control.resolve_cli_thresholds(
                    args.min_hitlen, args.min_score, args.control_summary,
                    target_pct=args.auto_target_pct, target_fdr_pct=args.auto_target_fdr_pct,
                    default_min_hitlen=0, default_min_score=0,
                )
                import os
                panel_files = [Path(r) / f for r, _, fs in os.walk(args.panel, followlinks=True) for f in fs]
                ctrl_ins = [Path(args.control_summary), Path(cal_ptx["control_summary_tsv"])] if cal_ptx else (
                    [Path(args.control_summary)] if args.control_summary else []
                )
                ins = [*panel_files, Path(args.classified), Path(args.nodes), Path(args.names), *ctrl_ins]
                outdir = _guard(stack, "panel-taxonomy", args.outdir, ins)
                setup_logging(outdir / "panel-taxonomy.log")
                if cal_ptx is not None:
                    control.log_calibration(cal_ptx)
                out = ptx.build(args.panel, args.classified, args.nodes, args.names, outdir, eff_ptx_score,
                                eff_ptx_hitlen, args.min_support, args.min_classified, min_cover=args.min_cover,
                                window_bp=args.window_bp, window_step=args.window_step)
                print(open(out).read())
                print(f"panel taxonomy: {out}")
        elif args.cmd == "seal-refs":
            from . import refs
            versions = dict(v.split("=", 1) for v in args.versions if "=" in v)
            _guard(stack, "seal-refs", args.refs_dir, [])
            vt = refs.seal_refs(Path(args.refs_dir), versions)
            print(open(vt).read())
        elif args.cmd == "verify-taxon":
            from . import verify_taxon
            targets = verify_taxon.parse_named_refs(args.target, "--target")
            competitors = verify_taxon.parse_named_refs(args.competitor, "--competitor")
            vt_inputs = [Path(q) for q in args.query] + [Path(p) for _, p in [*targets, *competitors]]
            ins = [*_inputs(args), *vt_inputs]
            preflight("verify-taxon", ins, owned_dirs=[Path(args.outdir)])
            manifest.verify_consumed(vt_inputs, what="verify-taxon inputs")
            outdir = _guard(stack, "verify-taxon", args.outdir, ins)
            setup_logging(outdir / "verify-taxon.log")
            out = verify_taxon.run_verify_taxon(
                args.query, targets, competitors, outdir,
                min_identity=args.min_identity, min_cover=args.min_cover,
                min_aligned_bp=args.min_aligned_bp, min_bitscore_diff=args.min_bitscore_diff,
                evalue=args.evalue, task=args.task, threads=args.threads,
                max_target_seqs=args.max_target_seqs,
            )
            print(open(out).read())
            print(f"competitive verification: {out}")
        elif args.cmd == "run":
            from . import control
            from .pipeline import run
            cfg = _cfg(args)
            samples = _samples(args)
            run_extra = [cfg.get("references", {})]
            if isinstance(cfg.get("min_hitlen"), str) and cfg["min_hitlen"].strip().lower() == "auto":
                raw_user = (yaml.safe_load(Path(args.config).read_text()) or {}) if args.config else {}
                fixed_sc = (
                    args.min_score
                    if args.min_score is not None
                    else (raw_user.get("min_score") if isinstance(raw_user, dict) and "min_score" in raw_user else None)
                )
                cs_src = args.control_summary or cfg.get("control_summary")
                eff_hl, eff_sc, cal_run = control.resolve_cli_thresholds(
                    "auto", fixed_sc, cs_src,
                    target_pct=args.auto_target_pct,
                    target_fdr_pct=args.auto_target_fdr_pct,
                )
                cfg["min_hitlen"] = eff_hl
                cfg["min_score"] = eff_sc
                cfg["threshold_calibration"] = cal_run
                if cal_run is not None:
                    run_extra.append(cal_run["control_summary_tsv"])
            _guard(stack, "run", cfg["outdir"], _inputs(args, samples, run_extra))
            rep = run(cfg, samples)
            print(f"report: {rep}")
        # strain-evidence, da-robustness and da-resolutions check and lock their output folder themselves
        elif args.cmd == "strain-evidence":
            from . import strains
            return strains.main(args)
        elif args.cmd == "em-uncertainty":
            from . import uncertainty
            outdir = _guard(stack, "em-uncertainty", args.outdir, _inputs(args))
            setup_logging(outdir / "em-uncertainty.log")
            uncertainty.main(args)
            print(f"em-uncertainty: {outdir}")
        elif args.cmd == "taxa-uncertainty":
            from . import taxa_uncertainty
            outdir = _guard(stack, "taxa-uncertainty", args.outdir, _inputs(args))
            setup_logging(outdir / "taxa-uncertainty.log")
            taxa_uncertainty.main(args)
            print(f"taxa-uncertainty: {outdir}")
        elif args.cmd == "da-robustness":
            from . import robustness
            return robustness.main_robustness(args)
        elif args.cmd == "da-resolutions":
            from . import robustness
            return robustness.main_resolutions(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
