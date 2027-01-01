#!/usr/bin/env bash
#SBATCH --job-name=em_vs_um_bench
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#
# Slurm head-to-head benchmark:
#   EasyMetagenome (KneadData -> Kraken2+Bracken / MetaPhlAn 4 -> MEGAHIT)
#   vs. unclassified_meta (5-stage full-pipeline + optional centrifuger-quant comparison)
#
# Required environment variables (override on sbatch --export=ALL,...):
#   CODE_DIR          Path to clean committed code copy; must hold a non-empty COMMIT file
#                     and no deployment lock (.sync_code_copy.lock)
#   SAMPLESHEET       TSV: sample, r1, [r2]
#   OUTDIR            Output root directory
#   MODE              dna | rna (default: dna)
#   DOMAIN            plant | human | animal | environment (default: plant)
#   THREADS           Worker threads (default: ${SLURM_CPUS_PER_TASK:-16})
#   KRAKEN2_DB        Kraken2 DB path (with Bracken kmer_distrib if Bracken enabled)
#   CENTRIFUGER_DB    Centrifuger DB prefix
#   CENTRIFUGER_TAX   Directory with nodes.dmp and names.dmp
#   REFS_DIR          unclassified_meta download-refs directory
# Optional:
#   HOST_FA           Host genome FASTA (omit for --domain environment)
#   HOST_BT2_INDEX    Prebuilt Bowtie2 host index prefix for KneadData / Stage 1 DNA
#   HOST_STAR_DIR     Prebuilt STAR genomeDir for Stage 1 RNA
#   RRNA_FA           rRNA FASTA for Stage 1 RNA
#   KNEADDATA_DB      KneadData Bowtie2 host DB directory
#   METAPHLAN_DB      MetaPhlAn 4 Bowtie2 database directory
#   METAPHLAN_INDEX   MetaPhlAn 4 index name (e.g. mpa_vJun23_CHOCOPhlAnSGB_202403)
#   BRACKEN_READ_LEN  Read length for Bracken (default: 150)
#   METADATA_TSV      Sample metadata TSV for Stage 5 DA & robustness
#   GROUP_COL         Metadata group column (default: group)
#   FORMULA           DA fixed-effects formula (optional)
#   REF_LEVEL         Reference group level (optional)
#   UNIT_COL          Biological unit column for LOO (optional)
#   TRUTH_TSV         Optional ground-truth truth.tsv for scoring metrics
#   RANK              Target rank for comparison: S | G (default: S)
#   PANEL_MIN_COVER   Minimum contig hit coverage for panel-taxonomy collapse (default: 0.25)

set -euo pipefail

THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-16}}"
MODE="${MODE:-dna}"
DOMAIN="${DOMAIN:-plant}"
RANK="${RANK:-S}"
BRACKEN_READ_LEN="${BRACKEN_READ_LEN:-150}"
GROUP_COL="${GROUP_COL:-group}"

: "${CODE_DIR:?Set CODE_DIR to synced unclassified_meta checkout/copy}"
: "${SAMPLESHEET:?Set SAMPLESHEET (TSV: sample, r1, [r2])}"
: "${OUTDIR:?Set OUTDIR}"

if [[ -z "${ENV_ROOT:-}" ]]; then
    for cand in "${MAMBA_ROOT_PREFIX:-}/envs" "$HOME/micromamba/envs" "$HOME/conda/envs"; do
        if [[ -n "$cand" && -d "$cand/unclassified_meta" ]]; then
            ENV_ROOT="$cand"
            break
        fi
    done
fi
if [[ -z "${UM_BIN:-}" && ! -d "${ENV_ROOT:-}/unclassified_meta" ]]; then
    echo "ERROR: no unclassified_meta environment found; set ENV_ROOT or UM_BIN" >&2
    exit 1
fi
UM_BIN="${UM_BIN:-$ENV_ROOT/unclassified_meta/bin}"
UM_RSCRIPT="${UNCLASSIFIED_META_RSCRIPT:-${ENV_ROOT:-}/unclassified_meta_r/bin/Rscript}"
EASY_BIN="${EASY_BIN:-$UM_BIN}"

export PATH="$UM_BIN:$EASY_BIN:$PATH"
export PYTHONPATH="$CODE_DIR/src:$CODE_DIR"
export UNCLASSIFIED_META_RSCRIPT="$UM_RSCRIPT"

# The code copy must be sealed (COMMIT written last) and not mid-deployment.
if [[ ! -s "$CODE_DIR/COMMIT" || -e "$CODE_DIR/.sync_code_copy.lock" ]]; then
    echo "ERROR: $CODE_DIR is not a sealed code copy (empty/missing COMMIT or .sync_code_copy.lock present)" >&2
    exit 1
fi

# A configured database whose tool is missing must fail, not silently drop that method.
need_tool() {
    command -v "$1" >/dev/null 2>&1 || { echo "ERROR: $2 is set but '$1' is not on PATH" >&2; exit 1; }
}
if [[ -n "${KNEADDATA_DB:-}" ]]; then need_tool kneaddata KNEADDATA_DB; fi
if [[ -n "${KRAKEN2_DB:-}" ]]; then
    need_tool kraken2 KRAKEN2_DB
    if [[ -f "$KRAKEN2_DB/database${BRACKEN_READ_LEN}mers.kmer_distrib" ]]; then need_tool bracken KRAKEN2_DB; fi
fi
if [[ -n "${METAPHLAN_DB:-}" ]]; then
    need_tool metaphlan METAPHLAN_DB
    need_tool merge_metaphlan_tables.py METAPHLAN_DB
fi

mkdir -p "$OUTDIR" "$OUTDIR/logs" "$OUTDIR/easy_metagenome" "$OUTDIR/unclassified_meta" "$OUTDIR/timings"
cp "$CODE_DIR/COMMIT" "$OUTDIR/COMMIT"

run_timed() {
    local tag="$1"
    shift
    local tlog="$OUTDIR/timings/${tag}.time.txt"
    echo "[$(date -Is)] RUN [$tag]: $*" >&2
    if [[ -x /usr/bin/time ]]; then
        /usr/bin/time -v -o "$tlog" "$@"
    else
        "$@"
    fi
}

# ── 0. Shared Stage 1 Preprocess (clean FASTQ shared across pipelines) ───────
# Keep shared preprocessing OUTSIDE both EasyMetagenome's output tree and
# unclassified_meta's full-pipeline output tree (${FULL_OUT}) so CLI preflight
# enforces strict input/output non-overlap.
UM_DIR="$OUTDIR/unclassified_meta"
FULL_OUT="$UM_DIR/full_run"
SHARED_PRE_ROOT="$OUTDIR/shared_preprocess"
SHARED_PRE_DIR="$SHARED_PRE_ROOT/01_preprocess"
SHARED_CLEAN_SHEET="$SHARED_PRE_DIR/samplesheet.clean.tsv"
HOST_INDEX_RESOLVED="${HOST_BT2_INDEX:-${HOST_STAR_DIR:-${HOST_FA:-}}}"
export UM_DIR FULL_OUT SHARED_PRE_DIR SHARED_CLEAN_SHEET HOST_INDEX_RESOLVED OUTDIR MODE DOMAIN THREADS RANK GROUP_COL UM_RSCRIPT

pre_cmd=(
    python -m unclassified_meta.cli preprocess
    --mode "$MODE" --domain "$DOMAIN"
    --samples "$SAMPLESHEET"
    -t "$THREADS" -o "$SHARED_PRE_DIR"
)
[[ -n "$HOST_INDEX_RESOLVED" ]] && pre_cmd+=(--host-index "$HOST_INDEX_RESOLVED")
[[ -n "${RRNA_FA:-}" ]] && pre_cmd+=(--rrna "$RRNA_FA")
run_timed "shared_preprocess" "${pre_cmd[@]}"

# ── 1. EasyMetagenome Workflow ──────────────────────────────────────────────
EASY_DIR="$OUTDIR/easy_metagenome"
mkdir -p "$EASY_DIR/kneaddata" "$EASY_DIR/kraken2" "$EASY_DIR/bracken" "$EASY_DIR/metaphlan4" "$EASY_DIR/megahit"

CLEAN_R1_LIST=()
CLEAN_R2_LIST=()
BRACKEN_FILES=()
SAMPLE_NAMES=()

# Default: compare external tools on the exact same cleaned FASTQ as unclassified-meta.
# Optional end-to-end KneadData track runs only when KNEADDATA_DB is explicitly set.
USE_KNEADDATA=false
EASY_INPUT_SHEET="$SHARED_CLEAN_SHEET"
if [[ -n "${KNEADDATA_DB:-}" ]] && command -v kneaddata >/dev/null 2>&1; then
    USE_KNEADDATA=true
    EASY_INPUT_SHEET="$SAMPLESHEET"
fi

while IFS=$'\t' read -r sample r1 r2 _rest; do
    [[ "$sample" == "sample" || -z "$sample" ]] && continue
    paired=true
    if [[ -z "${r2:-}" || "$r2" == "." || "$r2" == "-" ]]; then
        paired=false
    fi

    # 1a. Optional KneadData track (when KNEADDATA_DB is explicitly provided) or shared Stage 1 cleaned FASTQ
    if $USE_KNEADDATA; then
        kd_out="$EASY_DIR/kneaddata/$sample"
        mkdir -p "$kd_out"
        if $paired; then
            run_timed "easy_kneaddata_${sample}" \
                kneaddata --input1 "$r1" --input2 "$r2" \
                -db "$KNEADDATA_DB" -o "$kd_out" --output-prefix "$sample" \
                -t "$THREADS" --trimmomatic-options "SLIDINGWINDOW:4:20 MINLEN:50"
            c1="$kd_out/${sample}_paired_1.fastq"
            c2="$kd_out/${sample}_paired_2.fastq"
            [[ -f "${c1}.gz" ]] && c1="${c1}.gz"
            [[ -f "${c2}.gz" ]] && c2="${c2}.gz"
            CLEAN_R1_LIST+=("$c1")
            CLEAN_R2_LIST+=("$c2")
        else
            run_timed "easy_kneaddata_${sample}" \
                kneaddata --unpaired "$r1" -db "$KNEADDATA_DB" -o "$kd_out" --output-prefix "$sample" -t "$THREADS"
            c1="$kd_out/${sample}.fastq"
            [[ -f "${c1}.gz" ]] && c1="${c1}.gz"
            CLEAN_R1_LIST+=("$c1")
        fi
    else
        c1="$r1"
        c2="${r2:-}"
        CLEAN_R1_LIST+=("$c1")
        $paired && CLEAN_R2_LIST+=("$c2")
    fi

    # 1b. Kraken2 + Bracken
    if [[ -n "${KRAKEN2_DB:-}" ]] && command -v kraken2 >/dev/null 2>&1; then
        k_out="$EASY_DIR/kraken2/${sample}.kraken2"
        k_rep="$EASY_DIR/kraken2/${sample}.kreport"
        if $paired; then
            run_timed "easy_kraken2_${sample}" \
                kraken2 --db "$KRAKEN2_DB" --threads "$THREADS" --paired \
                --output "$k_out" --report "$k_rep" "$c1" "${c2:-$r2}"
        else
            run_timed "easy_kraken2_${sample}" \
                kraken2 --db "$KRAKEN2_DB" --threads "$THREADS" \
                --output "$k_out" --report "$k_rep" "$c1"
        fi

        if command -v bracken >/dev/null 2>&1 && [[ -f "$KRAKEN2_DB/database${BRACKEN_READ_LEN}mers.kmer_distrib" ]]; then
            b_out="$EASY_DIR/bracken/${sample}.${RANK}.bracken"
            run_timed "easy_bracken_${sample}" \
                bracken -d "$KRAKEN2_DB" -i "$k_rep" -o "$b_out" -r "$BRACKEN_READ_LEN" -l "$RANK"
            BRACKEN_FILES+=("$b_out")
            SAMPLE_NAMES+=("$sample")
        fi
    fi

    # 1c. MetaPhlAn 4 (optional when METAPHLAN_DB is configured)
    if [[ -n "${METAPHLAN_DB:-}" ]] && command -v metaphlan >/dev/null 2>&1; then
        mpa_out="$EASY_DIR/metaphlan4/${sample}_profile.txt"  # merge_metaphlan_tables.py strips '_profile' -> column "$sample"
        mpa_bt2="$EASY_DIR/metaphlan4/${sample}.bowtie2.bz2"
        mpa_cmd=(metaphlan)
        if $paired; then
            mpa_cmd+=("${c1},${c2:-$r2}")
        else
            mpa_cmd+=("$c1")
        fi
        mpa_cmd+=(--input_type fastq --bowtie2db "$METAPHLAN_DB" --bowtie2out "$mpa_bt2"
                  --nproc "$THREADS" --unclassified_estimation -o "$mpa_out")
        [[ -n "${METAPHLAN_INDEX:-}" ]] && mpa_cmd+=(--index "$METAPHLAN_INDEX")
        run_timed "easy_metaphlan4_${sample}" "${mpa_cmd[@]}"
    fi
done < "$EASY_INPUT_SHEET"

if command -v kneaddata_read_count_table >/dev/null 2>&1 && $USE_KNEADDATA; then
    kneaddata_read_count_table --input "$EASY_DIR/kneaddata" --output "$EASY_DIR/kneaddata_read_count_table.tsv"
fi
if command -v combine_bracken_outputs.py >/dev/null 2>&1 && [[ ${#BRACKEN_FILES[@]} -gt 0 ]]; then
    combine_bracken_outputs.py \
        --files "${BRACKEN_FILES[@]}" \
        --names "$(IFS=,; echo "${SAMPLE_NAMES[*]}")" \
        -o "$EASY_DIR/bracken/combined_${RANK}.tsv"
fi
if command -v merge_metaphlan_tables.py >/dev/null 2>&1 && compgen -G "$EASY_DIR/metaphlan4/*_profile.txt" >/dev/null; then
    merge_metaphlan_tables.py "$EASY_DIR"/metaphlan4/*_profile.txt > "$EASY_DIR/metaphlan4/merged_abundance_table.tsv"
fi

# 1d. MEGAHIT pooled clean-read assembly (EasyMetagenome assembly step)
if command -v megahit >/dev/null 2>&1 && [[ ${#CLEAN_R1_LIST[@]} -gt 0 ]]; then
    r1_csv=$(IFS=,; echo "${CLEAN_R1_LIST[*]}")
    if [[ ${#CLEAN_R2_LIST[@]} -gt 0 ]]; then
        r2_csv=$(IFS=,; echo "${CLEAN_R2_LIST[*]}")
        run_timed "easy_megahit" megahit -1 "$r1_csv" -2 "$r2_csv" -t "$THREADS" -o "$EASY_DIR/megahit/pooled"
    else
        run_timed "easy_megahit" megahit -r "$r1_csv" -t "$THREADS" -o "$EASY_DIR/megahit/pooled"
    fi
fi

# ── 2. unclassified_meta Stages 2–5 on Shared Cleaned FASTQ ─────────────────
if [[ -n "${CENTRIFUGER_DB:-}" ]]; then
    UM_CFG="$UM_DIR/bench_config.yaml"
    export UM_CFG
    python - <<'PY'
import os
import yaml
from pathlib import Path

mode = os.environ["MODE"]
cfr_tax = os.environ.get("CENTRIFUGER_TAX", "")
host_fa = os.environ.get("HOST_FA", "")
meta_tsv = os.environ.get("METADATA_TSV", "")

cfg = {
    "mode": mode,
    "domain": os.environ["DOMAIN"],
    "outdir": os.environ["FULL_OUT"],
    "threads": int(os.environ["THREADS"]),
    "memory_gb": 56,
    "from_stage": "classify",
    "to_stage": "stats" if meta_tsv else "panel",
    "preprocess": {
        "host_index": os.environ.get("HOST_INDEX_RESOLVED") or None,
        "rrna": os.environ.get("RRNA_FA") or None,
    },
    "classify": {
        "centrifuger_db": os.environ.get("CENTRIFUGER_DB") or None,
        "nodes": f"{cfr_tax}/nodes.dmp" if cfr_tax else None,
        "names": f"{cfr_tax}/names.dmp" if cfr_tax else None,
        "taxonomy_name": "core_db",
        "max_assignments": 5,
        "hitk_factor": 40,
        "min_score": 0,
        "min_hitlen": 25,
    },
    "assemble": {
        "subsample": "all" if mode == "dna" else 1000000,
        "references": {
            "refs_dir": os.environ.get("REFS_DIR") or None,
            "host": [{"name": "host", "fasta": host_fa}] if host_fa else [],
        },
    },
    "panel": {
        "categories": "virus,bacteria,archaea,fungi,protozoa,unclassified",
        "ranks": [os.environ["RANK"]],
        "imputations": 10,
        "run_panel_taxonomy": True,
        "panel_taxonomy_min_cover": float(os.environ.get("PANEL_MIN_COVER", "0.25")),
    },
    "stats": {
        "metadata": meta_tsv or None,
        "group": os.environ["GROUP_COL"],
        "formula": os.environ.get("FORMULA") or None,
        "reference_level": os.environ.get("REF_LEVEL") or None,
        "unit": os.environ.get("UNIT_COL") or None,
        "rscript": os.environ["UM_RSCRIPT"],
    },
}
Path(os.environ["UM_CFG"]).write_text(yaml.safe_dump(cfg, sort_keys=False))
PY

    run_timed "unclassified_meta_full" \
        python -m unclassified_meta.cli full-pipeline -c "$UM_CFG" \
        --from-stage classify --samples "$SHARED_CLEAN_SHEET" -o "$FULL_OUT"
fi

# Optional centrifuger-quant comparison on Stage 2 per-read reports
if command -v centrifuger-quant >/dev/null 2>&1 && [[ -n "${CENTRIFUGER_DB:-}" ]]; then
    mkdir -p "$OUTDIR/centrifuger_quant"
    for cfr_file in "$FULL_OUT/02_classify/reports/"*.cfr.tsv; do
        [[ -e "$cfr_file" ]] || continue
        s=$(basename "$cfr_file" .cfr.tsv)
        run_timed "centrifuger_quant_${s}" \
            centrifuger-quant -x "$CENTRIFUGER_DB" -c "$cfr_file" --min-score 0 --min-length 25 \
            > "$OUTDIR/centrifuger_quant/${s}.quant.tsv"
    done
fi

# ── 3. Unified Scoring & Visualization ──────────────────────────────────────
SCORE_DIR="$OUTDIR/comparison_results"
mkdir -p "$SCORE_DIR"

python - <<'PY'
import os
from pathlib import Path
import pandas as pd
from benchmarks.metagenomics_eval import adapters, plot_benchmark, score_benchmark

out = Path(os.environ["OUTDIR"])
easy = out / "easy_metagenome"
um = Path(os.environ["FULL_OUT"])
shared_pre = Path(os.environ["SHARED_PRE_DIR"])
score_dir = out / "comparison_results"
rank = os.environ["RANK"]

truth_path = os.environ.get("TRUTH_TSV", "")
truth_ctx = adapters.load_truth_context(truth_path) if truth_path else None

profiles = []
k2_reps = {p.stem: p for p in sorted((easy / "kraken2").glob("*.kreport"))}
if k2_reps:
    profiles.append(adapters.parse_kraken2_reports(k2_reps, rank=rank, truth_ctx=truth_ctx, method_name="EasyMetagenome_Kraken2"))

brk_comb = easy / "bracken" / f"combined_{rank}.tsv"
if brk_comb.exists():
    profiles.append(adapters.parse_bracken(brk_comb, rank=rank, truth_ctx=truth_ctx, method_name="EasyMetagenome_Bracken"))
elif list((easy / "bracken").glob(f"*.{rank}.bracken")):
    brk_files = {p.name.split(f".{rank}.bracken")[0]: p for p in sorted((easy / "bracken").glob(f"*.{rank}.bracken"))}
    profiles.append(adapters.parse_bracken(brk_files, rank=rank, truth_ctx=truth_ctx, method_name="EasyMetagenome_Bracken"))

mpa_merged = easy / "metaphlan4" / "merged_abundance_table.tsv"
if mpa_merged.exists():
    profiles.append(adapters.parse_metaphlan4(mpa_merged, rank=rank, truth_ctx=truth_ctx, method_name="EasyMetagenome_MetaPhlAn4"))

cfr_q = {p.name.removesuffix(".quant.tsv"): p for p in sorted((out / "centrifuger_quant").glob("*.quant.tsv"))}
if cfr_q:
    profiles.append(adapters.parse_centrifuger_quant(cfr_q, rank=rank, output_format=0, truth_ctx=truth_ctx, method_name="Centrifuger_quant"))

if (um / f"04_taxa_{rank}_lca" / "counts.tsv").exists():
    profiles.append(adapters.parse_unclassified_meta(um / f"04_taxa_{rank}_lca", rank=rank, truth_ctx=truth_ctx, method_name="unclassified_meta_LCA"))
if (um / f"04_taxa_{rank}_em" / "merged" / "counts.tsv").exists():
    profiles.append(
        adapters.parse_unclassified_meta(
            um,
            rank=rank,
            preprocess_dir=shared_pre if shared_pre.is_dir() else None,
            truth_ctx=truth_ctx,
            method_name="unclassified_meta_full",
        )
    )

# Summarize /usr/bin/time timings
time_rows = []
for tf in sorted((out / "timings").glob("*.time.txt")):
    txt = tf.read_text()
    time_rows.append({
        "tag": tf.name.removesuffix(".time.txt"),
        "cpu_s": score_benchmark._parse_time_cpu(txt),
        "peak_rss_mb": round(score_benchmark._parse_time_kb(txt) / 1024.0, 3),
    })
if time_rows:
    pd.DataFrame(time_rows).to_csv(score_dir / "timings_summary.tsv", sep="\t", index=False)

if (easy / "kneaddata_read_count_table.tsv").exists():
    adapters.parse_kneaddata_qc(easy / "kneaddata_read_count_table.tsv").to_csv(
        score_dir / "easy_kneaddata_qc.tsv", sep="\t", index=False
    )
if (easy / "megahit" / "pooled" / "final.contigs.fa").exists():
    adapters.parse_megahit_stats(easy / "megahit" / "pooled" / "final.contigs.fa").to_csv(
        score_dir / "easy_megahit_stats.tsv", sep="\t", index=False
    )
if (um / "03_run" / "contigs" / "contigs.fa").exists():
    adapters.parse_megahit_stats(um / "03_run" / "contigs" / "contigs.fa").to_csv(
        score_dir / "um_contigs_stats.tsv", sep="\t", index=False
    )

if truth_ctx is not None and profiles:
    score_benchmark.score_multiple(profiles, truth_ctx, outdir=score_dir)
    plot_benchmark.generate_all_plots(score_dir)
    print((score_dir / "benchmark_report.md").read_text())
else:
    print(f"Saved {len(profiles)} standardized profiles and QC/resource summaries to {score_dir}")
PY
