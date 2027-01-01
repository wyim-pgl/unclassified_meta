#!/usr/bin/env bash
set -euo pipefail

# Clean third-party reproducibility runner for unclassified_meta (`full-pipeline`)
# across all four omics domains (plant, human, animal, environment), plus optional
# paired EasyMetagenome (Bai et al., 2025, iMeta) comparison command.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

DOMAIN=""
MODE=""
CONFIG=""
SAMPLES=""
METADATA=""
OUTDIR=""
HOST_INDEX=""
HOST_FASTA=""
CORE_DB=""
NODES=""
NAMES=""
REFS_DIR=""
GROUP=""
REFERENCE_LEVEL=""
UNIT=""
FORMULA=""
RAND_FORMULA=""
LANE=""
RANKS="G,S"
THREADS=8
MEMORY=32
EASYMETA_DIR=""
RUN_EASYMETA=0
DRY_RUN=0

usage() {
  cat <<'EOF'
Usage:
  run_domain_repro.sh --domain <plant|human|animal|environment> \
    --samples <samples.tsv> --metadata <metadata.tsv> --group <col> \
    --core-db <cfr_prefix> --nodes <nodes.dmp> --names <names.dmp> \
    --outdir <dir> [options]

Required:
  --domain           plant | human | animal | environment
  --samples          Sample sheet TSV (sample, r1, [r2])
  --metadata         Metadata TSV (sample, group, covariates, optional unit/lane)
  --group            Metadata contrast column
  --core-db          Centrifuger core index prefix (fixed DB snapshot)
  --nodes            Taxonomy nodes.dmp matching --core-db
  --names            Taxonomy names.dmp matching --core-db
  --outdir           Output root directory

Domain & reference options:
  --mode             dna | rna (defaults to domain template: rna for plant, dna for others)
  --config           Override YAML template (default: configs/domains/<domain>.yaml)
  --host-index       Bowtie2 prefix/FASTA (dna) or STAR genomeDir/FASTA (rna);
                     required for plant|human|animal, optional for environment
  --host-fasta       Optional explicit host FASTA for Stage 3/4 decoys (name=fasta or path)
  --refs-dir         Sealed download-refs folder (viral/rrna/protein/viroid)
  --ranks            Comma-separated taxonomic ranks (default: G,S)

Statistical design options:
  --reference-level  Pinned baseline group level
  --unit             Biological unit column for unit_level.tsv and LOO (e.g. plant, subject_id)
  --formula          Fixed-effects formula (e.g. "condition + plant")
  --rand-formula     Random-effects term (e.g. "(1|plant)")
  --lane             Sequencing lane column for bleed-floor estimation

Execution & EasyMetagenome comparison:
  -t, --threads      Threads (default: 8)
  --memory           Assembler memory in GB (default: 32)
  --easymetagenome-dir  Path to cloned YongxinLiu/EasyMetagenome checkout
  --run-easymetagenome  Unsupported: this runner prints guidance for a separate DNA comparison
  --dry-run          Print resolved commands and exit 0 without running
  -h, --help         Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --domain) DOMAIN="$2"; shift 2 ;;
    --mode) MODE="$2"; shift 2 ;;
    --config) CONFIG="$2"; shift 2 ;;
    --samples) SAMPLES="$2"; shift 2 ;;
    --metadata) METADATA="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --host-index) HOST_INDEX="$2"; shift 2 ;;
    --host-fasta) HOST_FASTA="$2"; shift 2 ;;
    --core-db) CORE_DB="$2"; shift 2 ;;
    --nodes) NODES="$2"; shift 2 ;;
    --names) NAMES="$2"; shift 2 ;;
    --refs-dir) REFS_DIR="$2"; shift 2 ;;
    --group) GROUP="$2"; shift 2 ;;
    --reference-level) REFERENCE_LEVEL="$2"; shift 2 ;;
    --unit) UNIT="$2"; shift 2 ;;
    --formula) FORMULA="$2"; shift 2 ;;
    --rand-formula) RAND_FORMULA="$2"; shift 2 ;;
    --lane) LANE="$2"; shift 2 ;;
    --ranks) RANKS="$2"; shift 2 ;;
    -t|--threads) THREADS="$2"; shift 2 ;;
    --memory) MEMORY="$2"; shift 2 ;;
    --easymetagenome-dir) EASYMETA_DIR="$2"; shift 2 ;;
    --run-easymetagenome) RUN_EASYMETA=1; shift ;;
    --dry-run) DRY_RUN=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

for req_name in DOMAIN SAMPLES METADATA GROUP CORE_DB NODES NAMES OUTDIR; do
  if [[ -z "${!req_name}" ]]; then
    echo "ERROR: missing required option for ${req_name}" >&2
    usage >&2
    exit 2
  fi
done

case "${DOMAIN}" in
  plant|human|animal|environment) ;;
  *) echo "ERROR: --domain must be plant|human|animal|environment, got '${DOMAIN}'" >&2; exit 2 ;;
esac

if [[ -z "${CONFIG}" ]]; then
  CONFIG="${REPO_ROOT}/configs/domains/${DOMAIN}.yaml"
fi

if [[ "${DOMAIN}" != "environment" && -z "${HOST_INDEX}" ]]; then
  echo "ERROR: --host-index is required for domain '${DOMAIN}' (host-free runs use --domain environment)" >&2
  exit 2
fi

if [[ -z "${MODE}" ]]; then
  if [[ "${DOMAIN}" == "plant" ]]; then
    MODE="rna"
  else
    MODE="dna"
  fi
fi

if [[ "${RUN_EASYMETA}" -eq 1 ]]; then
  echo "ERROR: EasyMetagenome execution is not implemented by this runner. Follow the paired DNA comparison instructions in benchmarks/domain_repro/README.md." >&2
  exit 2
fi

# Build runtime YAML override when optional keys (refs_dir / host_fasta / rand_formula) are given
RESOLVED_CONFIG="${CONFIG}"
OVERRIDE_YAML=""
cleanup_override_yaml() {
  if [[ -n "${OVERRIDE_YAML:-}" && "${DRY_RUN}" -eq 0 ]]; then
    rm -f -- "${OVERRIDE_YAML}"
  fi
}
trap cleanup_override_yaml EXIT

if [[ -n "${REFS_DIR}" || -n "${HOST_FASTA}" || -n "${RAND_FORMULA}" ]]; then
  TMP_BASE="${TMPDIR:-/tmp}"
  [[ "${TMP_BASE}" != "/" ]] && TMP_BASE="${TMP_BASE%/}"
  if [[ "${DRY_RUN}" -eq 0 ]]; then
    OVERRIDE_YAML="$(mktemp "${TMP_BASE}/domain_repro_config.XXXXXX.yaml")"
    PYTHONPATH="${REPO_ROOT}/src:${PYTHONPATH:-}" python3 - "${CONFIG}" "${OVERRIDE_YAML}" "${REFS_DIR}" "${HOST_FASTA}" "${RAND_FORMULA}" <<'PYTHON'
import sys
import yaml
from pathlib import Path
from unclassified_meta import full_pipeline

config, destination, refs_dir, host_fasta, rand_formula = sys.argv[1:]
cfg = full_pipeline.load_full_config(config)
if refs_dir:
    cfg["assemble"]["references"]["refs_dir"] = refs_dir
if host_fasta:
    if "=" in host_fasta:
        hname, hpath = host_fasta.split("=", 1)
    else:
        hname, hpath = Path(host_fasta).stem, host_fasta
    cfg["assemble"]["references"]["host"] = [{"name": hname, "fasta": hpath}]
if rand_formula:
    cfg["stats"]["rand_formula"] = rand_formula
Path(destination).write_text(yaml.safe_dump(cfg, sort_keys=False))
PYTHON
  else
    OVERRIDE_YAML="${TMP_BASE}/domain_repro_config.dryrun.yaml"
  fi
  RESOLVED_CONFIG="${OVERRIDE_YAML}"
fi

FP_CMD=(
  unclassified-meta full-pipeline
  -c "${RESOLVED_CONFIG}"
  --domain "${DOMAIN}"
  --mode "${MODE}"
  --samples "${SAMPLES}"
  --core-centrifuger-db "${CORE_DB}"
  --nodes "${NODES}"
  --names "${NAMES}"
  --ranks "${RANKS}"
  --metadata "${METADATA}"
  --group "${GROUP}"
  --threads "${THREADS}"
  --memory "${MEMORY}"
  -o "${OUTDIR}"
)

if [[ -n "${HOST_INDEX}" ]]; then
  FP_CMD+=(--host-index "${HOST_INDEX}")
fi
if [[ -n "${REFERENCE_LEVEL}" ]]; then
  FP_CMD+=(--reference-level "${REFERENCE_LEVEL}")
fi
if [[ -n "${UNIT}" ]]; then
  FP_CMD+=(--unit "${UNIT}")
fi
if [[ -n "${FORMULA}" ]]; then
  FP_CMD+=(--formula "${FORMULA}")
fi
if [[ -n "${LANE}" ]]; then
  FP_CMD+=(--lane "${LANE}")
fi
if [[ -n "${UNCLASSIFIED_META_RSCRIPT:-}" ]]; then
  FP_CMD+=(--rscript "${UNCLASSIFIED_META_RSCRIPT}")
fi

AUDIT_CMD=(
  python3 "${SCRIPT_DIR}/repro_audit.py"
  "${OUTDIR}"
  -o "${OUTDIR}/repro_audit"
)

echo "[domain_repro] Repo root: ${REPO_ROOT}"
echo "[domain_repro] Domain=${DOMAIN} Mode=${MODE} Ranks=${RANKS}"
echo "[domain_repro] Full pipeline command:"
printf '  %q' "${FP_CMD[@]}"
echo
echo "[domain_repro] Reproducibility audit command:"
printf '  %q' "${AUDIT_CMD[@]}"
echo
echo "[domain_repro] Paired EasyMetagenome comparison guide (DNA head-to-head):"
if [[ "${MODE}" == "dna" ]]; then
  echo "  # Reference: https://github.com/YongxinLiu/EasyMetagenome (Bai et al., 2025, iMeta)"
  echo "  # KneadData host depletion (${HOST_INDEX:-host-free}) -> Kraken2+Bracken / MetaPhlAn4 -> MEGAHIT -> R DA (${GROUP})"
  echo "  # Reference workflow: ${EASYMETA_DIR:-/path/to/EasyMetagenome}/1Pipeline.sh"
else
  echo "  # Note: mode=${MODE} (RNA metatranscriptomics); EasyMetagenome targets DNA shotgun metagenomics."
  echo "  # Compare against DNA shotgun benchmarks in public_datasets.tsv or KneadData+Kraken2 on RNA-filtered reads."
fi

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "[domain_repro] --dry-run complete (no commands executed)."
  exit 0
fi

export PYTHONPATH="${REPO_ROOT}/src:${PYTHONPATH:-}"
echo "[domain_repro] Recording git commit and environment snapshot..."
mkdir -p "${OUTDIR}"
{
  echo "timestamp_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  # A synced code copy records its commit in COMMIT; a checkout reports dirty state instead of a bare HEAD.
  if [[ -s "${REPO_ROOT}/COMMIT" ]]; then
    echo "git_commit=$(head -n1 "${REPO_ROOT}/COMMIT")"
  else
    echo "git_commit=$(git -C "${REPO_ROOT}" describe --always --dirty 2>/dev/null || echo unknown)"
  fi
  echo "domain=${DOMAIN}"
  echo "mode=${MODE}"
  echo "core_db=${CORE_DB}"
} > "${OUTDIR}/repro_invocation.env"

"${FP_CMD[@]}"
"${AUDIT_CMD[@]}"
