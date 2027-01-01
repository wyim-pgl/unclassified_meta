#!/usr/bin/env bash
#SBATCH --job-name=sim_sz
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=1-100%25
#SBATCH --output=logs/sim_%A_%a.out
#SBATCH --error=logs/sim_%A_%a.err

# Full 100-replicate structural-zero & low-depth simulation suite on Slurm.
# No --time limit is hardcoded here; configure wall limits on your cluster or sbatch CLI.
#
# Usage:
#   mkdir -p logs
#   sbatch benchmarks/sim_structural_zero/submit_full_sim.sbatch
#
# After all array tasks finish, aggregate and plot:
#   E=/path/to/micromamba/envs
#   PYTHONPATH=src PATH=$E/unclassified_meta/bin:$PATH UNCLASSIFIED_META_RSCRIPT=$E/unclassified_meta_r/bin/Rscript \
#     python benchmarks/sim_structural_zero/evaluate_sim.py benchmarks/sim_structural_zero/full_output
#   PYTHONPATH=src PATH=$E/unclassified_meta/bin:$PATH \
#     python benchmarks/sim_structural_zero/plot_sim.py benchmarks/sim_structural_zero/full_output/eval

set -euo pipefail

REPO_ROOT="${REPO_ROOT:-$(pwd)}"
if [[ -z "${ENV_ROOT:-}" ]]; then
  for cand in "${MAMBA_ROOT_PREFIX:-}/envs" "$HOME/micromamba/envs" "$HOME/conda/envs"; do
    if [[ -n "$cand" && -d "$cand/unclassified_meta" ]]; then
      ENV_ROOT="$cand"
      break
    fi
  done
fi
if [[ ! -d "${ENV_ROOT:-}/unclassified_meta" ]]; then
  echo "ERROR: no unclassified_meta environment found; set ENV_ROOT" >&2
  exit 1
fi
OUT_DIR="${OUT_DIR:-$REPO_ROOT/benchmarks/sim_structural_zero/full_output}"
REP="${SLURM_ARRAY_TASK_ID:-1}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

export PYTHONPATH="$REPO_ROOT/src"
export PATH="$ENV_ROOT/unclassified_meta/bin:$PATH"
export UNCLASSIFIED_META_RSCRIPT="$ENV_ROOT/unclassified_meta_r/bin/Rscript"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

mkdir -p "$OUT_DIR" logs

# 1. Core 3-regime grid for replicate $REP:
#    - sz_leakage (depth 20k, ambiguity gradient 10%-70%)
#    - low_depth (depths 5k, 20k, 200k x ambiguity 0.30, 0.50, 0.75)
#    - global_null (depths 5k, 20k)
python "$REPO_ROOT/benchmarks/sim_structural_zero/run_sim.py" \
  -o "$OUT_DIR" \
  --regimes sz_leakage low_depth global_null \
  --sz-depths 20000 \
  --depths 5000,20000,200000 \
  --ambig-probs 0.30,0.50,0.75 \
  --null-depths 5000,20000 \
  --rep-start "$REP" \
  --rep-end "$REP" \
  --imputations 10 \
  --prior 0.5 \
  --bootstraps 20 \
  --boot-fits 20 \
  --real-fits 10 \
  --mc-samples 128 \
  --prv-cuts "0.25,0.5" \
  --workers 1 \
  --threads "$THREADS"

# 2. MI sensitivity sweep over M in {5, 10, 20} and Dirichlet prior in {0.01, 0.1, 0.5}
#    on sz_leakage and 20k low_depth (0.50 ambig) for the same replicate seed.
python "$REPO_ROOT/benchmarks/sim_structural_zero/run_sim.py" \
  -o "$OUT_DIR" \
  --regimes sz_leakage low_depth \
  --sz-depths 20000 \
  --depths 20000 \
  --ambig-probs 0.50 \
  --rep-start "$REP" \
  --rep-end "$REP" \
  --methods em_mi \
  --imputations 10 \
  --prior 0.5 \
  --sensitivity-m 5,10,20 \
  --sensitivity-priors 0.01,0.1,0.5 \
  --workers 1 \
  --threads "$THREADS" \
  --append-sensitivity
