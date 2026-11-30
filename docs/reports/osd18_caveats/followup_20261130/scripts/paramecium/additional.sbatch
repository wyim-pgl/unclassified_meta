#!/bin/bash
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --job-name=par_near
set -euo pipefail
umask 077
export LC_ALL=C OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/em_code_v3/src
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH
exec python scripts/additional_refs.py search
