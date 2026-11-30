#!/bin/bash
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --time=02:00:00
#SBATCH --mem=9G
#SBATCH --cpus-per-task=2
#SBATCH --job-name=osd_hostjoin
set -euo pipefail
umask 077
cd /data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
export PYTHONPATH="$PWD/../em_code_v3/src"
export OPENBLAS_NUM_THREADS=1
exec /data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin/python caveat_followup_da/post_qc_tables.py
