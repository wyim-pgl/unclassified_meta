#!/bin/bash
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=7G
#SBATCH --job-name=osd_lca_pair
set -euo pipefail
umask 077
cd /data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
export PYTHONPATH="$PWD/../em_code_v3/src"
export OPENBLAS_NUM_THREADS=1
sample=$(awk -F '\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR==i+1{print $1}' meta_DNA.tsv)
test -n "$sample"
exec /data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin/python caveat_followup_da/index_lca.py "$PWD" "$sample" caveat_followup_da/by_read
