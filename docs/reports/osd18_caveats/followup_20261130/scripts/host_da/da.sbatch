#!/bin/bash
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --time=03:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --job-name=osd_host_da
set -euo pipefail
umask 077
cd /data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
export PYTHONPATH="$PWD/../em_code_v3/src"
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
a=$PWD/caveat_followup_da
subset=$1
test "$subset" = all || test "$subset" = no_S23
python -m unclassified_meta.cli da-robustness --counts "$a/tables/counts.tsv" --features "$a/tables/features.tsv" --metadata "$a/tables/meta_$subset.tsv" --group condition --reference-level healthy --formula 'condition + plant' --unit plant --prv-cut 0.10 --prv-cuts 0.25,0.5 --p-adjust BH --methods ancombc2,aldex2,linda --seed 1 --mc-samples 128 -t "$SLURM_CPUS_PER_TASK" --rscript /data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta_r/bin/Rscript -o "$a/da_$subset"
