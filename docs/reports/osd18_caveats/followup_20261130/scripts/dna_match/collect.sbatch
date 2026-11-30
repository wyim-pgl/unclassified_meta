#!/usr/bin/env bash
#SBATCH --job-name=osd18_dna_collect
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH -o logs/collect_%j.out
set -euo pipefail
export LC_ALL=C OPENBLAS_NUM_THREADS=1
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
ROOT=$W/caveat_followup_dna
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH PYTHONPATH=$W/../em_code_v2/src
cd "$ROOT"
python summarize.py
