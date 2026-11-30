#!/usr/bin/env bash
#SBATCH --job-name=osd18_dna_ambiguity
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --time=00:30:00
#SBATCH --array=1-18
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH -o logs/ambiguity_%A_%a.out
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
ROOT=$W/caveat_followup_dna
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH PYTHONPATH=$W/../em_code_v2/src
read -r sample report < <(awk -v row="$SLURM_ARRAY_TASK_ID" 'NR == row+1' "$W/reports_DNA.tsv")
out=$ROOT/samples/$sample
mkdir -p "$out"
python "$ROOT/ambiguity.py" "$sample" "$report" "$W/../osd_taxonomy/cfr_core_nt.nodes.dmp" "$out"
