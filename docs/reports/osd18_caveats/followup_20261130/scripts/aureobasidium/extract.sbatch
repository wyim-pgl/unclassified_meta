#!/bin/bash
#SBATCH -p cpu-s1-pgl-0
#SBATCH -A cpu-s1-pgl-0
#SBATCH -J osd_Aureo_select
#SBATCH -t 00:30:00
#SBATCH --array=1-18
#SBATCH -c 1
#SBATCH --mem=3G
#SBATCH -o logs/select_%A_%a.out
set -euo pipefail
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
D=$W/caveat_followup_aureobasidium
export PYTHONPATH=$W/../em_code_v2/src
sample=$(awk -v row="$SLURM_ARRAY_TASK_ID" 'NR==row+1{print $1}' "$W/samples_DNA.tsv")
/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin/python "$D/extract.py" "$W" "$D/selected/$sample" "$sample"
