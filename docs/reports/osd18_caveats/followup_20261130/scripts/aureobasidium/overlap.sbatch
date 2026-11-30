#!/bin/bash
#SBATCH -p cpu-s1-pgl-0
#SBATCH -A cpu-s1-pgl-0
#SBATCH -J osd_Aureo_overlap
#SBATCH -t 00:20:00
#SBATCH -c 1
#SBATCH --mem=5G
#SBATCH -o logs/overlap_%j.out
set -euo pipefail
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
D=$W/caveat_followup_aureobasidium
export PYTHONPATH=$W/../em_code_v2/src
/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin/python "$D/overlap.py" "$D"
