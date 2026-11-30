#!/bin/bash
#SBATCH -p cpu-s1-pgl-0
#SBATCH -A cpu-s1-pgl-0
#SBATCH -J osd_Aureo_details
#SBATCH -t 00:15:00
#SBATCH -c 1
#SBATCH --mem=3G
#SBATCH -o logs/detail_%j.out
set -euo pipefail
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
D=$W/caveat_followup_aureobasidium
export PYTHONPATH=$W/../em_code_v2/src PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH
python "$D/detail.py"
