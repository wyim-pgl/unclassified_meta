#!/bin/bash
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --job-name=em_ident
#SBATCH --output=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18/szdiag/ident_%j.log
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
B=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/em_opt
export PYTHONPATH=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/em_code_v2/src
cd $B
names=$(cd results/base_RNA_S && ls *.pkl)
/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin/python \
  /data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18/szdiag/ident.py classes results/base_RNA_S results/opt3_RNA_S 5 $names \
  > /data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18/szdiag/ident_RNA_S.tsv
echo IDENT_DONE
