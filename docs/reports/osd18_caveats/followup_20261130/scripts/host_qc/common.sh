set -euo pipefail
umask 077
export LC_ALL=C
P=/data/gpfs/assoc/pgl
W=$P/develop/unclassified_meta_test/OSD18
Q=$W/caveat_followup_qc
O=$P/Eli/OSD
export PYTHONPATH=$W/../em_code_v3/src
export PATH=$P/bin/conda/conda_envs/unclassified_meta/bin:$PATH
cd "$Q"
