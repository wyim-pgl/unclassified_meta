set -euo pipefail
umask 077
export LC_ALL=C
P=/data/gpfs/assoc/pgl
W=$P/develop/unclassified_meta_test/OSD18
D=$W/caveat_followup_mock
O=$P/Eli/OSD
export PATH=$P/bin/conda/conda_envs/unclassified_meta/bin:$PATH
export PYTHONPATH=$W/../em_code/src
cd "$D"
