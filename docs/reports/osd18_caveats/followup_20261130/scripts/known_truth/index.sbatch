#!/bin/bash
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=01:00:00
source scripts/common.sh
source "$O/scripts_261102/config.sh"
mkdir -p index
python -c 'from unclassified_meta import manifest as m;m.begin("index","original classifier index checksum")'
stat -c '%n %s %y %i' "$CFR_IDX".{1,2,3,4}.cfr > index/index.stat
python - "$CFR_IDX" <<'PY'
from unclassified_meta import manifest
from pathlib import Path
import os,sys
pref=sys.argv[1]
with open("index/index.sha256","w") as f:
    for i in range(1,5):
        path=Path(f"{pref}.{i}.cfr")
        print(manifest.sha256(path),path,sep="  ",file=f,flush=True)
PY
stat -c '%n %s %y %i' "$CFR_IDX".{1,2,3,4}.cfr | cmp - index/index.stat
python -c 'import os; from unclassified_meta import manifest as m;m.seal("index",["index.stat","index.sha256"],{"job_id":os.environ["SLURM_JOB_ID"]})'
