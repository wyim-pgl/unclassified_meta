#!/bin/bash
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=32
#SBATCH --mem=232000M
#SBATCH --time=01:15:00
source scripts/common.sh
source "$O/scripts_261102/config.sh"
python -c 'from unclassified_meta import manifest as m; m.verify("reads",required=["sheet.tsv","truth.tsv"]); m.begin("classifier","synthetic controls Centrifuger")'
stat -c '%n %s %y %i' "$CFR_IDX".{1,2,3,4}.cfr > classifier/index.stat
sha256sum "$CFR/centrifuger" "$CFR_IDX".{2,3,4}.cfr "$O/scripts_261102/17_cfr_dna_all.sbatch" "$O/scripts_261102/config.sh" > classifier/classifier_sources.sha256
"$CFR/centrifuger" -x "$CFR_IDX" --sample-sheet reads/sheet.tsv -t 32 -k 5 --min-hitlen 18 --hitk-factor 0 --merge-readpair 2> classifier/classifier.stderr
stat -c '%n %s %y %i' "$CFR_IDX".{1,2,3,4}.cfr | cmp - classifier/index.stat
python - <<'PY'
from unclassified_meta import manifest
from pathlib import Path
import csv,os
c=Path("classifier")
with open("reads/truth.tsv") as f:
    ss=[z["sample"] for z in csv.DictReader(f,delimiter="\t")]
assert len(ss)==5
with (c/"reports.tsv").open("w") as f:
    print("sample\treport",file=f)
    for s in ss:
        p=c/(s+".tsv")
        with p.open() as rows:
            assert rows.readline().split()[0]=="readID"
            ids={r.split("\t",1)[0] for r in rows}
        assert ids=={f"synthetic_{s}_{n:05d}" for n in range(1,2001)}
        print(s,p.resolve(),sep="\t",file=f)
manifest.seal(c,[p.name for p in sorted(c.iterdir()) if p.is_file() and not p.name.startswith(".")],
              {"step":"Centrifuger on 10000 labeled synthetic DNA read pairs","parameters":"-k 5 --min-hitlen 18 --hitk-factor 0 --merge-readpair","index":"original core_nt from Eli 17_cfr_dna_all.sbatch","job_id":os.environ["SLURM_JOB_ID"]})
PY
