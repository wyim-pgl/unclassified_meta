#!/bin/bash
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=30G
#SBATCH --time=04:00:00
set -euo pipefail
source scripts/common.sh
sheet=$O/centrifuger/work/cfr_corent_DNA_all_k5h18/samples.tsv
IFS=$'\t' read -r r1 r2 empty1 empty2 cfr < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$sheet")
s=$(basename "$r1" _clean_R1.fastq.gz)
[[ $(basename "$r2" _clean_R2.fastq.gz) == "$s" && $(basename "$cfr" .cfr.tsv) == "$s" ]]
d=samples/$s
mkdir -p "$d"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/osd18qc.$SLURM_JOB_ID.XXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
python - "$d" "$W" "$s" "$r1" "$r2" "$cfr" > "$tmp/count" <<'PY'
import csv,sys
from pathlib import Path
from unclassified_meta import manifest as m
dest,work,s,r1,r2,report = sys.argv[1:]
work=Path(work)
m.begin(dest,"OSD18 common host screen")
m.verify(work/"DNA/taxa_G_lca_ptx",required=["ledger.tsv"])
def row(path):
    with path.open() as f:
        matches=[r for r in csv.DictReader(f,delimiter="\t") if r["sample"]==s]
    assert len(matches)==1
    return matches[0]
sample=row(work/"samples_DNA.tsv")
assert [sample[k] for k in ("r1","r2","classifier_output")]==[r1,r2,report]
assert row(work/"reports_DNA.tsv")["report"]==report
ledger=row(work/"DNA/taxa_G_lca_ptx/ledger.tsv")
assert ledger["source"]==report
print(ledger["input_fragments"])
PY
stat -c '%n %s %y %i' "$r1" "$r2" "$cfr" > "$tmp/stat.before"
sha256sum "$r1" "$r2" "$cfr" "$sheet" "$W/samples_DNA.tsv" "$W/reports_DNA.tsv" "$W/DNA/taxa_G_lca_ptx/MANIFEST.json" "$O/scripts_261102/05_dna_clean.sbatch" "$O/scripts_261102/17_cfr_dna_all.sbatch" "$O/scripts_261102/config.sh" > "$d/input.sha256"
for g in human plant microbe; do
  python -c 'from unclassified_meta import manifest as m; import sys; m.verify(sys.argv[1],required=["reference.mmi"])' "refs/$g"
  minimap2 -ax sr --secondary=no -t 6 -K 40M "refs/$g/reference.mmi" "$r1" "$r2" | python scripts/score.py > "$tmp/$g"
done
sha256sum refs/{human,plant,microbe}/MANIFEST.json > "$d/reference_manifests.sha256"
stat -c '%n %s %y %i' "$r1" "$r2" "$cfr" > "$tmp/stat.after"
cmp "$tmp/stat.before" "$tmp/stat.after"
python scripts/merge.py "$s" "$cfr" "$(cat "$tmp/count")" "$tmp" "$d"
