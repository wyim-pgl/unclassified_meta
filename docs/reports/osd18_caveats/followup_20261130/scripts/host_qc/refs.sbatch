#!/bin/bash
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=02:00:00
set -euo pipefail
source scripts/common.sh
groups=(human plant microbe)
group=${groups[$SLURM_ARRAY_TASK_ID]}
d=refs/$group
mkdir -p "$d"
python -c 'from unclassified_meta import manifest as m; import sys; m.begin(sys.argv[1],"OSD18 QC reference")' "$d"
case "$group" in
human)
  source_fa=$P/develop/exp1_human/data/hg38.fa.gz
  sha256sum "$source_fa" > "$d/input.sha256"
  gzip -dc "$source_fa" | awk '/^>/{keep=($1 ~ /^>chr([1-9]|1[0-9]|2[012]|X|Y|M)$/)} keep' > "$d/reference.fa"
  samtools faidx "$d/reference.fa"
  python - "$d/reference.fa.fai" <<'PY'
import sys
with open(sys.argv[1]) as f:
    lengths={row.split()[0]:int(row.split()[1]) for row in f}
assert set(lengths)=={"chr"+s for s in [*map(str,range(1,23)),"X","Y","M"]}
assert lengths["chr1"]==248956422 and lengths["chrM"]==16569
PY
  ;;
plant)
  source_fa=$O/input/Ococh_noHighGC.fa
  sha256sum "$source_fa" > "$d/input.sha256"
  [[ $(cut -d' ' -f1 "$d/input.sha256") == e8524c48b3d0848dbc95c197449bce629b6003ad7eccef61e1ef8f708bcf4443 ]]
  ln -sf "$source_fa" "$d/reference.fa"
  samtools faidx -o "$d/reference.fa.fai" "$d/reference.fa"
  ;;
microbe)
  source_fa=$O/genome_panel_DNA/panel.fasta
  sha256sum "$source_fa" "$O/genome_panel_DNA/download.log" > "$d/input.sha256"
  awk '/^>/{keep=($1 !~ /^>Homo__/)} keep' "$source_fa" > "$d/reference.fa"
  samtools faidx "$d/reference.fa"
  [[ $(cut -d'|' -f1 "$d/reference.fa.fai" | sort -u | wc -l) -eq 13 ]]
  ;;
esac
minimap2 -x sr -t "$SLURM_CPUS_PER_TASK" -I 8G -d "$d/reference.mmi" "$d/reference.fa"
python - "$d" <<'PY'
import os,sys,subprocess
from unclassified_meta import manifest as m
d=sys.argv[1]
m.seal(d,["reference.fa","reference.fa.fai","reference.mmi","input.sha256"],
       {"step":"caveat-reference","minimap2":subprocess.check_output(["minimap2","--version"],text=True).strip(),"preset":"-x sr -I 8G","job_id":os.environ["SLURM_JOB_ID"]})
PY
