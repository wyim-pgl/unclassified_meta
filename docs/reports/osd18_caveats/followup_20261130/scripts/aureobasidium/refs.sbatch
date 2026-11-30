#!/bin/bash
#SBATCH -p cpu-s1-pgl-0
#SBATCH -A cpu-s1-pgl-0
#SBATCH -J osd_Aureo_refs
#SBATCH -t 00:30:00
#SBATCH -c 4
#SBATCH --mem=6G
#SBATCH -o logs/refs_%j.out
set -euo pipefail
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
D=$W/caveat_followup_aureobasidium
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH PYTHONPATH=$W/../em_code_v2/src
mkdir -p "$D/refs"
cd "$D/refs"
python -c 'from unclassified_meta import manifest; manifest.begin(".", "Aureobasidium reference panel")'
tail -n +2 "$D/reference_input.tsv" | while IFS=$'\t' read -r acc genus species url; do
    base=$(basename "$url")
    name=${base}_genomic.fna.gz
    curl -fsSL --retry 2 --connect-timeout 12 -o "$acc.md5" "${url}md5checksums.txt"
    curl -fsSL --retry 2 --connect-timeout 12 -o "$name" "${url}$name"
    awk -v file="./$name" '$2==file' "$acc.md5" | md5sum -c -
    gzip -cd "$name" > "$acc.fna"
    bowtie2-build --quiet --threads 4 "$acc.fna" "$acc"
done
url=https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Fungi/fungi.ITS.fna.gz
curl -fsSL --retry 2 --connect-timeout 12 -o fungi.ITS.fna.gz "$url"
gzip -cd fungi.ITS.fna.gz > fungi.ITS.fna
makeblastdb -in fungi.ITS.fna -parse_seqids -dbtype nucl -out ITS
python - <<'PY'
from pathlib import Path
from unclassified_meta import manifest
manifest.seal('.',sorted(p.name for p in Path('.').iterdir() if p.is_file() and not p.name.startswith('.') and p.name!='MANIFEST.json'),{'step':'Aureobasidium public genomic and curated ITS references'})
PY
