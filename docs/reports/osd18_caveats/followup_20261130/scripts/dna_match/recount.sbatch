#!/usr/bin/env bash
#SBATCH --job-name=osd18_dna_filters
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --time=01:00:00
#SBATCH --array=1-18
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH -o logs/recount_%A_%a.out
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
ROOT=$W/caveat_followup_dna
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH
export PYTHONPATH=$W/../em_code_v2/src
TX=$W/../osd_taxonomy
ELI=/data/gpfs/assoc/pgl/Eli
QUANT=$ELI/bin/micromamba/envs/centrifuger/bin/centrifuger-quant
IDX=$ELI/OSD/centrifuger/input/index/NCBIcorent/dropbox_download/cfr_core_nt
read -r sample report < <(awk -v row="$SLURM_ARRAY_TASK_ID" 'NR == row+1' "$W/reports_DNA.tsv")
out=$ROOT/samples/$sample
mkdir -p "$out"
printf 'sample\treport\n%s\t%s\n' "$sample" "$report" > "$out/report.tsv"
sha256sum "$report" > "$out/per_read.sha256"
echo "$sample $(date -Is)"; cat "$W/../em_code_v2/COMMIT"
for filter in 49_0 49_25 0_25; do
    score=${filter%_*}
    hitlen=${filter#*_}
    "$QUANT" -x "$IDX" -c "$report" --min-score "$score" --min-length "$hitlen" --output-format 3 > "$out/quant_$filter.kreport" 2> "$out/quant_$filter.log"
    if [[ $filter == 49_0 ]]; then
        archived=$(dirname "$report")/quant_minscore/$sample.quant.ms49.kreport
        cmp "$out/quant_$filter.kreport" "$archived"
        sha256sum "$archived" > "$out/archived_quant.sha256"
    fi
    if [[ $filter == 0_25 ]]; then continue; fi
    for assign in lca em; do 
        python -m unclassified_meta.cli taxa-table --per-read --reports "$out/report.tsv" --rank G --nodes "$TX/cfr_core_nt.nodes.dmp" --names "$TX/cfr_core_nt.names.tsv" --taxonomy-name cfr_core_nt_20251008 --min-score "$score" --min-hitlen "$hitlen" --drop-lineage Viridiplantae,Metazoa --assign "$assign" -o "$out/${assign}_$filter"
    done
done
sha256sum -c "$out/per_read.sha256"
echo "DONE $(date -Is)"
