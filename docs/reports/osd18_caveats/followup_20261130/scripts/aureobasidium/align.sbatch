#!/bin/bash
#SBATCH -p cpu-s1-pgl-0
#SBATCH -A cpu-s1-pgl-0
#SBATCH -J osd_Aureo_match
#SBATCH -t 00:40:00
#SBATCH --array=1-18
#SBATCH -c 2
#SBATCH --mem=3G
#SBATCH -o logs/align_%A_%a.out
set -euo pipefail
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
D=$W/caveat_followup_aureobasidium
export PYTHONPATH=$W/../em_code_v2/src PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin:$PATH
S=$(awk -v row="$SLURM_ARRAY_TASK_ID" 'NR==row+1{print $1}' "$W/samples_DNA.tsv")
out=$D/alignments/$S
mkdir -p "$out"
python -c 'import sys; from unclassified_meta import manifest as m; m.verify(sys.argv[1]); m.verify(sys.argv[2],required=["mates.fa.gz"])' "$D/refs" "$D/selected/$S"
gzip -cd "$D/selected/$S/mates.fa.gz" > "$out/mates.fa"
tail -n +2 "$D/reference_input.tsv" | while IFS=$'\t' read -r acc genus species url; do
    bowtie2 --end-to-end --very-sensitive --seed 11 --no-unal -p 2 -x "$D/refs/$acc" -f -U "$out/mates.fa" -S "$out/$acc.sam" 2> "$out/$acc.log"
done
blastn -task megablast -query "$out/mates.fa" -db "$D/refs/ITS" -word_size 22 -dust yes -perc_identity 95 -qcov_hsp_perc 80 -max_target_seqs 50000 -max_hsps 1 -num_threads 2 -outfmt '6 qseqid saccver bitscore pident length qlen qstart qend' -out "$out/its.tsv"
python "$D/score.py" "$D" "$S"
