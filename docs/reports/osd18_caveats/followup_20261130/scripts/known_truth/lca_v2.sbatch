#!/bin/bash
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
source scripts/common.sh
export PYTHONPATH=$W/../em_code_v2/src
TX=$W/../osd_taxonomy
python -c 'from unclassified_meta import manifest as m;m.verify("classifier",required=["reports.tsv"]);m.verify("reads",required=["truth.tsv"])'
for rank in G S; do
  python -m unclassified_meta.cli taxa-table --per-read --reports classifier/reports.tsv --nodes "$TX/cfr_core_nt.nodes.dmp" --names "$TX/cfr_core_nt.names.tsv" --taxonomy-name cfr_core_nt_20251008 --min-hitlen 25 --min-score 0 --rank "$rank" --assign lca --drop-lineage Viridiplantae,Metazoa -o "lca_v2_$rank"
done
