#!/usr/bin/env bash
#SBATCH --job-name=osd18_dna_reference
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH -o logs/references_%j.out
set -euo pipefail
export LC_ALL=C
W=/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18
ROOT=$W/caveat_followup_dna
E=/data/gpfs/assoc/pgl/Eli
S=$E/OSD/scripts_261102
B=$E/bin/micromamba/envs/centrifuger/bin
IDX=$E/OSD/centrifuger/input/index/NCBIcorent/dropbox_download/cfr_core_nt
RDS=$E/OSD/ancombc/work/DNA_k5h18ms49/DNA_k5h18ms49_G_tse.rds
TX=$W/../osd_taxonomy
R=$E/bin/micromamba/envs/ancombc/bin/Rscript
"$R" "$ROOT/export_matrix.R" "$RDS" "$ROOT/eli_matrix.tsv"
# Check the OSD18 taxonomy dumps against Eli's actual binary index.
for pair in taxonomy-tree:nodes.dmp name-table:names.tsv; do
    "$B/centrifuger-inspect" -x "$IDX" "--${pair%:*}" | cmp - "$TX/cfr_core_nt.${pair#*:}"
done
sha256sum "$B/centrifuger-quant" "$B/centrifuger-inspect" "$B/../conda-meta/centrifuger-1.2.0-h3be2455_0.json" "$IDX.2.cfr" "$IDX.3.cfr" "$TX/cfr_core_nt.nodes.dmp" "$TX/cfr_core_nt.names.tsv" "$S/17_cfr_dna_all.sbatch" "$S/35_dna_quant_minscore.sh" "$S/config.sh" "$S/logs/cfr_dna_all_6231500.out" "$S/logs/dna_quant_ms_6257505.out" "$E/OSD/ancombc/scripts/build_tse.R" "$RDS" "$W/meta_DNA.tsv" "$W/reports_DNA.tsv" "$W/v2A.sbatch" "$W/../em_code_v2/COMMIT" "$W/../em_code_v2/src/unclassified_meta/"{taxa,extract,em}.py "$W/../cfr_emquant/base/"{Quantifier.hpp,CentrifugerQuant.cpp} "$W/DNA/taxa_G_lca_ptx/"{MANIFEST.json,counts.tsv,ledger.tsv} "$W/DNA/taxa_G_em_v2/"{MANIFEST.json,counts.tsv,ledger.tsv,unique_counts.tsv} > "$ROOT/reference.sha256"
echo 'TAXONOMY_BYTE_IDENTICAL_AND_RDS_EXPORTED'
