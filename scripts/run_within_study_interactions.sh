#!/bin/bash -l
# Within-study interaction tests (scripts/deseq2_interaction.R), PI request 2026-12-03:
# compare LPS response between ages / exposure backgrounds only inside one study.
#   GSE208346: LPS effect at 14 mo and 24 mo vs 3 mo (same lab, dose 0.5 mg/kg, 2 h)
#   GSE201815: LPS effect in MIA offspring vs control offspring (same lab, 4500 EU/g, 18 h)
# No study in the set has more than one LPS duration, so duration cannot be compared within a study.
#$ -P cepinet
#$ -N mg_interaction
#$ -pe omp 4
#$ -l mem_per_core=4G
#$ -l h_rt=4:00:00
#$ -j y
#$ -o /projectnb/cepinet/users/joeisgod/projects/inflammation/logs/microglia_repressor_cre/
#$ -S /bin/bash
command -v module >/dev/null 2>&1 || source /etc/profile
set -euo pipefail
ROOT=/projectnb/cepinet/users/joeisgod/projects/inflammation
OUT=$ROOT/deliverables/microglia_repressor_loss_CREs
MG=$ROOT/batch/Microglia/mus_musculus
module load R/4.4.3
EXCL=$ROOT/config/microglia_sample_exclusions.tsv   # strict QC rule: FAIL libraries never used
filt() {  # samples.tsv minus excluded runs -> path on stdout
  local out=$2; awk -F'\t' 'NR==FNR {if (!/^#/) x[$2]=1; next} FNR==1 || !($1 in x)' "$EXCL" "$1" > "$out"; echo "$out"
}
TMPD=$(mktemp -d)
Rscript $ROOT/scripts/deseq2_interaction.R $OUT/GSE208346_aging_LPS/accessibility/peak_counts.txt \
  $(filt $MG/GSE208346_mouse/samples.tsv $TMPD/a.tsv) $OUT/GSE208346_aging_LPS/within_study_interaction \
  "3month,PBS_PBS=3mo:PBS;3month,LPS_LPS=3mo:LPS;14month,PBS_PBS=14mo:PBS;14month,LPS_LPS=14mo:LPS;24month,PBS_PBS=24mo:PBS;24month,LPS_LPS=24mo:LPS"
Rscript $ROOT/scripts/deseq2_interaction.R $OUT/GSE201815_LPS_MIA/accessibility/peak_counts.txt \
  $(filt $MG/GSE201815_mouse/samples.tsv $TMPD/b.tsv) $OUT/GSE201815_LPS_MIA/within_study_interaction \
  "CON_SAL=CON:SAL;CON_LPS=CON:LPS;MIA_SAL=MIA:SAL;MIA_LPS=MIA:LPS"
