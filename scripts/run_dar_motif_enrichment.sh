#!/bin/bash -l
# DAR motif enrichment, one array task per study with CRE-level comparisons.
# Requires <dataset_folder>/accessibility/<comparison>/peak_differential_accessibility.tsv from
# run_microglia_repressor_cre.sh. Writes <dataset_folder>/motif_enrichment/.
#
# Submit:  qsub -t 1-$(awk -F'\t' 'NR>1 && $13=="yes" {print $5}' config/microglia_comparisons.tsv | sort -u | wc -l) \
#               scripts/run_dar_motif_enrichment.sh
#
#$ -P cepinet
#$ -N mg_dar_motifs
#$ -pe omp 4
#$ -l mem_per_core=8G
#$ -l h_rt=6:00:00
#$ -j y
#$ -o /projectnb/cepinet/users/joeisgod/projects/inflammation/logs/microglia_repressor_cre/
#$ -S /bin/bash

if ! command -v module >/dev/null 2>&1; then
  source /etc/profile
fi

set -euo pipefail

ROOT="/projectnb/cepinet/users/joeisgod/projects/inflammation"
CONFIG="${ROOT}/config/microglia_comparisons.tsv"

module load bedtools/2.31.0

study="$(awk -F'\t' 'NR>1 && $13=="yes" {print $5}' "$CONFIG" | sort -u | sed -n "${SGE_TASK_ID}p")"
[[ -n "$study" ]] || { echo "no study for task ${SGE_TASK_ID}" >&2; exit 1; }
echo "[$(date)] ${study}"
python3.11 "${ROOT}/scripts/dar_motif_enrichment.py" "$CONFIG" "$study"
echo "[$(date)] done ${study}"
