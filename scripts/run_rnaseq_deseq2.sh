#!/bin/bash -l
# RNA-seq differential expression for every contrast in config/microglia_rnaseq_comparisons.tsv,
# from nf-core/rnaseq gene counts (rnaseq/runs/<series>/results/star_salmon/salmon.merged.gene_counts.tsv).
#
# Output: deliverables/microglia_repressor_loss_CREs/<dataset_folder>/rna_expression/<rna_comparison_id>/
#   gene_differential_expression.tsv, deseq2_summary.txt, pca_vst.{tsv,pdf}
# <dataset_folder> is that of the paired ATAC comparison (config/microglia_comparisons.tsv).
# Contrasts with existing output are skipped (FORCE=1 reruns them). ONLY_SERIES=<GSE> limits to one series.
#
# Submit: qsub [-v ONLY_SERIES=GSE220042] scripts/run_rnaseq_deseq2.sh
#
#$ -P cepinet
#$ -N rna_deseq2
#$ -pe omp 2
#$ -l mem_per_core=8G
#$ -l h_rt=04:00:00
#$ -j y
#$ -o /projectnb/cepinet/users/joeisgod/projects/inflammation/logs/rnaseq_deseq2/
#$ -S /bin/bash

if ! command -v module >/dev/null 2>&1; then source /etc/profile; fi
set -euo pipefail

ROOT="/projectnb/cepinet/users/joeisgod/projects/inflammation"
OUT="${ROOT}/deliverables/microglia_repressor_loss_CREs"
RNA_CONFIG="${ROOT}/config/microglia_rnaseq_comparisons.tsv"
RNA_SAMPLES="${ROOT}/config/microglia_rnaseq_samples.tsv"
ATAC_CONFIG="${ROOT}/config/microglia_comparisons.tsv"
LFC_THRESHOLD="${LFC_THRESHOLD:-0.5}"   # same as the ATAC DESeq2 (run_microglia_repressor_cre.sh)
ONLY_SERIES="${ONLY_SERIES:-}"

module load R/4.4.3

# atac_comparison_id -> dataset_folder
declare -A FOLDER
while IFS=$'\t' read -r cid folder; do FOLDER[$cid]=$folder; done < <(
  awk -F'\t' 'NR==1 {for (i = 1; i <= NF; i++) col[$i] = i; next} {print $1"\t"$col["dataset_folder"]}' "$ATAC_CONFIG")

grep -v '^#' "$RNA_CONFIG" | tail -n +2 | while IFS=$'\t' read -r rid series control treatment atac_cid; do
  [[ -n "$ONLY_SERIES" && "$series" != "$ONLY_SERIES" ]] && continue
  folder="${FOLDER[$atac_cid]:?no ATAC comparison $atac_cid in $ATAC_CONFIG}"
  outdir="${OUT}/${folder}/rna_expression/${rid}"
  if [[ -s "${outdir}/gene_differential_expression.tsv" && -z "${FORCE:-}" ]]; then
    echo "[$(date)] ${rid}: exists, skip"; continue
  fi
  counts="${ROOT}/rnaseq/runs/${series}/results/star_salmon/salmon.merged.gene_counts.tsv"
  echo "[$(date)] ${rid}: ${control} -> ${treatment} (|log2FC| > ${LFC_THRESHOLD})"
  Rscript "${ROOT}/scripts/deseq2_rna_genes.R" "$counts" "$RNA_SAMPLES" "$series" "$control" "$treatment" \
    "$outdir" "$LFC_THRESHOLD"
done
echo "[$(date)] done"
