#!/bin/bash -l
# Repressor-loss CRE analysis for every CRE-level comparison in config/microglia_comparisons.tsv.
#
#   1. featureCounts fragment counts per study on the TOBIAS peak set (merged_peaks.noChrM.bed)
#   2. DESeq2 per comparison: biological replicates (GSMs), optional batch term,
#      test |log2FC| > LFC_THRESHOLD
#   3. Join TOBIAS site-level binding states for each motif with peak accessibility; per comparison,
#      CREs where the footprint increases or decreases; their overlap across comparisons; nearest genes
#      with inflammation / aging gene sets (refs/gene_sets/, see scripts/gene_function_sets.py)
#
# Steps 1-2 are skipped when their outputs exist; step 3 always reruns.
# Optional: ONLY_STUDY=<study> limits steps 1-2 to one study; STEPS="1 2" skips step 3.
#           ONLY_IDS="<cid> <cid> ..." limits steps 1-2 to those comparison ids.
#           DA_SUBDIR=<name> writes step-2 results to <dataset>/<name>/<cid>/ (default accessibility);
#           counts are always read from <dataset>/accessibility/peak_counts.txt.
#   e.g. unbiased Wald test, no |log2FC| threshold (scripts/global_cre_differential.py reads it):
#        qsub -v STEPS=2,LFC_THRESHOLD=0,DA_SUBDIR=accessibility_wald,ONLY_IDS="..." scripts/run_microglia_repressor_cre.sh
#   e.g. qsub -v ONLY_STUDY=GSE220041,STEPS="1 2" scripts/run_microglia_repressor_cre.sh
#
# Submit:  qsub scripts/run_microglia_repressor_cre.sh                       (all candidate motifs)
#          qsub -v MOTIFS="ZBTB33_MA0527.2" scripts/run_microglia_repressor_cre.sh   (motif name or ID)
#
#$ -P cepinet
#$ -N mg_repressor_cre
#$ -pe omp 8
#$ -l mem_per_core=4G
#$ -l h_rt=24:00:00
#$ -j y
#$ -m ea
# Mail goes to the submitting user; add `-M <address>` to qsub to send it elsewhere.
#$ -o /projectnb/cepinet/users/joeisgod/projects/inflammation/logs/microglia_repressor_cre/
#$ -S /bin/bash

# Batch shells do not always define `module`; initialize Lmod before strict mode.
if ! command -v module >/dev/null 2>&1; then
  source /etc/profile
fi
 
set -euo pipefail

THREADS="${NSLOTS:-8}"
ROOT="/projectnb/cepinet/users/joeisgod/projects/inflammation"
MG="${ROOT}/batch/Microglia"
OUT="${ROOT}/deliverables/microglia_repressor_loss_CREs"
SCRIPTS="${ROOT}/scripts"
CONFIG="${ROOT}/config/microglia_comparisons.tsv"
BATCHES="${ROOT}/config/microglia_human_atac_batches.tsv"
EXCLUSIONS="${ROOT}/config/microglia_sample_exclusions.tsv"   # QC-failed samples dropped before DESeq2
LFC_THRESHOLD="${LFC_THRESHOLD:-0.5}"
# EHF plus the 11 prespecified candidates (ATF3 has two JASPAR motifs), plus the ranked repressors
# from rank_repressor_cres.py: LXR (Nr1h3, Nr1H2), NR3C1, GFI1, NFIL3, Nfe2l2 (BACH site), KLF4, NFKB2.
MOTIFS="${MOTIFS:-MA0598.4 MA0527.2 MA1513.2 MA1961.2 MA1650.2 MA1971.2 MA1515.2 MA1578.2 MA0138.3 MA0463.3 MA1112.3 MA0605.3 MA1988.2 MA2337.1 MA1996.2 MA0113.4 MA0038.3 MA0025.3 MA0150.3 MA0039.5 MA0778.2}"
MOTIF_IDS=()
for m in $MOTIFS; do MOTIF_IDS+=("${m##*_}"); done

module load subread/2.0.3 R/4.4.3 samtools/1.21

# comparison_id study batch_dir control treatment dataset_folder, for CRE-level comparisons only.
# Outputs go to ${OUT}/<dataset_folder>/accessibility/ (layout: scripts/microglia_config.py).
mapfile -t ROWS < <(awk -F'\t' 'NR==1 {for (i = 1; i <= NF; i++) col[$i] = i; next}
  $col["cre_level"]=="yes" {print $1"\t"$5"\t"$6"\t"$8"\t"$9"\t"$col["dataset_folder"]}' "$CONFIG")
ONLY_STUDY="${ONLY_STUDY:-}"
STEPS="${STEPS:-1 2 3}"
if [[ -n "$ONLY_STUDY" ]]; then
  mapfile -t ROWS < <(printf '%s\n' "${ROWS[@]}" | awk -F'\t' -v s="$ONLY_STUDY" '$2==s')
  (( ${#ROWS[@]} > 0 )) || { echo "no cre_level rows for study $ONLY_STUDY" >&2; exit 1; }
fi
ONLY_IDS="${ONLY_IDS:-}"
DA_SUBDIR="${DA_SUBDIR:-accessibility}"
if [[ -n "$ONLY_IDS" ]]; then
  mapfile -t ROWS < <(printf '%s\n' "${ROWS[@]}" | awk -F'\t' -v ids="$ONLY_IDS" 'BEGIN {n = split(ids, a, /[ ,]+/); for (i = 1; i <= n; i++) keep[a[i]] = 1} $1 in keep')
  (( ${#ROWS[@]} > 0 )) || { echo "no cre_level rows for ONLY_IDS=$ONLY_IDS" >&2; exit 1; }
fi

# 1. counts per study, over every sample whose condition appears in one of its comparisons
[[ " $STEPS " == *" 1 "* ]] && for study in $(printf '%s\n' "${ROWS[@]}" | cut -f2 | sort -u); do
  folder="$(printf '%s\n' "${ROWS[@]}" | awk -F'\t' -v s="$study" '$2==s {print $6; exit}')"
  counts_dir="${OUT}/${folder}/accessibility"
  [[ -s "${counts_dir}/peak_counts.txt" ]] && { echo "[$(date)] ${study}: reusing counts"; continue; }
  mkdir -p "$counts_dir"
  bdir="${MG}/$(printf '%s\n' "${ROWS[@]}" | awk -F'\t' -v s="$study" '$2==s {print $3; exit}')"
  conds="$(printf '%s\n' "${ROWS[@]}" | awk -F'\t' -v s="$study" '$2==s {print $4; print $5}' | tr '+' '\n' | sort -u)"   # "A+B" = pooled conditions
  echo "[$(date)] ${study}: counting fragments"
  awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}
       {print $1":"$2"-"$3, $1, $2+1, $3, "."}' \
    "${bdir}/peaks/by_study/${study}/merged_peaks.noChrM.bed" > "${counts_dir}/peaks.saf"
  bams=()
  while IFS=$'\t' read -r run cond _; do
    grep -qxF -- "$cond" <<< "$conds" && bams+=("${bdir}/bam/${run}.sorted.bam")
  done < <(tail -n +2 "${bdir}/samples.tsv")
  for bam in "${bams[@]}"; do [[ -s "$bam" ]] || { echo "missing $bam" >&2; exit 1; }; done
  # Paired libraries: count fragments with both mates mapped to the same chromosome.
  # Single-end libraries (e.g. GSE278447): count reads. Duplicates are not marked in
  # these BAMs, so they are counted.
  pair_args=()
  # `|| true`: head closes the pipe early, which would fail the pipeline under pipefail.
  paired_reads=$({ samtools view "${bams[0]}" || true; } | head -1000 | awk '{p += and($2, 1)} END {print p + 0}')
  if (( paired_reads > 0 )); then
    pair_args=(-p --countReadPairs -B -C)
  else
    echo "[$(date)] ${study}: single-end library, counting reads"
  fi
  featureCounts -F SAF -a "${counts_dir}/peaks.saf" -o "${counts_dir}/peak_counts.txt" \
    "${pair_args[@]}" -O -T "$THREADS" "${bams[@]}"
done

# 2. differential accessibility per comparison
[[ " $STEPS " == *" 2 "* ]] && for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r cid study bdir_rel control treatment folder <<< "$row"
  da_dir="${OUT}/${folder}/${DA_SUBDIR}/${cid}"
  [[ -s "${da_dir}/peak_differential_accessibility.tsv" ]] && { echo "[$(date)] ${cid}: reusing accessibility"; continue; }
  mkdir -p "$da_dir"
  batch_arg=""
  if awk -F'\t' -v s="$study" '$1==s {f=1} END {exit !f}' "$BATCHES"; then
    awk -F'\t' -v s="$study" 'NR==1 || $1==s {print $2"\t"$3}' "$BATCHES" > "${da_dir}/batches.tsv"
    batch_arg="${da_dir}/batches.tsv"
  fi
  # QC exclusions (config/microglia_sample_exclusions.tsv): drop listed runs, keep a record next to the results
  samples_arg="${MG}/${bdir_rel}/samples.tsv"
  excluded="$(awk -F'\t' -v s="$study" '!/^#/ && $1==s {print $2}' "$EXCLUSIONS")"
  if [[ -n "$excluded" ]]; then
    awk -F'\t' 'NR==FNR {if (!/^#/) x[$2]=1; next} FNR==1 || !($1 in x)' "$EXCLUSIONS" "$samples_arg" > "${da_dir}/samples_used.tsv"
    awk -F'\t' -v s="$study" '!/^#/ && ($1=="study" || $1==s)' "$EXCLUSIONS" > "${da_dir}/excluded_samples.tsv"
    samples_arg="${da_dir}/samples_used.tsv"
  fi
  echo "[$(date)] ${cid}: DESeq2 (batch: ${batch_arg:-none}, |log2FC| > ${LFC_THRESHOLD}, excluded: ${excluded:-none})"
  Rscript "${SCRIPTS}/deseq2_peak_accessibility.R" "${OUT}/${folder}/accessibility/peak_counts.txt" \
    "$samples_arg" "$control" "$treatment" "$da_dir" "$batch_arg" "$LFC_THRESHOLD"
done

# 3. binding x accessibility for every motif
[[ " $STEPS " == *" 3 "* ]] || { echo "[$(date)] step 3 skipped (STEPS=$STEPS)"; exit 0; }
echo "[$(date)] joining binding states with accessibility: ${MOTIF_IDS[*]}"
python3.11 "${SCRIPTS}/build_repressor_cre_table.py" "$CONFIG" "${MOTIF_IDS[@]}"
echo "[$(date)] done: ${OUT}"
