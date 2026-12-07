#!/usr/bin/env bash
# Recreate the two pooled-genotype GSE278447 BAMs that are not part of the
# standard cell-type-specific stage3_dag merge.

set -Eeuo pipefail

STUDY="/projectnb/cepinet/users/joeisgod/projects/inflammation/batch/Microglia/mus_musculus/GSE278447_SgshKO_disease_mouse_20261014212212"
POOLED_SAMPLES="$STUDY/samples.tsv.pooled_celltypes_20261020"
OUT="$STUDY/bam/merged.pooled_celltypes_20261020"
THREADS="${NSLOTS:-8}"

module load samtools 2>/dev/null || true
command -v samtools >/dev/null 2>&1 || { echo 'ERROR: samtools is unavailable.' >&2; exit 1; }
[[ -s "$POOLED_SAMPLES" ]] || { echo "ERROR: missing $POOLED_SAMPLES" >&2; exit 1; }
mkdir -p "$OUT"

for condition in WT SgshKO; do
  inputs=()
  while IFS=$'\t' read -r srr sample_condition _; do
    [[ "$srr" == "run_accession" || "$sample_condition" != "$condition" ]] && continue
    bam="$STUDY/bam/${srr}.sorted.bam"
    [[ -s "$bam" ]] || { echo "ERROR: missing $bam" >&2; exit 1; }
    inputs+=("$bam")
  done < "$POOLED_SAMPLES"
  (( ${#inputs[@]} > 0 )) || { echo "ERROR: no BAM inputs for $condition" >&2; exit 1; }
  samtools merge -@ "$THREADS" -f "$OUT/${condition}.merged.bam" "${inputs[@]}"
  samtools index -@ "$THREADS" "$OUT/${condition}.merged.bam"
done

echo "Restored pooled GSE278447 BAMs under $OUT"
