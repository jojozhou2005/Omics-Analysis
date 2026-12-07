#!/bin/bash -l
# Steps 1–4 only (per-sample): FastQC raw → fastp → FastQC clean → bowtie2 → sorted BAM.
# Intended for SGE/UGE array jobs: one task = one row in samples.tsv (after header).
#
# Direct submission:
#   qsub -t 1-N -v BATCH_DIR=/path/to/batch pipeline/run_pipeline_steps1_4_array.sh
#
# Via orchestrator (recommended):
#   ./submit_pipeline.sh <BATCH_DIR>   # sets all parameters and dependencies automatically
#
# Environment variables (pass via qsub -v):
#   BATCH_DIR       Batch working directory (must contain samples.tsv)
#   LOG_DIR         Log directory (set automatically by submit_pipeline.sh)
#   START_STEP      Step to start from (0 = run all, default 0)
#   GENOME_INDEX    Bowtie2 index prefix
#
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s1_4_arr
# Scheduler email is configured by the submit wrapper or PIPELINE_ALERT_EMAIL.
#$ -t 1-6
#$ -pe smp 8
#$ -l mem_per_core=8G
#$ -l h_rt=32:00:00
#$ -j y
#$ -o batch_steps1_4.log

# Activate conda (optional for 1–4; kept consistent with run_pipeline.sh)
if [[ -f /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh ]]; then
  source /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh
  conda activate /projectnb/cepinet/users/jytu/conda_envs/tobias_shared
fi

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=pipeline_alerts.sh
source "${SCRIPT_DIR}/pipeline_alerts.sh"

if [[ -n "${NSLOTS:-}" ]] && command -v module &>/dev/null; then
  module load samtools bowtie2 fastqc fastp 2>/dev/null || true
fi

THREADS="${NSLOTS:-8}"
SAMPLE_THREADS="${SAMPLE_THREADS:-$THREADS}"
GENOME_INDEX="${GENOME_INDEX:-/projectnb/cepinet/users/joeisgod/ATAC_pipeline/fixed_pipeline/refs/hg38/bowtie2_index/hg38}"
START_STEP="${START_STEP:-0}"

BATCH_DIR="${BATCH_DIR:?ERROR: BATCH_DIR must be set (pass via qsub -v or export)}"
cd "$BATCH_DIR"

TASK_ID="${SGE_TASK_ID:-${TASK_ID:-}}"
if [[ -z "$TASK_ID" ]]; then
  echo "ERROR: This script expects an array task id. Use qsub with -t 1-N, or run locally: TASK_ID=1 $0" >&2
  exit 1
fi

if [[ ! -f samples.tsv ]]; then
  echo "ERROR: samples.tsv not found under $BATCH_DIR" >&2
  exit 1
fi

# Pick TASK_ID-th non-empty data row (skip header); tolerate missing final newline
sample=""
cond=""
rep=""
idx=0
while IFS=$'\t' read -r s c r _ || [[ -n "${s:-}" ]]; do
  [[ -z "${s:-}" ]] && continue
  (( ++idx ))
  if (( idx == TASK_ID )); then
    sample=$s
    cond=$c
    rep=$r
    break
  fi
done < <(tail -n +2 samples.tsv)

if [[ -z "${sample:-}" ]]; then
  echo "ERROR: No sample row $TASK_ID in samples.tsv (found $idx non-empty data row(s))." >&2
  exit 1
fi

# =============================================================================
# Per-task log (active when LOG_DIR is set by the orchestrator)
# =============================================================================
if [[ -n "${LOG_DIR:-}" ]]; then
    mkdir -p "${LOG_DIR}"
    _TASK_LOG="${LOG_DIR}/task_${TASK_ID}_${sample}.log"
    exec > >(tee -a "${_TASK_LOG}") 2>&1
fi

pipeline_alert_init "Stage 2 steps 1-4 ${sample}" "${_TASK_LOG:-}"

echo "============================================================"
echo "[$(date '+%F %T')] Stage 2 -- Steps 1-4"
echo "  TASK_ID    : ${TASK_ID}"
echo "  sample     : ${sample}  (cond=${cond}  rep=${rep})"
echo "  BATCH_DIR  : ${BATCH_DIR}"
echo "  THREADS    : ${SAMPLE_THREADS}"
echo "  START_STEP : ${START_STEP}"
echo "  HOST       : $(hostname)"
echo "============================================================"

clean_r1="clean_fastq/${sample}_R1.clean.fastq.gz"
clean_r2="clean_fastq/${sample}_R2.clean.fastq.gz"
if (( START_STEP == 4 )) && [[ ! -s "$clean_r1" || ! -s "$clean_r2" ]]; then
  echo "[$(date '+%F %T')] START_STEP=4 requested, but clean FASTQ is missing for ${sample}; rerunning from Step 2."
  START_STEP=2
fi

get_raw_fastq() {
  local s=$1 e=$2
  if [[ -f "samples/${s}/fastq/${s}_${e}.fastq.gz" ]]; then
    echo "samples/${s}/fastq/${s}_${e}.fastq.gz"
  elif [[ -f "samples/${s}/fastq/${s}_${e}.fastq" ]]; then
    echo "samples/${s}/fastq/${s}_${e}.fastq"
  else
    echo "ERROR: Missing samples/${s}/fastq/${s}_${e}.fastq.gz" >&2
    exit 1
  fi
}

FASTP_ATAC_8_SAMPLES=( SRR18290746 SRR18290747 SRR18290748 SRR18290749 )
FASTP_FRONT_TRIM="${FASTP_FRONT_TRIM:-0}"
FASTP_LENGTH_REQUIRED="${FASTP_LENGTH_REQUIRED:-20}"

# =============================================================================
# 1. FastQC (raw)
# =============================================================================
if (( START_STEP <= 1 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 1: FastQC (raw)  sample=${sample}"
  mkdir -p qc/raw
  R1=$(get_raw_fastq "$sample" 1)
  R2=$(get_raw_fastq "$sample" 2)
  fastqc -t "${SAMPLE_THREADS}" "$R1" "$R2" -o qc/raw --noextract
  echo "[$(date '+%F %T')] Step 1 done"
fi

# =============================================================================
# 2. fastp
# =============================================================================
if (( START_STEP <= 2 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 2: fastp  sample=${sample}"
  mkdir -p clean_fastq qc/fastp
  R1=$(get_raw_fastq "$sample" 1)
  R2=$(get_raw_fastq "$sample" 2)
  if [[ " ${FASTP_ATAC_8_SAMPLES[*]} " == *" ${sample} "* || "${FASTP_FRONT_TRIM}" == "0" ]]; then
    fastp \
      -i "$R1" \
      -I "$R2" \
      -o clean_fastq/"${sample}"_R1.clean.fastq.gz \
      -O clean_fastq/"${sample}"_R2.clean.fastq.gz \
      -f 0 \
      --detect_adapter_for_pe \
      --cut_mean_quality 20 \
      --length_required "${FASTP_LENGTH_REQUIRED}" \
      -w "${SAMPLE_THREADS}" \
      -h qc/fastp/"${sample}".html \
      -j qc/fastp/"${sample}".json
  else
    fastp \
      -i "$R1" \
      -I "$R2" \
      -o clean_fastq/"${sample}"_R1.clean.fastq.gz \
      -O clean_fastq/"${sample}"_R2.clean.fastq.gz \
      --cut_tail --cut_mean_quality 20 -f "${FASTP_FRONT_TRIM}" --detect_adapter_for_pe -D --length_required "${FASTP_LENGTH_REQUIRED}" \
      -w "${SAMPLE_THREADS}" \
      -h qc/fastp/"${sample}".html \
      -j qc/fastp/"${sample}".json
  fi
  if [[ ! -s "$clean_r1" || ! -s "$clean_r2" ]]; then
    echo "ERROR: fastp did not create cleaned FASTQ files for ${sample}" >&2
    exit 1
  fi
  if [[ "$(gzip -dc "$clean_r1" 2>/dev/null | sed -n '1,4p' | wc -l)" -eq 0 || "$(gzip -dc "$clean_r2" 2>/dev/null | sed -n '1,4p' | wc -l)" -eq 0 ]]; then
    echo "ERROR: fastp produced empty cleaned FASTQ files for ${sample}; adjust FASTP_FRONT_TRIM/FASTP_LENGTH_REQUIRED." >&2
    exit 1
  fi
  echo "[$(date '+%F %T')] Step 2 done"
fi

# =============================================================================
# 3. FastQC (clean)
# =============================================================================
if (( START_STEP <= 3 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 3: FastQC (clean)  sample=${sample}"
  mkdir -p qc/clean
  fastqc -t "${SAMPLE_THREADS}" \
    "$clean_r1" \
    "$clean_r2" \
    -o qc/clean --noextract
  echo "[$(date '+%F %T')] Step 3 done"
fi

# =============================================================================
# 4. bowtie2 -> sorted bam
# =============================================================================
if (( START_STEP <= 4 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 4: bowtie2 -> sorted BAM  sample=${sample}"
  if [[ ! -f "${GENOME_INDEX}.1.bt2" ]]; then
    echo "ERROR: Bowtie2 index not found: ${GENOME_INDEX}" >&2
    exit 1
  fi
  mkdir -p bam
  bowtie2 -x "${GENOME_INDEX}" \
    -1 "$clean_r1" \
    -2 "$clean_r2" \
    -p "${SAMPLE_THREADS}" \
  | samtools view -b -q 30 \
  | samtools sort -@ "${SAMPLE_THREADS}" -o bam/"${sample}".sorted.bam
  samtools index bam/"${sample}".sorted.bam
  echo "  BAM: bam/${sample}.sorted.bam  ($(du -sh "bam/${sample}.sorted.bam" | cut -f1))"
  echo "[$(date '+%F %T')] Step 4 done"
fi

echo ""
echo "[$(date '+%F %T')] Stage 2 complete: ${sample}  (task ${TASK_ID})"
