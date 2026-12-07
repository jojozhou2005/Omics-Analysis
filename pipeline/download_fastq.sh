#!/bin/bash -l
#$ -P cepinet
#$ -N sra_download
#$ -cwd
#$ -pe smp 8
#$ -l h_rt=04:00:00
#$ -l mem_per_core=4G
# Scheduler email is configured by the submit wrapper or PIPELINE_ALERT_EMAIL.
#$ -j y
#$ -t 1-6
#$ -tc 6
#$ -o download_fastq.log
#$ -e download_fastq.err

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=pipeline_alerts.sh
source "${SCRIPT_DIR}/pipeline_alerts.sh"

module purge
module load sratoolkit
module load pigz
# ======================
# Variables
# ======================
PIPELINE_ROOT="${PIPELINE_ROOT:?ERROR: PIPELINE_ROOT must be set (pass via qsub -v or export)}"
SRR_LIST="${SRR_LIST:?ERROR: SRR_LIST must be set (pass via qsub -v or export)}"

SRR=$(sed -n "${SGE_TASK_ID}p" ${SRR_LIST} || true)
[[ -z "$SRR" ]] && exit 0
pipeline_alert_init "Stage 1 download ${SRR}"

SAMPLE_DIR=${PIPELINE_ROOT}/samples/${SRR}
RAW_DIR=${SAMPLE_DIR}/raw
FASTQ_DIR=${SAMPLE_DIR}/fastq

mkdir -p ${RAW_DIR} ${FASTQ_DIR}

# Prefetch output path: ${RAW_DIR}/${SRR}/${SRR}.sra
SRA_FILE=${RAW_DIR}/${SRR}/${SRR}.sra

# ======================
# Step 1: Prefetch (only download when SRA does not exist)
# ======================
if [[ -f "${SRA_FILE}" ]]; then
  echo "[$(date)] SRA already exists: ${SRA_FILE}, skip prefetch"
else
  echo "[$(date)] Start prefetch ${SRR}"
  prefetch \
    ${SRR} \
    --output-directory ${RAW_DIR} \
    --max-size 200G
fi

# ======================
# Step 2: fasterq-dump
# ======================
TMPDIR_LOCAL=${SAMPLE_DIR}/.sra_tmp_${JOB_ID:-$$}_${SGE_TASK_ID:-0}
mkdir -p ${TMPDIR_LOCAL}

echo "[$(date)] Using temp dir: ${TMPDIR_LOCAL}"

fasterq-dump \
  "${SRA_FILE}" \
  --split-3 \
  --threads 8 \
  --bufsize 1000MB \
  --curcache 10000MB \
  --temp ${TMPDIR_LOCAL} \
  --outdir ${FASTQ_DIR}

# --split-3 (was --split-files, changed 2026-11-06): mates of complete spots go to
# _1/_2 and reads whose mate is missing go to ${SRR}.fastq. Datasets trimmed before
# upload (e.g. GSE227605 SRR23900467) keep only one mate in some spots; --split-files
# put those in _1 and left R1/R2 out of sync, so fastp stopped with
# "input files don't contain identical amount of reads".
if [[ -f ${FASTQ_DIR}/${SRR}_1.fastq && -f ${FASTQ_DIR}/${SRR}_2.fastq && -f ${FASTQ_DIR}/${SRR}.fastq ]]; then
  mkdir -p ${FASTQ_DIR}/unpaired
  echo "[$(date)] $(( $(wc -l < ${FASTQ_DIR}/${SRR}.fastq) / 4 )) unpaired reads moved to fastq/unpaired/"
  mv ${FASTQ_DIR}/${SRR}.fastq ${FASTQ_DIR}/unpaired/ && pigz -p 4 ${FASTQ_DIR}/unpaired/${SRR}.fastq
fi
if [[ -f ${FASTQ_DIR}/${SRR}_1.fastq && -f ${FASTQ_DIR}/${SRR}_2.fastq ]]; then
  N1=$(( $(wc -l < ${FASTQ_DIR}/${SRR}_1.fastq) / 4 )); N2=$(( $(wc -l < ${FASTQ_DIR}/${SRR}_2.fastq) / 4 ))
  if [[ $N1 -ne $N2 ]]; then echo "[$(date)] ERROR: ${SRR} R1 ${N1} != R2 ${N2} reads" >&2; exit 1; fi
  echo "[$(date)] ${N1} read pairs"
fi

shopt -s nullglob
FASTQS=(${FASTQ_DIR}/*.fastq)
if [ ${#FASTQS[@]} -gt 0 ]; then
  echo "[$(date)] Compressing ${#FASTQS[@]} fastq file(s) with pigz"
  pigz -p 4 "${FASTQS[@]}"
else
  echo "[$(date)] WARNING: No .fastq in ${FASTQ_DIR}, skip pigz"
fi
shopt -u nullglob

rm -rf ${TMPDIR_LOCAL}

# ======================
# Step 4: 简单校验
# ======================
ls -lh ${FASTQ_DIR}

echo "[$(date)] Finished ${SRR}"
