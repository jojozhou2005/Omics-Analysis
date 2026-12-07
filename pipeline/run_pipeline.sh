#!/bin/bash -l
# ATAC-seq pipeline steps 5+: replicate merge -> MACS2 -> TOBIAS
#
# Normally submitted via submit_pipeline.sh (Stage 3). Can also be run standalone:
#   qsub -v BATCH_DIR=/path/to/batch,START_STEP=5 pipeline/run_pipeline.sh
#
# Environment variables (pass via qsub -v):
#   BATCH_DIR     Batch working directory (must contain samples.tsv, bam/, peaks/)
#   START_STEP    Step to start from (0 = run all, default 0); Stage 3 passes 5
#   LOG_DIR       Log directory (set automatically by submit_pipeline.sh)
#   GENOME_FA     Reference genome FASTA
#   BLACKLIST     Blacklist BED file
#   MOTIF         JASPAR motif file
#
#$ -P cepinet
#$ -cwd
#$ -N ATAC_pipeline
# (notification address removed; mail goes to the submitting user)
#$ -m abe
#$ -pe smp 16
#$ -l mem_per_core=8G
#$ -l h_rt=32:00:00
#$ -j y
#$ -o batch_pipeline.log


# Activate conda (required for TOBIAS)
if [[ -f /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh ]]; then
  source /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh
  export PYTHONNOUSERSITE=1
  conda activate /projectnb/cepinet/users/jytu/conda_envs/tobias_shared
fi

set -euo pipefail

# Load modules on the cluster
if [[ -n "${NSLOTS:-}" ]] && command -v module &>/dev/null; then
  module load samtools bowtie2 fastqc fastp 2>/dev/null || true
  module load macs2 bedtools 2>/dev/null || true
fi

# =============================================================================
# 0. Basic variables
# =============================================================================
THREADS="${NSLOTS:-8}"
GENOME_INDEX="${GENOME_INDEX:-/projectnb/cepinet/users/joeisgod/ATAC_pipeline/fixed_pipeline/refs/hg38/bowtie2_index/hg38}"
GENOME_FA="${GENOME_FA:-$PWD/fixed_pipeline/refs/hg38/hg38.fa}"
BLACKLIST="${BLACKLIST:-$PWD/fixed_pipeline/refs/hg38/hg38-blacklist.v2.bed}"
MOTIF="${MOTIF:-$PWD/fixed_pipeline/refs/hg38/motif.jaspar}"
START_STEP="${START_STEP:-0}"
PARALLEL_SAMPLES=2

# When qsub -cwd, the working directory is the project root; do not use SCRIPT_DIR (qsub will copy the script to spool causing path errors)
BATCH_DIR="${BATCH_DIR:?ERROR: BATCH_DIR must be set (pass via qsub -v or export)}"
cd "$BATCH_DIR"

_ST3_LIB="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/stage3_steps_lib.sh"
# shellcheck source=stage3_steps_lib.sh
source "${_ST3_LIB}"

# =============================================================================
# Per-job log (active when LOG_DIR is set by the orchestrator)
# =============================================================================
if [[ -n "${LOG_DIR:-}" ]]; then
    mkdir -p "${LOG_DIR}"
    _TASK_LOG="${LOG_DIR}/steps5plus_$(date '+%Y%m%d_%H%M%S').log"
    exec > >(tee -a "${_TASK_LOG}") 2>&1
fi

echo "============================================================"
echo "[$(date '+%F %T')] Stage 3 -- Steps ${START_STEP}+"
echo "  BATCH_DIR  : ${BATCH_DIR}"
echo "  START_STEP : ${START_STEP}"
echo "  THREADS    : ${THREADS}"
echo "  HOST       : $(hostname)"
echo "============================================================"

# Threads per FastQC/fastp/bowtie2 job when PARALLEL_SAMPLES>1 (override with SAMPLE_THREADS=...)
if [[ -n "${SAMPLE_THREADS:-}" ]]; then
  :
elif (( PARALLEL_SAMPLES > 1 )); then
  SAMPLE_THREADS=$(( THREADS / PARALLEL_SAMPLES ))
  (( SAMPLE_THREADS < 1 )) && SAMPLE_THREADS=1
else
  SAMPLE_THREADS=$THREADS
fi

if [[ ! -f samples.tsv ]]; then
  echo "sample_id	condition	replicate" > samples.tsv
  rep=1
  for d in samples/*/; do
    [[ -d "$d" ]] || continue
    s=$(basename "$d")
    if [[ -f "samples/${s}/fastq/${s}_1.fastq" || -f "samples/${s}/fastq/${s}_1.fastq.gz" ]]; then
      echo -e "${s}\tcond1\t${rep}" >> samples.tsv
      (( rep++ )) || true
    fi
  done
  echo "Auto-generated samples.tsv from samples/"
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

# Run a function once per data row in samples.tsv (skip header). Last line is
# read even if the file has no trailing newline. If PARALLEL_SAMPLES>1, run
# samples in parallel subshells (set SAMPLE_THREADS / qsub slots accordingly).
for_each_sample() {
  local fn=$1
  local _pids=() sample cond rep
  while IFS=$'\t' read -r sample cond rep || [[ -n "${sample:-}" ]]; do
    [[ -z "${sample:-}" ]] && continue
    if (( PARALLEL_SAMPLES > 1 )); then
      ( "$fn" "$sample" ) & _pids+=($!)
    else
      "$fn" "$sample"
    fi
  done < <(tail -n +2 samples.tsv)
  if (( PARALLEL_SAMPLES > 1 )); then
    local _pid
    for _pid in "${_pids[@]}"; do wait "$_pid" || exit 1; done
  fi
}

# =============================================================================
# 1. FastQC (raw)
# =============================================================================
if (( START_STEP <= 1 )); then
  mkdir -p qc/raw
  _step1_fastqc_raw() {
    local sample=$1
    local R1 R2
    R1=$(get_raw_fastq "$sample" 1)
    R2=$(get_raw_fastq "$sample" 2)
    fastqc -t "${SAMPLE_THREADS}" "$R1" "$R2" -o qc/raw --noextract
  }
  for_each_sample _step1_fastqc_raw
  unset -f _step1_fastqc_raw
fi

# Only use fastp with "only remove the first 16bp, minimum length 20" for these 4 samples; use original parameters for the rest
FASTP_ATAC_8_SAMPLES=( SRR18290746 SRR18290747 SRR18290748 SRR18290749 )
FASTP_FRONT_TRIM="${FASTP_FRONT_TRIM:-0}"
FASTP_LENGTH_REQUIRED="${FASTP_LENGTH_REQUIRED:-20}"

# =============================================================================
# 2. fastp (do not overwrite raw, output to clean_fastq)
# =============================================================================
if (( START_STEP <= 2 )); then
  mkdir -p clean_fastq qc/fastp
  _step2_fastp() {
    local sample=$1
    local R1 R2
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
    if [[ "$(gzip -dc "clean_fastq/${sample}_R1.clean.fastq.gz" 2>/dev/null | sed -n '1,4p' | wc -l)" -eq 0 || "$(gzip -dc "clean_fastq/${sample}_R2.clean.fastq.gz" 2>/dev/null | sed -n '1,4p' | wc -l)" -eq 0 ]]; then
        echo "ERROR: fastp produced empty cleaned FASTQ files for ${sample}; adjust FASTP_FRONT_TRIM/FASTP_LENGTH_REQUIRED." >&2
        exit 1
    fi
  }
  for_each_sample _step2_fastp
  unset -f _step2_fastp
fi

# =============================================================================
# 3. FastQC (clean)
# =============================================================================
if (( START_STEP <= 3 )); then
  mkdir -p qc/clean
  _step3_fastqc_clean() {
    local sample=$1
    fastqc -t "${SAMPLE_THREADS}" \
      clean_fastq/"${sample}"_R1.clean.fastq.gz \
      clean_fastq/"${sample}"_R2.clean.fastq.gz \
      -o qc/clean --noextract
  }
  for_each_sample _step3_fastqc_clean
  unset -f _step3_fastqc_clean
fi

# =============================================================================
# 4. bowtie2 -> sorted bam
# =============================================================================
if (( START_STEP <= 4 )); then
  if [[ ! -f "${GENOME_INDEX}.1.bt2" ]]; then
    echo "ERROR: Bowtie2 index not found: ${GENOME_INDEX}" >&2
    echo "  Expected files like: ${GENOME_INDEX}.1.bt2, ${GENOME_INDEX}.2.bt2, ..." >&2
    echo "  Build index with: fixed_pipeline/scripts/build_bowtie2_index.sh (or set GENOME_INDEX)" >&2
    exit 1
  fi
  mkdir -p bam
  _step4_bowtie2() {
    local sample=$1
    bowtie2 -x "${GENOME_INDEX}" \
      -1 clean_fastq/"${sample}"_R1.clean.fastq.gz \
      -2 clean_fastq/"${sample}"_R2.clean.fastq.gz \
      -p "${SAMPLE_THREADS}" \
    | samtools view -b -q 30 \
    | samtools sort -@ "${SAMPLE_THREADS}" -o bam/"${sample}".sorted.bam
    samtools index bam/"${sample}".sorted.bam
  }
  for_each_sample _step4_bowtie2
  unset -f _step4_bowtie2
fi

# =============================================================================
# 5. replicate merge (by condition, from samples.tsv)
# =============================================================================
if (( START_STEP <= 5 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 5: replicate merge by condition"
  mkdir -p bam/merged
  for cond in $(cut -f2 samples.tsv | tail -n +2 | sort -u); do
    stage3_step5_merge_one "$cond"
  done
  echo "[$(date '+%F %T')] Step 5 done"
fi

# =============================================================================
# 6. MACS2 call peaks (condition level)
# =============================================================================
if (( START_STEP <= 6 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 6: MACS2 call peaks (by condition)"
  for cond in $(cut -f2 samples.tsv | tail -n +2 | sort -u); do
    stage3_step6_macs_one "$cond"
  done
  echo "[$(date '+%F %T')] Step 6 done"
fi

# =============================================================================
# 7 + 7b — union peaks + per-study merged peaks
# =============================================================================
if (( START_STEP <= 7 )); then
  if [[ ! -f study_pairs.tsv ]]; then
    echo "ERROR: study_pairs.tsv not found. Create it to define study/condition pairs." >&2
    exit 1
  fi
  stage3_step7_union_and_study_peaks
fi

# =============================================================================
# 8. TOBIAS ATACorrect (per study, using study-specific merged peaks)
# =============================================================================
if (( START_STEP <= 8 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 8: TOBIAS ATACorrect"
  if [[ ! -f study_pairs.tsv ]]; then
    echo "ERROR: study_pairs.tsv not found." >&2
    exit 1
  fi
  while IFS=$'\t' read -r study c1 c2 || [[ -n "${study:-}" ]]; do
    [[ "$study" == "study_id" ]] && continue
    [[ -z "${study:-}" ]] && continue
    peaks_bed="peaks/by_study/${study}/merged_peaks.bed"
    [[ ! -s "$peaks_bed" ]] && continue
    for cond in $c1 $c2; do
      [[ -z "$cond" ]] && continue
      stage3_step8_atacorrect_one "$study" "$cond"
    done
  done < study_pairs.tsv
  echo "[$(date '+%F %T')] Step 8 done"
fi

# =============================================================================
# 9. TOBIAS FootprintScores (per study, strict regions)
# =============================================================================
if (( START_STEP <= 9 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 9: TOBIAS FootprintScores"
  if [[ ! -f study_pairs.tsv ]]; then
    echo "ERROR: study_pairs.tsv not found." >&2
    exit 1
  fi
  while IFS=$'\t' read -r study c1 c2 || [[ -n "${study:-}" ]]; do
    [[ "$study" == "study_id" ]] && continue
    [[ -z "${study:-}" ]] && continue
    strict_bed="peaks/by_study/${study}/merged_peaks.strict.bed"
    [[ ! -s "$strict_bed" ]] && continue
    for cond in $c1 $c2; do
      [[ -z "$cond" ]] && continue
      stage3_step9_footprint_one "$study" "$cond"
    done
  done < study_pairs.tsv
  echo "[$(date '+%F %T')] Step 9 done"
fi

# =============================================================================
# 10. TOBIAS BINDetect (per study, only for condition pairs)
# =============================================================================
if (( START_STEP <= 10 )); then
  echo ""
  echo "[$(date '+%F %T')] Step 10: TOBIAS BINDetect"
  if [[ ! -f study_pairs.tsv ]]; then
    echo "ERROR: study_pairs.tsv not found." >&2
    exit 1
  fi
  while IFS=$'\t' read -r study c1 c2 || [[ -n "${study:-}" ]]; do
    [[ "$study" == "study_id" ]] && continue
    [[ -z "${study:-}" ]] && continue
    [[ -z "$c2" ]] && echo "[SKIP] BINDetect: study $study has no pair, skipping" && continue
    stage3_step10_bindetect_one "$study" "$c1" "$c2"
  done < study_pairs.tsv
  echo "[$(date '+%F %T')] Step 10 done"
fi

echo ""
echo "[$(date '+%F %T')] Stage 3 complete  BATCH_DIR=${BATCH_DIR}  START_STEP=${START_STEP}"
