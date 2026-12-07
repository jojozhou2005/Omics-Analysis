#!/bin/bash -l
# Stage 3 Step 10 — one task = TOBIAS BINDetect for one paired study (bindetect_studies.tsv).
#
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s10_bin
#$ -t 1-1
#$ -pe smp 16
#$ -l mem_per_core=8G
#$ -l h_rt=32:00:00
#$ -j y
#$ -o batch_step10_bindetect.log

export OPENBLAS_CORETYPE="${OPENBLAS_CORETYPE:-Haswell}"
export MKL_ENABLE_INSTRUCTIONS="${MKL_ENABLE_INSTRUCTIONS:-AVX2}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"

if [[ -f /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh ]]; then
  source /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh
  export PYTHONNOUSERSITE=1
  conda activate /projectnb/cepinet/users/jytu/conda_envs/tobias_shared
fi
set -Eeuo pipefail

BATCH_DIR="${BATCH_DIR:?}"
STAGE3_META_DIR="${STAGE3_META_DIR:?}"
cd "$BATCH_DIR"

TASK_ID="${SGE_TASK_ID:?}"
TASK_FILE="${STAGE3_META_DIR}/bindetect_studies.tsv"
IFS=$'\t' read -r study c1 c2 < <(sed -n "${TASK_ID}p" "$TASK_FILE")
if [[ -z "${study:-}" || -z "${c1:-}" || -z "${c2:-}" ]]; then
  echo "ERROR: no study/c1/c2 for SGE_TASK_ID=${TASK_ID} in ${TASK_FILE}" >&2
  exit 1
fi

if [[ -n "${LOG_DIR:-}" ]]; then
  mkdir -p "${LOG_DIR}"
  _TASK_LOG="${LOG_DIR}/task_${TASK_ID}_${study}.log"
  exec > >(tee -a "${_TASK_LOG}") 2>&1
fi

echo "============================================================"
echo "[$(date '+%F %T')] Step 10 BINDetect  TASK_ID=${TASK_ID}  study=${study}"
echo "============================================================"
echo "HOST=$(hostname)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE}"
echo "MKL_ENABLE_INSTRUCTIONS=${MKL_ENABLE_INSTRUCTIONS}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=pipeline_alerts.sh
source "${SCRIPT_DIR}/pipeline_alerts.sh"
# shellcheck source=stage3_steps_lib.sh
source "${SCRIPT_DIR}/stage3_steps_lib.sh"

pipeline_alert_init "Stage 3 step 10 BINDetect ${study}" "${_TASK_LOG:-}"

stage3_step10_bindetect_one "$study" "$c1" "$c2"

RESULT="$(stage3_bindetect_outdir "$study" "$c1" "$c2")/bindetect_results.txt"
if [[ ! -s "$RESULT" ]]; then
  echo "ERROR: BINDetect finished without creating ${RESULT}" >&2
  exit 1
fi

echo "[$(date '+%F %T')] Step 10 BINDetect done  ${study}"
