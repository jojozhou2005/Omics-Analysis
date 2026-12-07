#!/bin/bash -l
# Stage 3 Step 9 — one task = TOBIAS FootprintScores for one (study, condition).
#
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s9_fp
#$ -t 1-1
#$ -pe smp 2
#$ -l mem_per_core=8G
#$ -l h_rt=32:00:00
#$ -j y
#$ -o batch_step9_footprint.log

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
TASK_FILE="${STAGE3_META_DIR}/study_cond_tasks.tsv"
IFS=$'\t' read -r study cond < <(sed -n "${TASK_ID}p" "$TASK_FILE")
if [[ -z "${study:-}" || -z "${cond:-}" ]]; then
  echo "ERROR: no study/cond for SGE_TASK_ID=${TASK_ID} in ${TASK_FILE}" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=stage3_steps_lib.sh
source "${SCRIPT_DIR}/stage3_steps_lib.sh"
# shellcheck source=pipeline_alerts.sh
source "${SCRIPT_DIR}/pipeline_alerts.sh"

if [[ -n "${LOG_DIR:-}" ]]; then
  mkdir -p "${LOG_DIR}"
  _TASK_LOG="${LOG_DIR}/task_${TASK_ID}_${study}_$(stage3_safe_name "$cond").log"
  exec > >(tee -a "${_TASK_LOG}") 2>&1
fi

pipeline_alert_init "Stage 3 step 9 FootprintScores ${study}/${cond}" "${_TASK_LOG:-}"

echo "============================================================"
echo "[$(date '+%F %T')] Step 9 FootprintScores  TASK_ID=${TASK_ID}  study=${study}  cond=${cond}"
echo "============================================================"

stage3_step9_footprint_one "$study" "$cond"

echo "[$(date '+%F %T')] Step 9 FootprintScores done  ${study}/${cond}"
