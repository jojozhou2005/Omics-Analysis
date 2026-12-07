#!/bin/bash -l
# Stage 3 Step 5 — one array task = merge BAMs for one condition (see conditions.list).
# Set: BATCH_DIR, STAGE3_META_DIR, LOG_DIR (optional). Uses SGE_TASK_ID as 1-based index.
#
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s5_merge
#$ -t 1-1
#$ -pe smp 8
#$ -l mem_per_core=8G
#$ -l h_rt=32:00:00
#$ -j y
#$ -o batch_step5_merge.log

if [[ -f /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh ]]; then
  source /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh
  conda activate /projectnb/cepinet/users/jytu/conda_envs/tobias_shared
fi
set -Eeuo pipefail
if [[ -n "${NSLOTS:-}" ]] && command -v module &>/dev/null; then
  module load samtools 2>/dev/null || true
fi

THREADS="${NSLOTS:-8}"
export THREADS
BATCH_DIR="${BATCH_DIR:?}"
STAGE3_META_DIR="${STAGE3_META_DIR:?}"
cd "$BATCH_DIR"

TASK_ID="${SGE_TASK_ID:?}"
COND_LIST="${STAGE3_META_DIR}/conditions.list"
cond=$(sed -n "${TASK_ID}p" "$COND_LIST")
if [[ -z "${cond}" ]]; then
  echo "ERROR: no condition for SGE_TASK_ID=${TASK_ID} in ${COND_LIST}" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=stage3_steps_lib.sh
source "${SCRIPT_DIR}/stage3_steps_lib.sh"
# shellcheck source=pipeline_alerts.sh
source "${SCRIPT_DIR}/pipeline_alerts.sh"

if [[ -n "${LOG_DIR:-}" ]]; then
  mkdir -p "${LOG_DIR}"
  _TASK_LOG="${LOG_DIR}/task_${TASK_ID}_$(stage3_safe_name "$cond").log"
  exec > >(tee -a "${_TASK_LOG}") 2>&1
fi

pipeline_alert_init "Stage 3 step 5 merge ${cond}" "${_TASK_LOG:-}"

echo "============================================================"
echo "[$(date '+%F %T')] Step 5 merge  TASK_ID=${TASK_ID}  cond=${cond}"
echo "============================================================"

stage3_step5_merge_one "$cond"

echo "[$(date '+%F %T')] Step 5 merge done  cond=${cond}"
