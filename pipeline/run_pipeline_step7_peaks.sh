#!/bin/bash -l
# Stage 3 Step 7 — union + Step 7b per-study peaks (single job).
#
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s7_peaks
#$ -pe smp 4
#$ -l mem_per_core=8G
#$ -l h_rt=16:00:00
#$ -j y
#$ -o batch_step7_peaks.log

if [[ -f /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh ]]; then
  source /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh
  conda activate /projectnb/cepinet/users/jytu/conda_envs/tobias_shared
fi
set -Eeuo pipefail
if [[ -n "${NSLOTS:-}" ]] && command -v module &>/dev/null; then
  module load bedtools 2>/dev/null || true
fi

BATCH_DIR="${BATCH_DIR:?}"
cd "$BATCH_DIR"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=pipeline_alerts.sh
source "${SCRIPT_DIR}/pipeline_alerts.sh"

if [[ -n "${LOG_DIR:-}" ]]; then
  mkdir -p "${LOG_DIR}"
  _TASK_LOG="${LOG_DIR}/step7_$(date '+%Y%m%d_%H%M%S').log"
  exec > >(tee -a "${_TASK_LOG}") 2>&1
fi

pipeline_alert_init "Stage 3 step 7 peaks" "${_TASK_LOG:-}"

echo "============================================================"
echo "[$(date '+%F %T')] Step 7 peaks  BATCH_DIR=${BATCH_DIR}"
echo "============================================================"

# shellcheck source=stage3_steps_lib.sh
source "${SCRIPT_DIR}/stage3_steps_lib.sh"

stage3_step7_union_and_study_peaks

echo "[$(date '+%F %T')] Step 7 peaks done"
