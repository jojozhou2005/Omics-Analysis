#!/bin/bash -l
# 批量去掉 postprocess 里重复的 peak_id 列（chr:start-end），保留 chr/start/end
# Usage: cd /projectnb/cepinet/users/jytu/ATAC_pipeline && qsub tobias_postprocess/run_strip_peak_id_postprocess.sh
#
#$ -P cepinet
#$ -cwd
#$ -N strip_peak_id
#$ -pe smp 1
#$ -l mem_per_core=16G
#$ -l h_rt=4:00:00
#$ -j y
#$ -o strip_peak_id_postprocess.log
#$ -e strip_peak_id_postprocess.err

set -uo pipefail

export PYTHONUNBUFFERED=1

PROJECT_DIR="/projectnb/cepinet/users/jytu/ATAC_pipeline"
BATCH_DIR="${PROJECT_DIR}/batch/batch_20260208_162958"
PYTHON="/projectnb/cepinet/users/jytu/conda_envs/tobias_shared/bin/python"
STRIP="${PROJECT_DIR}/tobias_postprocess/strip_peak_id_column.py"

cd "$PROJECT_DIR"

if [[ -f /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh ]]; then
  source /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh
  conda activate /projectnb/cepinet/users/jytu/conda_envs/tobias_shared
fi

if [[ ! -d "${BATCH_DIR}/tobias/by_study" ]]; then
  echo "ERROR: ${BATCH_DIR}/tobias/by_study not found." >&2
  exit 1
fi

"$PYTHON" "$STRIP" --tobias-root "${BATCH_DIR}/tobias" --glob 'TFBSlog2FCsum*.txt'
