#!/bin/bash -l
# TOBIAS postprocess: run on a compute node; produces up/down TF×CRE matrices
# Prerequisite: TOBIAS BINDetect finished (run_pipeline.sh Step 10)
# Usage:
#   qsub with batch dir (recommended):
#     cd /projectnb/cepinet/users/jytu/ATAC_pipeline && qsub -v BATCH_DIR=/path/to/batch_A tobias_postprocess/run_tobias_postprocess.sh
#   or on a compute node, first argument:
#     bash tobias_postprocess/run_tobias_postprocess.sh /path/to/batch_A
#   If BATCH_DIR is unset and no argument is given, BATCH_DIR_DEFAULT below is used.
#
#$ -P cepinet
#$ -cwd
#$ -N tobias_postprocess
# (notification address removed; mail goes to the submitting user)
#$ -m abe
#$ -pe smp 4
#$ -l mem_per_core=8G
#$ -l h_rt=18:00:00
#$ -j y
#$ -o tobias_postprocess_postprocess.log
#$ -e tobias_postprocess_postprocess.err

set -uo pipefail

export PYTHONUNBUFFERED=1

PROJECT_DIR="/projectnb/cepinet/users/jytu/ATAC_pipeline"
BATCH_DIR_DEFAULT="${PROJECT_DIR}/batch/batch_20260423_161857"
if [[ -n "${1:-}" ]]; then
  BATCH_DIR="$1"
fi
BATCH_DIR="${BATCH_DIR:-$BATCH_DIR_DEFAULT}"
if [[ -d "$BATCH_DIR" ]]; then
  BATCH_DIR="$(readlink -f "$BATCH_DIR")"
fi
PYTHON="/projectnb/cepinet/users/jytu/conda_envs/tobias_shared/bin/python"

# Activate conda
if [[ -f /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh ]]; then
  source /share/pkg.8/miniconda/24.5.0/install/etc/profile.d/conda.sh
  conda activate /projectnb/cepinet/users/jytu/conda_envs/tobias_shared
fi

cd "$PROJECT_DIR"

if [[ ! -d "$BATCH_DIR" ]]; then
  echo "ERROR: BATCH_DIR is not a directory: ${BATCH_DIR}" >&2
  echo "Set BATCH_DIR via: qsub -v BATCH_DIR=/path/to/batch ... or: bash $0 /path/to/batch" >&2
  exit 1
fi

echo "BATCH_DIR=${BATCH_DIR}"

if [[ ! -f "${BATCH_DIR}/study_pairs.tsv" ]]; then
  echo "ERROR: ${BATCH_DIR}/study_pairs.tsv not found." >&2
  exit 1
fi

MAX_JOBS="${NSLOTS:-8}"

declare -a bg_pids=()
declare -a bg_studies=()
failed_studies=()

slug() {
  printf '%s' "$1" | sed -E 's/[^[:alnum:]._-]+/_/g; s/^_+//; s/_+$//'
}

study_pair_count() {
  local study="$1"
  awk -F'\t' -v study="$study" '
    $1 == study && $3 != "" { n++ }
    END { print n + 0 }
  ' "${BATCH_DIR}/study_pairs.tsv"
}

bindetect_dir_for_pair() {
  local study="$1" c1="$2" c2="$3"
  local base="${BATCH_DIR}/tobias/by_study/${study}/BINDetect"
  local n_pairs
  n_pairs="$(study_pair_count "$study")"
  if (( n_pairs > 1 )); then
    printf '%s/%s_vs_%s' "$base" "$(slug "$c2")" "$(slug "$c1")"
  else
    printf '%s' "$base"
  fi
}

run_study() {
  local label="$1" bindetect="$2" peaks_arg="$3"
  echo "[RUN] ${label}"
  $PYTHON tobias_postprocess/main.py \
    --bindetect-dir "$bindetect" \
    --study-name "$label" \
    $peaks_arg
}

wait_for_slot() {
  while [[ ${#bg_pids[@]} -ge $MAX_JOBS ]]; do
    local pid="${bg_pids[0]}"
    local study="${bg_studies[0]}"
    bg_pids=("${bg_pids[@]:1}")
    bg_studies=("${bg_studies[@]:1}")
    if ! wait "$pid"; then
      echo "[FAIL] ${study}" >&2
      failed_studies+=("$study")
    else
      echo "[DONE] ${study}"
    fi
  done
}

echo "=== TOBIAS postprocess: TF×CRE matrices (=${MAX_JOBS}) ==="
while IFS=$'\t' read -r study c1 c2; do
  [[ "$study" == "study_id" ]] && continue
  [[ -z "$study" ]] && continue
  [[ -z "$c2" ]] && echo "[SKIP] ${study}: no condition pair" && continue

  bindetect="$(bindetect_dir_for_pair "$study" "$c1" "$c2")"
  if [[ ! -f "${bindetect}/bindetect_results.txt" ]]; then
    echo "[SKIP] ${study} ${c2} vs ${c1}: bindetect_results.txt not found"
    continue
  fi

  peaks_bed="${BATCH_DIR}/peaks/by_study/${study}/merged_peaks.noChrM.bed"
  peaks_arg=""
  [[ -s "$peaks_bed" ]] && peaks_arg="--peaks $peaks_bed"

  label="$study"
  if (( "$(study_pair_count "$study")" > 1 )); then
    label="${study}_$(slug "$c2")_vs_$(slug "$c1")"
  fi

  wait_for_slot
  run_study "$label" "$bindetect" "$peaks_arg" &
  bg_pids+=($!)
  bg_studies+=("$label")
done < "${BATCH_DIR}/study_pairs.tsv"

for i in "${!bg_pids[@]}"; do
  pid="${bg_pids[$i]}"
  study="${bg_studies[$i]}"
  if ! wait "$pid"; then
    echo "[FAIL] ${study}" >&2
    failed_studies+=("$study")
  else
    echo "[DONE] ${study}"
  fi
done

echo ""
echo "Done. Outputs under tobias/by_study/<study>/BINDetect/postprocess/"

if [[ ${#failed_studies[@]} -gt 0 ]]; then
  echo "Failed studies:" >&2
  printf '  %s\n' "${failed_studies[@]}" >&2
  exit 1
fi
