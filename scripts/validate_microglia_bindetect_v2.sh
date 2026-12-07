#!/usr/bin/env bash
set -euo pipefail

WORKSPACE="/projectnb/cepinet/users/joeisgod"
PIPELINE="${WORKSPACE}/projects/myelin/pipeline"
ROOT="${WORKSPACE}/projects/inflammation/batch/Microglia/mus_musculus"
missing=0

validate_batch() {
  local batch="$1" study expected=0 present=0 c1 c2 result merged
  study=$(awk -F'\t' 'NR > 1 && $1 != "" { print $1; exit }' "$batch/study_pairs.tsv")

  while IFS=$'\t' read -r row_study c1 c2; do
    [[ "$row_study" == "study_id" || -z "$c2" ]] && continue
    (( ++expected ))
    result=$(
      cd "$batch"
      # shellcheck source=/dev/null
      source "$PIPELINE/scripts/stage3_steps_lib.sh"
      printf '%s/bindetect_results.txt' "$(stage3_bindetect_outdir "$row_study" "$c1" "$c2")"
    )
    if [[ -s "$batch/$result" ]]; then
      (( ++present ))
    else
      printf 'MISSING\t%s\t%s vs %s\t%s\n' "$(basename "$batch")" "$c2" "$c1" "$batch/$result" >&2
      missing=1
    fi
  done < "$batch/study_pairs.tsv"

  merged="$batch/tobias/by_study/$study/postprocess/TFBSlog2FCsum_${study}_500bpBins_merged.txt"
  if [[ ! -s "$merged" ]]; then
    printf 'MISSING_MERGE\t%s\t%s\n' "$(basename "$batch")" "$merged" >&2
    missing=1
  fi
  printf '%s\tbindetect=%d/%d\tmerged=%s\n' \
    "$(basename "$batch")" "$present" "$expected" "$([[ -s "$merged" ]] && printf yes || printf no)"
}

validate_batch "${ROOT}/GSE201815_mouse"
validate_batch "${ROOT}/GSE208346_mouse"
validate_batch "${ROOT}/GSE231401_IRF8KO_mouse"
validate_batch "${ROOT}/GSE266421_AD_IRF8KO_mouse"
validate_batch "${ROOT}/GSE296025_AD_mouse"
validate_batch "${ROOT}/GSE122768_mouse/GSE122768"

exit "$missing"
