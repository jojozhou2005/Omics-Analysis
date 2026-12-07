#!/usr/bin/env bash
set -euo pipefail

WORKSPACE="/projectnb/cepinet/users/joeisgod"
PIPELINE="${WORKSPACE}/projects/myelin/pipeline"
ROOT="${WORKSPACE}/projects/inflammation/batch/Microglia/mus_musculus"
REF_ROOT="${WORKSPACE}/ATAC_pipeline/fixed_pipeline/refs/mm10"
STAMP="$(date +%Y%m%d_%H%M%S)"
MANIFEST="${ROOT}/bindetect_repair_v2_${STAMP}.tsv"

printf 'batch\tbindetect_job\tpostprocess_job\ttasks\n' > "$MANIFEST"

submit_one() {
  local batch="$1" tasks="$2"
  local name meta logs bind_output bind_id post_output post_id post_mem
  name="$(basename "$batch")"
  meta="${batch}/logs/stage3_dag"
  logs="${batch}/logs/bindetect_repair_v2_${STAMP}"
  mkdir -p "$logs/bindetect" "$logs/postprocess"

  bind_output=$(qsub \
    -b y -P cepinet -cwd -j y -m a -M "${NOTIFY_EMAIL:-$USER}" \
    -N mg_bind_v2 -t "$tasks" -tc 4 -pe smp 16 \
    -l avx512=1 -l mem_per_core=8G -l h_rt=32:00:00 \
    -o "$logs/bindetect" \
    -v "BATCH_DIR=${batch},STAGE3_META_DIR=${meta},LOG_DIR=${logs}/bindetect,GENOME_FA=${REF_ROOT}/mm10.fa,BLACKLIST=${REF_ROOT}/mm10-blacklist.v2.bed,MOTIF=${REF_ROOT}/motif.jaspar" \
    "$PIPELINE/scripts/run_pipeline_step10_bindetect_array.sh")
  printf '%s\n' "$bind_output" >&2
  bind_id=$(sed -nE 's/.*job(-array)? ([0-9]+).*/\2/p' <<< "$bind_output" | head -1)
  [[ -n "$bind_id" ]] || { echo "ERROR: could not parse BINDetect job for $name" >&2; return 1; }

  post_mem=8G
  [[ "$name" == GSE122768 ]] && post_mem=16G
  post_output=$(qsub \
    -b y -P cepinet -cwd -j y -m a -M "${NOTIFY_EMAIL:-$USER}" \
    -N mg_post_v2 -pe smp 8 -hold_jid "$bind_id" \
    -l "mem_per_core=${post_mem}" -l h_rt=48:00:00 \
    -o "$logs/postprocess" \
    -v "BATCH_DIR=${batch}" \
    "$PIPELINE/scripts/tobias_postprocess/run_tobias_postprocess.sh")
  printf '%s\n' "$post_output" >&2
  post_id=$(sed -nE 's/.*job(-array)? ([0-9]+).*/\2/p' <<< "$post_output" | head -1)
  [[ -n "$post_id" ]] || { echo "ERROR: could not parse postprocess job for $name" >&2; return 1; }

  printf '%s\t%s\t%s\t%s\n' "$name" "$bind_id" "$post_id" "$tasks" >> "$MANIFEST"
}

submit_one "${ROOT}/GSE201815_mouse" "1-2"
submit_one "${ROOT}/GSE208346_mouse" "1-3"
submit_one "${ROOT}/GSE231401_IRF8KO_mouse" "1"
submit_one "${ROOT}/GSE266421_AD_IRF8KO_mouse" "1-2"
submit_one "${ROOT}/GSE296025_AD_mouse" "1-2"
submit_one "${ROOT}/GSE122768_mouse/GSE122768" "1-36"

printf 'Repair manifest: %s\n' "$MANIFEST"
