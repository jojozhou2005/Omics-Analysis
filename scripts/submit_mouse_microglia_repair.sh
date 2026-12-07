#!/usr/bin/env bash
set -euo pipefail

WORKSPACE="/projectnb/cepinet/users/joeisgod"
PIPELINE="${WORKSPACE}/projects/myelin/pipeline"
BATCH_ROOT="${WORKSPACE}/projects/inflammation/batch/Microglia/mus_musculus"
REF_ROOT="${WORKSPACE}/ATAC_pipeline/fixed_pipeline/refs/mm10"
GENOME_FA="${REF_ROOT}/mm10.fa"
GENOME_INDEX="${REF_ROOT}/bowtie2_index/mm10"
BLACKLIST="${REF_ROOT}/mm10-blacklist.v2.bed"
TSS_BED="${REF_ROOT}/mm10.tss_2kb.bed"
MOTIF="${REF_ROOT}/motif.jaspar"
MANIFEST="${BATCH_ROOT}/repair_jobs_$(date +%Y%m%d_%H%M%S).tsv"

printf 'batch\tstage\tjob_id\thold_jid\n' > "$MANIFEST"

submit_job() {
  local batch_name=$1 stage=$2 hold=$3
  shift 3
  local output job_id
  output=$(qsub "$@")
  printf '%s\n' "$output" >&2
  job_id=$(sed -nE 's/.*job(-array)? ([0-9]+).*/\2/p' <<< "$output" | head -1)
  if [[ -z "$job_id" ]]; then
    echo "ERROR: could not parse qsub job id for ${batch_name}/${stage}" >&2
    return 1
  fi
  printf '%s\t%s\t%s\t%s\n' "$batch_name" "$stage" "$job_id" "${hold:--}" >> "$MANIFEST"
  printf '%s' "$job_id"
}

common_qsub=(
  -b y -P cepinet -j y -m a -M "${NOTIFY_EMAIL:-$USER}"
  -l mem_per_core=8G -l h_rt=32:00:00
)

submit_downstream_repair() {
  local batch=$1 mode=$2 trim=${3:-16}
  local name n_samples n_cond n_sc n_bind log_base
  local process_id="" bio_id merge_id macs_id peaks_id corr_id qc_id atac_id foot_id bind_id post_id
  name=$(basename "$batch")
  n_samples=$(awk 'END {print NR-1}' "$batch/samples.tsv")
  n_cond=$(wc -l < "$batch/logs/stage3_dag/conditions.list")
  n_sc=$(wc -l < "$batch/logs/stage3_dag/study_cond_tasks.tsv")
  n_bind=$(wc -l < "$batch/logs/stage3_dag/bindetect_studies.tsv")
  log_base="$batch/logs/repair_$(date +%Y%m%d_%H%M%S)"
  mkdir -p "$log_base"

  if [[ "$mode" == "reprocess" ]]; then
    mkdir -p "$log_base/process"
    process_id=$(submit_job "$name" process_samples - \
      "${common_qsub[@]}" -N mg_reproc -t "1-${n_samples}" -tc 12 -pe smp 8 \
      -o "$log_base/process" \
      -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/process,SAMPLE_THREADS=6,START_STEP=1,FASTP_FRONT_TRIM=${trim},MYELIN_KEEP_FASTQ=0,GENOME_INDEX=${GENOME_INDEX}" \
      "$PIPELINE/scripts/run_pipeline_steps1_4_array.sh")
  fi

  mkdir -p "$log_base/bioqc"
  bio_args=("${common_qsub[@]}" -N mg_bioqc -t "1-${n_samples}" -tc 12 -pe smp 8 -o "$log_base/bioqc")
  [[ -n "$process_id" ]] && bio_args+=(-hold_jid "$process_id")
  bio_id=$(submit_job "$name" bio_qc "${process_id:--}" \
    "${bio_args[@]}" \
    -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/bioqc,GENOME_FA=${GENOME_FA},BLACKLIST=${BLACKLIST},TSS_BED=${TSS_BED},MACS_GENOME_SIZE=mm" \
    "$PIPELINE/scripts/run_pipeline_step4b_bioqc_array.sh")

  if [[ "$mode" == "reprocess" ]]; then
    mkdir -p "$log_base/merge" "$log_base/macs" "$log_base/peaks" "$log_base/correlation"
    merge_id=$(submit_job "$name" merge "$process_id" \
      "${common_qsub[@]}" -N mg_merge -t "1-${n_cond}" -tc 16 -pe smp 4 -hold_jid "$process_id" -o "$log_base/merge" \
      -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/merge" \
      "$PIPELINE/scripts/run_pipeline_step5_merge_array.sh")
    macs_id=$(submit_job "$name" macs "$merge_id" \
      "${common_qsub[@]}" -N mg_macs -t "1-${n_cond}" -tc 16 -pe smp 4 -hold_jid "$merge_id" -o "$log_base/macs" \
      -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/macs,MACS_GENOME_SIZE=mm" \
      "$PIPELINE/scripts/run_pipeline_step6_macs_array.sh")
    peaks_id=$(submit_job "$name" peaks "$macs_id" \
      "${common_qsub[@]}" -N mg_peaks -pe smp 4 -hold_jid "$macs_id" -o "$log_base/peaks" \
      -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/peaks" \
      "$PIPELINE/scripts/run_pipeline_step7_peaks.sh")
    corr_id=$(submit_job "$name" correlation "${peaks_id},${bio_id}" \
      "${common_qsub[@]}" -N mg_corr -pe smp 8 -hold_jid "${peaks_id},${bio_id}" -o "$log_base/correlation" \
      -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/correlation,GENOME_FA=${GENOME_FA},BLACKLIST=${BLACKLIST},TSS_BED=${TSS_BED},EFFECTIVE_GENOME_SIZE=2652783500" \
      "$PIPELINE/scripts/run_pipeline_step7b_correlation.sh")
  else
    peaks_id=""
    corr_id=""
  fi

  mkdir -p "$log_base/qc_report" "$log_base/atacorrect" "$log_base/footprint" "$log_base/bindetect" "$log_base/postprocess"
  if [[ -n "$corr_id" ]]; then
    qc_hold="${bio_id},${corr_id}"
  else
    qc_hold="$bio_id"
  fi
  qc_id=$(submit_job "$name" qc_report "$qc_hold" \
    "${common_qsub[@]}" -N mg_qcrep -pe smp 2 -hold_jid "$qc_hold" -o "$log_base/qc_report" \
    -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/qc_report" \
    "$PIPELINE/scripts/run_build_qc_report.sh")

  atac_args=("${common_qsub[@]}" -N mg_atac -t "1-${n_sc}" -tc 8 -pe smp 8 -o "$log_base/atacorrect")
  [[ -n "$peaks_id" ]] && atac_args+=(-hold_jid "$peaks_id")
  atac_id=$(submit_job "$name" atacorrect "${peaks_id:--}" \
    "${atac_args[@]}" \
    -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/atacorrect,GENOME_FA=${GENOME_FA},BLACKLIST=${BLACKLIST}" \
    "$PIPELINE/scripts/run_pipeline_step8_atacorrect_array.sh")
  foot_id=$(submit_job "$name" footprint "$atac_id" \
    "${common_qsub[@]}" -N mg_foot -t "1-${n_sc}" -tc 8 -pe smp 1 -hold_jid "$atac_id" -o "$log_base/footprint" \
    -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/footprint" \
    "$PIPELINE/scripts/run_pipeline_step9_footprint_array.sh")
  bind_id=$(submit_job "$name" bindetect "$foot_id" \
    "${common_qsub[@]}" -N mg_bind -t "1-${n_bind}" -tc 4 -pe smp 16 -l avx512=1 -hold_jid "$foot_id" -o "$log_base/bindetect" \
    -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/bindetect,GENOME_FA=${GENOME_FA},BLACKLIST=${BLACKLIST},MOTIF=${MOTIF}" \
    "$PIPELINE/scripts/run_pipeline_step10_bindetect_array.sh")
  post_id=$(submit_job "$name" postprocess "$bind_id" \
    "${common_qsub[@]}" -N mg_post -pe smp 8 -hold_jid "$bind_id" -o "$log_base/postprocess" \
    -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/postprocess" \
    "$PIPELINE/scripts/tobias_postprocess/run_tobias_postprocess.sh")

  printf '%s\n' "Submitted ${name}: qc=${qc_id} postprocess=${post_id}" >&2
}

start_at="${1:-GSE201815_mouse}"
started=0
run_batch() {
  local key=$1 batch=$2 mode=$3 trim=${4:-16}
  if [[ "$key" == "$start_at" ]]; then
    started=1
  fi
  if (( started == 1 )); then
    submit_downstream_repair "$batch" "$mode" "$trim"
  fi
}

run_batch GSE201815_mouse "${BATCH_ROOT}/GSE201815_mouse" downstream
run_batch GSE208346_mouse "${BATCH_ROOT}/GSE208346_mouse" downstream
run_batch GSE231401_IRF8KO_mouse "${BATCH_ROOT}/GSE231401_IRF8KO_mouse" downstream
run_batch GSE266421_AD_IRF8KO_mouse "${BATCH_ROOT}/GSE266421_AD_IRF8KO_mouse" downstream
run_batch GSE296025_AD_mouse "${BATCH_ROOT}/GSE296025_AD_mouse" downstream
run_batch GSE122768 "${BATCH_ROOT}/GSE122768_mouse/GSE122768" reprocess 0
run_batch GSE278447 "${BATCH_ROOT}/GSE278447_SgshKO_disease_mouse_20261014212212" reprocess 16

if (( started == 0 )); then
  echo "ERROR: unknown start batch: ${start_at}" >&2
  exit 2
fi

printf '%s\n' "Repair job manifest: ${MANIFEST}"
