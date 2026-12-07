#!/usr/bin/env bash
# Finish the human microglia batches that stalled in Stage 3 (2026-10-20 audit):
#   GSE205807  ATACorrect died on a TOBIAS env import error   -> rerun ATACorrect..BINDetect
#   GSE254205  MACS2 segfaulted on "/" in condition names      -> conditions renamed, rerun merge..BINDetect
#   GSE226690  SRR23706938 FASTQ truncated by a double download -> redownload + align it, rerun merge..BINDetect
# GSE205915 is the same six SRRs as GSE205807 and is not rerun.
set -euo pipefail

WORKSPACE="/projectnb/cepinet/users/joeisgod"
PIPELINE="${WORKSPACE}/projects/myelin/pipeline"
BATCH_ROOT="${WORKSPACE}/projects/inflammation/batch/Microglia/human"
REF_ROOT="${WORKSPACE}/ATAC_pipeline/fixed_pipeline/refs/hg38"
GENOME_FA="${REF_ROOT}/hg38.fa"
GENOME_INDEX="${REF_ROOT}/bowtie2_index/hg38"
BLACKLIST="${REF_ROOT}/hg38-blacklist.v2.bed"
TSS_BED="${REF_ROOT}/hg38.tss_2kb.bed"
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

# mode: atac  = start at ATACorrect (peaks already good)
#       merge = start at merge (BAMs good, peaks need redoing)
# redo_task: optional samples.tsv row to redownload + realign before merging
submit_repair() {
  local batch=$1 mode=$2 redo_task=${3:-} redo_srr=${4:-}
  local name n_samples n_cond n_sc n_bind log_base
  local pre_id="" bio_id merge_id macs_id peaks_id="" corr_id="" qc_hold atac_id foot_id bind_id post_id
  name=$(basename "$batch")
  n_samples=$(awk 'END {print NR-1}' "$batch/samples.tsv")
  n_cond=$(wc -l < "$batch/logs/stage3_dag/conditions.list")
  n_sc=$(wc -l < "$batch/logs/stage3_dag/study_cond_tasks.tsv")
  n_bind=$(wc -l < "$batch/logs/stage3_dag/bindetect_studies.tsv")
  log_base="$batch/logs/repair_$(date +%Y%m%d_%H%M%S)"
  mkdir -p "$log_base"/{download,process,bioqc,merge,macs,peaks,correlation,qc_report,atacorrect,footprint,bindetect,postprocess}

  if [[ -n "$redo_task" ]]; then
    printf '%s\n' "$redo_srr" > "$log_base/download/srr.list"
    local dl_id
    dl_id=$(submit_job "$name" download - \
      "${common_qsub[@]}" -N mg_dl -t 1-1 -pe smp 8 -o "$log_base/download" \
      -v "PIPELINE_ROOT=${batch},SRR_LIST=${log_base}/download/srr.list" \
      "$PIPELINE/scripts/download_fastq.sh")
    pre_id=$(submit_job "$name" process_sample "$dl_id" \
      "${common_qsub[@]}" -N mg_reproc -t "${redo_task}-${redo_task}" -pe smp 8 -hold_jid "$dl_id" \
      -o "$log_base/process" \
      -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/process,SAMPLE_THREADS=6,START_STEP=1,FASTP_FRONT_TRIM=16,MYELIN_KEEP_FASTQ=0,GENOME_INDEX=${GENOME_INDEX}" \
      "$PIPELINE/scripts/run_pipeline_steps1_4_array.sh")
  fi

  bio_args=("${common_qsub[@]}" -N mg_bioqc -t "1-${n_samples}" -tc 12 -pe smp 8 -o "$log_base/bioqc")
  [[ -n "$pre_id" ]] && bio_args+=(-hold_jid "$pre_id")
  bio_id=$(submit_job "$name" bio_qc "${pre_id:--}" \
    "${bio_args[@]}" \
    -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/bioqc,GENOME_FA=${GENOME_FA},BLACKLIST=${BLACKLIST},TSS_BED=${TSS_BED},MACS_GENOME_SIZE=hs" \
    "$PIPELINE/scripts/run_pipeline_step4b_bioqc_array.sh")

  if [[ "$mode" == "merge" ]]; then
    merge_args=("${common_qsub[@]}" -N mg_merge -t "1-${n_cond}" -tc 16 -pe smp 4 -o "$log_base/merge")
    [[ -n "$pre_id" ]] && merge_args+=(-hold_jid "$pre_id")
    merge_id=$(submit_job "$name" merge "${pre_id:--}" \
      "${merge_args[@]}" \
      -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/merge" \
      "$PIPELINE/scripts/run_pipeline_step5_merge_array.sh")
    macs_id=$(submit_job "$name" macs "$merge_id" \
      "${common_qsub[@]}" -N mg_macs -t "1-${n_cond}" -tc 16 -pe smp 4 -hold_jid "$merge_id" -o "$log_base/macs" \
      -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/macs,MACS_GENOME_SIZE=hs" \
      "$PIPELINE/scripts/run_pipeline_step6_macs_array.sh")
    peaks_id=$(submit_job "$name" peaks "$macs_id" \
      "${common_qsub[@]}" -N mg_peaks -pe smp 4 -hold_jid "$macs_id" -o "$log_base/peaks" \
      -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/peaks" \
      "$PIPELINE/scripts/run_pipeline_step7_peaks.sh")
    corr_id=$(submit_job "$name" correlation "${peaks_id},${bio_id}" \
      "${common_qsub[@]}" -N mg_corr -pe smp 8 -hold_jid "${peaks_id},${bio_id}" -o "$log_base/correlation" \
      -v "BATCH_DIR=${batch},STAGE3_META_DIR=${batch}/logs/stage3_dag,LOG_DIR=${log_base}/correlation,GENOME_FA=${GENOME_FA},BLACKLIST=${BLACKLIST},TSS_BED=${TSS_BED},EFFECTIVE_GENOME_SIZE=2913022398" \
      "$PIPELINE/scripts/run_pipeline_step7b_correlation.sh")
  fi

  qc_hold="$bio_id"
  [[ -n "$corr_id" ]] && qc_hold="${bio_id},${corr_id}"
  submit_job "$name" qc_report "$qc_hold" \
    "${common_qsub[@]}" -N mg_qcrep -pe smp 2 -hold_jid "$qc_hold" -o "$log_base/qc_report" \
    -v "BATCH_DIR=${batch},LOG_DIR=${log_base}/qc_report" \
    "$PIPELINE/scripts/run_build_qc_report.sh" > /dev/null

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

  printf '%s\n' "Submitted ${name}: bindetect=${bind_id} postprocess=${post_id}" >&2
}

submit_repair "${BATCH_ROOT}/Microglia_GSE205807_HIV-1_Disease-related" atac
submit_repair "${BATCH_ROOT}/Microglia_GSE254205_20260723165856_APOE33_iMG_LD" merge
submit_repair "${BATCH_ROOT}/Microglia_GSE226690_20260723192019_xenotransplantation_qc_review" merge 16 SRR23706938

printf '%s\n' "Repair job manifest: ${MANIFEST}"
