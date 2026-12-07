#!/usr/bin/env bash
# Restore the BAM/FASTQ files removed by the 2026-10-21 storage cleanup.
#
# Usage:
#   bash restore_deleted_bam_fastq.sh --check   # report what is missing
#   bash restore_deleted_bam_fastq.sh --submit  # one action: submit the restore DAG
#   RESTORE_ONLY=mg_mouse_GSE122768 bash restore_deleted_bam_fastq.sh --submit   # one target only
#
# Human microglia is deliberately not present in TARGETS and is never touched.

set -Eeuo pipefail

WORKSPACE="/projectnb/cepinet/users/joeisgod"
PROJECT="${WORKSPACE}/projects/inflammation"
PIPELINE="${WORKSPACE}/projects/myelin/pipeline/scripts"
HG38_INDEX="${PROJECT}/fixed_pipeline/refs/hg38/bowtie2_index/hg38"
MM10_INDEX="${PROJECT}/fixed_pipeline/refs/mm10/bowtie2_index/mm10"
DOWNLOAD_SCRIPT="${DOWNLOAD_SCRIPT:-${PIPELINE}/download_fastq.sh}"
PROCESS_SCRIPT="${PROCESS_SCRIPT:-${PIPELINE}/run_pipeline_steps1_4_array.sh}"
MERGE_SCRIPT="${MERGE_SCRIPT:-${PIPELINE}/run_pipeline_step5_merge_array.sh}"
POOLED_HELPER="${PROJECT}/scripts/restore_gse278447_pooled_bam.sh"

# key|study path relative to PROJECT|genome|front trim|keep FASTQ after BAM|mode
#
# The eight mouse-microglia studies lost BAM/BAI only. Their source FASTQ had
# already been removed, so it is downloaded temporarily and removed after the
# rebuilt BAM passes the pipeline's existence check (keep_fastq=0).
#
# The five non-microglia studies use an exact pre-cleanup mode: `bam` rebuilds
# BAM but removes its temporary FASTQ, `fastq` downloads FASTQ only, and `both`
# rebuilds BAM while retaining downloaded and cleaned FASTQ.
TARGETS=(
  "mg_mouse_GSE122768|batch/Microglia/mus_musculus/GSE122768_mouse/GSE122768|mm10|0|0|bam"
  "mg_mouse_GSE201815|batch/Microglia/mus_musculus/GSE201815_mouse|mm10|16|0|bam"
  "mg_mouse_GSE208346|batch/Microglia/mus_musculus/GSE208346_mouse|mm10|16|0|bam"
  "mg_mouse_GSE231401|batch/Microglia/mus_musculus/GSE231401_IRF8KO_mouse|mm10|16|0|bam"
  "mg_mouse_GSE266421|batch/Microglia/mus_musculus/GSE266421_AD_IRF8KO_mouse|mm10|16|0|bam"
  "mg_mouse_GSE271652|batch/Microglia/mus_musculus/GSE271652_mouse|mm10|16|0|bam"
  "mg_mouse_GSE278447|batch/Microglia/mus_musculus/GSE278447_SgshKO_disease_mouse_20261014212212|mm10|16|0|bam"
  "mg_mouse_GSE296025|batch/Microglia/mus_musculus/GSE296025_AD_mouse|mm10|16|0|bam"
  "cd4_GSE173607|batch/Cd4_T/GSE173607|hg38|16|0|bam"
  "cd4_GSE229928|batch/Cd4_T/GSE229928|hg38|16|1|fastq"
  "cd4_GSE333876|batch/Cd4_T/GSE333876|hg38|16|0|bam"
  "npc_GSE111353|batch/NPC/NPC_GSE111353_20260619051231_FOXP2|hg38|0|1|both"
  "neuron_GSE196854|batch/Neuron/Neuron_GSE196854_20260619051510_Glu-GABA|hg38|0|1|both"
)

usage() {
  sed -n '2,7p' "$0"
}

nonempty_rows() {
  awk 'NF {n++} END {print n+0}' "$1"
}

sample_rows() {
  awk 'NR > 1 && NF {n++} END {print n+0}' "$1"
}

parse_job_id() {
  local submitted=$1 id
  id=${submitted%%.*}
  id=${id%%:*}
  if [[ ! "$id" =~ ^[0-9]+$ ]]; then
    printf 'ERROR: cannot parse qsub job id from: %s\n' "$submitted" >&2
    return 1
  fi
  printf '%s' "$id"
}

check_inputs() {
  local record key rel genome trim keep mode study
  local failures=0
  for record in "${TARGETS[@]}"; do
    IFS='|' read -r key rel genome trim keep mode <<< "$record"
    study="${PROJECT}/${rel}"
    for required in "$study/srr.list" "$study/samples.tsv"; do
      if [[ ! -s "$required" ]]; then
        printf 'MISSING_INPUT\t%s\n' "$required"
        failures=$((failures + 1))
      fi
    done
    if [[ "$mode" != "fastq" && ! -s "$study/logs/stage3_dag/conditions.list" ]]; then
      printf 'MISSING_INPUT\t%s\n' "$study/logs/stage3_dag/conditions.list"
      failures=$((failures + 1))
    fi
  done
  for required in "$DOWNLOAD_SCRIPT" "$PROCESS_SCRIPT" "$MERGE_SCRIPT" "$POOLED_HELPER" "$HG38_INDEX.1.bt2" "$MM10_INDEX.1.bt2"; do
    if [[ ! -s "$required" ]]; then
      printf 'MISSING_INPUT\t%s\n' "$required"
      failures=$((failures + 1))
    fi
  done
  (( failures == 0 ))
}

report_missing() {
  local record key rel genome trim keep mode study srr missing_bam missing_bai missing_fastq
  printf 'target\tmode\tmissing_sample_bam\tmissing_bai\tmissing_fastq_runs\n'
  for record in "${TARGETS[@]}"; do
    IFS='|' read -r key rel genome trim keep mode <<< "$record"
    study="${PROJECT}/${rel}"
    missing_bam=0
    missing_bai=0
    missing_fastq=0
    while IFS= read -r srr; do
      [[ -n "$srr" ]] || continue
      if [[ "$mode" == "bam" || "$mode" == "both" ]]; then
        [[ -s "$study/bam/${srr}.sorted.bam" ]] || missing_bam=$((missing_bam + 1))
        [[ -s "$study/bam/${srr}.sorted.bam.bai" ]] || missing_bai=$((missing_bai + 1))
      fi
      if [[ "$mode" == "fastq" || "$mode" == "both" ]]; then
        if ! find "$study/samples/$srr/fastq" -maxdepth 1 -type f \
          \( -name '*.fastq' -o -name '*.fastq.gz' -o -name '*.fq' -o -name '*.fq.gz' \) \
          -print -quit 2>/dev/null | grep -q .; then
          missing_fastq=$((missing_fastq + 1))
        fi
      fi
    done < "$study/srr.list"
    printf '%s\t%s\t%d\t%d\t%d\n' "$key" "$mode" "$missing_bam" "$missing_bai" "$missing_fastq"
  done
}

submit_restore() {
  command -v qsub >/dev/null 2>&1 || { echo 'ERROR: qsub is not available.' >&2; exit 1; }
  check_inputs || { echo 'ERROR: required recovery inputs are missing; nothing submitted.' >&2; exit 1; }

  local stamp manifest record key rel genome trim keep mode study index
  local n_runs n_samples n_conditions log_root out download_id process_id merge_id pooled_out pooled_id
  stamp=$(date +%Y%m%d_%H%M%S)
  manifest="${PROJECT}/logs/restore_bam_fastq_${stamp}.tsv"
  mkdir -p "${PROJECT}/logs"
  printf 'target\tstage\tjob_id\thold_jid\tstudy\n' > "$manifest"

  for record in "${TARGETS[@]}"; do
    IFS='|' read -r key rel genome trim keep mode <<< "$record"
    # RESTORE_ONLY=<key> (e.g. mg_mouse_GSE122768) restores one target; unset = all targets
    [[ -n "${RESTORE_ONLY:-}" && "$key" != "$RESTORE_ONLY" ]] && continue
    study="${PROJECT}/${rel}"
    [[ "$genome" == "mm10" ]] && index="$MM10_INDEX" || index="$HG38_INDEX"
    n_runs=$(nonempty_rows "$study/srr.list")
    n_samples=$(sample_rows "$study/samples.tsv")
    n_conditions=$(nonempty_rows "$study/logs/stage3_dag/conditions.list")
    log_root="$study/logs/restore_bam_fastq_${stamp}"
    mkdir -p "$log_root/download" "$log_root/process" "$log_root/merge"

    out=$(qsub -terse -P cepinet -cwd -j y -N "r_dl_${key}" \
      -pe smp 8 -l h_rt=08:00:00 -l mem_per_core=4G -t "1-${n_runs}" -tc 6 \
      -o "$log_root/download" \
      -v "PIPELINE_ROOT=${study},SRR_LIST=${study}/srr.list,LOG_DIR=${log_root}/download,MYELIN_KEEP_SRA=0" \
      "$DOWNLOAD_SCRIPT")
    download_id=$(parse_job_id "$out")
    printf '%s\tdownload\t%s\t-\t%s\n' "$key" "$download_id" "$study" >> "$manifest"

    if [[ "$mode" == "fastq" ]]; then
      printf 'SUBMITTED %-24s download=%s (FASTQ-only restore)\n' "$key" "$download_id"
      continue
    fi

    out=$(qsub -terse -P cepinet -cwd -j y -N "r_bam_${key}" \
      -pe smp 10 -l h_rt=32:00:00 -l mem_per_core=8G -t "1-${n_samples}" -tc 8 \
      -hold_jid "$download_id" -o "$log_root/process" \
      -v "BATCH_DIR=${study},SAMPLE_THREADS=8,START_STEP=1,FASTP_FRONT_TRIM=${trim},MYELIN_KEEP_FASTQ=${keep},LOG_DIR=${log_root}/process,GENOME_INDEX=${index}" \
      "$PROCESS_SCRIPT")
    process_id=$(parse_job_id "$out")
    printf '%s\tprocess_bam\t%s\t%s\t%s\n' "$key" "$process_id" "$download_id" "$study" >> "$manifest"

    out=$(qsub -terse -P cepinet -cwd -j y -N "r_merge_${key}" \
      -pe smp 8 -l h_rt=32:00:00 -l mem_per_core=8G -t "1-${n_conditions}" -tc 8 \
      -hold_jid "$process_id" -o "$log_root/merge" \
      -v "BATCH_DIR=${study},STAGE3_META_DIR=${study}/logs/stage3_dag,LOG_DIR=${log_root}/merge" \
      "$MERGE_SCRIPT")
    merge_id=$(parse_job_id "$out")
    printf '%s\tmerge_bam\t%s\t%s\t%s\n' "$key" "$merge_id" "$process_id" "$study" >> "$manifest"

    if [[ "$key" == "mg_mouse_GSE278447" ]]; then
      mkdir -p "$log_root/pooled_merge"
      pooled_out=$(qsub -terse -P cepinet -cwd -j y -N r_pool_GSE278447 \
        -pe smp 8 -l h_rt=32:00:00 -l mem_per_core=8G \
        -hold_jid "$process_id" -o "$log_root/pooled_merge" "$POOLED_HELPER")
      pooled_id=$(parse_job_id "$pooled_out")
      printf '%s\tpooled_merge_bam\t%s\t%s\t%s\n' "$key" "$pooled_id" "$process_id" "$study" >> "$manifest"
    fi

    printf 'SUBMITTED %-24s download=%s process=%s merge=%s\n' \
      "$key" "$download_id" "$process_id" "$merge_id"
  done

  printf '\nRestore manifest: %s\n' "$manifest"
  printf 'Monitor with: qstat -u %s\n' "${USER:-joeisgod}"
}

case "${1:-}" in
  --check)
    check_inputs || true
    report_missing
    ;;
  --submit)
    submit_restore
    ;;
  -h|--help|'')
    usage
    ;;
  *)
    echo "ERROR: unknown option: $1" >&2
    usage >&2
    exit 2
    ;;
esac
