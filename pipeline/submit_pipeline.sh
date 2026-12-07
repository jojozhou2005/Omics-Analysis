#!/bin/bash
# =============================================================================
# ATAC-seq Three-Stage Pipeline Orchestrator
# =============================================================================
# Submits SGE jobs with -hold_jid dependencies:
#
#   Stage 1 (Array): download_fastq.sh — one task per SRR
#   Stage 2 (Array): run_pipeline_steps1_4_array.sh — one task per sample
#   Stage 3 (DAG):   after Stage 2 completes, Step 5–10 as separate job chains:
#       Step 5  array — samtools merge per condition
#       Step 6  array — MACS2 per condition
#       Step 7  single — union peaks + Step 7b study peaks
#       Step 8  array — TOBIAS ATACorrect per (study, condition)
#       Step 9  array — TOBIAS FootprintScores per (study, condition)
#       Step 10 array — TOBIAS BINDetect per paired study (skipped if no pairs)
#
# Usage:
#   ./submit_pipeline.sh <BATCH_DIR> [SRR_LIST] [RUN_TOBIAS] [START_STEP]
#
# Arguments:
#   BATCH_DIR  Required. Batch working directory (must contain samples.tsv)
#              e.g. batch/batch_20260405_124534
#   SRR_LIST   Optional. File with one SRR ID per line (no header).
#              Default: <ATAC_pipeline>/srr.list
#   RUN_TOBIAS Optional. 1 to run TOBIAS steps 8-10, 0 to skip them.
#              Default: 1
#   START_STEP Optional. Start submitting from step 1, 2, 4, or 5-10.
#              Step 4 can be submitted through the step 1-4 array script by
#              reusing existing clean FASTQs. Default: 1
#
# Examples:
#   ./submit_pipeline.sh batch/batch_20260405_124534
#   ./submit_pipeline.sh batch/batch_20260405_124534 batch/batch_20260405_124534/srr.list
#   ./submit_pipeline.sh batch/batch_20260405_124534 batch/batch_20260405_124534/srr.list 0
#   ./submit_pipeline.sh batch/batch_20260405_124534 batch/batch_20260405_124534/srr.list 1 8
#
# Stdout: after each successful qsub, the scheduler’s raw acknowledgment line is
# echoed (e.g. "Your job …" / "Your job-array …") so external orchestrators can
# parse SGE master job ids. Human-readable "Job ID :" lines remain below each.
#
# Stage 3 uses -hold_jid <prior_job_id>. For job arrays, holding on the array
# master id typically waits until all array tasks finish; confirm on your grid
# if downstream tasks start early (site-dependent).
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Prefer SGE/UGE acknowledgment lines; avoid taking the first bare digit from warnings.
qsub_master_id() {
    local raw="$1"
    local id="" line
    while IFS= read -r line || [[ -n "$line" ]]; do
        if [[ "$line" =~ Your\ job-array[[:space:]]+([0-9]+)\. ]]; then
            id="${BASH_REMATCH[1]}"
            break
        fi
        if [[ "$line" =~ Your\ job[[:space:]]+([0-9]+) ]]; then
            id="${BASH_REMATCH[1]}"
            break
        fi
    done <<< "$raw"
    if [[ -z "$id" ]]; then
        id=$(echo "$raw" | grep -oE '[0-9]+' | head -1)
    fi
    printf '%s' "$id"
}

ALERT_EMAIL="${PIPELINE_ALERT_EMAIL:-${MYELIN_ALERT_EMAIL:-}}"

mail_directives() {
    local email="${ALERT_EMAIL:-}"
    [[ -n "${email}" ]] || return 0
    printf '#$ -M %s\n#$ -m abe\n' "${email}"
}

hold_directive() {
    local job_id="${1:-}"
    [[ -n "$job_id" ]] && printf '#$ -hold_jid %s\n' "$job_id"
}

hold_label() {
    local job_id="${1:-}"
    if [[ -n "$job_id" ]]; then
        printf 'hold_jid %s' "$job_id"
    else
        printf 'no hold_jid'
    fi
}

resolve_input_path() {
    local path="$1"
    if [[ "$path" == /* ]]; then
        printf '%s' "$path"
    elif [[ -e "${PWD}/${path}" ]]; then
        printf '%s/%s' "$PWD" "$path"
    elif [[ -e "${SCRIPT_DIR}/../${path}" ]]; then
        printf '%s/%s' "${SCRIPT_DIR}/.." "$path"
    else
        printf '%s/%s' "$PWD" "$path"
    fi
}

# =============================================================================
# Argument parsing
# =============================================================================
BATCH_DIR="${1:-}"
SRR_LIST="${2:-${SCRIPT_DIR}/srr.list}"
RUN_TOBIAS="${3:-1}"
START_STEP="${4:-1}"

if ! [[ "$RUN_TOBIAS" =~ ^[01]$ ]]; then
    echo "ERROR: RUN_TOBIAS must be 0 or 1: $RUN_TOBIAS" >&2
    exit 1
fi
if ! [[ "$START_STEP" =~ ^([1-9]|10)$ ]]; then
    echo "ERROR: START_STEP must be an integer between 1 and 10: $START_STEP" >&2
    exit 1
fi
if (( START_STEP == 3 )); then
    echo "ERROR: START_STEP=${START_STEP} is not directly supported because steps 1-4 run as one array job. Use START_STEP=2, 4, or 5." >&2
    exit 1
fi
if (( RUN_TOBIAS == 0 && START_STEP >= 8 )); then
    echo "ERROR: START_STEP=${START_STEP} requests TOBIAS, but RUN_TOBIAS=0. Set RUN_TOBIAS=1." >&2
    exit 1
fi

if [[ -z "$BATCH_DIR" ]]; then
    echo "Usage: $0 <BATCH_DIR> [SRR_LIST] [RUN_TOBIAS] [START_STEP]"
    echo ""
    echo "  BATCH_DIR  : Batch working directory (must contain samples.tsv)"
    echo "               e.g. batch/batch_20260405_124534"
    echo "  SRR_LIST   : File with one SRR ID per line (no header)"
    echo "               Default: ${SCRIPT_DIR}/srr.list"
    exit 1
fi

# Resolve relative paths. Batch directories are often supplied as batch/... while
# this submitter lives in pipeline/, so also allow paths relative to SCRIPT_DIR/..
BATCH_DIR="$(resolve_input_path "$BATCH_DIR")"
SRR_LIST="$(resolve_input_path "$SRR_LIST")"

if [[ ! -d "$BATCH_DIR" ]]; then
    echo "ERROR: BATCH_DIR not found: $BATCH_DIR" >&2
    exit 1
fi

if [[ ! -f "$SRR_LIST" ]]; then
    echo "ERROR: SRR_LIST not found: $SRR_LIST" >&2
    exit 1
fi

SAMPLES_TSV="${BATCH_DIR}/samples.tsv"
if [[ ! -f "$SAMPLES_TSV" ]]; then
    echo "ERROR: samples.tsv not found: $SAMPLES_TSV" >&2
    exit 1
fi

STUDY_PAIRS="${BATCH_DIR}/study_pairs.tsv"
if [[ ! -f "$STUDY_PAIRS" ]]; then
    echo "ERROR: study_pairs.tsv not found: $STUDY_PAIRS (required for Stage 3 DAG)" >&2
    exit 1
fi

# =============================================================================
# Count tasks and samples
# =============================================================================
N_DOWNLOAD=$(grep -c '[^[:space:]]' "$SRR_LIST" || true)
if [[ $N_DOWNLOAD -eq 0 ]]; then
    echo "ERROR: SRR_LIST is empty: $SRR_LIST" >&2
    exit 1
fi

N_ANALYSIS=$(tail -n +2 "$SAMPLES_TSV" | grep -c '[^[:space:]]' || true)
if [[ $N_ANALYSIS -eq 0 ]]; then
    echo "ERROR: samples.tsv has no data rows: $SAMPLES_TSV" >&2
    exit 1
fi

if (( START_STEP >= 5 )); then
    MISSING_BAM=()
    while IFS=$'\t' read -r sample _ || [[ -n "${sample:-}" ]]; do
        [[ -z "${sample:-}" ]] && continue
        if [[ ! -s "${BATCH_DIR}/bam/${sample}.sorted.bam" || ! -s "${BATCH_DIR}/bam/${sample}.sorted.bam.bai" ]]; then
            MISSING_BAM+=( "$sample" )
        fi
    done < <(tail -n +2 "$SAMPLES_TSV")

    if (( ${#MISSING_BAM[@]} > 0 )); then
        echo "ERROR: START_STEP=${START_STEP} requires existing sorted BAM + index for every sample." >&2
        echo "Missing/incomplete sample BAMs (${#MISSING_BAM[@]}): ${MISSING_BAM[*]}" >&2
        echo "Rerun from START_STEP=2 or START_STEP=4 after restoring clean FASTQs." >&2
        exit 1
    fi
fi

# =============================================================================
# Auto-compute thread counts per stage (Stages 1–2)
# =============================================================================

STAGE1_THREADS=8
STAGE1_TC=$(( N_DOWNLOAD < 6 ? N_DOWNLOAD : 6 ))

if (( N_ANALYSIS <= 4 )); then
    STAGE2_THREADS=12
elif (( N_ANALYSIS <= 12 )); then
    STAGE2_THREADS=8
else
    STAGE2_THREADS=6
fi
STAGE2_SLOTS=$(( STAGE2_THREADS + 2 ))

# =============================================================================
# Create log directory + Stage 3 DAG metadata (task tables for array jobs)
# =============================================================================
LOG_DIR="${BATCH_DIR}/logs"
STAGE3_DAG_META="${LOG_DIR}/stage3_dag"
mkdir -p \
    "${LOG_DIR}/stage1_download" \
    "${LOG_DIR}/stage2_steps1_4" \
    "${STAGE3_DAG_META}" \
    "${LOG_DIR}/stage3_step5_merge" \
    "${LOG_DIR}/stage3_step6_macs" \
    "${LOG_DIR}/stage3_step7_peaks" \
    "${LOG_DIR}/stage3_step8_atacorrect" \
    "${LOG_DIR}/stage3_step9_footprint" \
    "${LOG_DIR}/stage3_step10_bindetect"

tail -n +2 "$SAMPLES_TSV" | awk -F'\t' 'NF>=2 && $2!="" {print $2}' | sort -u > "${STAGE3_DAG_META}/conditions.list"
N_COND=$(wc -l < "${STAGE3_DAG_META}/conditions.list" | tr -d ' ')
if (( N_COND < 1 )); then
    echo "ERROR: no conditions in ${SAMPLES_TSV}" >&2
    exit 1
fi

awk -F'\t' -v OFS='\t' '
    NR == 1 { next }
    $1 == "" || $1 == "study_id" { next }
    {
        if ($2 != "") print $1, $2
        if (NF >= 3 && $3 != "") print $1, $3
    }
' "$STUDY_PAIRS" > "${STAGE3_DAG_META}/study_cond_tasks.tsv"

N_STUDY_COND=$(wc -l < "${STAGE3_DAG_META}/study_cond_tasks.tsv" | tr -d ' ')
if (( N_STUDY_COND < 1 )); then
    echo "ERROR: study_cond_tasks.tsv is empty (check columns in ${STUDY_PAIRS})" >&2
    exit 1
fi

awk -F'\t' -v OFS='\t' 'NR > 1 && $1 != "" && $1 != "study_id" && NF >= 3 && $3 != "" { print $1, $2, $3 }' "$STUDY_PAIRS" \
    > "${STAGE3_DAG_META}/bindetect_studies.tsv"
N_BINDETECT=$(wc -l < "${STAGE3_DAG_META}/bindetect_studies.tsv" | tr -d ' ')

STEP56_TC=$(( N_COND < 16 ? N_COND : 16 ))
STEP89_TC=$(( N_STUDY_COND < 8 ? N_STUDY_COND : 8 ))
STEP10_TC=$(( N_BINDETECT < 4 ? N_BINDETECT : 4 ))
(( N_BINDETECT < 1 )) && STEP10_TC=1

REF_ROOT="${SCRIPT_DIR}/../fixed_pipeline/refs/hg38"
GENOME_FA_EXPORT="${GENOME_FA:-${REF_ROOT}/hg38.fa}"
BLACKLIST_EXPORT="${BLACKLIST:-${REF_ROOT}/hg38-blacklist.v2.bed}"
MOTIF_EXPORT="${MOTIF:-${REF_ROOT}/motif.jaspar}"

# =============================================================================
# Print run overview
# =============================================================================
echo "============================================================"
echo "  ATAC-seq Pipeline - Multi-Stage Submission"
echo "============================================================"
echo "  BATCH_DIR   : ${BATCH_DIR}"
echo "  SRR_LIST    : ${SRR_LIST}"
echo "  SAMPLES_TSV : ${SAMPLES_TSV}"
echo "  STUDY_PAIRS : ${STUDY_PAIRS}"
echo ""
echo "  Samples          : ${N_ANALYSIS}  (downloads: ${N_DOWNLOAD})"
echo "  Conditions       : ${N_COND}  (Step 5–6 array tasks)"
echo "  Study x cond rows: ${N_STUDY_COND}  (Step 8–9)"
echo "  BINDetect pairs  : ${N_BINDETECT}  (Step 10)"
echo "  Run TOBIAS steps : ${RUN_TOBIAS}"
echo "  START_STEP       : ${START_STEP}"
if [[ -n "${ALERT_EMAIL}" ]]; then
echo "  Alert email      : ${ALERT_EMAIL}"
else
echo "  Alert email      : disabled (set PIPELINE_ALERT_EMAIL or MYELIN_ALERT_EMAIL)"
fi
echo ""
echo "  Stage 1 download : ${STAGE1_THREADS} threads/task  tc=${STAGE1_TC}"
echo "  Stage 2 steps1-4 : ${STAGE2_THREADS} threads/task  ${STAGE2_SLOTS} slots/task  x${N_ANALYSIS} array tasks"
echo "  Stage 3 Step5–6 : tc=${STEP56_TC}; Step8–9: tc=${STEP89_TC}"
echo ""
echo "  LOG_DIR / DAG meta: ${STAGE3_DAG_META}"
echo "============================================================"
echo ""

JOB1_ID=""
JOB2_ID=""
JOB_W5_ID=""
JOB_W6_ID=""
JOB_W7_ID=""
JOB_W8_ID=""
JOB_W9_ID=""
JOB_W10_ID=""

# =============================================================================
# Stage 1: Download FASTQ (Array Job)
# =============================================================================
if (( START_STEP <= 1 )); then
    echo "[Stage 1] Submitting download array (1-${N_DOWNLOAD}, ${STAGE1_THREADS} threads/task, tc=${STAGE1_TC})..."

STAGE1_LOG="${LOG_DIR}/stage1_download/download.log"
STAGE1_WRAPPER="${LOG_DIR}/stage1_download/submit_wrapper.sh"

cat > "${STAGE1_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_dl
$(mail_directives)
#$ -j y
#$ -l h_rt=04:00:00
#$ -l mem_per_core=4G
#$ -t 1-${N_DOWNLOAD}
#$ -tc ${STAGE1_TC}
#$ -pe smp ${STAGE1_THREADS}
#$ -o ${LOG_DIR}/stage1_download
export PIPELINE_ROOT="${BATCH_DIR}"
export SRR_LIST="${SRR_LIST}"
export LOG_DIR="${LOG_DIR}/stage1_download"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/download_fastq.sh"
EOF
chmod +x "${STAGE1_WRAPPER}"

JOB1_RAW=$(qsub "${STAGE1_WRAPPER}" 2>&1) || true
JOB1_ID=$(qsub_master_id "$JOB1_RAW")
if [[ -z "$JOB1_ID" ]]; then
    echo "ERROR: Stage 1 submission failed: $JOB1_RAW" >&2
    exit 1
fi

printf '%s\n' "$JOB1_RAW"
echo "  Job ID   : ${JOB1_ID}"
echo "  SGE log  : ${STAGE1_LOG}.{1..${N_DOWNLOAD}}"
echo "  Task log : ${LOG_DIR}/stage1_download/task_*_*.log"
echo ""
else
    echo "[Stage 1] Skipped (START_STEP=${START_STEP})"
    echo ""
fi

# =============================================================================
# Stage 2: Steps 1-4 (Array Job, hold on Stage 1)
# =============================================================================
if (( START_STEP <= 2 || START_STEP == 4 )); then
echo "[Stage 2] Submitting steps 1-4 array (1-${N_ANALYSIS}, ${STAGE2_THREADS} threads/task, ${STAGE2_SLOTS} slots/task, $(hold_label "$JOB1_ID"))..."

STAGE2_LOG="${LOG_DIR}/stage2_steps1_4/steps1_4.log"
STAGE2_WRAPPER="${LOG_DIR}/stage2_steps1_4/submit_wrapper.sh"

cat > "${STAGE2_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s1_4_arr
$(mail_directives)
#$ -j y
#$ -l h_rt=32:00:00
#$ -l mem_per_core=8G
#$ -t 1-${N_ANALYSIS}
#$ -pe smp ${STAGE2_SLOTS}
#$ -o ${LOG_DIR}/stage2_steps1_4
$(hold_directive "$JOB1_ID")
export BATCH_DIR="${BATCH_DIR}"
export SAMPLE_THREADS="${STAGE2_THREADS}"
export START_STEP="${START_STEP}"
export FASTP_FRONT_TRIM="${FASTP_FRONT_TRIM:-0}"
export LOG_DIR="${LOG_DIR}/stage2_steps1_4"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/run_pipeline_steps1_4_array.sh"
EOF
chmod +x "${STAGE2_WRAPPER}"

JOB2_RAW=$(qsub "${STAGE2_WRAPPER}" 2>&1) || true
JOB2_ID=$(qsub_master_id "$JOB2_RAW")
if [[ -z "$JOB2_ID" ]]; then
    echo "ERROR: Stage 2 submission failed: $JOB2_RAW" >&2
    exit 1
fi

printf '%s\n' "$JOB2_RAW"
echo "  Job ID   : ${JOB2_ID}"
echo "  SGE log  : ${STAGE2_LOG}.{1..${N_ANALYSIS}}"
echo "  Task log : ${LOG_DIR}/stage2_steps1_4/task_*_*.log"
echo ""
else
    echo "[Stage 2] Skipped (START_STEP=${START_STEP})"
    echo ""
fi

# =============================================================================
# Stage 3 — DAG (Step 5 … Step 10), each step holds on the previous
# =============================================================================

# --- Step 5: merge per condition ---
if (( START_STEP <= 5 )); then
echo "[Stage 3 Step 5] merge array 1-${N_COND}  tc=${STEP56_TC}  $(hold_label "$JOB2_ID")"
W5_LOG="${LOG_DIR}/stage3_step5_merge/merge.log"
W5_WRAPPER="${LOG_DIR}/stage3_step5_merge/submit_wrapper.sh"
cat > "${W5_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s5_mrg
$(mail_directives)
#$ -j y
#$ -l h_rt=32:00:00
#$ -l mem_per_core=8G
#$ -t 1-${N_COND}
#$ -tc ${STEP56_TC}
#$ -pe smp 8
#$ -o ${LOG_DIR}/stage3_step5_merge
$(hold_directive "$JOB2_ID")
export BATCH_DIR="${BATCH_DIR}"
export STAGE3_META_DIR="${STAGE3_DAG_META}"
export LOG_DIR="${LOG_DIR}/stage3_step5_merge"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/run_pipeline_step5_merge_array.sh"
EOF
chmod +x "${W5_WRAPPER}"

JOB_W5_RAW=$(qsub "${W5_WRAPPER}" 2>&1) || true
JOB_W5_ID=$(qsub_master_id "$JOB_W5_RAW")
if [[ -z "$JOB_W5_ID" ]]; then
    echo "ERROR: Stage 3 Step 5 submission failed: $JOB_W5_RAW" >&2
    exit 1
fi
printf '%s\n' "$JOB_W5_RAW"
echo "  Job ID   : ${JOB_W5_ID}"
echo ""
else
    echo "[Stage 3 Step 5] Skipped (START_STEP=${START_STEP})"
    echo ""
fi

# --- Step 6: MACS2 per condition ---
if (( START_STEP <= 6 )); then
echo "[Stage 3 Step 6] MACS2 array 1-${N_COND}  $(hold_label "$JOB_W5_ID")"
W6_LOG="${LOG_DIR}/stage3_step6_macs/macs.log"
W6_WRAPPER="${LOG_DIR}/stage3_step6_macs/submit_wrapper.sh"
cat > "${W6_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s6_macs
$(mail_directives)
#$ -j y
#$ -l h_rt=32:00:00
#$ -l mem_per_core=8G
#$ -t 1-${N_COND}
#$ -tc ${STEP56_TC}
#$ -pe smp 8
#$ -o ${LOG_DIR}/stage3_step6_macs
$(hold_directive "$JOB_W5_ID")
export BATCH_DIR="${BATCH_DIR}"
export STAGE3_META_DIR="${STAGE3_DAG_META}"
export LOG_DIR="${LOG_DIR}/stage3_step6_macs"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/run_pipeline_step6_macs_array.sh"
EOF
chmod +x "${W6_WRAPPER}"

JOB_W6_RAW=$(qsub "${W6_WRAPPER}" 2>&1) || true
JOB_W6_ID=$(qsub_master_id "$JOB_W6_RAW")
if [[ -z "$JOB_W6_ID" ]]; then
    echo "ERROR: Stage 3 Step 6 submission failed: $JOB_W6_RAW" >&2
    exit 1
fi
printf '%s\n' "$JOB_W6_RAW"
echo "  Job ID   : ${JOB_W6_ID}"
echo ""
else
    echo "[Stage 3 Step 6] Skipped (START_STEP=${START_STEP})"
    echo ""
fi

# --- Step 7: union + 7b peaks (single job) ---
if (( START_STEP <= 7 )); then
echo "[Stage 3 Step 7] union + study peaks  $(hold_label "$JOB_W6_ID")"
W7_LOG="${LOG_DIR}/stage3_step7_peaks/step7.log"
W7_WRAPPER="${LOG_DIR}/stage3_step7_peaks/submit_wrapper.sh"
cat > "${W7_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s7_peak
$(mail_directives)
#$ -j y
#$ -l h_rt=16:00:00
#$ -l mem_per_core=8G
#$ -pe smp 4
#$ -o ${LOG_DIR}/stage3_step7_peaks
$(hold_directive "$JOB_W6_ID")
export BATCH_DIR="${BATCH_DIR}"
export LOG_DIR="${LOG_DIR}/stage3_step7_peaks"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/run_pipeline_step7_peaks.sh"
EOF
chmod +x "${W7_WRAPPER}"

JOB_W7_RAW=$(qsub "${W7_WRAPPER}" 2>&1) || true
JOB_W7_ID=$(qsub_master_id "$JOB_W7_RAW")
if [[ -z "$JOB_W7_ID" ]]; then
    echo "ERROR: Stage 3 Step 7 submission failed: $JOB_W7_RAW" >&2
    exit 1
fi
printf '%s\n' "$JOB_W7_RAW"
echo "  Job ID   : ${JOB_W7_ID}"
echo ""
else
    echo "[Stage 3 Step 7] Skipped (START_STEP=${START_STEP})"
    echo ""
fi

if (( RUN_TOBIAS == 1 )); then
    # --- Step 8: ATACorrect per (study, cond) ---
if (( START_STEP <= 8 )); then
    echo "[Stage 3 Step 8] ATACorrect array 1-${N_STUDY_COND}  tc=${STEP89_TC}  $(hold_label "$JOB_W7_ID")"
    W8_LOG="${LOG_DIR}/stage3_step8_atacorrect/atacorrect.log"
W8_WRAPPER="${LOG_DIR}/stage3_step8_atacorrect/submit_wrapper.sh"
cat > "${W8_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s8_atac
$(mail_directives)
#$ -j y
#$ -l h_rt=32:00:00
#$ -l mem_per_core=8G
#$ -t 1-${N_STUDY_COND}
#$ -tc ${STEP89_TC}
#$ -pe smp 8
#$ -o ${LOG_DIR}/stage3_step8_atacorrect
$(hold_directive "$JOB_W7_ID")
export BATCH_DIR="${BATCH_DIR}"
export STAGE3_META_DIR="${STAGE3_DAG_META}"
export LOG_DIR="${LOG_DIR}/stage3_step8_atacorrect"
export GENOME_FA="${GENOME_FA_EXPORT}"
export BLACKLIST="${BLACKLIST_EXPORT}"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/run_pipeline_step8_atacorrect_array.sh"
EOF
chmod +x "${W8_WRAPPER}"

JOB_W8_RAW=$(qsub "${W8_WRAPPER}" 2>&1) || true
JOB_W8_ID=$(qsub_master_id "$JOB_W8_RAW")
if [[ -z "$JOB_W8_ID" ]]; then
    echo "ERROR: Stage 3 Step 8 submission failed: $JOB_W8_RAW" >&2
    exit 1
fi
printf '%s\n' "$JOB_W8_RAW"
echo "  Job ID   : ${JOB_W8_ID}"
echo ""
else
    echo "[Stage 3 Step 8] Skipped (START_STEP=${START_STEP})"
    echo ""
fi

# --- Step 9: FootprintScores ---
if (( START_STEP <= 9 )); then
echo "[Stage 3 Step 9] FootprintScores array 1-${N_STUDY_COND}  tc=${STEP89_TC}  $(hold_label "$JOB_W8_ID")"
W9_LOG="${LOG_DIR}/stage3_step9_footprint/footprint.log"
W9_WRAPPER="${LOG_DIR}/stage3_step9_footprint/submit_wrapper.sh"
cat > "${W9_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s9_fp
$(mail_directives)
#$ -j y
#$ -l h_rt=32:00:00
#$ -l mem_per_core=8G
#$ -t 1-${N_STUDY_COND}
#$ -tc ${STEP89_TC}
#$ -pe smp 2
#$ -o ${LOG_DIR}/stage3_step9_footprint
$(hold_directive "$JOB_W8_ID")
export BATCH_DIR="${BATCH_DIR}"
export STAGE3_META_DIR="${STAGE3_DAG_META}"
export LOG_DIR="${LOG_DIR}/stage3_step9_footprint"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/run_pipeline_step9_footprint_array.sh"
EOF
chmod +x "${W9_WRAPPER}"

JOB_W9_RAW=$(qsub "${W9_WRAPPER}" 2>&1) || true
JOB_W9_ID=$(qsub_master_id "$JOB_W9_RAW")
if [[ -z "$JOB_W9_ID" ]]; then
    echo "ERROR: Stage 3 Step 9 submission failed: $JOB_W9_RAW" >&2
    exit 1
fi
printf '%s\n' "$JOB_W9_RAW"
echo "  Job ID   : ${JOB_W9_ID}"
echo ""
else
    echo "[Stage 3 Step 9] Skipped (START_STEP=${START_STEP})"
    echo ""
fi

if (( START_STEP <= 10 && N_BINDETECT >= 1 )); then
    echo "[Stage 3 Step 10] BINDetect array 1-${N_BINDETECT}  tc=${STEP10_TC}  $(hold_label "$JOB_W9_ID")"
    W10_LOG="${LOG_DIR}/stage3_step10_bindetect/bindetect.log"
    W10_WRAPPER="${LOG_DIR}/stage3_step10_bindetect/submit_wrapper.sh"
    cat > "${W10_WRAPPER}" <<EOF
#!/bin/bash -l
#$ -P cepinet
#$ -cwd
#$ -N ATAC_s10_bin
$(mail_directives)
#$ -j y
#$ -l h_rt=32:00:00
#$ -l mem_per_core=8G
#$ -l avx512=1
#$ -t 1-${N_BINDETECT}
#$ -tc ${STEP10_TC}
#$ -pe smp 16
#$ -o ${LOG_DIR}/stage3_step10_bindetect
$(hold_directive "$JOB_W9_ID")
export OPENBLAS_CORETYPE="\${OPENBLAS_CORETYPE:-Haswell}"
export MKL_ENABLE_INSTRUCTIONS="\${MKL_ENABLE_INSTRUCTIONS:-AVX2}"
export NUMEXPR_MAX_THREADS="\${NUMEXPR_MAX_THREADS:-1}"
export BATCH_DIR="${BATCH_DIR}"
export STAGE3_META_DIR="${STAGE3_DAG_META}"
export LOG_DIR="${LOG_DIR}/stage3_step10_bindetect"
export GENOME_FA="${GENOME_FA_EXPORT}"
export BLACKLIST="${BLACKLIST_EXPORT}"
export MOTIF="${MOTIF_EXPORT}"
export PIPELINE_ALERT_EMAIL="${ALERT_EMAIL}"
exec "${SCRIPT_DIR}/run_pipeline_step10_bindetect_array.sh"
EOF
    chmod +x "${W10_WRAPPER}"

    JOB_W10_RAW=$(qsub "${W10_WRAPPER}" 2>&1) || true
    JOB_W10_ID=$(qsub_master_id "$JOB_W10_RAW")
    if [[ -z "$JOB_W10_ID" ]]; then
        echo "ERROR: Stage 3 Step 10 submission failed: $JOB_W10_RAW" >&2
        exit 1
    fi
    printf '%s\n' "$JOB_W10_RAW"
    echo "  Job ID   : ${JOB_W10_ID}"
    echo ""
else
    if (( N_BINDETECT < 1 )); then
        echo "[Stage 3 Step 10] Skipped - no rows with condition_2 set in study_pairs.tsv (BINDetect N/A)"
    else
        echo "[Stage 3 Step 10] Skipped (START_STEP=${START_STEP})"
    fi
    echo ""
fi
else
    echo "[Stage 3 Steps 8-10] Skipped TOBIAS steps (RUN_TOBIAS=${RUN_TOBIAS})"
    echo ""
    JOB_W8_ID=""
    JOB_W9_ID=""
    JOB_W10_ID=""
fi

# =============================================================================
# Submission summary
# =============================================================================
echo "============================================================"
echo "  All stages submitted"
echo "============================================================"
if [[ -n "$JOB1_ID" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  tc=%d]\n" \
        "Stage 1 (download)" "${JOB1_ID}" "${N_DOWNLOAD}" "${STAGE1_TC}"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 1 (download)" "Skipped" "${START_STEP}"
fi
if [[ -n "$JOB2_ID" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  %s]\n" \
        "Stage 2 (steps 1-4)" "${JOB2_ID}" "${N_ANALYSIS}" "$(hold_label "$JOB1_ID")"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 2 (steps 1-4)" "Skipped" "${START_STEP}"
fi
if [[ -n "$JOB_W5_ID" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  %s]\n" \
        "Stage 3 Step 5 (merge)" "${JOB_W5_ID}" "${N_COND}" "$(hold_label "$JOB2_ID")"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 3 Step 5 (merge)" "Skipped" "${START_STEP}"
fi
if [[ -n "$JOB_W6_ID" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  %s]\n" \
        "Stage 3 Step 6 (MACS2)" "${JOB_W6_ID}" "${N_COND}" "$(hold_label "$JOB_W5_ID")"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 3 Step 6 (MACS2)" "Skipped" "${START_STEP}"
fi
if [[ -n "$JOB_W7_ID" ]]; then
    printf "  %-26s Job %-10s [single job  %s]\n" \
        "Stage 3 Step 7 (peaks)" "${JOB_W7_ID}" "$(hold_label "$JOB_W6_ID")"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 3 Step 7 (peaks)" "Skipped" "${START_STEP}"
fi
if [[ -n "$JOB_W8_ID" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  %s]\n" \
        "Stage 3 Step 8 (ATACorrect)" "${JOB_W8_ID}" "${N_STUDY_COND}" "$(hold_label "$JOB_W7_ID")"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 3 Step 8 (ATACorrect)" "Skipped" "${START_STEP}"
fi
if [[ -n "$JOB_W9_ID" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  %s]\n" \
        "Stage 3 Step 9 (Footprints)" "${JOB_W9_ID}" "${N_STUDY_COND}" "$(hold_label "$JOB_W8_ID")"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 3 Step 9 (Footprints)" "Skipped" "${START_STEP}"
fi
if [[ -n "${JOB_W10_ID}" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  %s]\n" \
        "Stage 3 Step 10 (BINDetect)" "${JOB_W10_ID}" "${N_BINDETECT}" "$(hold_label "$JOB_W9_ID")"
else
    printf "  %-26s %-14s [START_STEP=%s]\n" "Stage 3 Step 10 (BINDetect)" "Skipped" "${START_STEP}"
fi
echo ""
echo "Monitor:"
echo "  qstat -u \$USER"
echo ""
echo "Follow live logs (examples):"
echo "  tail -f ${LOG_DIR}/stage1_download/download.log.1"
echo "  tail -f ${LOG_DIR}/stage2_steps1_4/steps1_4.log.1"
echo "  tail -f ${LOG_DIR}/stage3_step7_peaks/step7.log"
echo "  Task logs under  ${LOG_DIR}/stage3_step*/"
echo ""
CANCEL_LIST=()
for job_id in "${JOB1_ID}" "${JOB2_ID}" "${JOB_W5_ID}" "${JOB_W6_ID}" "${JOB_W7_ID}" "${JOB_W8_ID}" "${JOB_W9_ID}" "${JOB_W10_ID}"; do
    [[ -n "$job_id" ]] && CANCEL_LIST+=( "$job_id" )
done
if (( ${#CANCEL_LIST[@]} > 0 )); then
    echo "Cancel submitted jobs:"
    echo "  qdel ${CANCEL_LIST[*]}"
else
    echo "Cancel submitted jobs: none"
fi
echo "============================================================"
