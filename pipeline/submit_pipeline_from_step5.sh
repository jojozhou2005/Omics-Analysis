#!/bin/bash
# =============================================================================
# ATAC-seq Stage 3 only — submit Step 5–10 (resume after Stage 2 is done)
# =============================================================================
# This is a sibling of submit_pipeline.sh: same wrappers, same run_pipeline_step*
# drivers, but does NOT run Stage 1 (download) or Stage 2 (steps 1–4).
#
# Step 5: NO -hold_jid to Stage 1/2 (resume mode).
# Steps 6–10: each qsub uses -hold_jid on the immediately previous Stage-3 job id:
#   Step6  -hold_jid $JOB_W5  |  Step7  -hold_jid $JOB_W6  |  Step8  -hold_jid $JOB_W7
#   Step9  -hold_jid $JOB_W8  |  Step10 -hold_jid $JOB_W9  (if BINDetect runs)
#
# Array jobs use -o <log_dir>/sge/ (directory) so SGE does not require a unique
# filename per task; avoids Eqw when a fixed -o merge.log already exists.
#
# Usage:
#   ./submit_pipeline_from_step5.sh <BATCH_DIR>
#
# Prerequisite:
#   For every sample row in <BATCH_DIR>/samples.tsv, these must exist (preflight):
#     <BATCH_DIR>/bam/<sample>.sorted.bam
#   To skip the check:  SKIP_BAM_CHECK=1 ./submit_pipeline_from_step5.sh <BATCH_DIR>
#
# Also required (same as full pipeline):
#   samples.tsv, study_pairs.tsv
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

# =============================================================================
# Arguments
# =============================================================================
BATCH_DIR="${1:-}"

if [[ -z "$BATCH_DIR" ]]; then
    echo "Usage: $0 <BATCH_DIR>"
    echo ""
    echo "  Resubmit Stage 3 (steps 5–10) for an existing batch."
    echo "  Stage 2 BAMs must already exist: bam/<sample>.sorted.bam"
    echo ""
    echo "  Optional: SKIP_BAM_CHECK=1 $0 <BATCH_DIR>  (skip BAM preflight)"
    exit 1
fi

[[ "$BATCH_DIR" != /* ]] && BATCH_DIR="${PWD}/${BATCH_DIR}"

if [[ ! -d "$BATCH_DIR" ]]; then
    echo "ERROR: BATCH_DIR not found: $BATCH_DIR" >&2
    exit 1
fi

SAMPLES_TSV="${BATCH_DIR}/samples.tsv"
if [[ ! -f "$SAMPLES_TSV" ]]; then
    echo "ERROR: samples.tsv not found: $SAMPLES_TSV" >&2
    exit 1
fi

STUDY_PAIRS="${BATCH_DIR}/study_pairs.tsv"
if [[ ! -f "$STUDY_PAIRS" ]]; then
    echo "ERROR: study_pairs.tsv not found: $STUDY_PAIRS" >&2
    exit 1
fi

# =============================================================================
# Counts + DAG metadata (must match submit_pipeline.sh)
# =============================================================================
N_ANALYSIS=$(tail -n +2 "$SAMPLES_TSV" | grep -c '[^[:space:]]' || true)
if [[ $N_ANALYSIS -eq 0 ]]; then
    echo "ERROR: samples.tsv has no data rows: $SAMPLES_TSV" >&2
    exit 1
fi

LOG_DIR="${BATCH_DIR}/logs"
STAGE3_DAG_META="${LOG_DIR}/stage3_dag"
mkdir -p \
    "${STAGE3_DAG_META}" \
    "${LOG_DIR}/stage3_step5_merge" \
    "${LOG_DIR}/stage3_step6_macs" \
    "${LOG_DIR}/stage3_step7_peaks" \
    "${LOG_DIR}/stage3_step8_atacorrect" \
    "${LOG_DIR}/stage3_step9_footprint" \
    "${LOG_DIR}/stage3_step10_bindetect" \
    "${LOG_DIR}/stage3_step7_peaks/sge"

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

# SGE stdout dirs for array jobs (one directory per step; SGE names files inside)
mkdir -p \
    "${LOG_DIR}/stage3_step5_merge/sge" \
    "${LOG_DIR}/stage3_step6_macs/sge" \
    "${LOG_DIR}/stage3_step8_atacorrect/sge" \
    "${LOG_DIR}/stage3_step9_footprint/sge" \
    "${LOG_DIR}/stage3_step10_bindetect/sge"

# =============================================================================
# Preflight: per-sample BAMs from Stage 2
# =============================================================================
if [[ -z "${SKIP_BAM_CHECK:-}" ]]; then
    missing=0
    while IFS=$'\t' read -r sample _c _rest || [[ -n "${sample:-}" ]]; do
        [[ -z "${sample// }" ]] && continue
        bam="${BATCH_DIR}/bam/${sample}.sorted.bam"
        if [[ ! -f "$bam" ]]; then
            echo "ERROR: missing Stage 2 BAM (run steps 1–4 first): $bam" >&2
            missing=$((missing + 1))
        fi
    done < <(tail -n +2 "$SAMPLES_TSV")
    if (( missing > 0 )); then
        echo "ERROR: ${missing} missing BAM file(s). Fix Stage 2 or set SKIP_BAM_CHECK=1 to override." >&2
        exit 1
    fi
else
    echo "WARNING: SKIP_BAM_CHECK=1 — not verifying bam/<sample>.sorted.bam" >&2
fi

# =============================================================================
# Overview
# =============================================================================
echo "============================================================"
echo "  ATAC-seq — Stage 3 only (from Step 5)"
echo "============================================================"
echo "  BATCH_DIR   : ${BATCH_DIR}"
echo "  SAMPLES_TSV : ${SAMPLES_TSV}"
echo "  STUDY_PAIRS : ${STUDY_PAIRS}"
echo ""
echo "  Samples          : ${N_ANALYSIS}"
echo "  Conditions       : ${N_COND}  (Step 5–6 array)"
echo "  Study x cond rows: ${N_STUDY_COND}  (Step 8–9)"
echo "  BINDetect pairs  : ${N_BINDETECT}  (Step 10)"
echo ""
if [[ -n "${ALERT_EMAIL}" ]]; then
echo "  Alert email      : ${ALERT_EMAIL}"
else
echo "  Alert email      : disabled (set PIPELINE_ALERT_EMAIL or MYELIN_ALERT_EMAIL)"
fi
echo ""
echo "  Step 5: no -hold_jid to Stage 2; SGE stdout: .../stage3_step5_merge/sge/"
echo "  LOG_DIR / DAG: ${STAGE3_DAG_META}"
echo "============================================================"
echo ""

# =============================================================================
# Step 5 — merge (no hold on Stage 2)
# =============================================================================
echo "[Stage 3 Step 5] merge array 1-${N_COND}  tc=${STEP56_TC}  (no hold on earlier stages)"
W5_SGE_DIR="${LOG_DIR}/stage3_step5_merge/sge"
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
#$ -o ${W5_SGE_DIR}/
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
echo "  SGE out  : ${W5_SGE_DIR}/ (task logs still: ${LOG_DIR}/stage3_step5_merge/task_*.log)"
echo ""

# --- Step 6: MACS2 ---
echo "[Stage 3 Step 6] MACS2 array 1-${N_COND}  hold_jid ${JOB_W5_ID}"
W6_SGE_DIR="${LOG_DIR}/stage3_step6_macs/sge"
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
#$ -o ${W6_SGE_DIR}/
#$ -hold_jid ${JOB_W5_ID}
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

# --- Step 7 ---
echo "[Stage 3 Step 7] union + study peaks  hold_jid ${JOB_W6_ID}"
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
#$ -o ${W7_LOG}
#$ -hold_jid ${JOB_W6_ID}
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

# --- Step 8 ---
echo "[Stage 3 Step 8] ATACorrect array 1-${N_STUDY_COND}  tc=${STEP89_TC}  hold_jid ${JOB_W7_ID}"
W8_SGE_DIR="${LOG_DIR}/stage3_step8_atacorrect/sge"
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
#$ -o ${W8_SGE_DIR}/
#$ -hold_jid ${JOB_W7_ID}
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

# --- Step 9 ---
echo "[Stage 3 Step 9] FootprintScores array 1-${N_STUDY_COND}  tc=${STEP89_TC}  hold_jid ${JOB_W8_ID}"
W9_SGE_DIR="${LOG_DIR}/stage3_step9_footprint/sge"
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
#$ -o ${W9_SGE_DIR}/
#$ -hold_jid ${JOB_W8_ID}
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

JOB_W10_ID=""
if (( N_BINDETECT >= 1 )); then
    echo "[Stage 3 Step 10] BINDetect array 1-${N_BINDETECT}  tc=${STEP10_TC}  hold_jid ${JOB_W9_ID}"
    W10_SGE_DIR="${LOG_DIR}/stage3_step10_bindetect/sge"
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
#$ -t 1-${N_BINDETECT}
#$ -tc ${STEP10_TC}
#$ -pe smp 16
#$ -o ${W10_SGE_DIR}/
#$ -hold_jid ${JOB_W9_ID}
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
    echo "[Stage 3 Step 10] Skipped — no rows with condition_2 in study_pairs.tsv"
    echo ""
fi

# =============================================================================
# Summary
# =============================================================================
echo "============================================================"
echo "  Stage 3 (Step 5–10) submitted"
echo "============================================================"
printf "  %-26s Job %-10s [Array 1-%d  (no hold on Stg2) ]\n" \
    "Step 5 (merge)" "${JOB_W5_ID}" "${N_COND}"
printf "  %-26s Job %-10s [Array 1-%d  hold %s]\n" \
    "Step 6 (MACS2)" "${JOB_W6_ID}" "${N_COND}" "${JOB_W5_ID}"
printf "  %-26s Job %-10s [single job  hold %s]\n" \
    "Step 7 (peaks)" "${JOB_W7_ID}" "${JOB_W6_ID}"
printf "  %-26s Job %-10s [Array 1-%d  hold %s]\n" \
    "Step 8 (ATACorrect)" "${JOB_W8_ID}" "${N_STUDY_COND}" "${JOB_W7_ID}"
printf "  %-26s Job %-10s [Array 1-%d  hold %s]\n" \
    "Step 9 (Footprints)" "${JOB_W9_ID}" "${N_STUDY_COND}" "${JOB_W8_ID}"
if [[ -n "${JOB_W10_ID}" ]]; then
    printf "  %-26s Job %-10s [Array 1-%d  hold %s]\n" \
        "Step 10 (BINDetect)" "${JOB_W10_ID}" "${N_BINDETECT}" "${JOB_W9_ID}"
fi
echo ""
echo "Monitor:  qstat -u \$USER"
echo "Step 7 log:  tail -f ${LOG_DIR}/stage3_step7_peaks/step7.log"
echo "Array SGE stdout:  ls ${LOG_DIR}/stage3_step5_merge/sge/"
echo "Per-task pipeline logs:  ${LOG_DIR}/stage3_step*/task_*.log"
echo ""
CANCEL_LIST=( "${JOB_W5_ID}" "${JOB_W6_ID}" "${JOB_W7_ID}" "${JOB_W8_ID}" "${JOB_W9_ID}" )
[[ -n "${JOB_W10_ID}" ]] && CANCEL_LIST+=( "${JOB_W10_ID}" )
echo "Cancel these jobs:"
echo "  qdel ${CANCEL_LIST[*]}"
echo "============================================================"
