#!/usr/bin/env bash

pipeline_alert_email() {
  printf '%s' "${PIPELINE_ALERT_EMAIL:-${MYELIN_ALERT_EMAIL:-}}"
}

pipeline_alert_enabled() {
  [[ -n "$(pipeline_alert_email)" ]] && command -v mail >/dev/null 2>&1
}

pipeline_alert_tail_log() {
  local log_path="${1:-}"
  [[ -n "${log_path}" && -f "${log_path}" ]] || return 0
  printf '\nLast 80 log lines (%s):\n' "${log_path}"
  tail -n 80 "${log_path}" 2>/dev/null || true
}

pipeline_send_failure_email() {
  local exit_code="${1:-1}"
  local line_no="${2:-unknown}"
  local command_text="${3:-unknown}"
  local email body_file

  pipeline_alert_enabled || return 0
  email="$(pipeline_alert_email)"
  body_file="$(mktemp)"

  {
    printf 'Pipeline task failed.\n\n'
    printf 'Stage: %s\n' "${PIPELINE_ALERT_STAGE:-unknown}"
    printf 'Batch dir: %s\n' "${BATCH_DIR:-${PIPELINE_ROOT:-unknown}}"
    printf 'Host: %s\n' "$(hostname 2>/dev/null || printf unknown)"
    printf 'Job ID: %s\n' "${JOB_ID:-unknown}"
    printf 'Task ID: %s\n' "${SGE_TASK_ID:-${TASK_ID:-n/a}}"
    printf 'Exit code: %s\n' "${exit_code}"
    printf 'Line: %s\n' "${line_no}"
    printf 'Command: %s\n' "${command_text}"
    printf 'Log: %s\n' "${PIPELINE_ALERT_LOG:-n/a}"
    printf 'Date: %s\n' "$(date '+%F %T %Z')"
    pipeline_alert_tail_log "${PIPELINE_ALERT_LOG:-}"
  } > "${body_file}"

  mail -s "[ATAC pipeline] ${PIPELINE_ALERT_STAGE:-task failed} :: ${JOB_ID:-no-job}" "${email}" < "${body_file}" || true
  rm -f "${body_file}"
}

pipeline_alert_on_error() {
  local exit_code=$?
  local line_no="${1:-unknown}"
  local command_text="${2:-${BASH_COMMAND:-unknown}}"
  trap - ERR
  pipeline_send_failure_email "${exit_code}" "${line_no}" "${command_text}"
  return "${exit_code}"
}

pipeline_alert_init() {
  PIPELINE_ALERT_STAGE="${1:-pipeline task}"
  PIPELINE_ALERT_LOG="${2:-${PIPELINE_ALERT_LOG:-}}"
  export PIPELINE_ALERT_STAGE PIPELINE_ALERT_LOG
  trap 'pipeline_alert_on_error "${LINENO}" "${BASH_COMMAND}"' ERR
}
