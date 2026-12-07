#!/usr/bin/env bash
# Sourced by pipeline/run_pipeline.sh (steps 5–10) and by Stage 3 per-step array scripts.
# Expects: cwd is BATCH_DIR; conda TOBIAS env active when running TOBIAS steps.
# Optional env: GENOME_FA BLACKLIST MOTIF THREADS

: "${THREADS:=${NSLOTS:-8}}"
# Defaults assume cwd is batch dir; callers should export GENOME_FA / BLACKLIST / MOTIF (submit_pipeline.sh does).
GENOME_FA="${GENOME_FA:-${PWD}/fixed_pipeline/refs/hg38/hg38.fa}"
BLACKLIST="${BLACKLIST:-${PWD}/fixed_pipeline/refs/hg38/hg38-blacklist.v2.bed}"
MOTIF="${MOTIF:-${PWD}/fixed_pipeline/refs/hg38/motif.jaspar}"

stage3_prepare_tobias_runtime() {
  local cache_root="${PWD}/.cache"
  export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${cache_root}}"
  export GENOMEPY_CACHE_DIR="${GENOMEPY_CACHE_DIR:-${XDG_CACHE_HOME}/genomepy}"
  export MPLCONFIGDIR="${MPLCONFIGDIR:-${XDG_CACHE_HOME}/matplotlib}"
  mkdir -p "${XDG_CACHE_HOME}" "${GENOMEPY_CACHE_DIR}" "${MPLCONFIGDIR}"
}

stage3_safe_name() {
  printf '%s' "$1" | sed -E 's/[^[:alnum:]._-]+/_/g; s/^_+//; s/_+$//'
}

stage3_validate_bigwig() {
  local bw=$1
  if [[ ! -s "$bw" ]]; then
    return 1
  fi
  python - "$bw" <<'PY'
import sys

try:
    import pyBigWig
except Exception:
    sys.exit(2)

path = sys.argv[1]
try:
    bw = pyBigWig.open(path)
    if bw is None:
        raise RuntimeError("pyBigWig returned NULL")
    chroms = bw.chroms()
    if not chroms:
        raise RuntimeError("empty bigWig header")
    bw.close()
except Exception as exc:
    print(f"[ERROR] Invalid bigWig {path}: {exc}", file=sys.stderr)
    sys.exit(1)
PY
}

# ------------------------------------------------------------------------------
# Step 5 — merge replicates for one condition
# ------------------------------------------------------------------------------
stage3_step5_merge_one() {
  local cond=$1
  local safe_cond
  safe_cond="$(stage3_safe_name "$cond")"
  mkdir -p bam/merged
  local bams=()
  local sample c _
  while IFS=$'\t' read -r sample c _ || [[ -n "${sample:-}" ]]; do
    [[ -z "${sample:-}" ]] && continue
    if [[ "$c" == "$cond" ]]; then
      bams+=( "bam/${sample}.sorted.bam" )
    fi
  done < <(tail -n +2 samples.tsv)
  if (( ${#bams[@]} == 0 )); then
    echo "WARNING: no samples for condition $cond" >&2
    return 0
  fi
  samtools merge -@ "${THREADS}" \
    bam/merged/"${safe_cond}".merged.bam \
    "${bams[@]}"
  samtools index bam/merged/"${safe_cond}".merged.bam
  echo "  merged: bam/merged/${safe_cond}.merged.bam"
}

# ------------------------------------------------------------------------------
# Step 6 — MACS2 for one condition
# ------------------------------------------------------------------------------
stage3_step6_macs_one() {
  local cond=$1
  local safe_cond
  safe_cond="$(stage3_safe_name "$cond")"
  mkdir -p peaks/by_condition
  macs2 callpeak \
    -t bam/merged/"${safe_cond}".merged.bam \
    -n "${safe_cond}" \
    -g hs \
    --nomodel --shift 100 --extsize 200 \
    --broad --qvalue 0.01 --broad-cutoff 0.01 \
    --bdg \
    --outdir peaks/by_condition/"${safe_cond}"
  echo "  peaks: peaks/by_condition/${safe_cond}/"
}

# ------------------------------------------------------------------------------
# Step 7 + 7b — union peaks and per-study merged peaks
# ------------------------------------------------------------------------------
stage3_step7_union_and_study_peaks() {
  echo ""
  echo "[$(date '+%F %T')] Step 7: union peaks + study peaks"
  mkdir -p peaks/union
  cat peaks/by_condition/*/*.broadPeak \
    | sort -k1,1 -k2,2n \
    | bedtools merge \
    > peaks/union/all_merged_peaks.bed

  if [[ ! -f study_pairs.tsv ]]; then
    echo "ERROR: study_pairs.tsv not found." >&2
    return 1
  fi
  mkdir -p peaks/by_study
  local study c1 c2 study_dir out_bed safe_c1 safe_c2
  while IFS=$'\t' read -r study c1 c2 || [[ -n "${study:-}" ]]; do
    [[ "$study" == "study_id" ]] && continue
    [[ -z "${study:-}" ]] && continue
    study_dir="peaks/by_study/${study}"
    mkdir -p "$study_dir"
    out_bed="${study_dir}/merged_peaks.bed"
    safe_c1="$(stage3_safe_name "$c1")"
    safe_c2="$(stage3_safe_name "$c2")"
    if [[ -n "$c2" ]]; then
      if [[ -d "peaks/by_condition/${safe_c1}" && -d "peaks/by_condition/${safe_c2}" ]]; then
        cat peaks/by_condition/"${safe_c1}"/*.broadPeak peaks/by_condition/"${safe_c2}"/*.broadPeak \
          | sort -k1,1 -k2,2n | bedtools merge > "$out_bed"
      else
        echo "WARNING: Skipping study $study - missing peaks for ${c1} or ${c2}" >&2
        continue
      fi
    else
      if [[ -d "peaks/by_condition/${safe_c1}" ]]; then
        cat peaks/by_condition/"${safe_c1}"/*.broadPeak \
          | sort -k1,1 -k2,2n | bedtools merge > "$out_bed"
      else
        echo "WARNING: Skipping study $study - missing peaks for ${c1}" >&2
        continue
      fi
    fi
    grep -v "chrM" "$out_bed" > "${study_dir}/merged_peaks.noChrM.bed"
    awk '($3-$2)>=50' "${study_dir}/merged_peaks.noChrM.bed" > "${study_dir}/merged_peaks.strict.bed"
    echo "  [7b] study ${study}: ${out_bed}"
  done < study_pairs.tsv
  echo "[$(date '+%F %T')] Step 7 done"
}

# ------------------------------------------------------------------------------
# Step 8 — ATACorrect for one (study, condition)
# ------------------------------------------------------------------------------
stage3_step8_atacorrect_one() {
  local study=$1 cond=$2
  stage3_prepare_tobias_runtime
  local safe_cond
  safe_cond="$(stage3_safe_name "$cond")"
  local peaks_bed="peaks/by_study/${study}/merged_peaks.bed"
  if [[ ! -s "$peaks_bed" ]]; then
    echo "[ERROR] Missing peaks for ATACorrect: ${peaks_bed}" >&2
    return 1
  fi
  if [[ ! -f "bam/merged/${safe_cond}.merged.bam" ]]; then
    echo "[ERROR] Missing bam/merged/${safe_cond}.merged.bam for ATACorrect" >&2
    return 1
  fi
  local OUTDIR="tobias/by_study/${study}/ATACorrect/${safe_cond}"
  mkdir -p "$OUTDIR"
  echo "  [RUN] ATACorrect  study=${study}  cond=${cond}"
  TOBIAS ATACorrect \
    --bam bam/merged/"${safe_cond}".merged.bam \
    --genome "${GENOME_FA}" \
    --peaks "$peaks_bed" \
    --blacklist "${BLACKLIST}" \
    --cores 8 \
    --outdir "$OUTDIR"
  local corrected=("${OUTDIR}"/*_corrected.bw)
  if [[ ! -s "${corrected[0]:-}" ]]; then
    echo "[ERROR] ATACorrect did not create a corrected bigWig in ${OUTDIR}" >&2
    return 1
  fi
  if ! stage3_validate_bigwig "${corrected[0]}"; then
    echo "[ERROR] ATACorrect created an unreadable bigWig in ${OUTDIR}" >&2
    return 1
  fi
}

# ------------------------------------------------------------------------------
# Step 9 — FootprintScores for one (study, condition)
# ------------------------------------------------------------------------------
stage3_step9_footprint_one() {
  local study=$1 cond=$2
  stage3_prepare_tobias_runtime
  local safe_cond
  safe_cond="$(stage3_safe_name "$cond")"
  local strict_bed="peaks/by_study/${study}/merged_peaks.strict.bed"
  if [[ ! -s "$strict_bed" ]]; then
    echo "[ERROR] Missing strict peaks for FootprintScores: ${strict_bed}" >&2
    return 1
  fi
  local out="tobias/by_study/${study}/FootprintScores/${safe_cond}.footprints.bw"
  mkdir -p "$(dirname "$out")"
  if [[ -s "$out" ]]; then
    if stage3_validate_bigwig "$out"; then
      echo "[SKIP] FootprintScores already exists for $study/$cond"
      return 0
    fi
    echo "[WARN] Removing unreadable FootprintScores output for $study/$cond: $out" >&2
    rm -f "$out"
  fi
  local bw_list=(tobias/by_study/"${study}"/ATACorrect/"${safe_cond}"/*_corrected.bw)
  if [[ ! -e "${bw_list[0]:-}" ]]; then
    echo "[ERROR] No corrected bigWig for $study/$cond" >&2
    return 1
  fi
  if ! stage3_validate_bigwig "${bw_list[0]}"; then
    echo "[ERROR] Corrected bigWig is unreadable for $study/$cond: ${bw_list[0]}" >&2
    return 1
  fi
  echo "  [RUN] FootprintScores  study=${study}  cond=${cond}"
  TOBIAS FootprintScores \
    --signal "${bw_list[0]}" \
    --regions "$strict_bed" \
    --output "$out" \
    --extend 200 \
    --cores 1
  if [[ ! -s "$out" ]]; then
    echo "[ERROR] FootprintScores did not create ${out}" >&2
    return 1
  fi
  if ! stage3_validate_bigwig "$out"; then
    echo "[ERROR] FootprintScores created an unreadable bigWig for $study/$cond: ${out}" >&2
    return 1
  fi
}

# ------------------------------------------------------------------------------
# Step 10 — BINDetect for one study pair (requires non-empty c2)
# ------------------------------------------------------------------------------
stage3_slug() {
  stage3_safe_name "$1"
}

stage3_bindetect_outdir() {
  local study=$1 c1=$2 c2=$3
  local base="tobias/by_study/${study}/BINDetect"
  local n_pairs=0
  if [[ -f study_pairs.tsv ]]; then
    n_pairs=$(awk -F'\t' -v study="$study" '
      $1 == study && $3 != "" { n++ }
      END { print n + 0 }
    ' study_pairs.tsv)
  fi
  if (( n_pairs > 1 )); then
    printf '%s/%s_vs_%s' "$base" "$(stage3_slug "$c2")" "$(stage3_slug "$c1")"
  else
    printf '%s' "$base"
  fi
}

stage3_step10_bindetect_one() {
  local study=$1 c1=$2 c2=$3
  stage3_prepare_tobias_runtime
  local safe_c1 safe_c2
  safe_c1="$(stage3_safe_name "$c1")"
  safe_c2="$(stage3_safe_name "$c2")"
  local peaks_bed="peaks/by_study/${study}/merged_peaks.noChrM.bed"
  if [[ ! -s "$peaks_bed" ]]; then
    echo "[ERROR] Missing noChrM peaks for BINDetect: ${peaks_bed}" >&2
    return 1
  fi
  local outdir
  outdir="$(stage3_bindetect_outdir "$study" "$c1" "$c2")"
  mkdir -p "$outdir"
  local bw1="tobias/by_study/${study}/FootprintScores/${safe_c1}.footprints.bw"
  local bw2="tobias/by_study/${study}/FootprintScores/${safe_c2}.footprints.bw"
  if [[ ! -s "$bw1" || ! -s "$bw2" ]]; then
    echo "[ERROR] Missing FootprintScores for $study ($c1 or $c2)" >&2
    return 1
  fi
  if ! stage3_validate_bigwig "$bw1"; then
    echo "[ERROR] Invalid FootprintScores for $study/$c1: $bw1" >&2
    return 1
  fi
  if ! stage3_validate_bigwig "$bw2"; then
    echo "[ERROR] Invalid FootprintScores for $study/$c2: $bw2" >&2
    return 1
  fi
  echo "  [RUN] BINDetect  study=${study}  ${c2} vs ${c1}"
  TOBIAS BINDetect \
    --motifs "${MOTIF}" \
    --signals "$bw2" "$bw1" \
    --genome "${GENOME_FA}" \
    --peaks "$peaks_bed" \
    --outdir "$outdir" \
    --cond-names "$safe_c2" "$safe_c1"
  if [[ ! -s "${outdir}/bindetect_results.txt" ]]; then
    echo "[ERROR] BINDetect did not create ${outdir}/bindetect_results.txt" >&2
    return 1
  fi
}
