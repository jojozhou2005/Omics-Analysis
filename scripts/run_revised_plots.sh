#!/usr/bin/env bash
set -euo pipefail

# Runs repressor-highlight volcano plots for the first-priority cell types:
# macrophage, microglia, and endothelial cells. Original plots are untouched.

PY=${PY:-python3}
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "${SCRIPT_DIR}/.." && pwd)
VENV="${PROJECT_ROOT}/.venv_viz"
ARCHIVE="${PROJECT_ROOT}/archive/deliverables_legacy_2026-09-27"
OUT="${ARCHIVE}/legacy_derived/figures_repressor_highlight_first_pass"
PLOT_DIR="$OUT/plots"
TABLE_DIR="$OUT/tables"
SCRIPT="${PROJECT_ROOT}/pipeline/orchestration/scripts/tobias_postprocess/visualize_bindetect_repressor_highlight.py"
export MPLCONFIGDIR=/scratch/codex-matplotlib-repressor-footprinting

echo "Using Python: $(command -v "$PY")"
$PY -V

if [ -d "$VENV" ]; then
  echo "Reusing existing venv: $VENV"
else
  echo "Creating venv: $VENV"
  $PY -m venv "$VENV"
fi

# Dependency installation is opt-in; reuse the existing environment by default.
if [ "${INSTALL_DEPS:-0}" = "1" ]; then
  "$VENV/bin/python" -m pip install --upgrade pip setuptools wheel
  "$VENV/bin/python" -m pip install matplotlib pandas seaborn
fi

mkdir -p "$PLOT_DIR" "$TABLE_DIR"
mkdir -p "$MPLCONFIGDIR"

# Process each bindetect file in the three requested cell-type collections.
find \
  "${ARCHIVE}/intermediate_tobias/macrophage_tobias_matrices" \
  "${ARCHIVE}/intermediate_tobias/microglia_tobias_matrices" \
  "${ARCHIVE}/intermediate_tobias/endothelial_tobias_matrices" \
  -type f -name bindetect_results.txt | sort | while read -r bfile; do
  dir=$(dirname "$bfile")
  header=$(head -n1 "$bfile")
  change_col=$(echo "$header" | tr '\t' '\n' | awk '/_change$/{print; exit}')
  pval_col=$(echo "$header" | tr '\t' '\n' | awk '/_pvalue$/{print; exit}')
  if [ -z "$change_col" ] || [ -z "$pval_col" ]; then
    echo "Skipping (no change/pvalue pair found): $bfile"
    continue
  fi
  cond1=$(echo "$header" | tr '\t' '\n' | awk '/_mean_score$/{sub(/_mean_score$/, ""); print; exit}')
  cond2=$(echo "$header" | tr '\t' '\n' | awk '/_mean_score$/{n++; if(n==2){sub(/_mean_score$/, ""); print; exit}}')
  cell_type=$(echo "$bfile" | awk -F/ '{for(i=1;i<=NF;i++){if($i=="macrophage_tobias_matrices")print "Macrophage"; if($i=="microglia_tobias_matrices")print "Microglia"; if($i=="endothelial_tobias_matrices")print "Endothelial"}}')
  accession=$(echo "$bfile" | rg -o 'GSE[0-9]+' | sort -u | awk 'BEGIN{ORS=""} NR>1{printf "_"} {printf "%s",$0}')
  safe_cond1=$(echo "$cond1" | sed -E 's/Î²/beta/g; s/β/beta/g; s/Î±/alpha/g; s/α/alpha/g; s/[^[:alnum:]+.-]+/_/g; s/^_+//; s/_+$//' | cut -c1-90)
  safe_cond2=$(echo "$cond2" | sed -E 's/Î²/beta/g; s/β/beta/g; s/Î±/alpha/g; s/α/alpha/g; s/[^[:alnum:]+.-]+/_/g; s/^_+//; s/_+$//' | cut -c1-90)
  output_label="${cell_type}_${accession}__EXPERIMENT-${safe_cond1}__vs__CONTROL_OR_REFERENCE-${safe_cond2}"
  plot_title="${cell_type} ${accession} | experimental: ${cond1} | control/reference: ${cond2}"
  echo "Processing: $bfile (cond1='$cond1' cond2='$cond2')"
  "$VENV/bin/python" "$SCRIPT" \
    --bindetect "$bfile" \
    --postprocess "$dir" \
    --outdir "$PLOT_DIR" --table-outdir "$TABLE_DIR" \
    --study "$(basename "$dir")" \
    --output-label "$output_label" --plot-title "$plot_title" \
    --cond1 "$cond1" --cond2 "$cond2" \
    --highlight-repressors --volcano-only || echo "Plot failed for: $bfile"
done

awk 'FNR == 1 && NR != 1 {next} {print}' \
  "$TABLE_DIR"/significant_repressors_*.tsv \
  > "$TABLE_DIR"/all_significant_inflammation_restraining_tf_motifs.tsv

"$VENV/bin/python" \
  "${PROJECT_ROOT}/pipeline/orchestration/scripts/tobias_postprocess/summarize_repressor_hits.py" \
  "$TABLE_DIR"/all_significant_inflammation_restraining_tf_motifs.tsv "$TABLE_DIR"

"$VENV/bin/python" \
  "${PROJECT_ROOT}/pipeline/orchestration/scripts/tobias_postprocess/organize_repressor_plots.py" \
  "$PLOT_DIR" "$TABLE_DIR/plot_context_classification.tsv"

echo "All done. Outputs in: $OUT"
find "$OUT" -maxdepth 2 -type f -print | sort | sed -n '1,200p'
