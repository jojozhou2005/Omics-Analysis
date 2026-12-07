#!/bin/bash

#$ -P cepinet
#$ -N tobias_benchmark
# (notification address removed; mail goes to the submitting user)
#$ -m abe
#$ -cwd
#$ -j y
#$ -l h_rt=2:00:00
#$ -l mem_per_core=8G
#$ -pe omp 4
#$ -o compare_benchmark.log
#$ -e compare_benchmark.err
#
# 默认: microglia H1 vs H1-IFN（你的 batch_20260423_161857 GSE173316） vs 婷婷
#   (1) TF 层面: 两个 bindetect_results.txt 的 change 与 -log10(p) 相关/散点
#   (2) TF×CRE: 两个 TFBSlog2FCsum 矩阵在峰交集上逐 TF 的 Pearson/Spearman（CRE 上向量相关）
# 产出: benchmark_tf_level_*.png, benchmark_cre_per_tf_correlation.tsv, benchmark_cre_*.png
# 若只要 CRE、不做 TF：RUN_BINDETECT=0
# 更多示例面板: EXAMPLE_TFS=24 ； 每 TF 一图: WRITE_ALL_TF_SCATTERS=1
# Top 50 TF、每页 10 子图共 5 页: WRITE_TOP_TF_CRE_GRID=1（需 RUN_BINDETECT=1 或已有 benchmark_bindetect_merged.tsv）

set -euo pipefail
PROJECT_DIR="/projectnb/cepinet/users/jytu/ATAC_pipeline"
cd "${PROJECT_DIR}"

PYTHON="${PYTHON:-/projectnb/cepinet/users/jytu/conda_envs/tobias_shared/bin/python}"

# 你的 GSE173316（H1 / H1-IFN）TOBIAS 后处理输出
MINE_BINDIR="${MINE_BINDIR:-batch/batch_20260423_161857/tobias/by_study/GSE173316/BINDetect}"
MINE_MATRIX="${MINE_MATRIX:-${MINE_BINDIR}/postprocess/TFBSlog2FCsum_GSE173316.txt}"
# 婷婷: 同一对比的 matrix + BINDetect
OTHER_MATRIX="${OTHER_MATRIX:-/projectnb/cepinet/users/TingTingFu/Proj.RegNetDB/footprinting_datasets/CRElog2FCsum_context_matrix/raw_log2FCsum_matrix/MG-H1-IFN_TFBSlog2FCsum.txt}"
OUTDIR="${OUTDIR:-${MINE_BINDIR}/postprocess/benchmark_vs_TTFu_MG_H1_IFN}"

OTHER_BINDETECT="${OTHER_BINDETECT:-/projectnb/cepinet/users/TingTingFu/Proj.RegNetDB/ATAC-seq/microglia-IFN-2023-GSE206479/TOBIAS/BINDetect_H1_merge/H1vsH1-IFN/bindetect_results.txt}"
# 1=跑 TF 层 bindetect 对比；0=只跑 TF×CRE 矩阵
RUN_BINDETECT="${RUN_BINDETECT:-1}"
# 1=对 A 侧 (你的) change 取反，与婷婷 (B) 的 contrast 方向对齐；0=原样
NEGATE_A_CHANGE="${NEGATE_A_CHANGE:-1}"
# 1=CRE 矩阵对比时在内存里对 A 整表 ×(-1)，不改动磁盘上的 TFBSlog2FCsum；0=原样
NEGATE_A_MATRIX="${NEGATE_A_MATRIX:-1}"

ARGS=(
  --matrix-a "${MINE_MATRIX}"
  --matrix-b "${OTHER_MATRIX}"
  --label-a "jytu_GSE173316_H1-IFN"
  --label-b "TTFu_MG-H1-IFN"
  --tf-match "${TF_MATCH:-relaxed}"
  --example-tfs "${EXAMPLE_TFS:-12}"
  --outdir "${OUTDIR}"
)
if [[ "${WRITE_ALL_TF_SCATTERS:-0}" == "1" ]]; then
  ARGS+=( --write-all-tf-scatters )
  [[ -n "${ALL_SCATTERS_MAX:-}" ]] && ARGS+=( --all-scatters-max "${ALL_SCATTERS_MAX}" )
fi
if [[ "${WRITE_TOP_TF_CRE_GRID:-0}" == "1" ]]; then
  ARGS+=( --write-top-tf-cre-grid )
  [[ -n "${TOP_TF_CRE_GRID_N:-}" ]] && ARGS+=( --top-tf-cre-grid-n "${TOP_TF_CRE_GRID_N}" )
  [[ -n "${TOP_TF_CRE_PANELS_PER_FIG:-}" ]] && ARGS+=( --top-tf-cre-panels-per-fig "${TOP_TF_CRE_PANELS_PER_FIG}" )
  [[ -n "${TOP_TF_GRID_NCOLS:-}" ]] && ARGS+=( --top-tf-grid-ncols "${TOP_TF_GRID_NCOLS}" )
  [[ -n "${TOP_TF_RANK_BY:-}" ]] && ARGS+=( --top-tf-rank-by "${TOP_TF_RANK_BY}" )
fi

if [[ "${RUN_BINDETECT}" == "1" ]]; then
  ARGS+=( --bindetect-a "${MINE_BINDIR}/bindetect_results.txt" )
  ARGS+=( --bindetect-b "${OTHER_BINDETECT}" )
  if [[ "${NEGATE_A_CHANGE}" == "1" ]]; then
    ARGS+=( --negate-a-change )
  fi
fi
if [[ "${NEGATE_A_MATRIX}" == "1" ]]; then
  ARGS+=( --negate-a-matrix )
fi

echo "=== compare_benchmark ==="
echo "OUTDIR=${OUTDIR}"
"${PYTHON}" tobias_postprocess/benchmark/compare_benchmark.py "${ARGS[@]}"
