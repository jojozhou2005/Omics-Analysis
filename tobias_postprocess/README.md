# TOBIAS postprocess: TF×CRE matrices

Build TF–peak matrices from TOBIAS BINDetect output (full → sig UP/DW continuous → per-direction binary → merged binary), matching the usual lab step order.

**Logic**: use overview `log2fc`, filter by bound status, aggregate per peak. Upregulated TFs: among positive values, top 10% largest → 1; downregulated TFs: among negative values, top 10% most negative → 1.

## Requirements

- Python 3.7+ (conda `tobias_shared` recommended)
- pandas, numpy

## Usage

### Single run

```bash
cd /projectnb/cepinet/users/jytu/ATAC_pipeline

/projectnb/cepinet/users/jytu/conda_envs/tobias_shared/bin/python tobias_postprocess/main.py \
  --bindetect-dir batch/batch_20260208_162958/tobias/by_study/HUVEC/BINDetect
```

### Submit to a compute node

```bash
qsub tobias_postprocess/run_tobias_postprocess.sh
```

## Outputs (under `<bindetect-dir>/postprocess/` by default)

| Step | Files |
|------|--------|
| 1 | `TFBSlog2FCsum_<study>.txt` — all TFs × peaks (continuous log2fc sum per peak) |
| 2 | `TFBSlog2FCsum_<study>_sigUPTF.txt`, `..._sigDWTF.txt` — significant UP / DOWN TFs (continuous) |
| 3 | `TFBSlog2FCsum_<study>_sigUPTF_dfTF-dfCRE.txt`, `..._sigDWTF_dfTF-dfCRE.txt` — binary (0/1) per direction |
| 4 | `TFBSlog2FCsum_<study>_sigTF_dfTF-dfCRE.txt` — merged binary: UP columns then DOWN columns |

Pass `--numbered-steps` to prefix filenames with `1.` … `4.` (e.g. `1.TFBSlog2FCsum_IFNg.txt`, `3...._sigDWTF_dfTF-dfCRE.txt`) to mirror numbered lab outputs.

`<study>` defaults to the parent folder name of `BINDetect` (e.g. `IFNg` for `.../IFNg/BINDetect`).

## Parameters

| Parameter | Description |
|-----------|-------------|
| `--bindetect-dir` | BINDetect directory |
| `--peaks` | Optional BED |
| `--quantile` | Top 10% cutoff (default 0.9) |
| `--numbered-steps` | Prefix outputs with `1.`–`4.` step numbers |

## Benchmark vs another run (TF-level + CRE-level)

Script: [`benchmark/compare_benchmark.py`](benchmark/compare_benchmark.py)

- **(a) TF global**: two `bindetect_results.txt` files → scatter of BINDetect `change` and of −log10(p), merged on `output_prefix`. **Use only when the biological contrast is the same** (e.g. both IFNg vs Control).
- **(b) CRE-level**: two `TFBSlog2FCsum_<study>.txt` (postprocess step 1) → per-TF Pearson/Spearman on intersecting peaks, histogram of Pearson r, and example TF–CRE scatter panels.

```bash
cd /projectnb/cepinet/users/jytu/ATAC_pipeline

/projectnb/cepinet/users/jytu/conda_envs/tobias_shared/bin/python tobias_postprocess/benchmark/compare_benchmark.py \
  --matrix-a batch/batch_20260208_162958/tobias/by_study/IFNg/BINDetect/postprocess/TFBSlog2FCsum_IFNg.txt \
  --matrix-b /projectnb/cepinet/users/TingTingFu/Proj.endoGlrx1/endo_across_contexts/IFNg/1.TFBSlog2FCsum_IFNg.txt \
  --label-a jytu_IFNg --label-b TTFu_IFNg \
  --outdir batch/batch_20260208_162958/tobias/by_study/IFNg/BINDetect/postprocess/benchmark_vs_TTFu_IFNg_matrix
```

Use real relative or absolute paths as above; a literal `.../` in the argument is a placeholder only and will not work.

Optional TF-level plots (both contrasts must match):

```bash
# same command plus:
 --bindetect-a batch/batch_20260208_162958/tobias/by_study/IFNg/BINDetect/bindetect_results.txt \
  --bindetect-b /path/to/other/bindetect_results.txt
```

Batch wrapper (matrix-only by default): [`benchmark/run_compare_benchmark.sh`](benchmark/run_compare_benchmark.sh). Set `RUN_BINDETECT=1` only when the other `bindetect_results.txt` is the same comparison as yours.

**TF column matching:** By default `--tf-match relaxed` pairs columns on the JASPAR **base name** (text before `_MA`), then prefers identical full headers or the same `MAxxxx.y` id. Use `--tf-match exact` only if you require identical strings (often ~100s of TFs vs ~700+ relaxed). Unresolved multi-motif bases are skipped (see log: `skipped … TF base names`).

**Per-TF scatter PNGs (many files):** pass `--write-all-tf-scatters` to write one CRE scatter per TF pair under `outdir/per_tf_scatters/` (name pattern `0000_TFLabel.png`). Use `--all-scatters-max N` to cap count. From the cluster: `WRITE_ALL_TF_SCATTERS=1 qsub tobias_postprocess/benchmark/run_compare_benchmark.sh`.
