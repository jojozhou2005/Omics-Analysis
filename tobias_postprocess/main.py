#!/usr/bin/env python3
"""
TOBIAS BINDetect postprocess: differential TF × peak matrices.

Step 1: Full TF matrix (sum log2fc, NA for no binding).
Step 2: Sig up/down continuous matrices.
Step 3: Per-direction binary matrices (sigUPTF / sigDWTF, dfTF-dfCRE).
Step 4: Merged binary (UP + DW columns).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tobias_postprocess.matrix import (
    binarize_downregulated,
    binarize_upregulated,
    build_tf_peak_matrix_prefetched,
    matrix_with_bed_cols,
    merge_binary_matrices,
    print_matrix_stats,
)
from tobias_postprocess.overview import (
    load_peaks_bed,
    peak_union_from_prefetch,
    prefetch_tf_peak_change,
)
from tobias_postprocess.parse_bindetect import all_tf_prefixes, filter_tf_lists, load_bindetect


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Build TF×peak matrices from TOBIAS BINDetect: full, sig UP/DW continuous tables, "
            "per-direction binary matrices, and merged binary."
        )
    )
    p.add_argument(
        "--bindetect-dir",
        type=Path,
        required=True,
        help="Path to a single BINDetect folder (contains bindetect_results.txt).",
    )
    p.add_argument(
        "--peaks",
        type=Path,
        default=None,
        help="Optional BED; matrix rows are exactly these peaks.",
    )
    p.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Output directory (default: <bindetect-dir>/postprocess).",
    )
    p.add_argument(
        "--study-name",
        type=str,
        default=None,
        help="Study prefix for output files (default: parent of bindetect-dir).",
    )
    p.add_argument(
        "--logfc-threshold",
        type=float,
        default=0.0,
        help="Up if change > this; down if change < -this.",
    )
    p.add_argument(
        "--quantile",
        type=float,
        default=0.9,
        help="Top 10%% threshold (default 0.9).",
    )
    p.add_argument(
        "--numbered-steps",
        action="store_true",
        help=(
            "Prefix output filenames with step numbers like the lab workflow: "
            "1.TFBSlog2FCsum_<study>.txt, 2...._sigUPTF.txt, 3...._dfTF-dfCRE.txt, 4...._sigTF...."
        ),
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    bindetect_dir = args.bindetect_dir.resolve()
    results = bindetect_dir / "bindetect_results.txt"
    if not results.is_file():
        raise SystemExit(f"Missing {results}")

    df, contrast = load_bindetect(results)
    up, down = filter_tf_lists(df, contrast, logfc_threshold=args.logfc_threshold)
    all_tfs = all_tf_prefixes(df)

    study = args.study_name or bindetect_dir.parent.name
    outdir = (args.outdir or (bindetect_dir / "postprocess")).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    c1, c2 = contrast.condition_1, contrast.condition_2
    print(f"Conditions: {c1!r} (control) vs {c2!r} (treated)")
    print(f"All TFs: {len(all_tfs)}, Up: {len(up)}, Down: {len(down)}")

    # Step 1: Full TF matrix (sum log2fc)
    all_pf = prefetch_tf_peak_change(bindetect_dir, all_tfs, contrast)
    up_pf = {k: all_pf[k] for k in up if k in all_pf}
    down_pf = {k: all_pf[k] for k in down if k in all_pf}

    if args.peaks is not None:
        peaks_all = load_peaks_bed(args.peaks.resolve())
    else:
        peaks_all = peak_union_from_prefetch(all_pf)

    peaks_up = peaks_all if up else []
    peaks_down = peaks_all if down else []

    print(f"Peaks: {len(peaks_all)}")

    def _name(step: int, rest: str) -> str:
        """rest starts with _ or . e.g. '.txt', '_sigUPTF.txt'."""
        pfx = f"{step}." if args.numbered_steps else ""
        return f"{pfx}TFBSlog2FCsum_{study}{rest}"

    # Step 1 output: TFBSlog2FCsum_<study>.txt
    if all_tfs and peaks_all:
        full_mat = build_tf_peak_matrix_prefetched(all_pf, all_tfs, peaks_all)
        full_t = full_mat.T
        full_with_bed = matrix_with_bed_cols(full_t)
        full_with_bed.to_csv(outdir / _name(1, ".txt"), sep="\t")
        print(f"[Step 1] Wrote {_name(1, '.txt')} ({full_mat.shape[0]} TFs × {len(peaks_all)} peaks)")

    # Step 2 output: sigUPTF, sigDWTF  (matrices reused for Step 3–4)
    up_cont: pd.DataFrame | None = None
    down_cont: pd.DataFrame | None = None

    if up and peaks_up:
        up_cont = build_tf_peak_matrix_prefetched(up_pf, up, peaks_up)
        up_with_bed = matrix_with_bed_cols(up_cont.T)
        up_with_bed.to_csv(outdir / _name(2, "_sigUPTF.txt"), sep="\t")
    if down and peaks_down:
        down_cont = build_tf_peak_matrix_prefetched(down_pf, down, peaks_down)
        down_with_bed = matrix_with_bed_cols(down_cont.T)
        down_with_bed.to_csv(outdir / _name(2, "_sigDWTF.txt"), sep="\t")

    # Step 3: Binarize per direction; write each binary matrix before merge
    up_bin_t = None
    down_bin_t = None

    if up_cont is not None and peaks_up:
        binm = binarize_upregulated(up_cont, quantile_level=args.quantile)
        up_bin_t = binm.T
        print_matrix_stats("upregulated", up_bin_t)
        up_bin_bed = matrix_with_bed_cols(up_bin_t)
        up_bin_bed.to_csv(outdir / _name(3, "_sigUPTF_dfTF-dfCRE.txt"), sep="\t")
        print(f"[Step 3] Wrote {_name(3, '_sigUPTF_dfTF-dfCRE.txt')}")

    if down_cont is not None and peaks_down:
        binm = binarize_downregulated(down_cont, quantile_level=args.quantile)
        down_bin_t = binm.T
        print_matrix_stats("downregulated", down_bin_t)
        down_bin_bed = matrix_with_bed_cols(down_bin_t)
        down_bin_bed.to_csv(outdir / _name(3, "_sigDWTF_dfTF-dfCRE.txt"), sep="\t")
        print(f"[Step 3] Wrote {_name(3, '_sigDWTF_dfTF-dfCRE.txt')}")

    # Step 4: Merged binary (dfTF-dfCRE)
    peaks_merge = peaks_up if peaks_up else peaks_down
    if peaks_merge and (up_bin_t is not None or down_bin_t is not None):
        merged = _merge_or_single(up_bin_t, down_bin_t, peaks_merge)
        merged_with_bed = matrix_with_bed_cols(merged)
        merged_with_bed.to_csv(outdir / _name(4, "_sigTF_dfTF-dfCRE.txt"), sep="\t")
        print(f"[Step 4] Wrote {_name(4, '_sigTF_dfTF-dfCRE.txt')}")

    print(f"Wrote outputs under {outdir}")


def _empty_bin(peaks: list[str]) -> pd.DataFrame:
    return pd.DataFrame(0, index=peaks, columns=[])


def _merge_or_single(
    up_bin_t: pd.DataFrame | None,
    down_bin_t: pd.DataFrame | None,
    peaks: list[str],
) -> pd.DataFrame:
    up_bin = up_bin_t if up_bin_t is not None else _empty_bin(peaks)
    down_bin = down_bin_t if down_bin_t is not None else _empty_bin(peaks)
    return merge_binary_matrices(up_bin, down_bin, peaks)


if __name__ == "__main__":
    main()
