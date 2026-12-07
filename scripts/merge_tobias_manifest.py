#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

import sys

REPO_ROOT = Path(__file__).resolve().parents[2] / "myelin-pipeline-script" / "scripts"
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tobias_postprocess.matrix import matrix_with_bed_cols, write_matrix_tsv
from tobias_postprocess.merge_perturbation import (
    load_continuous_matrix,
    merge_perturbation_matrices,
    merge_tf_direction_files,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge TOBIAS continuous matrices from a TSV manifest."
    )
    parser.add_argument("--manifest", type=Path, required=True, help="TSV with label/matrix_path/direction_path.")
    parser.add_argument("--out", type=Path, required=True, help="Merged matrix output path.")
    parser.add_argument("--direction-out", type=Path, required=True, help="Merged TF direction output path.")
    parser.add_argument(
        "--keep-all-na-bins",
        action="store_true",
        help="Keep bins that are NA across all perturbation columns.",
    )
    parser.add_argument(
        "--zero-based-display",
        action="store_true",
        help="Write 0-based bin_id labels instead of 1-based display labels.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.manifest, sep="\t", dtype=str).fillna("")
    required = {"label", "matrix_path", "direction_path"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{args.manifest}: missing required columns {sorted(missing)!r}")

    inputs: list[tuple[str, pd.DataFrame]] = []
    direction_paths: list[Path] = []
    for _, row in df.iterrows():
        label = str(row["label"]).strip()
        matrix_path = Path(str(row["matrix_path"]).strip())
        direction_path = Path(str(row["direction_path"]).strip())
        if not label or not matrix_path.is_file():
            continue
        inputs.append((label, load_continuous_matrix(matrix_path)))
        if direction_path.is_file():
            direction_paths.append(direction_path)

    if not inputs:
        raise FileNotFoundError(f"No matrix inputs found from {args.manifest}")

    merged = merge_perturbation_matrices(
        inputs,
        drop_all_na_bins=not args.keep_all_na_bins,
    )
    out = matrix_with_bed_cols(merged, one_based_display=not args.zero_based_display)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    write_matrix_tsv(out, args.out)

    direction = merge_tf_direction_files(direction_paths)
    args.direction_out.parent.mkdir(parents=True, exist_ok=True)
    direction.to_csv(args.direction_out, sep="\t", index=False)

    print(
        f"Wrote merged matrix {args.out} ({merged.shape[0]} bins x {merged.shape[1]} TF-perturbation columns)"
    )
    print(f"Wrote merged TF direction {args.direction_out} ({len(direction)} rows)")


if __name__ == "__main__":
    main()
