#!/usr/bin/env python3
"""Filter a merged 500bp matrix down to TF columns listed in a TF_direction table."""

import argparse
import csv
from pathlib import Path
from typing import List, Set, Tuple


META_COLS = ("bin_id", "chr", "start", "end")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Generate a significant-only merged 500bp matrix by keeping only "
            "TF/perturbation columns present in a TF_direction table."
        )
    )
    p.add_argument("--matrix", type=Path, required=True, help="Merged 500bp matrix TSV.")
    p.add_argument(
        "--direction",
        type=Path,
        required=True,
        help="Merged TF_direction TSV with perturbation and TF columns.",
    )
    p.add_argument("--out", type=Path, required=True, help="Output TSV path.")
    return p.parse_args()


def read_significant_columns(direction_path: Path) -> List[str]:
    seen = set()  # type: Set[str]
    ordered = []  # type: List[str]
    with direction_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"perturbation", "TF"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{direction_path} missing required columns: {sorted(required)!r}"
            )
        for row in reader:
            column = f'{row["TF"]}__{row["perturbation"]}'
            if column not in seen:
                seen.add(column)
                ordered.append(column)
    return ordered


def filter_matrix(
    matrix_path: Path, keep_cols: List[str], out_path: Path
) -> Tuple[int, int, List[str]]:
    with matrix_path.open(newline="") as src:
        reader = csv.reader(src, delimiter="\t")
        header = next(reader)
        if tuple(header[:4]) != META_COLS:
            raise ValueError(
                f"{matrix_path} first four columns must be {META_COLS!r}, got {tuple(header[:4])!r}"
            )

        index_by_name = {name: idx for idx, name in enumerate(header)}
        missing = [name for name in keep_cols if name not in index_by_name]
        selected = [name for name in keep_cols if name in index_by_name]
        selected_indices = [index_by_name[name] for name in selected]

        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w", newline="") as dst:
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            writer.writerow(list(META_COLS) + selected)
            n_rows = 0
            for row in reader:
                writer.writerow(row[:4] + [row[idx] for idx in selected_indices])
                n_rows += 1

    return n_rows, len(selected), missing


def main() -> None:
    args = parse_args()
    keep_cols = read_significant_columns(args.direction)
    n_rows, n_cols, missing = filter_matrix(args.matrix, keep_cols, args.out)
    print(f"direction rows -> unique significant TF columns: {len(keep_cols)}")
    print(f"wrote {args.out}")
    print(f"shape: {n_rows} bins x {n_cols} significant TF-perturbation columns")
    if missing:
        print(f"warning: {len(missing)} direction columns not found in matrix")
        for name in missing[:20]:
            print(f"  missing: {name}")
        if len(missing) > 20:
            print(f"  ... {len(missing) - 20} more")


if __name__ == "__main__":
    main()
