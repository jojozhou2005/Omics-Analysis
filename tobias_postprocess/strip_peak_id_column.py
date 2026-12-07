#!/usr/bin/env python3
"""
Remove redundant first column from TOBIAS postprocess TSVs when it holds peak_id
(chr:start-end) while chr, start, end are already present.

Safe: skips tables whose first column is already 'chr'.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

_PEAK_ID = re.compile(r"^chr\S+:\d+-\d+$")


def _first_col_is_redundant_peak_id(df: pd.DataFrame) -> bool:
    if df.shape[1] < 2:
        return False
    if df.columns[1] != "chr":
        return False
    c0 = df.columns[0]
    if c0 == "chr":
        return False
    c0s = str(c0)
    if c0s.startswith("Unnamed") or c0s == "" or c0s.lower() == "nan":
        return True
    v0 = df.iloc[0, 0]
    if isinstance(v0, str) and _PEAK_ID.match(v0.strip()):
        return True
    return False


def strip_file(path: Path, dry_run: bool) -> bool:
    """Return True if file was modified (or would be in dry_run)."""
    df = pd.read_csv(path, sep="\t")
    if not _first_col_is_redundant_peak_id(df):
        return False
    out = df.iloc[:, 1:]
    if dry_run:
        print(f"[dry-run] would strip first column: {path}")
        return True
    tmp = path.with_suffix(path.suffix + ".tmp")
    out.to_csv(tmp, sep="\t", index=False)
    tmp.replace(path)
    print(f"[ok] {path}")
    return True


def iter_postprocess_txt(root: Path, pattern: str) -> list[Path]:
    """root = .../tobias; finds by_study/*/BINDetect/postprocess/<pattern>."""
    out: list[Path] = []
    by_study = root / "by_study"
    if not by_study.is_dir():
        return out
    for study_dir in sorted(by_study.iterdir()):
        if not study_dir.is_dir():
            continue
        pdir = study_dir / "BINDetect" / "postprocess"
        if not pdir.is_dir():
            continue
        out.extend(sorted(pdir.glob(pattern)))
    return out


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--tobias-root",
        type=Path,
        default=None,
        help="Path to .../tobias (contains by_study/). Not needed with --file.",
    )
    p.add_argument(
        "--glob",
        dest="glob_pat",
        default="TFBSlog2FCsum*.txt",
        help="Filename glob under each postprocess/ (default: TFBSlog2FCsum*.txt).",
    )
    p.add_argument(
        "--file",
        type=Path,
        default=None,
        help="Process a single TSV instead of scanning --tobias-root.",
    )
    p.add_argument(
        "--dry-run",
        action="store_true",
        help="Print what would be changed without writing.",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    if args.file is not None:
        paths = [args.file.resolve()]
    else:
        if args.tobias_root is None:
            print("Either --file or --tobias-root is required.", file=sys.stderr)
            sys.exit(2)
        paths = iter_postprocess_txt(args.tobias_root.resolve(), args.glob_pat)
    if not paths:
        print("No matching files.", file=sys.stderr)
        sys.exit(0)

    n_touch = 0
    n_skip = 0
    for path in paths:
        if not path.is_file():
            print(f"[warn] missing: {path}", file=sys.stderr)
            continue
        if strip_file(path, args.dry_run):
            n_touch += 1
        else:
            n_skip += 1
    print(f"Done. modified={n_touch} unchanged_or_skipped={n_skip} total={len(paths)}")


if __name__ == "__main__":
    main()
