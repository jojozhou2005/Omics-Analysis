"""Load per-TF overview tables: bound filter and peak-level log2fc aggregation."""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from tobias_postprocess.columns import (
    ContrastColumns,
    overview_log2fc_column,
    overview_score_columns,
)


def prefetch_tf_peak_change(
    bindetect_dir: Path,
    prefixes: list[str],
    contrast: ContrastColumns,
    max_workers: int | None = None,
) -> dict[str, pd.Series]:
    """Read each TF overview in parallel, return peak-level sum log2fc (bound-filtered)."""
    if max_workers is None:
        max_workers = min(32, (os.cpu_count() or 4))

    def _load(pref: str) -> tuple[str, pd.Series]:
        return pref, tf_overview_to_peak_change(bindetect_dir, pref, contrast)

    out: dict[str, pd.Series] = {}
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        for pref, series in ex.map(_load, prefixes):
            out[pref] = series
    return out


def peak_union_from_prefetch(prefetch: dict[str, pd.Series]) -> list[str]:
    ids: set[str] = set()
    for ser in prefetch.values():
        ids.update(ser.index.astype(str))
    return sorted(ids)


def peak_id_from_row(chrom: str, start, end) -> str:
    return f"{chrom}:{int(start)}-{int(end)}"


def load_peaks_bed(path: Path) -> list[str]:
    peaks: list[str] = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            peaks.append(peak_id_from_row(parts[0], parts[1], parts[2]))
    return peaks


def tf_overview_to_peak_change(
    bindetect_dir: Path,
    output_prefix: str,
    contrast: ContrastColumns,
) -> pd.Series:
    """
    Read overview, keep TFBS where either condition is bound,
    aggregate log2fc per peak (sum).
    Returns Series indexed by peak_id.
    """
    ov_path = bindetect_dir / output_prefix / f"{output_prefix}_overview.txt"
    if not ov_path.is_file():
        return pd.Series(dtype=float)

    df = pd.read_csv(ov_path, sep="\t")
    _, _, b1, b2 = overview_score_columns(contrast)
    lfc_col = overview_log2fc_column(contrast)
    for col in (b1, b2, lfc_col, "peak_chr", "peak_start", "peak_end"):
        if col not in df.columns:
            raise ValueError(f"{ov_path}: missing column {col!r}")

    b1v = pd.to_numeric(df[b1], errors="coerce").fillna(0).astype(int)
    b2v = pd.to_numeric(df[b2], errors="coerce").fillna(0).astype(int)
    keep = (b1v == 1) | (b2v == 1)
    df = df.loc[keep].copy()
    if df.empty:
        return pd.Series(dtype=float)

    df[lfc_col] = pd.to_numeric(df[lfc_col], errors="coerce")
    df["_peak_id"] = (
        df["peak_chr"].astype(str)
        + ":"
        + df["peak_start"].astype(int).astype(str)
        + "-"
        + df["peak_end"].astype(int).astype(str)
    )
    change = df.groupby("_peak_id", sort=False)[lfc_col].sum().astype(float)
    return change
