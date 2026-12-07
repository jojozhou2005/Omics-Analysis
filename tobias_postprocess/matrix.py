"""Assemble TF × peak matrices from log2fc and directional binarization."""

from __future__ import annotations

import numpy as np
import pandas as pd


def build_tf_peak_matrix_prefetched(
    prefetch: dict[str, pd.Series],
    prefixes: list[str],
    peak_order: list[str],
) -> pd.DataFrame:
    """Rows = TF, columns = peak_id, values = sum log2fc (NA if no data)."""
    rows: dict[str, pd.Series] = {}
    for pref in prefixes:
        ser = prefetch[pref]
        rows[pref] = ser.reindex(peak_order)
    return pd.DataFrame.from_dict(rows, orient="index", columns=peak_order)


def binarize_upregulated(df: pd.DataFrame, quantile_level: float = 0.9) -> pd.DataFrame:
    """
    For upregulated TFs: only positive values. Top 10% largest -> 1.
    Negative, zero, NA -> 0.
    Vectorized: inner peak loop replaced with NumPy operations.
    """
    arr = df.to_numpy(dtype=float)
    out = np.zeros(arr.shape, dtype="float64")
    for i in range(arr.shape[0]):
        row = arr[i]
        valid = ~np.isnan(row)
        pos_mask = valid & (row > 0)
        pos_vals = row[pos_mask]
        if pos_vals.size == 0:
            continue
        th = np.quantile(pos_vals, quantile_level)
        out[i] = np.where(pos_mask & (row >= th), 1.0, 0.0)
    return pd.DataFrame(out, index=df.index, columns=df.columns, dtype="float64")


def binarize_downregulated(df: pd.DataFrame, quantile_level: float = 0.9) -> pd.DataFrame:
    """
    For downregulated TFs: only negative values. Top 10% most negative (smallest) -> 1.
    Positive, zero, NA -> 0.
    Vectorized: inner peak loop replaced with NumPy operations.
    """
    arr = df.to_numpy(dtype=float)
    out = np.zeros(arr.shape, dtype="float64")
    for i in range(arr.shape[0]):
        row = arr[i]
        valid = ~np.isnan(row)
        neg_mask = valid & (row < 0)
        neg_vals = row[neg_mask]
        if neg_vals.size == 0:
            continue
        th = np.quantile(neg_vals, 1 - quantile_level)
        out[i] = np.where(neg_mask & (row <= th), 1.0, 0.0)
    return pd.DataFrame(out, index=df.index, columns=df.columns, dtype="float64")


def merge_binary_matrices(
    up_bin: pd.DataFrame,
    down_bin: pd.DataFrame,
    peak_order: list[str],
) -> pd.DataFrame:
    """
    Merge up and down binary matrices. Rows=peak, cols=up_TFs + down_TFs.
    up_bin, down_bin: rows=peak, cols=TF (after .T from build output).
    """
    up_part = up_bin.reindex(peak_order, fill_value=0).astype(int)
    down_part = down_bin.reindex(peak_order, fill_value=0).astype(int)
    return pd.concat([up_part, down_part], axis=1)


def peak_id_to_coords(peak_id: str) -> tuple[str, int, int]:
    """Parse 'chr:start-end' to (chr, start, end)."""
    chrom, rest = peak_id.split(":", 1)
    start, end = rest.split("-", 1)
    return chrom, int(start), int(end)


def matrix_with_bed_cols(df: pd.DataFrame) -> pd.DataFrame:
    """Add chr, start, end as first columns from peak index."""
    coords = [peak_id_to_coords(pid) for pid in df.index]
    bed = pd.DataFrame(coords, index=df.index, columns=["chr", "start", "end"])
    return pd.concat([bed, df], axis=1)


def print_matrix_stats(label: str, binary: pd.DataFrame) -> None:
    arr = binary.to_numpy(dtype=float)
    n1 = int(np.nansum(arr == 1))
    total = arr.size
    print(
        f"[{label}] shape={binary.shape[0]}×{binary.shape[1]} "
        f"ones={n1} density={n1 / total:.4f}"
    )
