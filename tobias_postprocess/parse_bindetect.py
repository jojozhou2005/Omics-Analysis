"""Parse bindetect_results.txt for differential TF lists."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from tobias_postprocess.columns import ContrastColumns, detect_contrast


def load_bindetect(path: Path) -> tuple[pd.DataFrame, ContrastColumns]:
    df = pd.read_csv(path, sep="\t")
    contrast = detect_contrast(list(df.columns))
    return df, contrast


def filter_tf_lists(
    df: pd.DataFrame,
    contrast: ContrastColumns,
    logfc_threshold: float = 0.0,
) -> tuple[list[str], list[str]]:
    """
    Return (up_output_prefixes, down_output_prefixes).
    Only keeps highlighted=True (pvalue already implied significant).
    Up: change > logfc_threshold (positive = upregulated);
    Down: change < -logfc_threshold (negative = downregulated).
    """
    ch = df[contrast.change].astype(float)
    if contrast.highlighted and contrast.highlighted in df.columns:
        ok = df[contrast.highlighted].astype(str).str.lower().isin(("true", "1", "yes"))
    else:
        raise ValueError("bindetect_results.txt missing highlighted column")

    up_mask = ok & (ch > logfc_threshold)
    down_mask = ok & (ch < -logfc_threshold)
    up = df.loc[up_mask, "output_prefix"].astype(str).tolist()
    down = df.loc[down_mask, "output_prefix"].astype(str).tolist()
    return up, down


def all_tf_prefixes(df: pd.DataFrame) -> list[str]:
    """Return all output_prefix from bindetect (for full TF matrix)."""
    return df["output_prefix"].astype(str).tolist()
