"""Infer TOBIAS BINDetect column names from bindetect_results.txt header."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ContrastColumns:
    condition_1: str
    condition_2: str
    change: str
    pvalue: str
    highlighted: str
    mean_score_1: str
    mean_score_2: str


def detect_contrast(columns: list[str]) -> ContrastColumns:
    """
    Find the two conditions from *_mean_score columns, then contrast stats.
    TOBIAS emits e.g. HUVEC_Control_mean_score, HUVEC_A1_mean_score and
    HUVEC_Control_HUVEC_A1_change / _pvalue / _highlighted.
    """
    mean_cols = [c for c in columns if c.endswith("_mean_score")]
    if len(mean_cols) != 2:
        raise ValueError(
            f"Expected exactly 2 columns ending with '_mean_score', got {mean_cols!r}"
        )
    c1 = mean_cols[0][: -len("_mean_score")]
    c2 = mean_cols[1][: -len("_mean_score")]
    change = f"{c1}_{c2}_change"
    pvalue = f"{c1}_{c2}_pvalue"
    highlighted = f"{c1}_{c2}_highlighted"
    for name, col in [("change", change), ("pvalue", pvalue)]:
        if col not in columns:
            raise ValueError(f"Missing expected column {col!r} (for conditions {c1!r} vs {c2!r})")
    if highlighted not in columns:
        highlighted = ""
    return ContrastColumns(
        condition_1=c1,
        condition_2=c2,
        change=change,
        pvalue=pvalue,
        highlighted=highlighted,
        mean_score_1=mean_cols[0],
        mean_score_2=mean_cols[1],
    )


def overview_score_columns(contrast: ContrastColumns) -> tuple[str, str, str, str]:
    """Return (score_c1, score_c2, bound_c1, bound_c2) for *_overview.txt."""
    s1 = f"{contrast.condition_1}_score"
    s2 = f"{contrast.condition_2}_score"
    b1 = f"{contrast.condition_1}_bound"
    b2 = f"{contrast.condition_2}_bound"
    return s1, s2, b1, b2


def overview_log2fc_column(contrast: ContrastColumns) -> str:
    """Return log2fc column name for *_overview.txt (e.g. IFNg_Control_IFNg_log2fc)."""
    return f"{contrast.condition_1}_{contrast.condition_2}_log2fc"
