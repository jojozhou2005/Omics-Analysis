#!/usr/bin/env python3
"""
Compare two TOBIAS BINDetect / postprocess outputs (e.g. your run vs collaborator).

(a) TF-level (global): scatter of change (log2 fold-change from BINDetect) and -log10(p)
    between two bindetect_results.txt files (merge on output_prefix).

(b) CRE-level: scatter / correlation for each TF using TFBSlog2FCsum_<study>.txt matrices (peaks × continuous log2fc sum), on peak intersection.

Requires: Python 3.6+; pandas, numpy, matplotlib (recommended: conda tobias_shared).
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))


def _resolve_matrix_file(path: Path, flag: str) -> Path:
    """
    Resolve a matrix path; catch README-style placeholders ('.../file.txt').
    """
    if "..." in path.parts or str(path).strip().startswith("..."):
        raise SystemExit(
            f"{flag}: {path!r} looks like a documentation placeholder. "
            "Replace '...' with the real directory path (no ellipsis). Example:\n"
            "  batch/batch_20260208_162958/tobias/by_study/IFNg/BINDetect/postprocess/TFBSlog2FCsum_IFNg.txt"
        )
    resolved = path.expanduser().resolve()
    if not resolved.is_file():
        raise SystemExit(f"{flag}: file not found: {resolved}")
    return resolved


def _infer_change_pval_cols(df: pd.DataFrame) -> Tuple[str, str]:
    ch = [c for c in df.columns if c.endswith("_change")]
    pv = [c for c in df.columns if c.endswith("_pvalue")]
    if len(ch) != 1:
        raise ValueError(
            f"Expected exactly one column ending with '_change', got {ch}. "
            f"Columns: {list(df.columns)[:20]}..."
        )
    if len(pv) != 1:
        raise ValueError(f"Expected exactly one column ending with '_pvalue', got {pv}")
    return ch[0], pv[0]


def load_bindetect_summary(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    if "output_prefix" not in df.columns:
        raise ValueError(f"{path}: missing output_prefix")
    ccol, pcol = _infer_change_pval_cols(df)
    out = pd.DataFrame(
        {
            "output_prefix": df["output_prefix"].astype(str),
            "name": df["name"].astype(str) if "name" in df.columns else df["output_prefix"],
            "change": pd.to_numeric(df[ccol], errors="coerce"),
            "pvalue": pd.to_numeric(df[pcol], errors="coerce"),
        }
    )
    out["neg_log10_p"] = -np.log10(out["pvalue"].clip(lower=1e-300))
    out["bindetect_change_col"] = ccol
    out["bindetect_pvalue_col"] = pcol
    return out


def _tf_base_and_ma(col: str) -> Tuple[str, str]:
    """Split 'Gene_MA1234.5' -> ('Gene', 'MA1234.5'); else (col, '')."""
    m = re.match(r"^(.+)_MA(\d+)\.(\d+)$", col)
    if m:
        return m.group(1), f"MA{m.group(2)}.{m.group(3)}"
    return col, ""


def pair_tf_columns(
    cols_a: List[str],
    cols_b: List[str],
    mode: str,
) -> Tuple[List[Tuple[str, str]], int]:
    """
    Map TF matrix columns between two runs.

    - exact: identical header strings only (strict).
    - relaxed: group by TF name before '_MA'; then prefer full-name match, else unique per-side columns, else same MA id; ambiguous bases are skipped.

    Returns (list of (col_a, col_b), n_ambiguous_bases_skipped).
    """
    if mode == "exact":
        common = sorted(set(cols_a) & set(cols_b))
        return [(c, c) for c in common], 0
    if mode != "relaxed":
        raise ValueError(f"Unknown --tf-match mode: {mode!r}")

    def group(cols: List[str]) -> Dict[str, List[Tuple[str, str]]]:
        d: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
        for c in cols:
            base, ma = _tf_base_and_ma(c)
            d[base].append((c, ma))
        return d

    ga, gb = group(cols_a), group(cols_b)
    pairs: List[Tuple[str, str]] = []
    ambiguous = 0
    for base in sorted(set(ga) & set(gb)):
        la, lb = ga[base], gb[base]
        if len(la) == 1 and len(lb) == 1:
            pairs.append((la[0][0], lb[0][0]))
            continue
        sa = {x[0] for x in la}
        sb = {x[0] for x in lb}
        inter = sa & sb
        if len(inter) == 1:
            name = next(iter(inter))
            pairs.append((name, name))
            continue
        ma_map_a = {x[1]: x[0] for x in la if x[1]}
        ma_map_b = {x[1]: x[0] for x in lb if x[1]}
        common_ma = set(ma_map_a) & set(ma_map_b)
        if len(common_ma) == 1:
            ma = next(iter(common_ma))
            pairs.append((ma_map_a[ma], ma_map_b[ma]))
            continue
        ambiguous += 1
    return pairs, ambiguous


def load_tfbs_matrix(path: Path) -> pd.DataFrame:
    """Return DataFrame index=peak_id (chr:start-end), columns=TF names, values=float."""
    df = pd.read_csv(path, sep="\t")
    if df.shape[1] < 4:
        raise ValueError(f"{path}: expected at least chr,start,end +1 TF column")

    # Drop redundant peak_id column if present (see strip_peak_id_column.py)
    c0 = str(df.columns[0])
    if c0 != "chr" and df.columns[1] == "chr":
        df = df.drop(columns=[df.columns[0]])

    for col in ("chr", "start", "end"):
        if col not in df.columns:
            raise ValueError(f"{path}: missing column {col!r}")
    # Some matrices (e.g. collaborator exports) include peak_ID in addition to chr/start/end;
    # exclude from numeric block so it is not matched as a TF column.
    for _pid in ("peak_id", "peak_ID", "peakId"):
        if _pid in df.columns:
            df = df.drop(columns=[_pid])
    peak_id = (
        df["chr"].astype(str)
        + ":"
        + df["start"].astype(int).astype(str)
        + "-"
        + df["end"].astype(int).astype(str)
    )
    num = df.drop(columns=["chr", "start", "end"]).apply(pd.to_numeric, errors="coerce")
    num.index = peak_id
    num.columns = num.columns.astype(str)
    return num


def plot_tf_global_scatter(
    merged: pd.DataFrame,
    label_a: str,
    label_b: str,
    outpath: Path,
    title_suffix: str = "",
) -> None:
    fig, ax = plt.subplots(figsize=(8, 7))
    x = merged["change_a"].to_numpy()
    y = merged["change_b"].to_numpy()
    m = np.isfinite(x) & np.isfinite(y)
    ax.scatter(x[m], y[m], s=12, alpha=0.45, color="#34495e")
    if m.sum() == 0:
        fig.tight_layout()
        fig.savefig(outpath, dpi=150)
        plt.close(fig)
        return
    lims = [
        np.nanmin([x[m].min(), y[m].min()]),
        np.nanmax([x[m].max(), y[m].max()]),
    ]
    pad = 0.05 * (lims[1] - lims[0] + 1e-9)
    lims = [lims[0] - pad, lims[1] + pad]
    ax.plot(lims, lims, ls="--", c="gray", lw=1)
    ax.set_xlabel(f"change ({label_a})")
    ax.set_ylabel(f"change ({label_b})")
    ax.set_title("TF-level BINDetect change" + title_suffix)
    if m.sum() > 2:
        r = np.corrcoef(x[m], y[m])[0, 1]
        ax.text(
            0.02,
            0.98,
            f"n={m.sum()}  r={r:.3f}",
            transform=ax.transAxes,
            va="top",
            fontsize=9,
        )
    fig.tight_layout()
    fig.savefig(outpath, dpi=150)
    plt.close(fig)


def plot_tf_global_neglogp(
    merged: pd.DataFrame,
    label_a: str,
    label_b: str,
    outpath: Path,
    nlp_cap: float,
    title_suffix: str = "",
) -> None:
    fig, ax = plt.subplots(figsize=(8, 7))
    x = merged["neg_log10_p_a"].clip(upper=nlp_cap).to_numpy()
    y = merged["neg_log10_p_b"].clip(upper=nlp_cap).to_numpy()
    m = np.isfinite(x) & np.isfinite(y)
    ax.scatter(x[m], y[m], s=12, alpha=0.45, color="#8e44ad")
    if m.sum() == 0:
        fig.tight_layout()
        fig.savefig(outpath, dpi=150)
        plt.close(fig)
        return
    mx = max(x[m].max(), y[m].max(), 1) * 1.05
    ax.plot([0, mx], [0, mx], ls="--", c="gray", lw=1)
    ax.set_xlabel(f"-log10 p-value ({label_a})")
    ax.set_ylabel(f"-log10 p-value ({label_b})")
    ax.set_title("-log10(p) TF-level" + title_suffix + f" (cap={nlp_cap:g})")
    if m.sum() > 2:
        r = np.corrcoef(x[m], y[m])[0, 1]
        ax.text(
            0.02,
            0.98,
            f"n={m.sum()}  r={r:.3f}",
            transform=ax.transAxes,
            va="top",
            fontsize=9,
        )
    fig.tight_layout()
    fig.savefig(outpath, dpi=150)
    plt.close(fig)


def per_tf_cre_correlation(
    a: pd.DataFrame,
    b: pd.DataFrame,
    common_peaks: List[str],
    col_pairs: List[Tuple[str, str]],
    min_pairs: int,
) -> pd.DataFrame:
    try:
        from scipy.stats import spearmanr as _spearmanr
    except ImportError:
        _spearmanr = None

    rows = []
    cols_a = [p[0] for p in col_pairs]
    cols_b = [p[1] for p in col_pairs]
    sub_a = a.reindex(common_peaks)[cols_a]
    sub_b = b.reindex(common_peaks)[cols_b]
    sub_a.columns = range(len(col_pairs))
    sub_b.columns = range(len(col_pairs))
    for i, (ca, cb) in enumerate(col_pairs):
        base, _ = _tf_base_and_ma(ca)
        label = base if ca != cb else ca
        va = sub_a[i].to_numpy(dtype=float)
        vb = sub_b[i].to_numpy(dtype=float)
        ok = np.isfinite(va) & np.isfinite(vb)
        n = int(ok.sum())
        if n < min_pairs:
            rows.append(
                {
                    "tf_label": label,
                    "col_a": ca,
                    "col_b": cb,
                    "n_pairs": n,
                    "pearson_r": np.nan,
                    "spearman_r": np.nan,
                }
            )
            continue
        r_p = np.corrcoef(va[ok], vb[ok])[0, 1]
        if _spearmanr is not None:
            r_s, _ = _spearmanr(va[ok], vb[ok])
            r_s = float(r_s)
        else:
            r_s = np.nan
        rows.append(
            {
                "tf_label": label,
                "col_a": ca,
                "col_b": cb,
                "n_pairs": n,
                "pearson_r": r_p,
                "spearman_r": r_s,
            }
        )
    return pd.DataFrame(rows)


def plot_cre_scatter_grid(
    sub_a: pd.DataFrame,
    sub_b: pd.DataFrame,
    col_pairs: List[Tuple[str, str, str]],
    label_a: str,
    label_b: str,
    outpath: Path,
    ncols: int,
    scatter_s: float = 2.5,
    scatter_alpha: float = 0.28,
) -> None:
    """
    col_pairs: list of (col_a, col_b, title).
    Fixed grid: ncols × nrows with nrows = ceil(n / ncols).
    """
    n = len(col_pairs)
    if n == 0:
        return
    ncols = max(1, int(ncols))
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(3.5 * ncols, 3.2 * nrows), squeeze=False
    )
    for i, (ca, cb, title) in enumerate(col_pairs):
        r, c = divmod(i, ncols)
        ax = axes[r][c]
        va = sub_a[ca].to_numpy(dtype=float)
        vb = sub_b[cb].to_numpy(dtype=float)
        ok = np.isfinite(va) & np.isfinite(vb)
        ax.scatter(va[ok], vb[ok], s=scatter_s, alpha=scatter_alpha, c="#2980b9")
        if ok.sum() > 1:
            lo = min(va[ok].min(), vb[ok].min())
            hi = max(va[ok].max(), vb[ok].max())
            ax.plot([lo, hi], [lo, hi], ls="--", c="gray", lw=0.8)
        ax.set_xlabel(label_a, fontsize=7)
        ax.set_ylabel(label_b, fontsize=7)
        ax.set_title(title, fontsize=7)
    for j in range(n, nrows * ncols):
        r, c = divmod(j, ncols)
        axes[r][c].set_visible(False)
    fig.suptitle("CRE-level log2FC sum (intersection peaks)", y=1.008, fontsize=10)
    fig.tight_layout()
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_cre_example_scatters(
    sub_a: pd.DataFrame,
    sub_b: pd.DataFrame,
    col_pairs: List[Tuple[str, str, str]],
    label_a: str,
    label_b: str,
    outpath: Path,
) -> None:
    """col_pairs: list of (col_a, col_b, title)."""
    n = len(col_pairs)
    ncols = min(3, n)
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3.8 * nrows))
    if n == 1:
        axes = np.array([axes])
    axes = axes.flatten()
    for i, (ca, cb, title) in enumerate(col_pairs):
        ax = axes[i]
        va = sub_a[ca].to_numpy(dtype=float)
        vb = sub_b[cb].to_numpy(dtype=float)
        ok = np.isfinite(va) & np.isfinite(vb)
        ax.scatter(va[ok], vb[ok], s=4, alpha=0.25, c="#2980b9")
        if ok.sum() > 1:
            lo = min(va[ok].min(), vb[ok].min())
            hi = max(va[ok].max(), vb[ok].max())
            ax.plot([lo, hi], [lo, hi], ls="--", c="gray", lw=0.8)
        ax.set_xlabel(label_a)
        ax.set_ylabel(label_b)
        ax.set_title(title, fontsize=8)
    for j in range(len(col_pairs), len(axes)):
        axes[j].set_visible(False)
    fig.suptitle("CRE-level log2FC sum (intersection peaks)", y=1.01, fontsize=11)
    fig.tight_layout()
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)


def _filename_slug(s: str, max_len: int = 72) -> str:
    s = re.sub(r"[^\w.\-]+", "_", s)
    s = s.strip("_")
    return (s[:max_len] if s else "tf") or "tf"


def write_all_tf_scatter_plots(
    sub_a: pd.DataFrame,
    sub_b: pd.DataFrame,
    corr_df: pd.DataFrame,
    col_pairs: List[Tuple[str, str]],
    label_a: str,
    label_b: str,
    scatter_dir: Path,
    dpi: int = 120,
    max_plots: Optional[int] = None,
) -> int:
    """
    One PNG per TF column pair: CRE log2FC (A) vs (B) on intersecting peaks.
    Returns number of files written.
    """
    scatter_dir = scatter_dir.resolve()
    scatter_dir.mkdir(parents=True, exist_ok=True)
    pairs_use = col_pairs if max_plots is None else col_pairs[: max(0, max_plots)]
    dup = corr_df.duplicated(subset=["col_a", "col_b"], keep=False)
    if dup.any():
        raise ValueError("corr_df has duplicate (col_a, col_b) rows")
    lookup = corr_df.set_index(["col_a", "col_b"])
    n_written = 0
    for idx, (ca, cb) in enumerate(pairs_use):
        try:
            row = lookup.loc[(ca, cb)]
        except KeyError:
            continue
        va = sub_a[ca].to_numpy(dtype=float)
        vb = sub_b[cb].to_numpy(dtype=float)
        ok = np.isfinite(va) & np.isfinite(vb)
        fig, ax = plt.subplots(figsize=(3.8, 3.6))
        ax.scatter(va[ok], vb[ok], s=3, alpha=0.22, c="#2980b9")
        if ok.sum() > 1:
            lo = float(min(va[ok].min(), vb[ok].min()))
            hi = float(max(va[ok].max(), vb[ok].max()))
            ax.plot([lo, hi], [lo, hi], ls="--", c="gray", lw=0.85)
        ax.set_xlabel(label_a, fontsize=9)
        ax.set_ylabel(label_b, fontsize=9)
        tl = str(row["tf_label"])
        r_p = row["pearson_r"]
        r_s = row["spearman_r"]
        npair = int(row["n_pairs"])
        r_txt = f"n={npair}"
        if pd.notna(r_p):
            r_txt += f"  r={r_p:.3f}"
        if pd.notna(r_s):
            r_txt += f"  rho={r_s:.3f}"
        ax.set_title(f"{tl}\n{ca}\n{cb}", fontsize=7)
        ax.text(0.02, 0.98, r_txt, transform=ax.transAxes, va="top", fontsize=8)
        fn = f"{idx:04d}_{_filename_slug(tl)}.png"
        fig.tight_layout()
        fig.savefig(scatter_dir / fn, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        n_written += 1
        if (idx + 1) % 100 == 0:
            print(f"[CRE-level] per-TF scatters: {idx + 1}/{len(pairs_use)} …", flush=True)
    return n_written


def _rank_score_from_merged(row: pd.Series, rank_by: str) -> float:
    ca = pd.to_numeric(row.get("change_a"), errors="coerce")
    cb = pd.to_numeric(row.get("change_b"), errors="coerce")
    pa = pd.to_numeric(row.get("neg_log10_p_a"), errors="coerce")
    pb = pd.to_numeric(row.get("neg_log10_p_b"), errors="coerce")
    if rank_by == "neglog10p_max":
        return float(np.nanmax([pa, pb]))
    if rank_by == "neglog10p_a":
        return float(pa) if pd.notna(pa) else float("nan")
    if rank_by == "neglog10p_b":
        return float(pb) if pd.notna(pb) else float("nan")
    if rank_by == "abs_change_mean":
        if pd.notna(ca) and pd.notna(cb):
            return float((abs(ca) + abs(cb)) / 2.0)
        return float("nan")
    raise ValueError(f"Unknown rank_by: {rank_by!r}")


def annotate_corr_with_bindetect(
    corr_df: pd.DataFrame, merged_bn: pd.DataFrame
) -> pd.DataFrame:
    """Join benchmark_cre_* rows with benchmark_bindetect_merged on motif id."""
    m = corr_df.merge(
        merged_bn,
        left_on="col_a",
        right_on="output_prefix",
        how="left",
    )
    miss = m["neg_log10_p_a"].isna()
    if miss.any():
        extra = corr_df.loc[miss].merge(
            merged_bn,
            left_on="col_b",
            right_on="output_prefix",
            how="left",
        )
        for col in merged_bn.columns:
            if col in m.columns:
                v = extra[col].to_numpy()
                m.loc[miss, col] = v
    return m


def write_top_tf_cre_grid_pages(
    sub_a: pd.DataFrame,
    sub_b: pd.DataFrame,
    corr_annotated: pd.DataFrame,
    label_a: str,
    label_b: str,
    outdir: Path,
    rank_by: str,
    top_n: int,
    panels_per_fig: int,
    grid_ncols: int,
    min_pairs: int,
) -> int:
    """
    Multi-page CRE scatter grids: rank TFs by BINDetect-derived score, plot top_n in
    chunks of panels_per_fig (e.g. 50 TFs → 5 figures × 10 panels).
    """
    df = corr_annotated.copy()
    df["_rank"] = df.apply(
        lambda r: _rank_score_from_merged(r, rank_by), axis=1
    )
    usable = df[df["pearson_r"].notna() & (df["n_pairs"] >= min_pairs)]
    usable = usable[usable["_rank"].notna()].sort_values("_rank", ascending=False)
    usable = usable.head(top_n)
    if usable.empty:
        print(
            "[CRE-level] Top-TF grid: no TFs after rank/filter "
            "(need benchmark_bindetect_merged + overlap with correlations).",
            file=sys.stderr,
        )
        return 0

    lookup = corr_annotated.set_index(["col_a", "col_b"])
    grids_dir = outdir / "top_tf_cre_grids"
    grids_dir.mkdir(parents=True, exist_ok=True)
    n_written = 0
    panels: List[Tuple[str, str, str]] = []
    for _, row in usable.iterrows():
        ca = str(row["col_a"])
        cb = str(row["col_b"])
        tl = str(row["tf_label"])
        try:
            rrow = lookup.loc[(ca, cb)]
        except KeyError:
            continue
        r_p = float(rrow["pearson_r"]) if pd.notna(rrow["pearson_r"]) else float("nan")
        npair = int(rrow["n_pairs"])
        rk = row["_rank"]
        title = (
            f"{tl}\nr={r_p:.2f}, n={npair:,}\n{rank_by}={rk:.2f}"
            if pd.notna(rk)
            else f"{tl}\nr={r_p:.2f}, n={npair:,}"
        )
        panels.append((ca, cb, title))

    for pg, start in enumerate(range(0, len(panels), panels_per_fig)):
        chunk = panels[start : start + panels_per_fig]
        if not chunk:
            break
        plot_cre_scatter_grid(
            sub_a,
            sub_b,
            chunk,
            label_a,
            label_b,
            grids_dir / f"benchmark_cre_top_tf_grid_page{pg + 1:02d}.png",
            ncols=grid_ncols,
        )
        n_written += 1
    meta_cols = [
        "tf_label",
        "col_a",
        "col_b",
        "n_pairs",
        "pearson_r",
        "spearman_r",
        "_rank",
        "neg_log10_p_a",
        "neg_log10_p_b",
    ]
    have = [c for c in meta_cols if c in usable.columns]
    meta = usable[have].rename(columns={"_rank": "rank_score"})
    meta.to_csv(grids_dir / "top_tf_cre_grid_ranked.tsv", sep="\t", index=False)
    print(
        f"[CRE-level] Top-TF CRE grids: {n_written} page(s), "
        f"{len(panels)} TFs ranked by {rank_by} under {grids_dir}"
    )
    return n_written


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Benchmark: TF-level BINDetect vs CRE-level TFBSlog2FCsum matrices."
    )
    p.add_argument(
        "--bindetect-a",
        type=Path,
        default=None,
        help="First bindetect_results.txt (e.g. yours).",
    )
    p.add_argument(
        "--bindetect-b",
        type=Path,
        default=None,
        help="Second bindetect_results.txt (collaborator). If omitted, skip TF-level plots.",
    )
    p.add_argument(
        "--matrix-a",
        type=Path,
        default=None,
        help="First TFBSlog2FCsum_*.txt (postprocess step 1).",
    )
    p.add_argument(
        "--matrix-b",
        type=Path,
        default=None,
        help="Second TFBSlog2FCsum_*.txt.",
    )
    p.add_argument("--label-a", type=str, default="A", help="Legend / axis label for first run")
    p.add_argument("--label-b", type=str, default="B", help="Legend / axis label for second run")
    p.add_argument(
        "--outdir",
        type=Path,
        required=True,
        help="Output directory for figures and TSV summaries.",
    )
    p.add_argument(
        "--nlp-cap",
        type=float,
        default=200.0,
        help="Cap for -log10(p) scatter (default 200).",
    )
    p.add_argument(
        "--min-cre-pairs",
        type=int,
        default=30,
        help="Min overlapping finite CRE values per TF for correlation (default 30).",
    )
    p.add_argument(
        "--example-tfs",
        type=int,
        default=12,
        help="Number of example TF CRE scatter panels (default 12).",
    )
    p.add_argument(
        "--tf-match",
        choices=("exact", "relaxed"),
        default="relaxed",
        help=(
            "How to pair TF columns between matrices: "
            "'exact' = identical headers only; "
            "'relaxed' = match JASPAR base name (before _MA), then full name or same MA id (default relaxed)."
        ),
    )
    p.add_argument(
        "--write-all-tf-scatters",
        action="store_true",
        help="Write one CRE scatter PNG per TF pair under --all-scatters-dir (many files).",
    )
    p.add_argument(
        "--all-scatters-dir",
        type=Path,
        default=None,
        help="Subdirectory name under outdir for per-TF PNGs (default: per_tf_scatters).",
    )
    p.add_argument(
        "--all-scatters-dpi",
        type=int,
        default=120,
        help="DPI for per-TF scatter PNGs (default 120).",
    )
    p.add_argument(
        "--all-scatters-max",
        type=int,
        default=0,
        help="If >0, only write the first N per-TF plots (sanity check). Default 0 = all.",
    )
    p.add_argument(
        "--negate-a-change",
        action="store_true",
        help=(
            "After merge, multiply bindetect change (side A) by -1 before writing merged TSV and "
            "TF-level scatter plots. Use when A and B use opposite sign conventions (e.g. A=stim–rest, "
            "B=H1-IFN–H1 with flipped TOBIAS contrast)."
        ),
    )
    p.add_argument(
        "--negate-a-matrix",
        action="store_true",
        help=(
            "After loading --matrix-a, multiply all TF/CRE log2FC values by -1 in memory only. "
            "Does not write back to the matrix file. Use for CRE per-TF r, histogram, and scatters when "
            "A and B use opposite sign conventions (same as --negate-a-change for BINDetect)."
        ),
    )
    p.add_argument(
        "--write-top-tf-cre-grid",
        action="store_true",
        help=(
            "After CRE correlation, write multipanel PNGs under outdir/top_tf_cre_grids/: "
            "rank TFs using merged TF-level BINDetect stats (benchmark_bindetect_merged.tsv "
            "from this run or an existing file in --outdir), then plot CRE scatter grids "
            "(--top-tf-cre-panels-per-fig subplots each page)."
        ),
    )
    p.add_argument(
        "--top-tf-cre-grid-n",
        type=int,
        default=50,
        help="Top N ranked TFs for CRE grid plots (default 50).",
    )
    p.add_argument(
        "--top-tf-cre-panels-per-fig",
        type=int,
        default=10,
        help="Subplots per output figure (default 10 → e.g. 5 cols × 2 rows).",
    )
    p.add_argument(
        "--top-tf-grid-ncols",
        type=int,
        default=5,
        help="Columns in each grid figure (default 5 for 10 panels ⇒ 5×2).",
    )
    p.add_argument(
        "--top-tf-rank-by",
        choices=("neglog10p_max", "neglog10p_a", "neglog10p_b", "abs_change_mean"),
        default="neglog10p_max",
        help=(
            "TF ranking metric from benchmark_bindetect_merged: "
            "max of −log10 p across runs (default); per-side −log10 p; "
            "or mean absolute BINDetect TF change."
        ),
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    merged_bn_path = outdir / "benchmark_bindetect_merged.tsv"
    merged_bindetect: Optional[pd.DataFrame] = None

    if args.bindetect_a is not None and args.bindetect_b is not None:
        ba = load_bindetect_summary(args.bindetect_a.resolve())
        bb = load_bindetect_summary(args.bindetect_b.resolve())
        merged = ba.merge(
            bb,
            on="output_prefix",
            suffixes=("_a", "_b"),
            how="inner",
        )
        if args.negate_a_change:
            merged = merged.copy()
            merged["change_a"] = -pd.to_numeric(merged["change_a"], errors="coerce")
            print("[TF-level] Applied --negate-a-change: side A 'change' × (-1) to match B's sign convention.")
        merged.to_csv(merged_bn_path, sep="\t", index=False)
        merged_bindetect = merged
        print(
            f"[TF-level] Merged {len(merged)} TFs. "
            f"A columns: {ba['bindetect_change_col'].iloc[0]}, "
            f"B: {bb['bindetect_change_col'].iloc[0]}"
        )
        plot_tf_global_scatter(
            merged,
            args.label_a,
            args.label_b,
            outdir / "benchmark_tf_level_change_scatter.png",
        )
        plot_tf_global_neglogp(
            merged,
            args.label_a,
            args.label_b,
            outdir / "benchmark_tf_level_neglog10p_scatter.png",
            nlp_cap=args.nlp_cap,
        )
        print(f"[TF-level] Wrote PNGs under {outdir}")
    elif args.bindetect_a is not None or args.bindetect_b is not None:
        print(
            "[TF-level] Skipped: provide both --bindetect-a and --bindetect-b.",
            file=sys.stderr,
        )

    if args.matrix_a is not None and args.matrix_b is not None:
        ma = load_tfbs_matrix(_resolve_matrix_file(args.matrix_a, "--matrix-a"))
        mb = load_tfbs_matrix(_resolve_matrix_file(args.matrix_b, "--matrix-b"))
        if args.negate_a_matrix:
            ma = -ma
            print(
                "[CRE-level] Applied --negate-a-matrix: side A log2FC × (-1) in memory; "
                "input matrix files on disk are unchanged."
            )
        common_peaks = sorted(set(ma.index) & set(mb.index))
        col_pairs, n_amb = pair_tf_columns(
            list(ma.columns), list(mb.columns), args.tf_match
        )
        n_exact = len(set(ma.columns) & set(mb.columns))
        print(
            f"[CRE-level] Matrix A {ma.shape}, B {mb.shape} -> "
            f"intersection peaks={len(common_peaks)}, "
            f"TF pairs={len(col_pairs)} (--tf-match {args.tf_match}; exact-name overlap={n_exact})"
        )
        if args.tf_match == "relaxed" and n_amb:
            print(
                f"[CRE-level] Relaxed matching skipped {n_amb} TF base names (multiple motifs, unresolved).",
                file=sys.stderr,
            )
        if not common_peaks or not col_pairs:
            raise SystemExit("No overlapping peaks or TF column pairs between matrices.")

        if args.min_cre_pairs < 3:
            raise SystemExit("--min-cre-pairs must be >= 3")
        corr_df = per_tf_cre_correlation(
            ma,
            mb,
            common_peaks,
            col_pairs,
            min_pairs=args.min_cre_pairs,
        )

        corr_df.to_csv(outdir / "benchmark_cre_per_tf_correlation.tsv", sep="\t", index=False)

        # Histogram of Pearson r (finite only)
        finite_r = corr_df["pearson_r"].replace([np.inf, -np.inf], np.nan).dropna()
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.hist(finite_r, bins=40, color="#16a085", edgecolor="white")
        r_note = " (A negated to match B)" if args.negate_a_matrix else ""
        ax.set_xlabel("Pearson r (CRE log2FC, intersection)")
        ax.set_ylabel("TF count")
        ax.set_title(
            f"Per-TF correlation ({args.label_a} vs {args.label_b}), "
            f"n(TF with r)={len(finite_r)}, match={args.tf_match}{r_note}"
        )
        fig.tight_layout()
        fig.savefig(outdir / "benchmark_cre_pearson_hist.png", dpi=150)
        plt.close(fig)

        # Example TFs: most paired observations, among top |r| if possible
        cand = corr_df[corr_df["pearson_r"].notna()].nlargest(
            max(args.example_tfs * 3, args.example_tfs), "n_pairs"
        )
        cand = cand.reindex(
            cand["pearson_r"].abs().sort_values(ascending=False).index
        ).head(args.example_tfs)
        example_rows = [
            (row["col_a"], row["col_b"], str(row["tf_label"]))
            for _, row in cand.iterrows()
        ]
        sub_a = ma.reindex(common_peaks)
        sub_b = mb.reindex(common_peaks)
        if example_rows:
            plot_cre_example_scatters(
                sub_a,
                sub_b,
                example_rows,
                args.label_a,
                args.label_b,
                outdir / "benchmark_cre_example_tf_scatters.png",
            )
        if args.write_all_tf_scatters:
            sdir = args.all_scatters_dir or (outdir / "per_tf_scatters")
            if not sdir.is_absolute():
                sdir = outdir / sdir
            max_n = args.all_scatters_max if args.all_scatters_max > 0 else None
            n_png = write_all_tf_scatter_plots(
                sub_a,
                sub_b,
                corr_df,
                col_pairs,
                args.label_a,
                args.label_b,
                sdir,
                dpi=args.all_scatters_dpi,
                max_plots=max_n,
            )
            print(f"[CRE-level] Wrote {n_png} per-TF scatter PNGs under {sdir}")

        if args.write_top_tf_cre_grid:
            if merged_bindetect is None and merged_bn_path.is_file():
                merged_bindetect = pd.read_csv(merged_bn_path, sep="\t")
            if merged_bindetect is None or merged_bindetect.empty:
                print(
                    "[CRE-level] --write-top-tf-cre-grid: need TF-level merge "
                    f"({merged_bn_path} from --bindetect-a/b in this run, or rerun with both bindetect paths). "
                    "Skipping grids.",
                    file=sys.stderr,
                )
            else:
                corr_ann = annotate_corr_with_bindetect(corr_df, merged_bindetect)
                write_top_tf_cre_grid_pages(
                    sub_a,
                    sub_b,
                    corr_ann,
                    args.label_a,
                    args.label_b,
                    outdir,
                    rank_by=args.top_tf_rank_by,
                    top_n=args.top_tf_cre_grid_n,
                    panels_per_fig=args.top_tf_cre_panels_per_fig,
                    grid_ncols=args.top_tf_grid_ncols,
                    min_pairs=args.min_cre_pairs,
                )

        print(f"[CRE-level] Wrote TSV + PNGs under {outdir}")
    elif args.matrix_a is not None or args.matrix_b is not None:
        print(
            "[CRE-level] Skipped: provide both --matrix-a and --matrix-b.",
            file=sys.stderr,
        )

    print("Done.")


if __name__ == "__main__":
    main()
