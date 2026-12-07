"""
Visualize TOBIAS BINDetect results.

Plots: volcano, scatter, bar chart, heatmaps (merged sig TF and per-direction UP/DOWN).

Usage:
    python visualize_bindetect.py --bindetect <bindetect_results.txt> \\
                                  --postprocess <postprocess_dir> \\
                                  --outdir <output_dir> \\
                                  --study IFNg \\
                                  --cond1 IFNg --cond2 Control
"""

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns

# --------------------------------------------------------------------------- #
# Argument parsing
# --------------------------------------------------------------------------- #
def parse_args():
    p = argparse.ArgumentParser(description="Visualize TOBIAS BINDetect results")
    p.add_argument("--bindetect", required=True, help="bindetect_results.txt")
    p.add_argument("--postprocess", required=True, help="postprocess/ directory")
    p.add_argument("--outdir", required=True, help="Output directory for figures")
    p.add_argument("--study", required=True, help="Study name (e.g. IFNg)")
    p.add_argument("--cond1", required=True, help="Condition 1 name (e.g. IFNg)")
    p.add_argument("--cond2", required=True, help="Condition 2 name (e.g. Control)")
    p.add_argument("--pval_cutoff", type=float, default=0.05, help="p-value cutoff (default 0.05)")
    p.add_argument("--fc_cutoff", type=float, default=0.1, help="|change| cutoff (default 0.1)")
    p.add_argument("--top_n_label", type=int, default=15, help="Number of top TFs to label (default 15)")
    p.add_argument("--heatmap_max_tfs", type=int, default=50, help="Max TFs for heatmap (default 50)")
    p.add_argument("--heatmap_max_cres", type=int, default=200, help="Max CREs for heatmap (default 200)")
    return p.parse_args()


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def load_bindetect(path, cond1, cond2):
    df = pd.read_csv(path, sep="\t")
    # Auto-detect change / pvalue columns (tolerant of different header styles)
    change_col = next(
        (c for c in df.columns if c.endswith("_change") and cond1 in c and cond2 in c),
        None
    )
    pval_col = next(
        (c for c in df.columns if c.endswith("_pvalue") and cond1 in c and cond2 in c),
        None
    )
    if change_col is None or pval_col is None:
        raise ValueError(
            f"Could not find change/pvalue columns. Available columns: {df.columns.tolist()}"
        )
    print(f"      Using columns: change={change_col}, pvalue={pval_col}")
    df = df.rename(columns={change_col: "change", pval_col: "pvalue"})
    df["neg_log10_pval"] = -np.log10(df["pvalue"].clip(lower=1e-300))
    return df


def classify_tf(df, pval_cutoff, fc_cutoff):
    cond = (df["pvalue"] < pval_cutoff) & (df["change"].abs() > fc_cutoff)
    df["group"] = "NS"
    df.loc[cond & (df["change"] > 0), "group"] = "UP"
    df.loc[cond & (df["change"] < 0), "group"] = "DOWN"
    return df


COLOR = {"UP": "#E74C3C", "DOWN": "#2980B9", "NS": "#BDC3C7"}


# --------------------------------------------------------------------------- #
# Plot 1: volcano
# --------------------------------------------------------------------------- #
def plot_volcano(df, args, outdir):
    fig, ax = plt.subplots(figsize=(9, 7))

    for grp, sub in df.groupby("group"):
        ax.scatter(sub["change"], sub["neg_log10_pval"],
                   color=COLOR[grp], s=18 if grp == "NS" else 30,
                   alpha=0.6 if grp == "NS" else 0.85,
                   label=f"{grp} (n={len(sub)})", zorder=2)

    # Threshold lines
    ax.axhline(-np.log10(args.pval_cutoff), color="grey", lw=0.8, ls="--")
    ax.axvline( args.fc_cutoff,  color="grey", lw=0.8, ls="--")
    ax.axvline(-args.fc_cutoff,  color="grey", lw=0.8, ls="--")

    # Label top TFs by -log10(p) among significant TFs
    sig = df[df["group"] != "NS"].copy()
    top = sig.nlargest(args.top_n_label, "neg_log10_pval")
    for _, row in top.iterrows():
        ax.text(row["change"], row["neg_log10_pval"] + 0.3,
                row["name"], fontsize=6.5, ha="center", va="bottom",
                color=COLOR[row["group"]])

    ax.set_xlabel(f"Binding score change ({args.cond1} vs {args.cond2})", fontsize=12)
    ax.set_ylabel("-log10(p-value)", fontsize=12)
    ax.set_title(f"Volcano plot — {args.study} BINDetect", fontsize=13)
    ax.legend(fontsize=9, framealpha=0.5)
    plt.tight_layout()
    out = os.path.join(outdir, f"volcano_{args.study}.pdf")
    fig.savefig(out, dpi=150)
    out_png = out.replace(".pdf", ".png")
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"[Done] Volcano plot → {out}")


# --------------------------------------------------------------------------- #
# Plot 2: scatter (cond1 vs cond2 mean scores)
# --------------------------------------------------------------------------- #
def plot_scatter(df, args, outdir):
    cols = df.columns.tolist()
    score_cols = [c for c in cols if "mean_score" in c]
    if len(score_cols) < 2:
        print("[Skip] Scatter: fewer than two mean_score columns")
        return

    x_col, y_col = score_cols[0], score_cols[1]
    fig, ax = plt.subplots(figsize=(7, 7))
    for grp, sub in df.groupby("group"):
        ax.scatter(sub[x_col], sub[y_col],
                   color=COLOR[grp], s=18 if grp == "NS" else 30,
                   alpha=0.6 if grp == "NS" else 0.85,
                   label=f"{grp} (n={len(sub)})")

    lim = [min(df[x_col].min(), df[y_col].min()) - 0.05,
           max(df[x_col].max(), df[y_col].max()) + 0.05]
    ax.plot(lim, lim, "k--", lw=0.8, zorder=0)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel(x_col.replace("_", " "), fontsize=11)
    ax.set_ylabel(y_col.replace("_", " "), fontsize=11)
    ax.set_title(f"TF binding score scatter — {args.study}", fontsize=12)
    ax.legend(fontsize=9)
    plt.tight_layout()
    out = os.path.join(outdir, f"scatter_{args.study}.pdf")
    fig.savefig(out, dpi=150)
    fig.savefig(out.replace(".pdf", ".png"), dpi=150)
    plt.close(fig)
    print(f"[Done] Scatter plot → {out}")


# --------------------------------------------------------------------------- #
# Plot 3: bar chart (top UP & DOWN TFs)
# --------------------------------------------------------------------------- #
def plot_barplot(df, args, outdir):
    sig = df[df["group"] != "NS"].copy()
    if sig.empty:
        print("[Skip] Bar plot: no significant TFs")
        return

    n = min(20, len(sig) // 2 + 1)
    top_up   = sig[sig["group"] == "UP"].nlargest(n, "change")
    top_down = sig[sig["group"] == "DOWN"].nsmallest(n, "change")
    combined = pd.concat([top_up, top_down]).sort_values("change")

    fig, ax = plt.subplots(figsize=(8, max(6, len(combined) * 0.35)))
    colors = [COLOR[g] for g in combined["group"]]
    ax.barh(combined["name"], combined["change"], color=colors, edgecolor="none")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Binding score change", fontsize=11)
    ax.set_title(f"Top UP/DOWN TFs — {args.study}", fontsize=12)
    patches = [mpatches.Patch(color=COLOR["UP"], label="UP"),
               mpatches.Patch(color=COLOR["DOWN"], label="DOWN")]
    ax.legend(handles=patches, fontsize=9)
    plt.tight_layout()
    out = os.path.join(outdir, f"barplot_{args.study}.pdf")
    fig.savefig(out, dpi=150)
    fig.savefig(out.replace(".pdf", ".png"), dpi=150)
    plt.close(fig)
    print(f"[Done] Bar plot → {out}")


# --------------------------------------------------------------------------- #
# Plot 4: heatmap (sig TF × CRE log2FC)
# --------------------------------------------------------------------------- #
def plot_heatmap(args, outdir):
    sig_tf_file = os.path.join(
        args.postprocess,
        f"TFBSlog2FCsum_{args.study}_sigTF_dfTF-dfCRE.txt"
    )
    if not os.path.exists(sig_tf_file):
        print(f"[Skip] Heatmap: file not found: {sig_tf_file}")
        return

    print(f"[Loading] Heatmap data: {sig_tf_file} ...")
    mat = pd.read_csv(sig_tf_file, sep="\t", index_col=0)

    # Drop chr/start/end coordinate columns
    coord_cols = [c for c in mat.columns if c in ("chr", "start", "end")]
    mat = mat.drop(columns=coord_cols, errors="ignore")

    mat = mat.dropna(how="all", axis=0).dropna(how="all", axis=1)
    mat = mat.fillna(0)

    # Top TFs by mean absolute column value
    tf_order = mat.abs().mean(axis=0).nlargest(args.heatmap_max_tfs).index
    mat = mat[tf_order]

    # Most variable CREs by row |sum|
    cre_order = mat.abs().sum(axis=1).nlargest(args.heatmap_max_cres).index
    mat = mat.loc[cre_order]

    # Row/column clustering (requires scipy; seaborn clustermap)
    row_cluster = True
    col_cluster = True

    vmax = min(mat.abs().quantile(0.95).max(), 5)
    fig = sns.clustermap(
        mat,
        cmap="RdBu_r", vmin=-vmax, vmax=vmax,
        col_cluster=col_cluster,
        row_cluster=row_cluster,
        xticklabels=True,
        yticklabels=False,
        figsize=(max(10, len(tf_order) * 0.25), 12),
        cbar_kws={"label": "log2FC sum"},
    )
    fig.ax_heatmap.set_xlabel("TF", fontsize=10)
    fig.ax_heatmap.set_ylabel(f"CRE (top {len(mat)} most variable)", fontsize=10)
    fig.fig.suptitle(
        f"TF × CRE log2FC — {args.study} (sig TFs)", y=1.01, fontsize=12
    )
    plt.setp(fig.ax_heatmap.get_xticklabels(), rotation=90, fontsize=6)
    out = os.path.join(outdir, f"heatmap_{args.study}.pdf")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    fig.savefig(out.replace(".pdf", ".png"), dpi=150, bbox_inches="tight")
    plt.close("all")
    print(f"[Done] Heatmap → {out}")


# --------------------------------------------------------------------------- #
# Plot 5: UP/DOWN heatmaps (separate)
# --------------------------------------------------------------------------- #
def plot_updown_heatmap(args, outdir):
    for direction in ("up", "down"):
        dw_key = "DW" if direction == "down" else "UP"
        mat_path = os.path.join(
            args.postprocess, f"TFBSlog2FCsum_{args.study}_sig{dw_key}TF.txt"
        )
        if not os.path.exists(mat_path):
            print(f"[Skip] {direction} heatmap: file not found: {mat_path}")
            continue

        print(f"[Loading] {direction}regulated TF×CRE — {mat_path}")
        mat = pd.read_csv(mat_path, sep="\t", index_col=0)
        coord_cols = [c for c in mat.columns if c in ("chr", "start", "end")]
        mat = mat.drop(columns=coord_cols, errors="ignore")
        mat = mat.fillna(0)
        mat = mat.loc[:, (mat != 0).any(axis=0)]
        if mat.empty:
            print(f"[Skip] {direction} heatmap: empty matrix")
            continue
        tf_cols = mat.abs().mean(axis=0).nlargest(args.heatmap_max_tfs).index
        mat = mat[tf_cols]

        cre_order = mat.abs().sum(axis=1).nlargest(args.heatmap_max_cres).index
        mat = mat.loc[cre_order]

        vmax = min(mat.abs().quantile(0.95).max() + 0.1, 5)
        fig = sns.clustermap(
            mat,
            cmap="Blues" if direction == "up" else "Reds_r",
            vmin=0 if direction == "up" else -vmax,
            vmax=vmax,
            col_cluster=True,
            row_cluster=True,
            xticklabels=True,
            yticklabels=False,
            figsize=(max(8, len(mat.columns) * 0.3), 10),
            cbar_kws={"label": "log2FC sum"},
        )
        fig.ax_heatmap.set_xlabel("TF", fontsize=10)
        fig.ax_heatmap.set_ylabel(f"CRE (top {len(mat)} most active)", fontsize=10)
        fig.fig.suptitle(
            f"{direction.upper()}regulated TF × CRE — {args.study}", y=1.01, fontsize=12
        )
        plt.setp(fig.ax_heatmap.get_xticklabels(), rotation=90, fontsize=7)
        out = os.path.join(outdir, f"heatmap_{direction}reg_{args.study}.pdf")
        fig.savefig(out, dpi=150, bbox_inches="tight")
        fig.savefig(out.replace(".pdf", ".png"), dpi=150, bbox_inches="tight")
        plt.close("all")
        print(f"[Done] {direction}regulated heatmap → {out}")


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print(f"[1/5] Loading bindetect_results: {args.bindetect}")
    df = load_bindetect(args.bindetect, args.cond1, args.cond2)
    df = classify_tf(df, args.pval_cutoff, args.fc_cutoff)

    n_up   = (df["group"] == "UP").sum()
    n_down = (df["group"] == "DOWN").sum()
    print(f"      Significant UP: {n_up}, DOWN: {n_down}, total TFs: {len(df)}")

    print("[2/5] Volcano plot ...")
    plot_volcano(df, args, args.outdir)

    print("[3/5] Scatter plot ...")
    plot_scatter(df, args, args.outdir)

    print("[4/5] Bar plot ...")
    plot_barplot(df, args, args.outdir)

    print("[5a/5] Sig-TF heatmap ...")
    plot_heatmap(args, args.outdir)

    print("[5b/5] UP/DOWN heatmaps ...")
    plot_updown_heatmap(args, args.outdir)

    print(f"\nAll figures saved under: {args.outdir}")


if __name__ == "__main__":
    main()
