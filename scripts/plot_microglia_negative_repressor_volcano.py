#!/usr/bin/env python3
"""Plot IFN-beta and IFN-gamma BINDetect volcanoes with negative repressors."""

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULT_DIR = ROOT / "deliverables" / "microglia_inflammatory_negative_repressors"

EXPERIMENTS = {
    "IFNb": {
        "title": "Microglia: IFN-beta stimulation",
        "contrast": "stimulated IFN-beta - resting",
        "bindetect": ROOT
        / "batch/Microglia/Microglia_GSE206479_20260723192835_IFN_beta"
        / "tobias/by_study/GSE206479/BINDetect"
        / "Microglia_control_stimulated_IFN-beta_treatment_GSE206479"
        / "bindetect_results.txt",
        "negative": RESULT_DIR / "IFNb_negative_repressor_binding_long.tsv",
    },
    "IFNg": {
        "title": "Microglia: IFN-gamma exposure",
        "contrast": "IFN-gamma exposed - untreated",
        "bindetect": ROOT
        / "batch/Microglia/Microglia_GSE309354_20260720213733_IFNg"
        / "tobias/by_study/GSE309354/BINDetect/bindetect_results.txt",
        "negative": RESULT_DIR / "IFNg_negative_repressor_binding_long.tsv",
    },
}

COLORS = {
    "background": "#B9BDC5",
    "established_literature": "#6A3D9A",
    "manuscript_contextual_candidate": "#D95F02",
}


def load_experiment(label, config):
    frame = pd.read_csv(str(config["bindetect"]), sep="\t")
    change_cols = [column for column in frame.columns if column.endswith("_change")]
    pvalue_cols = [column for column in frame.columns if column.endswith("_pvalue")]
    if len(change_cols) != 1 or len(pvalue_cols) != 1:
        raise ValueError("Expected one change and p-value column for %s" % label)
    change_col, pvalue_col = change_cols[0], pvalue_cols[0]
    frame["change"] = pd.to_numeric(frame[change_col], errors="coerce")
    frame["pvalue"] = pd.to_numeric(frame[pvalue_col], errors="coerce")
    frame["neg_log10_pvalue"] = frame["pvalue"].clip(lower=1e-300).map(
        lambda value: -math.log10(value)
    )

    negative = pd.read_csv(str(config["negative"]), sep="\t")
    annotations = {}
    for _, row in negative.iterrows():
        key = (str(row["output_prefix"]), str(row["motif_id"]))
        annotations.setdefault(key, []).append(
            (str(row["curation_symbol"]), str(row["curation_tier"]))
        )

    frame["annotation_key"] = list(zip(frame["output_prefix"].astype(str), frame["motif_id"].astype(str)))
    frame["curation_symbols"] = frame["annotation_key"].map(
        lambda key: "/".join(sorted(set(item[0] for item in annotations.get(key, []))))
    )
    frame["curation_tier"] = frame["annotation_key"].map(
        lambda key: annotations.get(key, [("", "")])[0][1]
    )
    selected = frame[frame["curation_symbols"] != ""].copy()
    if selected.empty or not (selected["change"] < 0).all():
        raise ValueError("Curated overlay for %s is empty or contains non-negative values" % label)
    return frame, selected, change_col, pvalue_col


def spread_positions(values, lower, upper, gap):
    """Greedily separate y positions while keeping them within plot bounds."""
    indexed = sorted(enumerate(values), key=lambda item: item[1])
    positioned = []
    last = lower - gap
    for index, value in indexed:
        current = max(float(value), last + gap)
        positioned.append([index, current])
        last = current
    if positioned and positioned[-1][1] > upper:
        shift = positioned[-1][1] - upper
        for item in positioned:
            item[1] -= shift
    if positioned and positioned[0][1] < lower:
        shift = lower - positioned[0][1]
        for item in positioned:
            item[1] += shift
    return dict(positioned)


def draw_volcano(ax, label, config, add_legend=True):
    frame, selected, change_col, pvalue_col = load_experiment(label, config)
    ax.scatter(
        frame["change"],
        frame["neg_log10_pvalue"],
        color=COLORS["background"],
        alpha=0.42,
        s=16,
        linewidths=0,
        rasterized=True,
        zorder=1,
    )

    for tier in ("established_literature", "manuscript_contextual_candidate"):
        subset = selected[selected["curation_tier"] == tier]
        ax.scatter(
            subset["change"],
            subset["neg_log10_pvalue"],
            color=COLORS[tier],
            s=48,
            edgecolor="white",
            linewidth=0.7,
            alpha=0.95,
            zorder=3,
        )

    ax.axvline(0, color="#303030", linewidth=0.9, linestyle="--", zorder=0)
    ax.axhline(-math.log10(0.05), color="#777777", linewidth=0.8, linestyle=":", zorder=0)

    # Label the most negative motif for each curated repressor gene.
    labels = (
        selected.sort_values(["curation_symbols", "change"])
        .drop_duplicates("curation_symbols", keep="first")
        .sort_values("neg_log10_pvalue")
    )
    y_max = max(float(frame["neg_log10_pvalue"].max()), 1.0)
    y_gap = max(y_max * 0.04, 1.5)
    label_positions = spread_positions(
        list(labels["neg_log10_pvalue"]), y_max * 0.03, y_max * 0.97, y_gap
    )
    x_min = float(frame["change"].min())
    x_max = float(frame["change"].max())
    x_span = max(x_max - x_min, 0.1)
    label_x = x_min - x_span * 0.24

    for position, (_, row) in enumerate(labels.iterrows()):
        color = COLORS[row["curation_tier"]]
        ax.annotate(
            row["curation_symbols"],
            xy=(row["change"], row["neg_log10_pvalue"]),
            xytext=(label_x, label_positions[position]),
            fontsize=7.5,
            fontweight="bold",
            color=color,
            ha="left",
            va="center",
            arrowprops={"arrowstyle": "-", "color": color, "lw": 0.65, "alpha": 0.8},
            bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": color, "lw": 0.6, "alpha": 0.9},
            zorder=4,
        )

    ax.set_xlim(label_x - x_span * 0.03, x_max + x_span * 0.06)
    ax.set_ylim(0, y_max * 1.04)
    ax.set_title(
        "%s\n%d negative curated motifs; %d repressors"
        % (config["title"], len(selected), labels.shape[0]),
        fontsize=12,
        fontweight="bold",
    )
    ax.set_xlabel("TOBIAS differential-binding score\n(%s)" % config["contrast"], fontsize=10)
    ax.set_ylabel("-log10(BINDetect p-value)", fontsize=10)
    ax.grid(color="#E6E6E6", linewidth=0.6, alpha=0.7)
    ax.set_axisbelow(True)

    if add_legend:
        handles = [
            mlines.Line2D([], [], color=COLORS["background"], marker="o", linestyle="None", markersize=6, label="All tested motifs"),
            mlines.Line2D([], [], color=COLORS["established_literature"], marker="o", linestyle="None", markersize=7, label="Established repressor; score < 0"),
            mlines.Line2D([], [], color=COLORS["manuscript_contextual_candidate"], marker="o", linestyle="None", markersize=7, label="Contextual candidate; score < 0"),
        ]
        ax.legend(handles=handles, loc="upper right", fontsize=8, frameon=True)
    return change_col, pvalue_col


def save_figure(fig, basename, dpi=300):
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    pdf = RESULT_DIR / (basename + ".pdf")
    png = RESULT_DIR / (basename + ".png")
    fig.savefig(str(pdf), bbox_inches="tight")
    fig.savefig(str(png), dpi=dpi, bbox_inches="tight")
    print("Wrote %s" % pdf)
    print("Wrote %s" % png)


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )

    for label, config in EXPERIMENTS.items():
        fig, ax = plt.subplots(figsize=(9.2, 7.2))
        draw_volcano(ax, label, config)
        fig.suptitle("Negative inflammatory-repressor occupancy", fontsize=14, y=1.01)
        fig.tight_layout()
        save_figure(fig, "volcano_%s_negative_repressors" % label)
        plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(17.5, 7.2))
    for ax, (label, config) in zip(axes, EXPERIMENTS.items()):
        draw_volcano(ax, label, config, add_legend=(label == "IFNg"))
    fig.suptitle(
        "Microglial inflammatory ATAC-seq: repressors with decreased predicted occupancy",
        fontsize=15,
        fontweight="bold",
        y=1.02,
    )
    fig.text(
        0.5,
        -0.015,
        "Purple: established literature-backed repressors. Orange: contextual manuscript candidates. "
        "Only negative curated motifs are highlighted; all BINDetect motifs are shown in gray.",
        ha="center",
        fontsize=9,
    )
    fig.tight_layout()
    save_figure(fig, "volcano_IFNb_IFNg_negative_repressors_combined")
    plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
