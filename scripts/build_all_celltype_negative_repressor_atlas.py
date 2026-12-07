#!/usr/bin/env python3
"""Build a tidy, all-cell-type atlas of negative BINDetect repressor scores.

This script inventories packaged TOBIAS BINDetect summaries, filters curated
repressors to change < 0, writes long/wide matrices, and generates volcano plots.
It is intentionally compatible with the project's Python 3.6 visualization venv.
"""

import csv
import hashlib
import math
import re
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DELIVERABLES = ROOT / "archive/deliverables_legacy_2026-09-27/intermediate_tobias"
OUT = ROOT / "archive/deliverables_legacy_2026-09-27/legacy_derived/all_cell_types_negative_repressors"

COLLECTIONS = {
    "cd4_tobias_matrices": "CD4_T",
    "endothelial_tobias_matrices": "Endothelial",
    "macrophage_tobias_matrices": "Macrophage",
    "microglia_tobias_matrices": "Microglia",
    "monocytes_tobias_matrices": "Monocytes",
    "neuron_tobias_matrices": "Neuron",
    "npc_tobias_matrices": "NPC",
}

EXTRA_RESULTS = [
    (
        "Microglia",
        ROOT
        / "batch/Microglia/Microglia_GSE309354_20260720213733_IFNg"
        / "tobias/by_study/GSE309354/BINDetect/bindetect_results.txt",
    )
]

COLORS = {
    "background": "#B9BDC5",
    "established_literature": "#6A3D9A",
    "manuscript_contextual_candidate": "#D95F02",
}

CURATION_FIELDS = [
    "curation_symbol",
    "curation_tier",
    "repressor_class",
    "curation_context",
    "curation_rationale",
    "curation_source",
]

LONG_FIELDS = [
    "cell_type",
    "study_ids",
    "comparison_id",
    "comparison_label",
    "change_numerator",
    "change_denominator",
] + CURATION_FIELDS + [
    "output_prefix",
    "motif_name",
    "motif_id",
    "cluster",
    "total_tfbs",
    "numerator_mean_score",
    "numerator_bound",
    "denominator_mean_score",
    "denominator_bound",
    "differential_binding_score",
    "pvalue",
    "fdr_bh",
    "highlighted",
    "source_change_column",
    "source_file",
]


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def safe_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def fmt(value):
    if not math.isfinite(value):
        return ""
    return "%.10g" % value


def bh_adjust(pvalues):
    finite = [(index, value) for index, value in enumerate(pvalues) if math.isfinite(value)]
    ordered = sorted(finite, key=lambda pair: pair[1])
    adjusted = [float("nan")] * len(pvalues)
    running = 1.0
    total = len(ordered)
    for rank_index in range(total - 1, -1, -1):
        original_index, pvalue = ordered[rank_index]
        rank = rank_index + 1
        running = min(running, pvalue * total / rank)
        adjusted[original_index] = min(running, 1.0)
    return adjusted


def slugify(value, limit=105):
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_")
    return slug[:limit].rstrip("_") or "comparison"


def motif_components(name):
    return {part for part in re.split(r"[^A-Z0-9]+", str(name).upper()) if part}


def load_curation():
    curated = {}
    for row in read_tsv(ROOT / "config/curation/repressor_tf_curation.tsv"):
        symbol = row["symbol"].upper()
        curated[symbol] = {
            "curation_symbol": symbol,
            "curation_tier": "established_literature",
            "repressor_class": row.get("mechanistic_group", ""),
            "curation_context": row.get("best_supported_cell_context", ""),
            "curation_rationale": row.get("rationale", ""),
            "curation_source": row.get("key_source", ""),
        }
    for row in read_tsv(ROOT / "config/curation/manuscript_repressor_curation.tsv"):
        symbol = row["symbol"].upper()
        if symbol not in curated:
            curated[symbol] = {
                "curation_symbol": symbol,
                "curation_tier": "manuscript_contextual_candidate",
                "repressor_class": row.get("manuscript_role", ""),
                "curation_context": row.get("manuscript_context", ""),
                "curation_rationale": row.get("manuscript_location", ""),
                "curation_source": "project manuscript curation",
            }
    return curated


def inventory_results():
    entries = []
    for collection, cell_type in COLLECTIONS.items():
        base = DELIVERABLES / collection
        if not base.is_dir():
            continue
        for path in sorted(base.rglob("bindetect_results.txt")):
            entries.append((cell_type, path))
    for cell_type, path in EXTRA_RESULTS:
        if path.is_file():
            entries.append((cell_type, path))
    return entries


def stat_columns(frame):
    means = [column[:-11] for column in frame.columns if column.endswith("_mean_score")]
    changes = [column for column in frame.columns if column.endswith("_change")]
    pvalues = [column for column in frame.columns if column.endswith("_pvalue")]
    highlights = [column for column in frame.columns if column.endswith("_highlighted")]
    if len(means) != 2 or len(changes) != 1 or len(pvalues) != 1 or len(highlights) != 1:
        raise ValueError("Unexpected BINDetect columns")
    change_base = changes[0][:-7]
    if change_base == means[0] + "_" + means[1]:
        numerator, denominator = means[0], means[1]
    elif change_base == means[1] + "_" + means[0]:
        numerator, denominator = means[1], means[0]
    else:
        raise ValueError("Cannot orient change column %s from %r" % (changes[0], means))
    return numerator, denominator, changes[0], pvalues[0], highlights[0]


def make_comparison_id(cell_type, path, numerator, denominator):
    studies = sorted(set(re.findall(r"GSE\d+", str(path))))
    study_text = "_".join(studies) if studies else "noGSE"
    core = "%s__%s__%s_minus_%s" % (cell_type, study_text, numerator, denominator)
    digest = hashlib.sha1(str(path).encode("utf-8")).hexdigest()[:8]
    return "%s__%s" % (slugify(core), digest)


def analyze_comparison(cell_type, path, curation):
    frame = pd.read_csv(str(path), sep="\t")
    numerator, denominator, change_col, pvalue_col, highlight_col = stat_columns(frame)
    comparison_id = make_comparison_id(cell_type, path, numerator, denominator)
    comparison_label = "%s: %s - %s" % (cell_type, numerator, denominator)
    study_ids = ",".join(sorted(set(re.findall(r"GSE\d+", str(path)))))

    frame["_change"] = pd.to_numeric(frame[change_col], errors="coerce")
    frame["_pvalue"] = pd.to_numeric(frame[pvalue_col], errors="coerce")
    fdr = bh_adjust(list(frame["_pvalue"]))
    records = []
    for (_, source), adjusted in zip(frame.iterrows(), fdr):
        matched = sorted(motif_components(source.get("name", "")).intersection(curation))
        change = safe_float(source.get(change_col, ""))
        if not math.isfinite(change) or change >= 0:
            continue
        for symbol in matched:
            records.append(
                {
                    "cell_type": cell_type,
                    "study_ids": study_ids,
                    "comparison_id": comparison_id,
                    "comparison_label": comparison_label,
                    "change_numerator": numerator,
                    "change_denominator": denominator,
                    **curation[symbol],
                    "output_prefix": source.get("output_prefix", ""),
                    "motif_name": source.get("name", ""),
                    "motif_id": source.get("motif_id", ""),
                    "cluster": source.get("cluster", ""),
                    "total_tfbs": source.get("total_tfbs", ""),
                    "numerator_mean_score": source.get(numerator + "_mean_score", ""),
                    "numerator_bound": source.get(numerator + "_bound", ""),
                    "denominator_mean_score": source.get(denominator + "_mean_score", ""),
                    "denominator_bound": source.get(denominator + "_bound", ""),
                    "differential_binding_score": fmt(change),
                    "pvalue": source.get(pvalue_col, ""),
                    "fdr_bh": fmt(adjusted),
                    "highlighted": source.get(highlight_col, ""),
                    "source_change_column": change_col,
                    "source_file": str(path.relative_to(ROOT)),
                }
            )
    records.sort(
        key=lambda row: (
            row["curation_tier"],
            row["curation_symbol"],
            float(row["differential_binding_score"]),
            row["motif_id"],
        )
    )
    manifest = {
        "cell_type": cell_type,
        "study_ids": study_ids,
        "comparison_id": comparison_id,
        "comparison_label": comparison_label,
        "change_numerator": numerator,
        "change_denominator": denominator,
        "source_change_column": change_col,
        "source_pvalue_column": pvalue_col,
        "source_file": str(path.relative_to(ROOT)),
        "n_all_motifs": len(frame),
        "n_negative_curated_motif_rows": len(records),
        "n_negative_curated_repressors": len(set(row["curation_symbol"] for row in records)),
    }
    return frame, records, manifest


def spread_positions(values, lower, upper, gap):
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


def plot_volcano(frame, records, manifest):
    frame = frame.copy()
    frame["_neglog10"] = frame["_pvalue"].clip(lower=1e-300).map(lambda value: -math.log10(value))
    annotations = defaultdict(list)
    for row in records:
        annotations[(str(row["output_prefix"]), str(row["motif_id"]))].append(row)

    selected_rows = []
    for _, source in frame.iterrows():
        key = (str(source.get("output_prefix", "")), str(source.get("motif_id", "")))
        if key not in annotations:
            continue
        symbols = sorted(set(item["curation_symbol"] for item in annotations[key]))
        tiers = sorted(set(item["curation_tier"] for item in annotations[key]))
        selected_rows.append(
            {
                "change": source["_change"],
                "neglog10": source["_neglog10"],
                "symbols": "/".join(symbols),
                "tier": tiers[0],
            }
        )
    selected = pd.DataFrame(selected_rows)

    fig, ax = plt.subplots(figsize=(9.2, 7.2))
    ax.scatter(
        frame["_change"], frame["_neglog10"], color=COLORS["background"],
        alpha=0.42, s=16, linewidths=0, rasterized=True, zorder=1,
    )
    if not selected.empty:
        for tier in ("established_literature", "manuscript_contextual_candidate"):
            subset = selected[selected["tier"] == tier]
            ax.scatter(
                subset["change"], subset["neglog10"], color=COLORS[tier], s=48,
                edgecolor="white", linewidth=0.7, alpha=0.95, zorder=3,
            )

    ax.axvline(0, color="#303030", linewidth=0.9, linestyle="--", zorder=0)
    ax.axhline(-math.log10(0.05), color="#777777", linewidth=0.8, linestyle=":", zorder=0)
    y_max = max(float(frame["_neglog10"].max()), 1.0)
    x_min = float(frame["_change"].min())
    x_max = float(frame["_change"].max())
    x_span = max(x_max - x_min, 0.1)
    label_x = x_min - x_span * 0.24

    if not selected.empty:
        labels = (
            selected.sort_values(["symbols", "change"])
            .drop_duplicates("symbols", keep="first")
            .sort_values("neglog10")
        )
        positions = spread_positions(
            list(labels["neglog10"]), y_max * 0.03, y_max * 0.97, max(y_max * 0.04, 1.5)
        )
        for position, (_, row) in enumerate(labels.iterrows()):
            color = COLORS[row["tier"]]
            ax.annotate(
                row["symbols"], xy=(row["change"], row["neglog10"]),
                xytext=(label_x, positions[position]), fontsize=7.2, fontweight="bold",
                color=color, ha="left", va="center",
                arrowprops={"arrowstyle": "-", "color": color, "lw": 0.6, "alpha": 0.8},
                bbox={"boxstyle": "round,pad=0.16", "fc": "white", "ec": color, "lw": 0.55, "alpha": 0.9},
                zorder=4,
            )

    ax.set_xlim(label_x - x_span * 0.03, x_max + x_span * 0.06)
    ax.set_ylim(0, y_max * 1.04)
    ax.set_title(
        "%s\n%d negative curated motifs; %d repressors"
        % (
            manifest["cell_type"] + " " + (manifest["study_ids"] or ""),
            manifest["n_negative_curated_motif_rows"],
            manifest["n_negative_curated_repressors"],
        ),
        fontsize=11.5,
        fontweight="bold",
    )
    ax.set_xlabel(
        "TOBIAS differential-binding score\n(%s - %s)"
        % (manifest["change_numerator"], manifest["change_denominator"]),
        fontsize=9.5,
    )
    ax.set_ylabel("-log10(BINDetect p-value)", fontsize=10)
    ax.grid(color="#E6E6E6", linewidth=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    handles = [
        mlines.Line2D([], [], color=COLORS["background"], marker="o", linestyle="None", markersize=6, label="All tested motifs"),
        mlines.Line2D([], [], color=COLORS["established_literature"], marker="o", linestyle="None", markersize=7, label="Established repressor; score < 0"),
        mlines.Line2D([], [], color=COLORS["manuscript_contextual_candidate"], marker="o", linestyle="None", markersize=7, label="Contextual candidate; score < 0"),
    ]
    ax.legend(handles=handles, loc="upper right", fontsize=7.5, frameon=True)
    fig.tight_layout()
    return fig


def matrix_outputs(master_rows, manifests, curation):
    comparison_ids = [row["comparison_id"] for row in manifests]
    motif_base = [
        "curation_symbol", "curation_tier", "repressor_class", "curation_context",
        "output_prefix", "motif_name", "motif_id",
    ]
    motif = {}
    genes = {}
    for row in master_rows:
        motif_key = tuple(row[field] for field in motif_base)
        motif_row = motif.setdefault(motif_key, {field: row[field] for field in motif_base})
        motif_row[row["comparison_id"]] = row["differential_binding_score"]

        symbol = row["curation_symbol"]
        gene_row = genes.setdefault(symbol, dict(curation[symbol]))
        current = gene_row.get(row["comparison_id"], "")
        if not current or float(row["differential_binding_score"]) < float(current):
            gene_row[row["comparison_id"]] = row["differential_binding_score"]

    motif_rows = sorted(motif.values(), key=lambda row: (row["curation_tier"], row["curation_symbol"], row["motif_id"]))
    gene_rows = sorted(genes.values(), key=lambda row: (row["curation_tier"], row["curation_symbol"]))
    write_tsv(OUT / "matrices/negative_repressor_motif_score_matrix.tsv", motif_rows, motif_base + comparison_ids)
    write_tsv(OUT / "matrices/negative_repressor_gene_score_matrix.tsv", gene_rows, CURATION_FIELDS + comparison_ids)

    comparisons_by_cell = defaultdict(set)
    hits = defaultdict(set)
    for manifest in manifests:
        comparisons_by_cell[manifest["cell_type"]].add(manifest["comparison_id"])
    for row in master_rows:
        hits[(row["cell_type"], row["curation_symbol"])].add(row["comparison_id"])
    prevalence = []
    for cell_type in sorted(comparisons_by_cell):
        total = len(comparisons_by_cell[cell_type])
        for symbol in sorted(curation):
            count = len(hits[(cell_type, symbol)])
            prevalence.append(
                {
                    "cell_type": cell_type,
                    "curation_symbol": symbol,
                    "curation_tier": curation[symbol]["curation_tier"],
                    "comparisons_with_negative_score": count,
                    "total_completed_comparisons": total,
                    "fraction_comparisons_negative": fmt(float(count) / total if total else float("nan")),
                }
            )
    write_tsv(
        OUT / "matrices/repressor_prevalence_by_cell_type.tsv",
        prevalence,
        [
            "cell_type", "curation_symbol", "curation_tier",
            "comparisons_with_negative_score", "total_completed_comparisons",
            "fraction_comparisons_negative",
        ],
    )


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    curation = load_curation()
    entries = inventory_results()
    master_rows = []
    manifests = []

    multipage_path = OUT / "plots/all_cell_types_negative_repressor_volcanoes.pdf"
    multipage_path.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(str(multipage_path)) as multipage:
        for index, (cell_type, path) in enumerate(entries, 1):
            frame, records, manifest = analyze_comparison(cell_type, path, curation)
            manifests.append(manifest)
            master_rows.extend(records)
            per_comparison = OUT / "matrices/per_comparison" / cell_type / (manifest["comparison_id"] + "_negative_repressors.tsv")
            write_tsv(per_comparison, records, LONG_FIELDS)

            fig = plot_volcano(frame, records, manifest)
            plot_dir = OUT / "plots" / cell_type
            plot_dir.mkdir(parents=True, exist_ok=True)
            png = plot_dir / (manifest["comparison_id"] + "_volcano.png")
            pdf = plot_dir / (manifest["comparison_id"] + "_volcano.pdf")
            fig.savefig(str(png), dpi=180, bbox_inches="tight")
            fig.savefig(str(pdf), bbox_inches="tight")
            multipage.savefig(fig, bbox_inches="tight")
            plt.close(fig)
            print("[%d/%d] %s" % (index, len(entries), manifest["comparison_id"]))

    master_rows.sort(
        key=lambda row: (
            row["cell_type"], row["comparison_id"], row["curation_tier"],
            row["curation_symbol"], float(row["differential_binding_score"]),
        )
    )
    manifests.sort(key=lambda row: (row["cell_type"], row["comparison_id"]))
    write_tsv(OUT / "matrices/all_comparisons_negative_repressor_long.tsv", master_rows, LONG_FIELDS)
    manifest_fields = [
        "cell_type", "study_ids", "comparison_id", "comparison_label",
        "change_numerator", "change_denominator", "source_change_column",
        "source_pvalue_column", "n_all_motifs", "n_negative_curated_motif_rows",
        "n_negative_curated_repressors", "source_file",
    ]
    write_tsv(OUT / "manifests/comparison_manifest.tsv", manifests, manifest_fields)
    write_tsv(OUT / "matrices/comparison_summary.tsv", manifests, manifest_fields)
    matrix_outputs(master_rows, manifests, curation)

    cell_counts = defaultdict(int)
    for manifest in manifests:
        cell_counts[manifest["cell_type"]] += 1
    readme_lines = [
        "# All-cell-type negative repressor atlas",
        "",
        "This directory consolidates every completed TOBIAS BINDetect comparison in the inflammation project.",
        "A populated score is always negative and uses the exact `numerator - denominator` direction recorded in `manifests/comparison_manifest.tsv`.",
        "",
        "## Scope",
        "",
    ]
    for cell_type in sorted(cell_counts):
        readme_lines.append("- `%s`: %d completed comparisons" % (cell_type, cell_counts[cell_type]))
    readme_lines.extend(
        [
            "",
            "Total: **%d comparisons**, **%d negative curated motif/repressor rows**." % (len(manifests), len(master_rows)),
            "",
            "## Directory layout",
            "",
            "- `manifests/comparison_manifest.tsv`: contrast orientation and source provenance.",
            "- `matrices/all_comparisons_negative_repressor_long.tsv`: master tidy table.",
            "- `matrices/negative_repressor_motif_score_matrix.tsv`: motif-by-comparison negative-score matrix.",
            "- `matrices/negative_repressor_gene_score_matrix.tsv`: repressor-by-comparison matrix; most negative motif retained per repressor.",
            "- `matrices/repressor_prevalence_by_cell_type.tsv`: frequency of negative scores across comparisons.",
            "- `matrices/per_comparison/<cell type>/`: one negative-repressor table per comparison.",
            "- `plots/<cell type>/`: individual PNG and PDF volcano plots.",
            "- `plots/all_cell_types_negative_repressor_volcanoes.pdf`: all volcanoes in one multipage PDF.",
            "",
            "Purple points are established literature-backed repressors; orange points are contextual manuscript candidates. Gray points are all tested motifs.",
            "BH FDR values are calculated across every motif in each comparison. No significance or effect-size threshold beyond `change < 0` is imposed.",
            "",
            "## Regeneration",
            "",
            "```bash",
            "MPLCONFIGDIR=/scratch/codex-mpl-all-cell-repressors \\",
            "  .venv_viz/bin/python scripts/build_all_celltype_negative_repressor_atlas.py",
            "```",
            "",
        ]
    )
    (OUT / "README.md").write_text("\n".join(readme_lines))
    print("Wrote atlas to %s" % OUT)
    print("Comparisons: %d" % len(manifests))
    print("Negative rows: %d" % len(master_rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
