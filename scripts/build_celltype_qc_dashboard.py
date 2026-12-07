#!/usr/bin/env python3
"""Build a cross-cell-type ATAC QC HTML dashboard from current batch outputs."""

import argparse
import csv
import html
import math
import re
import statistics
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple


def load_current_tss_thresholds() -> Tuple[float, float]:
    """Follow the current myelin QC threshold when available."""
    qc_lib = Path(
        "/projectnb/cepinet/users/joeisgod/myelin-pipeline-script/scripts/qc/qc_metrics_lib.py"
    )
    if qc_lib.is_file():
        match = re.search(r'"tss_min"\s*:\s*([0-9]+(?:\.[0-9]+)?)', qc_lib.read_text())
        if match:
            tss_min = float(match.group(1))
            return tss_min, tss_min + 2.0
    return 5.0, 7.0


TSS_ACCEPTABLE, TSS_IDEAL = load_current_tss_thresholds()


METRICS: Tuple[Dict[str, Any], ...] = (
    {
        "key": "alignment_rate",
        "label": "Alignment rate",
        "acceptable": 0.80,
        "ideal": 0.95,
        "format": "percent",
    },
    {
        "key": "frip",
        "label": "FRiP",
        "acceptable": 0.20,
        "ideal": 0.30,
        "format": "percent",
    },
    {
        "key": "mapped_reads",
        "label": "Mapped reads",
        "acceptable": None,
        "ideal": None,
        "format": "count",
    },
    {
        "key": "peak_count",
        "label": "Number of peaks",
        "acceptable": None,
        "ideal": None,
        "format": "count",
    },
    {
        "key": "tss_enrichment_score",
        "label": "TSS enrichment score",
        "acceptable": TSS_ACCEPTABLE,
        "ideal": TSS_IDEAL,
        "format": "float",
    },
)

DEFERRED_METRICS: Tuple[str, ...] = (
    "Non-duplicate usable fragments",
    "NRF",
    "PBC1",
    "PBC2",
    "IDR rescue ratio",
    "IDR self-consistency ratio",
)

CELL_ORDER: Tuple[str, ...] = (
    "Cd4_T",
    "Endothelial_cell",
    "Macrophage",
    "Microglia",
    "Monocytes",
    "NPC",
    "Neuron",
)

DELIVERABLE_CELL_ROOTS: Dict[str, Path] = {
    "Cd4_T": Path(
        "/projectnb/cepinet/users/joeisgod/ATAC_pipeline/archive/"
        "deliverables_legacy_2026-09-27/intermediate_tobias/cd4_tobias_matrices"
    ),
}


def read_tsv(path: Path) -> List[Dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_one_row(path: Path) -> Dict[str, str]:
    rows = read_tsv(path)
    return rows[0] if rows else {}


def parse_samples(path: Path) -> List[Dict[str, str]]:
    rows = []
    for row in read_tsv(path):
        accession = (row.get("run_accession") or row.get("srr") or "").strip()
        if not accession:
            continue
        rows.append(
            {
                "run_accession": accession,
                "condition": (row.get("condition") or "").strip(),
                "replicate": (row.get("replicate") or "").strip(),
                "gsm": (row.get("gsm") or "").strip(),
            }
        )
    return rows


def safe_float(value: Any) -> Optional[float]:
    if value in (None, ""):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def safe_rate(numerator: Any, denominator: Any) -> Optional[float]:
    num = safe_float(numerator)
    den = safe_float(denominator)
    if num is None or den is None or den <= 0:
        return None
    return num / den


def parse_tss_score_file(path: Path) -> Optional[float]:
    if not path.is_file():
        return None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            token = line.split("\t")[-1].strip()
            try:
                return float(token)
            except ValueError:
                continue
    return None


def read_atac_metrics_row(batch_dir: Path, sample: str) -> Dict[str, str]:
    return read_one_row(batch_dir / "qc" / "metrics" / "per_sample" / f"{sample}.atac.tsv")


def convert_legacy_tss_percent(value: Any) -> Optional[float]:
    raw = safe_float(value)
    if raw is None:
        return None
    return raw / 5.0


def resolve_tss_score(batch_dir: Path, sample: str, fallback_value: Any) -> Optional[float]:
    score_path = batch_dir / "qc" / "metrics" / "per_sample" / f"{sample}.tss_enrich.qc"
    score = parse_tss_score_file(score_path)
    if score is not None:
        return score
    return convert_legacy_tss_percent(fallback_value)


def resolve_peak_count(batch_dir: Path, sample: str, fallback_value: Any) -> Optional[float]:
    atac = read_atac_metrics_row(batch_dir, sample)
    atac_peak = safe_float(atac.get("n_peaks_broad"))
    atac_peaks_path = (atac.get("peaks_path") or "").strip()
    if atac_peak is not None:
        if atac_peak == 0 and not atac_peaks_path:
            return None
        return atac_peak

    fallback_peak = safe_float(fallback_value)
    if fallback_peak == 0:
        return None
    return fallback_peak


def normalize_batch_label(cell_type: str, batch_name: str) -> str:
    label = batch_name
    prefix = f"{cell_type}_"
    if label.startswith(prefix):
        label = label[len(prefix) :]
    label = label.replace("_Done", "")
    parts = [part for part in label.split("_") if part]
    if not parts:
        return batch_name
    if parts[0].startswith("GSE") and len(parts) > 1:
        return " ".join(parts[: min(4, len(parts))])
    return " ".join(parts[: min(5, len(parts))])


def display_cell_type(cell_type: str) -> str:
    return cell_type.replace("_", " ")


def sample_sort_key(row: Dict[str, Any]) -> Tuple[Any, ...]:
    rep = row.get("replicate", "")
    try:
        rep_value: Any = (0, int(str(rep)))
    except (TypeError, ValueError):
        rep_value = (1, str(rep))
    return (
        row.get("batch_label", ""),
        row.get("condition", ""),
        rep_value,
        row.get("run_accession", ""),
    )


def build_rows_from_summary(batch_dir: Path, cell_type: str) -> List[Dict[str, Any]]:
    summary_path = batch_dir / "qc" / "report" / "qc_summary.tsv"
    rows = []
    for row in read_tsv(summary_path):
        accession = row.get("run_accession", "")
        rows.append(
            {
                "cell_type": cell_type,
                "batch_name": batch_dir.name,
                "batch_label": normalize_batch_label(cell_type, batch_dir.name),
                "run_accession": accession,
                "condition": row.get("condition", ""),
                "replicate": row.get("replicate", ""),
                "gsm": row.get("gsm", ""),
                "mapped_reads": safe_float(row.get("mapped_reads")),
                "peak_count": resolve_peak_count(
                    batch_dir,
                    accession,
                    row.get("n_peaks_broad_sample") or row.get("n_peaks_broad"),
                ),
                "alignment_rate": safe_float(row.get("alignment_rate")),
                "frip": safe_float(row.get("frip")),
                "tss_enrichment_score": resolve_tss_score(
                    batch_dir, accession, row.get("tss_enrichment_score")
                ),
            }
        )
    return rows


def build_rows_from_summary_path(
    summary_path: Path,
    cell_type: str,
    batch_name: str,
) -> List[Dict[str, Any]]:
    batch_dir = summary_path.parents[2]
    rows = []
    for row in read_tsv(summary_path):
        accession = row.get("run_accession", "")
        rows.append(
            {
                "cell_type": cell_type,
                "batch_name": batch_name,
                "batch_label": normalize_batch_label(cell_type, batch_name),
                "run_accession": accession,
                "condition": row.get("condition", ""),
                "replicate": row.get("replicate", ""),
                "gsm": row.get("gsm", ""),
                "mapped_reads": safe_float(row.get("mapped_reads")),
                "peak_count": resolve_peak_count(
                    batch_dir,
                    accession,
                    row.get("n_peaks_broad_sample") or row.get("n_peaks_broad"),
                ),
                "alignment_rate": safe_float(row.get("alignment_rate")),
                "frip": safe_float(row.get("frip")),
                "tss_enrichment_score": resolve_tss_score(
                    batch_dir, accession, row.get("tss_enrichment_score")
                ),
            }
        )
    return rows


def build_rows_from_metrics(batch_dir: Path, cell_type: str) -> List[Dict[str, Any]]:
    per_sample = batch_dir / "qc" / "metrics" / "per_sample"
    if not per_sample.is_dir():
        return []

    rows = []
    for sample in parse_samples(batch_dir / "samples.tsv"):
        accession = sample["run_accession"]
        seq = read_one_row(per_sample / f"{accession}.seq.tsv")
        align = read_one_row(per_sample / f"{accession}.align.tsv")
        atac = read_one_row(per_sample / f"{accession}.atac.tsv")
        alignment_rate = safe_float(align.get("alignment_rate"))
        if alignment_rate is None:
            alignment_rate = safe_rate(align.get("mapped_reads"), seq.get("reads_after"))
        mapped_reads = safe_float(align.get("mapped_reads"))
        peak_count = resolve_peak_count(batch_dir, accession, atac.get("n_peaks_broad"))
        row = {
            "cell_type": cell_type,
            "batch_name": batch_dir.name,
            "batch_label": normalize_batch_label(cell_type, batch_dir.name),
            "run_accession": accession,
            "condition": sample.get("condition", ""),
            "replicate": sample.get("replicate", ""),
            "gsm": sample.get("gsm", ""),
            "mapped_reads": mapped_reads,
            "peak_count": peak_count,
            "alignment_rate": alignment_rate,
            "frip": safe_float(atac.get("frip")),
            "tss_enrichment_score": resolve_tss_score(
                batch_dir, accession, atac.get("tss_enrichment_score")
            ),
        }
        if any(row[m["key"]] is not None for m in METRICS):
            rows.append(row)
    return rows


def load_cell_type_rows(batch_root: Path) -> Tuple[Dict[str, List[Dict[str, Any]]], List[str]]:
    cell_rows: Dict[str, List[Dict[str, Any]]] = {}
    missing: List[str] = []
    for cell_type in CELL_ORDER:
        cell_dir = batch_root / cell_type
        if not cell_dir.is_dir():
            missing.append(cell_type)
            continue
        rows: List[Dict[str, Any]] = []
        for batch_dir in sorted(path for path in cell_dir.iterdir() if path.is_dir()):
            summary_path = batch_dir / "qc" / "report" / "qc_summary.tsv"
            if summary_path.is_file():
                rows.extend(build_rows_from_summary(batch_dir, cell_type))
            else:
                rows.extend(build_rows_from_metrics(batch_dir, cell_type))
        deliverable_root = DELIVERABLE_CELL_ROOTS.get(cell_type)
        if deliverable_root and deliverable_root.is_dir():
            seen_batch_names = {row["batch_name"] for row in rows}
            for study_dir in sorted(path for path in deliverable_root.iterdir() if path.is_dir()):
                if study_dir.name in seen_batch_names:
                    continue
                summary_candidates = (
                    study_dir / "qc_from_batch_2026-07-16" / "report" / "qc_summary.tsv",
                    study_dir / "qc_from_batch_2026-07-14" / "report" / "qc_summary.tsv",
                    study_dir / "qc_from_batch_2026-07-13" / "report" / "qc_summary.tsv",
                    study_dir / "qc_from_batch_2026-07-09" / "report" / "qc_summary.tsv",
                    study_dir / "qc_from_batch_2026-07-09" / "qc_summary.tsv",
                    study_dir / "qc_from_batch_2026-07-08" / "report" / "qc_summary.tsv",
                    study_dir / "qc_from_batch_2026-07-07" / "report" / "qc_summary.tsv",
                    study_dir / "qc_from_batch_2026-06-08" / "report" / "qc_summary.tsv",
                )
                summary_path = next((path for path in summary_candidates if path.is_file()), None)
                if summary_path is None:
                    matches = sorted(study_dir.glob("**/qc_summary.tsv"))
                    summary_path = matches[0] if matches else None
                if summary_path is None:
                    continue
                rows.extend(build_rows_from_summary_path(summary_path, cell_type, study_dir.name))
        rows.sort(key=sample_sort_key)
        if rows:
            cell_rows[cell_type] = rows
        else:
            missing.append(cell_type)
    return cell_rows, missing


def esc(value: Any) -> str:
    return html.escape(str(value))


def format_value(value: Optional[float], metric: Dict[str, Any]) -> str:
    if value is None:
        return "NA"
    if metric["format"] == "percent":
        return f"{value * 100:.1f}%"
    if metric["format"] == "count":
        return format_count_value(value)
    return f"{value:.2f}"


def format_count_value(value: float) -> str:
    if value >= 1_000_000:
        return f"{value / 1_000_000:.1f}M"
    if value >= 1_000:
        return f"{value / 1_000:.1f}K"
    return f"{value:.0f}"


def median_metric(rows: Sequence[Dict[str, Any]], key: str) -> str:
    values = [row[key] for row in rows if row.get(key) is not None]
    if not values:
        return "NA"
    metric = next(item for item in METRICS if item["key"] == key)
    return format_value(statistics.median(values), metric)


def status_class(value: Optional[float], acceptable: float, ideal: float) -> str:
    if value is None:
        return "missing"
    if acceptable is None or ideal is None:
        return "mid"
    if value < acceptable:
        return "below"
    if value < ideal:
        return "mid"
    return "high"


def y_max_for_metric(rows: Sequence[Dict[str, Any]], metric: Dict[str, Any]) -> float:
    values = [row[metric["key"]] for row in rows if row.get(metric["key"]) is not None]
    default_top = metric["ideal"] if metric["ideal"] is not None else 1.0
    top = max(values) if values else default_top
    if metric["format"] == "percent":
        return min(max(top * 1.08, metric["ideal"] * 1.15, metric["acceptable"] * 1.25), 1.0)
    if metric["format"] == "count":
        return max(top * 1.08, 1.0)
    return max(top * 1.08, metric["ideal"] * 1.35, metric["acceptable"] * 1.6)


def format_axis_label(value: float, metric: Dict[str, Any]) -> str:
    if metric["format"] == "percent":
        return f"{value * 100:.0f}%"
    if metric["format"] == "count":
        return format_count_value(value)
    if value >= 10:
        return f"{value:.0f}"
    return f"{value:.1f}"


def render_metric_panel(
    rows: Sequence[Dict[str, Any]],
    metric: Dict[str, Any],
    x0: float,
    width: float,
    chart_top: float,
    chart_height: float,
    plot_bottom: float,
) -> str:
    key = metric["key"]
    acceptable = metric["acceptable"]
    ideal = metric["ideal"]
    ymax = y_max_for_metric(rows, metric)
    inner_left = x0 + 44
    inner_right = x0 + width - 16
    inner_width = max(inner_right - inner_left, 1)
    panel_right = x0 + width

    def x_position(index: int, total: int) -> float:
        if total <= 1:
            return inner_left + inner_width / 2
        return inner_left + (index / (total - 1)) * inner_width

    def y_position(value: float) -> float:
        return chart_top + chart_height - (value / ymax) * chart_height

    quarter = ymax / 4
    axis_ticks = [0.0, quarter, quarter * 2, quarter * 3, ymax]

    parts = [
        f'<g class="panel" transform="translate({x0},0)">',
        f'<rect class="panel-shell" x="0" y="0" width="{width}" height="{plot_bottom}" rx="18"/>',
        f'<text class="panel-title" x="20" y="28">{esc(metric["label"])}</text>',
    ]
    if acceptable is not None and ideal is not None:
        acceptable_y = y_position(acceptable)
        ideal_y = y_position(ideal)
        parts.extend(
            [
                f'<text class="panel-subtitle" x="20" y="48">Acceptable cutoff: {esc(format_value(acceptable, metric))} | Ideal: {esc(format_value(ideal, metric))}</text>',
                f'<rect class="band-low" x="{inner_left - x0}" y="{acceptable_y}" width="{inner_width}" height="{chart_top + chart_height - acceptable_y}"/>',
                f'<rect class="band-mid" x="{inner_left - x0}" y="{ideal_y}" width="{inner_width}" height="{acceptable_y - ideal_y}"/>',
                f'<rect class="band-high" x="{inner_left - x0}" y="{chart_top}" width="{inner_width}" height="{ideal_y - chart_top}"/>',
            ]
        )
    else:
        parts.append(
            f'<text class="panel-subtitle" x="20" y="48">Sample-level distribution across batches</text>'
        )

    for tick in axis_ticks:
        y = y_position(tick)
        parts.append(
            f'<line class="grid-line" x1="{inner_left - x0}" y1="{y}" x2="{panel_right - x0 - 16}" y2="{y}"/>'
        )
        parts.append(
            f'<text class="axis-label" x="{inner_left - x0 - 10}" y="{y + 4}" text-anchor="end">{esc(format_axis_label(tick, metric))}</text>'
        )

    if acceptable is not None and ideal is not None:
        parts.extend(
            [
                f'<line class="cutoff-line cutoff-acceptable" x1="{inner_left - x0}" y1="{acceptable_y}" x2="{panel_right - x0 - 16}" y2="{acceptable_y}"/>',
                f'<line class="cutoff-line cutoff-ideal" x1="{inner_left - x0}" y1="{ideal_y}" x2="{panel_right - x0 - 16}" y2="{ideal_y}"/>',
            ]
        )
    parts.extend(
        [
            f'<line class="axis-line" x1="{inner_left - x0}" y1="{chart_top}" x2="{inner_left - x0}" y2="{chart_top + chart_height}"/>',
            f'<line class="axis-line" x1="{inner_left - x0}" y1="{chart_top + chart_height}" x2="{panel_right - x0 - 16}" y2="{chart_top + chart_height}"/>',
        ]
    )

    current_batch = None
    batch_ranges: List[Tuple[str, int, int]] = []
    batch_start = 0
    for index, row in enumerate(rows):
        batch_label = row["batch_label"]
        if current_batch is None:
            current_batch = batch_label
            batch_start = index
        elif batch_label != current_batch:
            batch_ranges.append((current_batch, batch_start, index - 1))
            current_batch = batch_label
            batch_start = index
    if current_batch is not None:
        batch_ranges.append((current_batch, batch_start, len(rows) - 1))

    for idx, (_, _, end_index) in enumerate(batch_ranges[:-1]):
        x = x_position(end_index, len(rows)) + (inner_width / max(len(rows), 2)) / 2
        parts.append(
            f'<line class="batch-separator" x1="{x - x0}" y1="{chart_top}" x2="{x - x0}" y2="{chart_top + chart_height}"/>'
        )

    for batch_label, start_index, end_index in batch_ranges:
        midpoint = (x_position(start_index, len(rows)) + x_position(end_index, len(rows))) / 2
        parts.append(
            f'<text class="batch-label" x="{midpoint - x0}" y="{plot_bottom - 16}" text-anchor="middle">{esc(batch_label)}</text>'
        )

    for index, row in enumerate(rows):
        value = row.get(key)
        if value is None:
            continue
        x = x_position(index, len(rows))
        y = y_position(value)
        cls = status_class(value, acceptable, ideal)
        tooltip = (
            f"{row['run_accession']} | {row['condition']} | rep {row['replicate']} | "
            f"{row['batch_label']} | {metric['label']}: {format_value(value, metric)}"
        )
        parts.append(
            f'<circle class="point point-{cls}" cx="{x - x0}" cy="{y}" r="5.3">'
            f"<title>{esc(tooltip)}</title></circle>"
        )

    parts.append("</g>")
    return "".join(parts)


def render_figure(cell_type: str, rows: Sequence[Dict[str, Any]]) -> str:
    panel_width = 410
    gap = 24
    figure_width = panel_width * len(METRICS) + gap * (len(METRICS) - 1)
    figure_height = 336
    chart_top = 72
    chart_height = 190
    plot_bottom = 308

    parts = [
        f'<svg class="cell-figure" viewBox="0 0 {figure_width} {figure_height}" role="img" aria-label="{esc(display_cell_type(cell_type))} QC metrics">'
    ]
    for index, metric in enumerate(METRICS):
        x0 = index * (panel_width + gap)
        parts.append(
            render_metric_panel(
                rows=rows,
                metric=metric,
                x0=x0,
                width=panel_width,
                chart_top=chart_top,
                chart_height=chart_height,
                plot_bottom=plot_bottom,
            )
        )
    parts.append("</svg>")
    return "".join(parts)


def render_metric_panel_lineplot(
    rows: Sequence[Dict[str, Any]],
    metric: Dict[str, Any],
    x0: float,
    width: float,
    chart_top: float,
    chart_height: float,
    plot_bottom: float,
) -> str:
    key = metric["key"]
    acceptable = metric["acceptable"]
    ideal = metric["ideal"]
    xmax = y_max_for_metric(rows, metric)
    inner_left = x0 + 54
    inner_right = x0 + width - 58
    inner_width = max(inner_right - inner_left, 1)
    panel_right = x0 + width
    total_rows = max(len(rows), 1)

    def x_position(value: float) -> float:
        return inner_left + (value / xmax) * inner_width

    def y_position(index: int) -> float:
        if total_rows <= 1:
            return chart_top + chart_height / 2
        return chart_top + (index / (total_rows - 1)) * chart_height

    quarter = xmax / 4
    axis_ticks = [0.0, quarter, quarter * 2, quarter * 3, xmax]

    parts = [
        f'<g class="panel" transform="translate({x0},0)">',
        f'<rect class="panel-shell" x="0" y="0" width="{width}" height="{plot_bottom}" rx="18"/>',
        f'<text class="panel-title" x="20" y="28">{esc(metric["label"])}</text>',
    ]
    if acceptable is not None and ideal is not None:
        acceptable_x = x_position(acceptable)
        ideal_x = x_position(ideal)
        parts.extend(
            [
                f'<text class="panel-subtitle" x="20" y="48">Vertical reference lines: acceptable {esc(format_value(acceptable, metric))} | ideal {esc(format_value(ideal, metric))}</text>',
                f'<rect class="band-low" x="{inner_left - x0}" y="{chart_top}" width="{max(acceptable_x - inner_left, 0)}" height="{chart_height}"/>',
                f'<rect class="band-mid" x="{acceptable_x - x0}" y="{chart_top}" width="{max(ideal_x - acceptable_x, 0)}" height="{chart_height}"/>',
                f'<rect class="band-high" x="{ideal_x - x0}" y="{chart_top}" width="{max(inner_right - ideal_x, 0)}" height="{chart_height}"/>',
            ]
        )
    else:
        parts.append(
            f'<text class="panel-subtitle" x="20" y="48">Sample-level distribution across batches</text>'
        )

    for tick in axis_ticks:
        x = x_position(tick)
        parts.append(
            f'<line class="grid-line" x1="{x - x0}" y1="{chart_top}" x2="{x - x0}" y2="{chart_top + chart_height}"/>'
        )
        parts.append(
            f'<text class="axis-label" x="{x - x0}" y="{chart_top + chart_height + 18}" text-anchor="middle">{esc(format_axis_label(tick, metric))}</text>'
        )

    if acceptable is not None and ideal is not None:
        parts.extend(
            [
                f'<line class="cutoff-line cutoff-acceptable" x1="{acceptable_x - x0}" y1="{chart_top}" x2="{acceptable_x - x0}" y2="{chart_top + chart_height}"/>',
                f'<line class="cutoff-line cutoff-ideal" x1="{ideal_x - x0}" y1="{chart_top}" x2="{ideal_x - x0}" y2="{chart_top + chart_height}"/>',
            ]
        )
    parts.extend(
        [
            f'<line class="axis-line" x1="{inner_left - x0}" y1="{chart_top + chart_height}" x2="{panel_right - x0 - 58}" y2="{chart_top + chart_height}"/>',
            f'<line class="axis-line" x1="{inner_left - x0}" y1="{chart_top}" x2="{inner_left - x0}" y2="{chart_top + chart_height}"/>',
        ]
    )

    current_batch = None
    batch_ranges: List[Tuple[str, int, int]] = []
    batch_start = 0
    for index, row in enumerate(rows):
        batch_label = row["batch_label"]
        if current_batch is None:
            current_batch = batch_label
            batch_start = index
        elif batch_label != current_batch:
            batch_ranges.append((current_batch, batch_start, index - 1))
            current_batch = batch_label
            batch_start = index
    if current_batch is not None:
        batch_ranges.append((current_batch, batch_start, len(rows) - 1))

    for _, _, end_index in batch_ranges[:-1]:
        y = y_position(end_index) + (chart_height / max(total_rows, 2)) / 2
        parts.append(
            f'<line class="batch-separator" x1="{inner_left - x0}" y1="{y}" x2="{panel_right - x0 - 58}" y2="{y}"/>'
        )

    for batch_label, start_index, end_index in batch_ranges:
        midpoint = (y_position(start_index) + y_position(end_index)) / 2
        parts.append(
            f'<text class="batch-label" x="{panel_right - x0 - 48}" y="{midpoint + 4}" text-anchor="start">{esc(batch_label)}</text>'
        )

    line_points: List[str] = []
    for index, row in enumerate(rows):
        value = row.get(key)
        if value is None:
            continue
        x = x_position(value)
        y = y_position(index)
        line_points.append(f"{x - x0},{y}")
    if len(line_points) >= 2:
        parts.append(
            f'<polyline class="series-line" points="{" ".join(line_points)}"/>'
        )

    for index, row in enumerate(rows):
        value = row.get(key)
        if value is None:
            continue
        x = x_position(value)
        y = y_position(index)
        cls = status_class(value, acceptable, ideal)
        tooltip = (
            f"{row['run_accession']} | {row['condition']} | rep {row['replicate']} | "
            f"{row['batch_label']} | {metric['label']}: {format_value(value, metric)}"
        )
        parts.append(
            f'<circle class="point point-{cls}" cx="{x - x0}" cy="{y}" r="5.1">'
            f"<title>{esc(tooltip)}</title></circle>"
        )

    parts.append("</g>")
    return "".join(parts)


def render_figure_lineplot(cell_type: str, rows: Sequence[Dict[str, Any]]) -> str:
    panel_width = 410
    gap = 24
    figure_width = panel_width * len(METRICS) + gap * (len(METRICS) - 1)
    figure_height = max(360, 210 + len(rows) * 5)
    chart_top = 72
    chart_height = figure_height - 136
    plot_bottom = figure_height - 28

    parts = [
        f'<svg class="cell-figure" viewBox="0 0 {figure_width} {figure_height}" role="img" aria-label="{esc(display_cell_type(cell_type))} QC metrics line plot">'
    ]
    for index, metric in enumerate(METRICS):
        x0 = index * (panel_width + gap)
        parts.append(
            render_metric_panel_lineplot(
                rows=rows,
                metric=metric,
                x0=x0,
                width=panel_width,
                chart_top=chart_top,
                chart_height=chart_height,
                plot_bottom=plot_bottom,
            )
        )
    parts.append("</svg>")
    return "".join(parts)


def summarize_cell_type(rows: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    return {
        "samples": len(rows),
        "batches": len({row["batch_name"] for row in rows}),
        "median_alignment": median_metric(rows, "alignment_rate"),
        "median_reads": median_metric(rows, "mapped_reads"),
        "median_peaks": median_metric(rows, "peak_count"),
        "median_frip": median_metric(rows, "frip"),
        "median_tss": median_metric(rows, "tss_enrichment_score"),
    }


def render_cell_section(cell_type: str, rows: Sequence[Dict[str, Any]]) -> str:
    summary = summarize_cell_type(rows)
    conditions = len({row["condition"] for row in rows if row.get("condition")})
    return f"""
    <section class="cell-section" id="{esc(cell_type)}">
      <div class="cell-header">
        <div>
          <h2>{esc(display_cell_type(cell_type))}</h2>
          <p>{summary["samples"]} samples from {summary["batches"]} batches and {conditions} conditions. Hover any point for sample-level details.</p>
        </div>
        <div class="metric-cards">
          <div class="metric-card"><span>Median alignment</span><strong>{esc(summary["median_alignment"])}</strong></div>
          <div class="metric-card"><span>Median reads</span><strong>{esc(summary["median_reads"])}</strong></div>
          <div class="metric-card"><span>Median peaks</span><strong>{esc(summary["median_peaks"])}</strong></div>
          <div class="metric-card"><span>Median FRiP</span><strong>{esc(summary["median_frip"])}</strong></div>
          <div class="metric-card"><span>Median TSS</span><strong>{esc(summary["median_tss"])}</strong></div>
        </div>
      </div>
      {render_figure(cell_type, rows)}
    </section>
    """


def render_cell_section_lineplot(cell_type: str, rows: Sequence[Dict[str, Any]]) -> str:
    summary = summarize_cell_type(rows)
    conditions = len({row["condition"] for row in rows if row.get("condition")})
    return f"""
    <section class="cell-section" id="{esc(cell_type)}">
      <div class="cell-header">
        <div>
          <h2>{esc(display_cell_type(cell_type))}</h2>
          <p>{summary["samples"]} samples from {summary["batches"]} batches and {conditions} conditions. Samples are connected in batch-sorted order, and QC thresholds are vertical reference lines.</p>
        </div>
        <div class="metric-cards">
          <div class="metric-card"><span>Median alignment</span><strong>{esc(summary["median_alignment"])}</strong></div>
          <div class="metric-card"><span>Median reads</span><strong>{esc(summary["median_reads"])}</strong></div>
          <div class="metric-card"><span>Median peaks</span><strong>{esc(summary["median_peaks"])}</strong></div>
          <div class="metric-card"><span>Median FRiP</span><strong>{esc(summary["median_frip"])}</strong></div>
          <div class="metric-card"><span>Median TSS</span><strong>{esc(summary["median_tss"])}</strong></div>
        </div>
      </div>
      {render_figure_lineplot(cell_type, rows)}
    </section>
    """


def render_missing_section(missing: Iterable[str]) -> str:
    items = [display_cell_type(cell_type) for cell_type in missing]
    if not items:
        return ""
    content = "".join(f"<li>{esc(item)}</li>" for item in items)
    return f"""
    <section class="missing-section">
      <h2>No Current QC Metric Files</h2>
      <p>These cell types do not currently expose sample-level ATAC QC metrics in the scanned batch folders, so they are not plotted yet.</p>
      <ul>{content}</ul>
    </section>
    """


def render_page(cell_rows: Dict[str, List[Dict[str, Any]]], missing: List[str]) -> str:
    total_samples = sum(len(rows) for rows in cell_rows.values())
    total_batches = len({row["batch_name"] for rows in cell_rows.values() for row in rows})
    sections = "".join(render_cell_section(cell_type, rows) for cell_type, rows in cell_rows.items())
    deferred = "".join(f"<li>{esc(item)}</li>" for item in DEFERRED_METRICS)
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>ATAC QC by Cell Type</title>
  <style>
    :root {{
      --bg: #f4efe7;
      --paper: #fffdf8;
      --ink: #1f2730;
      --muted: #5d6772;
      --line: #d5c7b5;
      --accent: #115e59;
      --danger: #b42318;
      --warn: #b87a08;
      --good: #157347;
      --low-band: rgba(180, 35, 24, 0.10);
      --mid-band: rgba(184, 122, 8, 0.11);
      --high-band: rgba(21, 115, 71, 0.10);
      --shell: #fffaf2;
      --shadow: 0 18px 50px rgba(71, 54, 33, 0.12);
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif;
      color: var(--ink);
      background:
        radial-gradient(circle at top left, rgba(17, 94, 89, 0.12), transparent 28%),
        radial-gradient(circle at top right, rgba(184, 122, 8, 0.12), transparent 24%),
        linear-gradient(180deg, #f8f2e8 0%, var(--bg) 100%);
    }}
    main {{
      width: min(1500px, calc(100vw - 48px));
      margin: 32px auto 56px;
    }}
    .hero, .cell-section, .missing-section {{
      background: var(--paper);
      border: 1px solid rgba(84, 66, 42, 0.10);
      border-radius: 24px;
      box-shadow: var(--shadow);
    }}
    .hero {{
      padding: 28px 30px 26px;
      margin-bottom: 24px;
    }}
    h1, h2 {{
      margin: 0;
      font-weight: 700;
      letter-spacing: -0.02em;
    }}
    h1 {{
      font-size: clamp(2rem, 2.8vw, 3rem);
      margin-bottom: 10px;
    }}
    h2 {{
      font-size: 1.55rem;
      margin-bottom: 6px;
    }}
    p {{
      margin: 0;
      line-height: 1.5;
      color: var(--muted);
    }}
    .hero-grid {{
      display: grid;
      grid-template-columns: 1.8fr 1fr;
      gap: 20px;
      align-items: start;
      margin-top: 22px;
    }}
    .hero-card {{
      background: linear-gradient(180deg, #fffaf1 0%, #fffefb 100%);
      border: 1px solid rgba(84, 66, 42, 0.10);
      border-radius: 18px;
      padding: 18px 20px;
    }}
    .hero-card h3 {{
      margin: 0 0 10px;
      font-size: 1rem;
    }}
    .headline-stats {{
      display: flex;
      flex-wrap: wrap;
      gap: 14px;
      margin-top: 18px;
    }}
    .headline-stats .stat {{
      min-width: 140px;
      padding: 14px 16px;
      border-radius: 16px;
      background: #f9f4eb;
      border: 1px solid rgba(84, 66, 42, 0.08);
    }}
    .headline-stats span {{
      display: block;
      color: var(--muted);
      font-size: 0.88rem;
      margin-bottom: 4px;
    }}
    .headline-stats strong {{
      font-size: 1.35rem;
    }}
    .legend {{
      display: flex;
      flex-wrap: wrap;
      gap: 16px;
      margin-top: 16px;
      color: var(--muted);
      font-size: 0.94rem;
    }}
    .legend-item {{
      display: inline-flex;
      align-items: center;
      gap: 8px;
    }}
    .swatch {{
      width: 12px;
      height: 12px;
      border-radius: 999px;
      display: inline-block;
    }}
    .swatch-low {{ background: var(--danger); }}
    .swatch-mid {{ background: var(--warn); }}
    .swatch-high {{ background: var(--good); }}
    .line-chip {{
      width: 18px;
      height: 0;
      border-top: 3px solid var(--danger);
      display: inline-block;
    }}
    .line-chip.ideal {{
      border-top-color: var(--good);
      border-top-style: dashed;
    }}
    .hero ul, .missing-section ul {{
      margin: 10px 0 0;
      padding-left: 18px;
      color: var(--muted);
    }}
    .cell-section {{
      padding: 24px;
      margin-bottom: 24px;
      overflow: hidden;
    }}
    .cell-header {{
      display: flex;
      justify-content: space-between;
      gap: 16px;
      align-items: flex-start;
      margin-bottom: 18px;
    }}
    .metric-cards {{
      display: flex;
      gap: 12px;
      flex-wrap: wrap;
      justify-content: flex-end;
    }}
    .metric-card {{
      min-width: 150px;
      background: #fbf7ef;
      border: 1px solid rgba(84, 66, 42, 0.08);
      border-radius: 16px;
      padding: 12px 14px;
    }}
    .metric-card span {{
      display: block;
      color: var(--muted);
      font-size: 0.84rem;
      margin-bottom: 4px;
    }}
    .metric-card strong {{
      font-size: 1.15rem;
    }}
    .cell-figure {{
      width: 100%;
      height: auto;
      display: block;
    }}
    .panel-shell {{
      fill: var(--shell);
      stroke: rgba(84, 66, 42, 0.10);
      stroke-width: 1;
    }}
    .panel-title {{
      font-size: 17px;
      font-weight: 700;
      fill: var(--ink);
    }}
    .panel-subtitle {{
      font-size: 11.5px;
      fill: var(--muted);
    }}
    .band-low {{ fill: var(--low-band); }}
    .band-mid {{ fill: var(--mid-band); }}
    .band-high {{ fill: var(--high-band); }}
    .grid-line {{
      stroke: rgba(84, 66, 42, 0.14);
      stroke-width: 1;
    }}
    .axis-line {{
      stroke: rgba(84, 66, 42, 0.40);
      stroke-width: 1.25;
    }}
    .axis-label {{
      font-size: 10.5px;
      fill: var(--muted);
    }}
    .cutoff-line {{
      stroke-width: 2.3;
    }}
    .cutoff-acceptable {{
      stroke: var(--danger);
    }}
    .cutoff-ideal {{
      stroke: var(--good);
      stroke-dasharray: 7 5;
    }}
    .batch-separator {{
      stroke: rgba(84, 66, 42, 0.22);
      stroke-width: 1;
      stroke-dasharray: 4 5;
    }}
    .batch-label {{
      font-size: 10px;
      fill: var(--muted);
    }}
    .point {{
      stroke: rgba(255, 255, 255, 0.8);
      stroke-width: 1.2;
    }}
    .point-below {{ fill: var(--danger); }}
    .point-mid {{ fill: var(--warn); }}
    .point-high {{ fill: var(--good); }}
    .missing-section {{
      padding: 24px;
    }}
    @media (max-width: 1040px) {{
      main {{ width: min(100vw - 20px, 1500px); margin-top: 16px; }}
      .hero, .cell-section, .missing-section {{ border-radius: 18px; }}
      .hero-grid, .cell-header {{ grid-template-columns: 1fr; display: block; }}
      .metric-cards {{ margin-top: 16px; justify-content: flex-start; }}
    }}
  </style>
</head>
<body>
  <main>
    <section class="hero">
      <h1>ATAC-seq QC by Cell Type</h1>
      <p>This dashboard aggregates the sample-level QC metrics currently present under <code>ATAC_pipeline/batch</code> and plots one figure per cell type. Alignment rate and FRiP retain the existing cutoffs, while TSS now follows the current <code>myelin-pipeline-script</code> report method and should be read as the pipeline TSS score rather than the older ENCODE-style display.</p>
      <div class="headline-stats">
        <div class="stat"><span>Cell types plotted</span><strong>{len(cell_rows)}</strong></div>
        <div class="stat"><span>Samples plotted</span><strong>{total_samples}</strong></div>
        <div class="stat"><span>Batches scanned</span><strong>{total_batches}</strong></div>
      </div>
      <div class="legend">
        <span class="legend-item"><span class="swatch swatch-low"></span>below acceptable cutoff</span>
        <span class="legend-item"><span class="swatch swatch-mid"></span>acceptable but below ideal</span>
        <span class="legend-item"><span class="swatch swatch-high"></span>ideal or better</span>
        <span class="legend-item"><span class="line-chip"></span>acceptable cutoff</span>
        <span class="legend-item"><span class="line-chip ideal"></span>ideal target</span>
      </div>
      <div class="hero-grid">
        <div class="hero-card">
          <h3>Metrics plotted now</h3>
          <ul>
            <li>Alignment rate: acceptable 80%, ideal 95%</li>
            <li>FRiP: acceptable 0.20, ideal 0.30</li>
            <li>TSS enrichment score: acceptable {TSS_ACCEPTABLE:.0f}, review target {TSS_IDEAL:.0f}</li>
          </ul>
        </div>
        <div class="hero-card">
          <h3>Deferred ENCODE metrics not yet in current outputs</h3>
          <ul>{deferred}</ul>
        </div>
      </div>
    </section>
    {sections}
    {render_missing_section(missing)}
  </main>
</body>
</html>
"""


def render_page_lineplot(cell_rows: Dict[str, List[Dict[str, Any]]], missing: List[str]) -> str:
    total_samples = sum(len(rows) for rows in cell_rows.values())
    total_batches = len({row["batch_name"] for rows in cell_rows.values() for row in rows})
    sections = "".join(
        render_cell_section_lineplot(cell_type, rows) for cell_type, rows in cell_rows.items()
    )
    deferred = "".join(f"<li>{esc(item)}</li>" for item in DEFERRED_METRICS)
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>ATAC QC by Cell Type: Line Plot</title>
  <style>
    :root {{
      --bg: #f4efe7;
      --paper: #fffdf8;
      --ink: #1f2730;
      --muted: #5d6772;
      --accent: #115e59;
      --danger: #b42318;
      --warn: #b87a08;
      --good: #157347;
      --low-band: rgba(180, 35, 24, 0.10);
      --mid-band: rgba(184, 122, 8, 0.11);
      --high-band: rgba(21, 115, 71, 0.10);
      --shell: #fffaf2;
      --shadow: 0 18px 50px rgba(71, 54, 33, 0.12);
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif;
      color: var(--ink);
      background:
        radial-gradient(circle at top left, rgba(17, 94, 89, 0.12), transparent 28%),
        radial-gradient(circle at top right, rgba(184, 122, 8, 0.12), transparent 24%),
        linear-gradient(180deg, #f8f2e8 0%, var(--bg) 100%);
    }}
    main {{
      width: min(1500px, calc(100vw - 48px));
      margin: 32px auto 56px;
    }}
    .hero, .cell-section, .missing-section {{
      background: var(--paper);
      border: 1px solid rgba(84, 66, 42, 0.10);
      border-radius: 24px;
      box-shadow: var(--shadow);
    }}
    .hero {{
      padding: 28px 30px 26px;
      margin-bottom: 24px;
    }}
    h1, h2 {{
      margin: 0;
      font-weight: 700;
      letter-spacing: -0.02em;
    }}
    h1 {{
      font-size: clamp(2rem, 2.8vw, 3rem);
      margin-bottom: 10px;
    }}
    h2 {{
      font-size: 1.55rem;
      margin-bottom: 6px;
    }}
    p {{
      margin: 0;
      line-height: 1.5;
      color: var(--muted);
    }}
    .headline-stats {{
      display: flex;
      flex-wrap: wrap;
      gap: 14px;
      margin-top: 18px;
    }}
    .headline-stats .stat {{
      min-width: 140px;
      padding: 14px 16px;
      border-radius: 16px;
      background: #f9f4eb;
      border: 1px solid rgba(84, 66, 42, 0.08);
    }}
    .headline-stats span {{
      display: block;
      color: var(--muted);
      font-size: 0.88rem;
      margin-bottom: 4px;
    }}
    .headline-stats strong {{
      font-size: 1.35rem;
    }}
    .legend {{
      display: flex;
      flex-wrap: wrap;
      gap: 16px;
      margin-top: 16px;
      color: var(--muted);
      font-size: 0.94rem;
    }}
    .legend-item {{
      display: inline-flex;
      align-items: center;
      gap: 8px;
    }}
    .swatch {{
      width: 12px;
      height: 12px;
      border-radius: 999px;
      display: inline-block;
    }}
    .swatch-low {{ background: var(--danger); }}
    .swatch-mid {{ background: var(--warn); }}
    .swatch-high {{ background: var(--good); }}
    .line-chip {{
      width: 0;
      height: 16px;
      border-left: 3px solid var(--danger);
      display: inline-block;
    }}
    .line-chip.ideal {{
      border-left-color: var(--good);
      border-left-style: dashed;
    }}
    .hero ul, .missing-section ul {{
      margin: 10px 0 0;
      padding-left: 18px;
      color: var(--muted);
    }}
    .cell-section {{
      padding: 24px;
      margin-bottom: 24px;
      overflow: hidden;
    }}
    .cell-header {{
      display: flex;
      justify-content: space-between;
      gap: 16px;
      align-items: flex-start;
      margin-bottom: 18px;
    }}
    .metric-cards {{
      display: flex;
      gap: 12px;
      flex-wrap: wrap;
      justify-content: flex-end;
    }}
    .metric-card {{
      min-width: 150px;
      background: #fbf7ef;
      border: 1px solid rgba(84, 66, 42, 0.08);
      border-radius: 16px;
      padding: 12px 14px;
    }}
    .metric-card span {{
      display: block;
      color: var(--muted);
      font-size: 0.84rem;
      margin-bottom: 4px;
    }}
    .metric-card strong {{
      font-size: 1.15rem;
    }}
    .cell-figure {{
      width: 100%;
      height: auto;
      display: block;
    }}
    .panel-shell {{
      fill: var(--shell);
      stroke: rgba(84, 66, 42, 0.10);
      stroke-width: 1;
    }}
    .panel-title {{
      font-size: 17px;
      font-weight: 700;
      fill: var(--ink);
    }}
    .panel-subtitle {{
      font-size: 11.5px;
      fill: var(--muted);
    }}
    .band-low {{ fill: var(--low-band); }}
    .band-mid {{ fill: var(--mid-band); }}
    .band-high {{ fill: var(--high-band); }}
    .grid-line {{
      stroke: rgba(84, 66, 42, 0.14);
      stroke-width: 1;
    }}
    .axis-line {{
      stroke: rgba(84, 66, 42, 0.40);
      stroke-width: 1.25;
    }}
    .axis-label {{
      font-size: 10.5px;
      fill: var(--muted);
    }}
    .cutoff-line {{
      stroke-width: 2.3;
    }}
    .cutoff-acceptable {{
      stroke: var(--danger);
    }}
    .cutoff-ideal {{
      stroke: var(--good);
      stroke-dasharray: 7 5;
    }}
    .batch-separator {{
      stroke: rgba(84, 66, 42, 0.22);
      stroke-width: 1;
      stroke-dasharray: 4 5;
    }}
    .batch-label {{
      font-size: 10px;
      fill: var(--muted);
    }}
    .series-line {{
      fill: none;
      stroke: rgba(17, 94, 89, 0.70);
      stroke-width: 2;
      stroke-linejoin: round;
      stroke-linecap: round;
    }}
    .point {{
      stroke: rgba(255, 255, 255, 0.84);
      stroke-width: 1.2;
    }}
    .point-below {{ fill: var(--danger); }}
    .point-mid {{ fill: var(--warn); }}
    .point-high {{ fill: var(--good); }}
    .missing-section {{
      padding: 24px;
    }}
    @media (max-width: 1040px) {{
      main {{ width: min(100vw - 20px, 1500px); margin-top: 16px; }}
      .hero, .cell-section, .missing-section {{ border-radius: 18px; }}
      .cell-header {{ display: block; }}
      .metric-cards {{ margin-top: 16px; justify-content: flex-start; }}
    }}
  </style>
</head>
<body>
  <main>
    <section class="hero">
      <h1>ATAC-seq QC by Cell Type: Line Plot View</h1>
      <p>This companion dashboard uses horizontal line plots so each QC threshold reads as a vertical reference line on the x-axis. Samples are connected in the same batch-sorted order used by the main dashboard.</p>
      <div class="headline-stats">
        <div class="stat"><span>Cell types plotted</span><strong>{len(cell_rows)}</strong></div>
        <div class="stat"><span>Samples plotted</span><strong>{total_samples}</strong></div>
        <div class="stat"><span>Batches scanned</span><strong>{total_batches}</strong></div>
      </div>
      <div class="legend">
        <span class="legend-item"><span class="swatch swatch-low"></span>below acceptable cutoff</span>
        <span class="legend-item"><span class="swatch swatch-mid"></span>acceptable but below ideal</span>
        <span class="legend-item"><span class="swatch swatch-high"></span>ideal or better</span>
        <span class="legend-item"><span class="line-chip"></span>acceptable cutoff</span>
        <span class="legend-item"><span class="line-chip ideal"></span>ideal target</span>
      </div>
      <div class="headline-stats">
        <div class="stat"><span>How to read</span><strong>Left to right = metric value</strong></div>
        <div class="stat"><span>Ordering</span><strong>Top to bottom = sample order</strong></div>
      </div>
      <div style="margin-top:18px">
        <strong style="font-size:1rem">Deferred ENCODE metrics not yet in current outputs</strong>
        <ul>{deferred}</ul>
      </div>
    </section>
    {sections}
    {render_missing_section(missing)}
  </main>
</body>
</html>
"""


def write_dashboard(batch_root: Path, output_path: Path, style: str = "scatter") -> None:
    cell_rows, missing = load_cell_type_rows(batch_root)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if style == "lineplot":
        page = render_page_lineplot(cell_rows, missing)
    else:
        page = render_page(cell_rows, missing)
    output_path.write_text(page, encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Build ATAC QC dashboard across cell types.")
    parser.add_argument(
        "--batch-root",
        type=Path,
        default=Path("/projectnb/cepinet/users/joeisgod/ATAC_pipeline/batch"),
        help="Root directory containing cell-type batch folders.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("/projectnb/cepinet/users/joeisgod/ATAC_pipeline/Summary/cell_type_qc_dashboard.html"),
        help="Output HTML path.",
    )
    parser.add_argument(
        "--style",
        choices=("scatter", "lineplot"),
        default="scatter",
        help="Visualization style for the output dashboard.",
    )
    args = parser.parse_args()
    write_dashboard(args.batch_root.resolve(), args.output.resolve(), style=args.style)
    print(f"Wrote {args.output.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
