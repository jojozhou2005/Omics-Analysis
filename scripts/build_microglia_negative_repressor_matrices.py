#!/usr/bin/env python3
"""Build negative TOBIAS differential-binding matrices for microglial IFN studies.

The BINDetect change columns in both configured studies are case minus control:
IFN-beta stimulated minus resting and IFN-gamma exposed minus untreated.  This
script retains only negative changes for curated repressor TFs and writes both
motif-level and repressor-gene-level matrices.
"""

from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, MutableMapping, Sequence, Tuple


ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = ROOT / "deliverables" / "microglia_inflammatory_negative_repressors"

EXPERIMENTS = {
    "IFNb": {
        "study_id": "GSE206479",
        "control": "resting_No IFN-beta stimulation",
        "case": "stimulated_IFN-beta treatment",
        "result": ROOT
        / "batch/Microglia/Microglia_GSE206479_20260723192835_IFN_beta"
        / "tobias/by_study/GSE206479/BINDetect"
        / "Microglia_control_stimulated_IFN-beta_treatment_GSE206479"
        / "bindetect_results.txt",
    },
    "IFNg": {
        "study_id": "GSE309354",
        "control": "untreated",
        "case": "IFNg_exposed",
        "result": ROOT
        / "batch/Microglia/Microglia_GSE309354_20260720213733_IFNg"
        / "tobias/by_study/GSE309354/BINDetect/bindetect_results.txt",
    },
}


def read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: Iterable[Mapping[str, object]], fields: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def as_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def bh_adjust(pvalues: Sequence[float]) -> List[float]:
    """Benjamini-Hochberg correction, preserving input order."""
    finite = [(i, p) for i, p in enumerate(pvalues) if math.isfinite(p)]
    ordered = sorted(finite, key=lambda pair: pair[1])
    adjusted = [math.nan] * len(pvalues)
    running = 1.0
    total = len(ordered)
    for rank_index in range(total - 1, -1, -1):
        original_index, pvalue = ordered[rank_index]
        rank = rank_index + 1
        running = min(running, pvalue * total / rank)
        adjusted[original_index] = min(running, 1.0)
    return adjusted


def fmt(value: float) -> str:
    if not math.isfinite(value):
        return ""
    return f"{value:.10g}"


def motif_components(name: str) -> set[str]:
    """Return exact TF components from a JASPAR motif name.

    JASPAR complexes use ``::``.  Punctuation is treated as a delimiter, while
    concatenated names such as FOSJUN remain intact to avoid false matches such
    as KLF2 matching KLF20.
    """
    return {part for part in re.split(r"[^A-Z0-9]+", name.upper()) if part}


def load_curation() -> Dict[str, Dict[str, str]]:
    curated: Dict[str, Dict[str, str]] = {}
    primary = ROOT / "config/curation/repressor_tf_curation.tsv"
    for row in read_tsv(primary):
        symbol = row["symbol"].upper()
        curated[symbol] = {
            "curation_symbol": symbol,
            "curation_tier": "established_literature",
            "repressor_class": row.get("mechanistic_group", ""),
            "curation_context": row.get("best_supported_cell_context", ""),
            "curation_rationale": row.get("rationale", ""),
            "curation_source": row.get("key_source", ""),
        }

    contextual = ROOT / "config/curation/manuscript_repressor_curation.tsv"
    for row in read_tsv(contextual):
        symbol = row["symbol"].upper()
        if symbol in curated:
            continue
        curated[symbol] = {
            "curation_symbol": symbol,
            "curation_tier": "manuscript_contextual_candidate",
            "repressor_class": row.get("manuscript_role", ""),
            "curation_context": row.get("manuscript_context", ""),
            "curation_rationale": row.get("manuscript_location", ""),
            "curation_source": "project manuscript curation",
        }
    return curated


def find_stat_columns(fields: Sequence[str]) -> Tuple[str, str, str]:
    change = [field for field in fields if field.endswith("_change")]
    pvalue = [field for field in fields if field.endswith("_pvalue")]
    highlighted = [field for field in fields if field.endswith("_highlighted")]
    if len(change) != 1 or len(pvalue) != 1 or len(highlighted) != 1:
        raise ValueError(f"Could not identify unique BINDetect statistic columns: {fields}")
    return change[0], pvalue[0], highlighted[0]


def extract_negative_rows(
    label: str, config: Mapping[str, object], curation: Mapping[str, Mapping[str, str]]
) -> Tuple[List[Dict[str, object]], set[str]]:
    result_path = Path(config["result"])
    rows = read_tsv(result_path)
    if not rows:
        raise ValueError(f"No rows in {result_path}")
    fields = list(rows[0])
    change_col, pvalue_col, highlighted_col = find_stat_columns(fields)

    expected_direction = f"{config['case']}_{config['control']}_change"
    if change_col != expected_direction:
        raise ValueError(
            f"Unexpected contrast direction for {label}: {change_col!r}; "
            f"expected {expected_direction!r}"
        )

    pvalues = [as_float(row[pvalue_col]) for row in rows]
    fdr_values = bh_adjust(pvalues)
    found_symbols: set[str] = set()
    negative: List[Dict[str, object]] = []

    for source_row, fdr in zip(rows, fdr_values):
        name = source_row.get("name", "")
        components = motif_components(name)
        matched = sorted(components.intersection(curation))
        found_symbols.update(matched)
        change = as_float(source_row.get(change_col, ""))
        if not math.isfinite(change) or change >= 0:
            continue
        for symbol in matched:
            record: Dict[str, object] = {
                "study_id": config["study_id"],
                "experiment": label,
                "control": config["control"],
                "case": config["case"],
                **curation[symbol],
                "output_prefix": source_row.get("output_prefix", ""),
                "motif_name": name,
                "motif_id": source_row.get("motif_id", ""),
                "cluster": source_row.get("cluster", ""),
                "total_tfbs": source_row.get("total_tfbs", ""),
                "case_mean_score": source_row.get(f"{config['case']}_mean_score", ""),
                "case_bound": source_row.get(f"{config['case']}_bound", ""),
                "control_mean_score": source_row.get(f"{config['control']}_mean_score", ""),
                "control_bound": source_row.get(f"{config['control']}_bound", ""),
                "differential_binding_score": fmt(change),
                "pvalue": source_row.get(pvalue_col, ""),
                "fdr_bh": fmt(fdr),
                "highlighted": source_row.get(highlighted_col, ""),
                "source_change_column": change_col,
                "source_file": str(result_path.relative_to(ROOT)),
            }
            negative.append(record)

    negative.sort(
        key=lambda row: (
            row["curation_tier"],
            row["curation_symbol"],
            float(row["differential_binding_score"]),
            row["motif_id"],
        )
    )
    return negative, found_symbols


LONG_FIELDS = [
    "study_id",
    "experiment",
    "control",
    "case",
    "curation_symbol",
    "curation_tier",
    "repressor_class",
    "curation_context",
    "curation_rationale",
    "curation_source",
    "output_prefix",
    "motif_name",
    "motif_id",
    "cluster",
    "total_tfbs",
    "case_mean_score",
    "case_bound",
    "control_mean_score",
    "control_bound",
    "differential_binding_score",
    "pvalue",
    "fdr_bh",
    "highlighted",
    "source_change_column",
    "source_file",
]


def motif_matrix(rows_by_experiment: Mapping[str, List[Dict[str, object]]]) -> List[Dict[str, object]]:
    keyed: MutableMapping[Tuple[str, ...], Dict[str, object]] = {}
    base_fields = (
        "curation_symbol",
        "curation_tier",
        "repressor_class",
        "curation_context",
        "output_prefix",
        "motif_name",
        "motif_id",
    )
    for experiment, rows in rows_by_experiment.items():
        for row in rows:
            key = tuple(str(row[field]) for field in base_fields)
            out = keyed.setdefault(key, {field: row[field] for field in base_fields})
            out[f"{experiment}_negative_score"] = row["differential_binding_score"]
            out[f"{experiment}_pvalue"] = row["pvalue"]
            out[f"{experiment}_fdr_bh"] = row["fdr_bh"]
            out[f"{experiment}_highlighted"] = row["highlighted"]
            out[f"{experiment}_total_tfbs"] = row["total_tfbs"]
            out[f"{experiment}_cluster"] = row["cluster"]

    output = []
    for row in keyed.values():
        row["negative_in_both"] = str(
            bool(row.get("IFNb_negative_score")) and bool(row.get("IFNg_negative_score"))
        ).lower()
        output.append(row)
    output.sort(key=lambda row: (row["curation_tier"], row["curation_symbol"], row["motif_id"]))
    return output


def gene_matrix(
    rows_by_experiment: Mapping[str, List[Dict[str, object]]],
    curation: Mapping[str, Mapping[str, str]],
) -> List[Dict[str, object]]:
    grouped: Dict[str, Dict[str, List[Dict[str, object]]]] = defaultdict(lambda: defaultdict(list))
    for experiment, rows in rows_by_experiment.items():
        for row in rows:
            grouped[str(row["curation_symbol"])][experiment].append(row)

    output: List[Dict[str, object]] = []
    for symbol, by_experiment in grouped.items():
        row: Dict[str, object] = dict(curation[symbol])
        for experiment in EXPERIMENTS:
            candidates = by_experiment.get(experiment, [])
            if not candidates:
                continue
            best = min(candidates, key=lambda candidate: float(candidate["differential_binding_score"]))
            row[f"{experiment}_most_negative_score"] = best["differential_binding_score"]
            row[f"{experiment}_best_motif_name"] = best["motif_name"]
            row[f"{experiment}_best_motif_id"] = best["motif_id"]
            row[f"{experiment}_best_pvalue"] = best["pvalue"]
            row[f"{experiment}_best_fdr_bh"] = best["fdr_bh"]
            row[f"{experiment}_n_negative_motifs"] = len(candidates)
            row[f"{experiment}_any_highlighted"] = str(
                any(str(item["highlighted"]).lower() in {"true", "1", "yes"} for item in candidates)
            ).lower()
        row["negative_in_both"] = str(
            bool(row.get("IFNb_most_negative_score")) and bool(row.get("IFNg_most_negative_score"))
        ).lower()
        output.append(row)
    output.sort(key=lambda row: (row["curation_tier"], row["curation_symbol"]))
    return output


def main() -> int:
    curation = load_curation()
    rows_by_experiment: Dict[str, List[Dict[str, object]]] = {}
    coverage: Dict[str, set[str]] = {}

    for label, config in EXPERIMENTS.items():
        rows, found = extract_negative_rows(label, config, curation)
        rows_by_experiment[label] = rows
        coverage[label] = found
        write_tsv(OUTPUT_DIR / f"{label}_negative_repressor_binding_long.tsv", rows, LONG_FIELDS)

    motif_rows = motif_matrix(rows_by_experiment)
    motif_fields = [
        "curation_symbol",
        "curation_tier",
        "repressor_class",
        "curation_context",
        "output_prefix",
        "motif_name",
        "motif_id",
        "IFNb_negative_score",
        "IFNb_pvalue",
        "IFNb_fdr_bh",
        "IFNb_highlighted",
        "IFNb_total_tfbs",
        "IFNb_cluster",
        "IFNg_negative_score",
        "IFNg_pvalue",
        "IFNg_fdr_bh",
        "IFNg_highlighted",
        "IFNg_total_tfbs",
        "IFNg_cluster",
        "negative_in_both",
    ]
    write_tsv(OUTPUT_DIR / "negative_repressor_motif_matrix.tsv", motif_rows, motif_fields)
    write_tsv(
        OUTPUT_DIR / "shared_negative_repressor_motifs.tsv",
        (row for row in motif_rows if row["negative_in_both"] == "true"),
        motif_fields,
    )

    gene_rows = gene_matrix(rows_by_experiment, curation)
    gene_fields = [
        "curation_symbol",
        "curation_tier",
        "repressor_class",
        "curation_context",
        "IFNb_most_negative_score",
        "IFNb_best_motif_name",
        "IFNb_best_motif_id",
        "IFNb_best_pvalue",
        "IFNb_best_fdr_bh",
        "IFNb_n_negative_motifs",
        "IFNb_any_highlighted",
        "IFNg_most_negative_score",
        "IFNg_best_motif_name",
        "IFNg_best_motif_id",
        "IFNg_best_pvalue",
        "IFNg_best_fdr_bh",
        "IFNg_n_negative_motifs",
        "IFNg_any_highlighted",
        "negative_in_both",
        "curation_rationale",
        "curation_source",
    ]
    write_tsv(OUTPUT_DIR / "negative_repressor_gene_matrix.tsv", gene_rows, gene_fields)

    coverage_rows = []
    for symbol, metadata in sorted(curation.items()):
        coverage_rows.append(
            {
                **metadata,
                "IFNb_motif_present": str(symbol in coverage["IFNb"]).lower(),
                "IFNb_has_negative_motif": str(
                    any(row["curation_symbol"] == symbol for row in rows_by_experiment["IFNb"])
                ).lower(),
                "IFNg_motif_present": str(symbol in coverage["IFNg"]).lower(),
                "IFNg_has_negative_motif": str(
                    any(row["curation_symbol"] == symbol for row in rows_by_experiment["IFNg"])
                ).lower(),
            }
        )
    write_tsv(
        OUTPUT_DIR / "curated_repressor_coverage.tsv",
        coverage_rows,
        [
            "curation_symbol",
            "curation_tier",
            "repressor_class",
            "curation_context",
            "IFNb_motif_present",
            "IFNb_has_negative_motif",
            "IFNg_motif_present",
            "IFNg_has_negative_motif",
            "curation_rationale",
            "curation_source",
        ],
    )

    shared_motifs = sum(row["negative_in_both"] == "true" for row in motif_rows)
    shared_genes = sum(row["negative_in_both"] == "true" for row in gene_rows)
    readme = f"""# Microglia inflammatory negative-repressor matrices

These files implement step 3 of the microglia inflammatory ATAC-seq analysis.
They retain curated repressor motifs with **negative TOBIAS BINDetect change**.

## Contrast direction

- `IFNb`: stimulated IFN-beta treatment minus resting/no IFN-beta.
- `IFNg`: IFNg exposed minus untreated.

Thus, every populated score in the negative-score matrices is below zero and
means lower predicted motif occupancy after inflammatory stimulation.

## Outputs

- `IFNb_negative_repressor_binding_long.tsv`: {len(rows_by_experiment['IFNb'])} negative curated motif/repressor rows.
- `IFNg_negative_repressor_binding_long.tsv`: {len(rows_by_experiment['IFNg'])} negative curated motif/repressor rows.
- `negative_repressor_motif_matrix.tsv`: aligned motif-level IFN-beta/IFN-gamma matrix; positive scores are omitted.
- `shared_negative_repressor_motifs.tsv`: {shared_motifs} motif rows negative in both experiments.
- `negative_repressor_gene_matrix.tsv`: repressor-level summary using the most negative motif per experiment; {shared_genes} repressors are negative in both.
- `curated_repressor_coverage.tsv`: distinguishes absent motifs from present motifs without negative change.
- `volcano_IFNb_negative_repressors.pdf/.png`: IFN-beta BINDetect volcano.
- `volcano_IFNg_negative_repressors.pdf/.png`: IFN-gamma BINDetect volcano.
- `volcano_IFNb_IFNg_negative_repressors_combined.pdf/.png`: two-panel comparison.

`fdr_bh` is Benjamini-Hochberg adjusted across every motif tested in that
experiment. `highlighted` is TOBIAS's native BINDetect highlight flag. No
significance or effect-size cutoff beyond `change < 0` was imposed.

Two curation tiers are kept separate: established literature-backed repressors
and contextual candidates from the project manuscript curation.

Regenerate the volcano plots with:

```bash
MPLCONFIGDIR=/scratch/codex-mpl-microglia-repressors \\
  .venv_viz/bin/python scripts/plot_microglia_negative_repressor_volcano.py
```
"""
    (OUTPUT_DIR / "README.md").write_text(readme)

    print(f"Wrote outputs to {OUTPUT_DIR}")
    print(f"IFNb negative rows: {len(rows_by_experiment['IFNb'])}")
    print(f"IFNg negative rows: {len(rows_by_experiment['IFNg'])}")
    print(f"Shared negative motifs: {shared_motifs}")
    print(f"Shared negative repressors: {shared_genes}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
