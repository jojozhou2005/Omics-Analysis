#!/usr/bin/env python3
"""Build unfiltered endothelial BINDetect effect-size and p-value matrices."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "archive/deliverables_legacy_2026-09-27/intermediate_tobias/endothelial_tobias_matrices"
OUT = SOURCE / "Endothelial_cell_all_TF_condition_statistics"


def clean_condition(value: str) -> str:
    replacements = {
        "Control": "Control",
        "control": "Control",
        "negative_control": "NegCtrl",
        "Tnfa": "TNFa",
        "Simvastatin_12h": "Simvastatin12h",
        "Simvastatin_24h": "Simvastatin24h",
        "Simvastatin_72h": "Simvastatin72h",
        "PBS_72h": "PBS72h",
        "PBS_72h_W48h": "PBS72hW48h",
        "Day_0": "Day0",
        "Day_9": "Day9",
        "Day_16": "Day16",
        "Day_44": "Day44",
        "Day_9_Forced_expression_of_FOXA3_HNF1A_and_HNF6": "Day9_FOXA3+HNF1A+HNF6",
        "Day_16_Forced_expression_of_FOXA3_HNF1A_and_HNF6": "Day16_FOXA3+HNF1A+HNF6",
        "Forced_expression_of_FOXA3_HNF1A_and_HNF6_Day_44": "Day44_FOXA3+HNF1A+HNF6",
        "Day_9_with_or_without_CHIR99021": "Day9_CHIR99021",
        "Day_16_with_or_without_CHIR99021": "Day16_CHIR99021",
        "Day_44_with_or_without_CHIR99021": "Day44_CHIR99021",
        "IL6_72h": "IL6_72h",
        "IL6_72h_W48h": "IL6_72hW48h",
        "siRNA_against_ZBTB16": "siZBTB16",
    }
    return replacements.get(value, value.replace(" ", "_"))


def parse_available(path: Path) -> tuple[str, str, str]:
    study_dir = path.relative_to(SOURCE).parts[0]
    study_ids = [part for part in study_dir.split("_") if part.startswith("GSE")]
    study = "+".join(study_ids)
    parent = path.parent.name

    if study == "GSE273205":
        control, case = "Control", "IL1b+TGFb"
    elif study == "GSE303574":
        control, case = "NegCtrl", "siZBTB16"
    elif parent.startswith("iBET151_"):
        control, case = "DMSO", "iBET151+TNFa"
    elif parent.startswith("iBET152_"):
        control, case = "DMSO", "iBET152+TNFa"
    else:
        suffix = parent.split("Endothelial_cell__", 1)[1]
        control_raw, case_raw = suffix.split("__", 1)
        control, case = clean_condition(control_raw), clean_condition(case_raw)
    return study, control, case


def planned_comparisons() -> list[dict[str, str]]:
    # These four study-pair entries have no packaged BINDetect result. All other
    # planned comparisons are discovered from their unfiltered result file.
    return [
        {"study": "GSE212880", "control": "Control", "case": "Simvastatin72h"},
        {"study": "GSE212880", "control": "Diabetic", "case": "Simvastatin72h"},
        {"study": "GSE212880", "control": "Simvastatin12h", "case": "Simvastatin72h"},
        {"study": "GSE212880", "control": "Simvastatin24h", "case": "Simvastatin72h"},
    ]


def write_tsv(path: Path, header: list[str], rows) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main() -> None:
    result_paths = sorted(SOURCE.glob("Endothelial_cell_*/**/bindetect_results.txt"))
    records: dict[str, dict[str, dict[str, str]]] = {}
    metadata: dict[str, list[str]] = {}
    comparisons: dict[str, dict[str, str]] = {}

    for path in result_paths:
        study, control, case = parse_available(path)
        comparison = f"Endothelial__{control}__{case}"
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            change_col = next(col for col in reader.fieldnames or [] if col.endswith("_change"))
            pvalue_col = next(col for col in reader.fieldnames or [] if col.endswith("_pvalue"))
            highlighted_col = next(col for col in reader.fieldnames or [] if col.endswith("_highlighted"))
            rows = list(reader)
        comparisons[comparison] = {
            "study": study,
            "control": control,
            "case": case,
            "available": "yes",
            "source": str(path.relative_to(ROOT)),
            "change_column": change_col,
            "pvalue_column": pvalue_col,
            "n_tf_motifs": str(len(rows)),
        }
        for row in rows:
            key = row["output_prefix"]
            current_meta = [row[x] for x in ("name", "motif_id")]
            if key in metadata and metadata[key] != current_meta:
                raise ValueError(f"Metadata mismatch for {key} in {path}")
            metadata[key] = current_meta
            records.setdefault(key, {})[comparison] = {
                "effect_size": row[change_col],
                "pvalue": row[pvalue_col],
                "highlighted": row[highlighted_col],
                "total_tfbs": row["total_tfbs"],
                "cluster": row["cluster"],
            }

    for item in planned_comparisons():
        comparison = f"Endothelial__{item['control']}__{item['case']}"
        comparisons.setdefault(
            comparison,
            {
                **item,
                "available": "no",
                "source": "",
                "change_column": "",
                "pvalue_column": "",
                "n_tf_motifs": "0",
            },
        )

    comparison_ids = sorted(comparisons)
    tf_ids = sorted(metadata)
    OUT.mkdir(parents=True, exist_ok=True)
    base_header = ["output_prefix", "TF_name", "motif_id"]

    def matrix_rows(metric: str):
        for tf_id in tf_ids:
            yield [tf_id, *metadata[tf_id], *[records.get(tf_id, {}).get(c, {}).get(metric, "NA") for c in comparison_ids]]

    write_tsv(OUT / "Endothelial_TF_effect_size_matrix.tsv", base_header + comparison_ids, matrix_rows("effect_size"))
    write_tsv(OUT / "Endothelial_TF_pvalue_matrix.tsv", base_header + comparison_ids, matrix_rows("pvalue"))

    paired_header = base_header.copy()
    for comparison in comparison_ids:
        paired_header.extend([f"{comparison}__effect_size", f"{comparison}__pvalue"])
    paired_rows = []
    for tf_id in tf_ids:
        row = [tf_id, *metadata[tf_id]]
        for comparison in comparison_ids:
            values = records.get(tf_id, {}).get(comparison, {})
            row.extend([values.get("effect_size", "NA"), values.get("pvalue", "NA")])
        paired_rows.append(row)
    write_tsv(OUT / "Endothelial_TF_effect_size_and_pvalue_matrix.tsv", paired_header, paired_rows)

    long_rows = []
    for comparison in comparison_ids:
        info = comparisons[comparison]
        if info["available"] != "yes":
            continue
        for tf_id in tf_ids:
            value = records[tf_id][comparison]
            long_rows.append(
                [
                    info["study"], comparison, info["control"], info["case"], tf_id,
                    *metadata[tf_id], value["cluster"], value["total_tfbs"], value["effect_size"], value["pvalue"], value["highlighted"],
                ]
            )
    write_tsv(
        OUT / "Endothelial_TF_condition_statistics_long.tsv",
        ["study_id", "comparison", "control", "case", *base_header, "cluster", "total_tfbs", "effect_size", "pvalue", "highlighted"],
        long_rows,
    )

    manifest_rows = []
    for comparison in comparison_ids:
        info = comparisons[comparison]
        manifest_rows.append(
            [comparison, info["study"], info["control"], info["case"], info["available"],
             info["n_tf_motifs"], info["change_column"], info["pvalue_column"], info["source"]]
        )
    write_tsv(
        OUT / "comparison_manifest.tsv",
        ["comparison", "study_id", "control", "case", "TOBIAS_result_available", "n_tf_motifs",
         "source_change_column", "source_pvalue_column", "source_file"],
        manifest_rows,
    )

    readme = f"""# Endothelial TOBIAS TF statistics matrices

Unfiltered BINDetect statistics for all endothelial comparisons listed in the packaged studies.

- `Endothelial_TF_effect_size_matrix.tsv`: {len(tf_ids)} TF motif rows x {len(comparison_ids)} planned comparisons.
- `Endothelial_TF_pvalue_matrix.tsv`: matching raw TOBIAS/BINDetect p-values.
- `Endothelial_TF_effect_size_and_pvalue_matrix.tsv`: paired effect-size and p-value columns in one wide table.
- `Endothelial_TF_condition_statistics_long.tsv`: one row per TF motif and completed comparison, including `highlighted`.
- `comparison_manifest.tsv`: source columns/files and availability for every planned comparison.

The effect size is the source BINDetect `*_change` value (case relative to control). No significance filtering or multiple-testing adjustment was applied. Comparisons without a completed `bindetect_results.txt` are retained as `NA` columns in the wide matrices and excluded from the long table.
"""
    (OUT / "README.md").write_text(readme)


if __name__ == "__main__":
    main()
