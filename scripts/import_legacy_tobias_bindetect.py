#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


COMMON_BINDTECT_COLUMNS = ["output_prefix", "name", "motif_id", "cluster", "total_tfbs"]


@dataclass(frozen=True)
class DatasetRow:
    cell_type: str
    study_id: str
    batch_subdir: str
    source_bindetect_dir: Path
    source_label: str


def slug(value: str) -> str:
    cleaned = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in value.strip())
    return cleaned.strip("._-") or "value"


def comparison_label(cell_type: str, study_id: str, perturbation: str) -> str:
    return f"{cell_type}_control_{slug(perturbation)}_{study_id}"


def pair_perturbation_name(
    treated_counts: dict[str, int],
    condition_1: str,
    condition_2: str,
) -> str:
    if treated_counts.get(condition_2, 0) > 1:
        return f"{condition_2}_vs_{condition_1}"
    return condition_2


def read_manifest(path: Path) -> list[DatasetRow]:
    rows: list[DatasetRow] = []
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"cell_type", "study_id", "batch_subdir", "source_bindetect_dir", "source_label"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing required columns {sorted(missing)!r}")
        for raw in reader:
            rows.append(
                DatasetRow(
                    cell_type=str(raw["cell_type"]).strip(),
                    study_id=str(raw["study_id"]).strip(),
                    batch_subdir=str(raw["batch_subdir"]).strip(),
                    source_bindetect_dir=Path(str(raw["source_bindetect_dir"]).strip()).resolve(),
                    source_label=str(raw["source_label"]).strip(),
                )
            )
    return rows


def ordered_conditions(df: pd.DataFrame) -> list[str]:
    out: list[str] = []
    for col in df.columns:
        if col.endswith("_mean_score"):
            out.append(col[: -len("_mean_score")])
    return out


def available_pairs(df: pd.DataFrame, conditions: list[str]) -> list[tuple[str, str]]:
    pairs: list[tuple[str, str]] = []
    for i, c1 in enumerate(conditions):
        for c2 in conditions[i + 1 :]:
            if f"{c1}_{c2}_change" in df.columns:
                pairs.append((c1, c2))
    return pairs


def ensure_symlink(src: Path, dst: Path) -> None:
    if dst.is_symlink() or dst.exists():
        return
    os.symlink(src, dst)


def write_import_note(
    path: Path,
    *,
    dataset: DatasetRow,
    pair: tuple[str, str] | None = None,
    label: str | None = None,
) -> None:
    lines = [
        f"source_bindetect_dir\t{dataset.source_bindetect_dir}",
        f"source_label\t{dataset.source_label}",
    ]
    if pair is not None:
        lines.extend(
            [
                f"condition_1\t{pair[0]}",
                f"condition_2\t{pair[1]}",
                f"comparison_label\t{label or comparison_label(dataset.cell_type, dataset.study_id, pair[1])}",
            ]
        )
    else:
        lines.append("status\tcontrol_only_no_differential_contrast")
    path.write_text("\n".join(lines) + "\n")


def import_study(
    batch_root: Path,
    datasets: list[DatasetRow],
    merge_rows: dict[str, list[tuple[str, Path, Path]]],
) -> dict[str, object]:
    if not datasets:
        raise ValueError("datasets must not be empty")
    dataset0 = datasets[0]
    for item in datasets[1:]:
        if item.cell_type != dataset0.cell_type or item.study_id != dataset0.study_id:
            raise ValueError("all grouped datasets must share cell_type and study_id")

    batch_dir = (batch_root / dataset0.batch_subdir).resolve()
    batch_dir.mkdir(parents=True, exist_ok=True)

    study_pairs_path = batch_dir / "study_pairs.tsv"
    by_study_dir = batch_dir / "tobias" / "by_study" / dataset0.study_id
    bindetect_root = by_study_dir / "BINDetect"
    bindetect_root.mkdir(parents=True, exist_ok=True)
    study_rows = ["study_id\tcondition_1\tcondition_2"]
    created: list[str] = []
    source_notes = [
        "source_label\tsource_bindetect_dir",
    ]
    control_only_count = 0
    all_pairs: list[tuple[str, str]] = []
    pair_rows: list[tuple[DatasetRow, pd.DataFrame, list[Path], tuple[str, str]]] = []
    for dataset in datasets:
        source_notes.append(f"{dataset.source_label}\t{dataset.source_bindetect_dir}")
        results_path = dataset.source_bindetect_dir / "bindetect_results.txt"
        if not results_path.is_file():
            raise FileNotFoundError(f"Missing bindetect_results.txt: {results_path}")
        df = pd.read_csv(results_path, sep="\t")
        conditions = ordered_conditions(df)
        pairs = available_pairs(df, conditions)
        child_dirs = sorted(
            child for child in dataset.source_bindetect_dir.iterdir() if child.is_dir()
        )

        if not pairs:
            control_only_dir = bindetect_root / f"control_only_{slug(dataset.source_label)}"
            control_only_dir.mkdir(parents=True, exist_ok=True)
            for child in child_dirs:
                ensure_symlink(child, control_only_dir / child.name)
            write_import_note(control_only_dir / "IMPORT_SOURCE.tsv", dataset=dataset, pair=None)
            control_only_count += 1
            continue

        for c1, c2 in pairs:
            all_pairs.append((c1, c2))
            pair_rows.append((dataset, df, child_dirs, (c1, c2)))

    treated_counts: dict[str, int] = defaultdict(int)
    for _, c2 in all_pairs:
        treated_counts[c2] += 1

    for dataset, df, child_dirs, (c1, c2) in pair_rows:
        comparison_dir = bindetect_root / f"{slug(c2)}_vs_{slug(c1)}"
        comparison_dir.mkdir(parents=True, exist_ok=True)

        selected_cols = [col for col in COMMON_BINDTECT_COLUMNS if col in df.columns]
        selected_cols.extend(
            col
            for col in (
                f"{c1}_mean_score",
                f"{c1}_bound",
                f"{c2}_mean_score",
                f"{c2}_bound",
                f"{c1}_{c2}_change",
                f"{c1}_{c2}_pvalue",
                f"{c1}_{c2}_highlighted",
            )
            if col in df.columns
        )
        filtered = df.loc[:, selected_cols].copy()
        filtered.to_csv(comparison_dir / "bindetect_results.txt", sep="\t", index=False)

        for child in child_dirs:
            ensure_symlink(child, comparison_dir / child.name)
        perturbation = pair_perturbation_name(treated_counts, c1, c2)
        label = comparison_label(dataset0.cell_type, dataset0.study_id, perturbation)
        write_import_note(
            comparison_dir / "IMPORT_SOURCE.tsv",
            dataset=dataset,
            pair=(c1, c2),
            label=label,
        )

        study_rows.append(f"{dataset0.study_id}\t{c1}\t{c2}")
        matrix_path = comparison_dir / "postprocess" / f"TFBSlog2FCsum_{label}_500bpBins.txt"
        direction_path = comparison_dir / "postprocess" / f"TF_direction_{label}.txt"
        merge_rows[dataset0.cell_type].append((label, matrix_path, direction_path))
        created.append(f"{c2}_vs_{c1}")

    study_pairs_path.write_text("\n".join(study_rows) + "\n")
    (batch_dir / "IMPORT_SOURCES.tsv").write_text("\n".join(source_notes) + "\n")
    status = "control_only" if not created else "differential"
    return {
        "batch_dir": batch_dir,
        "study_pairs": len(created),
        "status": status,
        "comparisons": created,
        "control_only_sources": control_only_count,
    }


def write_merge_manifests(
    batch_root: Path,
    merge_rows: dict[str, list[tuple[str, Path, Path]]],
) -> None:
    for cell_type, rows in merge_rows.items():
        out_path = batch_root / cell_type / "merge_inputs.tsv"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w") as handle:
            handle.write("label\tmatrix_path\tdirection_path\n")
            for label, matrix_path, direction_path in rows:
                handle.write(f"{label}\t{matrix_path}\t{direction_path}\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Import legacy TOBIAS BINDetect folders into local batch layout."
    )
    parser.add_argument("--manifest", type=Path, required=True, help="TSV manifest path.")
    parser.add_argument(
        "--batch-root",
        type=Path,
        required=True,
        help="Parent directory for local ATAC batch folders.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    manifest = args.manifest.resolve()
    batch_root = args.batch_root.resolve()
    batch_root.mkdir(parents=True, exist_ok=True)

    merge_rows: dict[str, list[tuple[str, Path, Path]]] = defaultdict(list)
    summary_rows: list[dict[str, object]] = []
    grouped: dict[tuple[str, str, str], list[DatasetRow]] = defaultdict(list)
    for dataset in read_manifest(manifest):
        grouped[(dataset.cell_type, dataset.study_id, dataset.batch_subdir)].append(dataset)

    for datasets in grouped.values():
        dataset0 = datasets[0]
        summary = import_study(batch_root, datasets, merge_rows)
        summary_rows.append(
            {
                "cell_type": dataset0.cell_type,
                "study_id": dataset0.study_id,
                "batch_dir": str(summary["batch_dir"]),
                "status": summary["status"],
                "study_pairs": summary["study_pairs"],
                "comparisons": ",".join(summary["comparisons"]),
                "control_only_sources": summary["control_only_sources"],
                "source_bindetect_dir": ",".join(str(item.source_bindetect_dir) for item in datasets),
            }
        )

    write_merge_manifests(batch_root, merge_rows)
    pd.DataFrame(summary_rows).to_csv(
        batch_root / "import_legacy_tobias_summary.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    main()
