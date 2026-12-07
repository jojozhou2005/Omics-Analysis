#!/usr/bin/env python3
from __future__ import annotations

import re
import shutil
from pathlib import Path


ROOT = Path("/projectnb/cepinet/users/joeisgod/ATAC_pipeline")
BATCH_ROOT = ROOT / "batch" / "Microglia"
DELIVERABLES_ROOT = (
    ROOT / "archive/deliverables_legacy_2026-09-27/intermediate_tobias/microglia_tobias_matrices"
)
QC_SNAPSHOT_NAME = "qc_from_batch_2026-08-04"
TIMESTAMP_RE = re.compile(r"^(Microglia_GSE\d+)_(\d{14})_(.+?)(?:_Done|_qc_review)?$")


def normalize_label(value: str) -> str:
    value = value.strip().replace(" ", "_").replace("/", "_")
    value = re.sub(r"[^A-Za-z0-9._+-]+", "_", value)
    value = re.sub(r"_+", "_", value)
    return value.strip("_") or "value"


def study_deliverable_name(batch_name: str) -> str:
    match = TIMESTAMP_RE.match(batch_name)
    if match:
        return f"{match.group(1)}_{match.group(3)}"
    cleaned = re.sub(r"_(?:Done|qc_review)$", "", batch_name)
    return re.sub(r"_\d{14}_", "_", cleaned, count=1)


def ensure_clean_dir(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def copy_file_if_exists(src: Path, dst: Path) -> None:
    if src.is_file():
        shutil.copy2(src, dst)


def copy_tree_if_exists(src: Path, dst: Path) -> None:
    if src.is_dir():
        shutil.copytree(src, dst, dirs_exist_ok=True)


def load_pairs(path: Path) -> list[tuple[str, str, str]]:
    rows: list[tuple[str, str, str]] = []
    if not path.is_file():
        return rows
    with path.open() as handle:
        header = handle.readline()
        if not header:
            return rows
        for line in handle:
            study_id, condition_1, condition_2 = line.rstrip("\n").split("\t")
            rows.append((study_id, condition_1, condition_2))
    return rows


def resolve_bindetect_source_dir(
    by_study_root: Path,
    study_id: str,
    condition_1: str,
    condition_2: str,
    total_pairs: int,
) -> Path | None:
    bindetect_root = by_study_root / study_id / "BINDetect"
    if not bindetect_root.is_dir():
        return None

    norm_c1 = normalize_label(condition_1)
    norm_c2 = normalize_label(condition_2)
    candidates = [
        bindetect_root / f"Microglia_control_{norm_c2}_{study_id}",
        bindetect_root / f"{norm_c2}_vs_{norm_c1}",
    ]
    for candidate in candidates:
        if candidate.is_dir():
            return candidate

    if total_pairs == 1 and (bindetect_root / "bindetect_results.txt").is_file():
        return bindetect_root

    for child in sorted(bindetect_root.iterdir()):
        if not child.is_dir():
            continue
        name = child.name
        if norm_c2 in name and norm_c1 in name and (child / "bindetect_results.txt").is_file():
            return child

    return None


def copy_bindetect_outputs(batch_dir: Path, deliverable_dir: Path) -> None:
    study_pairs = load_pairs(batch_dir / "study_pairs.tsv")
    if not study_pairs:
        return

    by_study_root = batch_dir / "tobias" / "by_study"
    if not by_study_root.is_dir():
        return

    matrices_dir = deliverable_dir / "500bp_matrices"
    matrices_dir.mkdir(exist_ok=True)
    total_pairs = len(study_pairs)

    for study_id, condition_1, condition_2 in study_pairs:
        source_dir = resolve_bindetect_source_dir(
            by_study_root, study_id, condition_1, condition_2, total_pairs
        )
        if source_dir is None:
            continue

        comparison_name = (
            f"Microglia__{normalize_label(condition_1)}__{normalize_label(condition_2)}"
        )
        comparison_dir = deliverable_dir / comparison_name
        comparison_dir.mkdir(exist_ok=True)

        for pattern in (
            "bindetect_results.txt",
            "bindetect_results.xlsx",
            "bindetect_figures.pdf",
            "bindetect_*.html",
            "bindetect_distances.txt",
        ):
            for src in source_dir.glob(pattern):
                if src.is_file():
                    shutil.copy2(src, comparison_dir / src.name)

        postprocess_dir = source_dir / "postprocess"
        if postprocess_dir.is_dir():
            dest_postprocess_dir = comparison_dir / "postprocess"
            copy_tree_if_exists(postprocess_dir, dest_postprocess_dir)
            for src in sorted(postprocess_dir.iterdir()):
                if src.is_file():
                    shutil.copy2(src, matrices_dir / src.name)

    if not any(matrices_dir.iterdir()):
        matrices_dir.rmdir()


def package_study(batch_dir: Path) -> Path:
    deliverable_dir = DELIVERABLES_ROOT / study_deliverable_name(batch_dir.name)
    ensure_clean_dir(deliverable_dir)

    copy_file_if_exists(batch_dir / "samples.tsv", deliverable_dir / "samples.tsv")
    copy_file_if_exists(batch_dir / "study_pairs.tsv", deliverable_dir / "study_pairs.tsv")
    copy_tree_if_exists(batch_dir / "qc", deliverable_dir / QC_SNAPSHOT_NAME)
    copy_bindetect_outputs(batch_dir, deliverable_dir)
    return deliverable_dir


def main() -> None:
    DELIVERABLES_ROOT.mkdir(parents=True, exist_ok=True)
    packaged: list[Path] = []
    for batch_dir in sorted(p for p in BATCH_ROOT.iterdir() if p.is_dir()):
        packaged.append(package_study(batch_dir))
    for path in packaged:
        print(path)


if __name__ == "__main__":
    main()
