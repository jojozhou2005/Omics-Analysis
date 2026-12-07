#!/usr/bin/env python3
"""Merge TOBIAS TF-CRE matrices across perturbations for one cell type."""

import argparse
import re
from pathlib import Path
from typing import List

import pandas as pd


BED_COLS = ["chr", "start", "end"]
DEFAULT_PATTERN = "TFBSlog2FCsum*_sigTF_dfTF-dfCRE.txt"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Merge postprocessed TOBIAS TF-CRE matrices across perturbations in one "
            "cell-type deliverables directory. The default output is a compact "
            "perturbation x TF count matrix. Use --edges when you need every "
            "individual CRE-TF hit."
        )
    )
    p.add_argument(
        "--celltype-dir",
        type=Path,
        required=True,
        help="Directory such as deliverables/endothelial_tobias_matrices.",
    )
    p.add_argument(
        "--outdir",
        type=Path,
        required=True,
        help="Output directory for merged files.",
    )
    p.add_argument(
        "--pattern",
        default=DEFAULT_PATTERN,
        help=f"Matrix filename glob under postprocess/ directories (default: {DEFAULT_PATTERN}).",
    )
    p.add_argument(
        "--fill",
        type=float,
        default=0.0,
        help="Fill value for missing cells in optional wide output (default: 0).",
    )
    p.add_argument(
        "--wide",
        action="store_true",
        help="Also write a wide CRE x perturbation__TF matrix. This may be very large.",
    )
    p.add_argument(
        "--edges",
        action="store_true",
        help="Also write one row per binary CRE-TF hit. This can be several GB.",
    )
    p.add_argument(
        "--directional-edges",
        action="store_true",
        help=(
            "Also write one row per binary CRE-TF hit from the direction-specific "
            "sigUPTF and sigDWTF matrices, preserving UP/DOWN direction."
        ),
    )
    return p.parse_args()


def sanitize_label(label: str) -> str:
    label = re.sub(r"/postprocess/.*$", "", label)
    label = re.sub(r"[^A-Za-z0-9_.+-]+", "_", label.strip("/"))
    return re.sub(r"_+", "_", label).strip("_")


def discover_matrices(celltype_dir: Path, pattern: str) -> List[Path]:
    return sorted(celltype_dir.glob(f"**/postprocess/{pattern}"))


def matrix_label(celltype_dir: Path, matrix_path: Path) -> str:
    rel = matrix_path.relative_to(celltype_dir).as_posix()
    return sanitize_label(rel)


def read_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    missing = [c for c in BED_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"{path} is missing expected columns: {', '.join(missing)}")
    df["start"] = pd.to_numeric(df["start"], errors="raise").astype(int)
    df["end"] = pd.to_numeric(df["end"], errors="raise").astype(int)
    return df


def matrix_to_edges(df: pd.DataFrame, perturbation: str) -> pd.DataFrame:
    keep = matrix_to_binary_hits(df)
    stacked = keep.astype("int8").where(keep).stack().dropna()
    stacked.index = stacked.index.set_names(["cre_id", "tf"])
    edges = stacked.rename("value").reset_index()
    edges["value"] = edges["value"].astype("int8")
    coords = df.loc[edges["cre_id"], BED_COLS].reset_index(drop=True)
    edges = pd.concat([edges, coords], axis=1)
    edges.insert(4, "perturbation", perturbation)
    return edges[["cre_id", "chr", "start", "end", "perturbation", "tf", "value"]]


def matrix_to_directional_edges(
    df: pd.DataFrame,
    perturbation: str,
    direction: str,
) -> pd.DataFrame:
    edges = matrix_to_edges(df, perturbation)
    edges.insert(4, "direction", direction)
    return edges[["perturbation", "direction", "tf", "cre_id", "chr", "start", "end", "value"]]


def matrix_to_binary_hits(df: pd.DataFrame) -> pd.DataFrame:
    value_cols = [c for c in df.columns if c not in BED_COLS]
    values = df[value_cols].apply(lambda s: pd.to_numeric(s, errors="coerce")).fillna(0)
    return values.eq(1)


def matrix_to_wide(df: pd.DataFrame, perturbation: str) -> pd.DataFrame:
    out = df.copy()
    value_cols = [c for c in out.columns if c not in BED_COLS]
    rename = {c: f"{perturbation}__{c}" for c in value_cols}
    return out.rename(columns=rename)


def main() -> None:
    args = parse_args()
    celltype_dir = args.celltype_dir.resolve()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    paths = discover_matrices(celltype_dir, args.pattern)
    if not paths:
        raise SystemExit(f"No matrices found under {celltype_dir} with pattern {args.pattern!r}")

    manifest_rows = []
    tf_count_rows = []
    wide_tables = []
    long_path = outdir / "merged_tf_cre_edges.long.tsv"
    if args.edges and long_path.exists():
        long_path.unlink()

    for path in paths:
        perturbation = matrix_label(celltype_dir, path)
        df = read_matrix(path)
        value_cols = [c for c in df.columns if c not in BED_COLS]
        hits = matrix_to_binary_hits(df)
        tf_counts = hits.sum(axis=0).astype(int)
        tf_count_row = {"perturbation": perturbation}
        tf_count_row.update(tf_counts.to_dict())
        tf_count_rows.append(tf_count_row)
        nonzero_edges = int(tf_counts.sum())
        if args.edges:
            edges = matrix_to_edges(df, perturbation)
            edges.to_csv(long_path, sep="\t", index=False, mode="a", header=not long_path.exists())
        if args.wide:
            wide_tables.append(matrix_to_wide(df, perturbation))
        manifest_rows.append(
            {
                "perturbation": perturbation,
                "matrix": str(path),
                "cre_rows": df.shape[0],
                "tf_columns": len(value_cols),
                "nonzero_edges": nonzero_edges,
            }
        )
        print(
            f"[merge] {perturbation}: {df.shape[0]} CREs, "
            f"{len(value_cols)} TFs, {nonzero_edges} nonzero edges"
        )

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(outdir / "merged_manifest.tsv", sep="\t", index=False)
    tf_counts = pd.DataFrame(tf_count_rows).fillna(0)
    value_cols = [c for c in tf_counts.columns if c != "perturbation"]
    tf_counts[value_cols] = tf_counts[value_cols].astype(int)
    tf_counts.to_csv(outdir / "merged_perturbation_by_tf_counts.tsv", sep="\t", index=False)
    print(f"[merge] wrote {outdir / 'merged_perturbation_by_tf_counts.tsv'}")
    if args.edges:
        print(f"[merge] wrote {long_path}")

    if args.wide:
        wide = None
        for table in wide_tables:
            if wide is None:
                wide = table
            else:
                wide = wide.join(table.drop(columns=BED_COLS), how="outer")
                wide[BED_COLS] = wide[BED_COLS].combine_first(table[BED_COLS])
        assert wide is not None
        wide = wide[BED_COLS + [c for c in wide.columns if c not in BED_COLS]]
        wide = wide.fillna(args.fill)
        wide.to_csv(outdir / "merged_tf_cre_matrix.wide.tsv", sep="\t")
        print(f"[merge] wrote {outdir / 'merged_tf_cre_matrix.wide.tsv'}")

    if args.directional_edges:
        write_directional_edges(celltype_dir, outdir)

    print(f"[merge] wrote {outdir / 'merged_manifest.tsv'}")


def write_directional_edges(celltype_dir: Path, outdir: Path) -> None:
    directional_specs = [
        ("UP", "TFBSlog2FCsum*_sigUPTF_dfTF-dfCRE.txt"),
        ("DOWN", "TFBSlog2FCsum*_sigDWTF_dfTF-dfCRE.txt"),
    ]
    outpath = outdir / "differential_TF_CRE_edges_by_perturbation.tsv"
    manifest_path = outdir / "differential_TF_CRE_edges_manifest.tsv"
    if outpath.exists():
        outpath.unlink()

    manifest_rows = []
    for direction, pattern in directional_specs:
        for path in discover_matrices(celltype_dir, pattern):
            perturbation = matrix_label(celltype_dir, path)
            df = read_matrix(path)
            edges = matrix_to_directional_edges(df, perturbation, direction)
            edges.to_csv(outpath, sep="\t", index=False, mode="a", header=not outpath.exists())
            manifest_rows.append(
                {
                    "perturbation": perturbation,
                    "direction": direction,
                    "matrix": str(path),
                    "cre_rows": df.shape[0],
                    "tf_columns": len([c for c in df.columns if c not in BED_COLS]),
                    "nonzero_edges": len(edges),
                }
            )
            print(
                f"[edges] {direction} {perturbation}: "
                f"{len(edges)} binary TF-CRE edges"
            )

    if not manifest_rows:
        print("[edges] no direction-specific matrices found")
        return

    pd.DataFrame(manifest_rows).to_csv(manifest_path, sep="\t", index=False)
    print(f"[edges] wrote {outpath}")
    print(f"[edges] wrote {manifest_path}")


if __name__ == "__main__":
    main()
