#!/usr/bin/env python3
"""Find direction-consistent TF-CRE pairs shared across inflammatory cell types.

The input matrices are the optional TOBIAS postprocess
``*_sig{UP,DW}TF_dfTF-dfCRE.txt`` files.  A value of one means that the TF is
globally significant in BINDetect and that the 500-bp CRE is in the extreme
directional decile for that TF.  Missing values are not treated as zero.

This first-pass inflammation panel intentionally contains only direct,
untreated/vehicle-to-cytokine comparisons.  Cell type is the replication unit:
multiple endothelial comparisons increase within-cell-type support but never
count as additional cell types.
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class Contrast:
    cell_type: str
    contrast: str
    up: str
    down: str


RELATIVE_CONTRASTS = (
    Contrast(
        "Endothelial_cell",
        "GSE267477_CTRL1_EGM_to_HIT1_IFN",
        "endothelial_tobias_matrices/Endothelial_cell_GSE267477_HIT_IFN_TNF/500bp_matrices/"
        "TFBSlog2FCsum_GSE267477_Endothelial_cell__CTRL1_EGM__HIT1_IFN_500bpBins_sigUPTF_dfTF-dfCRE.txt",
        "endothelial_tobias_matrices/Endothelial_cell_GSE267477_HIT_IFN_TNF/500bp_matrices/"
        "TFBSlog2FCsum_GSE267477_Endothelial_cell__CTRL1_EGM__HIT1_IFN_500bpBins_sigDWTF_dfTF-dfCRE.txt",
    ),
    Contrast(
        "Endothelial_cell",
        "GSE267477_CTRL1_EGM_to_HIT1_TNF",
        "endothelial_tobias_matrices/Endothelial_cell_GSE267477_HIT_IFN_TNF/500bp_matrices/"
        "TFBSlog2FCsum_GSE267477_Endothelial_cell__CTRL1_EGM__HIT1_TNF_500bpBins_sigUPTF_dfTF-dfCRE.txt",
        "endothelial_tobias_matrices/Endothelial_cell_GSE267477_HIT_IFN_TNF/500bp_matrices/"
        "TFBSlog2FCsum_GSE267477_Endothelial_cell__CTRL1_EGM__HIT1_TNF_500bpBins_sigDWTF_dfTF-dfCRE.txt",
    ),
    Contrast(
        "Endothelial_cell",
        "GSE273205_control_to_IL1beta_TGFbeta",
        "endothelial_tobias_matrices/Endothelial_cell_GSE273205_TGF_beta/500bp_matrices/"
        "TFBSlog2FCsum_Endothelial_cell__control__IL-1beta_+_TGF-beta_500bpBins_sigUPTF_dfTF-dfCRE.txt",
        "endothelial_tobias_matrices/Endothelial_cell_GSE273205_TGF_beta/500bp_matrices/"
        "TFBSlog2FCsum_Endothelial_cell__control__IL-1beta_+_TGF-beta_500bpBins_sigDWTF_dfTF-dfCRE.txt",
    ),
    Contrast(
        "Endothelial_cell",
        "GSE298902_PBS_to_IL6_72h",
        "endothelial_tobias_matrices/Endothelial_cell_GSE298902_IL6/500bp_matrices/"
        "TFBSlog2FCsum_GSE298902_Endothelial_cell__PBS_72h__IL6_72h_500bpBins_sigUPTF_dfTF-dfCRE.txt",
        "endothelial_tobias_matrices/Endothelial_cell_GSE298902_IL6/500bp_matrices/"
        "TFBSlog2FCsum_GSE298902_Endothelial_cell__PBS_72h__IL6_72h_500bpBins_sigDWTF_dfTF-dfCRE.txt",
    ),
    Contrast(
        "Endothelial_cell",
        "GSE300053_DMSO_to_TNFa",
        "endothelial_tobias_matrices/Endothelial_cell_GSE300020_GSE300053_TNFa_BET_inhibitor/500bp_matrices/"
        "TFBSlog2FCsum_GSE300053_Endothelial_cell__DMSO__Tnfa_500bpBins_sigUPTF_dfTF-dfCRE.txt",
        "endothelial_tobias_matrices/Endothelial_cell_GSE300020_GSE300053_TNFa_BET_inhibitor/500bp_matrices/"
        "TFBSlog2FCsum_GSE300053_Endothelial_cell__DMSO__Tnfa_500bpBins_sigDWTF_dfTF-dfCRE.txt",
    ),
    Contrast(
        "Monocytes",
        "GSE293963_control_to_LPS",
        "monocytes_tobias_matrices/Monocytes_GSE293963_1_25D_LPS/500bp_matrices/"
        "TFBSlog2FCsum_GSE293963_Monocytes__control__LPS_500bpBins_sigUPTF_dfTF-dfCRE.txt",
        "monocytes_tobias_matrices/Monocytes_GSE293963_1_25D_LPS/500bp_matrices/"
        "TFBSlog2FCsum_GSE293963_Monocytes__control__LPS_500bpBins_sigDWTF_dfTF-dfCRE.txt",
    ),
)

MICROGLIA_IFNB = (
    "microglia_tobias_matrices/Microglia_GSE206479_IFN_beta/"
    "Microglia__resting_No_IFN-beta_stimulation__stimulated_IFN-beta_treatment/"
    "bindetect_results.txt"
)

REQUIRED_COORD = ["chr", "start", "end"]
MOTIF_RE = re.compile(r"^(.*)_(MA\d+\.\d+)$")


def parse_args() -> argparse.Namespace:
    here = Path(__file__).resolve()
    pipeline = here.parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--deliverables", type=Path,
        default=pipeline / "archive/deliverables_legacy_2026-09-27/intermediate_tobias",
    )
    p.add_argument(
        "--gtf",
        type=Path,
        default=pipeline / "fixed_pipeline/refs/hg38/gencode.v49.basic.annotation.gtf.gz",
    )
    p.add_argument(
        "--outdir",
        type=Path,
        default=pipeline / "deliverables/shared_inflammatory_tf_cre",
    )
    return p.parse_args()


def motif_parts(tf: str) -> tuple[str, str]:
    m = MOTIF_RE.match(tf)
    return (m.group(1), m.group(2)) if m else (tf, "")


def load_binary(
    path: Path,
) -> tuple[dict[str, set[tuple[str, int, int]]], dict[str, set[tuple[str, int, int]]]]:
    """Return active and eligible bins by TF, preserving NA as untested."""
    df = pd.read_csv(path, sep="\t", low_memory=False)
    missing = [c for c in REQUIRED_COORD if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing coordinate columns: {missing}")
    keys = list(zip(df["chr"].astype(str), df["start"].astype(int), df["end"].astype(int)))
    active: dict[str, set[tuple[str, int, int]]] = {}
    eligible: dict[str, set[tuple[str, int, int]]] = {}
    metadata_cols = set(REQUIRED_COORD) | {"bin_id"}
    metadata_cols.update(c for c in df.columns if str(c).startswith("Unnamed:"))
    for tf in (c for c in df.columns if c not in metadata_cols):
        values = pd.to_numeric(df[tf], errors="coerce")
        valid_idx = values.notna().to_numpy().nonzero()[0]
        one_idx = values.eq(1).to_numpy().nonzero()[0]
        eligible[tf] = {keys[i] for i in valid_idx}
        active[tf] = {keys[i] for i in one_idx}
    return active, eligible


def log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k_minus_one: int, population: int, successes: int, draws: int) -> float:
    """P[X > k_minus_one] for a hypergeometric variable, without scipy."""
    lo = max(0, draws - (population - successes), k_minus_one + 1)
    hi = min(draws, successes)
    if lo > hi or population <= 0:
        return 1.0
    denom = log_choose(population, draws)
    logs = [log_choose(successes, x) + log_choose(population - successes, draws - x) - denom
            for x in range(lo, hi + 1)]
    peak = max(logs)
    return min(1.0, math.exp(peak) * sum(math.exp(x - peak) for x in logs))


def bh_adjust(pvalues: list[float]) -> list[float]:
    n = len(pvalues)
    order = sorted(range(n), key=pvalues.__getitem__)
    out = [1.0] * n
    running = 1.0
    for rank_index in range(n - 1, -1, -1):
        idx = order[rank_index]
        rank = rank_index + 1
        running = min(running, pvalues[idx] * n / rank)
        out[idx] = min(1.0, running)
    return out


def attr_value(attrs: str, key: str) -> str:
    m = re.search(rf'(?:^|; )\s*{re.escape(key)} "([^"]+)"', attrs)
    return m.group(1) if m else ""


def load_tss(
    gtf: Path, *, protein_coding_only: bool = False
) -> dict[str, tuple[list[int], list[tuple[str, str]]]]:
    opener = gzip.open if gtf.suffix == ".gz" else open
    raw: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    with opener(gtf, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom, start, end, strand, attrs = fields[0], int(fields[3]), int(fields[4]), fields[6], fields[8]
            tss = start - 1 if strand == "+" else end - 1
            name = attr_value(attrs, "gene_name") or attr_value(attrs, "gene_id")
            gene_type = attr_value(attrs, "gene_type")
            if protein_coding_only and gene_type != "protein_coding":
                continue
            raw[chrom].append((tss, name, gene_type))
    result = {}
    for chrom, rows in raw.items():
        rows.sort()
        result[chrom] = ([r[0] for r in rows], [(r[1], r[2]) for r in rows])
    return result


def nearest_gene(
    chrom: str, start: int, end: int, tss_index: dict[str, tuple[list[int], list[tuple[str, str]]]]
) -> tuple[str, str, int | None]:
    if chrom not in tss_index:
        return "", "", None
    positions, genes = tss_index[chrom]
    center = (start + end) // 2
    pos = bisect.bisect_left(positions, center)
    candidates = [i for i in (pos - 1, pos) if 0 <= i < len(positions)]
    best = min(candidates, key=lambda i: abs(center - positions[i]))
    return genes[best][0], genes[best][1], center - positions[best]


def load_microglia_tf_direction(path: Path) -> pd.DataFrame:
    """Load TF-level IFN-beta directions; CRE-level overviews are unavailable."""
    if not path.is_file():
        return pd.DataFrame(columns=["TF", "TF_name", "motif_id", "change", "direction"])
    df = pd.read_csv(path, sep="\t")
    change_cols = [c for c in df.columns if c.endswith("_change")]
    highlighted_cols = [c for c in df.columns if c.endswith("_highlighted")]
    if len(change_cols) != 1 or len(highlighted_cols) != 1:
        raise ValueError(f"Cannot uniquely identify microglia change/highlight columns in {path}")
    change_col, highlighted_col = change_cols[0], highlighted_cols[0]
    keep = df[highlighted_col].astype(str).str.lower().isin(("true", "1", "yes"))
    out = df.loc[keep, ["output_prefix", change_col]].copy()
    out.columns = ["TF", "change"]
    out["direction"] = out["change"].map(lambda x: "up" if float(x) > 0 else "down")
    parts = out["TF"].map(motif_parts)
    out["TF_name"] = parts.map(lambda x: x[0])
    out["motif_id"] = parts.map(lambda x: x[1])
    return out[["TF", "TF_name", "motif_id", "change", "direction"]].sort_values(
        ["direction", "change"], ascending=[False, False]
    )


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    # Nested keys: direction -> cell type -> TF -> set(CRE).
    active = {d: defaultdict(lambda: defaultdict(set)) for d in ("up", "down")}
    eligible = {d: defaultdict(lambda: defaultdict(set)) for d in ("up", "down")}
    support = defaultdict(set)
    qc_rows = []

    for contrast in RELATIVE_CONTRASTS:
        for direction, relative in (("up", contrast.up), ("down", contrast.down)):
            path = args.deliverables / relative
            if not path.is_file():
                raise FileNotFoundError(path)
            file_active, file_eligible = load_binary(path)
            n_active = sum(len(v) for v in file_active.values())
            qc_rows.append(
                {
                    "cell_type": contrast.cell_type,
                    "contrast": contrast.contrast,
                    "direction": direction,
                    "significant_tfs": len(file_active),
                    "active_tf_cre_pairs": n_active,
                    "source_file": str(path),
                }
            )
            for tf, bins in file_active.items():
                active[direction][contrast.cell_type][tf].update(bins)
                for cre in bins:
                    support[(direction, contrast.cell_type, tf, cre)].add(contrast.contrast)
            for tf, bins in file_eligible.items():
                eligible[direction][contrast.cell_type][tf].update(bins)

    cell_types = sorted({c.cell_type for c in RELATIVE_CONTRASTS})
    if len(cell_types) != 2:
        raise ValueError("The current enrichment implementation expects exactly two cell types")
    cell_a, cell_b = cell_types

    enrichment_rows = []
    shared_rows = []
    for direction in ("up", "down"):
        opposite = "down" if direction == "up" else "up"
        common_tfs = sorted(set(eligible[direction][cell_a]) & set(eligible[direction][cell_b]))
        for tf in common_tfs:
            universe = eligible[direction][cell_a][tf] & eligible[direction][cell_b][tf]
            a = active[direction][cell_a][tf] & universe
            b = active[direction][cell_b][tf] & universe
            overlap = a & b
            n, ka, kb, k = len(universe), len(a), len(b), len(overlap)
            pvalue = hypergeom_sf(k - 1, n, ka, kb) if k else 1.0
            fold = (k * n / (ka * kb)) if ka and kb else 0.0
            enrichment_rows.append(
                {
                    "direction": direction,
                    "TF": tf,
                    "TF_name": motif_parts(tf)[0],
                    "motif_id": motif_parts(tf)[1],
                    "eligible_CREs_both": n,
                    f"active_CREs_{cell_a}": ka,
                    f"active_CREs_{cell_b}": kb,
                    "shared_CREs": k,
                    "fold_enrichment": fold,
                    "hypergeom_pvalue": pvalue,
                }
            )
            for chrom, start, end in overlap:
                # A strict pair cannot show the opposite direction in either cell type.
                opposite_cells = [
                    ct for ct in cell_types if (chrom, start, end) in active[opposite][ct].get(tf, set())
                ]
                row = {
                    "direction": direction,
                    "TF": tf,
                    "TF_name": motif_parts(tf)[0],
                    "motif_id": motif_parts(tf)[1],
                    "CRE": f"{chrom}:{start + 1}-{end}",
                    "chr": chrom,
                    "start": start,
                    "end": end,
                    "cell_types": ";".join(cell_types),
                    "n_cell_types": len(cell_types),
                    f"n_contrasts_{cell_a}": len(support[(direction, cell_a, tf, (chrom, start, end))]),
                    f"n_contrasts_{cell_b}": len(support[(direction, cell_b, tf, (chrom, start, end))]),
                    f"contrasts_{cell_a}": ";".join(sorted(support[(direction, cell_a, tf, (chrom, start, end))])),
                    f"contrasts_{cell_b}": ";".join(sorted(support[(direction, cell_b, tf, (chrom, start, end))])),
                    "opposite_direction_cell_types": ";".join(opposite_cells),
                    "strict_direction_consistent": not opposite_cells,
                }
                shared_rows.append(row)

    enrich = pd.DataFrame(enrichment_rows)
    enrich["BH_FDR"] = bh_adjust(enrich["hypergeom_pvalue"].tolist()) if not enrich.empty else []
    enrich = enrich.sort_values(
        ["BH_FDR", "shared_CREs", "fold_enrichment"], ascending=[True, False, False]
    )

    shared = pd.DataFrame(shared_rows)
    if not shared.empty:
        tss = load_tss(args.gtf)
        protein_tss = load_tss(args.gtf, protein_coding_only=True)
        annotations = [nearest_gene(r.chr, int(r.start), int(r.end), tss) for r in shared.itertuples()]
        shared[["nearest_gene", "nearest_gene_type", "distance_to_TSS_bp"]] = pd.DataFrame(
            annotations, index=shared.index
        )
        protein_annotations = [
            nearest_gene(r.chr, int(r.start), int(r.end), protein_tss) for r in shared.itertuples()
        ]
        shared[["nearest_protein_coding_gene", "_protein_gene_type", "distance_to_protein_coding_TSS_bp"]] = pd.DataFrame(
            protein_annotations, index=shared.index
        )
        shared = shared.drop(columns="_protein_gene_type")
        qmap = {(r.direction, r.TF): r.BH_FDR for r in enrich.itertuples()}
        fmap = {(r.direction, r.TF): r.fold_enrichment for r in enrich.itertuples()}
        shared["TF_level_BH_FDR"] = [qmap[(d, tf)] for d, tf in zip(shared.direction, shared.TF)]
        shared["TF_level_fold_enrichment"] = [fmap[(d, tf)] for d, tf in zip(shared.direction, shared.TF)]
        support_cols = [f"n_contrasts_{ct}" for ct in cell_types]
        shared["total_contrast_support"] = shared[support_cols].sum(axis=1)
        shared = shared.sort_values(
            ["strict_direction_consistent", "total_contrast_support", "TF_level_BH_FDR", "direction", "TF", "chr", "start"],
            ascending=[False, False, True, True, True, True, True],
        )

    strict = shared.loc[shared["strict_direction_consistent"]].copy() if not shared.empty else shared.copy()
    if not strict.empty:
        tf_summary = (
            strict.groupby(["direction", "TF", "TF_name", "motif_id"], as_index=False)
            .agg(
                shared_CREs=("CRE", "nunique"),
                max_total_contrast_support=("total_contrast_support", "max"),
                median_abs_distance_to_TSS_bp=("distance_to_TSS_bp", lambda x: float(pd.Series(x).abs().median())),
                TF_level_fold_enrichment=("TF_level_fold_enrichment", "first"),
                TF_level_BH_FDR=("TF_level_BH_FDR", "first"),
            )
            .sort_values(["shared_CREs", "TF_level_BH_FDR"], ascending=[False, True])
        )
    else:
        tf_summary = pd.DataFrame()

    microglia = load_microglia_tf_direction(args.deliverables / MICROGLIA_IFNB)
    if not tf_summary.empty:
        micro_direction = dict(zip(microglia["TF"], microglia["direction"]))
        micro_change = dict(zip(microglia["TF"], microglia["change"]))
        tf_summary["microglia_IFNb_direction"] = tf_summary["TF"].map(micro_direction).fillna("not_significant")
        tf_summary["microglia_IFNb_change"] = tf_summary["TF"].map(micro_change)
        tf_summary["same_direction_in_microglia_IFNb"] = (
            tf_summary["direction"] == tf_summary["microglia_IFNb_direction"]
        )

    if not strict.empty:
        cre_summary = (
            strict.groupby(
                [
                    "direction", "CRE", "chr", "start", "end", "nearest_gene", "nearest_gene_type",
                    "distance_to_TSS_bp", "nearest_protein_coding_gene",
                    "distance_to_protein_coding_TSS_bp",
                ],
                as_index=False,
                dropna=False,
            )
            .agg(
                n_TF_motifs=("TF", "nunique"),
                TF_motifs=("TF", lambda x: ";".join(sorted(set(x)))),
                max_total_contrast_support=("total_contrast_support", "max"),
            )
            .sort_values(
                ["n_TF_motifs", "max_total_contrast_support", "direction", "chr", "start"],
                ascending=[False, False, True, True, True],
            )
        )
    else:
        cre_summary = pd.DataFrame()

    pd.DataFrame(qc_rows).to_csv(args.outdir / "comparison_qc.tsv", sep="\t", index=False)
    enrich.to_csv(args.outdir / "tf_overlap_enrichment.tsv", sep="\t", index=False)
    shared.to_csv(args.outdir / "shared_pairs_all.tsv", sep="\t", index=False)
    strict.to_csv(args.outdir / "shared_pairs_strict.tsv", sep="\t", index=False)
    tf_summary.to_csv(args.outdir / "shared_tf_summary.tsv", sep="\t", index=False)
    cre_summary.to_csv(args.outdir / "shared_cre_summary.tsv", sep="\t", index=False)
    microglia.to_csv(args.outdir / "microglia_IFNb_TF_direction.tsv", sep="\t", index=False)

    direction_counts = strict.groupby("direction").size().to_dict() if not strict.empty else {}
    significant_tfs = int((enrich["BH_FDR"] < 0.05).sum()) if not enrich.empty else 0
    microglia_confirmed = int(tf_summary["same_direction_in_microglia_IFNb"].sum()) if not tf_summary.empty else 0
    top = tf_summary.head(15) if not tf_summary.empty else pd.DataFrame()
    top_lines = [
        f"| {r.direction} | {r.TF} | {int(r.shared_CREs):,} | {r.TF_level_fold_enrichment:.2f} | {r.TF_level_BH_FDR:.3g} |"
        for r in top.itertuples()
    ]
    report = f"""# Shared inflammatory TF-CRE analysis

## Result

The direct inflammatory panel contains {len(RELATIVE_CONTRASTS)} contrasts from {len(cell_types)} cell types
({', '.join(cell_types)}). It yielded **{len(strict):,} strict direction-consistent TF-CRE pairs**:
**{direction_counts.get('up', 0):,} up** and **{direction_counts.get('down', 0):,} down**.
These calls represent **{strict['CRE'].nunique() if not strict.empty else 0:,} unique CREs** and
**{strict['TF'].nunique() if not strict.empty else 0:,} TF motifs**. There are **{significant_tfs:,}
TF-direction overlap tests with BH FDR < 0.05**. Although microglia lacks CRE-level matrices,
**{microglia_confirmed:,} of these shared TF motifs also change in the same direction after microglial IFN-beta**.

| Direction | TF motif | Shared CREs | Fold enrichment | BH FDR |
|---|---|---:|---:|---:|
{chr(10).join(top_lines) if top_lines else '| — | — | 0 | — | — |'}

## Definition

A TF-CRE pair is the exact combination of a TOBIAS motif (`output_prefix`) and an hg38 500-bp bin.
It is active when the TF is BINDetect-highlighted and the bin lies in that TF's most directional 10%
(positive tail for up, negative tail for down). A strict shared pair is active in the same direction in
both cell types and is never active in the opposite direction in any selected contrast.

The hypergeometric background is motif-specific: CREs eligible in both cell types. Multiple endothelial
cytokines contribute within-cell-type recurrence only; they do not inflate `n_cell_types`.

## Included contrasts

""" + "\n".join(f"- {c.cell_type}: `{c.contrast}`" for c in RELATIVE_CONTRASTS) + """

## Important limitation

Microglia IFN-beta has BINDetect TF-level results but no per-motif overview/TF-CRE matrices in the
deliverable, and microglia IFN-gamma has no BINDetect output there. Therefore this exact TF-CRE test is
currently restricted to endothelial cells and monocytes. Shared accessibility and motif sequence can
also create recurrence; these results nominate regulatory loci, not causal TF-to-gene links.
"""
    (args.outdir / "README.md").write_text(report)
    print(report)
    print(f"\nOutputs: {args.outdir}")


if __name__ == "__main__":
    main()
