#!/usr/bin/env python3
"""Extract IFN-gamma TFBS-level changes for prioritized microglia candidates."""

import bisect
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BIND = ROOT / "batch/Microglia/Microglia_GSE309354_20260720213733_IFNg/tobias/by_study/GSE309354/BINDetect"
IFNB = ROOT / "archive/deliverables_legacy_2026-09-27/intermediate_tobias/microglia_tobias_matrices/Microglia_GSE206479_IFN_beta"
GTF = ROOT / "fixed_pipeline/refs/hg38/gencode.v49.basic.annotation.gtf.gz"
OUT = ROOT / "deliverables/inflammation_specific_negative_repressors/cre_followup"
CANDIDATES = {"EHF", "ATF3", "MEF2C", "MAFB"}


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def attr_value(attributes, key):
    match = re.search(r'(?:^|; )\s*%s "([^"]+)"' % re.escape(key), attributes)
    return match.group(1) if match else ""


def load_tss(path):
    opener = gzip.open if path.suffix == ".gz" else open
    raw = defaultdict(list)
    with opener(path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom, start, end, strand, attributes = fields[0], int(fields[3]), int(fields[4]), fields[6], fields[8]
            tss = start - 1 if strand == "+" else end - 1
            raw[chrom].append((tss, attr_value(attributes, "gene_name") or attr_value(attributes, "gene_id"), attr_value(attributes, "gene_type")))
    result = {}
    for chrom, records in raw.items():
        records.sort()
        result[chrom] = ([row[0] for row in records], [(row[1], row[2]) for row in records])
    return result


def nearest_gene(chrom, start, end, index):
    if chrom not in index:
        return "", "", ""
    positions, genes = index[chrom]
    center = (start + end) // 2
    insertion = bisect.bisect_left(positions, center)
    choices = [i for i in (insertion - 1, insertion) if 0 <= i < len(positions)]
    best = min(choices, key=lambda i: abs(center - positions[i]))
    return genes[best][0], genes[best][1], center - positions[best]


def symbol_from_directory(name):
    return name.split("_MA", 1)[0].upper()


def state(treated, untreated):
    treated_bound = str(treated) in {"1", "1.0", "True", "true"}
    untreated_bound = str(untreated) in {"1", "1.0", "True", "true"}
    if treated_bound and not untreated_bound:
        return "gained_binding"
    if untreated_bound and not treated_bound:
        return "lost_binding"
    if treated_bound and untreated_bound:
        return "retained_bound"
    return "unbound_both"


def main():
    if not GTF.is_file():
        raise FileNotFoundError(GTF)
    tss = load_tss(GTF)
    site_rows = []
    summary = []
    paths = sorted(BIND.glob("*_MA*/*_overview.txt"))
    selected = [path for path in paths if symbol_from_directory(path.parent.name) in CANDIDATES]
    for path in selected:
        symbol = symbol_from_directory(path.parent.name)
        counts = defaultdict(int)
        total = 0
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                total += 1
                site_state = state(row["IFNg_exposed_bound"], row["untreated_bound"])
                counts[site_state] += 1
                if site_state == "unbound_both":
                    continue
                start, end = int(row["TFBS_start"]), int(row["TFBS_end"])
                gene, gene_type, distance = nearest_gene(row["TFBS_chr"], start, end, tss)
                site_rows.append({
                    "study_id": "GSE309354", "contrast": "IFNg_exposed_minus_untreated",
                    "curation_symbol": symbol, "motif_name": row["TFBS_name"],
                    "chr": row["TFBS_chr"], "start": start, "end": end,
                    "strand": row["TFBS_strand"], "peak_chr": row["peak_chr"],
                    "peak_start": row["peak_start"], "peak_end": row["peak_end"],
                    "IFNg_exposed_score": row["IFNg_exposed_score"], "untreated_score": row["untreated_score"],
                    "IFNg_exposed_bound": row["IFNg_exposed_bound"], "untreated_bound": row["untreated_bound"],
                    "site_log2fc": row["IFNg_exposed_untreated_log2fc"], "binding_state": site_state,
                    "nearest_gene": gene, "nearest_gene_type": gene_type, "distance_to_TSS_bp": distance,
                    "source_file": str(path.relative_to(ROOT)),
                })
        summary.append({
            "study_id": "GSE309354", "contrast": "IFNg_exposed_minus_untreated",
            "curation_symbol": symbol, "motif_name": path.parent.name,
            "total_tested_sites": total, "gained_binding_sites": counts["gained_binding"],
            "lost_binding_sites": counts["lost_binding"], "retained_bound_sites": counts["retained_bound"],
            "unbound_both_sites": counts["unbound_both"], "source_file": str(path.relative_to(ROOT)),
        })

    site_fields = ["study_id", "contrast", "curation_symbol", "motif_name", "chr", "start", "end", "strand",
                   "peak_chr", "peak_start", "peak_end", "IFNg_exposed_score", "untreated_score", "IFNg_exposed_bound",
                   "untreated_bound", "site_log2fc", "binding_state", "nearest_gene", "nearest_gene_type",
                   "distance_to_TSS_bp", "source_file"]
    site_rows.sort(key=lambda row: (row["curation_symbol"], row["motif_name"], row["binding_state"], row["chr"], row["start"]))
    write_tsv(OUT / "IFNg_candidate_bound_sites.tsv", site_rows, site_fields)
    write_tsv(OUT / "candidate_cre_summary.tsv", summary,
              ["study_id", "contrast", "curation_symbol", "motif_name", "total_tested_sites", "gained_binding_sites",
               "lost_binding_sites", "retained_bound_sites", "unbound_both_sites", "source_file"])
    availability = [
        {"study_id": "GSE309354", "contrast": "IFNg_exposed_minus_untreated", "site_level_available": "yes",
         "status": "extracted", "note": "Per-motif overview tables are present."},
        {"study_id": "GSE206479", "contrast": "IFNb_exposed_minus_resting", "site_level_available": "no",
         "status": "requires_restore_or_rerun", "note": "Packaged deliverable contains bindetect_results.txt but no per-motif overview/site tables."},
    ]
    write_tsv(OUT / "availability.tsv", availability,
              ["study_id", "contrast", "site_level_available", "status", "note"])
    (OUT / "README.md").write_text(
        "# Microglia candidate CRE follow-up\n\n"
        "TFBS-level binding-state transitions for EHF, ATF3, MEF2C, and MAFB in the IFN-gamma comparison. "
        "Only sites called bound in at least one condition are retained. Nearest-gene annotation is proximity-based and is not a validated enhancer-gene link. "
        "ATF3 has two distinct JASPAR motifs and both remain separate. IFN-beta site-level files are unavailable in the packaged input; see `availability.tsv`.\n"
    )
    print("Selected motif overviews: %d" % len(selected))
    print("Bound-in-at-least-one-condition sites: %d" % len(site_rows))


if __name__ == "__main__":
    main()
