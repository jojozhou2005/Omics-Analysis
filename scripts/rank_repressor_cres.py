#!/usr/bin/env python3
"""Rank candidate repressors and attach each one's recurrent opened CREs.

Reads the mouse inflammatory outputs of summarize_dar_motif_enrichment.py and writes (mouse only):
  repressor_ranked_mouse.tsv           one row per repressor (motif models of one factor merged)
  repressor_ranked_CREs_long_mouse.tsv one row per repressor x CRE, with per-condition log2FC and gene

Order: specificity tier first (how exclusively the motif is read by repressive factors,
curated below), then conditions enriched, then CREs open in all four conditions.

Usage: rank_repressor_cres.py   (reads and writes summary_mouse/)
"""

import csv
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import load_comparisons, summary_dir  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
ENR = summary_dir("mouse")
GROUP = "mouse_inflammatory"

# repressor, motif names in candidate_CREs (case-sensitive), tier, reason for the tier.
# Tier 1: transrepressors whose motif is not shared with a common activator.
# Tier 2: repressor shares its motif with activators of the same family.
# Tier 3: GC-rich motifs, likely promoter/CpG background.
REPRESSORS = [
    ("LXR (NR1H2/3)", ["Nr1H2", "Nr1h3"], 1, "Transrepresses NF-κB/AP-1 targets"),
    ("NR4A1", ["NR4A1"], 1, "Transrepresses NF-κB; motif only NR4A1/2/3"),
    ("GR (NR3C1)", ["NR3C1"], 1, "Classic transrepressor; site shared with MR/PR/AR"),
    ("GFI1", ["GFI1"], 1, "Obligate repressor; short motif; expression unchecked"),
    ("NFIL3", ["NFIL3"], 2, "Site shared with PAR bZIP activators"),
    ("BACH1/2 (NFE2L2 site)", ["Nfe2l2"], 2, "BACH represses where NRF2 activates"),
    ("KLF2", ["KLF2"], 2, "Quiescence factor; SP/KLF site"),
    ("KLF4", ["KLF4"], 2, "Context-dependent; SP/KLF site"),
    ("NFKB2 (p52)", ["NFKB2"], 2, "p52 dimers repress; RelA binds same site"),
    ("ATF3", ["ATF3", "Atf3"], 2, "AP-1 site, also FOS/JUN"),
    ("PATZ1", ["PATZ1"], 3, "GC-rich motif"),
    ("VEZF1", ["VEZF1"], 3, "GC-rich motif"),
]
CONDITIONS = ["GSE201815_LPS", "GSE208346_3month_LPS", "GSE208346_14month_LPS", "GSE296025_5xFAD_CD11cpos"]
TOP_GENES = 6


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    # Label each per-condition column with the mouse age so every comparison carries it.
    cfg = {r["comparison_id"]: r for r in load_comparisons(ROOT / "config/microglia_comparisons.tsv")}
    if any(cfg[c]["species"] != "mouse" for c in CONDITIONS):
        raise SystemExit("CONDITIONS must all be mouse comparisons")
    col = {c: f"{c} [{cfg[c]['age']}]__log2FC" for c in CONDITIONS}
    cres = read_tsv(ENR / f"candidate_CREs_{GROUP}.tsv")
    consistency = read_tsv(ENR / "repressor_consistency_mouse.tsv")
    enriched = {r["motif_name"]: int(r[f"{GROUP}_enriched"]) for r in consistency}
    informative = max(int(r[f"{GROUP}_informative"]) for r in consistency)
    condition_ages = ", ".join(f"{c} [{cfg[c]['age']}]" for c in CONDITIONS)

    ranked, long_rows = [], []
    for name, motifs, tier, reason in REPRESSORS:
        mine = [r for r in cres if set(r["repressor_motifs"].split(",")) & set(motifs)]
        mine.sort(key=lambda r: (-int(r["n_opened"]), -float(r["mean_log2FC"])))
        rec = [r for r in mine if int(r["n_opened"]) >= 3]
        genes = []
        for r in rec:
            g = r["nearest_protein_coding_gene"]
            if g and g not in genes:
                genes.append(g)
        ranked.append({
            "repressor": name, "motifs": ",".join(motifs), "tier": tier, "tier_reason": reason,
            "conditions_enriched": max(enriched.get(m, 0) for m in motifs), "conditions_informative": informative,
            "CREs_open_4of4": sum(1 for r in mine if r["n_opened"] == "4"),
            "CREs_open_3plus": len(rec), "CREs_open_2plus": len(mine),
            "median_log2FC_3plus": round(statistics.median(float(r["mean_log2FC"]) for r in rec), 3) if rec else "",
            "top_genes": ",".join(genes[:TOP_GENES]), "conditions_ages": condition_ages,
        })
        for r in mine:
            long_rows.append({"repressor": name, "cluster": r["cluster"], "n_opened": r["n_opened"],
                              "nearest_protein_coding_gene": r["nearest_protein_coding_gene"],
                              "distance_to_pc_TSS_bp": r["distance_to_pc_TSS_bp"], "promoter": r["promoter"],
                              "mean_log2FC": r["mean_log2FC"], **{col[c]: r.get(f"{c}__log2FC", "") for c in CONDITIONS}})

    ranked.sort(key=lambda r: (r["tier"], -r["conditions_enriched"], -r["CREs_open_4of4"], -r["CREs_open_3plus"]))
    for i, r in enumerate(ranked, 1):
        r["rank"] = i
    write_tsv(ENR / "repressor_ranked_mouse.tsv", ranked,
              ["rank", "repressor", "tier", "tier_reason", "conditions_enriched", "conditions_informative",
               "CREs_open_4of4", "CREs_open_3plus", "CREs_open_2plus", "median_log2FC_3plus", "top_genes", "motifs",
               "conditions_ages"])
    order = {r["repressor"]: r["rank"] for r in ranked}
    long_rows.sort(key=lambda r: (order[r["repressor"]], -int(r["n_opened"]), -float(r["mean_log2FC"])))
    write_tsv(ENR / "repressor_ranked_CREs_long_mouse.tsv", long_rows, list(long_rows[0]))
    for r in ranked:
        print(f"{r['rank']:>2} T{r['tier']} {r['repressor']:<24} {r['conditions_enriched']}/{informative} "
              f"4of4={r['CREs_open_4of4']:<3} 3+={r['CREs_open_3plus']:<4} med={r['median_log2FC_3plus']} {r['top_genes']}")


if __name__ == "__main__":
    main()
