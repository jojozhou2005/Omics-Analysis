#!/usr/bin/env python3
"""Summarise DAR motif enrichment across comparisons and find recurring candidate CREs.

Reads <dataset_folder>/motif_enrichment/<comparison>_{motif_enrichment,repressor_opened_CREs}.tsv
(from dar_motif_enrichment.py) and writes, human and mouse in separate files (layout: microglia_config.py):
  enrichment_long_<species>.tsv                      every motif x comparison (opened and closed statistics)
  summary_<species>/repressor_consistency_<species>.tsv  curated repressor motifs: per-group count of comparisons
                                                     enriched in opened DARs
  summary_<species>/candidate_CREs_<group>.tsv       opened DARs carrying a consistently enriched repressor motif,
                                                     clustered across the group's comparisons by overlap

A comparison is informative when it has >= MIN_OPENED opened DARs.
A motif is "consistent" in a group when it is enriched (opened OR > 1, q < 0.05) in at least
ceil(2/3) of the group's informative comparisons.

Usage: summarize_dar_motif_enrichment.py <comparisons.tsv>
"""

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import DB, SPECIES, enrichment_dir, load_comparisons, summary_dir, write_by_species  # noqa: E402

MIN_OPENED = 100
Q = 0.05
GROUPS = {
    "mouse_inflammatory": ["GSE201815_LPS", "GSE208346_3month_LPS", "GSE208346_14month_LPS", "GSE208346_24month_LPS",
                           "GSE296025_5xFAD_CD11cpos", "GSE296025_5xFAD_CD11cneg", "GSE266421_5xFAD"],
    # GSE278447_SgshKO removed 2026-12-03 (PI: not to be used as a disease model until the literature supports it)
    "human_IFN": ["GSE206479", "GSE309354"],
    "mouse_IRF8KO": ["GSE266421_IRF8KO", "GSE231401_IRF8KO"],
}


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def enriched(row):
    return row["opened_OR_MH"] not in ("NA", "") and float(row["opened_OR_MH"]) > 1 and float(row["opened_q"]) < Q


def main():
    config = Path(sys.argv[1])
    cfg = [c for c in load_comparisons(config) if c["cre_level"] == "yes"]
    comps = [c["comparison_id"] for c in cfg]
    enr_dir = {c["comparison_id"]: enrichment_dir(c) for c in cfg}
    missing = [c for c in comps if not (enr_dir[c] / f"{c}_motif_enrichment.tsv").exists()]
    if missing:
        print(f"WARNING: no enrichment yet for {missing}; skipped", file=sys.stderr)
        comps = [c for c in comps if c not in missing]
    age = {c["comparison_id"]: c["age"] for c in cfg}
    species = {c["comparison_id"]: c["species"] for c in cfg}
    group_species = {}
    for group, members in GROUPS.items():
        kinds = {species[c] for c in members if c in species}
        if len(kinds) > 1:
            raise SystemExit(f"group {group} mixes species {kinds}; human and mouse must be summarised separately")
        group_species[group] = kinds.pop() if kinds else None
    enr = {c: read_tsv(enr_dir[c] / f"{c}_motif_enrichment.tsv") for c in comps}
    long_rows = [r for c in comps for r in enr[c]]
    write_by_species(lambda sp: DB / f"enrichment_long_{sp}.tsv", long_rows, list(long_rows[0].keys()),
                     lambda r: species[r["comparison"]])

    informative = {c for c in comps if enr[c] and int(enr[c][0]["opened_total"]) >= MIN_OPENED}
    consistent_motifs = defaultdict(set)
    for sp in SPECIES:
        groups = {g: m for g, m in GROUPS.items() if group_species[g] == sp}
        consistency = []
        repressor_ids = {(r["motif_id"], r["motif_name"]) for r in long_rows
                         if r["curated_repressor"] == "True" and species[r["comparison"]] == sp}
        for motif_id, name in sorted(repressor_ids, key=lambda x: x[1].upper()):
            row = {"motif_id": motif_id, "motif_name": name}
            for group, members in groups.items():
                used = [c for c in members if c in informative]
                hits = [c for c in used if any(r["motif_id"] == motif_id and enriched(r) for r in enr[c])]
                depleted = [c for c in used if any(r["motif_id"] == motif_id and r["opened_OR_MH"] not in ("NA", "")
                                                   and float(r["opened_OR_MH"]) < 1 and float(r["opened_q"]) < Q for r in enr[c])]
                need = math.ceil(len(used) * 2 / 3) if used else 1
                row[f"{group}_informative"] = len(used)
                row[f"{group}_informative_ages"] = ",".join(f"{c} [{age[c]}]" for c in used)
                row[f"{group}_enriched"] = len(hits)
                row[f"{group}_depleted"] = len(depleted)
                row[f"{group}_consistent"] = len(hits) >= need and len(used) >= 2
                if row[f"{group}_consistent"]:
                    consistent_motifs[group].add(motif_id)
            consistency.append(row)
        if consistency:
            summary_dir(sp).mkdir(parents=True, exist_ok=True)
            write_tsv(summary_dir(sp) / f"repressor_consistency_{sp}.tsv", consistency, list(consistency[0].keys()))

    for group, members in GROUPS.items():
        used = [c for c in members if c in informative]
        motifs = consistent_motifs[group]
        if len(used) < 2 or not motifs:
            continue
        items = []
        for c in used:
            for r in read_tsv(enr_dir[c] / f"{c}_repressor_opened_CREs.tsv"):
                if r["motif_id"] in motifs:
                    items.append((r["chr"], int(r["start"]), int(r["end"]), c, r))
        items.sort(key=lambda x: (x[0], x[1]))
        clusters, current, chrom, end = [], [], None, -1
        for it in items:
            if it[0] != chrom or it[1] >= end:
                if current:
                    clusters.append(current)
                current, chrom, end = [], it[0], -1
            current.append(it)
            end = max(end, it[2])
        if current:
            clusters.append(current)
        out = []
        for cl in clusters:
            opened_in = sorted({it[3] for it in cl})
            if len(opened_in) < 2:
                continue
            lfc = defaultdict(list)
            for it in cl:
                lfc[it[3]].append(float(it[4]["log2FC"]))
            first = cl[0][4]
            out.append({
                "group": group, "n_opened": len(opened_in), "n_informative": len(used),
                "cluster": f"{cl[0][0]}:{min(i[1] for i in cl)}-{max(i[2] for i in cl)}",
                "nearest_protein_coding_gene": first["nearest_protein_coding_gene"],
                "distance_to_pc_TSS_bp": first["distance_to_pc_TSS_bp"], "promoter": first["promoter"],
                "repressor_motifs": ",".join(sorted({it[4]["motif_name"] for it in cl}, key=str.upper)),
                "opened_in": ",".join(opened_in), "opened_in_age": ",".join(age[c] for c in opened_in),
                "mean_log2FC": round(sum(max(v) for v in lfc.values()) / len(lfc), 3),
                **{f"{c}__log2FC": round(max(lfc[c]), 3) if c in lfc else "" for c in used},
            })
        # More motif types mostly reflects a longer peak, so rank by recurrence, then effect size.
        out.sort(key=lambda r: (-r["n_opened"], -r["mean_log2FC"]))
        fields = ["group", "n_opened", "n_informative", "cluster", "nearest_protein_coding_gene", "distance_to_pc_TSS_bp",
                  "promoter", "repressor_motifs", "opened_in", "opened_in_age", "mean_log2FC"] + [f"{c}__log2FC" for c in used]
        write_tsv(summary_dir(group_species[group]) / f"candidate_CREs_{group}.tsv", out, fields)
        dist = defaultdict(int)
        for r in out:
            dist[r["n_opened"]] += 1
        print(f"{group}: informative={used}; consistent repressor motifs={len(motifs)}; "
              f"recurring opened CREs by #comparisons={dict(sorted(dist.items()))}")


if __name__ == "__main__":
    main()
