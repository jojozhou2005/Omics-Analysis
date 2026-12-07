#!/usr/bin/env python3
"""Collect the microglia repressor database into JSON and inject it into the PI update deck template.

Usage: build_pi_update_deck.py <template.html> <out.html>
"""

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import DB, SPECIES, da_dir, enrichment_dir, footprint_dir, load_comparisons, summary_dir  # noqa: E402
from build_inflammation_marker_cres import MARKER_COMPARISONS, OUTDIR as MARKER_DIR  # noqa: E402
from map_markers_to_disease import read_commented  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = DB / "archive/v1_condition_only_no_lfc_threshold"
TF_ROWS = ["EHF", "ZBTB33", "ZBTB14", "KLF15", "PATZ1", "ZBED2", "KLF2", "VEZF1", "REST", "BCL6", "NR4A1"]


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def kv(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        key, _, value = line.partition("=")
        out[key] = value
    return out


def pca(path, batches=None):
    rows = []
    for r in read_tsv(path):
        rows.append({"sample": r["sample"], "pc1": float(r["PC1"]), "pc2": float(r["PC2"]),
                     "condition": r["condition"], "batch": r.get("batch") or (batches or {}).get(r["sample"], "")})
    return rows


def main():
    template, out = Path(sys.argv[1]), Path(sys.argv[2])
    # Tables are written per species; the deck shows both, in separate sections.
    comparisons = [r for sp in SPECIES for r in read_tsv(summary_dir(sp) / f"tf_level/comparisons_{sp}.tsv")]
    tf_long = [r for sp in SPECIES for r in read_tsv(summary_dir(sp) / f"tf_level/tf_binding_long_{sp}.tsv")]
    cre_level = [c for c in comparisons if c["cre_level"] == "yes"]
    batches = {r["run_accession"]: r["batch"] for r in read_tsv(ROOT / "config/microglia_human_atac_batches.tsv")}

    cells = {}
    for r in tf_long:
        if r["TF"] in TF_ROWS:
            cells.setdefault(r["comparison_id"], {})[r["TF"]] = {
                "score": float(r["differential_binding_score"]), "highlighted": r["tobias_highlighted"] == "True"}

    deseq = {}
    for c in cre_level:
        deseq[c["comparison_id"]] = kv(da_dir(c) / "deseq2_summary.txt")

    # Method check: at peaks whose accessibility did not fall, how many lose vs gain the footprint?
    nonclosing = {}
    for tf in ("EHF", "ZBTB33", "ZBTB14", "KLF15", "PATZ1"):
        motif = next(p.name for p in footprint_dir(cre_level[0], "").iterdir() if p.name.startswith(tf + "_"))
        for c in cre_level:
            peaks = {}
            for r in read_tsv(footprint_dir(c, motif) / f"{c['comparison_id']}_sites.tsv"):
                p = peaks.setdefault(r["peak_id"], [set(), r["peak_log2FC"]])
                p[0].add(r["binding_state"])
            lost = sum(1 for s, v in peaks.values() if v not in ("", "NA") and float(v) >= 0 and s == {"lost_binding"})
            gained = sum(1 for s, v in peaks.values() if v not in ("", "NA") and float(v) >= 0 and s == {"gained_binding"})
            nonclosing.setdefault(tf, {})[c["comparison_id"]] = {"lost": lost, "gained": gained}

    enrichment = {}
    top_motifs = {}
    for c in cre_level:
        rows = read_tsv(enrichment_dir(c) / f"{c['comparison_id']}_motif_enrichment.tsv")
        top_motifs[c["comparison_id"]] = {"opened": int(rows[0]["opened_total"]) if rows else 0,
                                          "top": [r["motif_name"] for r in rows[:3] if r["opened_OR_MH"] not in ("NA", "")]}
        for r in rows:
            if r["curated_repressor"] == "True":
                enrichment.setdefault(f"{r['motif_name']}|{r['motif_id']}", {})[c["comparison_id"]] = {
                    "or": r["opened_OR_MH"], "q": r["opened_q"], "frac": r["opened_fraction"], "bg": r["stable_fraction"],
                    "n": r["opened_with_motif"], "total": r["opened_total"]}
    # LPS marker CREs (build_inflammation_marker_cres.py) and their mapping onto disease (map_markers_to_disease.py)
    cfg = {c["comparison_id"]: c for c in load_comparisons(ROOT / "config/microglia_comparisons.tsv")}
    tier1 = read_commented(MARKER_DIR / "lps_tier1_CREs_mouse.tsv")
    tier2 = read_commented(MARKER_DIR / "lps_tier2_CREs_mouse.tsv")
    in_disease = read_commented(MARKER_DIR / "disease_mapping/tier1_in_disease_mouse.tsv")
    disease_summary = read_commented(MARKER_DIR / "disease_mapping/tier1_in_disease_summary_mouse.tsv")
    diseases = list(dict.fromkeys(r["comparison"] for r in disease_summary))
    by_lfc = sorted(tier1, key=lambda r: -abs(float(r["mean_log2FC"])))
    markers = {
        "design": [{"id": c, "age": cfg[c]["age"], "age_note": cfg[c]["age_note"], "n": f"{cfg[c]['n_control']}v{cfg[c]['n_treatment']}",
                    "up": deseq[c]["padj_lt_0.05_up"], "down": deseq[c]["padj_lt_0.05_down"]} for c in MARKER_COMPARISONS],
        "counts": {f"{t}_{d}": sum(1 for r in rows if r["direction"] == d) for t, rows in (("tier1", tier1), ("tier2", tier2))
                   for d in ("up", "down")},
        "tier2_rules": {f"{rule}_{d}": sum(1 for r in tier2 if r["rule"] == rule and r["direction"] == d)
                        for rule in ("both_studies", "sig_2plus") for d in ("up", "down")},
        "genes": {d: list(dict.fromkeys(r["nearest_protein_coding_gene"] for r in by_lfc if r["direction"] == d))
                  for d in ("up", "down")},
        "motifs": [r for r in read_commented(MARKER_DIR / "lps_marker_motifs_mouse.tsv") if r["marker_set"] == "tier1"],
        "gene_sets": [r for r in read_commented(MARKER_DIR / "lps_marker_gene_sets_mouse.tsv")
                      if r["marker_set"] == "tier1" and float(r["padj_bh"]) < 0.05],
        "disease": disease_summary,
        "reverse": read_commented(MARKER_DIR / "disease_mapping/disease_DARs_vs_LPS_mouse.tsv"),
        "disease_ages": {c: cfg[c]["age"] for c in diseases},
        "shared_cd11c_sgsh": [r["nearest_protein_coding_gene"] for r in in_disease if r["direction"] == "up"
                              and r["GSE296025_5xFAD_CD11cpos__class"] == "same_sig" and r["GSE278447_SgshKO__class"] == "same_sig"],
        "same_direction_all": sum(1 for r in in_disease if r["direction"] == "up" and r["n_disease_same_direction"] == str(len(diseases))),
    }
    candidates = read_tsv(summary_dir("mouse") / "candidate_CREs_mouse_inflammatory.tsv")
    ranked = read_tsv(summary_dir("mouse") / "repressor_ranked_mouse.tsv")  # from rank_repressor_cres.py

    data = {
        "nonclosing": nonclosing,
        "enrichment": enrichment,
        "top_motifs": top_motifs,
        "consistency": {sp: read_tsv(summary_dir(sp) / f"repressor_consistency_{sp}.tsv") for sp in SPECIES},
        "candidates": {"n_by_recurrence": {k: sum(1 for r in candidates if r["n_opened"] == k) for k in ("2", "3", "4")},
                       "top": candidates[:12], "genes_all4": sorted({r["nearest_protein_coding_gene"] for r in candidates if r["n_opened"] == "4"})},
        "ranked": ranked,
        "markers": markers,
        "tf_rows": TF_ROWS,
        "comparisons": comparisons,
        "tf_cells": cells,
        "single_pairs": read_tsv(summary_dir("mouse") / "tf_level/single_pair_consistency_mouse.tsv"),
        "deseq": deseq,
        "deseq_v1": {g: kv(ARCHIVE / f"peak_accessibility/{g}/deseq2_summary.txt") for g in ("GSE206479", "GSE309354")},
        "pca": {"before": pca(ARCHIVE / "peak_accessibility/GSE206479/pca_vst.tsv", batches),
                "after": pca(da_dir(next(c for c in cre_level if c["comparison_id"] == "GSE206479")) / "pca_vst.tsv",
                             batches)},
    }
    html = template.read_text().replace("/*__DATA__*/{}", json.dumps(data, separators=(",", ":")))
    out.write_text(html)
    print(f"wrote {out} ({len(html) // 1024} KB)")


if __name__ == "__main__":
    main()
