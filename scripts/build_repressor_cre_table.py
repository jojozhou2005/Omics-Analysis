#!/usr/bin/env python3
"""Find CREs where a repressor's TOBIAS footprint increases or decreases, compare them across conditions,
and annotate nearby genes for inflammation / aging function.

A site's footprint "increases" when TOBIAS calls it bound only in treatment (gained_binding) and
"decreases" when bound only in control (lost_binding). A peak is an increased-footprint CRE when it
has >=1 gained site and no lost site, decreased when the reverse, and mixed when it has both.

For each motif and each CRE-level comparison in the comparisons config, writes (layout: microglia_config.py):
  <dataset_folder>/tobias_footprint/<motif>/
    <comparison>_sites.tsv                     every TFBS bound in at least one condition
    <comparison>_footprint_change_CREs.tsv     peaks with an increased, decreased or mixed footprint,
                                               nearest gene and its inflammation / aging gene sets
    <comparison>_binding_vs_accessibility.tsv  peak-level contingency + Fisher test
  summary_<species>/
    cre_summary_<species>.tsv                  one row per motif x comparison (counts, accessibility check)
    footprint_gene_function_<species>.tsv      motif x comparison x direction: are genes near changed CREs
                                               enriched for inflammation / aging sets? (Fisher, BH)
    footprint_overlap_pairwise_<species>.tsv   motif x direction x comparison pair: shared CREs
    footprint_overlap/<motif>/cre_matrix_<species>.tsv
                                               one row per CRE changed anywhere: direction in each comparison
    footprint_overlap/<motif>/shared_<group>_{increased,decreased}.tsv
                                               CREs changed in the same direction in >=2 comparisons of a share group
    shared_summary_<species>.tsv               one row per motif x share group x direction

Usage: build_repressor_cre_table.py <comparisons.tsv> <motif_id> [<motif_id> ...]
"""

import bisect
import csv
import glob
import gzip
import itertools
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

from gene_function_sets import CATEGORIES, annotate, load_gene_functions
from microglia_config import da_dir, footprint_dir, load_comparisons, summary_dir, write_by_species

ROOT = Path(__file__).resolve().parents[1]
BATCH_ROOT = ROOT / "batch/Microglia"
GTF = {
    "hg38": ROOT / "fixed_pipeline/refs/hg38/gencode.v49.basic.annotation.gtf.gz",
    "mm10": ROOT / "fixed_pipeline/refs/mm10/mm10.ncbiRefSeq.gtf.gz",
}
PADJ = 0.05
CLASSES = ["accessibility_up", "accessibility_ns", "accessibility_down", "not_tested"]
DIRECTIONS = ["increased", "decreased"]
OPPOSITE = {"increased": "decreased", "decreased": "increased"}


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def attr_value(attributes, key):
    match = re.search(r'(?:^|; )\s*%s "([^"]+)"' % re.escape(key), attributes)
    return match.group(1) if match else ""


def load_tss(gtf):
    """Return {"any"|"protein_coding": {chrom: (positions, [(name, type)])}}.

    GENCODE: one TSS per gene record, typed by gene_type.
    UCSC ncbiRefSeq (no gene records): one TSS per transcript; NM_ transcripts are protein coding.
    """
    raw = {"any": defaultdict(set), "protein_coding": defaultdict(set)}
    with gzip.open(gtf, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "transcript"):
                continue
            name = attr_value(f[8], "gene_name") or attr_value(f[8], "gene_id")
            if f[2] == "gene":
                gtype = attr_value(f[8], "gene_type")
            elif "gene_type" in f[8] or not attr_value(f[8], "transcript_id"):
                continue  # GENCODE transcript lines: genes already cover these
            else:
                tid = attr_value(f[8], "transcript_id")
                gtype = "protein_coding" if tid.startswith("NM_") else ("ncRNA" if tid.startswith("NR_") else "other")
            tss = int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1
            raw["any"][f[0]].add((tss, name, gtype))
            if gtype == "protein_coding":
                raw["protein_coding"][f[0]].add((tss, name, gtype))
    index = {}
    for key, by_chrom in raw.items():
        index[key] = {}
        for chrom, recs in by_chrom.items():
            recs = sorted(recs)
            index[key][chrom] = ([r[0] for r in recs], [(r[1], r[2]) for r in recs])
    return index


def nearest(chrom, center, idx):
    if chrom not in idx:
        return "", "", ""
    positions, genes = idx[chrom]
    i = bisect.bisect_left(positions, center)
    best = min((j for j in (i - 1, i) if 0 <= j < len(positions)), key=lambda j: abs(center - positions[j]))
    return genes[best][0], genes[best][1], center - positions[best]


def is_bound(value):
    return str(value).strip() in {"1", "1.0", "True", "true"}


def binding_state(treat_bound, ctrl_bound):
    if ctrl_bound and not treat_bound:
        return "lost_binding"
    if treat_bound and not ctrl_bound:
        return "gained_binding"
    if treat_bound and ctrl_bound:
        return "retained_bound"
    return "unbound_both"


def access_class(da):
    if da is None or da["padj"] in ("", "NA"):
        return "not_tested"
    if float(da["padj"]) < PADJ:
        return "accessibility_up" if float(da["log2FC"]) > 0 else "accessibility_down"
    return "accessibility_ns"


def log_hypergeom(k, row1, col1, n):
    return (math.lgamma(row1 + 1) + math.lgamma(n - row1 + 1) + math.lgamma(col1 + 1) + math.lgamma(n - col1 + 1)
            - math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(row1 - k + 1)
            - math.lgamma(col1 - k + 1) - math.lgamma(n - row1 - col1 + k + 1))


def fisher_two_sided(a, b, c, d):
    """Two-sided Fisher exact test p-value for [[a, b], [c, d]]."""
    row1, col1, n = a + b, a + c, a + b + c + d
    lo, hi = max(0, row1 + col1 - n), min(row1, col1)
    observed = log_hypergeom(a, row1, col1, n)
    logs = [log_hypergeom(k, row1, col1, n) for k in range(lo, hi + 1)]
    keep = [lp for lp in logs if lp <= observed + 1e-7]
    top = max(keep)
    return min(1.0, math.exp(top) * sum(math.exp(lp - top) for lp in keep))


def bh(pvalues):
    """Benjamini-Hochberg adjusted p-values, same order as input."""
    n = len(pvalues)
    order = sorted(range(n), key=lambda i: pvalues[i])
    adj, running = [0.0] * n, 1.0
    for rank, i in reversed(list(enumerate(order, 1))):
        running = min(running, pvalues[i] * n / rank)
        adj[i] = running
    return adj


def mann_whitney_z(a, b):
    """Normal-approximation z for Mann-Whitney U of a vs b (negative: a tends lower). Ties get mid-ranks."""
    values = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    rank_a, i = 0.0, 0
    while i < len(values):
        j = i
        while j + 1 < len(values) and values[j + 1][0] == values[i][0]:
            j += 1
        mid = (i + j) / 2 + 1
        rank_a += mid * sum(1 for k in range(i, j + 1) if values[k][1] == 0)
        i = j + 1
    n1, n2 = len(a), len(b)
    if not n1 or not n2:
        return float("nan")
    u = rank_a - n1 * (n1 + 1) / 2
    return (u - n1 * n2 / 2) / math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)


def median(values):
    s = sorted(values)
    n = len(s)
    return float("nan") if not n else (s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2)


def find_overview(cfg, motif_id):
    pattern = str(BATCH_ROOT / cfg["batch_dir"] / cfg["bindetect_dir"] / f"*_{motif_id}" / f"*_{motif_id}_overview.txt")
    hits = glob.glob(pattern)
    if len(hits) != 1:
        raise FileNotFoundError(f"{cfg['comparison_id']} {motif_id}: expected one overview, found {len(hits)}")
    path = Path(hits[0])
    return path, path.parent.name.rsplit("_", 1)[0].upper()


def label(cfg):
    """Column prefix carrying the comparison's age."""
    return f"{cfg['comparison_id']} [{cfg['age']}]"


def gene_function_tests(motif_tag, cfg, changed_rows, bound_genes, by_category):
    """Per direction and category: genes near changed CREs vs other genes near CREs the motif binds.

    Gene sets hold upper-cased symbols, so genes are upper-cased here too (mouse symbols are mixed case)."""
    out = []
    bound_genes = {g.upper() for g in bound_genes}
    for direction in DIRECTIONS:
        hit_genes = {r["nearest_protein_coding_gene"].upper() for r in changed_rows
                     if r["footprint_direction"] == direction and r["nearest_protein_coding_gene"]}
        rest = bound_genes - hit_genes
        for category, members in by_category.items():
            a, b = len(hit_genes & members), len(hit_genes - members)
            c, d = len(rest & members), len(rest - members)
            odds = (a * d) / (b * c) if b * c else float("nan")
            out.append({
                "motif": motif_tag, "comparison": cfg["comparison_id"], "age": cfg["age"], "species": cfg["species"],
                "direction": direction, "category": category, "genes_near_changed": len(hit_genes),
                "changed_in_set": a, "background_genes": len(rest), "background_in_set": c,
                "odds_ratio": f"{odds:.3f}", "fisher_p": fisher_two_sided(a, b, c, d) if hit_genes else 1.0,
                "genes_in_set": ",".join(sorted(hit_genes & members)),
            })
    return out


def process_comparison(motif_tag, cfg, overview, da_path, tss, gene_fn, outdir):
    cid, control, treatment = cfg["comparison_id"], cfg["control"], cfg["treatment"]
    by_gene, by_category = gene_fn
    da = {row["peak_id"]: row for row in read_tsv(da_path)}
    t_score, c_score = f"{treatment}_score", f"{control}_score"
    t_bound, c_bound = f"{treatment}_bound", f"{control}_bound"
    log2fc = f"{treatment}_{control}_log2fc"

    sites, peaks = [], {}
    for row in read_tsv(overview):
        state = binding_state(is_bound(row[t_bound]), is_bound(row[c_bound]))
        peak_id = f"{row['peak_chr']}:{row['peak_start']}-{row['peak_end']}"
        peak = peaks.setdefault(peak_id, {"chr": row["peak_chr"], "start": int(row["peak_start"]),
                                          "end": int(row["peak_end"]), "states": defaultdict(int),
                                          "lost_fc": [], "gained_fc": []})
        peak["states"][state] += 1
        if state == "unbound_both":
            continue
        if state == "lost_binding":
            peak["lost_fc"].append(float(row[log2fc]))
        elif state == "gained_binding":
            peak["gained_fc"].append(float(row[log2fc]))
        peak_da = da.get(peak_id)
        sites.append({
            "comparison": cid, "motif": motif_tag, "chr": row["TFBS_chr"], "start": row["TFBS_start"], "end": row["TFBS_end"],
            "strand": row["TFBS_strand"], "motif_match_score": row["TFBS_score"], "peak_id": peak_id,
            "control_footprint": row[c_score], "treatment_footprint": row[t_score],
            "control_bound": row[c_bound], "treatment_bound": row[t_bound], "site_log2fc": row[log2fc],
            "binding_state": state,
            "peak_log2FC": peak_da["log2FC"] if peak_da else "", "peak_padj": peak_da["padj"] if peak_da else "",
            "accessibility_class": access_class(peak_da),
        })
    write_tsv(outdir / f"{cid}_sites.tsv", sites, list(sites[0].keys()) if sites else ["comparison"])

    changed_rows, bound_genes = [], set()
    contingency = defaultdict(lambda: defaultdict(int))
    for peak_id, peak in peaks.items():
        states = peak["states"]
        if states["lost_binding"] and states["gained_binding"]:
            group, direction = "mixed_lost_and_gained", "mixed"
        elif states["lost_binding"]:
            group, direction = "lost_only", "decreased"
        elif states["gained_binding"]:
            group, direction = "gained_only", "increased"
        elif states["retained_bound"]:
            group, direction = "retained_only", ""
        else:
            group, direction = "unbound", ""
        peak_da = da.get(peak_id)
        cls = access_class(peak_da)
        contingency[group][cls] += 1
        if group == "unbound":
            continue
        center = (peak["start"] + peak["end"]) // 2
        pc_gene, _, pc_dist = nearest(peak["chr"], center, tss["protein_coding"])
        if pc_gene:
            bound_genes.add(pc_gene)
        if not direction:
            continue
        any_gene, any_type, any_dist = nearest(peak["chr"], center, tss["any"])
        changed_rows.append({
            "comparison": cid, "age": cfg["age"], "motif": motif_tag, "peak_id": peak_id, "chr": peak["chr"],
            "start": peak["start"], "end": peak["end"], "footprint_direction": direction,
            "n_sites_gained": states["gained_binding"], "n_sites_lost": states["lost_binding"],
            "n_sites_retained": states["retained_bound"],
            "max_gained_site_log2fc": f"{max(peak['gained_fc']):.3f}" if peak["gained_fc"] else "",
            "min_lost_site_log2fc": f"{min(peak['lost_fc']):.3f}" if peak["lost_fc"] else "",
            "peak_baseMean": peak_da["baseMean"] if peak_da else "",
            "peak_log2FC": peak_da["log2FC"] if peak_da else "",
            "peak_log2FC_shrunk": peak_da["log2FC_shrunk"] if peak_da else "",
            "peak_padj": peak_da["padj"] if peak_da else "", "accessibility_class": cls,
            "nearest_protein_coding_gene": pc_gene, "distance_to_pc_TSS_bp": pc_dist,
            **annotate(pc_gene, by_gene),
            "nearest_any_gene": any_gene, "nearest_any_gene_type": any_type, "distance_to_any_TSS_bp": any_dist,
        })

    def strength(r):
        fcs = [abs(float(r[k])) for k in ("max_gained_site_log2fc", "min_lost_site_log2fc") if r[k]]
        return max(fcs)
    order = {"increased": 0, "decreased": 1, "mixed": 2}
    changed_rows.sort(key=lambda r: (order[r["footprint_direction"]], -strength(r)))
    write_tsv(outdir / f"{cid}_footprint_change_CREs.tsv", changed_rows,
              list(changed_rows[0].keys()) if changed_rows else ["comparison"])

    table = [{"peak_group": g, **{c: contingency[g][c] for c in CLASSES},
              "fraction_up_of_tested": round(contingency[g]["accessibility_up"] /
                                             max(1, sum(contingency[g][c] for c in CLASSES[:3])), 4)}
             for g in ["lost_only", "mixed_lost_and_gained", "gained_only", "retained_only", "unbound"]]
    # Is accessibility gain enriched at lost-binding peaks relative to retained-binding peaks?
    lost, gained, kept = contingency["lost_only"], contingency["gained_only"], contingency["retained_only"]
    a, b = lost["accessibility_up"], lost["accessibility_ns"] + lost["accessibility_down"]
    c, d = kept["accessibility_up"], kept["accessibility_ns"] + kept["accessibility_down"]
    odds = f"{(a * d) / (b * c):.3f}" if b * c else "NA"
    p = fisher_two_sided(a, b, c, d)
    table.append({"peak_group": f"fisher_lost_only_vs_retained_only_up: OR={odds} p={p:.3g}"})
    write_tsv(outdir / f"{cid}_binding_vs_accessibility.tsv", table, ["peak_group", *CLASSES, "fraction_up_of_tested"])

    # Threshold-free view: is accessibility of lost-only peaks shifted relative to retained-only peaks?
    def lfcs(group):
        out = []
        for peak_id, peak in peaks.items():
            states = {s for s, n in peak["states"].items() if n and s != "unbound_both"}
            peak_da = da.get(peak_id)
            if states == {group} and peak_da and peak_da["log2FC"] not in ("", "NA"):
                out.append(float(peak_da["log2FC"]))
        return out
    lost_lfc, gained_lfc, kept_lfc = lfcs("lost_binding"), lfcs("gained_binding"), lfcs("retained_bound")
    shift = median(lost_lfc) - median(kept_lfc)

    tested = lambda g: g["accessibility_up"] + g["accessibility_ns"] + g["accessibility_down"]
    count = lambda d: sum(r["footprint_direction"] == d for r in changed_rows)
    summary = {
        "motif": motif_tag, "comparison": cid, "age": cfg.get("age", ""), "species": cfg["species"], "category": cfg["category"],
        "bound_peaks": sum(sum(contingency[g].values()) for g in contingency if g != "unbound"),
        "increased_CREs": count("increased"), "decreased_CREs": count("decreased"), "mixed_CREs": count("mixed"),
        "increased_opened": gained["accessibility_up"], "increased_closed": gained["accessibility_down"],
        "decreased_opened": lost["accessibility_up"], "decreased_closed": lost["accessibility_down"],
        "median_log2FC_increased": f"{median(gained_lfc):.3f}", "median_log2FC_decreased": f"{median(lost_lfc):.3f}",
        "median_log2FC_retained": f"{median(kept_lfc):.3f}",
        "lost_only_tested": tested(lost), "retained_only_tested": tested(kept), "retained_only_up": kept["accessibility_up"],
        "odds_ratio_up_lost_vs_retained": odds, "fisher_p": f"{p:.3g}",
        "log2FC_shift_lost_minus_retained": f"{shift:.3f}", "mannwhitney_z": f"{mann_whitney_z(lost_lfc, kept_lfc):.2f}",
    }
    tests = gene_function_tests(motif_tag, cfg, changed_rows, bound_genes, by_category)
    print(f"  {motif_tag} {cid}: increased={summary['increased_CREs']} decreased={summary['decreased_CREs']} "
          f"mixed={summary['mixed_CREs']}")
    return changed_rows, summary, tests


def cluster_changed(comps, changed_by_comp):
    """Merge overlapping changed CREs across comparisons; return clusters as {cid: [rows]} plus coordinates."""
    items = sorted(((r["chr"], int(r["start"]), int(r["end"]), cid, r) for cid in comps for r in changed_by_comp[cid]),
                   key=lambda x: (x[0], x[1]))
    clusters, current, cur_chr, cur_end = [], [], None, -1
    for item in items:
        if item[0] != cur_chr or item[1] >= cur_end:
            if current:
                clusters.append(current)
            current, cur_chr, cur_end = [], item[0], -1
        current.append(item)
        cur_end = max(cur_end, item[2])
    if current:
        clusters.append(current)
    out = []
    for cl in clusters:
        rows = defaultdict(list)
        for _, _, _, cid, r in cl:
            rows[cid].append(r)
        # One direction per comparison: a comparison with peaks of both directions in the cluster is mixed.
        dirs = {cid: (rs[0]["footprint_direction"] if len({r["footprint_direction"] for r in rs}) == 1 else "mixed")
                for cid, rs in rows.items()}
        best = {cid: max(rs, key=lambda r: r["n_sites_gained"] + r["n_sites_lost"]) for cid, rs in rows.items()}
        # Gene: from the peak nearest its protein-coding TSS.
        anchor = min(best.values(), key=lambda r: abs(r["distance_to_pc_TSS_bp"]) if r["distance_to_pc_TSS_bp"] != "" else 10**9)
        out.append({"cluster": f"{cl[0][0]}:{min(i[1] for i in cl)}-{max(i[2] for i in cl)}",
                    "dirs": dirs, "best": best, "anchor": anchor})
    return out


GENE_FIELDS = ["nearest_protein_coding_gene", "distance_to_pc_TSS_bp", *[f"{c}_sets" for c in CATEGORIES]]
# Per-comparison columns of the cross-comparison tables; full detail stays in <comparison>_footprint_change_CREs.tsv.
PER_COMP = ["footprint_direction", "footprint_log2fc", "peak_log2FC", "accessibility_class"]


def footprint_log2fc(r):
    """The site footprint change matching the peak's direction (the larger one for mixed peaks)."""
    fcs = [r[k] for k in ("max_gained_site_log2fc", "min_lost_site_log2fc") if r.get(k)]
    return max(fcs, key=lambda v: abs(float(v))) if fcs else ""


def per_comp_columns(cl, cfgs):
    row = {}
    for cfg in cfgs:
        cid = cfg["comparison_id"]
        r = cl["best"].get(cid, {})
        row[f"{label(cfg)}__footprint_direction"] = cl["dirs"].get(cid, "")
        row[f"{label(cfg)}__footprint_log2fc"] = footprint_log2fc(r)
        row[f"{label(cfg)}__peak_log2FC"] = r.get("peak_log2FC", "")
        row[f"{label(cfg)}__accessibility_class"] = r.get("accessibility_class", "")
    return row


def flagged(row):
    return any(row[f"{c}_sets"] for c in CATEGORIES)


def write_matrix(clusters, cfgs, path):
    rows = []
    for cl in clusters:
        dirs = list(cl["dirs"].values())
        row = {"cluster": cl["cluster"], "n_increased": dirs.count("increased"), "n_decreased": dirs.count("decreased"),
               "n_mixed": dirs.count("mixed"), **{k: cl["anchor"][k] for k in GENE_FIELDS},
               **per_comp_columns(cl, cfgs)}
        row["consistent"] = "yes" if not (row["n_increased"] and row["n_decreased"]) else "no"
        rows.append(row)
    rows.sort(key=lambda r: (-max(r["n_increased"], r["n_decreased"]), r["consistent"] != "yes", not flagged(r)))
    fields = ["cluster", "n_increased", "n_decreased", "n_mixed", "consistent", *GENE_FIELDS] + [
        f"{label(c)}__{k}" for c in cfgs for k in PER_COMP]
    write_tsv(path, rows, fields)


def pairwise_overlap(motif_tag, clusters, cfgs):
    out = []
    for a, b in itertools.combinations(cfgs, 2):
        ia, ib = a["comparison_id"], b["comparison_id"]
        for direction in DIRECTIONS:
            in_a = sum(cl["dirs"].get(ia) == direction for cl in clusters)
            in_b = sum(cl["dirs"].get(ib) == direction for cl in clusters)
            same = sum(cl["dirs"].get(ia) == direction and cl["dirs"].get(ib) == direction for cl in clusters)
            opposite = sum(cl["dirs"].get(ia) == direction and cl["dirs"].get(ib) == OPPOSITE[direction]
                           for cl in clusters)
            union = in_a + in_b - same
            out.append({"motif": motif_tag, "species": a["species"], "direction": direction,
                        "comparison_a": ia, "age_a": a["age"], "comparison_b": ib, "age_b": b["age"],
                        "n_a": in_a, "n_b": in_b, "shared_same_direction": same,
                        "shared_opposite_direction": opposite,
                        "jaccard_same_direction": f"{same / union:.4f}" if union else "0"})
    return out


def shared_tables(motif_tag, group, cfgs, clusters, outdir):
    """CREs changed in the same direction in >=2 comparisons of one share group, one file per direction."""
    comps = [c["comparison_id"] for c in cfgs]
    summaries = []
    for direction in DIRECTIONS:
        rows = []
        for cl in clusters:
            same = sum(cl["dirs"].get(c) == direction for c in comps)
            if same < 2:
                continue
            opposite = sum(cl["dirs"].get(c) == OPPOSITE[direction] for c in comps)
            classes = [cl["best"][c]["accessibility_class"] for c in comps if cl["dirs"].get(c) == direction]
            tier = ("tier1_all_comparisons" if same == len(comps) else
                    "tier2_recurrent_never_opposite" if not opposite else "tier3_opposite_somewhere")
            rows.append({"tier": tier, "share_group": group, "direction": direction, "n_comparisons": len(comps),
                         "n_same_direction": same, "n_opposite_direction": opposite,
                         "n_opened": classes.count("accessibility_up"), "n_closed": classes.count("accessibility_down"),
                         "cluster": cl["cluster"], **{k: cl["anchor"][k] for k in GENE_FIELDS},
                         **per_comp_columns(cl, cfgs)})
        rows.sort(key=lambda r: (r["tier"], -r["n_same_direction"], not flagged(r)))
        fields = ["tier", "n_same_direction", "n_opposite_direction", "n_opened", "n_closed", "cluster", *GENE_FIELDS] + [f"{label(c)}__{k}" for c in cfgs for k in PER_COMP]
        write_tsv(outdir / f"shared_{group}_{direction}.tsv", rows, fields)
        tiers = defaultdict(int)
        for r in rows:
            tiers[r["tier"].split("_")[0]] += 1
        print(f"  shared {group} {direction} ({len(comps)} comparisons): {len(rows)} recurring CREs; " +
              ", ".join(f"{k}={v}" for k, v in sorted(tiers.items())))
        summaries.append({"motif": motif_tag, "species": cfgs[0]["species"], "share_group": group,
                          "direction": direction, "comparisons": ",".join(comps),
                          "ages": ",".join(c["age"] for c in cfgs), "recurring_CREs": len(rows),
                          "tier1": tiers["tier1"], "tier2": tiers["tier2"], "tier3": tiers["tier3"],
                          "recurring_with_inflammation_gene": sum(bool(r["inflammation_sets"]) for r in rows),
                          "recurring_with_aging_gene": sum(bool(r["aging_sets"]) for r in rows)})
    return summaries


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    config, motif_ids = Path(sys.argv[1]), sys.argv[2:]
    comparisons = [r for r in load_comparisons(config) if r["cre_level"] == "yes"]
    species_list = sorted({c["species"] for c in comparisons})
    tss = {genome: load_tss(path) for genome, path in GTF.items()
           if any(c["genome"] == genome for c in comparisons)}
    gene_fn = {sp: load_gene_functions(sp) for sp in species_list}
    summaries, tests, pairwise, shared_summaries = [], [], [], []
    for motif_id in motif_ids:
        changed_by_comp, motif_tag = {}, None
        for cfg in comparisons:
            overview, name = find_overview(cfg, motif_id)
            motif_tag = motif_tag or f"{name}_{motif_id}"
            mdir = footprint_dir(cfg, motif_tag)
            mdir.mkdir(parents=True, exist_ok=True)
            da_path = da_dir(cfg) / "peak_differential_accessibility.tsv"
            changed, summary, t = process_comparison(motif_tag, cfg, overview, da_path, tss[cfg["genome"]],
                                                     gene_fn[cfg["species"]], mdir)
            changed_by_comp[cfg["comparison_id"]] = changed
            summaries.append(summary)
            tests.extend(t)
        for species in species_list:
            cfgs = [c for c in comparisons if c["species"] == species]
            clusters = cluster_changed([c["comparison_id"] for c in cfgs], changed_by_comp)
            odir = summary_dir(species) / "footprint_overlap" / motif_tag
            odir.mkdir(parents=True, exist_ok=True)
            write_matrix(clusters, cfgs, odir / f"cre_matrix_{species}.tsv")
            pairwise.extend(pairwise_overlap(motif_tag, clusters, cfgs))
            groups = defaultdict(list)
            for cfg in cfgs:
                if cfg["share_group"]:
                    groups[cfg["share_group"]].append(cfg)
            for group, members in groups.items():
                if len(members) >= 2:
                    shared_summaries.extend(shared_tables(motif_tag, group, members, clusters, odir))

    for sp in species_list:
        rows = [t for t in tests if t["species"] == sp]
        for t, q in zip(rows, bh([t["fisher_p"] for t in rows])):
            t["padj_bh"] = f"{q:.3g}"
            t["fisher_p"] = f"{t['fisher_p']:.3g}"
    write_by_species(lambda sp: summary_dir(sp) / f"cre_summary_{sp}.tsv", summaries, list(summaries[0].keys()),
                     lambda r: r["species"])
    write_by_species(lambda sp: summary_dir(sp) / f"footprint_gene_function_{sp}.tsv", tests,
                     [*[k for k in tests[0] if k != "genes_in_set"], "padj_bh", "genes_in_set"], lambda r: r["species"])
    write_by_species(lambda sp: summary_dir(sp) / f"footprint_overlap_pairwise_{sp}.tsv", pairwise,
                     list(pairwise[0].keys()), lambda r: r["species"])
    write_by_species(lambda sp: summary_dir(sp) / f"shared_summary_{sp}.tsv", shared_summaries,
                     list(shared_summaries[0].keys()), lambda r: r["species"])


if __name__ == "__main__":
    main()
