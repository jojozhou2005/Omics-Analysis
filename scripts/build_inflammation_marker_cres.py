#!/usr/bin/env python3
"""Inflammation marker CREs: peaks that open (or close) consistently across the acute LPS comparisons.

Defined from LPS only (MARKER_COMPARISONS, all mouse), so disease comparisons can later be scored
against the markers without circularity. Steps:
  1. Merge the peaks of the LPS studies into common CREs (any overlap). In each comparison a CRE takes
     the DESeq2 result of its overlapping peak with the smallest p-value; no peak / not tested -> NA.
  2. Call each CRE per comparison: up / down (padj < PADJ, DESeq2 tested against |log2FC| > 0.5) or ns.
  3. Marker tiers, per direction (up shown; down mirrors it). No tier allows a significant change in the
     opposite direction.
       tier1  core markers: significant in all CORE_COMPARISONS (every LPS comparison except 24 mo, which has
              almost no significant peaks) and log2FC > 0 in 24 mo as well
       tier2  supplementary, CREs that are not tier1 but pass one of (column `rule`):
              both_studies  significant in >= 1 comparison of EVERY study, log2FC > 0 in every tested one
              sig_2plus     significant in >= 2 comparisons, log2FC > 0 in >= MIN_SAME tested ones
              Both need >= MIN_TESTED comparisons tested. Most sig_2plus CREs are significant in GSE201815 only.
     Every output TSV starts with '#' lines stating these criteria (pandas: read_csv(..., comment="#")).
  4. Background: CREs tested in all comparisons, padj > BG_PADJ and |log2FC| < BG_LFC everywhere, sampled to
     match the markers' GC quintile x promoter x mean-baseMean quintile (BG_PER_MARKER per marker).
  5. Annotation: nearest protein-coding gene, inflammation / aging gene sets, curated repressor motifs and
     inflammatory activator motifs in the CRE (TOBIAS motif sites), and the TOBIAS footprint direction
     of each analysed repressor motif per comparison.

Writes summary_mouse/inflammation_markers/ (layout: microglia_config.py):
  lps_cre_matrix_mouse.tsv           every merged CRE: per-comparison log2FC / padj / call
  lps_tier1_CREs_mouse.tsv           tier1 (core) markers, both directions, annotated (used for disease mapping)
  lps_tier2_CREs_mouse.tsv           tier2 (supplementary) markers, same columns
  lps_background_CREs_mouse.tsv      matched stable CREs, same annotation
  lps_marker_summary_mouse.tsv       counts per tier / direction, and per-comparison support
  lps_marker_motifs_mouse.tsv        tier1 and tier1+2 markers vs background: fraction carrying each repressor /
                                     activator motif, Fisher
  lps_marker_gene_sets_mouse.tsv     genes near tier1 and tier1+2 markers vs background genes: Fisher per gene set

Usage: build_inflammation_marker_cres.py <comparisons.tsv>
"""

import bisect
import csv
import glob
import random
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_repressor_cre_table import GTF, bh, fisher_two_sided, load_tss, nearest  # noqa: E402
from dar_motif_enrichment import curated_repressors, motif_symbols  # noqa: E402
from gene_function_sets import CATEGORIES, annotate, load_gene_functions  # noqa: E402
from microglia_config import da_dir, footprint_dir, load_comparisons, read_tsv, summary_dir  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BATCH_ROOT = ROOT / "batch/Microglia"
REFS = ROOT / "fixed_pipeline/refs"
MARKER_COMPARISONS = ["GSE201815_LPS", "GSE201815_MIA_LPS", "GSE208346_3month_LPS", "GSE208346_14month_LPS",
                      "GSE208346_24month_LPS"]
CORE_COMPARISONS = MARKER_COMPARISONS[:4]
PADJ = 0.05
MIN_TESTED = 4
MIN_SAME = 4
BG_PADJ = 0.2
BG_LFC = 0.5
BG_PER_MARKER = 3
SEED = 1
# Inflammatory activators, to separate "repressor site in an NF-kB/AP-1/IRF/STAT enhancer" from repressor-only CREs.
ACTIVATORS = {"RELA", "REL", "NFKB1", "FOS", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "IRF1", "IRF3", "IRF7",
              "STAT1", "STAT2", "STAT3", "CEBPB", "SPI1"}
OUTDIR = summary_dir("mouse") / "inflammation_markers"


def peak_key(peak_id):
    chrom, rng = peak_id.strip('"').rsplit(":", 1)
    start, end = rng.split("-")
    return chrom, int(start), int(end)


def fnum(value):
    return None if value in ("", "NA", "nan") else float(value)


def merge_cres(peaks):
    """Merge (chrom, start, end) peaks overlapping by >= 1 bp; returns [(chrom, start, end, [peaks])]."""
    cres, current = [], None
    for p in sorted(peaks):
        if current and p[0] == current[0] and p[1] < current[2]:
            current[2] = max(current[2], p[2])
            current[3].append(p)
        else:
            if current:
                cres.append(tuple(current))
            current = [p[0], p[1], p[2], [p]]
    if current:
        cres.append(tuple(current))
    return cres


def call(res):
    if res is None or res["padj"] is None:
        return "NA"
    if res["padj"] < PADJ:
        return "up" if res["log2FC"] > 0 else "down"
    return "ns"


def tier(row, direction, studies):
    """(tier, rule) for one direction, or ("", "")."""
    sign = 1 if direction == "up" else -1
    tested = [c for c in MARKER_COMPARISONS if row[f"{c}__call"] != "NA"]
    if len(tested) < MIN_TESTED or row[f"n_sig_{'down' if direction == 'up' else 'up'}"] > 0:
        return "", ""
    same = [c for c in tested if sign * row[f"{c}__log2FC"] > 0]
    sig = [c for c in tested if row[f"{c}__call"] == direction]
    if all(c in sig for c in CORE_COMPARISONS) and len(same) == len(MARKER_COMPARISONS):
        return "tier1", "sig_all_core"
    if len(same) == len(tested) and all(any(c in sig for c in members) for members in studies.values()):
        return "tier2", "both_studies"
    if len(sig) >= 2 and len(same) >= MIN_SAME:
        return "tier2", "sig_2plus"
    return "", ""


def genomic_order(row):
    """chr1, chr2, ..., chr19, chrX, chrY, chrM, then other contigs; then start."""
    name = row["chr"][3:]
    rank = int(name) if name.isdigit() else {"X": 100, "Y": 101, "M": 102}.get(name, 200)
    return rank, row["chr"], row["start"]


def criteria(age, studies, timing):
    """'#' header lines stating how markers, background and tests are defined; written atop every TSV."""
    comps = lambda cs: ", ".join(f"{c} ({age[c]} old)" for c in cs)
    return [
        "LPS inflammation marker CREs, mouse microglia ATAC. Made by scripts/build_inflammation_marker_cres.py.",
        f"Defined from acute LPS vs control only: {comps(MARKER_COMPARISONS)}. No disease comparison used.",
        "Ages (incl. '3month' etc. in comparison names and '[age ...]' in column names) are the age of the mice when "
        "LPS was injected, NOT how long they were exposed. Every comparison is a single LPS injection harvested hours later:",
        *[f"  {study}: {timing[study]}" for study in studies],
        f"CRE = merged overlapping peaks of {', '.join(studies)}; per comparison the overlapping peak with the smallest "
        f"p-value is used. Call: up/down = DESeq2 padj < {PADJ} (tested against |log2FC| > 0.5), ns otherwise, NA = no peak.",
        "No marker is significant in the opposite direction in any comparison.",
        f"tier1 (core): significant in the same direction in all 4 of {', '.join(CORE_COMPARISONS)}, and log2FC in that "
        f"direction in {MARKER_COMPARISONS[4]} too (24 mo is not required to be significant: it has 11 up / 0 down DARs).",
        f"tier2 (supplementary), not tier1 but rule both_studies = significant in >= 1 comparison of each study and "
        f"log2FC in that direction in every tested comparison; or rule sig_2plus = significant in >= 2 comparisons and "
        f"log2FC in that direction in >= {MIN_SAME}; both need >= {MIN_TESTED} comparisons tested. Most sig_2plus CREs are "
        f"significant in GSE201815 only (one lab).",
        f"Background: CREs tested in all 5 comparisons, padj > {BG_PADJ} and |log2FC| < {BG_LFC} in each, sampled "
        f"{BG_PER_MARKER} per tier1+2 marker within GC quintile x promoter (TSS +/- 2 kb) x mean-baseMean quintile.",
    ]


def write_with_criteria(path, rows, fields, header, what):
    with open(path, "w", newline="") as handle:
        for line in [f"FILE: {what}"] + header:
            handle.write(f"# {line}\n")
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cre_features(cres, genome, workdir):
    """GC fraction and promoter flag (overlaps TSS +/- 2 kb) per CRE id, via bedtools."""
    bed = workdir / "cres.bed"
    with open(bed, "w") as handle:
        for cid, (chrom, start, end, _) in cres.items():
            handle.write(f"{chrom}\t{start}\t{end}\t{cid}\n")
    nuc = subprocess.run(["bedtools", "nuc", "-fi", str(REFS / genome / f"{genome}.fa"), "-bed", str(bed)],
                         check=True, capture_output=True, text=True).stdout.splitlines()[1:]
    gc = {f[3]: float(f[5]) for f in (line.split("\t") for line in nuc)}
    prom = subprocess.run(["bedtools", "intersect", "-u", "-a", str(bed), "-b", str(REFS / genome / f"{genome}.tss_2kb.bed")],
                          check=True, capture_output=True, text=True).stdout.splitlines()
    return gc, {line.split("\t")[3] for line in prom}


def motif_sites(cfgs, cre_of_peak):
    """{cre_id: set of motif names} for curated repressor and activator motifs, from TOBIAS BINDetect beds."""
    repressors = curated_repressors()
    found = {"repressor": defaultdict(set), "activator": defaultdict(set)}
    for cfg in {c["study"]: c for c in cfgs}.values():
        bind_dir = BATCH_ROOT / cfg["batch_dir"] / cfg["bindetect_dir"]
        for path in glob.glob(str(bind_dir / "*" / "beds" / "*_all.bed")):
            name = Path(path).parent.parent.name.rsplit("_", 1)[0]
            symbols = motif_symbols(name)
            kinds = [k for k, s in (("repressor", repressors), ("activator", ACTIVATORS)) if symbols & s]
            if not kinds:
                continue
            with open(path) as handle:
                for line in handle:
                    f = line.split("\t", 10)
                    cre = cre_of_peak.get((f[6], int(f[7]), int(f[8])))
                    if cre:
                        for k in kinds:
                            found[k][cre].add(name)
    return found


def footprint_calls(cfgs, cre_of_peak):
    """{cre_id: {motif_tag: {comparison: increased|decreased|mixed}}} from <comparison>_footprint_change_CREs.tsv."""
    calls = defaultdict(lambda: defaultdict(dict))
    for cfg in cfgs:
        cid = cfg["comparison_id"]
        for path in glob.glob(str(footprint_dir(cfg, "*") / f"{cid}_footprint_change_CREs.tsv")):
            tag = Path(path).parent.name
            for r in read_tsv(path):
                cre = cre_of_peak.get(peak_key(r["peak_id"]))
                if cre:
                    calls[cre][tag][cid] = r["footprint_direction"]
    return calls


def footprint_summary(per_motif):
    """'NR1H3_MA2337.1:increased(3)' entries, motifs whose footprint changed in >= 1 LPS comparison."""
    out = []
    for tag, by_comp in sorted(per_motif.items()):
        counts = Counter(by_comp.values())
        out.append(tag + ":" + ",".join(f"{d}({n})" for d, n in sorted(counts.items())))
    return ";".join(out)


def main():
    config = Path(sys.argv[1])
    allcfg = {c["comparison_id"]: c for c in load_comparisons(config)}
    cfgs = [allcfg[c] for c in MARKER_COMPARISONS]
    if any(c["species"] != "mouse" for c in cfgs):
        raise SystemExit("MARKER_COMPARISONS must all be mouse comparisons")
    genome = cfgs[0]["genome"]
    age = {c["comparison_id"]: c["age"] for c in cfgs}
    studies = defaultdict(list)
    for c in cfgs:
        studies[c["study"]].append(c["comparison_id"])
    timing = {c["study"]: c["age_note"].split("; dams")[0] for c in cfgs}
    OUTDIR.mkdir(parents=True, exist_ok=True)
    workdir = OUTDIR / ".work"
    workdir.mkdir(exist_ok=True)

    # 1. common CREs and per-comparison DESeq2 results
    da = {}
    for c in cfgs:
        da[c["comparison_id"]] = {
            peak_key(r["peak_id"]): {"log2FC": float(r["log2FC"]), "pvalue": fnum(r["pvalue"]), "padj": fnum(r["padj"]),
                                     "baseMean": float(r["baseMean"])}
            for r in read_tsv(da_dir(c) / "peak_differential_accessibility.tsv")}
    merged = merge_cres({p for res in da.values() for p in res})
    cres = {f"{chrom}:{start}-{end}": (chrom, start, end, members) for chrom, start, end, members in merged}
    cre_of_peak = {p: cid for cid, (_, _, _, members) in cres.items() for p in members}
    print(f"{len(cres)} merged CREs from {sum(len(v) for v in da.values())} comparison x peak results", flush=True)

    rows = []
    for cid, (chrom, start, end, members) in cres.items():
        row = {"cre": cid, "chr": chrom, "start": start, "end": end}
        means = []
        for comp in MARKER_COMPARISONS:
            hits = [da[comp][p] for p in members if p in da[comp]]
            res = min(hits, key=lambda h: h["pvalue"] if h["pvalue"] is not None else 2) if hits else None
            row[f"{comp}__log2FC"] = round(res["log2FC"], 3) if res else ""
            row[f"{comp}__padj"] = f"{res['padj']:.3g}" if res and res["padj"] is not None else ""
            row[f"{comp}__call"] = call(res)
            if res:
                means.append(res["baseMean"])
        row["n_tested"] = sum(row[f"{c}__call"] != "NA" for c in MARKER_COMPARISONS)
        row["n_sig_up"] = sum(row[f"{c}__call"] == "up" for c in MARKER_COMPARISONS)
        row["n_sig_down"] = sum(row[f"{c}__call"] == "down" for c in MARKER_COMPARISONS)
        lfcs = [row[f"{c}__log2FC"] for c in MARKER_COMPARISONS if row[f"{c}__call"] != "NA"]
        row["n_log2FC_pos"] = sum(v > 0 for v in lfcs)
        row["n_log2FC_neg"] = sum(v < 0 for v in lfcs)
        row["mean_log2FC"] = round(sum(lfcs) / len(lfcs), 3) if lfcs else ""
        row["mean_baseMean"] = round(sum(means) / len(means), 1) if means else 0
        row["n_sig_core_up"] = sum(row[f"{c}__call"] == "up" for c in CORE_COMPARISONS)
        row["n_sig_core_down"] = sum(row[f"{c}__call"] == "down" for c in CORE_COMPARISONS)
        row["direction"], row["tier"], row["rule"] = "", "", ""
        for direction in ("up", "down"):
            t, rule = tier(row, direction, studies)
            if t:
                row["direction"], row["tier"], row["rule"] = direction, t, rule
        rows.append(row)

    # 2. features, background
    gc, promoter = cre_features(cres, genome, workdir)
    tested_all = [r for r in rows if r["n_tested"] == len(MARKER_COMPARISONS)]
    gcs = sorted(gc[r["cre"]] for r in tested_all)
    gc_cuts = [gcs[int(len(gcs) * q / 5)] for q in (1, 2, 3, 4)]
    bms = sorted(r["mean_baseMean"] for r in tested_all)
    bm_cuts = [bms[int(len(bms) * q / 5)] for q in (1, 2, 3, 4)]
    for r in rows:
        r["gc"] = round(gc.get(r["cre"], 0), 3)
        r["promoter"] = r["cre"] in promoter
        r["stratum"] = (bisect.bisect_right(gc_cuts, r["gc"]), r["promoter"], bisect.bisect_right(bm_cuts, r["mean_baseMean"]))
    markers = [r for r in rows if r["tier"]]
    stable = defaultdict(list)
    for r in tested_all:
        if not r["tier"] and all(float(r[f"{c}__padj"] or 1) > BG_PADJ and abs(r[f"{c}__log2FC"]) < BG_LFC
                                 for c in MARKER_COMPARISONS):
            stable[r["stratum"]].append(r)
    rng = random.Random(SEED)
    need = Counter(r["stratum"] for r in markers)
    background = []
    for stratum, n in sorted(need.items()):
        pool = stable[stratum]
        background += rng.sample(pool, min(len(pool), n * BG_PER_MARKER))
    print(f"markers={len(markers)}; stable pool={sum(len(v) for v in stable.values())}; background={len(background)}")

    # 3. annotation
    tss = load_tss(GTF[genome])["protein_coding"]
    by_gene, _ = load_gene_functions("mouse")
    keep = {r["cre"] for r in markers + background}
    sites = motif_sites(cfgs, {p: c for p, c in cre_of_peak.items() if c in keep})
    fps = footprint_calls(cfgs, {p: c for p, c in cre_of_peak.items() if c in keep})
    for r in markers + background:
        gene, _, dist = nearest(r["chr"], (r["start"] + r["end"]) // 2, tss)
        r["nearest_protein_coding_gene"], r["distance_to_pc_TSS_bp"] = gene, dist
        r.update(annotate(gene, by_gene))
        r["repressor_motifs"] = ",".join(sorted(sites["repressor"][r["cre"]], key=str.upper))
        r["activator_motifs"] = ",".join(sorted(sites["activator"][r["cre"]], key=str.upper))
        r["repressor_footprint_changes"] = footprint_summary(fps[r["cre"]])

    per_comp = [f"{c}__{k}" for c in MARKER_COMPARISONS for k in ("log2FC", "padj", "call")]
    head = ["cre", "chr", "start", "end"]
    matrix_fields = head + ["direction", "tier", "rule", "n_tested", "n_sig_up", "n_sig_down", "n_sig_core_up",
                            "n_sig_core_down", "n_log2FC_pos", "n_log2FC_neg",
                            "mean_log2FC", "mean_baseMean", "gc", "promoter"] + per_comp
    rows.sort(key=genomic_order)
    header = criteria(age, studies, timing)
    write_with_criteria(OUTDIR / "lps_cre_matrix_mouse.tsv", rows, matrix_fields, header,
                        "every merged CRE, marker or not, in genomic order; tier empty = not a marker. n_sig_core_* counts the 4 core comparisons.")
    ann = ["nearest_protein_coding_gene", "distance_to_pc_TSS_bp", *[f"{c}_sets" for c in CATEGORIES],
           "repressor_motifs", "activator_motifs", "repressor_footprint_changes"]
    marker_fields = head + ["direction", "tier", "rule", "n_tested", "n_sig_up", "n_sig_down", "n_sig_core_up",
                            "n_sig_core_down", "n_log2FC_pos", "n_log2FC_neg",
                            "mean_log2FC", "mean_baseMean", "gc", "promoter"] + ann + per_comp
    markers.sort(key=genomic_order)
    background.sort(key=genomic_order)
    for t, what in (("tier1", "core markers; the set mapped onto disease models"), ("tier2", "supplementary markers")):
        write_with_criteria(OUTDIR / f"lps_{t}_CREs_mouse.tsv", [r for r in markers if r["tier"] == t], marker_fields,
                            header, f"{t} ({what}), both directions, in genomic order (chr1..chr19, chrX, start).")
    (OUTDIR / "lps_marker_CREs_mouse.tsv").unlink(missing_ok=True)
    write_with_criteria(OUTDIR / "lps_background_CREs_mouse.tsv", background, marker_fields, header,
                        "matched stable background CREs (not markers), same columns as lps_tier1_CREs_mouse.tsv, in genomic order.")

    # 4. summary
    summary = []
    for direction in ("up", "down"):
        for t in ("tier1", "tier2", "tier1+2"):
            sub = [r for r in markers if r["direction"] == direction and (t == "tier1+2" or r["tier"] == t)]
            row = {"direction": direction, "tier": t, "n_CREs": len(sub),
                   "promoter_fraction": round(sum(r["promoter"] for r in sub) / len(sub), 3) if sub else "",
                   "with_repressor_footprint_change": sum(bool(r["repressor_footprint_changes"]) for r in sub)}
            for c in MARKER_COMPARISONS:
                row[f"{c} [age {age[c]}]__significant"] = sum(r[f"{c}__call"] == direction for r in sub)
            summary.append(row)
    bg_row = {"direction": "background", "tier": "", "n_CREs": len(background),
              "promoter_fraction": round(sum(r["promoter"] for r in background) / len(background), 3) if background else "",
              "with_repressor_footprint_change": sum(bool(r["repressor_footprint_changes"]) for r in background)}
    summary.append(bg_row)
    write_with_criteria(OUTDIR / "lps_marker_summary_mouse.tsv", summary, list(summary[0].keys()), header,
                        "number of markers per direction and tier, and how many are significant in each comparison.")

    # 5. motifs: fraction of markers vs matched background carrying each repressor / activator motif
    motif_tests = []
    marker_sets = {"tier1": ("tier1",), "tier1+2": ("tier1", "tier2")}
    for (direction, set_name) in [(d, m) for d in ("up", "down") for m in marker_sets]:
        sub = [r for r in markers if r["direction"] == direction and r["tier"] in marker_sets[set_name]]
        for kind in ("repressor", "activator"):
            names = sorted({n for r in sub + background for n in sites[kind][r["cre"]]}, key=str.upper)
            for name in names:
                a = sum(name in sites[kind][r["cre"]] for r in sub)
                c = sum(name in sites[kind][r["cre"]] for r in background)
                b, d = len(sub) - a, len(background) - c
                motif_tests.append({"direction": direction, "marker_set": set_name, "motif_kind": kind, "motif": name, "markers": len(sub),
                                    "markers_with_motif": a, "marker_fraction": round(a / len(sub), 3),
                                    "background": len(background), "background_with_motif": c,
                                    "background_fraction": round(c / len(background), 3),
                                    "odds_ratio": round(a * d / (b * c), 3) if b and c else "inf",
                                    "fisher_p": fisher_two_sided(a, b, c, d)})
    for t, q in zip(motif_tests, bh([t["fisher_p"] for t in motif_tests])):
        t["padj_bh"] = q
    motif_tests.sort(key=lambda t: (t["direction"] != "up", t["marker_set"], t["fisher_p"]))
    for t in motif_tests:
        t["fisher_p"], t["padj_bh"] = f"{t['fisher_p']:.3g}", f"{t['padj_bh']:.3g}"
    write_with_criteria(OUTDIR / "lps_marker_motifs_mouse.tsv", motif_tests, list(motif_tests[0].keys()), header,
                        "per marker set (tier1, tier1+2) and curated repressor / inflammatory activator motif: CREs with "
                        "a TOBIAS motif site, markers vs background; two-sided Fisher, BH over the whole table.")

    # 6. gene sets: genes near tier1 / tier1+2 markers vs genes near background CREs
    tests = []
    bg_genes = {r["nearest_protein_coding_gene"] for r in background if r["nearest_protein_coding_gene"]}
    for (direction, set_name) in [(d, m) for d in ("up", "down") for m in marker_sets]:
        genes = {r["nearest_protein_coding_gene"] for r in markers if r["direction"] == direction
                 and r["tier"] in marker_sets[set_name] and r["nearest_protein_coding_gene"]}
        bg = bg_genes - genes
        for cat in CATEGORIES:
            sets = sorted({s for g in genes | bg for s in annotate(g, by_gene)[f"{cat}_sets"].split(",") if s})
            for s in sets:
                a = sorted(g for g in genes if s in annotate(g, by_gene)[f"{cat}_sets"].split(","))
                c = sum(s in annotate(g, by_gene)[f"{cat}_sets"].split(",") for g in bg)
                b, d = len(genes) - len(a), len(bg) - c
                odds = (len(a) * d / (b * c)) if b and c else float("inf")
                tests.append({"direction": direction, "marker_set": set_name, "category": cat, "gene_set": s, "marker_genes": len(genes),
                              "marker_genes_in_set": len(a), "background_genes": len(bg), "background_in_set": c,
                              "odds_ratio": round(odds, 3), "fisher_p": fisher_two_sided(len(a), b, c, d),
                              "genes_in_set": ",".join(a)})
    for t, q in zip(tests, bh([t["fisher_p"] for t in tests])):
        t["padj_bh"] = q
    tests.sort(key=lambda t: t["fisher_p"])
    for t in tests:
        t["fisher_p"], t["padj_bh"] = f"{t['fisher_p']:.3g}", f"{t['padj_bh']:.3g}"
    write_with_criteria(OUTDIR / "lps_marker_gene_sets_mouse.tsv", tests,
              ["direction", "marker_set", "category", "gene_set", "marker_genes", "marker_genes_in_set", "background_genes",
               "background_in_set", "odds_ratio", "fisher_p", "padj_bh", "genes_in_set"], header,
              "per marker set (tier1, tier1+2): nearest protein-coding genes of markers vs of background CREs, "
              "inflammation / aging gene sets (MSigDB 2025.1, GenAge); two-sided Fisher, BH over the whole table.")

    for r in summary:
        print({k: v for k, v in r.items() if "__" not in k})
    for direction in ("up", "down"):
        top = [r["nearest_protein_coding_gene"] for r in markers if r["direction"] == direction and r["tier"] == "tier1"][:25]
        print(direction, "tier1 top genes:", ",".join(top))


if __name__ == "__main__":
    main()
