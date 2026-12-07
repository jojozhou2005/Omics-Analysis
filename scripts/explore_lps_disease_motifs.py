#!/usr/bin/env python3
"""Exploratory (2026-10-25): what drives shared vs LPS-only vs disease-only CREs, and an Irf8 KO control.

Reads existing outputs only and writes everything to summary_mouse/inflammation_markers/exploratory_20261025/.
Nothing upstream is modified.

Part 1, three-way split (per disease comparison with >= MIN_DARS opened DARs). Every element is represented by
the disease study's own peak, so GC, accessibility and motif calls (TOBIAS BINDetect beds of that study) are
comparable between classes. Classes (disease peak vs the LPS CRE matrix, any overlap):
  shared            opened in disease (padj < PADJ, log2FC > 0) and opened by LPS (tier1/tier2 marker, or
                    significant up in >= 1 LPS comparison and never significant down)
  lps_only          LPS tier1/tier2 opening marker whose disease peak is NOT significantly changed in disease
  disease_only      opened in disease; in LPS peaks but never significant in any LPS comparison
  disease_only_nolps opened in disease; no peak in either LPS study
  background        stable in disease (padj > 0.2, |log2FC| < 0.5) and in LPS (never significant), sampled
                    BG_PER per element of each class within GC quintile x promoter x baseMean quintile
Each class is tested against its own matched background for all JASPAR motifs (Fisher, BH within class).

Part 2, Irf8 KO control: tier1 LPS markers mapped onto the two Irf8 KO comparisons exactly as
map_markers_to_disease.py does for disease, plus the reverse overlap (Irf8 KO DARs vs LPS).

Usage: explore_lps_disease_motifs.py <comparisons.tsv>
"""

import bisect
import glob
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_inflammation_marker_cres import OUTDIR, fnum, peak_key, write_with_criteria  # noqa: E402
from build_repressor_cre_table import bh, fisher_two_sided, mann_whitney_z, median  # noqa: E402
from dar_motif_enrichment import BATCH_ROOT, peak_features  # noqa: E402
from map_markers_to_disease import CLASSES, classify, lookup, peak_index, read_commented, two_sided_p  # noqa: E402
from microglia_config import da_dir, load_comparisons  # noqa: E402

PADJ = 0.05
MIN_DARS = 100
BG_PER = 3
SEED = 1
EXPDIR = OUTDIR / "exploratory_20261025"
SPLIT = ["shared", "lps_only", "disease_only", "disease_only_nolps"]


def lps_index(matrix):
    by_chrom = defaultdict(list)
    for r in matrix:
        by_chrom[r["chr"]].append((int(r["start"]), int(r["end"]), r))
    index = {}
    for chrom, items in by_chrom.items():
        items.sort(key=lambda x: x[0])
        index[chrom] = ([x[0] for x in items], items, max(e - s for s, e, _ in items))
    return index


def lps_hits(index, chrom, start, end):
    if chrom not in index:
        return []
    starts, items, longest = index[chrom]
    lo = bisect.bisect_left(starts, start - longest)
    return [x[2] for x in items[lo:bisect.bisect_left(starts, end)] if x[1] > start]


def lps_state(hits):
    """marker_up / sig_up / sig_down / no_change / no_peak, for the LPS CREs overlapping one disease peak."""
    if not hits:
        return "no_peak"
    if any(h["tier"] in ("tier1", "tier2") and h["direction"] == "up" for h in hits):
        return "marker_up"
    if any(int(h["n_sig_down"]) > 0 for h in hits):
        return "sig_down"
    if any(int(h["n_sig_up"]) > 0 for h in hits):
        return "sig_up"
    return "no_change"


def motif_presence(cfg, keep):
    """{motif name: set of peaks} for the study's BINDetect beds, restricted to peaks in keep."""
    bind_dir = BATCH_ROOT / cfg["batch_dir"] / cfg["bindetect_dir"]
    present = {}
    for path in glob.glob(str(bind_dir / "*" / "beds" / "*_all.bed")):
        name = Path(path).parent.parent.name  # e.g. FOSL1_MA0477.3
        hits = set()
        with open(path) as handle:
            for line in handle:
                f = line.split("\t", 10)
                key = (f[6], int(f[7]), int(f[8]))
                if key in keep:
                    hits.add(key)
        present[name] = hits
    return present


def three_way(cfg, lidx, header):
    cid = cfg["comparison_id"]
    rows = {}
    for r in read_commented(da_dir(cfg) / "peak_differential_accessibility.tsv"):
        padj = fnum(r["padj"])
        if padj is None:
            continue
        rows[peak_key(r["peak_id"])] = (float(r["log2FC"]), padj, float(r["baseMean"]))
    groups = defaultdict(list)
    for p, (lfc, padj, _) in rows.items():
        state = lps_state(lps_hits(lidx, *p))
        if padj < PADJ and lfc > 0:
            cls = {"marker_up": "shared", "sig_up": "shared", "no_change": "disease_only", "no_peak": "disease_only_nolps"}.get(state)
        elif padj >= PADJ and state == "marker_up":
            cls = "lps_only"
        elif padj > 0.2 and abs(lfc) < 0.5 and state == "no_change":
            cls = "stable"
        else:
            cls = None
        if cls:
            groups[cls].append(p)

    peaks = [p for cls in groups.values() for p in cls]
    workdir = EXPDIR / f".work_{cid}"
    workdir.mkdir(parents=True, exist_ok=True)
    gc, promoter = peak_features(peaks, cfg["genome"], workdir)
    gcs = sorted(gc[p] for p in peaks)
    bms = sorted(rows[p][2] for p in peaks)
    gc_cuts = [gcs[int(len(gcs) * q / 5)] for q in (1, 2, 3, 4)]
    bm_cuts = [bms[int(len(bms) * q / 5)] for q in (1, 2, 3, 4)]
    stratum = {p: (bisect.bisect_right(gc_cuts, gc[p]), p in promoter, bisect.bisect_right(bm_cuts, rows[p][2])) for p in peaks}
    pool = defaultdict(list)
    for p in groups["stable"]:
        pool[stratum[p]].append(p)

    rng = random.Random(SEED)
    background = {}
    for cls in SPLIT:
        bg = []
        for s, n in sorted(Counter(stratum[p] for p in groups[cls]).items()):
            bg += rng.sample(pool[s], min(len(pool[s]), n * BG_PER))
        background[cls] = bg

    keep = set(peaks)
    present = motif_presence(cfg, keep)
    tests, counts = [], []
    for cls in SPLIT:
        fg, bg = groups[cls], background[cls]
        counts.append({"comparison": cid, "age": cfg["age"], "class": cls, "elements": len(fg), "matched_background": len(bg),
                       "median_disease_log2FC": round(median([rows[p][0] for p in fg]), 3) if fg else "",
                       "promoter_fraction": round(sum(p in promoter for p in fg) / len(fg), 3) if fg else "",
                       "background_promoter_fraction": round(sum(p in promoter for p in bg) / len(bg), 3) if bg else ""})
        if len(fg) < 20 or not bg:
            continue
        cls_tests = []
        for name, hits in present.items():
            a = sum(p in hits for p in fg)
            c = sum(p in hits for p in bg)
            b, d = len(fg) - a, len(bg) - c
            cls_tests.append({"comparison": cid, "class": cls, "motif": name, "elements": len(fg), "with_motif": a,
                              "fraction": round(a / len(fg), 3), "background": len(bg), "background_with_motif": c,
                              "background_fraction": round(c / len(bg), 3),
                              "odds_ratio": round(a * d / (b * c), 3) if b and c else ("inf" if a else 0),
                              "fisher_p": fisher_two_sided(a, b, c, d)})
        for t, q in zip(cls_tests, bh([t["fisher_p"] for t in cls_tests])):
            t["padj_bh"] = q
        tests += cls_tests
    for t in tests:
        t["fisher_p"], t["padj_bh"] = f"{t['fisher_p']:.3g}", f"{t['padj_bh']:.3g}"
    return counts, tests


def irf8_control(cfgs, header):
    markers = read_commented(OUTDIR / "lps_tier1_CREs_mouse.tsv")
    background = read_commented(OUTDIR / "lps_background_CREs_mouse.tsv")
    summary = []
    for c in cfgs:
        cid = c["comparison_id"]
        index = peak_index(c)
        for r in markers + background:
            res = lookup(index, r["chr"], int(r["start"]), int(r["end"]))
            r[f"{cid}__log2FC"] = round(res["log2FC"], 3) if res else ""
            r[f"{cid}__class"] = classify(res, r["direction"] or "up")
        bg_lfc = [r[f"{cid}__log2FC"] for r in background if r[f"{cid}__log2FC"] != ""]
        for direction in ("up", "down"):
            sub = [r for r in markers if r["direction"] == direction]
            lfc = [r[f"{cid}__log2FC"] for r in sub if r[f"{cid}__log2FC"] != ""]
            sign = 1 if direction == "up" else -1
            a = sum(1 for v in lfc if sign * v > 0)
            c_ = sum(1 for v in bg_lfc if sign * v > 0)
            z = mann_whitney_z(lfc, bg_lfc)
            counts = Counter(r[f"{cid}__class"] for r in sub)
            summary.append({"comparison": cid, "age": c["age"], "lps_direction": direction, "markers": len(sub), "detected": len(lfc),
                            **{k: counts.get(k, 0) for k in CLASSES},
                            "fraction_in_lps_direction": round(a / len(lfc), 3) if lfc else "",
                            "background_fraction_in_lps_direction": round(c_ / len(bg_lfc), 3) if bg_lfc else "",
                            "median_log2FC_markers": round(median(lfc), 3) if lfc else "",
                            "median_log2FC_background": round(median(bg_lfc), 3) if bg_lfc else "",
                            "mannwhitney_z": round(z, 2), "mannwhitney_p": f"{two_sided_p(z):.3g}"})
    return summary


def reverse(cfgs, lidx):
    out = []
    for c in cfgs:
        dars = {"up": [], "down": []}
        for r in read_commented(da_dir(c) / "peak_differential_accessibility.tsv"):
            padj = fnum(r["padj"])
            if padj is not None and padj < PADJ:
                dars["up" if float(r["log2FC"]) > 0 else "down"].append(peak_key(r["peak_id"]))
        for direction, peaks in dars.items():
            counts = Counter()
            for p in peaks:
                hits = lps_hits(lidx, *p)
                opp = "down" if direction == "up" else "up"
                if not hits:
                    counts["no_lps_peak"] += 1
                elif any(h["direction"] == direction and h["tier"] in ("tier1", "tier2") for h in hits):
                    counts["lps_marker_same"] += 1
                elif any(int(h[f"n_sig_{direction}"]) > 0 and int(h[f"n_sig_{opp}"]) == 0 for h in hits):
                    counts["lps_sig_same"] += 1
                elif any(int(h[f"n_sig_{opp}"]) > 0 for h in hits):
                    counts["lps_sig_opposite"] += 1
                else:
                    counts["lps_no_change"] += 1
            row = {"comparison": c["comparison_id"], "age": c["age"], "direction": direction, "DARs": len(peaks)}
            for k in ("lps_marker_same", "lps_sig_same", "lps_sig_opposite", "lps_no_change", "no_lps_peak"):
                row[k] = counts[k]
                row[f"{k}_pct"] = round(100 * counts[k] / len(peaks), 1) if peaks else ""
            out.append(row)
    return out


def main():
    cfg = load_comparisons(Path(sys.argv[1]))
    EXPDIR.mkdir(parents=True, exist_ok=True)
    lidx = lps_index(read_commented(OUTDIR / "lps_cre_matrix_mouse.tsv"))
    diseases = [c for c in cfg if c["species"] == "mouse" and c["category"] == "disease" and c["cre_level"] == "yes"]
    irf8 = [c for c in cfg if c["species"] == "mouse" and c["category"] == "genetic" and c["cre_level"] == "yes"]

    base = ["EXPLORATORY (2026-10-25), not part of the main pipeline; made by scripts/explore_lps_disease_motifs.py from "
            "existing outputs, which it does not modify.",
            "LPS sets come from ../lps_cre_matrix_mouse.tsv (tier1 / tier2 markers defined from 5 acute LPS comparisons; "
            "LPS ages = age at a single injection, harvest 2 h or 18 h later)."]
    split_header = base + [
        "Three-way split per disease comparison with >= 100 opened DARs, in the disease study's own peaks:",
        "  shared = opened in disease (padj < 0.05, log2FC > 0) and opened by LPS (tier1/tier2 marker, or significant up in "
        ">= 1 LPS comparison, never significant down);",
        "  lps_only = LPS tier1/tier2 opening marker whose disease peak is not significant in disease (padj >= 0.05);",
        "  disease_only = opened in disease, in LPS peaks but never significant in LPS; disease_only_nolps = opened in "
        "disease, no peak in either LPS study.",
        f"Background per class: peaks stable in disease (padj > 0.2, |log2FC| < 0.5) and in LPS (never significant), {BG_PER} per "
        "element within GC quintile x promoter (TSS +/- 2 kb) x disease baseMean quintile.",
        "Motif = TOBIAS motif site in the peak (disease study's BINDetect beds, all JASPAR motifs); Fisher test per motif, "
        "BH within each comparison x class.",
        "Caveat: lps_only CREs are not significant in disease but may still trend up (see ../disease_mapping/).",
    ]
    all_counts, all_tests = [], []
    for c in diseases:
        n_up = sum(1 for r in read_commented(da_dir(c) / "peak_differential_accessibility.tsv")
                   if fnum(r["padj"]) is not None and fnum(r["padj"]) < PADJ and float(r["log2FC"]) > 0)
        if n_up < MIN_DARS:
            print(f"skip {c['comparison_id']}: {n_up} opened DARs")
            continue
        counts, tests = three_way(c, lidx, split_header)
        all_counts += counts
        all_tests += tests
        for r in counts:
            print(r)
    write_with_criteria(EXPDIR / "three_way_counts_mouse.tsv", all_counts, list(all_counts[0].keys()), split_header,
                        "number of elements per class and comparison, with their matched background.")
    write_with_criteria(EXPDIR / "three_way_motifs_mouse.tsv", all_tests, list(all_tests[0].keys()), split_header,
                        "every JASPAR motif x class x comparison: fraction with a site vs matched background, Fisher, BH.")

    irf8_header = base + [
        "Irf8 KO as a non-inflammatory perturbation control. Comparisons: " +
        "; ".join(f"{c['comparison_id']} ({c['treatment']} vs {c['control']}, age {c['age']}, n = {c['n_treatment']} vs "
                  f"{c['n_control']})" for c in irf8) + ".",
        "Part A: tier1 LPS markers mapped onto Irf8 KO exactly as ../disease_mapping/ does for disease (overlapping peak with "
        "smallest p; classes same_sig / same_trend / opposite_trend / opposite_sig / not_detected; Mann-Whitney markers vs "
        "matched background).",
        "Part B (irf8_DARs_vs_LPS): each Irf8 KO DAR (padj < 0.05) vs the LPS CRE matrix: lps_marker_same (tier1/tier2 same "
        "direction), lps_sig_same, lps_sig_opposite, lps_no_change, no_lps_peak.",
        "Caveat: GSE266421_IRF8KO pools P9 and P14 pups (age-confounded); Irf8 KO changes ~10-17k peaks, far more than any "
        "disease model here.",
    ]
    summary = irf8_control(irf8, irf8_header)
    write_with_criteria(EXPDIR / "irf8ko_tier1_summary_mouse.tsv", summary, list(summary[0].keys()), irf8_header,
                        "per Irf8 KO comparison x LPS direction: how tier1 markers behave, vs matched background.")
    rev = reverse(irf8, lidx)
    write_with_criteria(EXPDIR / "irf8ko_DARs_vs_LPS_mouse.tsv", rev, list(rev[0].keys()), irf8_header,
                        "per Irf8 KO comparison and direction: its DARs split by LPS response.")
    for r in summary + rev:
        print(r)


if __name__ == "__main__":
    main()
