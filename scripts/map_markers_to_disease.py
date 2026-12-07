#!/usr/bin/env python3
"""Map tier1 LPS marker CREs onto the mouse disease comparisons.

Reads summary_mouse/inflammation_markers/lps_tier1_CREs_mouse.tsv and lps_background_CREs_mouse.tsv
(from build_inflammation_marker_cres.py) and, for every mouse disease comparison in the config
(category == "disease", cre_level == "yes"):
  1. finds each CRE's overlapping peak(s) in that study (any overlap; smallest p-value wins; none -> not_detected);
  2. classifies the CRE relative to its LPS direction:
       same_sig        significant (padj < PADJ) in the LPS direction
       same_trend      log2FC in the LPS direction, not significant
       opposite_trend  log2FC against the LPS direction, not significant
       opposite_sig    significant against the LPS direction
       not_detected    no peak in that study, or not tested by DESeq2
  3. tests, per comparison and LPS direction, whether marker log2FC is shifted vs the matched background CREs
     (Mann-Whitney, normal approximation) and whether markers move in the LPS direction more often than
     background CREs do (Fisher). BH over the summary table.
Most disease comparisons have very few DARs, so the distribution tests carry the signal, not per-CRE calls.

Writes summary_mouse/inflammation_markers/disease_mapping/:
  tier1_in_disease_mouse.tsv           one row per tier1 CRE: LPS annotation + per disease comparison log2FC/padj/class
  tier1_in_disease_summary_mouse.tsv   per comparison x LPS direction: class counts, median log2FC, tests
  disease_DARs_vs_LPS_mouse.tsv        the reverse question: of each disease comparison's DARs, how many respond
                                       to LPS (marker tier, same / opposite direction) and how many are disease-specific

Usage: map_markers_to_disease.py <comparisons.tsv>
"""

import bisect
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_inflammation_marker_cres import MARKER_COMPARISONS, OUTDIR, fnum, peak_key, write_with_criteria  # noqa: E402
from build_repressor_cre_table import bh, fisher_two_sided, mann_whitney_z, median  # noqa: E402
from microglia_config import da_dir, load_comparisons  # noqa: E402

PADJ = 0.05
CLASSES = ["same_sig", "same_trend", "opposite_trend", "opposite_sig", "not_detected"]
MAPDIR = OUTDIR / "disease_mapping"
LPS_COLUMNS = ["cre", "chr", "start", "end", "direction", "tier", "mean_log2FC", "nearest_protein_coding_gene",
               "distance_to_pc_TSS_bp", "inflammation_sets", "aging_sets", "repressor_motifs", "activator_motifs",
               "repressor_footprint_changes"]


def read_commented(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))


def peak_index(cfg):
    """{chrom: (sorted starts, [(start, end, result)])} for one comparison's DESeq2 table."""
    by_chrom = defaultdict(list)
    for r in read_commented(da_dir(cfg) / "peak_differential_accessibility.tsv"):
        chrom, start, end = peak_key(r["peak_id"])
        by_chrom[chrom].append((start, end, {"log2FC": float(r["log2FC"]), "pvalue": fnum(r["pvalue"]),
                                             "padj": fnum(r["padj"])}))
    index = {}
    for chrom, peaks in by_chrom.items():
        peaks.sort(key=lambda p: p[0])
        index[chrom] = ([p[0] for p in peaks], peaks, max(p[1] - p[0] for p in peaks))
    return index


def lookup(index, chrom, start, end):
    """Overlapping peak with the smallest p-value (untested peaks last), or None."""
    if chrom not in index:
        return None
    starts, peaks, longest = index[chrom]
    lo = bisect.bisect_left(starts, start - longest)
    hits = [p[2] for p in peaks[lo:bisect.bisect_left(starts, end)] if p[1] > start]
    tested = [h for h in hits if h["padj"] is not None]
    return min(tested, key=lambda h: h["pvalue"]) if tested else None


def classify(res, direction):
    if res is None:
        return "not_detected"
    same = (res["log2FC"] > 0) == (direction == "up")
    if res["padj"] < PADJ:
        return "same_sig" if same else "opposite_sig"
    return "same_trend" if same else "opposite_trend"


def two_sided_p(z):
    return math.erfc(abs(z) / math.sqrt(2)) if not math.isnan(z) else float("nan")


def n_used(c):
    """Replicates DESeq2 actually used (after config/microglia_sample_exclusions.tsv), from deseq2_summary.txt."""
    kv = dict(line.strip().split("=", 1) for line in open(da_dir(c) / "deseq2_summary.txt") if "=" in line)
    excl = da_dir(c) / "excluded_samples.tsv"
    dropped = [r.split("\t")[1] for r in excl.read_text().splitlines()[1:]] if excl.exists() else []
    note = f" (QC-failed {', '.join(dropped)} excluded)" if dropped else ""
    return f"{kv['n_treatment']} vs {kv['n_control']}{note}"


def header_lines(diseases, n_markers, n_background):
    return [
        "Tier1 LPS marker CREs mapped onto mouse disease comparisons. Made by scripts/map_markers_to_disease.py.",
        f"Markers: {n_markers} tier1 CREs from ../lps_tier1_CREs_mouse.tsv, defined only from acute LPS "
        f"({', '.join(MARKER_COMPARISONS)}): significant in the same direction in all 4 non-24 mo comparisons, same "
        f"sign at 24 mo. LPS ages are age at a single injection (harvest 2 h or 18 h later); see that file's header.",
        f"Background: {n_background} CREs stable under LPS, matched to markers on GC x promoter x accessibility "
        f"(../lps_background_CREs_mouse.tsv).",
        "Disease comparisons (age of mice at sampling; disease models are chronic, unlike the acute LPS):",
        *[f"  {c['comparison_id']}: {c['treatment']} vs {c['control']}, age {c['age']}"
          f"{' (' + c['age_note'] + ')' if c['age_note'] else ''}; n = {n_used(c)}"
          for c in diseases],
        "Mapping: a CRE takes the overlapping peak (>= 1 bp) of that study with the smallest p-value; no tested peak = not_detected.",
        f"Class vs the CRE's LPS direction: same_sig / opposite_sig = DESeq2 padj < {PADJ} (tested against |log2FC| > 0.5) "
        "in / against the LPS direction; same_trend / opposite_trend = log2FC sign only, not significant.",
        "Tests per comparison x LPS direction: Mann-Whitney of disease log2FC, markers vs background (z > 0 = markers higher); "
        "Fisher of fraction moving in the LPS direction, markers vs background; BH over the summary table.",
        "Caveat: GSE296025 CD11c+ is a plaque-associated subpopulation vs all microglia of WT littermates, so part of its "
        "signal is cell-state composition. GSE266421_5xFAD and CD11c- have < 20 DARs in total.",
        "QC: samples that FAIL QC are excluded when their group keeps >= 2 replicates (config/microglia_sample_exclusions.tsv); "
        "GSE201815 is kept whole because no group has 2 passing replicates. Results before exclusion: "
        "archive/superseded_with_qc_failed_samples_20261103/.",
    ]


def main():
    config = Path(sys.argv[1])
    diseases = [c for c in load_comparisons(config)
                if c["species"] == "mouse" and c["category"] == "disease" and c["cre_level"] == "yes"]
    markers = read_commented(OUTDIR / "lps_tier1_CREs_mouse.tsv")
    background = read_commented(OUTDIR / "lps_background_CREs_mouse.tsv")
    MAPDIR.mkdir(parents=True, exist_ok=True)

    for c in diseases:
        cid = c["comparison_id"]
        index = peak_index(c)
        for r in markers + background:
            res = lookup(index, r["chr"], int(r["start"]), int(r["end"]))
            r[f"{cid}__log2FC"] = round(res["log2FC"], 3) if res else ""
            r[f"{cid}__padj"] = f"{res['padj']:.3g}" if res else ""
            # background CREs have no LPS direction; classify them as if "up" so "same" means log2FC > 0
            r[f"{cid}__class"] = classify(res, r["direction"] or "up")

    summary = []
    for c in diseases:
        cid = c["comparison_id"]
        bg_lfc = [r[f"{cid}__log2FC"] for r in background if r[f"{cid}__log2FC"] != ""]
        for direction in ("up", "down"):
            sub = [r for r in markers if r["direction"] == direction]
            lfc = [r[f"{cid}__log2FC"] for r in sub if r[f"{cid}__log2FC"] != ""]
            counts = Counter(r[f"{cid}__class"] for r in sub)
            sign = 1 if direction == "up" else -1
            a = sum(1 for v in lfc if sign * v > 0)
            c_ = sum(1 for v in bg_lfc if sign * v > 0)
            z = mann_whitney_z(lfc, bg_lfc)
            summary.append({
                "comparison": cid, "age": c["age"], "lps_direction": direction, "markers": len(sub),
                "detected": len(lfc), **{k: counts.get(k, 0) for k in CLASSES},
                "fraction_in_lps_direction": round(a / len(lfc), 3) if lfc else "",
                "background_fraction_in_lps_direction": round(c_ / len(bg_lfc), 3) if bg_lfc else "",
                "fisher_p": fisher_two_sided(a, len(lfc) - a, c_, len(bg_lfc) - c_) if lfc and bg_lfc else float("nan"),
                "median_log2FC_markers": round(median(lfc), 3) if lfc else "",
                "median_log2FC_background": round(median(bg_lfc), 3) if bg_lfc else "",
                "mannwhitney_z": round(z, 2), "mannwhitney_p": two_sided_p(z),
            })
    for key in ("fisher_p", "mannwhitney_p"):
        valid = [i for i, s in enumerate(summary) if not math.isnan(s[key])]
        for i, q in zip(valid, bh([summary[i][key] for i in valid])):
            summary[i][key.replace("_p", "_padj_bh")] = f"{q:.3g}"
    for s in summary:
        s["fisher_p"], s["mannwhitney_p"] = f"{s['fisher_p']:.3g}", f"{s['mannwhitney_p']:.3g}"

    header = header_lines(diseases, len(markers), len(background))
    per_comp = [f"{c['comparison_id']}__{k}" for c in diseases for k in ("log2FC", "padj", "class")]
    for r in markers:
        r["n_disease_same_sig"] = sum(r[f"{c['comparison_id']}__class"] == "same_sig" for c in diseases)
        r["n_disease_same_direction"] = sum(r[f"{c['comparison_id']}__class"] in ("same_sig", "same_trend") for c in diseases)
        r["n_disease_opposite_sig"] = sum(r[f"{c['comparison_id']}__class"] == "opposite_sig" for c in diseases)
    write_with_criteria(MAPDIR / "tier1_in_disease_mouse.tsv", markers,
                        LPS_COLUMNS + ["n_disease_same_sig", "n_disease_same_direction", "n_disease_opposite_sig"] + per_comp,
                        header, "one row per tier1 CRE (genomic order): LPS annotation, then log2FC / padj / class in "
                                "each disease comparison. n_disease_* count over the disease comparisons.")
    fields = ["comparison", "age", "lps_direction", "markers", "detected", *CLASSES, "fraction_in_lps_direction",
              "background_fraction_in_lps_direction", "fisher_p", "fisher_padj_bh", "median_log2FC_markers",
              "median_log2FC_background", "mannwhitney_z", "mannwhitney_p", "mannwhitney_padj_bh"]
    write_with_criteria(MAPDIR / "tier1_in_disease_summary_mouse.tsv", summary, fields, header,
                        "per disease comparison x LPS direction: how tier1 markers behave, vs matched background.")
    for s in summary:
        print({k: s[k] for k in ("comparison", "lps_direction", "detected", *CLASSES, "fraction_in_lps_direction",
                                 "background_fraction_in_lps_direction", "median_log2FC_markers",
                                 "median_log2FC_background", "mannwhitney_z", "mannwhitney_padj_bh")})
    reverse_overlap(diseases, header)


def reverse_overlap(diseases, header):
    """The other direction: of each disease comparison's DARs, how many are LPS-responsive vs disease-specific."""
    matrix = read_commented(OUTDIR / "lps_cre_matrix_mouse.tsv")
    index = defaultdict(list)
    for r in matrix:
        index[r["chr"]].append((int(r["start"]), int(r["end"]), r))
    starts = {}
    for chrom in index:
        index[chrom].sort(key=lambda x: x[0])
        starts[chrom] = [x[0] for x in index[chrom]]
    longest = max(e - s for v in index.values() for s, e, _ in v)

    def lps_class(chrom, start, end, direction):
        if chrom not in index:
            return REVERSE[-1]
        lo = bisect.bisect_left(starts[chrom], start - longest)
        hits = [x[2] for x in index[chrom][lo:bisect.bisect_left(starts[chrom], end)] if x[1] > start]
        if not hits:
            return REVERSE[-1]
        opposite = "down" if direction == "up" else "up"
        for label, test in ((REVERSE[0], lambda h: h["tier"] == "tier1" and h["direction"] == direction),
                            (REVERSE[1], lambda h: h["tier"] == "tier2" and h["direction"] == direction),
                            (REVERSE[2], lambda h: int(h[f"n_sig_{direction}"]) > 0 and int(h[f"n_sig_{opposite}"]) == 0),
                            (REVERSE[3], lambda h: int(h[f"n_sig_{opposite}"]) > 0)):
            if any(test(h) for h in hits):
                return label
        return REVERSE[4]

    rows = []
    for c in diseases:
        dars = {"up": [], "down": []}
        for r in read_commented(da_dir(c) / "peak_differential_accessibility.tsv"):
            padj = fnum(r["padj"])
            if padj is not None and padj < PADJ:
                dars["up" if float(r["log2FC"]) > 0 else "down"].append(peak_key(r["peak_id"]))
        for direction, peaks in dars.items():
            counts = Counter(lps_class(*p, direction) for p in peaks)
            row = {"comparison": c["comparison_id"], "age": c["age"], "disease_direction": direction, "disease_DARs": len(peaks)}
            for k in REVERSE:
                row[k] = counts.get(k, 0)
                row[f"{k}_pct"] = round(100 * counts.get(k, 0) / len(peaks), 1) if peaks else ""
            rows.append(row)
            print(row)
    fields = ["comparison", "age", "disease_direction", "disease_DARs"] + [f for k in REVERSE for f in (k, f"{k}_pct")]
    write_with_criteria(MAPDIR / "disease_DARs_vs_LPS_mouse.tsv", rows, fields, header + [
        f"Reverse direction: each disease DAR (padj < {PADJ}) is matched to the LPS CRE matrix (../lps_cre_matrix_mouse.tsv, "
        "any overlap) and given the first class that applies: lps_tier1 / lps_tier2 = a marker of that tier in the same "
        "direction; lps_sig_same = significant in that direction in >= 1 LPS comparison (never opposite) but not a marker; "
        "lps_sig_opposite = significant against it in >= 1 LPS comparison; lps_no_change = in LPS peaks, never significant; "
        "no_lps_peak = no peak in either LPS study (region not called accessible in those microglia).",
    ], "per disease comparison and direction: how many of its DARs respond to LPS (same / opposite) vs are disease-specific.")


REVERSE = ["lps_tier1", "lps_tier2", "lps_sig_same", "lps_sig_opposite", "lps_no_change", "no_lps_peak"]


if __name__ == "__main__":
    main()
