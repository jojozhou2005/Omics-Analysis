#!/usr/bin/env python3
"""Does the disease result depend on GSE201815? Rebuild the core LPS CREs from GSE208346 alone and re-score them.

GSE201815 (2 of the 5 LPS comparisons behind tier1) fails QC in nearly every library but is kept whole, because no
group has 2 passing replicates (config/microglia_sample_exclusions.tsv). This script checks that the disease
mapping does not hinge on it.

  core_208346 = CREs significant (padj < 0.05, |log2FC| > 0.5 test) in the same direction in GSE208346 3 mo AND 14 mo,
                log2FC of the same sign at 24 mo, and never significant in the opposite direction in any LPS comparison.
                GSE201815 is not used. (Same rule as tier1, minus the two GSE201815 comparisons.)

Each set (tier1, core_208346, and core_208346 minus tier1 = CREs added once GSE201815 is dropped) is mapped onto
every mouse disease comparison exactly as in map_markers_to_disease.py, against the same matched LPS-stable
background. The background was chosen as stable in all 5 LPS comparisons, so it is slightly conservative here.

Usage: robustness_core_without_GSE201815.py <comparisons.tsv>
Writes summary_mouse/inflammation_markers/robustness_without_GSE201815/:
  core_GSE208346_only_CREs_mouse.tsv   one row per core_208346 CRE: in_tier1, LPS stats, disease log2FC / padj / class
  core_set_comparison_mouse.tsv        per set x disease comparison x direction: counts, fraction in LPS direction, MWU
  core_set_comparison_mouse.{png,pdf}  opened CREs: % shifting the LPS way and % significant, tier1 vs added
"""

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_inflammation_marker_cres import OUTDIR, write_with_criteria  # noqa: E402
from build_repressor_cre_table import bh, mann_whitney_z, median  # noqa: E402
from map_markers_to_disease import (CLASSES, classify, lookup, n_used, peak_index, read_commented,  # noqa: E402
                                    two_sided_p)
from microglia_config import load_comparisons  # noqa: E402

OUT = OUTDIR / "robustness_without_GSE201815"
SIG_BOTH = ["GSE208346_3month_LPS", "GSE208346_14month_LPS"]
SIGN_ONLY = "GSE208346_24month_LPS"
ALL_LPS = ["GSE201815_LPS", "GSE201815_MIA_LPS", *SIG_BOTH, SIGN_ONLY]
SETS = [("tier1", "tier1 (5 LPS comparisons)"), ("core_208346", "GSE208346 only"),
        ("added", "added without GSE201815 (GSE208346 only, not tier1)")]


def core_direction(r):
    """'up' / 'down' if the CRE passes the GSE208346-only core rule, else None."""
    for direction, sign in (("up", 1), ("down", -1)):
        if not all(r[f"{c}__call"] == direction for c in SIG_BOTH):
            continue
        lfc24 = r[f"{SIGN_ONLY}__log2FC"]
        if lfc24 in ("", "NA") or sign * float(lfc24) <= 0:
            continue
        opposite = "down" if direction == "up" else "up"
        if any(r[f"{c}__call"] == opposite for c in ALL_LPS):
            continue
        return direction
    return None


def main():
    diseases = [c for c in load_comparisons(Path(sys.argv[1]))
                if c["species"] == "mouse" and c["category"] == "disease" and c["cre_level"] == "yes"]
    matrix = read_commented(OUTDIR / "lps_cre_matrix_mouse.tsv")
    tier1 = read_commented(OUTDIR / "lps_tier1_CREs_mouse.tsv")
    background = read_commented(OUTDIR / "lps_background_CREs_mouse.tsv")
    tier1_ids = {r["cre"] for r in tier1}
    gene = {r["cre"]: r["nearest_protein_coding_gene"] for r in tier1}

    core = []
    for r in matrix:
        d = core_direction(r)
        if d:
            r["direction"], r["in_tier1"] = d, "yes" if r["cre"] in tier1_ids else "no"
            r["nearest_protein_coding_gene"] = gene.get(r["cre"], "")
            core.append(r)
    sets = {"tier1": tier1, "core_208346": core, "added": [r for r in core if r["in_tier1"] == "no"]}

    for c in diseases:
        cid, index = c["comparison_id"], peak_index(c)
        for r in tier1 + core + background:
            res = lookup(index, r["chr"], int(r["start"]), int(r["end"]))
            r[f"{cid}__log2FC"] = round(res["log2FC"], 3) if res else ""
            r[f"{cid}__padj"] = f"{res['padj']:.3g}" if res else ""
            r[f"{cid}__class"] = classify(res, r["direction"] or "up")

    rows = []
    for key, label in SETS:
        for c in diseases:
            cid = c["comparison_id"]
            bg = [r[f"{cid}__log2FC"] for r in background if r[f"{cid}__log2FC"] != ""]
            for direction, sign in (("up", 1), ("down", -1)):
                sub = [r for r in sets[key] if r["direction"] == direction]
                lfc = [r[f"{cid}__log2FC"] for r in sub if r[f"{cid}__log2FC"] != ""]
                n = Counter(r[f"{cid}__class"] for r in sub)
                z = mann_whitney_z(lfc, bg) if lfc else float("nan")
                rows.append({
                    "set": key, "set_label": label, "comparison": cid, "age": c["age"], "n_used": n_used(c),
                    "lps_direction": direction, "cres": len(sub), "detected": len(lfc),
                    **{k: n.get(k, 0) for k in CLASSES},
                    "fraction_in_lps_direction": round(sum(sign * v > 0 for v in lfc) / len(lfc), 3) if lfc else "",
                    "background_fraction_in_lps_direction": round(sum(sign * v > 0 for v in bg) / len(bg), 3),
                    "fraction_sig_of_detected": round(n.get("same_sig", 0) / len(lfc), 3) if lfc else "",
                    "median_log2FC": round(median(lfc), 3) if lfc else "",
                    "median_log2FC_background": round(median(bg), 3),
                    "mannwhitney_z": round(z, 2), "mannwhitney_p": two_sided_p(z),
                })
    valid = [i for i, r in enumerate(rows) if r["mannwhitney_p"] == r["mannwhitney_p"]]
    for i, q in zip(valid, bh([rows[i]["mannwhitney_p"] for i in valid])):
        rows[i]["mannwhitney_padj_bh"] = f"{q:.3g}"
    for r in rows:
        r["mannwhitney_p"] = f"{r['mannwhitney_p']:.3g}"

    up = Counter(r["direction"] for r in core)
    shared = sum(r["in_tier1"] == "yes" for r in core)
    header = [
        "Robustness of the tier1 disease mapping to GSE201815 (made by scripts/robustness_core_without_GSE201815.py).",
        f"core_208346: significant same direction in {' and '.join(SIG_BOTH)}, same log2FC sign in {SIGN_ONLY}, never "
        f"significant opposite in any LPS comparison; GSE201815 not used. {up['up']} up / {up['down']} down; "
        f"{shared} of them are tier1 (tier1 is a subset by construction: it adds the GSE201815 requirement). "
        f"added = the {len(core) - shared} core_208346 CREs not in tier1, i.e. those that GSE201815 filtered out; "
        "they are the real test of whether the disease result depends on GSE201815.",
        "tier1 = ../lps_tier1_CREs_mouse.tsv (all 4 non-24 mo LPS comparisons incl. GSE201815, sign at 24 mo).",
        f"Mapping, classes and background ({len(background)} LPS-stable matched CREs) as in ../disease_mapping/; "
        "the background is stable in all 5 LPS comparisons. Disease DESeq2 uses QC exclusions "
        "(config/microglia_sample_exclusions.tsv). MWU = Mann-Whitney of disease log2FC, set vs background; BH over this table.",
    ]
    OUT.mkdir(parents=True, exist_ok=True)
    per = [f"{c['comparison_id']}__{k}" for c in diseases for k in ("log2FC", "padj", "class")]
    lps = [f"{c}__{k}" for c in ALL_LPS for k in ("log2FC", "padj", "call")]
    write_with_criteria(OUT / "core_GSE208346_only_CREs_mouse.tsv", core,
                        ["cre", "chr", "start", "end", "direction", "in_tier1", "nearest_protein_coding_gene",
                         "mean_log2FC", "mean_baseMean", "gc", "promoter", *lps, *per], header,
                        "one row per core_208346 CRE (GSE201815 not used): LPS stats and disease log2FC / padj / class. "
                        "nearest gene filled for tier1 CREs only.")
    fields = ["set", "set_label", "comparison", "age", "n_used", "lps_direction", "cres", "detected", *CLASSES,
              "fraction_in_lps_direction", "background_fraction_in_lps_direction", "fraction_sig_of_detected",
              "median_log2FC", "median_log2FC_background", "mannwhitney_z", "mannwhitney_p", "mannwhitney_padj_bh"]
    write_with_criteria(OUT / "core_set_comparison_mouse.tsv", rows, fields, header,
                        "per core set x disease comparison x LPS direction: how the set behaves vs matched background.")
    print(f"core_208346: {up['up']} up / {up['down']} down; {shared} shared with tier1 ({len(tier1)})")
    for r in rows:
        if r["lps_direction"] == "up":
            print(r["set"], r["comparison"], r["detected"], r["same_sig"], r["fraction_in_lps_direction"],
                  r["background_fraction_in_lps_direction"], r["mannwhitney_padj_bh"])
    plot(rows, diseases)


def plot(rows, diseases):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = {"GSE266421_5xFAD": "5xFAD X04+\n(10 mo)", "GSE296025_5xFAD_CD11cneg": "5xFAD CD11c−\n(~20 wk)",
             "GSE296025_5xFAD_CD11cpos": "5xFAD CD11c+\n(~20 wk)", "GSE278447_SgshKO": "Sgsh KO\n(4 mo)"}
    cids = [c["comparison_id"] for c in diseases]
    get = {(r["set"], r["comparison"]): r for r in rows if r["lps_direction"] == "up"}
    series = [("tier1", "#2A78D6"), ("added", "#2E7D4F")]  # added = what GSE201815 removed: the real test
    ink, muted = "#14213D", "#4A5568"
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 10, "axes.edgecolor": muted, "axes.labelcolor": ink, "xtick.color": muted,
                         "ytick.color": ink})
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True)
    y = list(range(len(cids)))[::-1]
    h = 0.36
    for ax, metric, title in ((axes[0], "fraction_in_lps_direction", "A  % of detected opened CREs that shift the LPS way"),
                              (axes[1], "fraction_sig_of_detected", "B  % of detected opened CREs significant (padj < 0.05)")):
        for k, (key, color) in enumerate(series):
            vals = [100 * get[(key, c)][metric] for c in cids]
            pos = [yy + (h / 2 + 0.02) * (1 if k == 0 else -1) for yy in y]
            label = dict(SETS)[key] + f" (n = {get[(key, cids[0])]['cres']})"
            ax.barh(pos, vals, height=h, color=color, label=label, edgecolor="white", linewidth=1)
            for p, v, c in zip(pos, vals, cids):
                note = f"{v:.0f}%" + (f"  ({get[(key, c)]['same_sig']})" if metric == "fraction_sig_of_detected" else "")
                ax.text(v + 1, p, note, va="center", fontsize=8.5, color=ink)
        if metric == "fraction_in_lps_direction":
            for yy, c in zip(y, cids):
                bgv = 100 * get[("tier1", c)]["background_fraction_in_lps_direction"]
                ax.plot([bgv, bgv], [yy - 0.42, yy + 0.42], color=muted, lw=1.5, ls=(0, (3, 2)))
            ax.plot([], [], color=muted, lw=1.5, ls=(0, (3, 2)), label="matched LPS-stable background")
            ax.set_xlim(0, 112)
        else:
            ax.set_xlim(0, 75)
        ax.set_title(title, loc="left", fontsize=10.5, color=ink, fontweight="bold")
        ax.set_yticks(y, [names.get(c, c) for c in cids])
        ax.grid(axis="x", color="#E2E6EC", lw=0.75)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=9)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"core_set_comparison_mouse.{ext}", dpi=200)


if __name__ == "__main__":
    main()
