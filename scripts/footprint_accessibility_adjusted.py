#!/usr/bin/env python3
"""Accessibility-adjusted footprint test (next step 2 after repressor_footprint_rna_scenarios.py).

Problem: TOBIAS footprint change tracks the CRE's accessibility change, so 'footprint gained at an opened CRE'
is expected for any motif. Fix: per contrast, model the footprint change expected from the ATAC change, and test
the RESIDUAL.

  peak footprint change  = mean TOBIAS site log2FC (treatment vs control) over ALL motif sites of the factor in the peak
                           (no bound threshold, so studies with few bound calls still count)
  expected               = running median of footprint change vs ATAC shrunk log2FC, fitted per contrast on every
                           peak x factor (repressors + microglial activators), 40 quantile bins, linear interpolation
  residual               = observed - expected   (>0: footprint deeper than its accessibility change predicts)

Per contrast x factor:
  activity   median residual of all the factor's peaks (sign test): does the factor gain / lose footprint beyond
             what accessibility explains, relative to all factors tested?
  A          residual at OD vs OU peaks (opened DARs; Mann-Whitney). Scenario A predicts OD > OU.
  B          residual at not-falling peaks (ATAC shrunk log2FC >= 0, not a closed DAR) next to RNA-up genes vs other
             tested genes. Scenario B predicts up < other.
Activators (PU.1, C/EBPb, AP-1, MEF2C, IRF8, RUNX1) are run as the same test; they are the reference for what a
'real' binding change looks like (e.g. AP-1 / C/EBPb up after LPS).

Usage: python3 footprint_accessibility_adjusted.py      (module load python3)
Outputs: deliverables/microglia_repressor_loss_CREs/summary_mouse/repressor_footprint_rna/accessibility_adjusted/
"""
import bisect
import glob
import math
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.stats import binomtest, mannwhitneyu  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import repressor_footprint_rna_scenarios as rs  # noqa: E402
from microglia_config import load_comparisons  # noqa: E402

OUT = rs.OUT / "accessibility_adjusted"
ACTIVATORS = [("PU.1 (SPI1)", "MA0080.7", "act"), ("C/EBPb", "MA0466.4", "act"), ("AP-1 (FOS::JUN)", "MA0099.4", "act"),
              ("MEF2C", "MA0497.2", "act"), ("IRF8", "MA0652.2", "act"), ("RUNX1", "MA0002.3", "act")]
FACTORS = [(f, m, f"tier {t}") for f, m, t in rs.FACTORS] + ACTIVATORS
SHARED_GENES = ["Maf", "Smad3", "Tgfbr1", "Bach2", "Dusp7", "Lpin1", "Tmcc3", "Zfp532", "Snx29", "Col15a1", "Plekhn1"]
HEADER = [
    "Accessibility-adjusted TOBIAS footprint test (next step 2). residual = peak footprint log2FC (mean over ALL motif sites)",
    "minus the running-median footprint change expected from the peak's ATAC shrunk log2FC (fitted per contrast on all factors).",
    "A: residual OD vs OU (opened DARs). B: residual at not-falling peaks next to RNA-up vs other genes. activity: median residual, sign test.",
    "Made by scripts/footprint_accessibility_adjusted.py",
]


def peak_mean_all(sites):
    acc = defaultdict(list)
    for s in sites.values():
        acc[s["peak"]].append(s["fc"])
    return {p: sum(v) / len(v) for p, v in acc.items()}


def fit_expected(xs, ys, nbin=40):
    pts = sorted(zip(xs, ys))
    n = len(pts)
    cx, cy = [], []
    for b in range(nbin):
        chunk = pts[b * n // nbin:(b + 1) * n // nbin]
        if not chunk:
            continue
        cx.append(sorted(c[0] for c in chunk)[len(chunk) // 2])
        cy.append(sorted(c[1] for c in chunk)[len(chunk) // 2])

    def f(x):
        if x <= cx[0]:
            return cy[0]
        if x >= cx[-1]:
            return cy[-1]
        i = bisect.bisect_right(cx, x)
        x0, x1, y0, y1 = cx[i - 1], cx[i], cy[i - 1], cy[i]
        return y0 if x1 == x0 else y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return f, (cx, cy)


def med(v):
    s = sorted(v)
    return s[len(s) // 2] if s else None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cfgs = {c["comparison_id"]: c for c in load_comparisons(rs.CONFIG) if c["species"] == "mouse"}
    contrasts = []
    for cid in rs.ORDER:
        hits = glob.glob(str(rs.DB / "*" / "rna_vs_atac" / f"{cid}_peak_gene_pairs.tsv"))
        if cid in cfgs and len(hits) == 1 and rs.runs_for(cfgs[cid]):
            contrasts.append((cid, hits[0]))
    label = {cid: f"{rs.LABELS[cid]} · {cfgs[cid]['age'].split(';')[0]}" for cid, _ in contrasts}

    rows, tests, curves = [], [], {}
    for cid, pairs_path in contrasts:
        pairs = {r["peak_id"]: r for r in rs.read_tsv(pairs_path)}
        runs = rs.runs_for(cfgs[cid])
        print(cid, file=sys.stderr)
        crow = []
        for factor, motif, tier in FACTORS:
            for pid, fp in peak_mean_all(rs.load_sites(runs, motif)).items():
                pr = pairs.get(pid)
                atac = rs.num(pr["atac_log2FC_shrunk"]) if pr else None
                if pr is None or atac is None:
                    continue
                crow.append({"contrast": cid, "label": label[cid], "factor": factor, "tier": tier, "peak_id": pid,
                             "gene": pr["nearest_protein_coding_gene"], "atac_log2FC_shrunk": atac, "atac_class": pr["atac_class"],
                             "rna_log2FC_shrunk": pr["rna_log2FC_shrunk"], "rna_class": pr["rna_class"], "fp_log2FC_all_sites": fp})
        f, curve = fit_expected([r["atac_log2FC_shrunk"] for r in crow], [r["fp_log2FC_all_sites"] for r in crow])
        curves[cid] = curve
        for r in crow:
            r["fp_expected"] = f(r["atac_log2FC_shrunk"])
            r["fp_residual"] = r["fp_log2FC_all_sites"] - r["fp_expected"]
            r["not_falling"] = "yes" if r["atac_log2FC_shrunk"] >= 0 and r["atac_class"] != "closed" else "no"
        rows += crow
        for factor, motif, tier in FACTORS:
            sub = [r for r in crow if r["factor"] == factor]
            res = [r["fp_residual"] for r in sub]
            t = {"contrast": cid, "label": label[cid], "factor": factor, "tier": tier, "n_peaks": len(sub)}
            if res:
                k = sum(x > 0 for x in res)
                t.update(activity_median_residual=med(res), activity_p=binomtest(k, len(res)).pvalue)
            od = [r["fp_residual"] for r in sub if r["atac_class"] == "opened" and r["rna_class"] == "down"]
            ou = [r["fp_residual"] for r in sub if r["atac_class"] == "opened" and r["rna_class"] == "up"]
            t.update(A_n_OD=len(od), A_n_OU=len(ou))
            if len(od) >= 3 and len(ou) >= 3:
                t.update(A_diff=med(od) - med(ou), A_p=mannwhitneyu(od, ou).pvalue)
            up = [r["fp_residual"] for r in sub if r["not_falling"] == "yes" and r["rna_class"] == "up"]
            oth = [r["fp_residual"] for r in sub if r["not_falling"] == "yes" and r["rna_class"] in ("down", "ns")]
            t.update(B_n_up=len(up), B_n_other=len(oth))
            if len(up) >= 3 and len(oth) >= 3:
                t.update(B_diff=med(up) - med(oth), B_p=mannwhitneyu(up, oth).pvalue)
            tests.append(t)
    for key in ("activity", "A", "B"):
        pk = f"{key}_p"
        for t, q in zip(tests, rs.bh([t.get(pk) for t in tests])):
            t[f"{key}_fdr"] = q
    for t in tests:
        for k, v in list(t.items()):
            if isinstance(v, float):
                t[k] = f"{v:.3g}"
    rs.HEADER[:] = HEADER
    for r in rows:
        for k in ("atac_log2FC_shrunk", "fp_log2FC_all_sites", "fp_expected", "fp_residual"):
            r[k] = f"{r[k]:.3f}"
    rs.write_tsv(OUT / "peak_footprint_residuals_mouse.tsv", rows,
                 ["contrast", "label", "factor", "tier", "peak_id", "gene", "atac_log2FC_shrunk", "atac_class", "rna_log2FC_shrunk",
                  "rna_class", "not_falling", "fp_log2FC_all_sites", "fp_expected", "fp_residual"])
    tf = ["contrast", "label", "factor", "tier", "n_peaks", "activity_median_residual", "activity_p", "activity_fdr",
          "A_n_OD", "A_n_OU", "A_diff", "A_p", "A_fdr", "B_n_up", "B_n_other", "B_diff", "B_p", "B_fdr"]
    rs.write_tsv(OUT / "accessibility_adjusted_tests_mouse.tsv", tests, tf,
                 ["A_diff = median residual OD - OU (scenario A predicts > 0); B_diff = median residual RNA-up - other (scenario B predicts < 0)."])
    shared = [r for r in rows if r["gene"] in SHARED_GENES and r["contrast"] in rs.OD_FOLLOW and r["atac_class"] == "opened"]
    rs.write_tsv(OUT / "shared_OD_gene_residuals_mouse.tsv", shared,
                 ["contrast", "factor", "tier", "peak_id", "gene", "atac_log2FC_shrunk", "rna_log2FC_shrunk", "fp_log2FC_all_sites",
                  "fp_expected", "fp_residual"], ["Opened peaks nearest to the 11 shared OD genes, LPS / stroke contrasts."])
    plot_coupling(curves, [c for c, _ in contrasts], label)
    plot_heat(tests, [c for c, _ in contrasts], label)
    print(f"wrote {OUT}", file=sys.stderr)


def plot_coupling(curves, cids, label):
    fig, ax = plt.subplots(figsize=(7.5, 5), facecolor=rs.SURFACE)
    ax.set_facecolor(rs.SURFACE)
    for cid in cids:
        cx, cy = curves[cid]
        hi = cid in ("GSE122768_CD452_LPS_vs_nt_pooled", "GSE220041_sham_vs_tFCI_pooled", "GSE278447_SgshKO")
        ax.plot(cx, cy, color=rs.ORANGE if hi else rs.MUTED, lw=2 if hi else 1, alpha=1 if hi else 0.6, zorder=3 if hi else 2)
        if hi:
            ax.annotate(rs.LABELS[cid], (cx[-1], cy[-1]), fontsize=7.5, color=rs.INK, xytext=(4, 0), textcoords="offset points", va="center")
    ax.axhline(0, color=rs.GRID, lw=0.8)
    ax.axvline(0, color=rs.GRID, lw=0.8)
    ax.set_xlabel("ATAC shrunk log2FC of the CRE (bin median)", fontsize=9, color=rs.INK2)
    ax.set_ylabel("TOBIAS footprint log2FC (bin median)", fontsize=9, color=rs.INK2)
    ax.set_title("Footprint change tracks accessibility change in every contrast (grey = other 11 contrasts)", fontsize=9.5, color=rs.INK, loc="left")
    rs.style(ax)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"footprint_vs_accessibility.{ext}", dpi=200, bbox_inches="tight", facecolor=rs.SURFACE)
    plt.close(fig)


def plot_heat(tests, cids, label):
    factors = [f for f, _, _ in FACTORS]
    panels = [("activity_median_residual", "activity_fdr", "Factor-wide footprint change beyond accessibility\n(median residual)", 0.3, 1),
              ("A_diff", "A_fdr", "A · residual at OD minus OU\n(> 0 supports A)", 0.3, 1),
              ("B_diff", "B_fdr", "B · residual next to RNA-up minus other\n(sign flipped; orange supports B)", 0.3, -1)]
    fig, axes = plt.subplots(1, 3, figsize=(20, 8.2), facecolor=rs.SURFACE, sharey=True)
    for ax, (vk, qk, title, lim, sign) in zip(axes, panels):
        ax.set_facecolor(rs.SURFACE)
        norm = TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim)
        for i, cid in enumerate(cids):
            for j, f in enumerate(factors):
                t = next(x for x in tests if x["contrast"] == cid and x["factor"] == f)
                if not t.get(vk):
                    ax.add_patch(plt.Rectangle((i - .45, j - .45), .9, .9, color="#f7f6f3", lw=0))
                    continue
                v = float(t[vk]) * sign
                ax.add_patch(plt.Rectangle((i - .45, j - .45), .9, .9, color=rs.DIVERGING(norm(max(-lim, min(lim, v)))), lw=0))
                if t.get(qk) and float(t[qk]) < 0.05:
                    ax.plot(i, j, marker="o", color=rs.INK, ms=3.5)
        ax.axhline(len(rs.FACTORS) - .5, color=rs.INK2, lw=1)
        ax.set_xlim(-.6, len(cids) - .4)
        ax.set_ylim(len(factors) - .4, -.6)
        ax.set_xticks(range(len(cids)))
        ax.set_xticklabels([label[c] for c in cids], rotation=60, ha="right", fontsize=7.5, color=rs.INK2)
        ax.set_yticks(range(len(factors)))
        ax.set_yticklabels(factors, fontsize=9, color=rs.INK)
        ax.set_title(title, fontsize=10, color=rs.INK, loc="left")
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)
    sm = plt.cm.ScalarMappable(norm=TwoSlopeNorm(vmin=-0.3, vcenter=0, vmax=0.3), cmap=rs.DIVERGING)
    cb = fig.colorbar(sm, ax=axes, fraction=0.012, pad=0.01)
    cb.set_label("footprint residual (log2FC beyond accessibility)\nB panel sign flipped: orange = supports scenario", fontsize=8.5, color=rs.INK2)
    cb.outline.set_visible(False)
    fig.legend(handles=[Line2D([], [], ls="", marker="o", color=rs.INK, ms=4, label="FDR < 0.05"),
                        Line2D([], [], ls="", marker="s", color="#f7f6f3", ms=9, label="too few peaks")],
               loc="upper right", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.99, 1.04))
    fig.suptitle("Accessibility-adjusted footprints: repressors (top, tiers 1-2) vs microglial activators (bottom)",
                 fontsize=12, color=rs.INK, x=0.01, ha="left", y=1.02)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"accessibility_adjusted_heatmap.{ext}", dpi=200, bbox_inches="tight", facecolor=rs.SURFACE)
    plt.close(fig)


if __name__ == "__main__":
    main()
