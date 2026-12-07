#!/usr/bin/env python3
"""Replicate the factor-wide, accessibility-adjusted footprint change of nuclear-receptor repressors (LXR, GR, NR4A1)
in every contrast with TOBIAS footprints, RNA or not: adds 5xFAD CD11c+/- (mouse) and the human iPSC-microglia
IFN-beta / IFN-gamma models. Same method as footprint_accessibility_adjusted.py, but the ATAC change comes from the
contrast's own DESeq2 table (accessibility/<contrast>/peak_differential_accessibility.tsv), so no RNA is needed.

  peak footprint change = mean TOBIAS site log2FC over all motif sites of the factor in the peak
  expected              = running median vs ATAC shrunk log2FC, fitted per contrast on all 16 factors' peaks
  factor activity       = median residual of the factor's peaks (relative to the 16 factors tested, not to zero)
                          95% CI = bootstrap over peaks (1000 resamples); P = sign test
Factors: LXR, GR, NR4A1 (nuclear-receptor repressors) + the other tier 1-2 repressors + 6 activators as controls.
Human and mouse are written to separate tables / figures (microglia_config rule).

Usage: python3 nr_footprint_replication.py     (module load python3)
Outputs: deliverables/microglia_repressor_loss_CREs/summary_<species>/repressor_footprint_rna/nr_replication/
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import binomtest  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import footprint_accessibility_adjusted as fa  # noqa: E402
import repressor_footprint_rna_scenarios as rs  # noqa: E402
from microglia_config import DB, da_dir, load_comparisons  # noqa: E402

NR = ["LXR", "GR", "NR4A1"]
SHOW = NR + ["AP-1 (FOS::JUN)", "C/EBPb", "PU.1 (SPI1)", "MEF2C", "IRF8"]
# contrast -> (label, group); groups order the figure
MOUSE = {
    "GSE122768_CD452_LPS_vs_nt_pooled": ("LPS 12 h · ~10.5 mo", "inflammation"),
    "GSE201815_LPS": ("LPS 18 h · 8-10 wk", "inflammation"),
    "GSE201815_MIA_LPS": ("LPS 18 h, MIA · 8-10 wk", "inflammation"),
    "GSE208346_3month_LPS": ("LPS 2 h · 3 mo", "inflammation"),
    "GSE208346_14month_LPS": ("LPS 2 h · 14 mo", "inflammation"),
    "GSE208346_24month_LPS": ("LPS 2 h · 24 mo", "inflammation"),
    "GSE220041_sham_vs_tFCI_pooled": ("Stroke 3 d · ~12-13 wk", "inflammation"),
    "GSE278447_SgshKO": ("Sgsh KO · 4 mo", "disease"),
    "GSE266421_5xFAD": ("5xFAD X04+ · 10 mo", "disease"),
    "GSE296025_5xFAD_CD11cpos": ("5xFAD CD11c+ · ~20 wk  (new)", "disease"),
    "GSE296025_5xFAD_CD11cneg": ("5xFAD CD11c- · ~20 wk  (new)", "disease"),
    "GSE231401_IRF8KO": ("IRF8 KO · 3 mo", "genetic"),
    "GSE266421_IRF8KO": ("IRF8 KO · P9/P14", "genetic"),
    "GSE227605_Ercc1_6wk": ("Ercc1 KO · 6 wk", "genetic"),
    "GSE227605_Ercc1_12wk": ("Ercc1 KO · 12 wk", "genetic"),
}
HUMAN = {
    "GSE206479": ("iMG IFN-β · iPSC/ESC-MG ~2 wk", "inflammation"),
    "GSE309354": ("iMG IFN-γ · iPSC-MG d22-28 (technical reps)", "inflammation"),
}
HEADER = [
    "Factor-wide accessibility-adjusted TOBIAS footprint change (median residual; relative to the 16 factors tested, not to zero).",
    "ATAC change from each contrast's DESeq2 table; footprint = mean site log2FC over all motif sites in the peak.",
    "CI = bootstrap 95% over peaks; P = sign test. GSE309354 replicates are technical (pseudobulk), so its P values are inflated.",
    "Made by scripts/nr_footprint_replication.py",
]
RNG = np.random.default_rng(1)


def contrast_residuals(cfg):
    da = {r["peak_id"].strip('"'): rs.num(r["log2FC_shrunk"]) for r in rs.read_tsv(da_dir(cfg) / "peak_differential_accessibility.tsv")}
    runs = rs.runs_for(cfg)
    rows = []
    for factor, motif, tier in fa.FACTORS:
        for pid, fp in fa.peak_mean_all(rs.load_sites(runs, motif)).items():
            a = da.get(pid)
            if a is not None:
                rows.append((factor, a, fp))
    f, _ = fa.fit_expected([r[1] for r in rows], [r[2] for r in rows])
    out = {}
    for factor, a, fp in rows:
        out.setdefault(factor, []).append(fp - f(a))
    return out, len(da)


def summarize(cid, label, group, cfg, res):
    recs = []
    for factor, _, tier in fa.FACTORS:
        v = np.array(res.get(factor, []))
        if not len(v):
            continue
        boots = np.median(RNG.choice(v, size=(1000, len(v)), replace=True), axis=1) if len(v) < 40000 else \
            np.array([np.median(RNG.choice(v, len(v))) for _ in range(300)])
        recs.append({"contrast": cid, "label": label, "group": group, "age": cfg["age"], "factor": factor, "tier": tier,
                     "n_peaks": len(v), "median_residual": f"{np.median(v):.4f}",
                     "ci_low": f"{np.percentile(boots, 2.5):.4f}", "ci_high": f"{np.percentile(boots, 97.5):.4f}",
                     "sign_test_p": f"{binomtest(int((v > 0).sum()), len(v)).pvalue:.3g}"})
    return recs


def plot(recs, order, labels, species, path):
    fig, axes = plt.subplots(1, len(SHOW), figsize=(2.05 * len(SHOW) + 2.6, 0.42 * len(order) + 1.9), facecolor=rs.SURFACE, sharey=True)
    for ax, factor in zip(axes, SHOW):
        ax.set_facecolor(rs.SURFACE)
        for i, cid in enumerate(order):
            r = next((x for x in recs if x["contrast"] == cid and x["factor"] == factor), None)
            if not r:
                continue
            m, lo, hi = float(r["median_residual"]), float(r["ci_low"]), float(r["ci_high"])
            col = rs.BLUE if hi < 0 else rs.ORANGE if lo > 0 else rs.MUTED
            ax.plot([lo, hi], [i, i], color=col, lw=2, solid_capstyle="round")
            ax.plot(m, i, marker="o", color=col, ms=6, mec=rs.SURFACE, mew=0.8)
        ax.axvline(0, color=rs.INK2, lw=0.8)
        ax.set_xlim(-0.2, 0.2)
        ax.set_xticks([-0.1, 0, 0.1])
        ax.set_title(factor, fontsize=9.5, color=rs.INK if factor in NR else rs.INK2, fontweight="bold" if factor in NR else "normal")
        ax.grid(axis="x", color=rs.GRID, lw=0.5)
        rs.style(ax)
    groups = [MOUSE.get(c, HUMAN.get(c))[1] for c in order]
    for i in range(1, len(order)):
        if groups[i] != groups[i - 1]:
            for ax in axes:
                ax.axhline(i - 0.5, color=rs.GRID, lw=1.2)
    axes[0].set_yticks(range(len(order)))
    axes[0].set_yticklabels([labels[c] for c in order], fontsize=8.5, color=rs.INK)
    axes[0].set_ylim(len(order) - 0.5, -0.5)
    fig.supxlabel("median footprint residual (log2FC beyond accessibility, relative to all factors) · bar = 95% bootstrap CI",
                  fontsize=8.5, color=rs.INK2)
    fig.suptitle(f"{species}: nuclear-receptor repressors (bold) vs activators · blue = CI below 0, orange = above 0",
                 fontsize=11, color=rs.INK, x=0.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{path}.{ext}", dpi=200, bbox_inches="tight", facecolor=rs.SURFACE)
    plt.close(fig)


def main():
    cfgs = {c["comparison_id"]: c for c in load_comparisons(rs.CONFIG)}
    rs.HEADER[:] = HEADER
    for species, table in (("mouse", MOUSE), ("human", HUMAN)):
        out = DB / f"summary_{species}/repressor_footprint_rna/nr_replication"
        out.mkdir(parents=True, exist_ok=True)
        recs, order = [], []
        for cid, (label, group) in table.items():
            cfg = cfgs.get(cid)
            if cfg is None or cfg["species"] != species or not rs.runs_for(cfg):
                print(f"skip {cid}", file=sys.stderr)
                continue
            print(cid, file=sys.stderr)
            res, _ = contrast_residuals(cfg)
            recs += summarize(cid, label, group, cfg, res)
            order.append(cid)
        rs.write_tsv(out / f"nr_footprint_activity_{species}.tsv", recs, list(recs[0]))
        plot(recs, order, {c: table[c][0] for c in order}, species.capitalize(), out / f"nr_footprint_activity_{species}")
        print(f"wrote {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
