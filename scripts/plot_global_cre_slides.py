#!/usr/bin/env python3
"""Slide figures for the global (all-CRE) analysis, 2026-12-03 deck update.
Usage: python3 scripts/plot_global_cre_slides.py <outdir>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

DB = Path(__file__).resolve().parents[1] / "deliverables/microglia_repressor_loss_CREs"
G = DB / "summary_mouse/global_cre_differential"
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
INK, MUTED, BLUE, ORANGE, GREY, BG = "#14213d", "#6b7280", "#2a78d6", "#eb6834", "#c9ccd3", "#ffffff"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "axes.edgecolor": "#9aa1ad",
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
LAB = {  # short labels, ordered by context
 "GSE122768_CD452_LPS_vs_nt_pooled": "LPS 12 h · GSE122768", "GSE201815_LPS": "LPS 18 h · GSE201815",
 "GSE201815_MIA_LPS": "LPS 18 h, MIA · GSE201815", "GSE208346_3month_LPS": "LPS 2 h, 3 mo · GSE208346",
 "GSE208346_14month_LPS": "LPS 2 h, 14 mo · GSE208346", "GSE208346_24month_LPS": "LPS 2 h, 24 mo · GSE208346",
 "GSE220041_sham_vs_tFCI_pooled": "Stroke 3 d · GSE220041", "GSE220041_tFCI_WT_vs_miKO": "HDAC3 KO after stroke",
 "GSE296025_5xFAD_CD11cpos": "5xFAD CD11c+ · GSE296025", "GSE296025_5xFAD_CD11cneg": "5xFAD CD11c− · GSE296025",
 "GSE266421_5xFAD": "5xFAD X04+ · GSE266421", "GSE278447_SgshKO": "Sgsh KO (genetic)",
 "GSE231401_IRF8KO": "Irf8 KO, 3 mo", "GSE266421_IRF8KO": "Irf8 KO, P9/P14",
 "GSE227605_Ercc1_6wk": "Ercc1 KO, 6 wk", "GSE227605_Ercc1_12wk": "Ercc1 KO, 12 wk"}
st = pd.read_csv(G / "contrast_stats_mouse.tsv", sep="\t", comment="#").set_index("comparison_id")
IDS = [i for i in LAB if i in st.index]   # contrasts dropped by the strict QC rule are absent
CONTEXT = {i: ("LPS" if "LPS" in i else "stroke" if "GSE220041" in i and "sham" in i else "hdac3" if "GSE220041" in i
               else "5xFAD" if "5xFAD" in i else "sgsh" if "Sgsh" in i else "irf8" if "IRF8" in i else "ercc1") for i in LAB}
hist = pd.read_csv(G / "pvalue_histograms_mouse.tsv", sep="\t", comment="#").set_index("comparison_id")

# 1. p-value histograms
fig, axes = plt.subplots(4, 4, figsize=(16, 10.4), facecolor=BG)
for ax in list(axes.flat)[len(IDS):]:
    ax.axis("off")
for ax, cid in zip(axes.flat, IDS):
    h = hist.loc[cid].to_numpy(float); null = st.loc[cid, "pi0_storey"] >= 0.95
    ax.bar(np.arange(20) / 20, h / h.sum() * 20, width=0.05, align="edge", color=GREY if null else BLUE,
           edgecolor=BG, linewidth=1)
    ax.axhline(1, color=MUTED, lw=1, ls=(0, (3, 3)))
    ax.set_title(LAB[cid], fontsize=14, color=INK, loc="left")
    ax.text(0.98, 0.93, f"{st.loc[cid,'tested_count_filter_passed']/1000:.0f}k tested\n"
            f"↑{st.loc[cid,'FDR05_opened']:,}  ↓{st.loc[cid,'FDR05_closed']:,}\nπ0 {st.loc[cid,'pi0_storey']:.2f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=12, color=ORANGE if null else INK)
    ax.set_ylim(0, 8.5); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 4, 8])
    for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.supxlabel("Wald p-value (each contrast vs its own control)", fontsize=14, color=INK)
fig.supylabel("density (dashed = no signal)", fontsize=14, color=INK)
fig.tight_layout(); fig.savefig(OUT / "pvalue_histograms_slide.png", dpi=150); plt.close(fig)

# 2. rho heatmap, lower triangle
pairs = pd.read_csv(G / "pairwise_contrasts_mouse.tsv", sep="\t", comment="#")
M = pd.DataFrame(np.nan, index=IDS, columns=IDS)
for r in pairs.itertuples():
    M.loc[r.contrast_A, r.contrast_B] = M.loc[r.contrast_B, r.contrast_A] = r.spearman_rho_log2FC_shrunk
n = len(IDS); V = M.values.copy(); V[np.triu_indices(n)] = np.nan
fig, ax = plt.subplots(figsize=(13, 10.4), facecolor=BG)
im = ax.imshow(V, cmap="RdBu_r", vmin=-0.7, vmax=0.7)
for i in range(n):
    for j in range(i):
        v = V[i, j]; ax.text(j, i, f"{v:.2f}".replace("0.", ".").replace("-.", "−."), ha="center", va="center",
                             fontsize=10, color="white" if abs(v) > 0.45 else INK)
ax.set_xticks(range(n), [LAB[i] for i in IDS], rotation=60, ha="right", fontsize=11)
ax.set_yticks(range(n), [LAB[i] for i in IDS], fontsize=11); ax.set_xlim(-0.5, n - 0.5); ax.set_ylim(n - 0.5, -0.5)
for k in [k for k in range(1, n) if CONTEXT[IDS[k]] != CONTEXT[IDS[k - 1]]]:
    ax.plot([-0.5, k - 0.5], [k - 0.5, k - 0.5], color=INK, lw=1.2); ax.plot([k - 0.5, k - 0.5], [k - 0.5, n - 0.5], color=INK, lw=1.2)
for s in ax.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.02); cb.set_label("Spearman ρ of log2FC, CREs tested in both", fontsize=12)
fig.tight_layout(); fig.savefig(OUT / "pairwise_rho_slide.png", dpi=150); plt.close(fig)

# 3. within-study interaction scatters
def eff(study_dir, g):
    return pd.read_csv(DB / study_dir / "within_study_interaction" / f"lps_effect_{g}.tsv", sep="\t").set_index("peak_id")
def inter(study_dir, name):
    d = pd.read_csv(DB / study_dir / "within_study_interaction" / f"interaction_{name}.tsv", sep="\t")
    return int((d.padj < 0.05).sum())
panels = [("GSE208346_aging_LPS", "3mo", "14mo", "14mo_vs_3mo", "LPS 2 h: 3 mo vs 14 mo"),
          ("GSE208346_aging_LPS", "3mo", "24mo", "24mo_vs_3mo", "LPS 2 h: 3 mo vs 24 mo"),
          ("GSE201815_LPS_MIA", "CON", "MIA", "MIA_vs_CON", "LPS 18 h: control vs MIA offspring")]
fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), facecolor=BG)
for ax, (sd, a, b, nm, title) in zip(axes, panels):
    x, y = eff(sd, a), eff(sd, b); j = x.join(y, lsuffix="_a", rsuffix="_b").dropna(subset=["log2FC_a", "log2FC_b"])
    ax.hexbin(j.log2FC_a, j.log2FC_b, gridsize=70, extent=(-4, 6, -4, 6), bins="log", cmap="Blues", mincnt=1)
    ax.plot([-4, 6], [-4, 6], color=ORANGE, lw=1.5, ls=(0, (4, 3)))
    rho = j[["log2FC_a", "log2FC_b"]].corr(method="spearman").iloc[0, 1]
    ax.set_title(title, fontsize=15, loc="left", color=INK)
    ax.text(0.03, 0.97, f"ρ {rho:.2f}\nCREs whose LPS effect differs\n(interaction FDR < 0.05): {inter(sd, nm)}",
            transform=ax.transAxes, va="top", fontsize=13, color=INK)
    ax.set_xlabel(f"LPS log2FC, {a}"); ax.set_ylabel(f"LPS log2FC, {b}")
    ax.set_xlim(-4, 6); ax.set_ylim(-4, 6)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(OUT / "within_study_slide.png", dpi=150); plt.close(fig)

# 4. fate of the three-lab LPS CRE set
mat = pd.read_csv(G / "global_cre_matrix_mouse.tsv", sep="\t", comment="#")
S = lambda c: mat[f"{c}|status"]
up = (S("GSE122768_CD452_LPS_vs_nt_pooled") == "opened") & (S("GSE201815_LPS") == "opened") & \
     ((S("GSE208346_3month_LPS") == "opened") | (S("GSE208346_14month_LPS") == "opened"))
targets = ["GSE220041_sham_vs_tFCI_pooled", "GSE296025_5xFAD_CD11cpos", "GSE231401_IRF8KO", "GSE278447_SgshKO",
           "GSE266421_5xFAD", "GSE296025_5xFAD_CD11cneg", "GSE227605_Ercc1_12wk"]
targets = [t for t in targets if t in IDS]
cats = [("opened", "opened (FDR < 0.05)", BLUE), ("ns", "tested, not significant", "#a9c4ea"),
        ("closed", "closed", ORANGE), ("other", "not tested (no peak / low counts)", "#e3e1da")]
fig, ax = plt.subplots(figsize=(15, 5.6), facecolor=BG)
rows = []
for t in targets:
    s = S(t)[up].replace({"filtered_low_count": "other", "filtered_independent": "other", "not_in_study_peaks": "other"})
    rows.append([(s == c).sum() for c, _, _ in cats])
rows = np.array(rows); left = np.zeros(len(targets))
for k, (c, lab, col) in enumerate(cats):
    ax.barh(range(len(targets)), rows[:, k], left=left, color=col, edgecolor=BG, linewidth=2, label=lab, height=0.7)
    for i, v in enumerate(rows[:, k]):
        if v > 90: ax.text(left[i] + v / 2, i, f"{v:,}", ha="center", va="center", fontsize=12,
                           color="white" if c == "opened" else INK)
    left += rows[:, k]
bg = {t: (S(t) == "opened").sum() / S(t).isin(["opened", "ns", "closed"]).sum() for t in targets}
ax.set_yticks(range(len(targets)), [f"{LAB[t]}   (all CREs: {bg[t]:.0%} open)" for t in targets], fontsize=13)
ax.invert_yaxis(); ax.set_xlim(0, up.sum())
ax.set_xlabel(f"{up.sum():,} CREs opened by LPS in all three labs, each vs its own control")
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.4, 1.0), frameon=False, fontsize=12)
fig.tight_layout(); fig.savefig(OUT / "lps3lab_fate_slide.png", dpi=150); plt.close(fig)
print("ok", up.sum())
