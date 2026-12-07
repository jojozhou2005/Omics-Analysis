#!/usr/bin/env python3
"""Heatmap of the CREs that open while their gene goes down in both LPS (GSE122768) and stroke (GSE220041),
followed across every mouse LPS / stroke contrast with matched RNA.

Usage: python3 plot_shared_od_heatmap.py   (module load python3; run after compare_rna_atac.py)

Reference CREs per gene = its OD peaks (opened DAR, nearest gene RNA down) in GSE122768 LPS and GSE220041 stroke.
In each contrast, ATAC = the largest shrunk log2FC among that study's peaks overlapping a reference CRE
(each study has its own peak set; overlap = same enhancer); RNA = the gene's shrunk log2FC.
Dot = significant (ATAC opened DAR / RNA DEG, padj < 0.05, |log2FC| > 0.5). Grey = no overlapping peak or gene not tested.
Outputs: deliverables/microglia_repressor_loss_CREs/summary_mouse/rna_vs_atac/shared_OD_heatmap.{png,pdf,tsv}
"""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

DB = Path(__file__).resolve().parents[1] / "deliverables/microglia_repressor_loss_CREs"
OUT = DB / "summary_mouse/rna_vs_atac"
GENES = ["Maf", "Smad3", "Tgfbr1", "Bach2", "Dusp7", "Lpin1", "Tmcc3", "Zfp532", "Snx29", "Col15a1", "Plekhn1"]
REF = [("GSE122768_BMchimera_LPS", "GSE122768_CD452_LPS_vs_nt_pooled"), ("GSE220041_HDAC3_tMCAO", "GSE220041_sham_vs_tFCI_pooled")]
# (folder, ATAC contrast, column label, group)
COLS = [
    ("GSE122768_BMchimera_LPS", "GSE122768_CD452_LPS_vs_nt_pooled", "LPS 12 h\nGSE122768", "LPS"),
    ("GSE201815_LPS_MIA", "GSE201815_LPS", "LPS 18 h\nGSE201815", "LPS"),
    ("GSE201815_LPS_MIA", "GSE201815_MIA_LPS", "LPS 18 h, MIA\nGSE201815", "LPS"),
    ("GSE208346_aging_LPS", "GSE208346_3month_LPS", "LPS 2 h, 3 mo\nGSE208346", "LPS 2 h"),
    ("GSE208346_aging_LPS", "GSE208346_14month_LPS", "LPS 2 h, 14 mo\nGSE208346", "LPS 2 h"),
    ("GSE208346_aging_LPS", "GSE208346_24month_LPS", "LPS 2 h, 24 mo\nGSE208346", "LPS 2 h"),
    ("GSE220041_HDAC3_tMCAO", "GSE220041_sham_vs_tFCI_pooled", "Stroke 3 d\nGSE220041", "Stroke"),
]
INK, INK2, MUTED, SURFACE, NA = "#0b0b0b", "#52514e", "#898781", "#fcfcfb", "#e4e3df"
CMAP = LinearSegmentedColormap.from_list("div", ["#1c5cab", "#86b6ef", "#f0efec", "#ef9a9a", "#b3261e"])


def rows(folder, cid):
    path = DB / folder / "rna_vs_atac" / f"{cid}_peak_gene_pairs.tsv"
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def iv(pid):
    c, r = pid.rsplit(":", 1)
    a, b = r.split("-")
    return c, int(a), int(b)


def num(v):
    try:
        x = float(v)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


def main():
    ref = {g: [] for g in GENES}
    for folder, cid in REF:
        for r in rows(folder, cid):
            g = r["nearest_protein_coding_gene"]
            if g in ref and r["atac_class"] == "opened" and r["rna_class"] == "down":
                ref[g].append(iv(r["peak_id"]))
    table, atac, rna = [], {}, {}
    for j, (folder, cid, label, _) in enumerate(COLS):
        rs = rows(folder, cid)
        by_gene = {}
        for r in rs:
            by_gene.setdefault(r["nearest_protein_coding_gene"], []).append(r)
        for i, g in enumerate(GENES):
            hits = []
            for r in rs:
                if r["atac_class"] == "not_tested":
                    continue
                c, a, b = iv(r["peak_id"])
                if any(c == rc and a < rb and b > ra for rc, ra, rb in ref[g]):
                    hits.append(r)
            best = max(hits, key=lambda r: num(r["atac_log2FC_shrunk"]) or -9) if hits else None
            gr = (by_gene.get(g) or [None])[0]
            a_val = num(best["atac_log2FC_shrunk"]) if best else None
            r_val = num(gr["rna_log2FC_shrunk"]) if gr and gr["rna_class"] not in ("not_in_rna", "not_tested") else None
            atac[(i, j)] = (a_val, bool(best and best["atac_class"] == "opened"))
            rna[(i, j)] = (r_val, bool(gr and gr["rna_class"] in ("up", "down")))
            table.append({"gene": g, "contrast": cid, "atac_peak": best["peak_id"] if best else "",
                          "atac_log2FC_shrunk": "" if a_val is None else f"{a_val:.2f}",
                          "atac_opened_DAR": "yes" if atac[(i, j)][1] else "",
                          "rna_log2FC_shrunk": "" if r_val is None else f"{r_val:.2f}",
                          "rna_class": gr["rna_class"] if gr else ""})
    with open(OUT / "shared_OD_heatmap.tsv", "w", newline="") as fh:
        fh.write("# Shared OD CREs (GSE122768 LPS and GSE220041 stroke) followed across contrasts; made by scripts/plot_shared_od_heatmap.py\n")
        w = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    plot(atac, rna)
    print(f"written: {OUT / 'shared_OD_heatmap.png'}")


def panel(ax, vals, title, lim):
    n_r, n_c = len(GENES), len(COLS)
    grid = [[(vals[(i, j)][0] if vals[(i, j)][0] is not None else float("nan")) for j in range(n_c)] for i in range(n_r)]
    cmap = CMAP.copy()
    cmap.set_bad(NA)
    im = ax.imshow(grid, cmap=cmap, vmin=-lim, vmax=lim, aspect="auto")
    for i in range(n_r):
        for j in range(n_c):
            v, sig = vals[(i, j)]
            if v is None:
                ax.text(j, i, "–", ha="center", va="center", fontsize=10, color=MUTED)
            elif sig:
                ax.scatter(j, i, s=46, c=INK if abs(v) < lim * 0.6 else SURFACE, marker="o", linewidths=0)
    for x in (2.5, 5.5):
        ax.axvline(x, color=SURFACE, lw=4)
    ax.set_xticks(range(n_c), [c[2] for c in COLS], fontsize=9.5, rotation=0)
    ax.xaxis.tick_top()
    ax.set_yticks(range(n_r), GENES, fontsize=12, fontstyle="italic")
    ax.set_title(title, fontsize=13, color=INK, loc="left", pad=62)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    return im


def plot(atac, rna):
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                         "xtick.color": INK2, "ytick.color": INK})
    fig, axes = plt.subplots(1, 2, figsize=(17, 7.2), gridspec_kw={"wspace": 0.12})
    im1 = panel(axes[0], atac, "ATAC: the same enhancer (log2FC)", 3)
    im2 = panel(axes[1], rna, "RNA: the nearest gene (log2FC)", 2)
    axes[1].set_yticks(range(len(GENES)), [""] * len(GENES))
    for ax, im in ((axes[0], im1), (axes[1], im2)):
        cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04, aspect=40)
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=9, colors=INK2)
    fig.text(0.125, 0.015, "● = significant (padj < 0.05, |log2FC| > 0.5)   – = no overlapping peak / gene not tested   "
             "Reference CREs: opened + gene down in GSE122768 LPS and GSE220041 stroke", fontsize=10, color=INK2)
    fig.savefig(OUT / "shared_OD_heatmap.png", dpi=200, bbox_inches="tight")
    fig.savefig(OUT / "shared_OD_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
