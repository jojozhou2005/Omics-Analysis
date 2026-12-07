#!/usr/bin/env python3
"""Global gene-level correlation of every mouse RNA contrast with every mouse ATAC contrast.

Usage: python3 global_rna_atac_correlation.py <config/microglia_comparisons.tsv> <config/microglia_rnaseq_comparisons.tsv>
Needs scipy + matplotlib (module load python3). Rerun whenever a new RNA or ATAC contrast is added.

Gene-level values:
  RNA  = DESeq2 shrunk log2FC of the gene (rna_expression/<rna contrast>/gene_differential_expression.tsv)
  ATAC = mean shrunk log2FC of the peaks whose nearest protein-coding TSS (mm10 ncbiRefSeq, as everywhere
         in the project) is this gene and lies within 2 kb (promoter peaks). Each ATAC study has its own peak set,
         so gene level is the only common coordinate across studies.
Three matrices of Spearman rho over genes measured in both (BH across each matrix):
  RNA x ATAC   matched pairs (same study design) are outlined; off-matched cells show shared programs
  ATAC x ATAC  which chromatin responses resemble each other
  RNA x RNA    which expression responses resemble each other
Outputs: deliverables/microglia_repressor_loss_CREs/summary_mouse/rna_vs_atac/global_correlation_{long.tsv,matrices.png/.pdf}
"""

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_repressor_cre_table import GTF, load_tss, nearest  # noqa: E402
from microglia_config import DB, da_dir, load_comparisons  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

OUT = DB / "summary_mouse" / "rna_vs_atac"
PROMOTER_BP = 2000
MIN_GENES = 200
CONTEXT_ORDER = ["inflammation", "stroke", "disease", "genetic", "accelerated_aging"]
INK, INK2, MUTED, SURFACE = "#0b0b0b", "#52514e", "#898781", "#fcfcfb"
CMAP = LinearSegmentedColormap.from_list("div", ["#1c5cab", "#86b6ef", "#f0efec", "#ef9a9a", "#b3261e"])


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def bh(ps):
    idx = [i for i, p in enumerate(ps) if p is not None]
    order = sorted(idx, key=lambda i: ps[i])
    out, running, n = [None] * len(ps), 1.0, len(idx)
    for rank, i in reversed(list(enumerate(order, 1))):
        running = min(running, ps[i] * n / rank)
        out[i] = running
    return out


def atac_gene_values(cfg, tss):
    vals = defaultdict(list)
    for r in read_tsv(da_dir(cfg) / "peak_differential_accessibility.tsv"):
        x = num(r["log2FC_shrunk"])
        if x is None or r["padj"] in ("", "NA"):  # tested peaks only
            continue
        chrom, rng = r["peak_id"].rsplit(":", 1)
        a, b = (int(v) for v in rng.split("-"))
        gene, _, dist = nearest(chrom, (a + b) // 2, tss)
        if gene and dist != "" and abs(dist) <= PROMOTER_BP:
            vals[gene.upper()].append(x)
    return {g: sum(v) / len(v) for g, v in vals.items()}


def rna_gene_values(path):
    best = {}
    for r in read_tsv(path):
        x, bm = num(r["log2FC_shrunk"]), num(r["baseMean"]) or 0
        name = (r["gene_name"] or "").upper()
        if x is None or not name or name == "NA" or r["padj"] in ("", "NA"):
            continue
        if name not in best or bm > best[name][1]:
            best[name] = (x, bm)
    return {g: v[0] for g, v in best.items()}


def corr(a, b):
    common = [g for g in a if g in b]
    if len(common) < MIN_GENES:
        return None, None, len(common)
    r, p = spearmanr([a[g] for g in common], [b[g] for g in common])
    return r, p, len(common)


def short(cid, ctx):
    return f"{cid}  [{ctx}]"


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    cfg = {c["comparison_id"]: c for c in load_comparisons(sys.argv[1])}
    rank = lambda c: (CONTEXT_ORDER.index(c["category"]) if c["category"] in CONTEXT_ORDER else 99, c["comparison_id"])
    tss = load_tss(GTF["mm10"])["protein_coding"]

    atac = []
    for c in sorted((c for c in cfg.values() if c["species"] == "mouse" and c["cre_level"] == "yes"), key=rank):
        if (da_dir(c) / "peak_differential_accessibility.tsv").exists():
            atac.append((c["comparison_id"], c["category"], atac_gene_values(c, tss)))
    rna, matched = [], set()
    for rc in read_tsv(sys.argv[2]):
        c = cfg.get(rc["atac_comparison_id"])
        if not c or c["species"] != "mouse":
            continue
        path = DB / c["dataset_folder"] / "rna_expression" / rc["rna_comparison_id"] / "gene_differential_expression.tsv"
        if path.exists():
            rna.append((rc["rna_comparison_id"], c["category"], rna_gene_values(path), rank(c)))
            matched.add((rc["rna_comparison_id"], rc["atac_comparison_id"]))
    rna.sort(key=lambda t: t[3])
    rna = [t[:3] for t in rna]
    print(f"{len(rna)} RNA contrasts x {len(atac)} ATAC contrasts")

    long = []
    blocks = {"RNA_x_ATAC": (rna, atac), "ATAC_x_ATAC": (atac, atac), "RNA_x_RNA": (rna, rna)}
    mats = {}
    for name, (rows, cols) in blocks.items():
        cells = []
        for ri, (rid, rctx, rv) in enumerate(rows):
            for ci, (cid, cctx, cv) in enumerate(cols):
                if name != "RNA_x_ATAC" and ri == ci:
                    cells.append((ri, ci, rid, cid, 1.0, 0.0, len(rv), rctx, cctx))
                    continue
                r, p, n = corr(rv, cv)
                cells.append((ri, ci, rid, cid, r, p, n, rctx, cctx))
        padj = bh([None if (name != "RNA_x_ATAC" and c[0] == c[1]) else c[5] for c in cells])
        mats[name] = {}
        for c, q in zip(cells, padj):
            mats[name][(c[0], c[1])] = (c[4], q)
            if name != "RNA_x_ATAC" and c[0] == c[1]:
                continue
            long.append({"matrix": name, "row": c[2], "row_context": c[7], "col": c[3], "col_context": c[8],
                         "matched_pair": "yes" if (c[2], c[3]) in matched else "", "n_genes": c[6],
                         "spearman_rho": "" if c[4] is None else f"{c[4]:.3f}",
                         "p": "" if c[5] is None else f"{c[5]:.2g}", "padj_BH": "" if q is None else f"{q:.2g}"})
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "global_correlation_long.tsv", "w", newline="") as fh:
        for line in ["Gene-level Spearman correlations, made by scripts/global_rna_atac_correlation.py.",
                     f"RNA = shrunk log2FC; ATAC = mean shrunk log2FC of tested peaks whose nearest protein-coding TSS is the gene, within {PROMOTER_BP} bp.",
                     f"Cells with < {MIN_GENES} shared genes are blank. BH within each matrix. matched_pair = RNA and ATAC of the same study design.",
                     "RNA x ATAC pairs from different studies compare different animals, labs and time points: read them as shared programs, not regulation."]:
            fh.write(f"# {line}\n")
        w = csv.DictWriter(fh, fieldnames=list(long[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(long)
    plot(rna, atac, mats, matched, OUT / "global_correlation_matrices.png")
    plot_rna_x_atac_annotated(rna, atac, mats["RNA_x_ATAC"], matched, OUT / "global_correlation_RNAxATAC_annotated.png")
    # quick text summary
    mrows = [l for l in long if l["matrix"] == "RNA_x_ATAC" and l["spearman_rho"]]
    print("matched pairs:")
    for l in mrows:
        if l["matched_pair"]:
            print(f"  {l['row']:32s} {l['col']:34s} rho {l['spearman_rho']:>6s}  n={l['n_genes']}")
    print("strongest unmatched RNA x ATAC:")
    for l in sorted((l for l in mrows if not l["matched_pair"]), key=lambda l: -abs(float(l["spearman_rho"])))[:10]:
        print(f"  {l['row']:32s} {l['col']:34s} rho {l['spearman_rho']:>6s}  padj {l['padj_BH']}")
    print(f"written: {OUT}")


def heat(ax, rows, cols, mat, title, outline=None, ylabels=True, lim=0.5):
    n_r, n_c = len(rows), len(cols)
    grid = [[(mat.get((i, j), (None, None))[0]) for j in range(n_c)] for i in range(n_r)]
    im = ax.imshow([[v if v is not None else float("nan") for v in row] for row in grid], cmap=CMAP, vmin=-lim, vmax=lim)
    for i in range(n_r):
        for j in range(n_c):
            v, q = mat.get((i, j), (None, None))
            if v is None:
                continue
            star = "*" if (q is not None and q < 0.05 and not (rows is cols and i == j)) else ""
            ax.text(j, i, f"{v:.2f}{star}" if not (rows is cols and i == j) else "", ha="center", va="center", fontsize=7,
                    color="#ffffff" if abs(v) > 0.35 else INK)
            if outline and (rows[i][0], cols[j][0]) in outline:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=1.4))
    ax.set_xticks(range(n_c), [short(c[0], c[1]) for c in cols], rotation=55, ha="right", fontsize=8)
    ax.set_yticks(range(n_r), [short(r[0], r[1]) for r in rows] if ylabels else [""] * n_r, fontsize=8)
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    for side in ax.spines.values():
        side.set_edgecolor(MUTED)
    return im


def plot(rna, atac, mats, matched, out_png):
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                         "xtick.color": INK2, "ytick.color": INK2})
    na, nr = len(atac), len(rna)
    cell = 0.5
    fig = plt.figure(figsize=(max(cell * na * 2 + cell * nr, cell * na) + 8, cell * (nr + na) + 11))
    gs = fig.add_gridspec(2, 2, height_ratios=[nr + 7, na + 7], width_ratios=[na, nr], hspace=0.75, wspace=0.75)
    im = heat(fig.add_subplot(gs[0, :]), rna, atac, mats["RNA_x_ATAC"],
              "A  RNA contrast (rows) vs ATAC contrast (columns), gene level; outlined = matched RNA/ATAC of one study",
              outline=matched)
    heat(fig.add_subplot(gs[1, 0]), atac, atac, mats["ATAC_x_ATAC"], "B  ATAC vs ATAC")
    heat(fig.add_subplot(gs[1, 1]), rna, rna, mats["RNA_x_RNA"], "C  RNA vs RNA")
    cb = fig.colorbar(im, ax=fig.axes[0], fraction=0.02, pad=0.01)
    cb.set_label("Spearman rho (gene level)", fontsize=8, color=INK2)
    cb.outline.set_visible(False)
    fig.text(0.01, -0.03, "* BH padj < 0.05 within the matrix. ATAC = mean log2FC of promoter peaks (<= 2 kb) of each gene; "
             "RNA = DESeq2 shrunk log2FC. Blank = fewer than 200 shared genes.", fontsize=7, color=INK2)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)

# Plain-language descriptions for presenting (falls back to the contrast id when missing)
DESC = {
    "GSE122766_CD452_LPS": "LPS 12 h, host microglia (bone-marrow chimera, ~10 mo)",
    "GSE201813_CON_LPS": "LPS 18 h, adult (8–10 wk)",
    "GSE201813_MIA_LPS": "LPS 18 h, offspring of maternal immune activation",
    "GSE208386_LPS_3mo": "LPS 2 h, 3 mo",
    "GSE208386_LPS_14mo": "LPS 2 h, 14 mo",
    "GSE208386_LPS_24mo": "LPS 2 h, 24 mo",
    "GSE220042_sham_vs_tFCI_pooled": "Stroke (60-min MCAO), 3 d",
    "GSE220042_tFCI_WT_vs_miKO": "HDAC3 microglia KO vs WT, after stroke",
    "GSE231403_5xFAD_9m": "5xFAD amyloid model, 9 mo",
    "GSE278449_SgshKO_4mo": "Sgsh KO: lysosomal storage disease (MPS IIIA), 4 mo",
    "GSE231403_IRF8KO_3m": "IRF8 KO (microglia identity TF), 3 mo",
    "GSE266422_IRF8KO_P9P14": "IRF8 KO, pups P9/P14",
    "GSE227606_Ercc1_12wk": "Ercc1 KO: DNA-repair accelerated aging, 12 wk",
    "GSE227606_Ercc1_6wk": "Ercc1 KO: DNA-repair accelerated aging, 6 wk",
    "GSE122768_CD452_LPS_vs_nt_pooled": "LPS 12 h, host MG",
    "GSE201815_LPS": "LPS 18 h, adult",
    "GSE201815_MIA_LPS": "LPS 18 h, MIA offspring",
    "GSE208346_3month_LPS": "LPS 2 h, 3 mo",
    "GSE208346_14month_LPS": "LPS 2 h, 14 mo",
    "GSE208346_24month_LPS": "LPS 2 h, 24 mo",
    "GSE220041_sham_vs_tFCI_pooled": "Stroke, 3 d",
    "GSE220041_tFCI_WT_vs_miKO": "HDAC3 KO, stroke",
    "GSE266421_5xFAD": "5xFAD X04+, 10 mo",
    "GSE278447_SgshKO": "Sgsh KO, 4 mo",
    "GSE296025_5xFAD_CD11cneg": "5xFAD CD11c−",
    "GSE296025_5xFAD_CD11cpos": "5xFAD CD11c+ (DAM)",
    "GSE231401_IRF8KO": "IRF8 KO, 3 mo",
    "GSE266421_IRF8KO": "IRF8 KO, P9/P14",
    "GSE227605_Ercc1_12wk": "Ercc1 KO, 12 wk",
    "GSE227605_Ercc1_6wk": "Ercc1 KO, 6 wk",
}
CTX_COLOR = {"inflammation": "#2a78d6", "stroke": "#eb6834", "disease": "#1baf7a", "genetic": "#6250d6", "accelerated_aging": "#898781"}
CTX_NAME = {"inflammation": "LPS", "stroke": "stroke", "disease": "disease", "genetic": "genetic", "accelerated_aging": "aging"}


def plot_rna_x_atac_annotated(rna, atac, mat, matched, out_png):
    """Panel A alone, rows and columns labelled in plain language with a context tag, for presenting."""
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                         "xtick.color": INK2, "ytick.color": INK})
    # display order = DESC order (LPS 12 h, 18 h, MIA, 2 h by age, stroke, disease, genetic, aging); unknown ids last
    order = list(DESC)
    key = lambda cid: order.index(cid) if cid in order else len(order)
    ri = sorted(range(len(rna)), key=lambda i: key(rna[i][0]))
    ai = sorted(range(len(atac)), key=lambda j: key(atac[j][0]))
    mat = {(a, b): mat.get((ri[a], ai[b]), (None, None)) for a in range(len(ri)) for b in range(len(ai))}
    rna, atac = [rna[i] for i in ri], [atac[j] for j in ai]
    nr, na = len(rna), len(atac)
    fig, ax = plt.subplots(figsize=(0.62 * na + 7.5, 0.5 * nr + 4.2))
    grid = [[(mat.get((i, j), (None, None))[0]) for j in range(na)] for i in range(nr)]
    im = ax.imshow([[v if v is not None else float("nan") for v in row] for row in grid], cmap=CMAP, vmin=-0.5, vmax=0.5, aspect="auto")
    for i in range(nr):
        for j in range(na):
            v, q = mat.get((i, j), (None, None))
            if v is None:
                continue
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.5, color="#ffffff" if abs(v) > 0.35 else INK)
            if (rna[i][0], atac[j][0]) in matched:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=1.8))
    ax.set_xticks(range(na), [DESC.get(c[0], c[0]) for c in atac], rotation=50, ha="right", fontsize=9)
    ax.set_yticks(range(nr), [DESC.get(r[0], r[0]) for r in rna], fontsize=9.5)
    for t, r in zip(ax.get_yticklabels(), rna):
        t.set_color(INK)
    # context tags: coloured squares beside each row / under each column
    for i, r in enumerate(rna):
        ax.add_patch(Rectangle((-1.05, i - 0.35), 0.4, 0.7, color=CTX_COLOR.get(r[1], MUTED), clip_on=False))
    for j, c in enumerate(atac):
        ax.add_patch(Rectangle((j - 0.35, nr - 0.45 + 0.1), 0.7, 0.4, color=CTX_COLOR.get(c[1], MUTED), clip_on=False))
    ax.set_xlim(-0.5, na - 0.5)
    ax.set_ylim(nr - 0.5 + 0.6, -0.5)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.tick_params(axis="y", pad=40)  # row labels sit left of the context tags
    ax.tick_params(axis="x", pad=18)  # column labels sit below the context tags
    ax.set_ylabel("RNA-seq contrast (gene expression)", fontsize=10, color=INK2)
    ax.set_xlabel("ATAC-seq contrast (promoter accessibility of the same genes)", fontsize=10, color=INK2)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label("Spearman ρ, gene level", fontsize=9, color=INK2)
    cb.outline.set_visible(False)
    from matplotlib.patches import Patch
    seen = []
    for c in [r[1] for r in rna] + [c[1] for c in atac]:
        if c not in seen:
            seen.append(c)
    handles = [Patch(color=CTX_COLOR.get(c, MUTED), label=CTX_NAME.get(c, c)) for c in seen]
    handles.append(Rectangle((0, 0), 1, 1, fill=False, ec=INK, lw=1.8, label="same study (matched RNA and ATAC)"))
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.01), ncol=len(handles), frameon=False, fontsize=9)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)



if __name__ == "__main__":
    main()
