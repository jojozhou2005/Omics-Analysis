#!/usr/bin/env python3
"""Pair ATAC differential accessibility with RNA differential expression, contrast by contrast.

Usage: python3 compare_rna_atac.py <config/microglia_comparisons.tsv> <config/microglia_rnaseq_comparisons.tsv>
Needs scipy + matplotlib (module load python3). Run after run_microglia_repressor_cre.sh steps 1-2
and run_rnaseq_deseq2.sh.

For each RNA contrast and its paired ATAC comparison (same control -> treatment):
  1. Every tested ATAC peak gets its nearest protein-coding TSS (mm10 ncbiRefSeq, as in the rest of the
     project: build_repressor_cre_table.nearest) and that gene's RNA result (GENCODE vM25 gene_name).
  2. Peak classes: opened / closed (padj < 0.05, sign of log2FC), ns, not_tested (padj NA).
     Gene classes: up / down (padj < 0.05), ns, not_tested (filtered or padj NA), not_in_rna.
     Both DESeq2 runs test |log2FC| > 0.5, so "significant" means the same effect size in both assays.
  3. Agreement: Spearman rho of shrunk log2FCs (all pairs, promoter |d| <= 2 kb, distal, DAR-only);
     direction concordance of DAR-DEG pairs (binomial vs 50%); gene-level Fisher tests
     (genes with >= 1 opened DAR and no closed DAR vs genes whose peaks are all ns: RNA up? and the mirror).
  4. Cross matrix: rho between every RNA contrast and every ATAC contrast of the same ATAC dataset, gene level
     (mean shrunk ATAC log2FC of the gene's promoter peaks vs RNA shrunk log2FC). The matched contrast
     should be the strongest cell; off-diagonal cells show how much is shared biology.

Outputs: <dataset_folder>/rna_vs_atac/
  <atac_cid>_peak_gene_pairs.tsv   one row per tested ATAC peak
  <atac_cid>_gene_level.tsv        one row per RNA-tested gene with >= 1 assigned peak
  rna_vs_atac_summary.tsv          one row per contrast
  rna_vs_atac_cross_matrix.tsv     RNA contrast x ATAC contrast rho
  rna_vs_atac_overview.{png,pdf}
TSVs start with '#' lines describing the criteria (read with comment='#').
"""

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_repressor_cre_table import GTF, load_tss, nearest  # noqa: E402
from microglia_config import DB, da_dir, load_comparisons  # noqa: E402
from rank_repressor_cres import REPRESSORS  # noqa: E402  (factor, JASPAR motif names, specificity tier, reason)

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.stats import binomtest, fisher_exact, mannwhitneyu, spearmanr  # noqa: E402

PADJ = 0.05
PROMOTER_BP = 2000
ROOT_BATCH = Path(__file__).resolve().parents[1] / "batch/Microglia"
QUADS = [("OU", "opened", "up"), ("OD", "opened", "down"), ("CU", "closed", "up"), ("CD", "closed", "down")]

# dataviz reference palette (references/palette.md): categorical slots 1-2, ink, muted, surface
BLUE, ORANGE = "#2a78d6", "#eb6834"
INK, INK2, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e4e3df", "#fcfcfb"


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))


def write_tsv(path, rows, fields, header):
    with open(path, "w", newline="") as handle:
        for line in header:
            handle.write(f"# {line}\n")
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def sig_class(padj, lfc, up, down):
    p, l = num(padj), num(lfc)
    if p is None or l is None:
        return "not_tested"
    if p < PADJ:
        return up if l > 0 else down
    return "ns"


def rho(xs, ys):
    pairs = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]
    if len(pairs) < 10:
        return None, None, len(pairs)
    r, p = spearmanr([a for a, _ in pairs], [b for _, b in pairs])
    return r, p, len(pairs)


def load_rna(path):
    """gene_name -> row; duplicated names keep the higher baseMean."""
    by_name = {}
    for r in read_tsv(path):
        name = r["gene_name"]
        if not name or name == "NA":
            continue
        if name not in by_name or (num(r["baseMean"]) or 0) > (num(by_name[name]["baseMean"]) or 0):
            by_name[name] = r
    upper = {k.upper(): v for k, v in by_name.items()}
    return by_name, upper


def repressor_sites(cfg):
    """{peak_id: set of ranked repressor factors whose motif occurs in the peak} from the study's TOBIAS motif scan.

    The scan (BINDetect beds/<motif>_all.bed) is identical across BINDetect runs of one study, so a pooled
    comparison without its own BINDetect run borrows any run of the same study. LXR = NR1H2 + NR1H3 (same site).
    """
    root = ROOT_BATCH / cfg["batch_dir"]
    runs = [root / cfg["bindetect_dir"]] if cfg["bindetect_dir"] else sorted((root / "tobias/by_study" / cfg["study"] / "BINDetect").glob("*"))
    runs = [r for r in runs if r.is_dir() and any(r.glob("*/beds/*_all.bed"))]
    if not runs:
        return None
    factor_of = {m.lower(): f for f, motifs, _, _ in REPRESSORS for m in motifs}
    sites = defaultdict(set)
    for bed in runs[0].glob("*/beds/*_all.bed"):
        factor = factor_of.get(bed.parent.parent.name.rsplit("_", 1)[0].lower())
        if not factor:
            continue
        with open(bed) as fh:
            for line in fh:
                f = line.split("\t", 10)
                sites[f"{f[6]}:{f[7]}-{f[8]}"].add(factor)
    return sites


def pair_contrast(atac_cfg, rna_path, tss, motif_sites=None):
    rna, rna_upper = load_rna(rna_path)
    rows = []
    for p in read_tsv(da_dir(atac_cfg) / "peak_differential_accessibility.tsv"):
        chrom, rng = p["peak_id"].rsplit(":", 1)
        start, end = (int(x) for x in rng.split("-"))
        gene, _, dist = nearest(chrom, (start + end) // 2, tss)
        g = rna.get(gene) or rna_upper.get(gene.upper()) if gene else None
        a_cls = sig_class(p["padj"], p["log2FC"], "opened", "closed")
        if g is None:
            r_cls = "not_in_rna"
        else:
            r_cls = sig_class(g["padj"], g["log2FC"], "up", "down")
        if a_cls in ("opened", "closed") and r_cls in ("up", "down"):
            pair = "concordant" if (a_cls == "opened") == (r_cls == "up") else "discordant"
        elif a_cls in ("opened", "closed"):
            pair = "DAR_only"
        elif r_cls in ("up", "down"):
            pair = "DEG_only"
        else:
            pair = "neither"
        rows.append({
            "peak_id": p["peak_id"], "nearest_protein_coding_gene": gene, "distance_to_pc_TSS_bp": dist,
            "region": "" if dist == "" else ("promoter" if abs(dist) <= PROMOTER_BP else "distal"),
            "atac_baseMean": p["baseMean"], "atac_log2FC": p["log2FC"], "atac_log2FC_shrunk": p["log2FC_shrunk"],
            "atac_padj": p["padj"], "atac_class": a_cls,
            "rna_gene_id": g["gene_id"] if g else "", "rna_baseMean": g["baseMean"] if g else "",
            "rna_log2FC": g["log2FC"] if g else "", "rna_log2FC_shrunk": g["log2FC_shrunk"] if g else "",
            "rna_padj": g["padj"] if g else "", "rna_class": r_cls, "pair_class": pair,
            "repressor_motifs": "NA" if motif_sites is None else ";".join(sorted(motif_sites.get(p["peak_id"], ())))})
    return rows, rna


def gene_level(rows):
    genes = defaultdict(list)
    for r in rows:
        if r["rna_class"] not in ("not_in_rna", "not_tested") and r["atac_class"] != "not_tested":
            genes[r["nearest_protein_coding_gene"]].append(r)
    out = []
    for gene, rs in genes.items():
        n_open = sum(r["atac_class"] == "opened" for r in rs)
        n_close = sum(r["atac_class"] == "closed" for r in rs)
        prom = [num(r["atac_log2FC_shrunk"]) for r in rs if r["region"] == "promoter"]
        prom = [x for x in prom if x is not None]
        dars = [r for r in rs if r["atac_class"] in ("opened", "closed")]
        best = min(dars, key=lambda r: num(r["atac_padj"])) if dars else None
        out.append({
            "gene": gene, "rna_gene_id": rs[0]["rna_gene_id"], "rna_baseMean": rs[0]["rna_baseMean"],
            "rna_log2FC_shrunk": rs[0]["rna_log2FC_shrunk"], "rna_padj": rs[0]["rna_padj"], "rna_class": rs[0]["rna_class"],
            "n_peaks": len(rs), "n_opened": n_open, "n_closed": n_close,
            "gene_atac_class": ("mixed" if n_open and n_close else "opened" if n_open else "closed" if n_close else "ns"),
            "n_promoter_peaks": len(prom),
            "promoter_atac_log2FC_shrunk_mean": f"{sum(prom) / len(prom):.4f}" if prom else "",
            "top_DAR": best["peak_id"] if best else "", "top_DAR_log2FC_shrunk": best["atac_log2FC_shrunk"] if best else "",
            "top_DAR_padj": best["atac_padj"] if best else "", "top_DAR_distance_bp": best["distance_to_pc_TSS_bp"] if best else ""})
    return out


def fisher_gene(genes, atac_cls, rna_cls):
    """Genes whose DARs are all `atac_cls` vs genes with peaks but no DAR: is RNA `rna_cls` enriched?"""
    a = sum(g["gene_atac_class"] == atac_cls and g["rna_class"] == rna_cls for g in genes)
    b = sum(g["gene_atac_class"] == atac_cls and g["rna_class"] != rna_cls for g in genes)
    c = sum(g["gene_atac_class"] == "ns" and g["rna_class"] == rna_cls for g in genes)
    d = sum(g["gene_atac_class"] == "ns" and g["rna_class"] != rna_cls for g in genes)
    odds, p = fisher_exact([[a, b], [c, d]]) if (a + b) and (c + d) else (None, None)
    return a, a + b, c, c + d, odds, p


def short(condition):
    """'WT_sham+HDAC3miKO_sham' -> 'all sham' for pooled groups."""
    return f"all {condition.split('+')[0].rsplit('_', 1)[-1]}" if "+" in condition else condition


def fmt(v, digits=3):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.{digits}g}"
    return str(v)


def summarize(cid, rid, rows, genes, rna_path):
    s = {"atac_comparison_id": cid, "rna_comparison_id": rid}
    s["atac_peaks_tested"] = sum(r["atac_class"] != "not_tested" for r in rows)
    s["atac_opened"] = sum(r["atac_class"] == "opened" for r in rows)
    s["atac_closed"] = sum(r["atac_class"] == "closed" for r in rows)
    classes = [sig_class(g["padj"], g["log2FC"], "up", "down") for g in read_tsv(rna_path)]  # same counts as deseq2_summary.txt
    s["rna_genes_tested"] = sum(c != "not_tested" for c in classes)
    s["rna_up"], s["rna_down"] = classes.count("up"), classes.count("down")
    paired = [r for r in rows if r["atac_class"] != "not_tested" and r["rna_class"] not in ("not_in_rna", "not_tested")]
    s["peaks_paired_with_tested_gene"] = len(paired)
    for label, sub in [("all", paired), ("promoter", [r for r in paired if r["region"] == "promoter"]),
                       ("distal", [r for r in paired if r["region"] == "distal"]),
                       ("DAR", [r for r in paired if r["atac_class"] in ("opened", "closed")])]:
        r_, p_, n_ = rho([num(r["atac_log2FC_shrunk"]) for r in sub], [num(r["rna_log2FC_shrunk"]) for r in sub])
        s[f"rho_{label}"], s[f"rho_{label}_p"], s[f"n_{label}"] = fmt(r_), fmt(p_), n_
    both = [r for r in paired if r["pair_class"] in ("concordant", "discordant")]
    conc = sum(r["pair_class"] == "concordant" for r in both)
    s["DAR_DEG_pairs"], s["DAR_DEG_concordant"] = len(both), conc
    s["DAR_DEG_pct_concordant"] = fmt(100 * conc / len(both), 3) if both else ""
    s["DAR_DEG_binom_p"] = fmt(binomtest(conc, len(both), 0.5).pvalue) if both else ""
    # DAR-free test: promoter ATAC change of RNA up / down genes vs RNA-unchanged genes (Mann-Whitney)
    prom = {c: [num(g["promoter_atac_log2FC_shrunk_mean"]) for g in genes
                if g["rna_class"] == c and g["promoter_atac_log2FC_shrunk_mean"] != ""] for c in ("up", "down", "ns")}
    for c in ("up", "down", "ns"):
        s[f"promoter_atac_median_rna_{c}"] = fmt(sorted(prom[c])[len(prom[c]) // 2], 3) if prom[c] else ""
        s[f"n_genes_promoter_rna_{c}"] = len(prom[c])
    for c in ("up", "down"):
        s[f"promoter_atac_rna_{c}_vs_ns_p"] = fmt(mannwhitneyu(prom[c], prom["ns"]).pvalue) if prom[c] and prom["ns"] else ""
    for atac_cls, rna_cls in [("opened", "up"), ("closed", "down"), ("opened", "down"), ("closed", "up")]:
        a, na, c, nc, odds, p = fisher_gene(genes, atac_cls, rna_cls)
        k = f"genes_{atac_cls}_DAR_rna_{rna_cls}"
        s[k] = f"{a}/{na}"
        s[f"{k}_bg"] = f"{c}/{nc}"
        s[f"{k}_OR"], s[f"{k}_p"] = fmt(odds), fmt(p)
    return s


def plot(series_out, contrasts, cross, out_png):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.titlecolor": INK, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE})
    n = len(contrasts)
    fig = plt.figure(figsize=(3.4 * n + 4.2, 4.6))
    gs = fig.add_gridspec(1, n + 1, width_ratios=[1] * n + [1.25], wspace=0.42)
    for i, (cid, label, rows, s) in enumerate(contrasts):
        ax = fig.add_subplot(gs[0, i])
        prom = [r for r in rows if r["region"] == "promoter" and r["atac_class"] != "not_tested"
                and r["rna_class"] not in ("not_in_rna", "not_tested")]
        bg = [r for r in prom if r["pair_class"] not in ("concordant", "discordant")]
        ax.scatter([num(r["atac_log2FC_shrunk"]) for r in bg], [num(r["rna_log2FC_shrunk"]) for r in bg],
                   s=3, c=MUTED, alpha=0.25, linewidths=0, rasterized=True)
        for cls, color, marker in [("discordant", ORANGE, "s"), ("concordant", BLUE, "o")]:
            sub = [r for r in rows if r["pair_class"] == cls]
            ax.scatter([num(r["atac_log2FC_shrunk"]) for r in sub], [num(r["rna_log2FC_shrunk"]) for r in sub],
                       s=16, c=color, marker=marker, edgecolors=SURFACE, linewidths=0.8, zorder=3)
        both = sorted((r for r in rows if r["pair_class"] == "concordant"),
                      key=lambda r: -abs(num(r["rna_log2FC_shrunk"])) - abs(num(r["atac_log2FC_shrunk"])))
        seen, placed = set(), []
        xr = ax.get_xlim()[1] - ax.get_xlim()[0] or 1
        yr = ax.get_ylim()[1] - ax.get_ylim()[0] or 1
        for r in both:
            g = r["nearest_protein_coding_gene"]
            x, y = num(r["atac_log2FC_shrunk"]), num(r["rna_log2FC_shrunk"])
            # skip a label that would sit on top of one already placed
            if g in seen or any(abs(x - px) / xr < 0.18 and abs(y - py) / yr < 0.06 for px, py in placed):
                continue
            seen.add(g)
            placed.append((x, y))
            ax.annotate(g, (num(r["atac_log2FC_shrunk"]), num(r["rna_log2FC_shrunk"])), xytext=(3, 3),
                        textcoords="offset points", fontsize=7, color=INK2, fontstyle="italic")
            if len(seen) == 4:
                break
        ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        ax.axvline(0, color=GRID, lw=0.8, zorder=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_title(label.replace(" -> ", " →\n"), fontsize=9, loc="left")
        ax.set_xlabel("ATAC log2FC (shrunk)")
        if i == 0:
            ax.set_ylabel("RNA log2FC of nearest gene (shrunk)")
        txt = (f"promoter peaks: rho {s['rho_promoter']} (n={s['n_promoter']})\n"
               f"all peaks: rho {s['rho_all']}\n"
               f"DAR+DEG pairs: {s['DAR_DEG_concordant']}/{s['DAR_DEG_pairs']} same direction\n"
               f"median promoter ATAC log2FC of genes\n"
               f"  RNA up {s['promoter_atac_median_rna_up']} · down {s['promoter_atac_median_rna_down']} · "
               f"unchanged {s['promoter_atac_median_rna_ns']}")
        ax.text(0.0, -0.22, txt, transform=ax.transAxes, va="top", fontsize=7, color=INK2)
    handles = [Line2D([], [], ls="", marker="o", color=BLUE, label="DAR + DEG, same direction (any distance)"),
               Line2D([], [], ls="", marker="s", color=ORANGE, label="DAR + DEG, opposite direction (any distance)"),
               Line2D([], [], ls="", marker="o", color=MUTED, alpha=0.5, label="other promoter peaks (|d| <= 2 kb)")]
    fig.legend(handles=handles, loc="lower left", ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.03, -0.27))

    # cross matrix (diverging blue <-> red, gray midpoint)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("div", ["#1c5cab", "#86b6ef", "#f0efec", "#ef9a9a", "#b3261e"])
    ax = fig.add_subplot(gs[0, n])
    labels = [c[1] for c in contrasts]
    mat = [[cross.get((ri, ai)) for ai in range(n)] for ri in range(n)]
    lim = max(0.3, max(abs(v) for row in mat for v in row if v is not None))
    im = ax.imshow([[v if v is not None else 0 for v in row] for row in mat], cmap=cmap, vmin=-lim, vmax=lim)
    for ri in range(n):
        for ai in range(n):
            v = mat[ri][ai]
            ax.text(ai, ri, "" if v is None else f"{v:.2f}", ha="center", va="center", fontsize=8,
                    color=INK, fontweight="bold" if ri == ai else "normal")
    ax.set_xticks(range(n), [f"A{i + 1}" for i in range(n)])
    ax.set_yticks(range(n), [f"R{i + 1}" for i in range(n)])
    ax.set_xlabel("ATAC contrast")
    ax.set_ylabel("RNA contrast")
    ax.set_title("Gene-level rho,\nevery RNA × ATAC pair", fontsize=9, loc="left")
    key = "\n".join(f"{i + 1} = {lab}" for i, lab in enumerate(labels))
    ax.text(0.0, -0.3, key, transform=ax.transAxes, fontsize=7, color=INK2, va="top")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, location="right")
    cb.ax.tick_params(labelsize=7)
    cb.outline.set_visible(False)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def quad_of(r):
    for q, a, g in QUADS:
        if r["atac_class"] == a and r["rna_class"] == g:
            return q
    return None


def repressor_quadrants(contrasts):
    out = []
    for cid, label, rows, _ in contrasts:
        pairs = [r for r in rows if quad_of(r)]
        has_motifs = bool(rows) and rows[0]["repressor_motifs"] != "NA"
        groups = [("all DAR+DEG pairs", "", pairs)]
        if has_motifs:
            for factor, _, tier, _ in REPRESSORS:
                groups.append((factor, tier, [r for r in pairs if factor in r["repressor_motifs"].split(";")]))
        for name, tier, sub in groups:
            n = {q: sum(quad_of(r) == q for r in sub) for q, _, _ in QUADS}
            rec = {"contrast": cid, "label": label, "repressor": name, "tier": tier, "n_pairs": len(sub)}
            for q, _, _ in QUADS:
                rec[f"n_{q}"] = n[q]
                rec[f"pct_{q}"] = f"{100 * n[q] / len(sub):.1f}" if sub else ""
            if tier != "" and sub:
                rest = [r for r in pairs if r not in sub]
                t = [[n["OD"], n["OU"]], [sum(quad_of(r) == "OD" for r in rest), sum(quad_of(r) == "OU" for r in rest)]]
                odds, p = fisher_exact(t) if (n["OD"] + n["OU"]) and sum(t[1]) else (None, None)
                rec["OD_vs_OU_OR"] = "" if odds is None else ("inf" if math.isinf(odds) else f"{odds:.2f}")
                rec["OD_vs_OU_p"] = "" if p is None else f"{p:.2g}"
            else:
                rec["OD_vs_OU_OR"] = rec["OD_vs_OU_p"] = ""
            rec["genes_OD"] = ";".join(sorted({r["nearest_protein_coding_gene"] for r in sub if quad_of(r) == "OD"})) if tier != "" else ""
            out.append(rec)
    return out


def plot_repressors(contrasts, quad, out_png):
    """Per contrast: scatter of DAR+DEG pairs with a repressor motif (colour = direction quadrant, shape = tier)
    and stacked bars of each repressor's quadrant mix next to all DAR+DEG pairs."""
    qcolor = {"OU": BLUE, "OD": ORANGE, "CU": "#1baf7a", "CD": "#eda100"}
    qname = {"OU": "opened, gene up", "OD": "opened, gene down", "CU": "closed, gene up", "CD": "closed, gene down"}
    tier_of = {f: t for f, _, t, _ in REPRESSORS}
    marker = {1: "o", 2: "^", 3: "s"}
    # contrasts without any DAR+DEG pair have nothing to show here (they stay in the quadrant table)
    contrasts = [c for c in contrasts if any(quad_of(r) for r in c[2])]
    if not contrasts:
        return
    n = len(contrasts)
    fig = plt.figure(figsize=(13.5, 4.9 * n + 0.8))
    gs = fig.add_gridspec(n, 2, width_ratios=[1, 1.15], wspace=0.45, hspace=0.55)
    for i, (cid, label, rows, s) in enumerate(contrasts):
        ax = fig.add_subplot(gs[i, 0])
        bg = [r for r in rows if r["region"] == "promoter" and r["atac_class"] != "not_tested"
              and r["rna_class"] not in ("not_in_rna", "not_tested")]
        ax.scatter([num(r["atac_log2FC_shrunk"]) for r in bg], [num(r["rna_log2FC_shrunk"]) for r in bg],
                   s=3, c=MUTED, alpha=0.2, linewidths=0, rasterized=True)
        hits = [r for r in rows if quad_of(r) and r["repressor_motifs"] not in ("", "NA")]
        for r in hits:
            facs = r["repressor_motifs"].split(";")
            best = min(tier_of[f] for f in facs)
            ax.scatter(num(r["atac_log2FC_shrunk"]), num(r["rna_log2FC_shrunk"]), s=26, c=qcolor[quad_of(r)],
                       marker=marker[best], edgecolors=SURFACE, linewidths=0.7, zorder=3)
        # label the off-diagonal pairs first (opened+down, then closed+up / closed+down), tier-1 motifs first
        # within each; the dense opened+up cloud gets the leftover labels; skip labels that would collide
        qrank = {"OD": 0, "CU": 1, "CD": 2, "OU": 3}
        order = sorted(hits, key=lambda r: (qrank[quad_of(r)], min(tier_of[f] for f in r["repressor_motifs"].split(";")),
                                            -abs(num(r["rna_log2FC_shrunk"])) - abs(num(r["atac_log2FC_shrunk"]))))
        xr = (ax.get_xlim()[1] - ax.get_xlim()[0]) or 1
        yr = (ax.get_ylim()[1] - ax.get_ylim()[0]) or 1
        placed = []
        for r in order:
            x, y = num(r["atac_log2FC_shrunk"]), num(r["rna_log2FC_shrunk"])
            if any(abs(x - px) / xr < 0.4 and abs(y - py) / yr < 0.045 for px, py in placed):
                continue
            facs = [f.split(" ")[0] for f in r["repressor_motifs"].split(";")]
            ax.annotate(f"{r['nearest_protein_coding_gene']} ({'/'.join(facs[:2])}{'…' if len(facs) > 2 else ''})", (x, y),
                        xytext=(3, 3), textcoords="offset points", fontsize=6.5, color=INK2)
            placed.append((x, y))
            if len(placed) == 12:
                break
        ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        ax.axvline(0, color=GRID, lw=0.8, zorder=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_title(f"{label}: DAR+DEG pairs whose CRE has a repressor motif (n={len(hits)})", fontsize=9, loc="left")
        ax.set_xlabel("ATAC log2FC (shrunk)")
        ax.set_ylabel("RNA log2FC of nearest gene (shrunk)")

        ax = fig.add_subplot(gs[i, 1])
        recs = [q for q in quad if q["contrast"] == cid]
        names = [f"{q['repressor']}" + (f"  [t{q['tier']}]" if q["tier"] != "" else "") + f"  n={q['n_pairs']}" for q in recs]
        ys = list(range(len(recs)))[::-1]
        left = [0.0] * len(recs)
        for q, _, _ in QUADS:
            vals = [float(r[f"pct_{q}"]) if r[f"pct_{q}"] else 0 for r in recs]
            ax.barh(ys, vals, left=left, color=qcolor[q], height=0.72, edgecolor=SURFACE, linewidth=1, label=qname[q])
            left = [a + b for a, b in zip(left, vals)]
        for y, r in zip(ys, recs):
            if r["OD_vs_OU_p"] and float(r["OD_vs_OU_p"]) < 0.05:
                ax.text(101, y, f"OD OR {r['OD_vs_OU_OR']}, p {r['OD_vs_OU_p']}", va="center", fontsize=6.5, color=INK2)
        ax.set_yticks(ys, names, fontsize=7)
        ax.set_xlim(0, 100)
        ax.set_xlabel("% of DAR+DEG pairs")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_title("direction mix per repressor motif", fontsize=9, loc="left")
        if i == 0:
            ax.legend(frameon=False, fontsize=7, ncol=4, loc="lower left", bbox_to_anchor=(-0.05, 1.08))
    shape = [Line2D([], [], ls="", marker=marker[t], color=INK2, label=f"tier {t}") for t in (1, 2, 3)]
    fig.legend(handles=shape, loc="upper left", ncol=3, frameon=False, fontsize=7.5, bbox_to_anchor=(0.05, 0.0),
               title="marker = repressor tier (1 = motif not shared with activators)", title_fontsize=7.5)
    fig.savefig(out_png, dpi=170, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    atac = {c["comparison_id"]: c for c in load_comparisons(sys.argv[1])}
    rna_cfg = read_tsv(sys.argv[2])
    # grouped by ATAC dataset folder: one RNA series can pair with several ATAC datasets and vice versa
    by_series = defaultdict(list)
    for r in rna_cfg:
        by_series[atac[r["atac_comparison_id"]]["dataset_folder"]].append(r)
    tss_cache = {}
    for series, rcs in by_series.items():
        ready = []
        for rc in rcs:
            a = atac[rc["atac_comparison_id"]]
            rna_path = DB / a["dataset_folder"] / "rna_expression" / rc["rna_comparison_id"] / "gene_differential_expression.tsv"
            atac_path = da_dir(a) / "peak_differential_accessibility.tsv"
            missing = [str(p) for p in (rna_path, atac_path) if not p.exists()]
            if missing:
                print(f"{rc['rna_comparison_id']}: skipped, missing {missing}")
                continue
            ready.append((rc, a, rna_path))
        if not ready:
            continue
        genome = ready[0][1]["genome"]
        if genome not in tss_cache:
            tss_cache[genome] = load_tss(GTF[genome])["protein_coding"]
        tss = tss_cache[genome]
        motif_cache = {}
        outdir = DB / ready[0][1]["dataset_folder"] / "rna_vs_atac"
        outdir.mkdir(parents=True, exist_ok=True)
        header = [
            f"RNA ({', '.join(sorted({rc['rna_series'] for rc, _, _ in ready}))}) vs ATAC ({ready[0][1]['study']}), made by scripts/compare_rna_atac.py.",
            "Each ATAC peak is assigned its nearest protein-coding TSS (mm10 ncbiRefSeq); RNA matched by gene symbol (GENCODE vM25 gene_name).",
            f"Significant = DESeq2 padj < {PADJ} testing |log2FC| > 0.5 in both assays; promoter = |distance to TSS| <= {PROMOTER_BP} bp.",
            "RNA and ATAC are matched conditions, not the same animals (GEO gives no animal IDs).",
        ]
        contrasts, summaries, gene_tables = [], [], []
        for rc, a, rna_path in ready:
            if (a["study"], a["batch_dir"], a["bindetect_dir"]) not in motif_cache:
                motif_cache[(a["study"], a["batch_dir"], a["bindetect_dir"])] = repressor_sites(a)
            rows, _ = pair_contrast(a, rna_path, tss, motif_cache[(a["study"], a["batch_dir"], a["bindetect_dir"])])
            genes = gene_level(rows)
            s = summarize(a["comparison_id"], rc["rna_comparison_id"], rows, genes, rna_path)
            s.update(control=rc["control"], treatment=rc["treatment"], age=a["age"])
            summaries.append(s)
            gene_tables.append(genes)
            write_tsv(outdir / f"{a['comparison_id']}_peak_gene_pairs.tsv", rows, list(rows[0]),
                      header + [f"Contrast: {rc['control']} -> {rc['treatment']}. One row per ATAC peak tested by DESeq2 or filtered (not_tested).",
                                "pair_class: concordant (opened+up or closed+down), discordant, DAR_only, DEG_only, neither."])
            write_tsv(outdir / f"{a['comparison_id']}_gene_level.tsv", genes, list(genes[0]),
                      header + [f"Contrast: {rc['control']} -> {rc['treatment']}. One row per RNA-tested gene with >= 1 tested ATAC peak assigned to it.",
                                "gene_atac_class: opened / closed (all its DARs one way), mixed, ns (peaks but no DAR)."])
            contrasts.append((a["comparison_id"], f"{short(rc['control'])} -> {short(rc['treatment'])}", rows, s))
            print(f"{a['comparison_id']}: " + ", ".join(f"{k}={s[k]}" for k in
                  ("atac_opened", "atac_closed", "rna_up", "rna_down", "rho_all", "rho_promoter", "DAR_DEG_pairs", "DAR_DEG_pct_concordant")))
        # cross matrix, gene level, promoter peaks
        cross, cross_rows = {}, []
        for ri, (_, _, rows_r, s_r) in enumerate(contrasts):
            rna_by_gene = {g["gene"]: num(g["rna_log2FC_shrunk"]) for g in gene_tables[ri]}
            for ai, (_, _, _, s_a) in enumerate(contrasts):
                atac_by_gene = {g["gene"]: num(g["promoter_atac_log2FC_shrunk_mean"]) for g in gene_tables[ai]}
                common = [g for g in rna_by_gene if g in atac_by_gene and atac_by_gene[g] is not None and rna_by_gene[g] is not None]
                r_, p_, n_ = rho([atac_by_gene[g] for g in common], [rna_by_gene[g] for g in common])
                cross[(ri, ai)] = r_
                cross_rows.append({"rna_comparison_id": s_r["rna_comparison_id"], "atac_comparison_id": s_a["atac_comparison_id"],
                                   "matched": "yes" if ri == ai else "no", "rho": fmt(r_), "p": fmt(p_), "n_genes": n_})
        fields = ["atac_comparison_id", "rna_comparison_id", "control", "treatment", "age"] + \
                 [k for k in summaries[0] if k not in ("atac_comparison_id", "rna_comparison_id", "control", "treatment", "age")]
        write_tsv(outdir / "rna_vs_atac_summary.tsv", summaries, fields,
                  header + ["One row per contrast. rho_* = Spearman of shrunk log2FCs over peak-gene pairs.",
                            "genes_<atac>_DAR_rna_<rna> = genes whose DARs are all <atac> that are RNA <rna> / all such genes; _bg = same among genes with peaks but no DAR; Fisher OR and p."])
        write_tsv(outdir / "rna_vs_atac_cross_matrix.tsv", cross_rows, list(cross_rows[0]),
                  header + ["Gene level: mean shrunk ATAC log2FC of the gene's promoter peaks vs the gene's shrunk RNA log2FC, every RNA x ATAC contrast pair."])
        plot(series, contrasts, cross, outdir / "rna_vs_atac_overview.png")
        quad = repressor_quadrants(contrasts)
        write_tsv(outdir / "rna_vs_atac_repressor_quadrants.tsv", quad, list(quad[0]),
                  header + ["DAR+DEG pairs split by direction: OU opened+up, OD opened+down, CU closed+up, CD closed+down.",
                            "Per ranked repressor (scripts/rank_repressor_cres.py; tier 1 = motif not shared with activators): pairs whose "
                            "CRE contains the motif (TOBIAS motif scan, presence not footprint). 'all DAR+DEG pairs' is the reference row.",
                            "OD_vs_OU_OR / _p: Fisher test, motif pairs vs pairs without that motif, of being OD rather than OU."])
        plot_repressors(contrasts, quad, outdir / "rna_vs_atac_repressor_motifs.png")
        print(f"written: {outdir}")


if __name__ == "__main__":
    main()
