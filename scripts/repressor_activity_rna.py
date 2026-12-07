#!/usr/bin/env python3
"""Next step 3: repressor expression and target-gene activity scores in every mouse RNA contrast.

Activity score = mean DESeq2 shrunk log2FC of a factor's target genes that were tested; P = Mann-Whitney vs all other
tested genes. Target sets are CURATED short lists of commonly reported direct targets (not an MSigDB set):
  GR  (glucocorticoid-induced in macrophages/microglia): Tsc22d3 (GILZ), Fkbp5, Per1, Sgk1, Dusp1, Zbtb16, Klf9, Errfi1,
      Ddit4, Pdk4, Klf15, Mt2, Glul, Cebpd, Sesn1, Fam107a, Il1r2, Cd163, Mertk, Adora3, Map3k6
  LXR (sterol / LXR agonist-induced): Abca1, Abcg1, Mylip, Srebf1, Scd1, Scd2, Lpcat3, Apoe, Arl4c, Pltp, Fasn
Usage: python3 repressor_activity_rna.py     (module load python3)
Outputs: deliverables/microglia_repressor_loss_CREs/summary_mouse/repressor_footprint_rna/rna_activity/
"""
import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import repressor_footprint_rna_scenarios as rs  # noqa: E402

OUT = rs.OUT / "rna_activity"
TARGETS = {
    "GR targets": ["Tsc22d3", "Fkbp5", "Per1", "Sgk1", "Dusp1", "Zbtb16", "Klf9", "Errfi1", "Ddit4", "Pdk4", "Klf15", "Mt2",
                   "Glul", "Cebpd", "Sesn1", "Fam107a", "Il1r2", "Cd163", "Mertk", "Adora3", "Map3k6"],
    "LXR targets": ["Abca1", "Abcg1", "Mylip", "Srebf1", "Scd1", "Scd2", "Lpcat3", "Apoe", "Arl4c", "Pltp", "Fasn"],
}
REPRESSORS = ["Nr3c1", "Nr4a1", "Nr4a2", "Nr4a3", "Nr1h3", "Nr1h2", "Gfi1", "Nfil3", "Bach1", "Bach2", "Klf2", "Klf4", "Nfkb2", "Atf3"]
# RNA contrast -> label (RNA comparison ids from config/microglia_rnaseq_comparisons.tsv)
RNA = [("GSE122766_CD452_LPS", "LPS 12 h (GSE122768)"), ("GSE201813_CON_LPS", "LPS 18 h (GSE201815)"),
       ("GSE201813_MIA_LPS", "LPS 18 h, MIA (GSE201815)"), ("GSE208386_LPS_3mo", "LPS 2 h, 3 mo (GSE208346)"),
       ("GSE208386_LPS_14mo", "LPS 2 h, 14 mo (GSE208346)"), ("GSE208386_LPS_24mo", "LPS 2 h, 24 mo (GSE208346)"),
       ("GSE220042_sham_vs_tFCI_pooled", "Stroke 3 d (GSE220041)"), ("GSE220042_tFCI_WT_vs_miKO", "HDAC3 KO after stroke"),
       ("GSE278449_SgshKO_4mo", "Sgsh KO, 4 mo (GSE278447)"), ("GSE231403_5xFAD_9m", "5xFAD, 9 mo (GSE231403)"),
       ("GSE231403_IRF8KO_3m", "IRF8 KO 3 mo (GSE231401)"), ("GSE266422_IRF8KO_P9P14", "IRF8 KO P9/P14 (GSE266421)"),
       ("GSE227606_Ercc1_6wk", "Ercc1 KO 6 wk (GSE227605)"), ("GSE227606_Ercc1_12wk", "Ercc1 KO 12 wk (GSE227605)")]


def load(rid):
    hits = glob.glob(str(rs.DB / "*" / "rna_expression" / rid / "gene_differential_expression.tsv"))
    if len(hits) != 1:
        return None
    rows = rs.read_tsv(hits[0])
    key = "gene_name" if "gene_name" in rows[0] else next(c for c in rows[0] if "name" in c.lower())
    out = {}
    for r in rows:
        v = rs.num(r.get("log2FC_shrunk"))
        if v is not None and r["padj"] not in ("", "NA"):
            out[r[key]] = (v, float(r["padj"]), float(r["log2FC"]))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rs.HEADER[:] = ["Repressor expression and curated target-gene activity scores (mean shrunk log2FC; Mann-Whitney vs all other tested genes).",
                    "GR / LXR target lists are curated, see scripts/repressor_activity_rna.py. Made by scripts/repressor_activity_rna.py"]
    data = [(rid, lab, load(rid)) for rid, lab in RNA]
    missing = [rid for rid, _, d in data if d is None]
    if missing:
        print("missing RNA tables:", missing, file=sys.stderr)
    data = [x for x in data if x[2] is not None]
    scores, expr = [], []
    for rid, lab, d in data:
        for name, genes in TARGETS.items():
            vals = [d[g][0] for g in genes if g in d]
            rest = [v[0] for g, v in d.items() if g not in genes]
            p = mannwhitneyu(vals, rest).pvalue if vals else None
            scores.append({"rna_contrast": rid, "label": lab, "set": name, "n_genes": len(vals),
                           "mean_log2FC_shrunk": rs.fmt(sum(vals) / len(vals) if vals else None), "mwu_p": rs.fmt(p),
                           "n_down_sig": sum(1 for g in genes if g in d and d[g][1] < 0.05 and d[g][2] < 0),
                           "n_up_sig": sum(1 for g in genes if g in d and d[g][1] < 0.05 and d[g][2] > 0)})
        for g in REPRESSORS + [g for gs in TARGETS.values() for g in gs]:
            if g in d:
                expr.append({"rna_contrast": rid, "label": lab, "gene": g, "log2FC_shrunk": f"{d[g][0]:.3f}",
                             "log2FC": f"{d[g][2]:.3f}", "padj": f"{d[g][1]:.3g}"})
    rs.write_tsv(OUT / "target_activity_scores_mouse.tsv", scores, list(scores[0]))
    rs.write_tsv(OUT / "repressor_and_target_expression_mouse.tsv", expr, list(expr[0]))
    plot(data, scores)
    print(f"wrote {OUT}", file=sys.stderr)


def plot(data, scores):
    rows = [("expr", g) for g in REPRESSORS] + [("score", s) for s in TARGETS]
    fig, ax = plt.subplots(figsize=(13, 9), facecolor=rs.SURFACE)
    ax.set_facecolor(rs.SURFACE)
    norm = TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2)
    for i, (rid, lab, d) in enumerate(data):
        for j, (kind, name) in enumerate(rows):
            if kind == "expr":
                if name not in d:
                    ax.add_patch(plt.Rectangle((i - .45, j - .45), .9, .9, color="#f7f6f3", lw=0))
                    continue
                v, q, raw = d[name]
                sig = q < 0.05
            else:
                s = next(x for x in scores if x["rna_contrast"] == rid and x["set"] == name)
                v = float(s["mean_log2FC_shrunk"]) * 3      # scaled x3 so set means are visible on the same colour scale
                sig = s["mwu_p"] and float(s["mwu_p"]) < 0.05
            ax.add_patch(plt.Rectangle((i - .45, j + (0.6 if kind == "score" else 0) - .45), .9, .9,
                                       color=rs.DIVERGING(norm(max(-2, min(2, v)))), lw=0))
            if sig:
                ax.plot(i, j + (0.6 if kind == "score" else 0), marker="o", color=rs.INK, ms=3.5)
    ax.set_xlim(-.6, len(data) - .4)
    ax.set_ylim(len(rows) + 0.2, -.6)
    ax.set_xticks(range(len(data)))
    ax.set_xticklabels([lab for _, lab, _ in data], rotation=55, ha="right", fontsize=8.5, color=rs.INK2)
    ax.set_yticks([j + (0.6 if k == "score" else 0) for j, (k, _) in enumerate(rows)])
    ax.set_yticklabels([n if k == "expr" else f"{n} (mean ×3)" for k, n in rows], fontsize=9, color=rs.INK)
    for t, (k, n) in zip(ax.get_yticklabels(), rows):
        t.set_style("italic" if k == "expr" else "normal")
        t.set_weight("normal" if k == "expr" else "bold")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=rs.DIVERGING)
    cb = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label("RNA shrunk log2FC (treatment vs control)", fontsize=8.5, color=rs.INK2)
    cb.outline.set_visible(False)
    ax.set_title("Repressor expression (rows 1-14) and target-gene activity (bottom) · dot = padj < 0.05 / set P < 0.05 · grey = not tested",
                 fontsize=10, color=rs.INK, loc="left")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"repressor_activity_rna.{ext}", dpi=200, bbox_inches="tight", facecolor=rs.SURFACE)
    plt.close(fig)


if __name__ == "__main__":
    main()
