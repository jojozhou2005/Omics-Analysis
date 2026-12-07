#!/usr/bin/env python3
"""Occupancy check (next step 1): public macrophage ChIP-seq (ChIP-Atlas mm10, q < 1e-5 'Oth.ALL.05' peak sets,
experiments whose cell type is Macrophages) for GR (Nr3c1), LXR (Nr1h3 + Nr1h2), NR4A1 and ATF3, overlapped with
our CREs.

  1. Scenario A by occupancy: among OPENED DARs, are CREs next to RNA-down genes (OD) more often bound by the factor in
     macrophage ChIP than CREs next to RNA-up genes (OU)? Fisher per contrast x factor.
  2. Shared OD CREs (Maf, Smad3, ...; GSE122768 + GSE220041 OD peaks): how many macrophage ChIP experiments bind each?
  3. GR in Sgsh KO: GR-ChIP-bound CREs -> are their genes' RNA changes related to the GR footprint residual
     (accessibility_adjusted)? Genes at GR-bound CREs with the lowest residual tertile vs highest (Mann-Whitney).

ChIP peaks are from other macrophage studies (BMDM, peritoneal, etc.; often with dexamethasone / agonist), so a
peak means 'this site can be bound by the factor in macrophages', not binding in our microglia.
Usage: python3 chipatlas_repressor_occupancy.py      (module load python3; needs refs/chipatlas_mm10/Oth.ALL.05.*.bed)
Outputs: deliverables/microglia_repressor_loss_CREs/summary_mouse/repressor_footprint_rna/chip_occupancy/
"""
import bisect
import glob
import re
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.stats import fisher_exact, mannwhitneyu  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import repressor_footprint_rna_scenarios as rs  # noqa: E402
from microglia_config import load_comparisons  # noqa: E402

CHIP = rs.ROOT / "refs/chipatlas_mm10"
OUT = rs.OUT / "chip_occupancy"
FACTORS = [("GR", ["Nr3c1"]), ("LXR", ["Nr1h3", "Nr1h2"]), ("NR4A1", ["Nr4a1"]), ("ATF3", ["Atf3"])]
MYELOID = re.compile(r"Name=[^;]*\(@ Macrophages\)")
HEADER = [
    "Public macrophage ChIP-seq (ChIP-Atlas mm10, Oth.ALL.05 = MACS2 q < 1e-5; experiments with cell type class Macrophages).",
    "A peak means the site can be bound by the factor in macrophages (other studies, often with ligand), not binding in our microglia.",
    "Made by scripts/chipatlas_repressor_occupancy.py",
]


def load_chip():
    idx, exps = {}, {}
    for factor, antigens in FACTORS:
        iv, ex = defaultdict(list), {}
        for a in antigens:
            with open(CHIP / f"Oth.ALL.05.{a}.AllCell.bed") as fh:
                next(fh)
                for line in fh:
                    if "Macrophages" not in line:
                        continue
                    f = line.split("\t", 4)
                    meta = unquote(f[3])
                    if not MYELOID.search(meta):
                        continue
                    srx = meta.split(";", 1)[0][3:]
                    title = re.search(r"Title=([^;]*)", meta)
                    ex[srx] = f"{a}: {title.group(1) if title else ''}"
                    iv[f[0]].append((int(f[1]), int(f[2]), srx))
        for c in iv:
            iv[c].sort()
        idx[factor] = (dict(iv), {c: [x[0] for x in v] for c, v in iv.items()}, max((e - s for v in iv.values() for s, e, _ in v), default=0))
        exps[factor] = ex
        print(f"{factor}: {len(ex)} macrophage experiments, {sum(len(v) for v in iv.values())} peaks", file=sys.stderr)
    return idx, exps


def bound_by(idx, factor, chrom, start, end):
    iv, starts, maxlen = idx[factor]
    if chrom not in iv:
        return set()
    lo = bisect.bisect_left(starts[chrom], start - maxlen)
    hi = bisect.bisect_right(starts[chrom], end)
    return {srx for s, e, srx in iv[chrom][lo:hi] if s < end and e > start}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rs.HEADER[:] = HEADER
    idx, exps = load_chip()
    rs.write_tsv(OUT / "macrophage_chip_experiments.tsv",
                 [{"factor": f, "srx": s, "description": d} for f, ex in exps.items() for s, d in sorted(ex.items())],
                 ["factor", "srx", "description"])
    cfgs = {c["comparison_id"]: c for c in load_comparisons(rs.CONFIG) if c["species"] == "mouse"}

    # 1. scenario A by occupancy
    tests, pair_cache = [], {}
    for cid in rs.ORDER:
        hits = glob.glob(str(rs.DB / "*" / "rna_vs_atac" / f"{cid}_peak_gene_pairs.tsv"))
        if cid not in cfgs or len(hits) != 1:
            continue
        pairs = rs.read_tsv(hits[0])
        pair_cache[cid] = pairs
        opened = [p for p in pairs if p["atac_class"] == "opened" and p["rna_class"] in ("up", "down")]
        for factor, _ in FACTORS:
            b = {p["peak_id"]: bool(bound_by(idx, factor, *rs.parse(p["peak_id"]))) for p in opened}
            od = [p for p in opened if p["rna_class"] == "down"]
            ou = [p for p in opened if p["rna_class"] == "up"]
            a, c = sum(b[p["peak_id"]] for p in od), sum(b[p["peak_id"]] for p in ou)
            t = {"contrast": cid, "label": f"{rs.LABELS[cid]} · {cfgs[cid]['age'].split(';')[0]}", "factor": factor,
                 "n_OD": len(od), "n_OD_bound": a, "n_OU": len(ou), "n_OU_bound": c,
                 "pct_OD_bound": f"{100 * a / len(od):.1f}" if od else "", "pct_OU_bound": f"{100 * c / len(ou):.1f}" if ou else ""}
            if od and ou:
                orr, p = fisher_exact([[a, len(od) - a], [c, len(ou) - c]])
                t.update(odds_ratio=f"{orr:.3g}", p=p)
            tests.append(t)
    for t, q in zip(tests, rs.bh([t.get("p") for t in tests])):
        t["fdr"] = "" if q is None else f"{q:.3g}"
        t["p"] = "" if t.get("p") is None else f"{t['p']:.3g}"
    rs.write_tsv(OUT / "scenario_A_occupancy_tests_mouse.tsv", tests,
                 ["contrast", "label", "factor", "n_OD", "n_OD_bound", "pct_OD_bound", "n_OU", "n_OU_bound", "pct_OU_bound", "odds_ratio", "p", "fdr"],
                 ["Opened DARs with nearest gene RNA down (OD) vs up (OU): fraction overlapping >= 1 macrophage ChIP peak; Fisher, BH over all rows."])

    # 2. shared OD CREs
    ref = rs.read_tsv(rs.DB / "summary_mouse/rna_vs_atac/shared_OD_heatmap.tsv")
    regions = {}
    for r in ref:
        if r["contrast"] in ("GSE122768_CD452_LPS_vs_nt_pooled", "GSE220041_sham_vs_tFCI_pooled") and r["atac_opened_DAR"] == "yes":
            for pk in r["atac_peak"].split(";"):
                regions.setdefault((r["gene"], pk), set()).add(r["contrast"].split("_")[0])
    shared = []
    for (gene, pk), studies in regions.items():
        row = {"gene": gene, "peak_id": pk, "od_in": ";".join(sorted(studies))}
        for factor, _ in FACTORS:
            s = bound_by(idx, factor, *rs.parse(pk))
            row[f"{factor}_n_exp"] = len(s)
            row[f"{factor}_of"] = len(exps[factor])
            row[f"{factor}_experiments"] = ";".join(sorted(s))
        shared.append(row)
    sf = ["gene", "peak_id", "od_in"] + [f"{f}_{k}" for f, _ in FACTORS for k in ("n_exp", "of", "experiments")]
    rs.write_tsv(OUT / "shared_OD_CRE_occupancy_mouse.tsv", shared, sf,
                 ["Shared OD CREs (GSE122768 LPS / GSE220041 stroke OD peaks of the 11 genes): number of macrophage ChIP experiments with a peak."])

    # 3. GR in Sgsh KO: residual tertiles at GR-ChIP-bound CREs vs RNA
    res = rs.read_tsv(rs.OUT / "accessibility_adjusted/peak_footprint_residuals_mouse.tsv")
    sg = [r for r in res if r["contrast"] == "GSE278447_SgshKO" and r["factor"] == "GR" and rs.num(r["rna_log2FC_shrunk"]) is not None]
    sg = [r for r in sg if bound_by(idx, "GR", *rs.parse(r["peak_id"]))]
    sg.sort(key=lambda r: float(r["fp_residual"]))
    k = len(sg) // 3
    low, high = sg[:k], sg[-k:]
    lo_r, hi_r = [float(r["rna_log2FC_shrunk"]) for r in low], [float(r["rna_log2FC_shrunk"]) for r in high]
    p = mannwhitneyu(lo_r, hi_r).pvalue if low and high else None
    gr_summary = {"n_GR_chip_CREs_with_GR_motif": len(sg), "median_rna_low_residual": rs.fmt(sorted(lo_r)[k // 2] if lo_r else None),
                  "median_rna_high_residual": rs.fmt(sorted(hi_r)[k // 2] if hi_r else None), "mwu_p": rs.fmt(p),
                  "n_low_rna_down": sum(r["rna_class"] == "down" for r in low), "n_high_rna_down": sum(r["rna_class"] == "down" for r in high),
                  "n_low_rna_up": sum(r["rna_class"] == "up" for r in low), "n_high_rna_up": sum(r["rna_class"] == "up" for r in high)}
    rs.write_tsv(OUT / "sgsh_GR_chip_residual_vs_rna.tsv", [gr_summary], list(gr_summary),
                 ["Sgsh KO: CREs with a GR motif AND a macrophage GR ChIP peak, split into tertiles of the accessibility-adjusted GR footprint residual;",
                  "RNA shrunk log2FC of the nearest gene, lowest vs highest tertile (Mann-Whitney)."])
    rs.write_tsv(OUT / "sgsh_GR_chip_CREs_mouse.tsv", sg, list(sg[0].keys()) if sg else ["contrast"])
    plot(tests, shared, sg, k)
    print(f"wrote {OUT}", file=sys.stderr)


def plot(tests, shared, sg, k):
    fig = plt.figure(figsize=(17, 6.2), facecolor=rs.SURFACE)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.5, 1.1, 0.8], wspace=0.35)
    # panel 1: OD vs OU bound fraction per contrast, per factor
    ax = fig.add_subplot(gs[0])
    ax.set_facecolor(rs.SURFACE)
    keep = ["GSE122768_CD452_LPS_vs_nt_pooled", "GSE201815_LPS", "GSE201815_MIA_LPS", "GSE208346_14month_LPS",
            "GSE220041_sham_vs_tFCI_pooled", "GSE231401_IRF8KO", "GSE266421_IRF8KO"]
    facs = [f for f, _ in FACTORS]
    w = 0.38
    for i, cid in enumerate(keep):
        for j, f in enumerate(facs):
            t = next((x for x in tests if x["contrast"] == cid and x["factor"] == f), None)
            if not t or not t["pct_OD_bound"] or not t["pct_OU_bound"]:
                continue
            x = j * (len(keep) + 1.5) + i
            ax.plot([x, x], [float(t["pct_OU_bound"]), float(t["pct_OD_bound"])], color=rs.GRID, lw=1.5, zorder=1)
            ax.scatter([x], [float(t["pct_OU_bound"])], s=26, c=rs.BLUE, zorder=2, edgecolors=rs.SURFACE, lw=0.6)
            ax.scatter([x], [float(t["pct_OD_bound"])], s=26, c=rs.ORANGE, zorder=3, edgecolors=rs.SURFACE, lw=0.6)
            if t.get("fdr") and float(t["fdr"]) < 0.05:
                ax.text(x, max(float(t["pct_OU_bound"]), float(t["pct_OD_bound"])) + 2, "*", ha="center", fontsize=11, color=rs.INK)
    ax.set_xticks([j * (len(keep) + 1.5) + (len(keep) - 1) / 2 for j in range(len(facs))])
    ax.set_xticklabels(facs, fontsize=9.5, color=rs.INK)
    ax.set_ylabel("% opened CREs with macrophage ChIP peak", fontsize=9, color=rs.INK2)
    ax.set_title("A by occupancy: OD (orange) vs OU (blue) opened CREs\npairs: LPS 12 h, 18 h, 18 h MIA, 2 h 14 mo,\nstroke, IRF8 KO ×2 · * FDR < 0.05", fontsize=9.5, color=rs.INK, loc="left")
    rs.style(ax)
    # panel 2: shared OD CREs
    ax = fig.add_subplot(gs[1])
    ax.set_facecolor(rs.SURFACE)
    genes = list(dict.fromkeys(r["gene"] for r in shared))
    rows = []
    for g in genes:
        rr = [r for r in shared if r["gene"] == g]
        rows.append((g, [max(r[f"{f}_n_exp"] for r in rr) for f in facs], [rr[0][f"{f}_of"] for f in facs]))
    for i, (g, ns, ofs) in enumerate(rows):
        for j, (n, of) in enumerate(zip(ns, ofs)):
            frac = n / of if of else 0
            ax.scatter(j, i, s=30 + 500 * frac, c=rs.ORANGE if n else rs.GRID, edgecolors=rs.SURFACE, lw=0.6)
            if n:
                ax.text(j + 0.28, i, f"{n}/{of}", fontsize=7, color=rs.INK2, va="center")
    ax.set_xticks(range(len(facs)))
    ax.set_xticklabels(facs, fontsize=9, color=rs.INK)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=9, style="italic", color=rs.INK)
    ax.set_xlim(-0.6, len(facs) - 0.1)
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_title("Shared OD CREs: macrophage ChIP experiments\nwith a peak (n bound / n experiments)", fontsize=9.5, color=rs.INK, loc="left")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    # panel 3: Sgsh GR
    ax = fig.add_subplot(gs[2])
    ax.set_facecolor(rs.SURFACE)
    low = [float(r["rna_log2FC_shrunk"]) for r in sg[:k]]
    high = [float(r["rna_log2FC_shrunk"]) for r in sg[-k:]]
    bp = ax.boxplot([low, high], widths=0.5, showfliers=False, patch_artist=True, medianprops={"color": rs.INK})
    for patch, col in zip(bp["boxes"], (rs.BLUE, rs.ORANGE)):
        patch.set_facecolor(col)
        patch.set_alpha(0.55)
        patch.set_edgecolor(rs.SURFACE)
    ax.axhline(0, color=rs.GRID, lw=0.8)
    p = mannwhitneyu(low, high).pvalue if low and high else float("nan")
    ax.set_xticks([1, 2])
    ax.set_xticklabels([f"GR footprint\nlowest third\n(n={len(low)})", f"highest third\n(n={len(high)})"], fontsize=8.5, color=rs.INK)
    ax.set_ylabel("Sgsh KO RNA log2FC of nearest gene", fontsize=9, color=rs.INK2)
    ax.set_title(f"Sgsh KO, CREs bound by GR in macrophages\nMann-Whitney P = {p:.2g}", fontsize=9.5, color=rs.INK, loc="left")
    rs.style(ax)
    fig.suptitle("Public macrophage ChIP-seq (ChIP-Atlas) at our CREs", fontsize=12, color=rs.INK, x=0.06, ha="left", y=1.03)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"chip_occupancy.{ext}", dpi=200, bbox_inches="tight", facecolor=rs.SURFACE)
    plt.close(fig)


if __name__ == "__main__":
    main()
