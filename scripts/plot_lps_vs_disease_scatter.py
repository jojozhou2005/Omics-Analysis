#!/usr/bin/env python3
"""Publication figure: accessibility change of the tier1 LPS marker CREs in acute LPS vs mouse disease models.

Panels A-E (one per mouse disease comparison, DISEASE_ORDER first, then the mean over them): each point is
one CRE; x = log2FC in the disease comparison (its own DESeq2, disease vs that study's control), y = mean
log2FC over the 5 acute LPS comparisons. Blue = tier1 LPS-opened, orange = tier1 LPS-closed (solid =
padj < 0.05 in the disease comparison, pale = not significant), grey = LPS-stable background matched on GC,
promoter and accessibility. Box plots on the top (x) and right (y) margins summarise each group. CREs with no
tested peak in the disease study (not_detected) have no x value and are not drawn; panel F counts them.
Panel F: what happened to the 211 tier1 LPS-opened CREs in each disease comparison.

Outputs: summary_mouse/inflammation_markers/disease_mapping/plots/
           figure_lps_vs_disease_mouse.{pdf,png}       the multi-panel figure (7.2 in wide, vector PDF)
           figure_lps_vs_disease_caption_mouse.txt     caption with the conclusion and every number shown
           panel_<n>_<comparison>_mouse.{pdf,png}      each scatter panel on its own
Usage: plot_lps_vs_disease_scatter.py <comparisons.tsv>
Needs matplotlib (module load python3/3.10.5).
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from map_markers_to_disease import MAPDIR, PADJ, lookup, peak_index, read_commented  # noqa: E402
from build_inflammation_marker_cres import OUTDIR  # noqa: E402
from microglia_config import load_comparisons  # noqa: E402

# Methoxy-X04 (amyloid dye) 5xFAD first, as requested; the rest follow in config order.
DISEASE_ORDER = ["GSE266421_5xFAD"]
SHORT = {"GSE266421_5xFAD": "5xFAD X04+", "GSE296025_5xFAD_CD11cneg": "5xFAD CD11c−",
         "GSE296025_5xFAD_CD11cpos": "5xFAD CD11c+", "GSE278447_SgshKO": "Sgsh KO"}
INK, INK2, MUTED, GRID, WHITE = "#1a1a1a", "#52514e", "#8a8984", "#d9d8d3", "#ffffff"
BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#a3a29c"  # categorical slots 1-2 of the reference palette
GROUPS = [("up", "Opened by LPS", BLUE), ("down", "Closed by LPS", ORANGE), ("bg", "LPS-stable", GREY)]
PALE = 0.3
LABEL_GENES = 3
plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 7, "axes.linewidth": 0.6, "axes.edgecolor": INK2,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42,
    "savefig.facecolor": WHITE, "figure.facecolor": WHITE,
})


def disease_values(comp, cres):
    """{cre: (log2FC, significant)} for the CREs with a tested peak in this comparison."""
    index = peak_index(comp)
    out = {}
    for r in cres:
        res = lookup(index, r["chr"], int(r["start"]), int(r["end"]))
        if res is not None:
            out[r["cre"]] = (res["log2FC"], res["padj"] < PADJ)
    return out


def collect(cres, values):
    rows, missing = [], {g[0]: 0 for g in GROUPS}
    for r in cres:
        group = r["direction"] or "bg"
        if r["cre"] not in values:
            missing[group] += 1
            continue
        x, sig = values[r["cre"]]
        rows.append({"group": group, "x": x, "y": float(r["mean_log2FC"]), "sig": sig,
                     "gene": r.get("nearest_protein_coding_gene", "")})
    return rows, missing


def counts(rows, missing, group):
    sub = [r for r in rows if r["group"] == group]
    sign = 1 if group == "up" else -1
    same = [r for r in sub if sign * r["x"] > 0]
    other = [r for r in sub if sign * r["x"] <= 0]
    return {"total": len(sub) + missing[group], "same_sig": sum(r["sig"] for r in same),
            "same_ns": sum(not r["sig"] for r in same), "opp_sig": sum(r["sig"] for r in other),
            "opp_ns": sum(not r["sig"] for r in other), "missing": missing[group]}


def label_genes(ax, rows, n):
    """Label exactly the top n significant LPS-opened CREs, ranked by disease log2FC x LPS log2FC.

    Labels sit in a fixed column in the empty upper-left corner of the panel (rank 1 at the top), each with a
    leader line to its point, so no label can overlap another or be dropped for lack of space.
    """
    top = sorted((r for r in rows if r["group"] == "up" and r["sig"] and r["gene"]), key=lambda r: -(r["x"] * r["y"]))[:n]
    for k, r in enumerate(top):
        ax.annotate(f"{k + 1}  {r['gene']}", (r["x"], r["y"]), xytext=(0.04, 0.95 - 0.085 * k), textcoords="axes fraction",
                    ha="left", va="center", fontsize=6.5, style="italic", color=INK,
                    bbox={"boxstyle": "square,pad=0.15", "fc": WHITE, "ec": "none", "alpha": 0.9},
                    arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.4, "shrinkA": 0, "shrinkB": 2,
                                "connectionstyle": "arc3,rad=0"},
                    zorder=5)


def panel(fig, spec, rows, missing, letter, title, xlim, ylim, show_ylabel, show_group_names, genes=LABEL_GENES):
    sub = spec.subgridspec(2, 2, width_ratios=(4.2, 1), height_ratios=(1.15, 4), wspace=0.04, hspace=0.05)
    ax = fig.add_subplot(sub[1, 0])
    top = fig.add_subplot(sub[0, 0], sharex=ax)
    right = fig.add_subplot(sub[1, 1], sharey=ax)

    ax.axhline(0, color=GRID, lw=0.6, zorder=0)
    ax.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    bg = [r for r in rows if r["group"] == "bg"]
    ax.scatter([r["x"] for r in bg], [r["y"] for r in bg], s=1.5, color=GREY, alpha=0.35, linewidths=0, zorder=1,
               rasterized=True)
    for group, colour in (("down", ORANGE), ("up", BLUE)):
        for sig in (False, True):
            pts = [r for r in rows if r["group"] == group and r["sig"] == sig]
            ax.scatter([r["x"] for r in pts], [r["y"] for r in pts], s=7, color=colour, alpha=1 if sig else PALE,
                       edgecolors=WHITE if sig else "none", linewidths=0.3, zorder=3 if sig else 2)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xticks([t for t in (-4, -2, 0, 2, 4) if xlim[0] <= t <= xlim[1]])
    ax.set_yticks([-1, 0, 1, 2])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Disease vs control, log$_2$FC")
    if show_ylabel:
        ax.set_ylabel("Acute LPS vs control, log$_2$FC\n(mean of 5 comparisons)")
    else:
        ax.tick_params(labelleft=False)
    label_genes(ax, rows, genes)

    data_x = [[r["x"] for r in rows if r["group"] == g[0]] for g in GROUPS]
    data_y = [[r["y"] for r in rows if r["group"] == g[0]] for g in GROUPS]
    box = {"patch_artist": True, "showfliers": False, "medianprops": {"color": INK, "lw": 0.9},
           "whiskerprops": {"color": INK2, "lw": 0.6}, "capprops": {"color": INK2, "lw": 0.6}}
    bt = top.boxplot(data_x, positions=[3, 2, 1], vert=False, widths=0.62, **box)
    br = right.boxplot(data_y, positions=[1, 1, 1], vert=True, widths=0.55, **box)
    for b in (bt, br):
        for patch, (_, _, colour) in zip(b["boxes"], GROUPS):
            patch.set(facecolor=colour, alpha=0.55, edgecolor=colour, lw=0.6)
    top.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    top.set_ylim(0.4, 3.6)
    right.set_xlim(0.45, 1.55)
    top.set_yticks([3, 2, 1])
    top.set_yticklabels([g[1] for g in GROUPS] if show_group_names else [], fontsize=6)
    for t, (_, _, colour) in zip(top.get_yticklabels(), GROUPS):
        t.set_color(colour if colour != GREY else INK2)
    top.tick_params(axis="y", length=0, pad=2)
    top.tick_params(axis="x", labelbottom=False, length=0)
    right.tick_params(labelleft=False, labelbottom=False, length=0)
    right.set_xticks([])
    for axis in (top, right):
        for s in axis.spines.values():
            s.set_visible(False)

    top.set_title(title, loc="left", fontsize=7, color=INK, pad=3)
    if letter:
        pos = top.get_position()
        fig.text(pos.x0 - (0.085 if show_group_names else 0.03), pos.y1 + 0.035, letter, fontsize=9,
                 fontweight="bold", va="bottom")
    return ax


def summary_panel(ax, entries, letter, letter_x):
    """Stacked bars: fate of the 211 LPS-opened CREs per disease comparison."""
    cats = [("same_sig", "Open, padj < 0.05", BLUE, 1), ("same_ns", "Open, n.s.", BLUE, PALE),
            ("opp", "Closed, n.s.", INK2, 0.45), ("missing", "No peak", GREY, 0.25)]
    names = [e[0] for e in entries]
    for i, (_, c) in enumerate(entries):
        c = dict(c, opp=c["opp_sig"] + c["opp_ns"])
        left = 0
        for key, _, colour, alpha in cats:
            v = c[key]
            ax.barh(i, v, left=left, height=0.62, color=colour, alpha=alpha, edgecolor=WHITE, lw=0.6)
            if v >= 12:
                ax.text(left + v / 2, i, str(v), ha="center", va="center", fontsize=6,
                        color=WHITE if key == "same_sig" else INK)
            left += v
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlim(0, entries[0][1]["total"])
    ax.set_xlabel(f"Tier1 LPS-opened CREs (n = {entries[0][1]['total']})")
    ax.tick_params(axis="y", length=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.legend(handles=[Patch(facecolor=c, alpha=a, label=l, edgecolor="none") for _, l, c, a in cats],
              loc="lower left", bbox_to_anchor=(-0.55, 1.01), ncol=2, frameon=False, fontsize=6,
              handlelength=1.2, columnspacing=0.8, borderaxespad=0)
    ax.set_title(f"Fate of the {entries[0][1]['total']} LPS-opened CREs", loc="left", fontsize=7, color=INK,
                 pad=30, x=-0.55)
    pos = ax.get_position()
    ax.figure.text(letter_x, pos.y1 + 0.075, letter, fontsize=9, fontweight="bold", va="bottom")


def main():
    config = Path(sys.argv[1])
    diseases = [c for c in load_comparisons(config)
                if c["species"] == "mouse" and c["category"] == "disease" and c["cre_level"] == "yes"]
    diseases.sort(key=lambda c: (DISEASE_ORDER.index(c["comparison_id"]) if c["comparison_id"] in DISEASE_ORDER
                                 else len(DISEASE_ORDER)))
    markers = read_commented(OUTDIR / "lps_tier1_CREs_mouse.tsv")
    background = read_commented(OUTDIR / "lps_background_CREs_mouse.tsv")
    for r in background:
        r["tier"], r["direction"] = "", ""
    cres = markers + background
    outdir = MAPDIR / "plots"
    outdir.mkdir(parents=True, exist_ok=True)
    for old in list(outdir.glob("*_scatter_mouse.*")):  # superseded single-plot versions of this script
        old.unlink()

    sets, per_comp = [], {}
    for comp in diseases:
        cid = comp["comparison_id"]
        per_comp[cid] = disease_values(comp, cres)
        sets.append((cid, f"{SHORT.get(cid, cid)} ({comp['age'].split(' (')[0]})", per_comp[cid]))
    mean_values = {}
    for r in cres:
        vals = [per_comp[c][r["cre"]] for c in per_comp if r["cre"] in per_comp[c]]
        if vals:
            mean_values[r["cre"]] = (sum(v[0] for v in vals) / len(vals), any(v[1] for v in vals))
    sets.append(("mean_disease", f"Mean of {len(diseases)} models", mean_values))

    collected = []
    for cid, name, values in sets:
        rows, missing = collect(cres, values)
        up = counts(rows, missing, "up")
        bgx = [r["x"] for r in rows if r["group"] == "bg"]
        upx = [r["x"] for r in rows if r["group"] == "up"]
        p = mannwhitneyu(upx, bgx, alternative="greater").pvalue
        collected.append((cid, name, rows, missing, up, p))
    xs = [r["x"] for c in collected for r in c[2] if r["group"] != "bg"]
    xs += sorted(r["x"] for c in collected for r in c[2] if r["group"] == "bg")[5:-5]
    xlim = (min(xs) - 0.4, max(xs) + 0.4)
    ys = [r["y"] for c in collected for r in c[2]]
    ylim = (min(ys) - 0.15, max(ys) + 0.6)  # headroom above the opened cluster for gene labels

    def title(name, up, p, mean=False):
        where = " in \u22651 model" if mean else ""
        return f"{name}\n{up['same_sig']}/{up['total']} open, padj < 0.05{where}\nvs background: MWU P = {p:.0e}"

    # multi-panel figure: A-E scatter panels, F summary
    fig = plt.figure(figsize=(7.2, 6.8))
    gs = fig.add_gridspec(2, 3, width_ratios=(1, 1, 1.08), left=0.12, right=0.985, top=0.88, bottom=0.07,
                          wspace=0.2, hspace=0.5)
    letters = "ABCDE"
    for i, (cid, name, rows, missing, up, p) in enumerate(collected):
        panel(fig, gs[i // 3, i % 3], rows, missing, letters[i], title(name, up, p, cid == "mean_disease"),
              xlim, ylim, show_ylabel=(i % 3 == 0), show_group_names=(i % 3 == 0))
    sp = gs[1, 2].subgridspec(2, 2, height_ratios=(1.15, 4), width_ratios=(0.5, 1), hspace=0.05, wspace=0)
    ax_f = fig.add_subplot(sp[1, 1])
    summary_panel(ax_f, [(c[1].replace(" (", "\n("), c[4]) for c in collected], "F",
                  gs[1, 2].get_position(fig).x0 - 0.03)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=4, color=BLUE, label="Opened by LPS, padj < 0.05 in disease"),
                        Line2D([], [], marker="o", ls="", ms=4, color=BLUE, alpha=PALE, label="Opened by LPS, n.s. in disease"),
                        Line2D([], [], marker="o", ls="", ms=4, color=ORANGE, label="Closed by LPS, padj < 0.05 in disease"),
                        Line2D([], [], marker="o", ls="", ms=4, color=ORANGE, alpha=PALE, label="Closed by LPS, n.s. in disease"),
                        Line2D([], [], marker="o", ls="", ms=3, color=GREY, label="LPS-stable background (matched)")],
               loc="upper left", bbox_to_anchor=(0.1, 0.998), ncol=3, frameon=False, fontsize=6, handletextpad=0.3,
               columnspacing=1.5)
    for ext in ("pdf", "png"):
        fig.savefig(outdir / f"figure_lps_vs_disease_mouse.{ext}", dpi=300)
    plt.close(fig)

    # each scatter panel on its own
    for i, (cid, name, rows, missing, up, p) in enumerate(collected, 1):
        f = plt.figure(figsize=(3.4, 3.2))
        g = f.add_gridspec(1, 1, left=0.26, right=0.97, top=0.86, bottom=0.14)
        panel(f, g[0], rows, missing, "", title(name, up, p, cid == "mean_disease"), xlim, ylim, True, True, genes=6)
        for ext in ("pdf", "png"):
            f.savefig(outdir / f"panel_{i}_{cid}_mouse.{ext}", dpi=300)
        plt.close(f)

    # caption with every number shown
    lines = [
        "Figure. Microglial CREs opened by acute LPS are strongly reopened in disease-associated (CD11c+) "
        "microglia and shift weakly, without reaching per-CRE significance, in other disease states.",
        "",
        "(A-E) Each point is one cis-regulatory element (CRE). y: accessibility change after acute LPS "
        "(DESeq2 log2 fold change, mean of 5 comparisons: GSE201815 LPS and MIA_LPS, 8-10 wk, 18 h; GSE208346 "
        "3, 14 and 24 mo, 2 h). x: accessibility change in the disease model vs that study's own control. "
        f"Blue: {collected[0][4]['total']} tier1 CREs opened by LPS; orange: tier1 CREs closed by LPS "
        "(both defined from LPS data only). Solid: DESeq2 padj < 0.05 (tested against |log2FC| > 0.5) in the "
        "disease comparison; pale: not significant. Grey: LPS-stable background CREs matched on GC content, "
        "promoter overlap and accessibility. Box plots: distribution of each group along the adjacent axis "
        "(box = interquartile range, line = median, whiskers = 1.5 x IQR). CREs with no tested peak in the "
        "disease study are not drawn (see F). Labelled CREs: the top 3 significant LPS-opened CREs ranked by "
        "disease log2FC x LPS log2FC (1 = highest), named by nearest protein-coding gene. MWU P: one-sided Mann-Whitney test, LPS-opened CREs vs background, on the x axis.",
        "(E) x = mean log2FC over the disease models in which the CRE was tested; solid = padj < 0.05 in >= 1 model.",
        "(F) Fate of the LPS-opened CREs in each disease model.",
        "",
        "Numbers shown:",
    ]
    for cid, name, rows, missing, up, p in collected:
        lines.append(f"  {name} [{cid}]: open padj<0.05 {up['same_sig']}, open n.s. {up['same_ns']}, "
                     f"closed {up['opp_sig'] + up['opp_ns']} ({up['opp_sig']} significant), no peak {up['missing']}; "
                     f"MWU P = {p:.1e}")
    lines += ["", "QC exclusions (config/microglia_sample_exclusions.tsv): samples failing QC were removed where >= 2 replicates "
              "remained: 5xFAD X04+ is 2 vs 2 (SRR28875806, SRR28875807 removed), 5xFAD CD11c- is 2 vs 3 (SRR33388155 removed). "
              "Removing them weakened the X04+ and CD11c- shifts (X04+ MWU P 6e-17 -> 3e-2), so part of the earlier shift came "
              "from the failed libraries.",
              "Caveats for the text: X04+ and CD11c- have < 20 DARs genome-wide (direction-only evidence); X04+ at 2 vs 2 tests "
              "fewer CREs (DESeq2 independent filtering); GSE278447 Sgsh KO is 2 vs 2 at ~11M reads; "
              "GSE201815 (2 of the 5 LPS comparisons) has low FRiP (~0.10) but is kept whole (no group has 2 passing replicates; "
              "see robustness_without_GSE201815/). See qc/qc_comparisons_mouse.tsv."]
    (outdir / "figure_lps_vs_disease_caption_mouse.txt").write_text("\n".join(lines) + "\n")
    for cid, name, rows, missing, up, p in collected:
        print(f"{name}: {up}  MWU P={p:.1e}")


if __name__ == "__main__":
    main()
