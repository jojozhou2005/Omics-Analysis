#!/usr/bin/env python3
"""Test the two repressor scenarios (deck slide 3) with TOBIAS footprints + matched RNA-seq, mouse only.

  Scenario A  CRE opens (ATAC), nearest gene goes down (RNA), repressor footprint appears/increases
              -> repressor acting at newly opened sites.
              Test: among OPENED CREs with a bound motif site, is "footprint increased" more frequent at OD
              (gene down) than at OU (gene up) CREs? Both sides opened, so accessibility gain alone cannot
              explain a difference.
  Scenario B  repressor footprint disappears at a CRE whose accessibility does NOT fall, nearest gene up
              -> repressor loss / derepression.
              Test: among CREs with a bound motif site and ATAC shrunk log2FC >= 0 and not a closed DAR,
              is "footprint decreased" more frequent next to RNA-up genes than next to other tested genes?

Footprints: TOBIAS BINDetect overview per motif (site footprint score, bound call per condition, site log2FC).
  Peak footprint direction (same rule as build_repressor_cre_table.py): increased = >=1 site gained binding
  (bound only in treatment) and none lost; decreased = >=1 site lost binding and none gained; mixed = both;
  retained = bound in both only. fp_delta = mean site log2FC (treatment vs control) over sites bound in >=1 group.
  Pooled contrasts without their own BINDetect run are composed from the existing pairwise runs:
    GSE122768_CD452_LPS_vs_nt_pooled = 9 runs CD452 LPS_i vs nt_j; site log2FC = mean over runs; a sample is
      bound if bound in the majority of its runs; a group is bound if >= half of its samples are bound.
    GSE220041_sham_vs_tFCI_pooled = WT tFCI vs WT sham + miKO tFCI vs miKO sham (sham genotype labels are
      swapped in GEO, which does not matter once genotypes are pooled); same averaging rule.
ATAC / RNA / nearest gene: rna_vs_atac/<contrast>_peak_gene_pairs.tsv from compare_rna_atac.py
  (DAR / DEG = DESeq2 padj < 0.05 testing |log2FC| > 0.5; nearest protein-coding TSS, mm10 ncbiRefSeq).

Usage: python3 repressor_footprint_rna_scenarios.py      (module load python3; after compare_rna_atac.py)
Outputs: deliverables/microglia_repressor_loss_CREs/summary_mouse/repressor_footprint_rna/
"""
import csv
import glob
import math
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.stats import fisher_exact, mannwhitneyu  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import load_comparisons  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "deliverables/microglia_repressor_loss_CREs"
BATCH = ROOT / "batch/Microglia"
OUT = DB / "summary_mouse/repressor_footprint_rna"
CONFIG = ROOT / "config/microglia_comparisons.tsv"

# one JASPAR motif per tier 1-2 repressor (rank_repressor_cres.REPRESSORS; LXR NR1H2 == NR1H3 site, report once)
FACTORS = [("LXR", "MA2337.1", 1), ("NR4A1", "MA1112.3", 1), ("GR", "MA0113.4", 1), ("GFI1", "MA0038.3", 1),
           ("NFIL3", "MA0025.3", 2), ("BACH (NFE2L2 site)", "MA0150.3", 2), ("KLF2", "MA1515.2", 2),
           ("KLF4", "MA0039.5", 2), ("NFKB2", "MA0778.2", 2), ("ATF3", "MA0605.3", 2)]

# contrast -> short label (age added from config)
LABELS = {
    "GSE122768_CD452_LPS_vs_nt_pooled": "LPS 12 h (GSE122768)",
    "GSE201815_LPS": "LPS 18 h (GSE201815)",
    "GSE201815_MIA_LPS": "LPS 18 h, MIA (GSE201815)",
    "GSE208346_3month_LPS": "LPS 2 h, 3 mo (GSE208346)",
    "GSE208346_14month_LPS": "LPS 2 h, 14 mo (GSE208346)",
    "GSE208346_24month_LPS": "LPS 2 h, 24 mo (GSE208346)",
    "GSE220041_sham_vs_tFCI_pooled": "Stroke 3 d (GSE220041)",
    "GSE220041_tFCI_WT_vs_miKO": "HDAC3 KO after stroke (GSE220041)",
    "GSE278447_SgshKO": "Sgsh KO (GSE278447)",
    "GSE266421_5xFAD": "5xFAD X04+ (GSE266421)",
    "GSE231401_IRF8KO": "IRF8 KO 3 mo (GSE231401)",
    "GSE266421_IRF8KO": "IRF8 KO P9/P14 (GSE266421)",
    "GSE227605_Ercc1_6wk": "Ercc1 KO 6 wk (GSE227605)",
    "GSE227605_Ercc1_12wk": "Ercc1 KO 12 wk (GSE227605)",
}
ORDER = list(LABELS)
# contrasts used in the shared-OD follow-up figure (the LPS / stroke ones)
OD_FOLLOW = ["GSE122768_CD452_LPS_vs_nt_pooled", "GSE201815_LPS", "GSE201815_MIA_LPS",
             "GSE208346_14month_LPS", "GSE220041_sham_vs_tFCI_pooled"]

BLUE, ORANGE = "#2a78d6", "#eb6834"
INK, INK2, MUTED, GRID, SURFACE, NEUTRAL = "#0b0b0b", "#52514e", "#898781", "#e4e3df", "#fcfcfb", "#f0efec"
DIVERGING = LinearSegmentedColormap.from_list("bo", [BLUE, NEUTRAL, ORANGE])

HEADER = [
    "Repressor scenarios from deck slide 3, tested with TOBIAS footprints + matched RNA-seq (mouse).",
    "A = ATAC opened DAR + nearest gene RNA down (OD) + repressor footprint increased (site bound only in treatment, none lost).",
    "B = repressor footprint decreased (site bound only in control, none gained) + ATAC shrunk log2FC >= 0 and not a closed DAR + nearest gene RNA up.",
    "DAR / DEG: DESeq2 padj < 0.05 testing |log2FC| > 0.5. Nearest protein-coding TSS (mm10 ncbiRefSeq).",
    "Pooled contrasts (GSE122768 CD45.2 LPS vs nt; GSE220041 sham vs tFCI) are averaged from existing pairwise BINDetect runs.",
    "Footprint change is TOBIAS bound/unbound calls, not ChIP occupancy. Made by scripts/repressor_footprint_rna_scenarios.py",
]


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def write_tsv(path, rows, fields, extra=()):
    with open(path, "w", newline="") as fh:
        for line in [*HEADER, *extra]:
            fh.write(f"# {line}\n")
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def num(v):
    try:
        x = float(v)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


def bh(ps):
    idx = [i for i, p in enumerate(ps) if p is not None]
    out = [None] * len(ps)
    m, prev = len(idx), 1.0
    for rank, i in reversed(list(enumerate(sorted(idx, key=lambda i: ps[i]), 1))):
        prev = min(prev, ps[i] * m / rank)
        out[i] = prev
    return out


def fmt(v, d=3):
    return "" if v is None else (f"{v:.{d}g}" if isinstance(v, float) else str(v))


# ---------------------------------------------------------------- footprint sources
def runs_for(cfg):
    """List of BINDetect run directories for a contrast (several for composed pooled contrasts)."""
    cid = cfg["comparison_id"]
    base = BATCH / cfg["batch_dir"]
    if cid == "GSE122768_CD452_LPS_vs_nt_pooled":
        return sorted(glob.glob(str(base / "tobias/by_study/GSE122768/BINDetect/*_control_AS_CD452_LPS_*_atac_LPS_vs_AS_CD452_nt_*_atac_GSE122768")))
    if cid == "GSE220041_sham_vs_tFCI_pooled":
        b = base / "tobias/by_study/GSE220041/BINDetect"
        return [str(b / "mus_musculus_control_WT_tFCI_GSE220041"), str(b / "mus_musculus_control_HDAC3miKO_tFCI_vs_HDAC3miKO_sham_GSE220041")]
    return [str(base / cfg["bindetect_dir"])] if cfg.get("bindetect_dir") else []


def load_sites(runs, motif_id):
    """site -> {peak, log2fc mean, treat_bound, ctrl_bound} combining runs with the averaging rule."""
    acc = {}
    for run in runs:
        hits = glob.glob(f"{run}/*_{motif_id}/*_{motif_id}_overview.txt")
        if len(hits) != 1:
            raise FileNotFoundError(f"{run} {motif_id}: {len(hits)} overviews")
        with open(hits[0]) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            scores = [c[:-6] for c in header if c.endswith("_score") and c != "TFBS_score"]
            t, c = scores
            it, ic, ibt, ibc, ifc = (header.index(x) for x in (f"{t}_score", f"{c}_score", f"{t}_bound", f"{c}_bound", f"{t}_{c}_log2fc"))
            for line in fh:
                f = line.rstrip("\n").split("\t")
                key = (f[0], f[1], f[2], f[5])
                s = acc.setdefault(key, {"peak": f"{f[6]}:{f[7]}-{f[8]}", "fc": [], "t": defaultdict(list), "c": defaultdict(list)})
                s["fc"].append(float(f[ifc]))
                s["t"][t].append(f[ibt].strip() in ("1", "1.0"))
                s["c"][c].append(f[ibc].strip() in ("1", "1.0"))

    def group_bound(samples):
        votes = [sum(v) * 2 > len(v) for v in samples.values()]       # sample bound in majority of its runs
        return sum(votes) * 2 >= len(votes)                            # group bound if >= half of samples bound
    return {k: {"peak": s["peak"], "fc": sum(s["fc"]) / len(s["fc"]),
                "tb": group_bound(s["t"]), "cb": group_bound(s["c"])} for k, s in acc.items()}


def peak_footprints(sites):
    peaks = defaultdict(lambda: {"gained": 0, "lost": 0, "retained": 0, "n": 0, "fc_bound": [], "fc_all": []})
    for s in sites.values():
        p = peaks[s["peak"]]
        p["n"] += 1
        p["fc_all"].append(s["fc"])
        if s["tb"] or s["cb"]:
            p["fc_bound"].append(s["fc"])
        if s["tb"] and not s["cb"]:
            p["gained"] += 1
        elif s["cb"] and not s["tb"]:
            p["lost"] += 1
        elif s["tb"] and s["cb"]:
            p["retained"] += 1
    out = {}
    for pid, p in peaks.items():
        if p["gained"] and p["lost"]:
            d = "mixed"
        elif p["gained"]:
            d = "increased"
        elif p["lost"]:
            d = "decreased"
        elif p["retained"]:
            d = "retained"
        else:
            d = "unbound"
        fcs = p["fc_bound"] or p["fc_all"]
        out[pid] = {"fp_direction": d, "n_sites": p["n"], "n_gained": p["gained"], "n_lost": p["lost"],
                    "n_retained": p["retained"], "fp_delta": sum(fcs) / len(fcs)}
    return out


# ---------------------------------------------------------------- main analysis
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cfgs = {c["comparison_id"]: c for c in load_comparisons(CONFIG) if c["species"] == "mouse"}
    contrasts = []
    for cid in ORDER:
        hits = glob.glob(str(DB / "*" / "rna_vs_atac" / f"{cid}_peak_gene_pairs.tsv"))
        if cid not in cfgs or len(hits) != 1 or not runs_for(cfgs[cid]):
            print(f"skip {cid}: config/pairs/footprints missing", file=sys.stderr)
            continue
        contrasts.append((cid, hits[0]))
    label = {cid: f"{LABELS[cid]} · {cfgs[cid]['age'].split(';')[0]}" for cid, _ in contrasts}

    long_rows, tests = [], []
    for cid, pairs_path in contrasts:
        pairs = {r["peak_id"]: r for r in read_tsv(pairs_path)}
        runs = runs_for(cfgs[cid])
        print(f"{cid}: {len(runs)} BINDetect run(s), {len(pairs)} peaks", file=sys.stderr)
        for factor, motif, tier in FACTORS:
            fps = peak_footprints(load_sites(runs, motif))
            rows = []
            for pid, fp in fps.items():
                pr = pairs.get(pid)
                if pr is None or pr["atac_class"] == "not_tested":
                    continue
                atac = num(pr["atac_log2FC_shrunk"])
                rec = {"contrast": cid, "label": label[cid], "age": cfgs[cid]["age"], "factor": factor, "motif": motif,
                       "tier": tier, "peak_id": pid, "gene": pr["nearest_protein_coding_gene"],
                       "distance_to_TSS_bp": pr["distance_to_pc_TSS_bp"], "region": pr["region"],
                       "atac_log2FC_shrunk": pr["atac_log2FC_shrunk"], "atac_padj": pr["atac_padj"], "atac_class": pr["atac_class"],
                       "rna_log2FC_shrunk": pr["rna_log2FC_shrunk"], "rna_padj": pr["rna_padj"], "rna_class": pr["rna_class"],
                       **fp, "fp_delta": f"{fp['fp_delta']:.3f}"}
                rec["not_falling"] = "yes" if (atac is not None and atac >= 0 and pr["atac_class"] != "closed") else "no"
                rec["scenario"] = ("A" if (pr["atac_class"] == "opened" and pr["rna_class"] == "down" and fp["fp_direction"] == "increased")
                                   else "B" if (fp["fp_direction"] == "decreased" and rec["not_falling"] == "yes" and pr["rna_class"] == "up")
                                   else "")
                rows.append(rec)
            long_rows += rows
            rows = [r for r in rows if r["fp_direction"] != "unbound"]   # tests: motif site bound in >=1 group
            # scenario A: opened CREs, OD vs OU, footprint increased
            od = [r for r in rows if r["atac_class"] == "opened" and r["rna_class"] == "down"]
            ou = [r for r in rows if r["atac_class"] == "opened" and r["rna_class"] == "up"]
            a, b = sum(r["fp_direction"] == "increased" for r in od), sum(r["fp_direction"] != "increased" for r in od)
            c, d = sum(r["fp_direction"] == "increased" for r in ou), sum(r["fp_direction"] != "increased" for r in ou)
            t = {"contrast": cid, "label": label[cid], "factor": factor, "tier": tier}
            tA = dict(t, scenario="A", n_test=len(od), n_test_hit=a, n_ref=len(ou), n_ref_hit=c,
                      pct_test=fmt(100 * a / len(od) if od else None), pct_ref=fmt(100 * c / len(ou) if ou else None))
            if od and ou:
                orr, p = fisher_exact([[a, b], [c, d]])
                hl = (a + .5) * (d + .5) / ((b + .5) * (c + .5))
                tA.update(odds_ratio=fmt(float(orr)), log2_or_haldane=fmt(math.log2(hl)), p=float(p),
                          mwu_fp_delta_p=fmt(float(mannwhitneyu([float(r["fp_delta"]) for r in od], [float(r["fp_delta"]) for r in ou]).pvalue)))
            tests.append(tA)
            # scenario B: not-falling CREs, gene up vs other tested genes, footprint decreased
            nf = [r for r in rows if r["not_falling"] == "yes" and r["rna_class"] in ("up", "down", "ns")]
            up = [r for r in nf if r["rna_class"] == "up"]
            oth = [r for r in nf if r["rna_class"] != "up"]
            a, b = sum(r["fp_direction"] == "decreased" for r in up), sum(r["fp_direction"] != "decreased" for r in up)
            c, d = sum(r["fp_direction"] == "decreased" for r in oth), sum(r["fp_direction"] != "decreased" for r in oth)
            tB = dict(t, scenario="B", n_test=len(up), n_test_hit=a, n_ref=len(oth), n_ref_hit=c,
                      pct_test=fmt(100 * a / len(up) if up else None), pct_ref=fmt(100 * c / len(oth) if oth else None))
            if up and oth:
                orr, p = fisher_exact([[a, b], [c, d]])
                hl = (a + .5) * (d + .5) / ((b + .5) * (c + .5))
                tB.update(odds_ratio=fmt(float(orr)), log2_or_haldane=fmt(math.log2(hl)), p=float(p),
                          mwu_fp_delta_p=fmt(float(mannwhitneyu([float(r["fp_delta"]) for r in up], [float(r["fp_delta"]) for r in oth]).pvalue)))
            tests.append(tB)

    for sc in ("A", "B"):
        sub = [t for t in tests if t["scenario"] == sc]
        for t, q in zip(sub, bh([t.get("p") for t in sub])):
            t["fdr"] = q
    for t in tests:
        t["p"], t["fdr"] = fmt(t.get("p")), fmt(t.get("fdr"))

    fields = ["contrast", "label", "age", "factor", "motif", "tier", "peak_id", "gene", "distance_to_TSS_bp", "region",
              "atac_log2FC_shrunk", "atac_padj", "atac_class", "rna_log2FC_shrunk", "rna_padj", "rna_class",
              "fp_direction", "fp_delta", "n_sites", "n_gained", "n_lost", "n_retained", "not_falling", "scenario"]
    write_tsv(OUT / "cre_footprint_atac_rna_long_mouse.tsv", long_rows, fields,
              ["One row per contrast x repressor x CRE with >=1 motif site (fp_direction unbound = no site called bound in either group; excluded from tests)."])
    tfields = ["scenario", "contrast", "label", "factor", "tier", "n_test", "n_test_hit", "pct_test", "n_ref", "n_ref_hit",
               "pct_ref", "odds_ratio", "log2_or_haldane", "p", "fdr", "mwu_fp_delta_p"]
    write_tsv(OUT / "scenario_tests_mouse.tsv", tests, tfields,
              ["A: test = opened CREs next to RNA-down genes (OD), ref = opened CREs next to RNA-up genes (OU); hit = footprint increased.",
               "B: test = not-falling CREs next to RNA-up genes, ref = not-falling CREs next to other tested genes; hit = footprint decreased.",
               "Fisher two-sided; FDR = BH within scenario across contrast x factor; mwu_fp_delta_p = Mann-Whitney on mean site footprint log2FC."])
    for sc in ("A", "B"):
        write_tsv(OUT / f"scenario_{sc}_CREs_mouse.tsv", [r for r in long_rows if r["scenario"] == sc], fields)

    recurrence(long_rows)
    plot_tests(tests, [c for c, _ in contrasts], label)
    shared_od(long_rows, label)
    for factor in ("LXR", "NR4A1", "GR", "GFI1"):
        plot_b_scatter(long_rows, factor, [c for c, _ in contrasts], label)
    print(f"wrote {OUT}", file=sys.stderr)


# ---------------------------------------------------------------- recurrence across studies
def parse(pid):
    ch, rng = pid.rsplit(":", 1)
    s, e = rng.split("-")
    return ch, int(s), int(e)


def recurrence(rows):
    out = []
    for sc in ("A", "B"):
        for factor, _, tier in FACTORS:
            hits = sorted((parse(r["peak_id"]) + (r,) for r in rows if r["scenario"] == sc and r["factor"] == factor),
                          key=lambda x: x[:3])
            clusters, cur, end = [], [], None
            for ch, s, e, r in hits:                      # merge overlapping peaks across contrasts
                if cur and ch == cur[0][0] and s <= end:
                    cur.append((ch, s, e, r))
                    end = max(end, e)
                else:
                    if cur:
                        clusters.append(cur)
                    cur, end = [(ch, s, e, r)], e
            if cur:
                clusters.append(cur)
            for cl in clusters:
                studies = sorted({x[3]["contrast"].split("_")[0] for x in cl})
                out.append({"scenario": sc, "factor": factor, "tier": tier,
                            "region": f"{cl[0][0]}:{min(x[1] for x in cl)}-{max(x[2] for x in cl)}",
                            "genes": ";".join(sorted({x[3]["gene"] for x in cl})), "n_studies": len(studies),
                            "studies": ";".join(studies), "contrasts": ";".join(sorted({x[3]["contrast"] for x in cl})),
                            "atac_log2FC_shrunk": ";".join(x[3]["atac_log2FC_shrunk"][:5] for x in cl),
                            "rna_log2FC_shrunk": ";".join(x[3]["rna_log2FC_shrunk"][:5] for x in cl),
                            "fp_delta": ";".join(x[3]["fp_delta"] for x in cl)})
    out.sort(key=lambda r: (r["scenario"], -r["n_studies"], r["tier"], r["factor"]))
    write_tsv(OUT / "scenario_recurrent_CREs_mouse.tsv", out, list(out[0].keys()) if out else ["scenario"],
              ["One row per genomic region (overlapping scenario CREs merged across contrasts) x factor; n_studies counts GEO series."])


# ---------------------------------------------------------------- figures
def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8)


def plot_tests(tests, cids, label):
    factors = [f for f, _, _ in FACTORS]
    fig, axes = plt.subplots(1, 2, figsize=(17, 6.8), facecolor=SURFACE, sharey=True)
    norm = TwoSlopeNorm(vmin=-3, vcenter=0, vmax=3)
    for ax, sc, title in [(axes[0], "A", "A · opened CREs: footprint increased at OD vs OU"),
                          (axes[1], "B", "B · not-falling CREs: footprint lost next to RNA-up vs other genes")]:
        ax.set_facecolor(SURFACE)
        for i, cid in enumerate(cids):
            for j, f in enumerate(factors):
                t = next(x for x in tests if x["scenario"] == sc and x["contrast"] == cid and x["factor"] == f)
                if not t.get("log2_or_haldane"):
                    ax.plot(i, j, marker="x", color=GRID, ms=5)
                    continue
                lo, p, q = float(t["log2_or_haldane"]), float(t["p"]), float(t["fdr"])
                size = 20 + 45 * min(6, -math.log10(max(p, 1e-6)))
                ax.scatter(i, j, s=size, c=[DIVERGING(norm(max(-3, min(3, lo))))],
                           edgecolors=INK if q < 0.1 else SURFACE, linewidths=1.6 if q < 0.1 else 0.8, zorder=3)
        ax.set_xticks(range(len(cids)))
        ax.set_xticklabels([label[c] for c in cids], rotation=60, ha="right", fontsize=7.5, color=INK2)
        ax.set_yticks(range(len(factors)))
        ax.set_yticklabels(factors, fontsize=9, color=INK)
        ax.invert_yaxis()
        ax.set_title(title, fontsize=10.5, color=INK, loc="left")
        ax.grid(color=GRID, lw=0.5, zorder=0)
        style(ax)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=DIVERGING)
    cb = fig.colorbar(sm, ax=axes, fraction=0.02, pad=0.01)
    cb.set_label("log2 odds ratio (Haldane)\norange = supports scenario", fontsize=8.5, color=INK2)
    cb.outline.set_visible(False)
    handles = [Line2D([], [], ls="", marker="o", ms=math.sqrt(20 + 45 * k), mfc=MUTED, mec=SURFACE, label=f"P = 1e-{k}" if k else "P = 1")
               for k in (0, 2, 4)]
    handles += [Line2D([], [], ls="", marker="o", ms=9, mfc=NEUTRAL, mec=INK, mew=1.6, label="FDR < 0.1"),
                Line2D([], [], ls="", marker="x", color=GRID, label="not testable")]
    fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, fontsize=8.5, bbox_to_anchor=(0.45, 1.0))
    fig.suptitle("Do repressor footprints follow the two scenarios? (TOBIAS footprints × matched RNA)", y=1.05, fontsize=12, color=INK, x=0.06, ha="left")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"scenario_tests_dotplot.{ext}", dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)


def shared_od(rows, label):
    """Footprint change of each repressor at the shared OD CREs (Maf, Smad3, ...) in the LPS / stroke contrasts."""
    ref = read_tsv(DB / "summary_mouse/rna_vs_atac/shared_OD_heatmap.tsv")
    regions = []                                  # (gene, chr, start, end) from the two reference contrasts' OD peaks
    for r in ref:
        if r["contrast"] in ("GSE122768_CD452_LPS_vs_nt_pooled", "GSE220041_sham_vs_tFCI_pooled") and r["atac_peak"] and r["atac_opened_DAR"] == "yes":
            for pk in r["atac_peak"].split(";"):
                regions.append((r["gene"], *parse(pk)))
    by = defaultdict(list)
    for r in rows:
        if r["contrast"] in OD_FOLLOW:
            by[r["contrast"]].append((parse(r["peak_id"]), r))
    genes = list(dict.fromkeys(g for g, *_ in regions))
    factors = [f for f, _, _ in FACTORS]
    table = []
    for g in genes:
        regs = [(c, s, e) for gg, c, s, e in regions if gg == g]
        for cid in OD_FOLLOW:
            for f in factors:
                hits = [r for (c, s, e), r in by[cid] if r["factor"] == f and any(c == rc and s <= re_ and e >= rs for rc, rs, re_ in regs)]
                if not hits:
                    continue
                best = max(hits, key=lambda r: abs(float(r["fp_delta"])))
                table.append({"gene": g, "contrast": cid, "factor": f, "peak_id": best["peak_id"], "fp_direction": best["fp_direction"],
                              "fp_delta": best["fp_delta"], "atac_log2FC_shrunk": best["atac_log2FC_shrunk"],
                              "atac_class": best["atac_class"], "rna_log2FC_shrunk": best["rna_log2FC_shrunk"], "rna_class": best["rna_class"]})
    write_tsv(OUT / "shared_OD_CRE_footprints_mouse.tsv", table,
              ["gene", "contrast", "factor", "peak_id", "fp_direction", "fp_delta", "atac_log2FC_shrunk", "atac_class", "rna_log2FC_shrunk", "rna_class"],
              ["Shared OD CREs = GSE122768 LPS and GSE220041 stroke OD peaks of the 11 genes in shared_OD_heatmap.tsv;",
               "each contrast's peaks overlapping them; per factor the peak with the largest |fp_delta| is shown. Missing = no motif site; unbound = site not called bound."])
    if not table:
        return
    fig, axes = plt.subplots(1, len(OD_FOLLOW), figsize=(3.0 * len(OD_FOLLOW) + 1.5, 0.42 * len(genes) + 2.6), facecolor=SURFACE, sharey=True)
    norm = TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
    for ax, cid in zip(axes, OD_FOLLOW):
        ax.set_facecolor(SURFACE)
        for i, g in enumerate(genes):
            for j, f in enumerate(factors):
                t = next((x for x in table if x["gene"] == g and x["contrast"] == cid and x["factor"] == f), None)
                if t is None:
                    ax.add_patch(plt.Rectangle((j - .45, i - .45), .9, .9, color="#f7f6f3", lw=0))
                    continue
                v = max(-1, min(1, float(t["fp_delta"])))
                ax.add_patch(plt.Rectangle((j - .45, i - .45), .9, .9, color=DIVERGING(norm(v)), lw=0))
                mk = {"increased": "^", "decreased": "v", "mixed": "d"}.get(t["fp_direction"])
                if mk:
                    ax.plot(j, i, marker=mk, color=INK, ms=5.5, mew=0)
                elif t["fp_direction"] == "unbound":
                    ax.plot(j, i, marker="o", mfc="none", mec=INK2, ms=4.5, mew=0.9)
        ax.set_xlim(-.6, len(factors) - .4)
        ax.set_ylim(len(genes) - .4, -.6)
        ax.set_xticks(range(len(factors)))
        ax.set_xticklabels(factors, rotation=60, ha="right", fontsize=7.5, color=INK2)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(genes, fontsize=9, color=INK, style="italic")
        ax.set_title(label[cid].replace(" · ", "\n"), fontsize=8.5, color=INK, loc="left")
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=DIVERGING)
    cb = fig.colorbar(sm, ax=axes, fraction=0.015, pad=0.01)
    cb.set_label("footprint log2FC (treatment vs control)\nmean over bound sites (all sites if none bound)", fontsize=8, color=INK2)
    cb.outline.set_visible(False)
    handles = [Line2D([], [], ls="", marker="^", color=INK, label="site gained binding (scenario A expects this)"),
               Line2D([], [], ls="", marker="v", color=INK, label="site lost binding"),
               Line2D([], [], ls="", marker="d", color=INK, label="both"),
               Line2D([], [], ls="", marker="o", mfc="none", mec=INK2, label="motif site present, not called bound"),
               Line2D([], [], ls="", marker="s", color="#f7f6f3", ms=9, label="no motif site / no peak")]
    fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, fontsize=8, bbox_to_anchor=(0.45, 1.0))
    fig.suptitle("Scenario A at the shared OD CREs: does a repressor footprint appear where the CRE opens and the gene goes down?",
                 y=1.06, fontsize=11, color=INK, x=0.05, ha="left")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"shared_OD_CRE_footprints.{ext}", dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)


def plot_b_scatter(rows, factor, cids, label):
    sub = [r for r in rows if r["factor"] == factor and r["not_falling"] == "yes" and r["fp_direction"] != "unbound"
           and num(r["rna_log2FC_shrunk"]) is not None]
    n = len(cids)
    ncol = 5
    nrow = math.ceil(n / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.1 * nrow), facecolor=SURFACE, squeeze=False)
    for ax, cid in zip(axes.flat, cids):
        ax.set_facecolor(SURFACE)
        pts = [r for r in sub if r["contrast"] == cid]
        bg = [r for r in pts if r["scenario"] != "B"]
        hi = [r for r in pts if r["scenario"] == "B"]
        ax.scatter([float(r["fp_delta"]) for r in bg], [float(r["rna_log2FC_shrunk"]) for r in bg], s=4, c=MUTED, alpha=0.35, lw=0, rasterized=True)
        ax.scatter([float(r["fp_delta"]) for r in hi], [float(r["rna_log2FC_shrunk"]) for r in hi], s=16, c=ORANGE, lw=0.6, edgecolors=SURFACE, zorder=3)
        for r in sorted(hi, key=lambda r: -float(r["rna_log2FC_shrunk"]))[:3]:
            ax.annotate(r["gene"], (float(r["fp_delta"]), float(r["rna_log2FC_shrunk"])), fontsize=7, color=INK, style="italic",
                        xytext=(3, 2), textcoords="offset points")
        ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        ax.axvline(0, color=GRID, lw=0.8, zorder=0)
        ax.set_title(f"{label[cid]}\nB: {len(hi)} CREs / {len(pts)} not-falling bound", fontsize=7.5, color=INK, loc="left")
        style(ax)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    for ax in axes[:, 0]:
        ax.set_ylabel("RNA log2FC of nearest gene", fontsize=8, color=INK2)
    for ax in axes[-1, :]:
        ax.set_xlabel(f"{factor} footprint log2FC", fontsize=8, color=INK2)
    fig.suptitle(f"Scenario B for {factor}: footprint lost (left) at CREs whose accessibility does not fall, gene up (top); orange = lost-binding call + RNA up",
                 y=1.01, fontsize=10.5, color=INK, x=0.02, ha="left")
    fig.tight_layout()
    tag = factor.split(" ")[0]
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"scenario_B_scatter_{tag}.{ext}", dpi=170, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)


if __name__ == "__main__":
    main()
