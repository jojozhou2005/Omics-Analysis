#!/usr/bin/env python3
"""Across mouse datasets: are the same CREs opened while their nearest gene's RNA goes down?

Usage: python3 summarize_rna_atac_mouse.py <config/microglia_comparisons.tsv> <config/microglia_rnaseq_comparisons.tsv>
Needs scipy + matplotlib (module load python3) and bedtools (module load bedtools). Run after compare_rna_atac.py.

Per contrast (from <dataset>/rna_vs_atac/<cid>_peak_gene_pairs.tsv), four peak sets:
  OD = opened DAR whose nearest gene is RNA down    <- the question
  OU = opened DAR whose nearest gene is RNA up      <- baseline: the expected "same direction" set
  CU = closed DAR, gene up;  CD = closed DAR, gene down (usually tiny)
1. Region recurrence: OD (and OU) peaks of all contrasts are merged (bedtools merge, mm10 coordinates);
   each merged region records which contrasts / studies contributed. A study counts once even with
   several contrasts (GSE208346 has 3 ages, GSE201815 2 groups, GSE227605 2 ages).
2. Gene recurrence: the same, per nearest gene.
3. Pairwise overlap between contrasts of different studies, gene level, for OD and OU:
   Fisher OR of "gene is OD in A" vs "gene is OD in B" over genes tested (paired with a peak) in both.
   OU gives the reference for how much a real shared program overlaps.
4. Carry-over: for OD peaks of contrast A, what happens in contrast B at overlapping peaks / the same gene
   (opened? gene down?) -> tells whether OD is a reproducible module or contrast-specific.
Outputs: deliverables/microglia_repressor_loss_CREs/summary_mouse/rna_vs_atac/
"""

import csv
import itertools
import math
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import DB, load_comparisons  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402

OUT = DB / "summary_mouse" / "rna_vs_atac"
SETS = {"OD": ("opened", "down"), "OU": ("opened", "up"), "CU": ("closed", "up"), "CD": ("closed", "down")}
CONTEXT_ORDER = ["inflammation", "stroke", "disease", "genetic", "accelerated_aging"]
BLUE, ORANGE = "#2a78d6", "#eb6834"
INK, INK2, MUTED, SURFACE = "#0b0b0b", "#52514e", "#898781", "#fcfcfb"


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def write_tsv(path, rows, fields, header):
    with open(path, "w", newline="") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def peak_bed(peak_id):
    chrom, rng = peak_id.rsplit(":", 1)
    a, b = rng.split("-")
    return chrom, int(a), int(b)


def merge_regions(entries):
    """entries: (peak_id, contrast, study, gene) -> merged regions with contributing contrasts/studies/genes."""
    if not entries:
        return []
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        for pid, cid, study, gene in entries:
            c, a, b = peak_bed(pid)
            fh.write(f"{c}\t{a}\t{b}\t{cid}|{study}|{gene}\n")
        bed = fh.name
    srt = subprocess.run(["bedtools", "sort", "-i", bed], capture_output=True, text=True, check=True).stdout
    res = subprocess.run(["bedtools", "merge", "-i", "-", "-c", "4", "-o", "distinct", "-delim", ";"],
                         input=srt, capture_output=True, text=True, check=True).stdout
    Path(bed).unlink()
    regions = []
    for line in res.splitlines():
        c, a, b, labels = line.split("\t")
        parts = [x.split("|") for x in labels.split(";")]
        regions.append({"region": f"{c}:{a}-{b}", "contrasts": sorted({p[0] for p in parts}),
                        "studies": sorted({p[1] for p in parts}), "genes": sorted({p[2] for p in parts if p[2]})})
    return regions


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    cfg = {c["comparison_id"]: c for c in load_comparisons(sys.argv[1])}
    rna_cfg = read_tsv(sys.argv[2])
    OUT.mkdir(parents=True, exist_ok=True)

    contrasts = []  # (cid, cfg, rna_id, rows)
    for rc in rna_cfg:
        c = cfg[rc["atac_comparison_id"]]
        if c["species"] != "mouse":
            continue
        path = DB / c["dataset_folder"] / "rna_vs_atac" / f"{c['comparison_id']}_peak_gene_pairs.tsv"
        if not path.exists():
            print(f"skip {c['comparison_id']}: no {path.name}")
            continue
        contrasts.append((c["comparison_id"], c, rc["rna_comparison_id"], read_tsv(path)))
    contrasts.sort(key=lambda t: (CONTEXT_ORDER.index(t[1]["category"]) if t[1]["category"] in CONTEXT_ORDER else 99, t[0]))

    # per-contrast counts
    per, members, tested_genes = [], {}, {}
    for cid, c, rid, rows in contrasts:
        tested = [r for r in rows if r["atac_class"] != "not_tested" and r["rna_class"] not in ("not_in_rna", "not_tested")]
        tested_genes[cid] = {r["nearest_protein_coding_gene"] for r in tested}
        rec = {"contrast": cid, "rna_contrast": rid, "study": c["study"], "context": c["category"], "age": c["age"],
               "opened_DARs": sum(r["atac_class"] == "opened" for r in rows),
               "closed_DARs": sum(r["atac_class"] == "closed" for r in rows),
               "opened_DARs_with_tested_gene": sum(r["atac_class"] == "opened" for r in tested)}
        for name, (a, g) in SETS.items():
            sel = [r for r in tested if r["atac_class"] == a and r["rna_class"] == g]
            members[(cid, name)] = sel
            rec[f"n_{name}_peaks"] = len(sel)
            rec[f"n_{name}_genes"] = len({r["nearest_protein_coding_gene"] for r in sel})
        o = rec["n_OD_peaks"] + rec["n_OU_peaks"]
        rec["pct_opened_DEG_pairs_gene_down"] = f"{100 * rec['n_OD_peaks'] / o:.1f}" if o else ""
        per.append(rec)
    header = ["Mouse RNA vs ATAC across datasets, made by scripts/summarize_rna_atac_mouse.py.",
              "OD = opened DAR (padj<0.05, |log2FC|>0.5) whose nearest protein-coding gene is RNA down (padj<0.05, |log2FC|>0.5); "
              "OU = opened + up; CU = closed + up; CD = closed + down. Only peaks whose gene was tested in RNA count.",
              "RNA and ATAC are matched groups from companion GEO series (same lab), not the same animals; GSE266421 5xFAD is paired with "
              "GSE231403 (same lab, 9 mo bulk vs 10 mo X04+ ATAC)."]
    write_tsv(OUT / "per_contrast_counts_mouse.tsv", per, list(per[0]), header)

    # region + gene recurrence
    study_of = {cid: c["study"] for cid, c, _, _ in contrasts}
    context_of = {cid: c["category"] for cid, c, _, _ in contrasts}
    rec_rows, gene_rows = [], []
    for name in ("OD", "OU"):
        entries = [(r["peak_id"], cid, study_of[cid], r["nearest_protein_coding_gene"])
                   for cid, *_ in contrasts for r in members[(cid, name)]]
        for reg in merge_regions(entries):
            reg_ctx = sorted({context_of[x] for x in reg["contrasts"]})
            rec_rows.append({"set": name, "region": reg["region"], "n_studies": len(reg["studies"]),
                             "n_contrasts": len(reg["contrasts"]), "studies": ";".join(reg["studies"]),
                             "contrasts": ";".join(reg["contrasts"]), "contexts": ";".join(reg_ctx),
                             "nearest_genes": ";".join(reg["genes"])})
        by_gene = defaultdict(set)
        for cid, *_ in contrasts:
            for r in members[(cid, name)]:
                by_gene[r["nearest_protein_coding_gene"]].add(cid)
        for gene, cids in by_gene.items():
            gene_rows.append({"set": name, "gene": gene, "n_studies": len({study_of[x] for x in cids}),
                              "n_contrasts": len(cids), "contrasts": ";".join(sorted(cids)),
                              "contexts": ";".join(sorted({context_of[x] for x in cids})),
                              "n_studies_tested": sum(1 for s in {study_of[x] for x, *_ in contrasts}
                                                      if any(gene in tested_genes[x] for x, *_ in contrasts if study_of[x] == s))})
    rec_rows.sort(key=lambda r: (r["set"], -r["n_studies"], -r["n_contrasts"]))
    gene_rows.sort(key=lambda r: (r["set"], -r["n_studies"], -r["n_contrasts"]))
    write_tsv(OUT / "recurrent_regions_mouse.tsv", rec_rows, list(rec_rows[0]),
              header + ["One row per merged region (bedtools merge of the set's peaks across contrasts). n_studies counts GEO studies, not contrasts."])
    write_tsv(OUT / "recurrent_genes_mouse.tsv", gene_rows, list(gene_rows[0]),
              header + ["One row per nearest gene. n_studies_tested = studies where the gene had a tested peak-gene pair (the denominator)."])

    # recurrence distribution (study level)
    dist = []
    for name in ("OD", "OU"):
        for level, rows_ in (("region", [r for r in rec_rows if r["set"] == name]), ("gene", [r for r in gene_rows if r["set"] == name])):
            n = len(rows_)
            for k in range(1, 7):
                m = sum(r["n_studies"] >= k for r in rows_)
                dist.append({"set": name, "level": level, "min_studies": k, "n": m, "pct": f"{100 * m / n:.1f}" if n else ""})
    write_tsv(OUT / "recurrence_distribution_mouse.tsv", dist, list(dist[0]), header)

    # pairwise gene-level overlap between contrasts of different studies
    pair_rows = []
    cids = [t[0] for t in contrasts]
    gsets = {(cid, n): {r["nearest_protein_coding_gene"] for r in members[(cid, n)]} for cid in cids for n in ("OD", "OU")}
    mat = {}
    for a, b in itertools.combinations(cids, 2):
        universe = tested_genes[a] & tested_genes[b]
        for n in ("OD", "OU"):
            A, B = gsets[(a, n)] & universe, gsets[(b, n)] & universe
            x = len(A & B)
            t = [[x, len(A - B)], [len(B - A), len(universe) - len(A | B)]]
            odds, p = fisher_exact(t) if A and B else (None, None)
            mat[(a, b, n)] = mat[(b, a, n)] = (odds, x)
            pair_rows.append({"set": n, "contrast_A": a, "contrast_B": b, "same_study": "yes" if study_of[a] == study_of[b] else "no",
                              "universe_genes": len(universe), "n_A": len(A), "n_B": len(B), "n_shared": x,
                              "odds_ratio": "" if odds is None else ("inf" if math.isinf(odds) else f"{odds:.2f}"),
                              "p": "" if p is None else f"{p:.2g}", "shared_genes": ";".join(sorted(A & B))})
    write_tsv(OUT / "pairwise_gene_overlap_mouse.tsv", pair_rows, list(pair_rows[0]),
              header + ["Fisher test per contrast pair over genes tested in both. Compare OD odds ratios with OU (the shared opened-and-up program)."])

    # carry-over: OD genes of A -> RNA class of the same gene in B
    carry = []
    rna_class = {cid: {} for cid in cids}
    for cid, _, _, rows in contrasts:
        for r in rows:
            if r["rna_class"] not in ("not_in_rna", "not_tested"):
                rna_class[cid][r["nearest_protein_coding_gene"]] = r["rna_class"]
    for a, b in itertools.permutations(cids, 2):
        if study_of[a] == study_of[b]:
            continue
        genes = [g for g in gsets[(a, "OD")] if g in rna_class[b]]
        if not genes:
            continue
        cls = [rna_class[b][g] for g in genes]
        carry.append({"from": a, "to": b, "n_OD_genes_tested_in_to": len(genes),
                      "pct_down_in_to": f"{100 * cls.count('down') / len(genes):.1f}",
                      "pct_up_in_to": f"{100 * cls.count('up') / len(genes):.1f}",
                      "pct_down_all_genes_in_to": f"{100 * list(rna_class[b].values()).count('down') / len(rna_class[b]):.1f}"})
    write_tsv(OUT / "od_gene_carryover_mouse.tsv", carry, list(carry[0]) if carry else ["from"],
              header + ["For genes in OD of contrast 'from': RNA class of the same gene in contrast 'to' (other study), vs the background rate."])

    plot(contrasts, per, mat, gene_rows, OUT / "rna_vs_atac_across_datasets_mouse.png")
    print(f"written: {OUT}")


def plot(contrasts, per, mat, gene_rows, out_png):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.titlecolor": INK, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE})
    labels = [f"{t[0].replace('_vs_', ' v ').replace('_pooled', '')}" for t in contrasts]
    ctx = [t[1]["category"] for t in contrasts]
    n = len(contrasts)
    fig = plt.figure(figsize=(17, 6.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.25, 1.25], wspace=0.55)

    # A: OD vs OU per contrast (diverging bar around 0)
    ax = fig.add_subplot(gs[0, 0])
    y = list(range(n))[::-1]
    od = [p["n_OD_peaks"] for p in per]
    ou = [p["n_OU_peaks"] for p in per]
    ax.barh(y, ou, color=BLUE, height=0.7, label="opened DAR, gene up (OU)")
    ax.barh(y, [-v for v in od], color=ORANGE, height=0.7, label="opened DAR, gene down (OD)")
    for yi, a, b in zip(y, od, ou):
        ax.text(-a - 3, yi, str(a), ha="right", va="center", fontsize=7, color=INK2)
        ax.text(b + 3, yi, str(b), ha="left", va="center", fontsize=7, color=INK2)
    ax.set_yticks(y, [f"{l}  [{c}]" for l, c in zip(labels, ctx)], fontsize=7.5)
    ax.axvline(0, color=MUTED, lw=0.8)
    lim = max(max(od), max(ou)) * 1.35 + 10
    ax.set_xlim(-lim * 0.6, lim)
    ax.set_xlabel("peak–gene pairs (DAR and DEG)")
    ax.set_title("A  Opened DARs: gene down vs gene up", loc="left", fontsize=9.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")

    # B/C: pairwise gene-overlap odds ratio, OD and OU
    cmap = LinearSegmentedColormap.from_list("seq", ["#f0efec", "#ef9a9a", "#b3261e"])
    for k, (name, title) in enumerate([("OD", "B  Gene overlap of OD sets (log2 OR)"), ("OU", "C  Gene overlap of OU sets (log2 OR)")]):
        ax = fig.add_subplot(gs[0, k + 1])
        M = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                if i != j and (contrasts[i][0], contrasts[j][0], name) in mat:
                    o, x = mat[(contrasts[i][0], contrasts[j][0], name)]
                    if o is not None and o > 0 and not math.isinf(o):
                        M[i][j] = math.log2(o)
                    elif o is not None and math.isinf(o):
                        M[i][j] = 6
                    elif o == 0:
                        M[i][j] = 0
        im = ax.imshow([[v if v is not None else float("nan") for v in row] for row in M], cmap=cmap, vmin=0, vmax=6)
        for i in range(n):
            for j in range(n):
                if i != j and (contrasts[i][0], contrasts[j][0], name) in mat:
                    o, x = mat[(contrasts[i][0], contrasts[j][0], name)]
                    ax.text(j, i, str(x), ha="center", va="center", fontsize=6, color=INK)
        ax.set_xticks(range(n), [str(i + 1) for i in range(n)], fontsize=7)
        ax.set_yticks(range(n), [f"{i + 1} {l}" for i, l in enumerate(labels)] if k == 0 else [str(i + 1) for i in range(n)], fontsize=7)
        ax.set_title(title, loc="left", fontsize=9.5)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.ax.tick_params(labelsize=7)
        cb.outline.set_visible(False)
        ax.set_xlabel("cell text = number of shared genes; grey = no genes in a set", fontsize=7)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
