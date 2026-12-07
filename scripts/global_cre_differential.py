#!/usr/bin/env python3
"""Genome-wide (all-CRE) differential accessibility per contrast, then comparison across contrasts.

PI request 2026-12-03. Replaces the cross-condition step that only used the 211 tier-1 LPS marker CREs:

  1. Global CRE universe (per species): every peak called in the control OR treatment group of any
     contrast used here, merged with bedtools (peaks/by_condition/<cond>/*.broadPeak).
  2. Within each contrast, against its own control: DESeq2 Wald test with no |log2FC| threshold on the
     study's peak set (union of all of that study's condition peaks), BH FDR. Produced by
       qsub -v STEPS=2,LFC_THRESHOLD=0,DA_SUBDIR=accessibility_wald,ONLY_IDS="..." scripts/run_microglia_repressor_cre.sh
     -> <dataset>/accessibility_wald/<cid>/peak_differential_accessibility.tsv
  3. Per contrast: CREs in the study peak set, CREs passing the count filter (tested, p-value exists),
     CREs kept by independent filtering (padj exists), p-value histogram, pi0 (Storey, lambda 0.5),
     opened / closed at FDR < 0.05 and FDR < 0.1, and the earlier |log2FC| > 0.5 threshold-test counts.
  4. Across contrasts, on the global universe: one status per CRE x contrast, then pairwise
     Spearman rho of log2FC (CREs tested in both), opened/closed overlap (Fisher, background = CREs
     tested in both), and the number of CREs that move in opposite directions. Studies are never
     pooled: each contrast keeps its own control, and same-study / different-study pairs are labelled.
  5. Study table: control group, exposure (dose / route / schedule / duration), age, sex/cell population,
     QC status, matched RNA-seq, and the per-contrast counts.

Excluded: GSE271652 (astrocyte-enriched, not microglia), GSE122768 1-vs-1 replicate pairs and CD45.1
graft-derived macrophages (the pooled CD45.2 host-microglia 3-vs-3 contrast is used).

Usage: module load python3 bedtools; python3 scripts/global_cre_differential.py config/microglia_comparisons.tsv
Outputs: deliverables/microglia_repressor_loss_CREs/summary_<species>/global_cre_differential/ and
         summary_<species>/study_table_<species>.tsv
"""

import re
import subprocess
import sys
import tempfile
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import DB, ROOT, SPECIES, load_comparisons, summary_dir  # noqa: E402
from build_repressor_cre_table import GTF, load_tss, nearest  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

MG = ROOT / "batch/Microglia"
WALD = "accessibility_wald"
FDR = 0.05
EXCLUDE = re.compile(r"^GSE271652|^GSE122768_CD45[12]_LPS\d_vs_nt\d$")
CATEGORY_ORDER = ["inflammation", "stroke", "disease", "accelerated_aging", "genetic"]
RNA_CONFIG = ROOT / "config/microglia_rnaseq_comparisons.tsv"
BINS = np.linspace(0, 1, 21)


def bedtools(*args, stdin=None):
    return subprocess.run(["bedtools", *args], input=stdin, capture_output=True, text=True, check=True).stdout


def condition_peaks(cfg):
    """broadPeak files of the contrast's control and treatment groups ('A+B' = pooled groups)."""
    base = MG / cfg["batch_dir"] / "peaks/by_condition"
    files = {"control": [], "treatment": []}
    for side in files:
        for cond in cfg[side].split("+"):
            found = sorted((base / cond).glob("*.broadPeak"))
            if not found:
                raise SystemExit(f"{cfg['comparison_id']}: no broadPeak for condition '{cond}' in {base}")
            files[side] += found
    return files


def merge_beds(paths, out):
    text = "".join(Path(p).read_text() for p in paths)
    rows = [l.split("\t")[:3] for l in text.splitlines() if l and not l.startswith(("#", "track"))]
    rows = [r for r in rows if r[0] != "chrM"]
    bed = "".join("\t".join(r) + "\n" for r in rows)
    merged = bedtools("merge", "-i", "stdin", stdin=bedtools("sort", "-i", "stdin", stdin=bed))
    Path(out).write_text(merged)
    return merged


def peak_ids_to_bed(ids):
    rows = []
    for pid in ids:
        chrom, rng = pid.rsplit(":", 1)
        s, e = rng.split("-")
        rows.append(f"{chrom}\t{int(s) - 1}\t{e}\t{pid}\n")   # SAF start is 1-based
    return bedtools("sort", "-i", "stdin", stdin="".join(rows))


def overlap_map(a_bed, b_bed, tmp):
    """Pairs (a name, b name) for overlapping intervals; both beds have a 4th name column."""
    fa, fb = Path(tmp) / "a.bed", Path(tmp) / "b.bed"
    fa.write_text(a_bed)
    fb.write_text(b_bed)
    out = bedtools("intersect", "-wa", "-wb", "-a", str(fa), "-b", str(fb))
    return pd.DataFrame([(l.split("\t")[3], l.split("\t")[7].strip()) for l in out.splitlines()], columns=["a", "b"])


def pi0(p):
    p = p[~np.isnan(p)]
    return float(min(1.0, (p > 0.5).mean() / 0.5)) if len(p) else np.nan


def legacy_counts(cfg):
    f = DB / cfg["dataset_folder"] / "accessibility" / cfg["comparison_id"] / "deseq2_summary.txt"
    if not f.exists():
        return "", ""
    kv = dict(l.strip().split("=", 1) for l in f.read_text().splitlines() if "=" in l)
    return kv.get("padj_lt_0.05_up", ""), kv.get("padj_lt_0.05_down", "")


def used_n(cfg):
    """Replicates DESeq2 actually used (after QC exclusions and GSM summing), from its summary file."""
    f = DB / cfg["dataset_folder"] / WALD / cfg["comparison_id"] / "deseq2_summary.txt"
    kv = dict(l.strip().split("=", 1) for l in open(f) if "=" in l)
    return {"n_control": int(kv["n_control"]), "n_treatment": int(kv["n_treatment"])}


def short_label(cfg):
    return cfg["comparison_id"].replace("_vs_nt_pooled", "").replace("GSE122768_CD452_LPS", "GSE122768_LPS12h")


def run_species(sp, cfgs, rna, qc, dropped=()):
    out = summary_dir(sp) / "global_cre_differential"
    out.mkdir(parents=True, exist_ok=True)
    cfgs = sorted(cfgs, key=lambda c: (CATEGORY_ORDER.index(c["category"]) if c["category"] in CATEGORY_ORDER else 99,
                                       c["study"], c["comparison_id"]))
    with tempfile.TemporaryDirectory() as tmp:
        # 1. global universe
        all_files, group_files = [], {}
        for c in cfgs:
            files = condition_peaks(c)
            group_files[c["comparison_id"]] = files
            all_files += files["control"] + files["treatment"]
        merged = merge_beds(sorted(set(all_files)), Path(tmp) / "universe.bed")
        uni = pd.DataFrame([l.split("\t") for l in merged.splitlines()], columns=["chr", "start", "end"])
        uni[["start", "end"]] = uni[["start", "end"]].astype(int)
        uni["cre_id"] = uni.chr + ":" + uni.start.astype(str) + "-" + uni.end.astype(str)
        uni_bed = "".join(f"{r.chr}\t{r.start}\t{r.end}\t{r.cre_id}\n" for r in uni.itertuples())
        print(f"[{sp}] global universe: {len(uni)} CREs from {len(set(all_files))} peak files, {len(cfgs)} contrasts")

        genome = cfgs[0]["genome"]
        tss = load_tss(GTF[genome])["protein_coding"]
        near = [nearest(r.chr, (r.start + r.end) // 2, tss) for r in uni.itertuples()]
        uni["nearest_protein_coding_gene"] = [n[0] for n in near]
        uni["distance_to_pc_TSS_bp"] = [n[2] for n in near]

        # 2-3. per contrast
        stats, hist_rows, long = [], [], []
        mat = uni[["cre_id", "chr", "start", "end", "nearest_protein_coding_gene", "distance_to_pc_TSS_bp"]].copy()
        for c in cfgs:
            cid = c["comparison_id"]
            da = pd.read_csv(DB / c["dataset_folder"] / WALD / cid / "peak_differential_accessibility.tsv", sep="\t")
            saf = pd.read_csv(DB / c["dataset_folder"] / "accessibility/peaks.saf", sep="\t")
            p = da.pvalue.to_numpy(dtype=float)
            tested = ~np.isnan(p)
            up = (da.padj < FDR) & (da.log2FC > 0)
            dn = (da.padj < FDR) & (da.log2FC < 0)
            up10, dn10 = (da.padj < 0.1) & (da.log2FC > 0), (da.padj < 0.1) & (da.log2FC < 0)
            hist = np.histogram(p[tested], bins=BINS)[0]
            leg_up, leg_dn = legacy_counts(c)

            # map study peaks -> global CREs; detection in this contrast's own groups
            det = merge_beds(group_files[cid]["control"] + group_files[cid]["treatment"], Path(tmp) / "det.bed")
            det_ids = set(overlap_map(uni_bed, "".join(f"{l}\tD\n" for l in det.splitlines()), tmp).a)
            m = overlap_map(uni_bed, peak_ids_to_bed(saf.GeneID), tmp).rename(columns={"a": "cre_id", "b": "peak_id"})
            m = m.merge(da, on="peak_id", how="left")
            # several study peaks inside one global CRE: keep the one with the highest baseMean
            # (chosen on counts, not on the test result)
            m = m.sort_values("baseMean", ascending=False, na_position="last").drop_duplicates("cre_id")
            status = np.select(
                [m.pvalue.isna(), m.padj.isna(), (m.padj < FDR) & (m.log2FC > 0), (m.padj < FDR) & (m.log2FC < 0)],
                ["filtered_low_count", "filtered_independent", "opened", "closed"], "ns")
            m["status"] = status
            g = uni[["cre_id"]].merge(m[["cre_id", "peak_id", "baseMean", "log2FC", "log2FC_shrunk", "pvalue", "padj", "status"]],
                                      on="cre_id", how="left")
            g["status"] = g.status.fillna("not_in_study_peaks")
            g["detected_in_contrast_groups"] = g.cre_id.isin(det_ids)
            for col in ["log2FC_shrunk", "padj", "status"]:
                mat[f"{cid}|{col}"] = g[col].to_numpy()
            g.insert(0, "comparison_id", cid)
            long.append(g)

            in_uni = g.status != "not_in_study_peaks"
            stats.append({
                "comparison_id": cid, "species": sp, "study": c["study"], "category": c["category"], "age": c["age"],
                "control": c["control"], "treatment": c["treatment"],
                **used_n(c),
                "study_peaks": len(saf), "global_CREs_in_study_peaks": int(in_uni.sum()),
                "global_CREs_detected_in_contrast_groups": len(det_ids),
                "tested_count_filter_passed": int(tested.sum()),
                "tested_with_padj": int(da.padj.notna().sum()),
                "pi0_storey": round(pi0(p), 3),
                "frac_p_lt_0.05": round(float((p[tested] < 0.05).mean()), 4),
                "FDR05_opened": int(up.sum()), "FDR05_closed": int(dn.sum()),
                "FDR10_opened": int(up10.sum()), "FDR10_closed": int(dn10.sum()),
                "FDR05_opened_abs_log2FC_gt1": int((up & (da.log2FC > 1)).sum()),
                "FDR05_closed_abs_log2FC_gt1": int((dn & (da.log2FC < -1)).sum()),
                "global_opened": int((g.status == "opened").sum()), "global_closed": int((g.status == "closed").sum()),
                "earlier_lfc0.5_test_opened": leg_up, "earlier_lfc0.5_test_closed": leg_dn,
            })
            hist_rows.append({"comparison_id": cid, **{f"p_{BINS[i]:.2f}_{BINS[i + 1]:.2f}": int(h) for i, h in enumerate(hist)}})
            print(f"  {cid}: tested {tested.sum()}, opened {up.sum()}, closed {dn.sum()}, pi0 {pi0(p):.2f}")

    stats = pd.DataFrame(stats)
    hist = pd.DataFrame(hist_rows)
    long = pd.concat(long)

    # 4. per-CRE recurrence + pairwise comparisons
    ids = [c["comparison_id"] for c in cfgs]
    st = mat[[f"{i}|status" for i in ids]]
    mat.insert(6, "n_contrasts_tested", st.isin(["opened", "closed", "ns"]).sum(axis=1))
    mat.insert(7, "n_opened", (st == "opened").sum(axis=1))
    mat.insert(8, "n_closed", (st == "closed").sum(axis=1))
    mat.insert(9, "opened_in", st.apply(lambda r: ",".join(i for i, s in zip(ids, r) if s == "opened"), axis=1))
    mat.insert(10, "closed_in", st.apply(lambda r: ",".join(i for i, s in zip(ids, r) if s == "closed"), axis=1))

    by = {c["comparison_id"]: c for c in cfgs}
    pairs = []
    for a, b in combinations(ids, 2):
        sa, sb = mat[f"{a}|status"], mat[f"{b}|status"]
        both = sa.isin(["opened", "closed", "ns"]) & sb.isin(["opened", "closed", "ns"])
        x, y = mat.loc[both, f"{a}|log2FC_shrunk"].astype(float), mat.loc[both, f"{b}|log2FC_shrunk"].astype(float)
        rho = spearmanr(x, y).statistic if both.sum() > 10 else np.nan
        row = {"contrast_A": a, "contrast_B": b, "category_A": by[a]["category"], "category_B": by[b]["category"],
               "same_study": by[a]["study"] == by[b]["study"], "CREs_tested_in_both": int(both.sum()),
               "spearman_rho_log2FC_shrunk": round(rho, 3)}
        for d in ["opened", "closed"]:
            ia, ib = (sa[both] == d), (sb[both] == d)
            t = [[int((ia & ib).sum()), int((ia & ~ib).sum())], [int((~ia & ib).sum()), int((~ia & ~ib).sum())]]
            orr, pv = fisher_exact(t) if t[0][0] + t[0][1] and t[0][0] + t[1][0] else (np.nan, np.nan)
            row |= {f"{d}_A": t[0][0] + t[0][1], f"{d}_B": t[0][0] + t[1][0], f"{d}_both": t[0][0],
                    f"{d}_overlap_OR": round(orr, 2) if np.isfinite(orr) else orr, f"{d}_overlap_p": pv}
        row["opened_A_closed_B"] = int(((sa == "opened") & (sb == "closed")).sum())
        row["closed_A_opened_B"] = int(((sa == "closed") & (sb == "opened")).sum())
        same = row["opened_both"] + row["closed_both"]
        opp = row["opened_A_closed_B"] + row["closed_A_opened_B"]
        row["direction_concordance_sig_both"] = round(same / (same + opp), 3) if same + opp else np.nan
        pairs.append(row)
    pairs = pd.DataFrame(pairs)
    for d in ["opened", "closed"]:
        pv = pairs[f"{d}_overlap_p"]
        ok = pv.notna()
        from statsmodels.stats.multitest import multipletests
        pairs.loc[ok, f"{d}_overlap_BH"] = multipletests(pv[ok], method="fdr_bh")[1]

    # 5. study table
    table = study_table(sp, cfgs, stats, rna, qc, dropped)

    header = header_lines(sp, len(uni), cfgs)
    write(out / f"contrast_stats_{sp}.tsv", stats, header + ["# FILE: one row per contrast: CREs tested, p-value shape, FDR counts."])
    write(out / f"pvalue_histograms_{sp}.tsv", hist, header + ["# FILE: Wald p-value counts in 20 bins per contrast (tested CREs)."])
    write(out / f"global_cre_matrix_{sp}.tsv", mat, header + [
        "# FILE: one row per global CRE; per contrast <cid>|log2FC_shrunk, <cid>|padj, <cid>|status.",
        "# status: opened / closed (FDR < 0.05), ns, filtered_low_count (DESeq2 count filter),",
        "#         filtered_independent (padj NA from independent filtering), not_in_study_peaks (no peak in that study)."])
    write(out / f"global_cre_long_{sp}.tsv", long, header + ["# FILE: same as the matrix, long format, with raw log2FC/pvalue and detection in the contrast's own groups."])
    write(out / f"pairwise_contrasts_{sp}.tsv", pairs, header + [
        "# FILE: every pair of contrasts, on CREs tested in both (each contrast against its own control).",
        "# Fisher test background = CREs tested in both; BH across pairs. same_study = same lab/series."])
    write(summary_dir(sp) / f"study_table_{sp}.tsv", table, [
        f"# Study table ({sp}), one row per contrast used in summary_{sp}/global_cre_differential/.",
        "# Built by scripts/global_cre_differential.py from config/microglia_comparisons.tsv (control_group, exposure,",
        "# cell_population, age*), qc/qc_comparisons_<species>.tsv (qc_status after exclusions) and",
        "# config/microglia_rnaseq_comparisons.tsv (matched RNA-seq). Ages are age at injection / sampling.",
        "# 'acute' = single injection harvested hours later (2-18 h); none of the exposures here is chronic.",
        "# Strict QC (2026-12-06): FAIL libraries (reads < 10M, consensus FRiP < 0.1, TSS < 5) are never used; n_* are",
        "# biological replicates kept; qc_status DROPPED = < 2 kept in a group, not analysed."])
    plots(out, sp, stats, hist, pairs, ids, by)
    (out / "README.md").write_text(README.format(sp=sp, n_uni=len(uni), n=len(cfgs),
                                                 contrasts="\n".join(f"- `{c['comparison_id']}` ({c['category']}, {c['age']}): "
                                                                     f"{c['treatment']} vs {c['control']}" for c in cfgs)))
    return stats, pairs


README = """# global_cre_differential ({sp})

Made by `scripts/global_cre_differential.py config/microglia_comparisons.tsv` (PI request 2026-12-03).

**Why:** the earlier cross-condition step scored only the 211 tier-1 LPS marker CREs, built by combining two
LPS studies from different labs. Here every CRE detected in treatment or control is used, each contrast is
tested within its own study against its own control first, and contrasts are compared only afterwards.

## Method

1. **Within each contrast** (DESeq2, biological replicates, QC-failed samples excluded per
   `config/microglia_sample_exclusions.tsv`): all peaks called in any condition of that study, count filter
   (>= 10 reads in >= smaller-group-size samples), Wald test with **no |log2FC| threshold**, BH FDR.
   Only libraries passing the strict QC floor are used (reads >= 10M, consensus FRiP >= 0.1, TSS >= 5;
   `config/microglia_sample_exclusions.tsv`); contrasts with < 2 passing replicates per group are dropped.
   Results: `<dataset>/accessibility_wald/<contrast>/`. (The older `accessibility/` results test |log2FC| > 0.5,
   which makes p-values pile up near 1 and are not used here.)
2. **Global CRE universe**: {n_uni} CREs = merge of peaks called in the control or treatment group of any of the
   {n} contrasts. Each study peak maps to the global CRE it lies in; if several do, the one with the highest
   baseMean is used (chosen on counts, not on the result).
3. **Across contrasts**: Spearman rho of shrunk log2FC on CREs tested in both; overlap of opened (and closed)
   CREs by Fisher test against CREs tested in both (BH across pairs); CREs significant in opposite directions.
   Studies are never pooled; `same_study` marks pairs that share a lab and control design.

## Files

| File | Content |
|---|---|
| `contrast_stats_{sp}.tsv` | per contrast: study peaks, CREs tested (count filter), CREs with padj (independent filtering), pi0 (Storey, lambda 0.5; 1 = no signal), fraction p < 0.05, opened / closed at FDR < 0.05 and < 0.1, with |log2FC| > 1, and the older threshold-test counts |
| `pvalue_histograms_{sp}.tsv` / `.png` | Wald p-value distribution per contrast (20 bins); dashed line = pi0 x uniform. A flat histogram = no signal; a spike at 0 = real changes; a hump in the middle or a rise near 1 = model misfit |
| `global_cre_matrix_{sp}.tsv` | one row per global CRE: nearest protein-coding gene, n contrasts tested / opened / closed, which ones, and per contrast `log2FC_shrunk`, `padj`, `status` |
| `global_cre_long_{sp}.tsv` | the same in long form, with raw log2FC, p-value and whether the CRE was called in that contrast's own groups |
| `pairwise_contrasts_{sp}.tsv` | every pair of contrasts: CREs tested in both, rho, opened / closed overlap (counts, OR, p, BH), opposite-direction counts, direction concordance |
| `pairwise_rho_{sp}.png`, `pairwise_opened_OR_{sp}.png` | heatmaps of the pairwise table; black lines separate studies |

`status`: opened / closed (FDR < 0.05), ns, filtered_low_count (removed by the count filter),
filtered_independent (padj NA after independent filtering), not_in_study_peaks (no peak in that study).

The study table (control group, exposure dose / schedule / duration, age, cell population, QC, matched RNA)
is `../study_table_{sp}.tsv`. Within-study age x LPS and MIA x LPS interactions are in
`GSE208346_aging_LPS/within_study_interaction/` and `GSE201815_LPS_MIA/within_study_interaction/`.

## Contrasts

{contrasts}
"""


def study_table(sp, cfgs, stats, rna, qc, dropped=()):
    rows = []
    s = stats.set_index("comparison_id")
    for c in cfgs:
        cid = c["comparison_id"]
        r = rna[rna.atac_comparison_id == cid]
        q = qc.get(cid, {})
        rows.append({
            "comparison_id": cid, "study": c["study"], "category": c["category"],
            "treatment_group": c["treatment"], "control_group": c["control_group"],
            "exposure_dose_schedule_duration": c["exposure"], "age": c["age"], "age_note": c["age_note"],
            "cell_population": c["cell_population"],
            "n_control": q.get("n_control", c["n_control"]), "n_treatment": q.get("n_treatment", c["n_treatment"]),
            "qc_status": q.get("qc_status", "not assessed"), "qc_issues": q.get("qc_issues", ""),
            "matched_rnaseq": ";".join(f"{x.rna_comparison_id} ({x.control} vs {x.treatment})" for x in r.itertuples()) or "none",
            "CREs_tested": s.loc[cid, "tested_count_filter_passed"], "pi0": s.loc[cid, "pi0_storey"],
            "FDR05_opened": s.loc[cid, "FDR05_opened"], "FDR05_closed": s.loc[cid, "FDR05_closed"],
            "note": c["note"],
        })
    for c in dropped:   # strict QC rule: < 2 passing replicates in a group, not analysed
        q = qc.get(c["comparison_id"], {})
        rows.append({"comparison_id": c["comparison_id"], "study": c["study"], "category": c["category"],
                     "treatment_group": c["treatment"], "control_group": c["control_group"],
                     "exposure_dose_schedule_duration": c["exposure"], "age": c["age"], "age_note": c["age_note"],
                     "cell_population": c["cell_population"],
                     "n_control": q.get("n_control", ""), "n_treatment": q.get("n_treatment", ""),
                     "qc_status": "DROPPED", "qc_issues": q.get("qc_issues", ""),
                     "matched_rnaseq": ";".join(x.rna_comparison_id for x in rna[rna.atac_comparison_id == c["comparison_id"]].itertuples()) or "none",
                     "CREs_tested": "not analysed", "pi0": "", "FDR05_opened": "", "FDR05_closed": "", "note": c["note"]})
    return pd.DataFrame(rows)


def header_lines(sp, n_uni, cfgs):
    return [
        f"# Genome-wide differential accessibility, {sp} microglia ({len(cfgs)} contrasts, {n_uni} global CREs).",
        "# Made by scripts/global_cre_differential.py (PI request 2026-12-03). Each contrast is tested within its own",
        "# study against its own control (DESeq2 Wald, no |log2FC| threshold, BH FDR < 0.05), on every peak called in",
        "# any condition of that study; contrasts are compared only afterwards. Studies are never pooled.",
        "# Global CRE universe = merge of peaks called in the control or treatment group of any contrast below.",
        "# Contrasts: " + ", ".join(c["comparison_id"] for c in cfgs),
    ]


def write(path, df, header):
    with open(path, "w") as fh:
        fh.write("\n".join(header) + "\n")
        df.to_csv(fh, sep="\t", index=False, na_rep="NA")
    print("wrote", path)


def plots(out, sp, stats, hist, pairs, ids, by):
    n = len(ids)
    cols = 4
    rows_ = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows_, cols, figsize=(3.2 * cols, 2.4 * rows_), squeeze=False)
    s = stats.set_index("comparison_id")
    for ax, (_, h) in zip(axes.flat, hist.iterrows()):
        cid = h.comparison_id
        counts = h.drop("comparison_id").to_numpy(dtype=float)
        ax.bar(BINS[:-1], counts, width=0.05, align="edge", color="#4a6fa5", edgecolor="white", linewidth=0.3)
        ax.axhline(counts.sum() / 20 * s.loc[cid, "pi0_storey"], color="#c0392b", lw=0.8, ls="--")
        ax.set_title(f"{cid}\nn={s.loc[cid, 'tested_count_filter_passed']:,}  open {s.loc[cid, 'FDR05_opened']:,} / close {s.loc[cid, 'FDR05_closed']:,}",
                     fontsize=7)
        ax.tick_params(labelsize=6)
        ax.set_xlabel("Wald p", fontsize=6)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.suptitle(f"{sp}: p-value distributions (dashed = pi0 x uniform)", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / f"pvalue_histograms_{sp}.png", dpi=160)
    plt.close(fig)
    if n < 2:
        return
    for metric, fname, cmap, vmin, vmax in [("spearman_rho_log2FC_shrunk", "pairwise_rho", "RdBu_r", -0.6, 0.6),
                                            ("opened_overlap_OR", "pairwise_opened_OR", "viridis", 0, None)]:
        M = pd.DataFrame(np.nan, index=ids, columns=ids)
        for r in pairs.itertuples():
            v = getattr(r, metric)
            if metric.endswith("OR"):
                v = np.log2(v) if v and np.isfinite(v) and v > 0 else np.nan
            M.loc[r.contrast_A, r.contrast_B] = M.loc[r.contrast_B, r.contrast_A] = v
        fig, ax = plt.subplots(figsize=(0.45 * n + 3, 0.45 * n + 2))
        lim = np.nanmax(np.abs(M.values)) if vmax is None else vmax
        im = ax.imshow(M.values, cmap="RdBu_r" if metric.endswith("OR") else cmap,
                       vmin=-lim if metric.endswith("OR") else vmin, vmax=lim)
        ax.set_xticks(range(n), ids, rotation=90, fontsize=6)
        ax.set_yticks(range(n), ids, fontsize=6)
        for i in range(n):
            for j in range(n):
                if np.isfinite(M.values[i, j]):
                    ax.text(j, i, f"{M.values[i, j]:.2f}", ha="center", va="center", fontsize=4.5)
        studies = [by[i]["study"] for i in ids]
        for k in range(1, n):
            if studies[k] != studies[k - 1]:
                ax.axhline(k - 0.5, color="black", lw=0.5)
                ax.axvline(k - 0.5, color="black", lw=0.5)
        fig.colorbar(im, ax=ax, shrink=0.6, label="Spearman rho" if "rho" in metric else "log2 OR (opened overlap)")
        ax.set_title(f"{sp}: {'log2FC correlation' if 'rho' in metric else 'opened-CRE overlap'} on CREs tested in both"
                     "\n(black lines separate studies)", fontsize=8)
        fig.tight_layout()
        fig.savefig(out / f"{fname}_{sp}.png", dpi=160)
        plt.close(fig)


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    cfg_all = load_comparisons(sys.argv[1])
    rna = pd.read_csv(RNA_CONFIG, sep="\t", comment="#")
    for sp in SPECIES:
        cfgs = [c for c in cfg_all if c["species"] == sp and c["cre_level"] == "yes" and not EXCLUDE.search(c["comparison_id"])
                and (DB / c["dataset_folder"] / WALD / c["comparison_id"] / "peak_differential_accessibility.tsv").exists()]
        missing = [c["comparison_id"] for c in cfg_all if c["species"] == sp and c["cre_level"] == "yes"
                   and not EXCLUDE.search(c["comparison_id"]) and c not in cfgs]
        if missing:
            print(f"[{sp}] WARNING no {WALD} results for {missing}")
        if not cfgs:
            continue
        qf = DB / "qc" / f"qc_comparisons_{sp}.tsv"   # usable / n after the strict QC exclusions
        qc = pd.read_csv(qf, sep="\t", comment="#").set_index("comparison_id").to_dict("index") if qf.exists() else {}
        run_species(sp, cfgs, rna, qc, [c for c in cfg_all if c["comparison_id"] in missing])


if __name__ == "__main__":
    main()
