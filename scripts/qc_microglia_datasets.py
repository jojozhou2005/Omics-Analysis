#!/usr/bin/env python3
"""ATAC QC for every sample and comparison in the microglia comparisons config.

Collects the pipeline's per-sample QC metrics (batch/Microglia/<batch_dir>/qc/metrics/), adds the
fraction of reads in the study's consensus peaks (featureCounts summary of the DESeq2 input) and
within-/between-group Spearman correlation (qc/metrics/correlation/pairwise.tsv, all_samples rows),
then flags samples and comparisons against the thresholds in THRESHOLDS. Human and mouse are
written to separate files.

Outputs (deliverables/microglia_repressor_loss_CREs/qc/):
  qc_samples_{mouse,human}.tsv       one row per sample used in >= 1 comparison
  qc_comparisons_{mouse,human}.tsv   one row per comparison: per-group summaries, balance, flags
  config/microglia_sample_exclusions.tsv   rewritten every run: every FAIL sample (strict rule, 2026-12-06)

Strict rule (user decision 2026-12-06): only libraries that pass the hard floor are analysed. A sample FAILs
if mapped reads < 10M, FRiP on the study's consensus peak set (the counts DESeq2 uses) < 0.1, or TSS
enrichment < 5. Every FAIL sample is excluded, with no exception; a comparison left with < 2 biological
replicates in a group is dropped (usable = no). WARN flags are informational only.

Usage: qc_microglia_datasets.py <comparisons.tsv>
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import DB, ROOT, counts_dir, da_dir, load_comparisons, read_tsv  # noqa: E402

BATCH_ROOT = ROOT / "batch/Microglia"
OUTDIR = DB / "qc"
EXCLUSIONS = ROOT / "config/microglia_sample_exclusions.tsv"  # QC-failed samples dropped before DESeq2


def load_exclusions():
    """{run_accession} listed in config/microglia_sample_exclusions.tsv ('#' lines are comments)."""
    if not EXCLUSIONS.exists():
        return set()
    lines = [l for l in EXCLUSIONS.read_text().splitlines() if l and not l.startswith("#")]
    return {row["run_accession"] for row in csv.DictReader(lines, delimiter="\t")}

# Hard floor (FAIL -> excluded) chosen by the user 2026-12-06 (option B): reads 10M, consensus FRiP 0.1, TSS 5.
# FRiP is measured on the study peak set DESeq2 counts on (falls back to the sample's own peaks if missing).
# WARN thresholds follow ENCODE "ideal" values and do not exclude anything.
THRESHOLDS = {
    "mapped_reads_fail": 10e6, "mapped_reads_warn": 25e6,
    "frip_fail": 0.1, "frip_warn": 0.2,
    "tss_fail": {"mm10": 5, "hg38": 5}, "tss_warn": {"mm10": 10, "hg38": 7},
    "dup_warn": 0.5,
    "rho_within_warn": 0.8,
    "depth_ratio_warn": 2.0,
    "peaks_ratio_warn": 1.5,
}


def header_lines(what):
    t = THRESHOLDS
    return [
        f"FILE: {what}",
        "ATAC QC of the microglia comparisons. Made by scripts/qc_microglia_datasets.py from the pipeline's qc/metrics files.",
        "mapped_reads = reads in the MAPQ-filtered BAM; frip = fraction of reads in the sample's own MACS2 broad peaks; "
        "frip_consensus = featureCounts Assigned / total on the study's merged peak set used for DESeq2; "
        "tss_enrichment = ENCODE/Greenleaf TSS enrichment; dup_rate = fastp duplication estimate (informational).",
        "rho = Spearman correlation of binned coverage (deepTools multiBamSummary, all_samples), within = same condition, "
        "between = control vs treatment of the comparison.",
        f"Sample flags: FAIL if mapped_reads < {t['mapped_reads_fail']:.0e}, frip_consensus < {t['frip_fail']}, "
        f"tss < {t['tss_fail']['mm10']} (mm10) / {t['tss_fail']['hg38']} (hg38); WARN if mapped_reads < "
        f"{t['mapped_reads_warn']:.0e}, frip < {t['frip_warn']}, tss < {t['tss_warn']['mm10']} (mm10) / "
        f"{t['tss_warn']['hg38']} (hg38), dup_rate > {t['dup_warn']}, or min within-condition rho < {t['rho_within_warn']}.",
        f"Comparison flags add: n < 2 per group, median depth ratio treatment/control > {t['depth_ratio_warn']} (either way), "
        f"condition peak-count ratio > {t['peaks_ratio_warn']} (either way), and peaks dropped by the DESeq2 count filter.",
        "Strict exclusion (2026-12-06): every FAIL sample is excluded (excluded_from_deseq2 = yes) and written to "
        "config/microglia_sample_exclusions.tsv; comparison rows summarise only the samples kept, and a comparison "
        "with < 2 kept replicates in a group has usable = no and is not analysed.",
        "Thresholds follow ENCODE ATAC standards (FRiP > 0.2 acceptable, > 0.3 ideal; mm10 TSS < 10 concerning, hg38 < 5) "
        "and are guides, not hard rules: pooled 10x pseudobulk and sorted-nuclei libraries differ.",
    ]


def write(path, rows, fields, what):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        for line in header_lines(what):
            handle.write(f"# {line}\n")
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def one_row(path):
    rows = read_tsv(path) if path.exists() else []
    return rows[0] if rows else {}


def slug(name):
    """Condition name as the correlation step writes it (non-alphanumerics -> _)."""
    return "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in name)


def consensus_frip(cfg):
    """{run: Assigned / total} from the featureCounts summary of the study's DESeq2 input."""
    path = counts_dir(cfg) / "peak_counts.txt.summary"
    if not path.exists():
        return {}
    with open(path) as handle:
        head = next(handle).rstrip("\n").split("\t")
        runs = [Path(h).name.replace(".sorted.bam", "") for h in head[1:]]
        assigned, total = [0] * len(runs), [0] * len(runs)
        for line in handle:
            f = line.rstrip("\n").split("\t")
            vals = [int(x) for x in f[1:]]
            total = [a + b for a, b in zip(total, vals)]
            if f[0] == "Assigned":
                assigned = vals
    return {r: a / t for r, a, t in zip(runs, assigned, total) if t}


def correlations(batch):
    """{frozenset({a, b}): rho} from the all_samples rows of pairwise.tsv."""
    path = batch / "qc/metrics/correlation/pairwise.tsv"
    if not path.exists():
        return {}
    return {frozenset((r["sample_a"], r["sample_b"])): float(r["spearman"])
            for r in read_tsv(path) if r["group"] == "all_samples"}


def deseq_summary(cfg):
    path = da_dir(cfg) / "deseq2_summary.txt"
    if not path.exists():
        return {}
    return dict(line.rstrip("\n").split("=", 1) for line in open(path) if "=" in line)


def condition_peaks(batch, condition):
    return fnum(one_row(batch / "qc/metrics/per_condition" / f"{condition}.peaks.tsv").get("n_peaks_broad"))


def sample_flags(s, genome, rho_within):
    t, fails, warns = THRESHOLDS, [], []
    reads, tss, dup = s["mapped_reads"], s["tss_enrichment"], s["dup_rate"]
    frip = s["frip_consensus"] if s["frip_consensus"] is not None else s["frip"]
    if reads is not None:
        (fails if reads < t["mapped_reads_fail"] else warns if reads < t["mapped_reads_warn"] else []).append(
            f"reads {reads / 1e6:.1f}M")
    if frip is not None:
        (fails if frip < t["frip_fail"] else warns if frip < t["frip_warn"] else []).append(f"FRiP {frip:.2f}")
    if tss is not None:
        (fails if tss < t["tss_fail"][genome] else warns if tss < t["tss_warn"][genome] else []).append(f"TSS {tss:.1f}")
    if dup is not None and dup > t["dup_warn"]:
        warns.append(f"dup {dup:.2f}")
    if rho_within is not None and rho_within < t["rho_within_warn"]:
        warns.append(f"rho_within {rho_within:.2f}")
    status = "FAIL" if fails else "WARN" if warns else "PASS"
    return status, "; ".join(fails + warns)


def fmt(v, digits=3):
    return "" if v is None else round(v, digits)


def main():
    comps = load_comparisons(Path(sys.argv[1]))
    excluded = load_exclusions()
    sheets, metrics, cfrip, rhos = {}, {}, {}, {}
    used = defaultdict(list)  # (batch_dir, run) -> [comparison ids]
    for c in comps:
        b = c["batch_dir"]
        if b not in sheets:
            batch = BATCH_ROOT / b
            sheets[b] = read_tsv(batch / "samples.tsv")
            rhos[b] = correlations(batch)
        cfrip.setdefault((b, c["study"]), {}).update(consensus_frip(c))
        for r in sheets[b]:
            if r["condition"] in c["control"].split("+") + c["treatment"].split("+"):
                used[(b, r["run_accession"])].append(c)

    samples = {}
    for (b, run), cs in used.items():
        batch = BATCH_ROOT / b
        sheet = next(r for r in sheets[b] if r["run_accession"] == run)
        ps = batch / "qc/metrics/per_sample"
        seq, align, atac = one_row(ps / f"{run}.seq.tsv"), one_row(ps / f"{run}.align.tsv"), one_row(ps / f"{run}.atac.tsv")
        same = [r["run_accession"] for r in sheets[b] if r["condition"] == sheet["condition"] and r["run_accession"] != run]
        within = [rhos[b][frozenset((run, o))] for o in same if frozenset((run, o)) in rhos[b]]
        s = {
            "study": cs[0]["study"], "run_accession": run, "gsm": sheet.get("gsm", ""), "condition": sheet["condition"],
            "used_in": ",".join(sorted({c["comparison_id"] for c in cs})),
            "age": " | ".join(sorted({c["age"] for c in cs})), "species": cs[0]["species"], "genome": cs[0]["genome"],
            "reads_raw": fnum(seq.get("reads_before")), "reads_after_fastp": fnum(seq.get("reads_after")),
            "mapped_reads": fnum(align.get("mapped_reads")), "pct_chrM": fnum(align.get("pct_chrM")),
            "dup_rate": fnum(seq.get("fastp_dup_rate")), "n_peaks": fnum(atac.get("n_peaks_broad")),
            "frip": fnum(atac.get("frip")), "frip_consensus": cfrip[(b, cs[0]["study"])].get(run),
            "tss_enrichment": fnum(atac.get("tss_enrichment_score")),
            "nf_fragment_peak_bp": fnum(atac.get("nf_fragment_peak_bp")), "pct_lt_100bp": fnum(atac.get("pct_lt_100bp")),
            "pct_100_200bp": fnum(atac.get("pct_100_200bp")), "pct_200_400bp": fnum(atac.get("pct_200_400bp")),
            "rho_within_min": min(within) if within else None, "n_replicates_in_condition": len(same) + 1,
        }
        s["alignment_rate"] = s["mapped_reads"] / s["reads_after_fastp"] if s["mapped_reads"] and s["reads_after_fastp"] else None
        s["qc_status"], s["qc_issues"] = sample_flags(s, s["genome"], s["rho_within_min"])
        s["excluded_from_deseq2"] = "yes" if s["qc_status"] == "FAIL" else "no"
        samples[(b, run)] = s

    comp_rows = []
    for c in comps:
        b, batch = c["batch_dir"], BATCH_ROOT / c["batch_dir"]
        everyone = {g: [samples[(b, r["run_accession"])] for r in sheets[b] if r["condition"] in c[g].split("+")]
                    for g in ("control", "treatment")}
        groups = {g: [x for x in ss if x["excluded_from_deseq2"] == "no"] for g, ss in everyone.items()}
        row = {"comparison_id": c["comparison_id"], "species": c["species"], "category": c["category"],
               "study": c["study"], "age": c["age"], "control": c["control"], "treatment": c["treatment"]}
        issues = []
        for g, ss in groups.items():
            row[f"n_runs_{g}"] = len(ss)
            row[f"n_excluded_{g}"] = len(everyone[g]) - len(ss)
            row[f"n_{g}"] = len({s["gsm"] or s["run_accession"] for s in ss})
            for key, label in [("mapped_reads", "reads"), ("frip", "frip"), ("frip_consensus", "frip_consensus"),
                               ("tss_enrichment", "tss")]:
                vals = [s[key] for s in ss if s[key] is not None]
                row[f"median_{label}_{g}"] = fmt(median(vals)) if vals else ""
                row[f"min_{label}_{g}"] = fmt(min(vals)) if vals else ""
            row[f"n_fail_{g}"] = sum(s["qc_status"] == "FAIL" for s in ss)
            row[f"n_warn_{g}"] = sum(s["qc_status"] == "WARN" for s in ss)
            row[f"condition_peaks_{g}"] = fmt(sum(condition_peaks(batch, x) or 0 for x in c[g].split("+")), 0)
            if row[f"n_{g}"] < 2:
                issues.append(f"n={row[f'n_{g}']} {g}")
            if row[f"n_fail_{g}"]:
                issues.append(f"{row[f'n_fail_{g}']} FAIL sample(s) in {g}")
        within = [rhos[b][frozenset((a["run_accession"], o["run_accession"]))] for ss in groups.values()
                  for i, a in enumerate(ss) for o in ss[i + 1:] if frozenset((a["run_accession"], o["run_accession"])) in rhos[b]]
        between = [rhos[b][frozenset((a["run_accession"], o["run_accession"]))] for a in groups["control"]
                   for o in groups["treatment"] if frozenset((a["run_accession"], o["run_accession"])) in rhos[b]]
        row["median_rho_within"] = fmt(median(within)) if within else ""
        row["median_rho_between"] = fmt(median(between)) if between else ""
        if within and min(within) < THRESHOLDS["rho_within_warn"]:
            issues.append(f"min rho_within {min(within):.2f}")
        if within and between and median(between) >= median(within):
            issues.append("between-group rho >= within-group rho")
        dc, dt = row["median_reads_control"], row["median_reads_treatment"]
        if dc and dt:
            row["depth_ratio_treatment_vs_control"] = fmt(dt / dc, 2)
            if max(dt / dc, dc / dt) > THRESHOLDS["depth_ratio_warn"]:
                issues.append(f"depth ratio {dt / dc:.2f}")
        pc, pt = row["condition_peaks_control"], row["condition_peaks_treatment"]
        if pc and pt:
            row["peaks_ratio_treatment_vs_control"] = fmt(pt / pc, 2)
            if max(pt / pc, pc / pt) > THRESHOLDS["peaks_ratio_warn"]:
                issues.append(f"condition peak ratio {pt / pc:.2f}")
        ds = deseq_summary(c)
        row.update({k: ds.get(k, "") for k in ("peaks_input", "peaks_tested", "padj_lt_0.05_up", "padj_lt_0.05_down")})
        if ds.get("peaks_input") and ds.get("peaks_tested"):
            frac = int(ds["peaks_tested"]) / int(ds["peaks_input"])
            row["fraction_peaks_tested"] = fmt(frac)
            if frac < 0.8:
                issues.append(f"only {frac:.0%} of study peaks pass the count filter")
        row["usable"] = "yes" if row["n_control"] >= 2 and row["n_treatment"] >= 2 else "no"
        if row["usable"] == "no":
            issues.insert(0, "DROPPED: < 2 passing replicates in a group")
        row["qc_status"] = "FAIL" if row["usable"] == "no" else "WARN" if issues else "PASS"
        row["qc_issues"] = "; ".join(issues)
        comp_rows.append(row)

    s_fields = ["study", "run_accession", "gsm", "condition", "used_in", "age", "genome", "qc_status", "qc_issues",
                "excluded_from_deseq2",
                "reads_raw", "reads_after_fastp", "mapped_reads", "alignment_rate", "pct_chrM", "dup_rate", "n_peaks",
                "frip", "frip_consensus", "tss_enrichment", "nf_fragment_peak_bp", "pct_lt_100bp", "pct_100_200bp",
                "pct_200_400bp", "rho_within_min", "n_replicates_in_condition"]
    c_fields = ["comparison_id", "category", "study", "age", "control", "treatment", "usable", "qc_status", "qc_issues",
                "n_control", "n_treatment", "n_runs_control", "n_runs_treatment", "n_excluded_control",
                "n_excluded_treatment"]
    for label in ("reads", "frip", "frip_consensus", "tss"):
        c_fields += [f"{m}_{label}_{g}" for m in ("median", "min") for g in ("control", "treatment")]
    c_fields += ["n_fail_control", "n_fail_treatment", "n_warn_control", "n_warn_treatment", "median_rho_within",
                 "median_rho_between", "depth_ratio_treatment_vs_control", "condition_peaks_control",
                 "condition_peaks_treatment", "peaks_ratio_treatment_vs_control", "peaks_input", "peaks_tested",
                 "fraction_peaks_tested", "padj_lt_0.05_up", "padj_lt_0.05_down"]
    for sp in ("mouse", "human"):
        srows = sorted((s for s in samples.values() if s["species"] == sp), key=lambda s: (s["study"], s["condition"], s["run_accession"]))
        for s in srows:
            for k, v in s.items():
                if isinstance(v, float):
                    s[k] = int(v) if k.startswith("reads") or k in ("mapped_reads", "n_peaks", "nf_fragment_peak_bp") else round(v, 4)
        crows = [r for r in comp_rows if r["species"] == sp]
        write(OUTDIR / f"qc_samples_{sp}.tsv", srows, s_fields, f"one row per {sp} sample used in >= 1 comparison.")
        write(OUTDIR / f"qc_comparisons_{sp}.tsv", crows, c_fields, f"one row per {sp} comparison: per-group QC summary and flags.")
        if sp == "mouse":
            write_exclusions([s for s in samples.values() if s["qc_status"] == "FAIL"])
        print(f"{sp}: {len(srows)} samples ({sum(s['qc_status'] == 'FAIL' for s in srows)} FAIL, "
              f"{sum(s['qc_status'] == 'WARN' for s in srows)} WARN); {len(crows)} comparisons")


def write_exclusions(failed):
    """Rewrite config/microglia_sample_exclusions.tsv: every FAIL sample, all species (strict rule)."""
    failed = sorted(failed, key=lambda s: (s["study"], s["condition"], s["run_accession"]))
    with open(EXCLUSIONS, "w") as fh:
        fh.write("# Samples excluded from all analyses. Written by scripts/qc_microglia_datasets.py; do not edit by hand.\n"
                 "# Strict rule (user decision 2026-12-06): a library FAILs if mapped reads < 10M, FRiP on the study's\n"
                 "# consensus peak set < 0.1, or TSS enrichment < 5, and every FAIL library is excluded, no exceptions.\n"
                 "# A comparison left with < 2 biological replicates in a group is dropped (qc_comparisons_*.tsv usable = no).\n"
                 "# Previous rule (2026-11-03, kept FAIL samples when a group had < 2 others): *.bak_20261206.\n")
        fh.write("study\trun_accession\tgsm\tcondition\tqc_issues\n")
        for s in failed:
            fh.write(f"{s['study']}\t{s['run_accession']}\t{s['gsm']}\t{s['condition']}\t{s['qc_issues']}\n")
    print(f"wrote {EXCLUSIONS} ({len(failed)} samples)")


if __name__ == "__main__":
    main()
