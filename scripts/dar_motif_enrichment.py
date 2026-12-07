#!/usr/bin/env python3
"""Motif enrichment in differentially accessible regions (DARs), per comparison.

For one study: reads which JASPAR motifs TOBIAS found in each peak (BINDetect beds/*_all.bed),
stratifies peaks by GC content (quintiles) x promoter/distal, and for every CRE-level comparison
of that study tests each motif for enrichment in opened DARs vs stable peaks (and closed vs stable)
with a Mantel-Haenszel odds ratio and CMH test; BH-adjusted across motifs.

Also writes, for curated repressor motifs, every opened DAR containing the motif.

Usage: dar_motif_enrichment.py <comparisons.tsv> <study>
Reads <dataset_folder>/accessibility/<comparison>/; writes <dataset_folder>/motif_enrichment/
<comparison>_motif_enrichment.tsv and <comparison>_repressor_opened_CREs.tsv (layout: microglia_config.py)
"""

import bisect
import csv
import glob
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_repressor_cre_table import GTF, load_tss, nearest  # noqa: E402
from microglia_config import da_dir, enrichment_dir, load_comparisons  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BATCH_ROOT = ROOT / "batch/Microglia"
REFS = ROOT / "fixed_pipeline/refs"
CURATION = [ROOT / "config/curation/manuscript_repressor_curation.tsv", ROOT / "config/curation/repressor_tf_curation.tsv"]
PADJ = 0.05


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def curated_repressors():
    symbols = {"EHF"}
    for path in CURATION:
        symbols.update(r["symbol"].upper() for r in read_tsv(path))
    return symbols


def motif_symbols(name):
    return {part.upper() for part in name.split("::")}


def peak_features(peaks, genome, workdir):
    """GC fraction and promoter flag (overlaps TSS +/- 2 kb) for each peak, via bedtools."""
    bed = workdir / "peaks.bed"
    with open(bed, "w") as handle:
        for chrom, start, end in peaks:
            handle.write(f"{chrom}\t{start}\t{end}\n")
    fasta = REFS / genome / f"{genome}.fa"
    nuc = subprocess.run(["bedtools", "nuc", "-fi", str(fasta), "-bed", str(bed)],
                         check=True, capture_output=True, text=True).stdout.splitlines()[1:]
    gc = {(f[0], int(f[1]), int(f[2])): float(f[4]) for f in (line.split("\t") for line in nuc)}
    prom = subprocess.run(["bedtools", "intersect", "-u", "-a", str(bed), "-b", str(REFS / genome / f"{genome}.tss_2kb.bed")],
                          check=True, capture_output=True, text=True).stdout.splitlines()
    promoter = {(f[0], int(f[1]), int(f[2])) for f in (line.split("\t") for line in prom)}
    return gc, promoter


def mantel_haenszel(tables):
    """tables: list of (a, b, c, d) = (case&motif, case&no motif, bg&motif, bg&no motif).
    Returns (MH odds ratio, CMH p-value with continuity correction)."""
    num = den = sum_a = sum_e = sum_v = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n < 2:
            continue
        num += a * d / n
        den += b * c / n
        r1, c1 = a + b, a + c
        sum_a += a
        sum_e += r1 * c1 / n
        sum_v += r1 * (n - r1) * c1 * (n - c1) / (n * n * (n - 1))
    odds = num / den if den else float("inf") if num else float("nan")
    if sum_v <= 0:
        return odds, 1.0
    chi2 = (max(abs(sum_a - sum_e) - 0.5, 0)) ** 2 / sum_v
    return odds, math.erfc(math.sqrt(chi2 / 2))


def bh(pvalues):
    n = len(pvalues)
    order = sorted(range(n), key=lambda i: pvalues[i])
    q, running = [0.0] * n, 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * n / rank)
        q[i] = running
    return q


def main():
    config, study = Path(sys.argv[1]), sys.argv[2]
    comps = [c for c in load_comparisons(config) if c["study"] == study and c["cre_level"] == "yes"]
    if not comps:
        sys.exit(f"no CRE-level comparisons for {study}")
    outdir = enrichment_dir(comps[0])
    outdir.mkdir(parents=True, exist_ok=True)
    genome = comps[0]["genome"]
    workdir = outdir / f".work_{study}"
    workdir.mkdir(exist_ok=True)

    # Motif presence per peak. Motif scanning is identical across BINDetect runs of one study.
    bind_dir = BATCH_ROOT / comps[0]["batch_dir"] / comps[0]["bindetect_dir"]
    peak_index, peaks = {}, []
    motif_peaks, motif_names = {}, {}
    beds = sorted(glob.glob(str(bind_dir / "*" / "beds" / "*_all.bed")))
    for path in beds:
        motif_dir = Path(path).parent.parent.name
        motif_id = motif_dir.rsplit("_", 1)[1]
        motif_names[motif_id] = motif_dir.rsplit("_", 1)[0]
        present = set()
        with open(path) as handle:
            for line in handle:
                f = line.split("\t", 10)
                key = (f[6], int(f[7]), int(f[8]))
                idx = peak_index.get(key)
                if idx is None:
                    idx = peak_index[key] = len(peaks)
                    peaks.append(key)
                present.add(idx)
        motif_peaks[motif_id] = present
    print(f"{study}: {len(beds)} motifs, {len(peaks)} peaks with at least one motif site", flush=True)

    # Peaks without any motif site still belong to the background: add every tested peak.
    for comp in comps:
        for row in read_tsv(da_dir(comp) / "peak_differential_accessibility.tsv"):
            chrom, rng = row["peak_id"].rsplit(":", 1)
            start, end = rng.split("-")
            key = (chrom, int(start), int(end))
            if key not in peak_index:
                peak_index[key] = len(peaks)
                peaks.append(key)

    gc, promoter = peak_features(peaks, genome, workdir)
    gcs = sorted(gc.values())
    cuts = [gcs[int(len(gcs) * q / 5)] for q in (1, 2, 3, 4)]
    stratum = [bisect.bisect_right(cuts, gc[p]) * 2 + (p in promoter) for p in peaks]

    repressors = curated_repressors()
    repressor_motifs = {m for m, name in motif_names.items() if motif_symbols(name) & repressors}
    tss = load_tss(GTF[genome])

    for comp in comps:
        cid = comp["comparison_id"]
        cls, da_by_idx = {}, {}
        for row in read_tsv(da_dir(comp) / "peak_differential_accessibility.tsv"):
            chrom, rng = row["peak_id"].rsplit(":", 1)
            start, end = rng.split("-")
            idx = peak_index[(chrom, int(start), int(end))]
            da_by_idx[idx] = row
            if row["padj"] in ("", "NA"):
                continue
            sig = float(row["padj"]) < PADJ
            cls[idx] = ("opened" if float(row["log2FC"]) > 0 else "closed") if sig else "stable"
        groups = defaultdict(lambda: defaultdict(int))  # (class, stratum) -> count
        for idx, c in cls.items():
            groups[c][stratum[idx]] += 1
        n_open, n_closed = sum(groups["opened"].values()), sum(groups["closed"].values())

        rows = []
        for motif_id, present in motif_peaks.items():
            with_motif = defaultdict(lambda: defaultdict(int))
            for idx in present:
                c = cls.get(idx)
                if c:
                    with_motif[c][stratum[idx]] += 1
            row = {"comparison": cid, "age": comp.get("age", ""), "motif_id": motif_id, "motif_name": motif_names[motif_id],
                   "curated_repressor": motif_id in repressor_motifs}
            for case in ("opened", "closed"):
                tables = []
                for s in range(10):
                    a, n_case = with_motif[case][s], groups[case][s]
                    c_, n_bg = with_motif["stable"][s], groups["stable"][s]
                    tables.append((a, n_case - a, c_, n_bg - c_))
                odds, p = mantel_haenszel(tables)
                hits, total = sum(t[0] for t in tables), sum(t[0] + t[1] for t in tables)
                bg_hits, bg_total = sum(t[2] for t in tables), sum(t[2] + t[3] for t in tables)
                row.update({f"{case}_with_motif": hits, f"{case}_total": total,
                            f"{case}_fraction": round(hits / total, 4) if total else "",
                            "stable_fraction": round(bg_hits / bg_total, 4) if bg_total else "",
                            f"{case}_OR_MH": round(odds, 4) if math.isfinite(odds) else "NA",
                            f"{case}_p": p})
            rows.append(row)
        for case in ("opened", "closed"):
            qs = bh([r[f"{case}_p"] for r in rows])
            for r, q in zip(rows, qs):
                r[f"{case}_q"] = f"{q:.3g}"
                r[f"{case}_p"] = f"{r[f'{case}_p']:.3g}"
        rows.sort(key=lambda r: float(r["opened_q"]))
        write_tsv(outdir / f"{cid}_motif_enrichment.tsv", rows,
                  ["comparison", "age", "motif_id", "motif_name", "curated_repressor",
                   "opened_with_motif", "opened_total", "opened_fraction", "stable_fraction", "opened_OR_MH", "opened_p", "opened_q",
                   "closed_with_motif", "closed_total", "closed_fraction", "closed_OR_MH", "closed_p", "closed_q"])

        # Opened DARs carrying a curated repressor motif: candidate CREs for "loss of repression".
        cands = []
        for motif_id in sorted(repressor_motifs):
            for idx in motif_peaks[motif_id]:
                if cls.get(idx) != "opened":
                    continue
                chrom, start, end = peaks[idx]
                center = (start + end) // 2
                gene, _, dist = nearest(chrom, center, tss["protein_coding"])
                da = da_by_idx[idx]
                cands.append({"comparison": cid, "age": comp.get("age", ""), "motif_id": motif_id, "motif_name": motif_names[motif_id],
                              "peak_id": f"{chrom}:{start}-{end}", "chr": chrom, "start": start, "end": end,
                              "log2FC": da["log2FC"], "padj": da["padj"], "baseMean": da["baseMean"],
                              "gc": round(gc[peaks[idx]], 3), "promoter": peaks[idx] in promoter,
                              "nearest_protein_coding_gene": gene, "distance_to_pc_TSS_bp": dist})
        cands.sort(key=lambda r: (r["motif_name"], -float(r["log2FC"])))
        write_tsv(outdir / f"{cid}_repressor_opened_CREs.tsv", cands,
                  list(cands[0].keys()) if cands else ["comparison"])
        top = ", ".join(f"{r['motif_name']}({r['opened_OR_MH']})" for r in rows[:5])
        print(f"  {cid}: opened={n_open} closed={n_closed}; top opened-enriched: {top}; "
              f"repressor-motif opened CREs={len(cands)}", flush=True)


if __name__ == "__main__":
    main()
