#!/usr/bin/env python3
"""Run tables and nf-core/rnaseq samplesheets for the microglia RNA-seq series.

  runs  <GSE>   -> runinfo/runs_<GSE>.tsv   (one row per SRR: gse, run, gsm, sample, title)
  sheet <GSE>   -> samplesheets/<GSE>_samplesheet.csv from the FASTQs actually downloaded

Inputs: runinfo/<GSE>_runinfo.csv (NCBI SRA runinfo) and runinfo/gsm_titles.tsv
(gse, gsm, title, library_strategy from GEO). Sample names are the GEO titles,
cleaned. Runs of the same GSM share a sample name, so nf-core merges them.
Paired vs single is taken from the files on disk, not from SRA metadata
(GSE271535 is labelled SINGLE but holds two mates per spot).
"""
import csv
import re
import sys
from pathlib import Path

RNASEQ_DIR = Path(__file__).resolve().parents[1]
RUNINFO = RNASEQ_DIR / "runinfo"
FASTQ = RNASEQ_DIR / "fastq"
SHEETS = RNASEQ_DIR / "samplesheets"


def clean_title(title):
    title = re.sub(r"\[[^\]]*\]", "", title).strip()
    return re.sub(r"[^A-Za-z0-9]+", "_", title).strip("_")


def load_titles(gse):
    titles = {}
    with open(RUNINFO / "gsm_titles.tsv") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if row[0] == gse and row[3] == "RNA-Seq":
                titles[row[1]] = row[2]
    if not titles:
        sys.exit(f"no RNA-Seq samples for {gse} in gsm_titles.tsv")
    return titles


def write_runs(gse):
    titles = load_titles(gse)
    rows = []
    with open(RUNINFO / f"{gse}_runinfo.csv") as fh:
        for r in csv.DictReader(fh):
            if r.get("Run", "").startswith("SRR") and r["SampleName"] in titles:
                title = titles[r["SampleName"]]
                rows.append([gse, r["Run"], r["SampleName"], clean_title(title), title])
    names = {}
    for _, _, gsm, sample, _ in rows:
        if names.setdefault(sample, gsm) != gsm:
            sys.exit(f"sample name {sample} maps to two GSMs ({names[sample]}, {gsm})")
    missing = set(titles) - {r[2] for r in rows}
    if missing:
        sys.exit(f"GSMs without runs in runinfo: {sorted(missing)}")
    out = RUNINFO / f"runs_{gse}.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gse", "run", "gsm", "sample", "title"])
        w.writerows(sorted(rows, key=lambda x: (x[3], x[1])))
    print(f"{out}: {len(rows)} runs, {len(names)} samples")


def write_sheet(gse):
    runs_file = RUNINFO / f"runs_{gse}.tsv"
    with open(runs_file) as fh:
        runs = list(csv.DictReader(fh, delimiter="\t"))
    fq_dir = FASTQ / gse
    out_rows, problems = [], []
    for r in runs:
        srr = r["run"]
        r1, r2 = fq_dir / f"{srr}_1.fastq.gz", fq_dir / f"{srr}_2.fastq.gz"
        single = fq_dir / f"{srr}.fastq.gz"
        # sratoolkit 3.x writes single-end runs as <SRR>_1.fastq.gz even with --split-files
        if r1.exists() and r2.exists():
            out_rows.append([r["sample"], r1, r2, "auto"])
        elif r1.exists() != single.exists():
            out_rows.append([r["sample"], r1 if r1.exists() else single, "", "auto"])
        else:
            problems.append(srr)
    if problems:
        sys.exit(f"{len(problems)} runs missing or incomplete FASTQs: {problems[:10]}")
    layouts = {}
    for sample, _, fq2, _ in out_rows:
        layouts.setdefault(sample, set()).add("PE" if fq2 else "SE")
    mixed = [s for s, v in layouts.items() if len(v) > 1]
    if mixed:
        sys.exit(f"samples mixing single- and paired-end runs: {mixed}")
    SHEETS.mkdir(exist_ok=True)
    out = SHEETS / f"{gse}_samplesheet.csv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["sample", "fastq_1", "fastq_2", "strandedness"])
        w.writerows(out_rows)
    n_pe = sum(1 for v in layouts.values() if v == {"PE"})
    print(f"{out}: {len(out_rows)} runs, {len(layouts)} samples ({n_pe} paired-end)")


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in {"runs", "sheet"}:
        sys.exit(__doc__)
    {"runs": write_runs, "sheet": write_sheet}[sys.argv[1]](sys.argv[2])
