#!/usr/bin/env python3
"""Fetch GEO sample titles + SRA run info for one RNA-seq series, keeping only the GSMs a comparison needs.

Usage: fetch_geo_rnaseq_metadata.py <GSE> '<title regex>'
  - GEO sample titles (acc.cgi text export) -> rows appended to runinfo/gsm_titles.tsv
    (gse, gsm, title, library_strategy) for GSMs whose title matches the regex (re.search);
    existing rows of that GSE are replaced.
  - SRA run info for the series' BioProject (NCBI eutils) -> runinfo/<GSE>_runinfo.csv
Then: build_rnaseq_samplesheet.py runs <GSE>, download_rnaseq_fastq.qsub, build_rnaseq_samplesheet.py sheet <GSE>.
ENA is unreachable from SCC (SSL), so everything comes from NCBI.
"""
import csv
import io
import re
import sys
import time
import urllib.request
from pathlib import Path

RUNINFO = Path(__file__).resolve().parents[1] / "runinfo"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view=brief"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode("utf-8", "replace").replace("\r", "")
        except Exception as e:  # noqa: BLE001
            if i == tries - 1:
                raise
            print(f"retry {url}: {e}", file=sys.stderr)
            time.sleep(5)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    gse, pattern = sys.argv[1], re.compile(sys.argv[2])
    series = get(GEO.format(acc=gse, targ="self"))
    bioproject = re.search(r"bioproject/(PRJNA\d+)", series).group(1)
    samples, cur = [], None
    for line in get(GEO.format(acc=gse, targ="gsm")).splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip()}
            samples.append(cur)
        elif cur is not None and line.startswith("!Sample_title"):
            cur["title"] = line.split("=", 1)[1].strip()
        elif cur is not None and line.startswith("!Sample_library_strategy"):
            cur["strategy"] = line.split("=", 1)[1].strip()
    keep = [s for s in samples if pattern.search(s["title"]) and s.get("strategy") == "RNA-Seq"]
    if not keep:
        sys.exit(f"{gse}: no RNA-Seq sample title matches {pattern.pattern}")
    titles = RUNINFO / "gsm_titles.tsv"
    old = [r for r in csv.reader(open(titles), delimiter="\t") if r and r[0] != gse] if titles.exists() else []
    with open(titles, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerows(old + [[gse, s["gsm"], s["title"], s["strategy"]] for s in keep])
    ids = re.findall(r"<Id>(\d+)</Id>", get(f"{EUTILS}esearch.fcgi?db=sra&term={bioproject}[BioProject]&retmax=10000"))
    runinfo = ""
    for i in range(0, len(ids), 200):
        chunk = get(f"{EUTILS}efetch.fcgi?db=sra&id={','.join(ids[i:i + 200])}&rettype=runinfo&retmode=text")
        lines = [l for l in chunk.splitlines() if l.strip()]
        runinfo += "\n".join(lines if not runinfo else lines[1:]) + "\n"
        time.sleep(0.5)
    (RUNINFO / f"{gse}_runinfo.csv").write_text(runinfo)
    rows = list(csv.DictReader(io.StringIO(runinfo)))
    kept_gsm = {s["gsm"] for s in keep}
    n_runs = sum(r.get("SampleName") in kept_gsm for r in rows)
    print(f"{gse} ({bioproject}): {len(keep)}/{len(samples)} GSMs kept, {n_runs} runs; "
          f"layouts {sorted({r['LibraryLayout'] for r in rows if r.get('SampleName') in kept_gsm})}")
    for s in keep:
        print(f"   {s['gsm']}  {s['title']}")


if __name__ == "__main__":
    main()
