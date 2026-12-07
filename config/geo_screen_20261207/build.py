import json,re,glob,collections,urllib.request,urllib.parse,time,xml.etree.ElementTree as ET,sys,os
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
gsmd={}
for f in glob.glob("gsm_*.json"):
    for gse,ss in json.load(open(f)).items():
        for s in ss: gsmd[s["gsm"]]=(gse,s)
sra=collections.defaultdict(list)
for x in json.load(open("sra.json")):
    if x["gsm"]: sra[x["gsm"]].append(x)
def runs_for(gsm):
    if gsm in sra: return sra[gsm]
    for i in range(5):
        try:
            ids=json.load(urllib.request.urlopen(E+"esearch.fcgi?"+urllib.parse.urlencode(dict(db="sra",term=gsm,retmode="json",tool="geo_search")),timeout=60))["esearchresult"]["idlist"]
            x=urllib.request.urlopen(E+"esummary.fcgi?"+urllib.parse.urlencode(dict(db="sra",id=",".join(ids),tool="geo_search")),timeout=60).read(); break
        except Exception: time.sleep(5)
    out=[]
    for ds in ET.fromstring(x).findall("DocSum"):
        it={e.get("Name"):(e.text or "") for e in ds.findall("Item")}
        lay="PAIRED" if "<PAIRED" in it["ExpXml"] else "SINGLE"
        for r,sp in re.findall(r'acc="(SRR\d+)"[^>]*total_spots="(\d*)"',it["Runs"]): out.append(dict(srr=r,spots=sp,layout=lay,gsm=gsm))
    time.sleep(0.5); return out
STUDIES=json.load(open("studies.json"))
rows_all={}
for st in STUDIES:
    gse=st["gse"]; conds=st["conditions"]  # ordered list [name, regex]
    pairs=st["contrasts"]  # [ctrl, trt]
    members=collections.defaultdict(list)
    for g,(gs,s) in sorted(gsmd.items()):
        if gs!=gse or not ("ATAC" in s["strategy"].upper() or "ATAC" in s["title"].upper()): continue
        hit=[c for c,rx in conds if re.search(rx,s["title"])]
        if len(hit)>1: sys.exit(f"ambiguous {g} {s['title']} {hit}")
        if hit: members[hit[0]].append(g)
    rows=[]
    for c,_ in conds:
        for rep,g in enumerate(members[c],1):
            codes=[]
            for p,(a,b) in enumerate(pairs,1):
                if c==a: codes.append(f"{p}-1-{rep}")
                if c==b: codes.append(f"{p}-2-{rep}")
            rr=runs_for(g)
            if not rr: sys.exit(f"no runs {g}")
            for r in rr:
                rows.append(dict(run_accession=r["srr"],condition=c,replicate=rep,gsm=g,study_id=gse,contrast_code=",".join(codes),srr=r["srr"],condition_slug=re.sub(r"[^A-Za-z0-9]+","_",c).strip("_"),participates_in_contrast="true" if codes else "false",_layout=r["layout"],_spots=r["spots"],_title=gsmd[g][1]["title"]))
    rows_all[gse]=rows
    print(gse, {c:len(members[c]) for c,_ in conds}, "runs",len(rows), collections.Counter(r["_layout"] for r in rows))
json.dump(rows_all,open("rows.json","w"),indent=0)
