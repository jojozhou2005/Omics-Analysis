import json, time, urllib.request, urllib.parse, re, sys, xml.etree.ElementTree as ET
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(u, js=True, **p):
    p.update(tool="geo_search")
    if js: p["retmode"]="json"
    for i in range(5):
        try:
            r=urllib.request.urlopen(E+u, data=urllib.parse.urlencode(p).encode(), timeout=120).read()
            return json.loads(r) if js else r
        except Exception as e: time.sleep(3)
    raise SystemExit("fail")
q='"ATAC-seq"[Strategy] AND (microglia[All Fields] OR microglial[All Fields] OR iMGL[All Fields]) AND ("Mus musculus"[Organism] OR "Homo sapiens"[Organism])'
ids=get("esearch.fcgi", db="sra", term=q, retmax=10000)["esearchresult"]["idlist"]
print("sra hits",len(ids),file=sys.stderr)
rows=[]
for i in range(0,len(ids),300):
    x=get("esummary.fcgi", js=False, db="sra", id=",".join(ids[i:i+300]))
    for ds in ET.fromstring(x).findall("DocSum"):
        it={e.get("Name"):(e.text or "") for e in ds.findall("Item")}
        ex=it.get("ExpXml",""); runs=it.get("Runs","")
        title=re.search(r'<Title>(.*?)</Title>',ex); org=re.search(r'ScientificName="([^"]+)"',ex)
        gsm=re.search(r'(GSM\d+)',ex); bp=re.search(r'<Bioproject>(\w+)</Bioproject>',ex)
        lay="PAIRED" if "<PAIRED" in ex else "SINGLE"
        for r in re.findall(r'acc="(SRR\d+)"[^>]*total_spots="(\d*)"',runs):
            rows.append(dict(srr=r[0],spots=r[1],title=title.group(1) if title else "",org=org.group(1) if org else "",gsm=gsm.group(1) if gsm else "",bioproject=bp.group(1) if bp else "",layout=lay))
    time.sleep(0.4)
json.dump(rows,open("sra.json","w")); print(len(rows),file=sys.stderr)
