import json, time, urllib.request, urllib.parse, sys
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(u, **p):
    p.update(tool="geo_search", retmode="json")
    for i in range(4):
        try: return json.load(urllib.request.urlopen(E+u+"?"+urllib.parse.urlencode(p), timeout=60))
        except Exception as e: time.sleep(2)
    raise SystemExit("fail "+u)
q='(microglia[All Fields] OR microglial[All Fields]) AND ("ATAC-seq"[All Fields] OR ATAC[All Fields] OR "chromatin accessibility"[All Fields]) AND gse[Entry Type] AND ("Mus musculus"[Organism] OR "Homo sapiens"[Organism])'
ids=get("esearch.fcgi", db="gds", term=q, retmax=1000)["esearchresult"]["idlist"]
print(len(ids), file=sys.stderr)
out=[]
for i in range(0,len(ids),150):
    r=get("esummary.fcgi", db="gds", id=",".join(ids[i:i+150]))["result"]
    for k in r["uids"]:
        d=r[k]; out.append(dict(gse=d["accession"], taxon=d["taxon"], n=d["n_samples"], gdstype=d["gdstype"], pdat=d["pdat"], title=d["title"], summary=d["summary"], pmids=d.get("pubmedids",[])))
    time.sleep(0.4)
json.dump(out, open("gds.json","w"))
