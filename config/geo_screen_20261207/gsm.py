import urllib.request,re,time,sys,json
out={}
for gse in sys.argv[1:]:
    t=urllib.request.urlopen(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief",timeout=120).read().decode(errors="replace")
    ss=[]
    for blk in t.split("^SAMPLE = ")[1:]:
        g=blk.split("\n")[0].strip()
        f=lambda k:[m.strip() for m in re.findall(rf"!Sample_{k} = (.*)",blk)]
        ss.append(dict(gsm=g,title=f("title")[0],strategy=";".join(f("library_strategy")),org=";".join(f("organism_ch1")),src=";".join(f("source_name_ch1")),ch=" | ".join(f("characteristics_ch1")),srx=";".join(x for x in f("relation") if "SRX" in x)[-12:], series=";".join(f("series_id"))))
    out[gse]=ss; time.sleep(0.5)
json.dump(out,open("gsm_"+"_".join(sys.argv[1:3])+".json","w"))
for gse,ss in out.items():
    a=[s for s in ss if "ATAC" in s["strategy"].upper() or "ATAC" in s["title"].upper()]
    print(f"### {gse}  ATAC GSMs={len(a)} / all={len(ss)}")
    for s in a: print(f"  {s['gsm']}\t{s['title'][:70]}\t{s['src'][:40]}\t{s['ch'][:230]}")
