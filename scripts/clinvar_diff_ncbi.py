"""Compare ClinVar records changed at NCBI after the gnomAD-embedded release (2026-10-11) against our local copy.
Usage: python -I clinvar_diff_ncbi.py <HHT_work dir> <start YYYY/MM/DD> <end YYYY/MM/DD>. Output: data/refresh_2026-12-09/clinvar_ncbi_diff.json"""
import json, sys, time, urllib.request, urllib.parse
from pathlib import Path
W=Path(sys.argv[1]); START,END=sys.argv[2],sys.argv[3]  # YYYY/MM/DD (day after the release in the local copy .. today)
out=W/"data"/f"refresh_{END.replace('/','-')}"; out.mkdir(exist_ok=True)
old=json.load(open(W/"data"/"clinvar_hht_genes.json"))
def get(u):
    for i in range(3):
        try: return json.load(urllib.request.urlopen(u,timeout=60))
        except Exception as e: time.sleep(3)
    raise
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
res={}
for g in ["ENG","ACVRL1","SMAD4","GDF2"]:
    oldmap={v["clinvar_variation_id"]:v for v in old[g]["variants"]}
    term=urllib.parse.quote(f"{g}[gene] AND {START}:{END}[mdat]")
    ids=get(f"{E}esearch.fcgi?db=clinvar&term={term}&retmax=1000&retmode=json")["esearchresult"]["idlist"]
    rows=[]
    for i in range(0,len(ids),100):
        d=get(f"{E}esummary.fcgi?db=clinvar&id={','.join(ids[i:i+100])}&retmode=json")["result"]
        for u in d["uids"]:
            r=d[u]; gc=r.get("germline_classification",{})
            rows.append({"id":u,"title":r.get("title"),"new_class":gc.get("description"),"review":gc.get("review_status"),"last_eval":gc.get("last_evaluated"),
                         "old_class":(oldmap.get(u) or {}).get("clinical_significance"),"in_old":u in oldmap})
        time.sleep(0.5)
    res[g]=rows; print(g,len(rows),"in_old",sum(r["in_old"] for r in rows),"class changed",sum(1 for r in rows if r["in_old"] and r["old_class"]!=r["new_class"]),"not in old",sum(not r["in_old"] for r in rows))
json.dump(res,open(out/"clinvar_ncbi_diff.json","w"),ensure_ascii=False)
