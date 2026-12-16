"""Re-run the missense pipeline on a ClinVar refresh (NCBI E-utilities records changed after the gnomAD-embedded release 2026-10-11).
Works in a temp copy; delivered data/ is untouched. Outputs -> data/refresh_2026-12-09/.
Steps: overlay class changes + append new SNV missense records (variant_id from canonical SPDI) -> map (cell_19 logic) ->
pipeline_v3 -> pipeline_v4 -> aim1_consensus. Usage: python -I refresh_rerun.py <HHT_work dir> <refresh_YYYY-MM-DD folder name>"""
import json, re, shutil, subprocess, sys, tempfile, urllib.request, time
from pathlib import Path
W=Path(sys.argv[1]); R=W/"data"/sys.argv[2]  # folder produced by clinvar_diff_ncbi.py, e.g. refresh_2026-12-09
diff=json.load(open(R/"clinvar_ncbi_diff.json")); old=json.load(open(W/"data"/"clinvar_hht_genes.json")); tx=json.load(open(W/"data"/"transcripts.json"))
STARS={"criteria provided, single submitter":1,"criteria provided, multiple submitters, no conflicts":2,"criteria provided, conflicting classifications":1,"reviewed by expert panel":3,"practice guideline":4}
def norm(c): return "Conflicting classifications of pathogenicity" if c.startswith("Conflicting") else c
# fetch SPDI for new records
ids=[r["id"] for g in diff for r in diff[g] if not r["in_old"]]
spdi={}
for i in range(0,len(ids),100):
    d=json.load(urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id="+",".join(ids[i:i+100])+"&retmode=json",timeout=60))["result"]
    for u in d["uids"]:
        vs=d[u].get("variation_set") or []
        spdi[u]=(vs[0].get("canonical_spdi") if vs else None, d[u].get("molecular_consequence_list"))
    time.sleep(0.5)
new=json.loads(json.dumps(old)); stat={"class_changed":0,"added":0,"skipped_nonSNV":0}; log=[]
for g,rows in diff.items():
    byid={v["clinvar_variation_id"]:v for v in new[g]["variants"]}
    for r in rows:
        nc=norm(r["new_class"] or ""); st=STARS.get(r["review"] or "",0)
        if r["in_old"]:
            v=byid[r["id"]]
            if v["clinical_significance"]!=nc:
                log.append((g,r["id"],r["title"],v["clinical_significance"],nc)); v["clinical_significance"]=nc; v["gold_stars"]=st; v["review_status"]=r["review"]; stat["class_changed"]+=1
        else:
            s,mc=spdi[r["id"]]
            m=re.match(r"NC_0000(\d+)\.\d+:(\d+):([ACGT]):([ACGT])$",s or "")
            if not m or not re.search(r"p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}\)",r["title"] or ""): stat["skipped_nonSNV"]+=1; continue
            c,p,ref,alt=int(m[1]),int(m[2])+1,m[3],m[4]
            new[g]["variants"].append(dict(variant_id=f"{c}-{p}-{ref}-{alt}",clinvar_variation_id=r["id"],clinical_significance=nc,gold_stars=st,review_status=r["review"],
                major_consequence="missense_variant",pos=p,transcript_id=tx[g]["tid"],in_gnomad=False,new_since_gnomad_release=True)); stat["added"]+=1
print(stat)
T=Path(tempfile.mkdtemp(prefix="refW_"))
for d in ["data","structures","scripts"]: shutil.copytree(W/d,T/d,ignore=shutil.ignore_patterns("refresh_*","_pre_*"))
json.dump(new,open(T/"data"/"clinvar_hht_genes.json","w"))
# cell_19 logic as a script (paths adapted)
src=open(W/"scripts"/"notebook_cells"/"cell_19.py").read()
src=src.replace('open("clinvar_hht_genes.json")','open(r"%s")'%(T/"data"/"clinvar_hht_genes.json")).replace('open("transcripts.json")','open(r"%s")'%(T/"data"/"transcripts.json")).replace('open("pfam_domains.json")','open(r"%s")'%(T/"data"/"pfam_domains.json"))
src=src.replace('f"alphafold/{f}.pdb"','"%s/structures/alphafold/"%s+f+".pdb"'%(T.as_posix(),"")).replace('open("missense_all_mapped.json","w")','open(r"%s","w")'%(T/"data"/"missense_all_mapped.json"))
(T/"map19.py").write_text(src,encoding="utf-8")
subprocess.run([sys.executable,"-I",str(T/"map19.py")],check=True)
# carry over the earlier MNV rows (notebook cells 28/29 patch, flagged mnv) with refreshed classes; no new MNVs were mapped in this refresh
mp=T/"data"/"missense_all_mapped.json"; rows=json.load(open(mp)); cvmap={v["clinvar_variation_id"]:v for g in new for v in new[g]["variants"]}
for r in json.load(open(W/"data"/"missense_all_mapped.json")):
    if r.get("mnv"):
        v=cvmap.get(r["cv"]); 
        if v: r["clin"]=v["clinical_significance"]; r["stars"]=v["gold_stars"]
        rows.append(r)
json.dump(rows,open(mp,"w"))
for p in ["pipeline_v3.py","pipeline_v4.py","aim1_consensus.py"]:
    subprocess.run([sys.executable,"-I",str(T/"scripts"/p),str(T)],check=True,stdout=subprocess.DEVNULL)
for sub in ["v3","v4","consensus"]:
    shutil.copytree(T/"data"/sub,R/sub,dirs_exist_ok=True)
shutil.copy(T/"data"/"missense_all_mapped.json",R/"missense_all_mapped_refreshed.json"); json.dump(new,open(R/"clinvar_hht_genes_refreshed.json","w"))
json.dump(dict(stat=stat,class_changes=log),open(R/"refresh_log.json","w"),ensure_ascii=False,indent=1)
shutil.rmtree(T); print("done")
