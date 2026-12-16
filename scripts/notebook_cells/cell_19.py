import json, collections, numpy as np
res=json.load(open("clinvar_hht_genes.json")); tx=json.load(open("transcripts.json")); dom=json.load(open("pfam_domains.json"))
comp=str.maketrans("ACGT","TGCA")
bases="TCAG"; aas="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:aas[16*i+4*j+k] for i,a in enumerate(bases) for j,b in enumerate(bases) for k,c in enumerate(bases)}
AFseq={}
three={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
AFid={"ENG":"AF-P17813-F1","ACVRL1":"AF-P37023-F1","SMAD4":"AF-Q13485-F1","GDF2":"Q9UK05"}
for g,f in AFid.items():
    s={}
    for l in open(f"alphafold/{f}.pdb"):
        if l.startswith("ATOM") and l[12:16].strip()=="CA": s[int(l[22:26])]=three[l[17:20]]
    AFseq[g]="".join(s[i] for i in sorted(s))
    print(g,"Ensembl prot == UniProt/AF seq:", tx[g]["prot"].rstrip("*")==AFseq[g])
def segs(g):
    t=tx[g]; a,b=t["tr"]["start"],t["tr"]["end"]
    ex=[(max(s,a),min(e,b)) for s,e in t["exons"] if e>=a and s<=b]
    return sorted(ex,reverse=(t["strand"]==-1))
def cdsidx(g,pos):
    off=0
    for s,e in segs(g):
        if s<=pos<=e: return off+((pos-s) if tx[g]["strand"]==1 else (e-pos))
        off+=e-s+1
    return None
rows=[]; stat=collections.Counter()
for g,r in res.items():
    for v in r["variants"]:
        if v["major_consequence"]!="missense_variant": continue
        c,p,ref,alt=v["variant_id"].split("-")
        if len(ref)!=1 or len(alt)!=1 or v["transcript_id"]!=tx[g]["tid"]: stat[g,"skip"]+=1; continue
        i=cdsidx(g,int(p))
        if i is None: stat[g,"notcds"]+=1; continue
        if tx[g]["strand"]==-1: ref,alt=ref.translate(comp),alt.translate(comp)
        cds=tx[g]["cds"]
        if cds[i]!=ref: stat[g,"refmismatch"]+=1; continue
        k=i//3; cod=cds[3*k:3*k+3]; mut=cod[:i%3]+alt+cod[i%3+1:]
        a0,a1=CT[cod],CT[mut]
        if a0!=AFseq[g][k] or a1 in("*",a0): stat[g,"aamismatch_or_syn"]+=1; continue
        rows.append(dict(gene=g,variant_id=v["variant_id"],pos=k+1,ref=a0,alt=a1,clin=v["clinical_significance"],stars=v["gold_stars"],cv=v["clinvar_variation_id"])); stat[g,"ok"]+=1
print(sorted(stat.items()))
json.dump(rows,open("missense_all_mapped.json","w"))
print(collections.Counter((r["gene"],r["clin"]) for r in rows if r["gene"]=="ENG").most_common(4))
