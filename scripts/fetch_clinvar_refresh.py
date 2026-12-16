"""Refresh ClinVar records for the 4 HHT genes via gnomAD GraphQL (clinvar_variants). Writes data/refresh_2026-12-09/clinvar_hht_genes_new.json
Usage: python -I fetch_clinvar_refresh.py <HHT_work dir>"""
import json, sys, time, urllib.request
from pathlib import Path
W = Path(sys.argv[1]); out_dir = W/"data"/"refresh_2026-12-09"; out_dir.mkdir(exist_ok=True)
old = json.load(open(W/"data"/"clinvar_hht_genes.json"))
Q = """{ gene(gene_id: "%s", reference_genome: GRCh38) { clinvar_variants { variant_id clinvar_variation_id clinical_significance gold_stars review_status major_consequence pos transcript_id in_gnomad } } meta { clinvar_release_date } }"""
out = {}
for g in ["ENG","ACVRL1","SMAD4","GDF2"]:
    gid = old[g]["gene_id"]
    req = urllib.request.Request("https://gnomad.broadinstitute.org/api", data=json.dumps({"query": Q % gid}).encode(), headers={"Content-Type":"application/json"})
    d = json.load(urllib.request.urlopen(req, timeout=300))
    if "errors" in d: print(g, d["errors"]); 
    out[g] = {"gene_id": gid, "symbol": g, "variants": d["data"]["gene"]["clinvar_variants"], "clinvar_release_date": d["data"]["meta"]["clinvar_release_date"]}
    out[g]["n_variants"] = len(out[g]["variants"]); print(g, out[g]["n_variants"], out[g]["clinvar_release_date"]); time.sleep(2)
json.dump(out, open(out_dir/"clinvar_hht_genes_new.json","w"))
