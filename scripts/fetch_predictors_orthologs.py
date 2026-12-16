"""Fetch (a) gnomAD v4 in-silico predictors (REVEL, CADD, phyloP...) for every gnomAD variant in the 4 genes,
and (b) Ensembl Compara orthologue protein alignments (aligned to the human canonical protein).
Outputs: data/gnomad_v4_predictors.json, data/ensembl_orthologs_<gene>.json
Usage: python -I fetch_predictors_orthologs.py <HHT_work dir>
"""
import json, sys, time, urllib.request
from pathlib import Path

W = Path(sys.argv[1]); D = W / "data"
gn = json.load(open(D / "gnomad_v4_variants.json"))


def post(q):
    req = urllib.request.Request("https://gnomad.broadinstitute.org/api", data=json.dumps({"query": q}).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.load(r)


pred = {}
for g in ["ENG", "ACVRL1", "SMAD4", "GDF2"]:
    d = post('{ gene(gene_symbol: "%s", reference_genome: GRCh38) { variants(dataset: gnomad_r4) '
             '{ variant_id in_silico_predictors { id value } } } }' % g)
    for v in d["data"]["gene"]["variants"]:
        pred[v["variant_id"]] = {p["id"]: p["value"] for p in v["in_silico_predictors"] or []}
    print(g, "predictor rows", len(d["data"]["gene"]["variants"])); time.sleep(2)
json.dump(pred, open(D / "gnomad_v4_predictors.json", "w"))

for g in ["ENG", "ACVRL1", "SMAD4", "GDF2"]:
    url = (f"https://rest.ensembl.org/homology/id/human/{gn[g]['gene_id']}?type=orthologues;sequence=protein;"
           "aligned=1;format=full;content-type=application/json")
    with urllib.request.urlopen(url, timeout=300) as r:
        d = json.load(r)
    hs = d["data"][0]["homologies"]
    keep = [dict(species=h["target"]["species"], type=h["type"], taxonomy_level=h["taxonomy_level"],
                 perc_id=h["target"]["perc_id"], src_protein=h["source"]["protein_id"],
                 src_aln=h["source"]["align_seq"], tgt_aln=h["target"]["align_seq"]) for h in hs]
    json.dump(keep, open(D / f"ensembl_orthologs_{g}.json", "w"))
    print(g, "orthologs", len(keep), "one2one", sum(k["type"] == "ortholog_one2one" for k in keep),
          "source proteins", {k["src_protein"] for k in keep})
    time.sleep(1)
