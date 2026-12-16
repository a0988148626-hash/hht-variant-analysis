"""Fetch gnomAD v4 (gnomad_r4, GRCh38) variants for the four HHT genes via the public GraphQL API.
Saves data/gnomad_v4_variants.json (raw per gene). Usage: python -I fetch_gnomad_v4.py <HHT_work dir>
"""
import json, sys, time, urllib.request
from pathlib import Path

W = Path(sys.argv[1])
Q = """{ gene(gene_symbol: "%s", reference_genome: GRCh38) { gene_id canonical_transcript_id
  variants(dataset: gnomad_r4) { variant_id pos ref alt consequence hgvsp transcript_id flags
    exome { ac an filters faf95 { popmax popmax_population } }
    genome { ac an filters faf95 { popmax popmax_population } }
    joint { ac an filters fafmax { faf95_max faf95_max_gen_anc } } } } }"""
out = {}
for g in ["ENG", "ACVRL1", "SMAD4", "GDF2"]:
    req = urllib.request.Request("https://gnomad.broadinstitute.org/api", data=json.dumps({"query": Q % g}).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        d = json.load(r)
    if "errors" in d:
        raise SystemExit(d["errors"])
    out[g] = d["data"]["gene"]
    print(g, out[g]["canonical_transcript_id"], len(out[g]["variants"]),
          sum(v["consequence"] == "missense_variant" for v in out[g]["variants"]))
    time.sleep(2)
out["_meta"] = {"dataset": "gnomad_r4", "fetched": time.strftime("%Y-%m-%d"), "source": "https://gnomad.broadinstitute.org/api"}
json.dump(out, open(W / "data" / "gnomad_v4_variants.json", "w"))
