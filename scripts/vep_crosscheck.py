"""Cross-check our own coordinate->residue mapping against Ensembl VEP (REST, GRCh38).

Sends ONLY public ClinVar/gnomAD-style variant coordinates (chrom pos ref alt) from
data/missense_all_mapped.json. No personal or family data. Output: data/vep_crosscheck/.

For each record we compare (residue position, reference aa, alternate aa) from our mapping with the
VEP result on the SAME transcript we used (ENG ENST00000373203, ACVRL1 ENST00000388922,
SMAD4 ENST00000342988, GDF2 ENST00000581492).
"""
import csv, json, sys, time, urllib.request, urllib.error
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "vep_crosscheck"
OUT.mkdir(parents=True, exist_ok=True)
TX = {"ENG": "ENST00000373203", "ACVRL1": "ENST00000388922", "SMAD4": "ENST00000342988", "GDF2": "ENST00000581492"}
SERVER = "https://rest.ensembl.org"
HDR = {"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "hht-vep-crosscheck/1.0"}


def call(path, payload=None):
    for attempt in range(6):
        req = urllib.request.Request(SERVER + path, data=None if payload is None else json.dumps(payload).encode(),
                                     headers=HDR, method="GET" if payload is None else "POST")
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code in (429, 503):
                wait = float(e.headers.get("Retry-After", 5)) + 1
                print(f"HTTP {e.code}; waiting {wait}s", flush=True); time.sleep(wait); continue
            print("HTTP error", e.code, e.read()[:300]); raise
        except urllib.error.URLError as e:
            print("URL error", e, flush=True); time.sleep(5)
    raise SystemExit("giving up after retries")


rows = json.load(open(ROOT / "data" / "missense_all_mapped.json", encoding="utf-8"))
info = call("/info/data/")
rel = info.get("releases")
ping = call("/info/software/")
print("Ensembl data release(s):", rel, "software:", ping, flush=True)

def vcf(r):
    c, p, ref, alt = r["variant_id"].split("-")
    return f"{c} {p} . {ref} {alt} . . ."

res = {}
BATCH = 150
for i in range(0, len(rows), BATCH):
    chunk = rows[i:i + BATCH]
    out = call("/vep/human/region", {"variants": [vcf(r) for r in chunk], "hgvs": 1})
    for o in out:
        res[o["input"]] = o
    print(f"batch {i // BATCH + 1}/{(len(rows) + BATCH - 1) // BATCH}: {len(out)} results", flush=True)
    time.sleep(1.2)

recs = []
for r in rows:
    o = res.get(vcf(r))
    tx = TX[r["gene"]]
    tc = [t for t in (o or {}).get("transcript_consequences", []) if t.get("transcript_id") == tx]
    rec = {"gene": r["gene"], "variant_id": r["variant_id"], "mnv": bool(r.get("mnv")), "our": f"{r['ref']}{r['pos']}{r['alt']}",
           "clin": r["clin"], "stars": r["stars"]}
    if not tc:
        rec.update(vep="", vep_consequence="NO_TRANSCRIPT_RESULT", status="no_vep_result")
    else:
        t = tc[0]
        aa = t.get("amino_acids", "")
        ps, pe = t.get("protein_start"), t.get("protein_end")
        rec.update(vep_consequence=",".join(t.get("consequence_terms", [])), vep_aa=aa, vep_pos=f"{ps}-{pe}",
                   vep_hgvsp=t.get("hgvsp", ""))
        ra, aa2 = (aa.split("/") + [""])[:2] if "/" in aa else ("", "")
        if r.get("mnv"):
            ok = ps is not None and ps <= r["pos"] <= (pe or ps) and "missense_variant" in rec["vep_consequence"]
            rec["status"] = "match" if ok else "MISMATCH"
        else:
            ok = (ps == r["pos"] and ra == r["ref"] and aa2 == r["alt"] and "missense_variant" in rec["vep_consequence"])
            rec["status"] = "match" if ok else "MISMATCH"
    recs.append(rec)

fields = ["gene", "variant_id", "mnv", "our", "clin", "stars", "vep_consequence", "vep_aa", "vep_pos", "vep_hgvsp", "status"]
with open(OUT / "vep_crosscheck.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore"); w.writeheader(); w.writerows(recs)

from collections import Counter
summ = {"n": len(recs), "ensembl_releases": rel, "by_status": Counter(r["status"] for r in recs),
        "by_gene_status": {g: dict(Counter(r["status"] for r in recs if r["gene"] == g)) for g in TX},
        "mnv_status": dict(Counter(r["status"] for r in recs if r["mnv"]))}
summ["by_status"] = dict(summ["by_status"])
json.dump(summ, open(OUT / "vep_crosscheck_summary.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps(summ, indent=1, ensure_ascii=False))


# ---- Reverse check (completeness): does VEP call a missense on OUR transcript for any ClinVar record we did NOT map? ----
cv = json.load(open(ROOT / "data" / "refresh_2026-12-09" / "clinvar_hht_genes_refreshed.json", encoding="utf-8"))
mapped_ids = {(r["gene"], r["variant_id"]) for r in rows}
others = []
for g, blk in cv.items():
    for v in blk["variants"]:
        if (g, v["variant_id"]) in mapped_ids or len(v["variant_id"].split("-")) != 4:
            continue
        others.append((g, v))
print("ClinVar records not in our missense set:", len(others), flush=True)
res2 = {}
def vcf2(v):
    c, p, ref, alt = v["variant_id"].split("-"); return f"{c} {p} . {ref} {alt} . . ."
for i in range(0, len(others), BATCH):
    chunk = others[i:i + BATCH]
    out = call("/vep/human/region", {"variants": [vcf2(v) for _, v in chunk]})
    for o in out:
        res2[o["input"]] = o
    print(f"reverse batch {i // BATCH + 1}/{(len(others) + BATCH - 1) // BATCH}", flush=True)
    time.sleep(1.2)
missed = []
for g, v in others:
    o = res2.get(vcf2(v))
    for t in (o or {}).get("transcript_consequences", []):
        if t.get("transcript_id") == TX[g] and "missense_variant" in t.get("consequence_terms", []):
            missed.append({"gene": g, "variant_id": v["variant_id"], "clin": v["clinical_significance"], "stars": v["gold_stars"],
                           "our_major_consequence": v["major_consequence"], "vep_aa": t.get("amino_acids"), "vep_pos": t.get("protein_start"),
                           "vep_consequence": ",".join(t["consequence_terms"])})
with open(OUT / "vep_reverse_missed_missense.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["gene", "variant_id", "clin", "stars", "our_major_consequence", "vep_aa", "vep_pos", "vep_consequence"])
    w.writeheader(); w.writerows(missed)
rev = {"clinvar_records_checked": len(others), "vep_missense_on_our_transcript_but_not_in_our_set": len(missed),
       "by_gene": dict(Counter(m["gene"] for m in missed)),
       "by_clinvar_class": dict(Counter(m["clin"] for m in missed))}
json.dump(rev, open(OUT / "vep_reverse_summary.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps(rev, indent=1, ensure_ascii=False))
