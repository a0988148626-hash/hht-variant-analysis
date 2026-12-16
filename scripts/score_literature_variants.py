"""Score missense variants reported in the literature but absent from ClinVar with the unchanged v3/v4 models (2026-12-08).

Method: copy data/, structures/, scripts/ to a temporary work dir, append the variants to data/missense_all_mapped.json
with clin = "Literature only (not in ClinVar)" (label None -> never used for training, group "Other" -> never picked
for Aim 1), run pipeline_v3.py then pipeline_v4.py there, check that every existing row is unchanged, and write the
new rows to data/literature_variants_scored.json. The delivered data/v3, data/v4 outputs are not touched.
Variant IDs (GRCh38) from Ensembl VEP REST (HGVS input) and checked with map_multibase_variants.map_var.
Usage: python -I score_literature_variants.py <HHT_work dir>
"""
import json, shutil, subprocess, sys, tempfile
from pathlib import Path

W = Path(sys.argv[1])
LIT = [
    dict(gene="ACVRL1", variant_id="12-51916194-C-G", pos=403, ref="L", alt="V", hgvs="NM_000020.3:c.1207C>G",
         source="Beijing TongRen family F20, Mol Genet Genomic Med 2019, PMID 31400083 (reported as novel VUS)"),
    dict(gene="ENG", variant_id="9-127824434-T-A", pos=335, ref="Q", alt="L", hgvs="NM_001114753.3:c.1004A>T",
         source="West China Hospital, 3 unrelated families, Zhonghua Yi Xue Yi Chuan Xue Za Zhi 2013, PMID 23568730"),
]
sys.path.insert(0, str(W / "scripts"))
from map_multibase_variants import map_var  # noqa: E402

tr = json.load(open(W / "data" / "transcripts.json"))
for v in LIT:
    assert map_var(tr[v["gene"]], v["variant_id"]) == [(v["pos"], v["ref"], v["alt"])], v

T = Path(tempfile.mkdtemp(prefix="litW_"))
for d in ["data", "structures", "scripts"]:
    shutil.copytree(W / d, T / d)
f = T / "data" / "missense_all_mapped.json"
rows = json.load(open(f))
rows += [dict(gene=v["gene"], variant_id=v["variant_id"], pos=v["pos"], ref=v["ref"], alt=v["alt"],
              clin="Literature only (not in ClinVar)", stars=0, cv="") for v in LIT]
json.dump(rows, open(f, "w"))
for p in ["pipeline_v3.py", "pipeline_v4.py"]:
    subprocess.run([sys.executable, "-I", str(T / "scripts" / p), str(T)], check=True, stdout=subprocess.DEVNULL)

for v in ["v3", "v4"]:
    a = {(r["gene"], r["variant_id"]): r for r in json.load(open(W / "data" / v / "missense_scored_groups.json"))}
    b = {(r["gene"], r["variant_id"]): r for r in json.load(open(T / "data" / v / "missense_scored_groups.json"))}
    assert all(abs(a[k]["p_lof_like"] - b[k]["p_lof_like"]) < 1e-9 and a[k]["tier"] == b[k]["tier"] for k in a), v

new = {(r["gene"], r["variant_id"]): r for r in json.load(open(T / "data" / "v4" / "missense_scored_groups.json"))}
out = []
for v in LIT:
    r = new[(v["gene"], v["variant_id"])]
    out.append({**v, **{k: r[k] for k in ["p_lof_like_v3", "p_lof_like", "p_calibrated", "cons_ref_frac", "alt_seen_frac",
                                           "gnomad_faf95_max", "group"]}})
json.dump(out, open(W / "data" / "literature_variants_scored.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
shutil.rmtree(T)
for o in out:
    print(o["gene"], o["ref"] + str(o["pos"]) + o["alt"], "v3 %.3f v4 %.3f cal %.3f cons %.3f" %
          (o["p_lof_like_v3"], o["p_lof_like"], o["p_calibrated"], o["cons_ref_frac"]))
