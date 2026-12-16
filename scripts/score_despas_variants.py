"""Re-score the 8 SMAD4 missense variants tested by Despas 2025 (doi:10.1136/jmg-2025-110797) with the current models (v3, v4, v5 M0/M1/M3/M4).
Variants absent from ClinVar are appended (label None, never trained) to a temp copy of data/; delivered data/ untouched.
Output: data/v5/despas_rescored.json. Usage: python -I score_despas_variants.py <HHT_work dir>"""
import json, shutil, subprocess, sys, tempfile
from pathlib import Path
W = Path(sys.argv[1]); T = Path(tempfile.mkdtemp(prefix="despW_"))
for d in ["data", "structures", "scripts"]: shutil.copytree(W/d, T/d, ignore=shutil.ignore_patterns("refresh_*", "_pre_*", "v4_faf*"))
V = ["W101C", "C127F", "D351G", "D351N", "D351V", "R361C", "R361P", "W524L"]
f = T/"data"/"missense_all_mapped.json"; rows = json.load(open(f))
have = {(r["gene"], r["pos"], r["alt"]): r for r in rows if r["gene"] == "SMAD4"}
extra = []
for v in V:
    ref, pos, alt = v[0], int(v[1:-1]), v[-1]
    if ("SMAD4", pos, alt) in have: continue
    extra.append(dict(gene="SMAD4", variant_id=f"lit-SMAD4-{v}", pos=pos, ref=ref, alt=alt, clin="Literature only (not in ClinVar)", stars=0, cv=""))
json.dump(rows + extra, open(f, "w"))
for p in ["pipeline_v3.py", "pipeline_v4.py", "features_v5.py", "pipeline_v5.py"] if False else ["pipeline_v3.py", "pipeline_v4.py", "pipeline_v5.py"]:
    subprocess.run([sys.executable, "-I", str(T/"scripts"/p), str(T)], check=True, stdout=subprocess.DEVNULL)
sc = {(r["gene"], r["pos"], r["alt"]): r for r in json.load(open(T/"data"/"v5"/"missense_scored_v5.json"))}
out = {}
for v in V:
    r = sc[("SMAD4", int(v[1:-1]), v[-1])]
    out[v] = dict(clinvar=r["clin"], v3=round(r["p_lof_like_v3"], 2), **{m: round(r[f"p_{m}"], 2) for m in ["M0", "M1", "M3", "M4"] if f"p_{m}" in r})
json.dump(out, open(W/"data"/"v5"/"despas_rescored.json", "w"), ensure_ascii=False, indent=1); shutil.rmtree(T); print(json.dumps(out, ensure_ascii=False))
