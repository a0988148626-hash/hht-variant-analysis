"""Benchmark our scores against published functional data for ACVRL1 missense variants.
Source of labels: Iwasa et al. paper (Morisaki H. is a co-author), J Clin Med 2023;12(15):5002, doi:10.3390/jcm12155002 (PMID 37568404, PMC10419700):
25 ACVRL1 variants tested in NIH-3T3 cells (BMP9-induced BRE-luciferase, surface staining). 21 lost or markedly reduced
signalling; 4 (D176Y, R200G, V205G, D235Y) behaved like wild type in every assay.
Labels were read from the paper text/figure legends (not from raw data). WT-like in vitro does NOT mean benign: all four were
reported in HHT patients.
Scores: v3/v4 = unchanged models (leave-one-gene-out for ACVRL1); ESM-2 percentile = zero-shot. 7 variants absent from our data
are scored in a temporary copy (same method as score_literature_variants.py); delivered data/ untouched.
Usage: python -I functional_benchmark_acvrl1.py <HHT_work dir>   -> data/functional_benchmark/acvrl1_iwasa2023.json/.csv"""
import json, shutil, subprocess, sys, tempfile, csv
from pathlib import Path
import numpy as np
W = Path(sys.argv[1]); sys.path.insert(0, str(W / "scripts"))
from map_multibase_variants import map_var

# label: 1 = loss / marked reduction, 0 = wild-type-like. note = detail stated in the paper
FUNC = {
 "V32E": (1, "no surface expression; marked but non-zero signalling"), "T52P": (1, "no surface expression"), "C90W": (1, "no surface expression"),
 "D176Y": (0, "WT-like (GS domain)"), "L193P": (1, "no signalling"), "T197I": (1, "no signalling"),
 "R200G": (0, "WT-like (GS domain)"), "V205G": (0, "WT-like"), "K229R": (1, "no signalling (rescued by endoglin)"),
 "D235Y": (0, "WT-like; possible aberrant splice site by MaxEntScan"), "D263G": (1, "no signalling (L45 loop)"),
 "T265P": (1, "low but significant signalling"), "H280R": (1, "loss"), "L300P": (1, "absent/marked reduction"),
 "H328Y": (1, "no signalling (HRD motif)"), "D330Y": (1, "no signalling (HRD motif)"), "D348E": (1, "no signalling (DLG motif)"),
 "P424T": (1, "absent/marked reduction"), "P433S": (1, "absent/marked reduction"), "D437G": (1, "weak but significant signalling"),
 "C443R": (1, "absent/marked reduction"), "P449A": (1, "absent/marked reduction"), "C471Y": (1, "absent/marked reduction"),
 "R479P": (1, "no signalling (NANDOR)"), "R484L": (1, "reduced signalling (NANDOR)"),
}
# SNVs for variants absent from our data (unique single-base route; D235Y c.703G>T agrees with the paper)
NEW = {"V32E": "12-51913132-T-A", "V205G": "12-51914062-T-G", "D235Y": "12-51914516-G-T", "T265P": "12-51915245-A-C",
       "L300P": "12-51915351-T-C", "C443R": "12-51919065-T-C", "P449A": "12-51919083-C-G"}
tr = json.load(open(W / "data" / "transcripts.json", encoding="utf-8"))["ACVRL1"]
for k, vid in NEW.items():
    m = map_var(tr, vid); assert m == [(int(k[1:-1]), k[0], k[-1])], (k, m)

base = {(r["gene"], r["variant_id"]): r for r in json.load(open(W / "data/v4/missense_scored_groups.json", encoding="utf-8"))}
have = {r["protein_change"].replace("p.", ""): r for (g, _), r in base.items() if g == "ACVRL1" and r.get("protein_change")}
T = Path(tempfile.mkdtemp(prefix="fbW_"))
for d in ["data", "structures", "scripts"]: shutil.copytree(W / d, T / d)
f = T / "data/missense_all_mapped.json"; rows = json.load(open(f, encoding="utf-8"))
rows += [dict(gene="ACVRL1", variant_id=v, pos=int(k[1:-1]), ref=k[0], alt=k[-1], clin="Literature only (not in ClinVar)", stars=0, cv="") for k, v in NEW.items()]
json.dump(rows, open(f, "w", encoding="utf-8"))
for p in ["pipeline_v3.py", "pipeline_v4.py"]:
    subprocess.run([sys.executable, "-I", str(T / "scripts" / p), str(T)], check=True, stdout=subprocess.DEVNULL)
new = {(r["gene"], r["variant_id"]): r for r in json.load(open(T / "data/v4/missense_scored_groups.json", encoding="utf-8"))}
assert all(abs(base[k]["p_lof_like"] - new[k]["p_lof_like"]) < 1e-9 for k in base), "existing rows changed"

E = W / "data/esm2"; AA = "ACDEFGHIKLMNPQRSTVWY"; ix = {a: i for i, a in enumerate(AA)}
M = np.load(E / "ACVRL1_logprobs.npy"); SEQ = json.load(open(E / "ACVRL1_meta.json"))["seq"]
sat = np.sort(np.array([M[p, ix[a]] - M[p, ix[SEQ[p]]] for p in range(len(SEQ)) for a in AA if a != SEQ[p]]))
def esm(pos, ref, alt):
    assert SEQ[pos - 1] == ref
    v = float(M[pos - 1, ix[alt]] - M[pos - 1, ix[ref]]); return round(v, 3), round(1 - float(np.searchsorted(sat, v, side="right")) / len(sat), 4)

out = []
for k, (lab, note) in FUNC.items():
    pos, ref, alt = int(k[1:-1]), k[0], k[-1]
    if k in have: r = have[k]; src = "in our data (ClinVar: %s)" % r["clin"]
    else: r = new[("ACVRL1", NEW[k])]; src = "scored in temporary copy (not in ClinVar/our data)"
    llr, pct = esm(pos, ref, alt)
    out.append(dict(variant=k, loss=lab, note=note, source=src, v3=round(r["p_lof_like_v3"], 3), v4=round(r["p_lof_like"], 3),
                    esm_llr=llr, esm_pct=pct, revel=r.get("revel")))
shutil.rmtree(T)
def auc(pos, neg):
    pos, neg = np.array(pos), np.array(neg); return float(((pos[:, None] > neg[None]).sum() + .5 * (pos[:, None] == neg[None]).sum()) / (len(pos) * len(neg)))
res = {"n_loss": sum(o["loss"] for o in out), "n_wtlike": sum(1 - o["loss"] for o in out), "auc": {}, "rank_of_wtlike": {}}
for key in ("v3", "v4", "esm_pct"):
    res["auc"][key] = round(auc([o[key] for o in out if o["loss"]], [o[key] for o in out if not o["loss"]]), 3)
    order = sorted(out, key=lambda o: -o[key])
    res["rank_of_wtlike"][key] = {o["variant"]: order.index(o) + 1 for o in out if not o["loss"]}
D = W / "data/functional_benchmark"; D.mkdir(exist_ok=True)
json.dump(dict(source="doi:10.3390/jcm12155002 (PMID 37568404)", summary=res, variants=out), open(D / "acvrl1_iwasa2023.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
with open(D / "acvrl1_iwasa2023.csv", "w", encoding="utf-8-sig", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
with open(D / "summary.txt", "w", encoding="utf-8") as fh:
    fh.write(json.dumps(res, ensure_ascii=False, indent=1) + "\n")
    for o in sorted(out, key=lambda o: -o["v4"]): fh.write(f'{o["variant"]:6} loss={o["loss"]} v3={o["v3"]:.2f} v4={o["v4"]:.2f} esm={o["esm_pct"]:.2f} revel={o["revel"]} | {o["source"]}\n')
