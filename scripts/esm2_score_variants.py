"""把 ESM-2 掩蔽邊際轉成每個變異的 LLR 與基因內百分位（無標籤、零樣本），並與 v3/v4/REVEL 在 ClinVar P/LP vs B/LB 上比較 AUC。
用法：python -I esm2_score_variants.py <HHT_work>"""
import json, sys, numpy as np
from pathlib import Path
W = Path(sys.argv[1]); D = W / "data"; E = D / "esm2"
rows = json.load(open(D / "v4" / "missense_scored_groups.json", encoding="utf-8"))
AA = "ACDEFGHIKLMNPQRSTVWY"; idx = {a: i for i, a in enumerate(AA)}
M, SEQ, SAT = {}, {}, {}
for g in ("ENG", "ACVRL1", "SMAD4", "GDF2"):
    M[g] = np.load(E / f"{g}_logprobs.npy"); SEQ[g] = json.load(open(E / f"{g}_meta.json"))["seq"]
    L = len(SEQ[g]); llr = []
    for p in range(L):
        for a in AA:
            if a != SEQ[g][p]: llr.append(M[g][p, idx[a]] - M[g][p, idx[SEQ[g][p]]])
    SAT[g] = np.sort(np.array(llr))          # 全部可能的單一胺基酸置換
bad = 0
for r in rows:
    g, p, ref, alt = r["gene"], r["pos"], r["ref"], r["alt"]
    if SEQ[g][p - 1] != ref: bad += 1; r["esm_llr"] = r["esm_pct"] = None; continue
    v = float(M[g][p - 1, idx[alt]] - M[g][p - 1, idx[ref]])
    r["esm_llr"] = round(v, 3)
    r["esm_pct"] = round(float(np.searchsorted(SAT[g], v, side="right")) / len(SAT[g]), 4)  # 比此變異更不受耐受的置換比例的反面
    r["esm_pct"] = round(1 - r["esm_pct"], 4)        # 越高越傷害（比它更不傷害的置換佔比）
print("ref 與序列不符：", bad)
json.dump({f"{r['gene']}|{r['variant_id']}": [r["esm_llr"], r["esm_pct"]] for r in rows}, open(E / "esm2_variant_scores.json", "w", encoding="utf-8"))
def auc(pos, neg):
    pos, neg = np.array(pos), np.array(neg)
    return float(((pos[:, None] > neg[None]).sum() + 0.5 * (pos[:, None] == neg[None]).sum()) / (len(pos) * len(neg)))
def boot(pos, neg, n=1000, seed=0):
    rng = np.random.default_rng(seed); pos, neg = np.array(pos), np.array(neg)
    s = [auc(rng.choice(pos, len(pos)), rng.choice(neg, len(neg))) for _ in range(n)]
    return [round(float(np.percentile(s, 2.5)), 3), round(float(np.percentile(s, 97.5)), 3)]
# 與 LOGO 模型評估相同的標籤集：排除多鹼基紀錄（pipeline_v4: not r.get("mnv")）
SNV = lambda r: len(r["variant_id"].split("-")[2]) == 1
res = {}
for g in ("ENG", "ACVRL1", "SMAD4", "GDF2"):
    P = [r for r in rows if r["gene"] == g and r["group"].startswith("Pathogenic") and r["esm_pct"] is not None and SNV(r)]
    B = [r for r in rows if r["gene"] == g and r["group"].startswith("Benign") and r["esm_pct"] is not None and SNV(r)]
    res[g] = {"n_P": len(P), "n_B": len(B)}
    for name, key in (("ESM-2 (零樣本)", "esm_pct"), ("v3", "p_lof_like_v3"), ("v4", "p_lof_like"), ("REVEL", "revel")):
        p = [r[key] for r in P if r.get(key) is not None]; b = [r[key] for r in B if r.get(key) is not None]
        if len(p) > 1 and len(b) > 1: res[g][name] = {"auc": round(auc(p, b), 3), "ci": boot(p, b), "n": [len(p), len(b)]}
    # 與其他分數的 Spearman（VUS）
    V = [r for r in rows if r["gene"] == g and r["group"].startswith("Uncertain") and r["esm_pct"] is not None and r.get("revel") is not None]
    from scipy.stats import spearmanr
    res[g]["spearman_vs_VUS"] = {k: round(float(spearmanr([r["esm_pct"] for r in V], [r[k] for r in V])[0]), 2) for k in ("p_lof_like_v3", "p_lof_like", "revel")}
json.dump(res, open(E / "esm2_eval.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps(res, indent=1, ensure_ascii=False))
