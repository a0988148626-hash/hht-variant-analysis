"""Aim 1 consensus priority list (v3 + v4 + REVEL). Reads data/v4/missense_scored_groups.json.

Per-gene quotas unchanged: A/B/C = ENG 6/6/4, ACVRL1 6/6/4, SMAD4 6/6/4, GDF2 2/2/0; controls = delivered v3 controls (12).
SMAD4 uses v3 only (v4 conservation features saturate in SMAD4).
ESM-2 650M zero-shot (gene-wise percentile of damage, data/esm2) is added for ENG/ACVRL1/GDF2 only: LOGO-free, AUC vs ClinVar P/LP-B/LB 0.81/0.96/0.97;
for SMAD4 it showed no signal (AUC 0.53, CI 0.31-0.74, n=27/5) so SMAD4 is unchanged. Tier A: ESM not contradicting (percentile >= 0.5); tier B disagreement and tier C mean include ESM.
  A  VUS, robust loss-of-function-like: v3 >= 0.8 AND v4 >= 0.8 (SMAD4: v3 >= 0.8) AND REVEL not contradicting
     (REVEL missing or >= 0.644, the HHT VCEP PP3 cut-off). Ranked by min(v3, v4) (SMAD4: v3), then REVEL.
  B  VUS where the evidence disagrees (assay most informative): disagreement = max - min over the available scores
     {v3, v4, REVEL} (SMAD4: {v3, REVEL}); ranked by disagreement. SMAD4 VUS without REVEL fall back to v3 closest to 0.5.
  C  ClinVar 'Conflicting': ranked by |mean(v3, v4) - 0.5| (SMAD4: |v3 - 0.5|) -> most uncertain first.
One variant per residue (gene, pos) across tiers, as before. GDF2 has no C tier.
Usage: python -I aim1_consensus.py <HHT_work dir>
"""
import csv, json, sys
from pathlib import Path

W = Path(sys.argv[1]); D = W / "data"; OUT = D / "consensus"; OUT.mkdir(exist_ok=True)
rows = json.load(open(D / "v4" / "missense_scored_groups.json"))
ESM = json.load(open(D / "esm2" / "esm2_variant_scores.json"))
ESM_GENES = {"ENG", "ACVRL1", "GDF2"}
V3ONLY = {"SMAD4"}
for r in rows:
    r["p_v3"], r["p_v4"] = r["p_lof_like_v3"], r["p_lof_like"]
    g = r["gene"]
    base = [r["p_v3"]] if g in V3ONLY else [r["p_v3"], r["p_v4"]]
    r["score_consensus"] = min(base)
    r["esm_llr"], r["esm_pct"] = ESM.get(f"{g}|{r['variant_id']}", [None, None])
    r["esm_used"] = g in ESM_GENES and r["esm_pct"] is not None
    allsc = base + ([r["revel"]] if r.get("revel") is not None else []) + ([r["esm_pct"]] if r["esm_used"] else [])
    r["disagreement"] = round(max(allsc) - min(allsc), 3) if len(allsc) > 1 else None
    mb = base + ([r["esm_pct"]] if r["esm_used"] else [])
    r["mean_model"] = sum(mb) / len(mb)
    r["revel_ok"] = r.get("revel") is None or r["revel"] >= 0.644
    r["esm_ok"] = (not r["esm_used"]) or r["esm_pct"] >= 0.5


def pick(cands, n, key, used):
    out, seen = [], set()
    if n == 0: return out
    for r in sorted(cands, key=key):
        k = (r["gene"], r["pos"])
        if k in seen or k in used: continue
        out.append(r); seen.add(k)
        if len(out) == n: break
    return out


v3 = list(csv.DictReader(open(D / "v3" / "Aim1_priority_batch.csv", encoding="utf-8-sig")))
v3_tier = {(r["gene"], r["variant_id"]): r["tier"] for r in v3}
byid = {(r["gene"], r["variant_id"]): r for r in rows}
ctrl = [byid[(r["gene"], r["variant_id"])] for r in v3 if r["tier"].startswith("Control")]
used = {(r["gene"], r["pos"]) for r in ctrl}
for r in ctrl: r["tier_c"] = v3_tier[(r["gene"], r["variant_id"])]; r["rule"] = "delivered v3 control (unchanged)"
batch = []
for g, (nA, nB, nC) in {"ENG": (6, 6, 4), "ACVRL1": (6, 6, 4), "SMAD4": (6, 6, 4), "GDF2": (2, 2, 0)}.items():
    V = [r for r in rows if r["gene"] == g and r["group"].startswith("Uncertain")]
    C = [r for r in rows if r["gene"] == g and r["group"] == "Conflicting"]
    A = pick([r for r in V if r["score_consensus"] >= 0.8 and r["revel_ok"] and r["esm_ok"]], nA,
             lambda r: (-r["score_consensus"], -(r.get("esm_pct") or 0), -(r.get("revel") or 0)), used)
    for r in A:
        r["tier_c"] = "A: VUS robust LoF-like (" + ("v3" if g in V3ONLY else "v3 & v4") + " >= 0.8, REVEL" + ("" if g in V3ONLY else " & ESM-2") + " not contradicting)"
        r["rule"] = "min score >= 0.8"; used.add((g, r["pos"]))
    Bc = [r for r in V if r["disagreement"] is not None and r["disagreement"] >= 0.4]
    Bt = pick(Bc, nB, lambda r: -r["disagreement"], used)
    for r in Bt: r["tier_c"] = "B: VUS with disagreeing evidence (max-min >= 0.4)"; r["rule"] = "disagreement"; used.add((g, r["pos"]))
    if len(Bt) < nB:  # fallback: single-model uncertainty
        extra = pick([r for r in V if 0.35 <= r["mean_model"] <= 0.65], nB - len(Bt), lambda r: abs(r["mean_model"] - 0.5), used)
        for r in extra: r["tier_c"] = "B: VUS most uncertain (fallback, score 0.35-0.65)"; r["rule"] = "fallback"; used.add((g, r["pos"]))
        Bt += extra
    Cc = pick(C, nC, lambda r: abs(r["mean_model"] - 0.5), used)
    for r in Cc: r["tier_c"] = "C: conflicting ClinVar classification, most uncertain"; r["rule"] = "|mean-0.5|"; used.add((g, r["pos"]))
    batch += A + Bt + Cc
    print(g, "A cands", sum(1 for r in V if r["score_consensus"] >= 0.8 and r["revel_ok"] and r["esm_ok"]), "B cands(dis>=0.4)", len(Bc),
          "picked", len(A), len(Bt), len(Cc))
final = batch + ctrl
for r in final:
    r["in_delivered_v3"] = v3_tier.get((r["gene"], r["variant_id"]), "")
COLS = ["gene", "protein_change", "variant_id", "clin", "stars", "cv", "tier_c", "p_v3", "p_v4", "revel", "disagreement",
        "esm_llr", "esm_pct", "cons_ref_frac", "gnomad_faf95_max", "in_delivered_v3"]
with open(OUT / "Aim1_priority_batch_consensus.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=COLS, extrasaction="ignore"); w.writeheader()
    for r in final:
        w.writerow({**r, "tier_c": r["tier_c"], **{k: (round(r[k], 3) if isinstance(r.get(k), float) else r.get(k))
                                                   for k in ["p_v3", "p_v4", "revel", "esm_pct"]},
                    "p_v4": ("(not used)" if r["gene"] in V3ONLY else round(r["p_v4"], 3))})
kept = [r for r in final if r["in_delivered_v3"]]
summ = dict(n=len(final), kept_from_v3=len(kept),
            kept_by_tier={t: sum(1 for r in kept if r["tier_c"][:2] == t) for t in ["A:", "B:", "C:", "Co"]},
            same_tier=sum(1 for r in kept if r["in_delivered_v3"][:2] == r["tier_c"][:2]),
            per_gene={g: {t: sum(1 for r in final if r["gene"] == g and r["tier_c"][:2] == t) for t in ["A:", "B:", "C:", "Co"]}
                      for g in ["ENG", "ACVRL1", "SMAD4", "GDF2"]},
            b_fallback=sum(1 for r in final if r.get("rule") == "fallback"),
            a_with_revel=sum(1 for r in final if r["tier_c"][:2] == "A:" and r.get("revel") is not None))
json.dump(summ, open(OUT / "consensus_summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
for r in final:
    print(f"{r['gene']:7}{r['protein_change']:18}{r['tier_c'][:2]} v3={r['p_v3']:.2f} v4={r['p_v4']:.2f} "
          f"revel={r.get('revel')} dis={r['disagreement']} old={r['in_delivered_v3'][:2]}")
