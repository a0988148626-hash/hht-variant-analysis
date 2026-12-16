"""Add literature-reported variants chosen by the user as external Aim 1 candidates (outside the 64-variant quota list).
2026-12-10: ACVRL1 p.L403V (Zhao 2019, F20; not in ClinVar). Scores from data/literature_variants_scored.json (unchanged v3/v4 models).
Usage: python -I add_external_candidates.py <HHT_work dir>  -> data/consensus/Aim1_external_candidates.csv"""
import csv, json, sys
from pathlib import Path
W = Path(sys.argv[1]); lit = {(r["gene"], r["hgvs"]): r for r in json.load(open(W/"data"/"literature_variants_scored.json", encoding="utf-8"))}
r = lit[("ACVRL1", "NM_000020.3:c.1207C>G")]
row = dict(gene="ACVRL1", protein_change="p.L403V", variant_id=r["variant_id"], clin="Not in ClinVar (literature: Zhao 2019 F20, VUS)", stars=0, cv="",
           tier_c="E: external candidate (user-selected 2026-12-10)", p_v3=round(r["p_lof_like_v3"], 3), p_v4=round(r["p_lof_like"], 3), revel="0.61 (VEP)",
           cons_ref_frac=r["cons_ref_frac"], gnomad_faf95_max="", note="kinase domain, buried, fully conserved, absent from gnomAD; splice prediction negative; same-residue L403P is likely pathogenic in ClinVar")
with open(W/"data"/"consensus"/"Aim1_external_candidates.csv", "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(row)); w.writeheader(); w.writerow(row)
print(row)
