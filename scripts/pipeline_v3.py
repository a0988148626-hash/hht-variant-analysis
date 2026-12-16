"""HHT missense pipeline v3 (2026-12-07, Claude Code session).

Changes vs the delivered v2 (notebook cells 21/22/31, logic copied unchanged unless stated):
  1. Adds the ACVRL1 dinucleotide-block variant 12-51913180-GGGCC-AGCCT (ClinVar Pathogenic), which changes
     two adjacent residues in cis: p.[Gly48Glu;Ala49Pro].
     Rule (documented): one record per ClinVar variant. A multi-residue variant
       - is NOT used for training (same as all MNVs in v2),
       - is scored at each changed residue with the unchanged model; p_lof_like = max over residues
         (the most damaging residue drives the score; recorded in `residues`),
       - contributes EVERY changed residue to the residue-level enrichment sets.
  2. Fixes the cell-22 pick(n=0) artefact at the source (n==0 -> no picks) instead of clearing tiers later.
  3. Adds an ACVRL1-BMP10 interface enrichment test on PDB 6SF3 (chain A = ACVRL1 aa 30-105, UniProt numbering;
     chain B = BMP10). Interface = ACVRL1 residue with any heavy atom <= 5.0 A from chain B in the asymmetric
     unit (primary) or in any symmetry image (sensitivity).
Outputs go to data/v3/ ; delivered v2 files are left untouched.
Usage: python -I pipeline_v3.py <HHT_work dir>
"""
import csv, collections, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
import gemmi

W = Path(sys.argv[1]); D = W / "data"; OUT = D / "v3"; OUT.mkdir(exist_ok=True)
AFD = W / "structures" / "alphafold"
POS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
NEG = {"Benign", "Likely benign", "Benign/Likely benign"}
# Myhre syndrome codons (SMAD4 Arg496, Ile500; Le Goff 2012 Nat Genet doi:10.1038/ng.1016, Caputo 2012 AJHG doi:10.1016/j.ajhg.2011.12.011,
# Caputo 2014 AJMG doi:10.1002/ajmg.a.36544): different disease mechanism from HHT haploinsufficiency. All variants at these codons are
# excluded from training/evaluation labels, enrichment, Aim 1 selection and controls (rule added 2026-12-07); still scored.
MYHRE = {("SMAD4", 496), ("SMAD4", 500)}
three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
         "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
AFid = {"ENG": "AF-P17813-F1", "ACVRL1": "AF-P37023-F1", "SMAD4": "AF-Q13485-F1", "GDF2": "Q9UK05"}
dom = json.load(open(D / "pfam_domains.json"))
cv = json.load(open(D / "clinvar_hht_genes.json"))
tr = json.load(open(D / "transcripts.json"))

# ---------------- 1. add multi-residue variant ----------------
sys.path.insert(0, str(W / "scripts"))
from map_multibase_variants import map_var  # noqa: E402

rows = json.load(open(D / "missense_all_mapped.json"))
have = {(r["gene"], r["variant_id"]) for r in rows}
added = []
for g in cv:
    for r in cv[g]["variants"]:
        if r["major_consequence"] != "missense_variant" or (g, r["variant_id"]) in have:
            continue
        o = map_var(tr[g], r["variant_id"])
        ch = [x for x in (o or []) if x[1] != x[2] and x[2] != "*"]
        if len(ch) < 2:
            continue  # single-residue ones were handled in v2; unmapped ones fall outside the canonical CDS
        added.append(dict(gene=g, variant_id=r["variant_id"], pos=ch[0][0], ref=ch[0][1], alt=ch[0][2],
                          residues=[list(x) for x in ch], clin=r["clinical_significance"], stars=r["gold_stars"],
                          cv=r["clinvar_variation_id"], mnv=True, multi_residue=True))
print("multi-residue variants added:", [(a["gene"], a["variant_id"], a["residues"], a["clin"]) for a in added])
rows = rows + added

# ---------------- 2. model (cell 21, unchanged) ----------------
nb, pl, aaseq = {}, {}, {}
for g, f in AFid.items():
    ca, cb, p_, s_ = {}, {}, {}, {}
    for l in open(AFD / f"{f}.pdb"):
        if l.startswith("ATOM"):
            r = int(l[22:26]); n = l[12:16].strip(); x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            if n == "CA": ca[r] = x; p_[r] = float(l[60:66]); cb.setdefault(r, x); s_[r] = three[l[17:20]]
            if n == "CB": cb[r] = x
    R = sorted(ca); X = np.array([cb[r] for r in R]); Dm = np.linalg.norm(X[:, None] - X[None], axis=2)
    nb[g] = dict(zip(R, (Dm < 10).sum(1) - 1)); pl[g] = p_; aaseq[g] = s_
for a in added:
    for p, r0, _ in a["residues"]:
        assert aaseq[a["gene"]][p] == r0, (a, p, aaseq[a["gene"]][p])
GR = {"S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0, 4.9, 111), "P": (0.39, 8.0, 32.5), "T": (0.71, 8.6, 61), "A": (0, 8.1, 31),
      "V": (0, 5.9, 84), "G": (0.74, 9.0, 3), "I": (0, 5.2, 111), "F": (0, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55),
      "H": (0.58, 10.4, 96), "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56), "K": (0.33, 11.3, 119), "D": (1.38, 13.0, 54),
      "E": (0.92, 12.3, 83), "M": (0, 5.7, 105), "W": (0.13, 5.4, 170)}
KD = dict(zip("ARNDCQEGHILKMFPSTWYV", [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2]))


# Grantham (1974) Table 2 published integer distances (data/grantham_1974_reference.json, transcribed in the CRAN
# package "grantham" 0.1.4). GR above equals Table 1 exactly; Table 2 differs from the recomputed formula by <=~1 unit
# except Asp-Trp (181 published vs 190.6 recomputed). Table 2 is the conventional choice.
G2 = json.load(open(D / "grantham_1974_reference.json"))["table2"]


def gran(a, b):
    return 0.0 if a == b else G2[a + b]


def feat1(g, p, ref, alt):
    indom = any(s <= p <= e for _, _, s, e in dom[g]["doms"])
    return [nb[g][p], pl[g][p], float(indom), gran(ref, alt), abs(KD[ref] - KD[alt]), float(ref == "C"), float(ref == "G"), float(alt == "P")]


names = ["burial_nb10", "pLDDT", "in_pfam_domain", "grantham", "abs_hydropathy_change", "ref_is_Cys", "ref_is_Gly", "alt_is_Pro"]
for r in rows:
    r["x"] = feat1(r["gene"], r["pos"], r["ref"], r["alt"])
    r["label"] = None if (r["gene"], r["pos"]) in MYHRE else 1 if r["clin"] in POS else 0 if r["clin"] in NEG else None
lab = [r for r in rows if r["label"] is not None and not r.get("mnv")]


def fit(trn):
    sc = StandardScaler().fit([r["x"] for r in trn])
    m = LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000).fit(sc.transform([r["x"] for r in trn]), [r["label"] for r in trn])
    return sc, m


rng = np.random.default_rng(1); logo = {}
for g in ["ENG", "ACVRL1", "SMAD4", "GDF2"]:
    trn = [r for r in lab if r["gene"] != g]; te = [r for r in lab if r["gene"] == g]
    sc, m = fit(trn); p = m.predict_proba(sc.transform([r["x"] for r in te]))[:, 1]; y = np.array([r["label"] for r in te])
    auc = roc_auc_score(y, p); bs = []
    for _ in range(2000):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) == 2: bs.append(roc_auc_score(y[i], p[i]))
    logo[g] = (round(auc, 3), round(np.percentile(bs, 2.5), 3), round(np.percentile(bs, 97.5), 3), int(y.sum()), int((1 - y).sum()))
old_eval = json.load(open(D / "model_eval.json"))
print("LOGO AUC v3:", logo)
print("LOGO AUC delivered:", old_eval["logo"])
for g in AFid:
    sc, m = fit([r for r in lab if r["gene"] != g])
    for r in [r for r in rows if r["gene"] == g]:
        if r.get("multi_residue"):
            ps = [float(m.predict_proba(sc.transform([feat1(g, p, a0, a1)]))[0, 1]) for p, a0, a1 in r["residues"]]
            r["p_by_residue"] = [round(x, 4) for x in ps]; r["p_lof_like"] = max(ps)
        else:
            r["p_lof_like"] = float(m.predict_proba(sc.transform([r["x"]]))[0, 1])
for r in rows: r.pop("x", None)

# ---------------- 3. groups + Aim 1 batch (cell 22, pick(n=0) fixed) ----------------
def grp(r):
    if (r["gene"], r["pos"]) in MYHRE: return "Myhre codon (excluded; non-HHT mechanism)"
    if r["clin"] in POS: return "Pathogenic / likely pathogenic"
    if r["label"] == 0: return "Benign / likely benign"
    if r["clin"] == "Uncertain significance": return "Uncertain significance (VUS)"
    if r["clin"].startswith("Conflicting"): return "Conflicting"
    return "Other"


for r in rows:
    r["group"] = grp(r)
    r["protein_change"] = ("p.[" + ";".join(f"{a}{p}{b}" for p, a, b in r["residues"]) + "]") if r.get("multi_residue") \
        else f"p.{r['ref']}{r['pos']}{r['alt']}"
    r["uncertainty"] = round(1 - abs(2 * r["p_lof_like"] - 1), 3); r["tier"] = ""


def pick(cands, n, key, used):
    out, seen = [], set()
    if n == 0: return out
    for r in sorted(cands, key=key):
        k = (r["gene"], r["pos"])
        if k in seen or k in used: continue
        out.append(r); seen.add(k)
        if len(out) == n: break
    return out


batch, used = [], set()
for g, (nA, nB, nC) in {"ENG": (6, 6, 4), "ACVRL1": (6, 6, 4), "SMAD4": (6, 6, 4), "GDF2": (2, 2, 0)}.items():
    V = [r for r in rows if r["gene"] == g and r["group"].startswith("Uncertain")]
    C = [r for r in rows if r["gene"] == g and r["group"] == "Conflicting"]
    A = pick([r for r in V if r["p_lof_like"] >= 0.8], nA, lambda r: -r["p_lof_like"], used)
    for r in A: r["tier"] = "A: VUS predicted loss-of-function-like (p>=0.8)"; used.add((g, r["pos"]))
    Bt = pick([r for r in V if 0.35 <= r["p_lof_like"] <= 0.65], nB, lambda r: abs(r["p_lof_like"] - 0.5), used)
    for r in Bt: r["tier"] = "B: VUS most uncertain (0.35<=p<=0.65)"; used.add((g, r["pos"]))
    Cc = pick(C, nC, lambda r: abs(r["p_lof_like"] - 0.5), used)
    for r in Cc: r["tier"] = "C: conflicting ClinVar classification, most uncertain"; used.add((g, r["pos"]))
    batch += A + Bt + Cc
ctrl = []
for g, (nP, nN) in {"ENG": (2, 2), "ACVRL1": (2, 2), "SMAD4": (2, 2)}.items():
    P = [r for r in rows if r["gene"] == g and r["group"].startswith("Pathogenic")]
    N = [r for r in rows if r["gene"] == g and r["group"].startswith("Benign")]
    for r in pick(P, nP, lambda r: (-r["stars"], -r["p_lof_like"]), used): r["tier"] = "Control: positive (ClinVar P/LP)"; ctrl.append(r); used.add((g, r["pos"]))
    for r in pick(N, nN, lambda r: (-r["stars"], r["p_lof_like"]), used): r["tier"] = "Control: negative (ClinVar B/LB)"; ctrl.append(r); used.add((g, r["pos"]))
cols = ["gene", "protein_change", "variant_id", "clin", "stars", "cv", "p_lof_like", "uncertainty", "group", "tier"]


def wcsv(fn, rs):
    with open(fn, "w", newline="", encoding="utf-8-sig") as f:
        wr = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); wr.writeheader()
        for r in rs: wr.writerow({**r, "p_lof_like": round(r["p_lof_like"], 3)})


wcsv(OUT / "Aim1_priority_batch.csv", batch + ctrl)
allr = sorted([r for r in rows if r["group"].startswith(("Uncertain", "Conflicting"))], key=lambda r: (r["gene"], -r["p_lof_like"]))
wcsv(OUT / "HHT_VUS_conflicting_ranked.csv", allr)
json.dump(rows, open(OUT / "missense_scored_groups.json", "w"))
json.dump({"logo": logo, "train_n": len(lab)}, open(OUT / "model_eval.json", "w"))
old_b = {(r["gene"], r["variant_id"]) for r in csv.DictReader(open(D / "Aim1_priority_batch.csv", encoding="utf-8-sig"))}
new_b = {(r["gene"], r["variant_id"]) for r in batch + ctrl}
print("Aim1 batch: delivered", len(old_b), "v3", len(new_b), "only delivered", old_b - new_b, "only v3", new_b - old_b)
print("P/LP missense per gene:", collections.Counter(r["gene"] for r in rows if r["clin"] in POS))
for a in added:
    print("added variant scored:", a["protein_change"], a["p_by_residue"], "->", round(a["p_lof_like"], 3))

# ---------------- 4. enrichment (cell 17 logic on full mapping) ----------------
G = {}
for r in rows:
    G.setdefault(r["gene"], {"P": set(), "B": set()})
    res = [x[0] for x in r["residues"]] if r.get("multi_residue") else [r["pos"]]
    if r["group"].startswith("Pathogenic"): G[r["gene"]]["P"].update(res)
    if r["group"].startswith("Benign"): G[r["gene"]]["B"].update(res)
erng = np.random.default_rng(20261207); enr = []
for g in ["ENG", "ACVRL1", "SMAD4"]:
    res_ = sorted(nb[g]); indom = lambda r: any(s <= r <= e for _, _, s, e in dom[g]["doms"])  # noqa: E731
    P = G[g]["P"]; Bn = G[g]["B"] - P
    conf = [r for r in res_ if pl[g][r] >= 70]; Pc = [r for r in P if pl[g][r] >= 70]; Bc = [r for r in Bn if pl[g][r] >= 70]
    fa = np.mean([indom(r) for r in P]); base = np.mean([indom(r) for r in res_])
    perm = np.array([np.mean([indom(r) for r in erng.choice(res_, len(P), replace=False)]) for _ in range(10000)])
    mb = np.mean([nb[g][r] for r in Pc])
    permb = np.array([np.mean([nb[g][r] for r in erng.choice(conf, len(Pc), replace=False)]) for _ in range(10000)])
    tab = [[sum(indom(r) for r in P), len(P) - sum(indom(r) for r in P)], [sum(indom(r) for r in Bn), len(Bn) - sum(indom(r) for r in Bn)]]
    fe = fisher_exact(tab, alternative="greater")
    mw = mannwhitneyu([nb[g][r] for r in Pc], [nb[g][r] for r in Bc], alternative="greater") if len(Bc) >= 3 else None
    enr.append(dict(gene=g, length=len(res_), n_path_res=len(P), n_benign_res=len(Bn), domain_frac_path=round(fa, 3),
                    domain_frac_all_residues=round(base, 3), p_domain_vs_uniform=float((perm >= fa).mean()),
                    n_path_conf=len(Pc), mean_nb_path=round(mb, 1), mean_nb_conf_all=round(np.mean([nb[g][r] for r in conf]), 1),
                    p_burial_vs_uniform=float((permb >= mb).mean()), domain_frac_benign=round(tab[1][0] / max(1, len(Bn)), 3),
                    p_domain_path_vs_benign=float(fe.pvalue), mean_nb_benign=round(np.mean([nb[g][r] for r in Bc]), 1) if Bc else None,
                    n_benign_conf=len(Bc), p_burial_path_vs_benign=(float(mw.pvalue) if mw else None)))
for e in enr: print("enrichment", e)
json.dump(enr, open(OUT / "enrichment_results.json", "w"), indent=1)
with open(OUT / "HHT_missense_enrichment.csv", "w", newline="", encoding="utf-8-sig") as f:
    wr = csv.DictWriter(f, fieldnames=list(enr[0])); wr.writeheader(); wr.writerows(enr)

# ---------------- 5. ACVRL1-BMP10 interface (6SF3) ----------------
# NB: in the deposited asymmetric unit chain A does not touch chain B; the 2:2 complex is generated by a crystal
# 2-fold. Use the PISA / author-defined assembly 1 (tetramer A,B + symmetry copies), not raw symmetry mates
# (those also include crystal-packing contacts).
st = gemmi.read_structure(str(W / "structures" / "rcsb_pdb" / "6SF3.cif")); st.setup_entities(); st.remove_hydrogens()
A = st[0]["A"]; resolved = sorted(r.seqid.num for r in A if r.het_flag != "H")
asm = gemmi.make_assembly(st.assemblies[0], st[0], gemmi.HowToNameCopiedChain.AddNumber)
chains = [ch.name for ch in asm]
print("assembly chains:", chains)
ns = gemmi.NeighborSearch(asm, gemmi.UnitCell(), 6).populate()
contacts = collections.defaultdict(set)  # (alk1 copy, bmp10 copy) -> residues
for ch in asm:
    if not ch.name.startswith("A"): continue
    for r in ch:
        if r.het_flag == "H": continue
        for at in r:
            for mk in ns.find_atoms(at.pos, "\0", radius=5.0):
                cra = mk.to_cra(asm)
                if cra.chain.name.startswith("B") and cra.atom.pos.dist(at.pos) <= 5.0:
                    contacts[(ch.name, cra.chain.name)].add(r.seqid.num)
for k, v in sorted(contacts.items()): print("contacts", k, len(v), sorted(v))
a1 = sorted({k[0] for k in contacts})[0]
iface_asu = set().union(*[v for k, v in contacts.items() if k[0] == a1])        # all BMP10 protomers in the assembly
big = max((v for k, v in contacts.items() if k[0] == a1), key=len)
iface_sym = big                                                                   # main protomer only (sensitivity)
seqA = {r.seqid.num: three.get(r.name, "X") for r in A if r.het_flag != "H"}
mism = [p for p in resolved if aaseq["ACVRL1"].get(p) != seqA[p]]
print("6SF3 chain A resolved", resolved[0], "-", resolved[-1], len(resolved), "seq mismatches vs AlphaFold:", mism)
PA = sorted(p for p in G["ACVRL1"]["P"] if p in set(resolved)); BA = sorted(p for p in (G["ACVRL1"]["B"] - G["ACVRL1"]["P"]) if p in set(resolved))
irng = np.random.default_rng(20261207); res_i = []
for label, I in [("assembly 1, both BMP10 protomers (primary)", iface_asu), ("assembly 1, main BMP10 protomer only (sensitivity)", iface_sym)]:
    f_obs = np.mean([p in I for p in PA]); base = len(I) / len(resolved)
    perm = np.array([np.mean([p in I for p in irng.choice(resolved, len(PA), replace=False)]) for _ in range(10000)])
    tab = [[sum(p in I for p in PA), sum(p not in I for p in PA)], [sum(p in I for p in BA), sum(p not in I for p in BA)]]
    fe = fisher_exact(tab, alternative="greater") if BA else None
    res_i.append(dict(definition=label, n_resolved=len(resolved), n_interface=len(I), interface_residues=sorted(I),
                      n_path_res_resolved=len(PA), n_path_at_interface=tab[0][0], frac_path_at_interface=round(f_obs, 3),
                      frac_all_resolved_at_interface=round(base, 3), p_vs_uniform=float((perm >= f_obs).mean()),
                      p_depletion_vs_uniform=float((perm <= f_obs).mean()),
                      path_residues_resolved=[f"{aaseq['ACVRL1'][p]}{p}" for p in PA],
                      path_interface_residues=[f"{aaseq['ACVRL1'][p]}{p}" for p in PA if p in I],
                      n_benign_res_resolved=len(BA), n_benign_at_interface=tab[1][0],
                      p_path_vs_benign_fisher=(float(fe.pvalue) if fe else None)))
for x in res_i: print("interface", x)
json.dump(res_i, open(OUT / "ACVRL1_BMP10_interface_enrichment.json", "w"), indent=1)
