"""HHT missense model v4 (handoff to-do #2). Builds on data/v3 (pipeline_v3.py must have run).

Models (logistic regression, class_weight=balanced, same as v3):
  M0  v3 baseline: 8 structural/physicochemical features, trained on ClinVar P/LP vs B/LB.
  M1  M0 + 2 conservation features from Ensembl Compara one-to-one orthologues
      (cons_ref = fraction of aligned orthologues carrying the human residue; alt_seen = fraction carrying the alt residue).
  M2  M1 + gnomAD v4 benign proxy added to TRAINING only: missense with grpmax FAF95 >= FAF_PROXY (default 1e-4),
      not ClinVar P/LP or Conflicting. This is a proxy, not ACMG BS1 (HHT VCEP BS1_Supporting starts at >0.08% FAF,
      gnomAD v2.1.1; DeMille et al. 2024, Hum Mutat, doi:10.1155/2024/3043736).
Evaluation: leave-one-gene-out (LOGO) AUC on the SAME ClinVar-labelled test set for all models (proxy variants never in test).
Comparator: REVEL (gnomAD v4 API, revel_max) on the labelled variants that are present in gnomAD (subset; REVEL is the VCEP PP3/BP4 tool).
Calibration: for target gene g, Platt scaling fitted on inner-LOGO out-of-gene predictions of the other genes, applied to g.
  Reported with Brier score; note calibrated values depend on the ClinVar label mix of the training genes.
Outputs: data/v4/
Usage: python -I pipeline_v4.py <HHT_work dir> [FAF_PROXY]
"""
import csv, collections, json, math, sys
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, brier_score_loss

W = Path(sys.argv[1]); D = W / "data"; V3 = D / "v3"
FAF_PROXY = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-4
OUT = D / ("v4" if len(sys.argv) <= 2 else f"v4_faf{sys.argv[2]}"); OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(W / "scripts"))
from map_multibase_variants import map_var  # noqa: E402

GENES = ["ENG", "ACVRL1", "SMAD4", "GDF2"]
POS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
NEG = {"Benign", "Likely benign", "Benign/Likely benign"}
three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
         "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
AFid = {"ENG": "AF-P17813-F1", "ACVRL1": "AF-P37023-F1", "SMAD4": "AF-Q13485-F1", "GDF2": "Q9UK05"}
dom = json.load(open(D / "pfam_domains.json")); tr = json.load(open(D / "transcripts.json"))
gn = json.load(open(D / "gnomad_v4_variants.json")); pred = json.load(open(D / "gnomad_v4_predictors.json"))
rows = json.load(open(V3 / "missense_scored_groups.json"))

# ---------- structure features (as v3) ----------
nb, pl, aaseq = {}, {}, {}
for g, f in AFid.items():
    ca, cb, p_, s_ = {}, {}, {}, {}
    for l in open(W / "structures" / "alphafold" / f"{f}.pdb"):
        if l.startswith("ATOM"):
            r = int(l[22:26]); n = l[12:16].strip(); x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            if n == "CA": ca[r] = x; p_[r] = float(l[60:66]); cb.setdefault(r, x); s_[r] = three[l[17:20]]
            if n == "CB": cb[r] = x
    R = sorted(ca); X = np.array([cb[r] for r in R]); Dm = np.linalg.norm(X[:, None] - X[None], axis=2)
    nb[g] = dict(zip(R, (Dm < 10).sum(1) - 1)); pl[g] = p_; aaseq[g] = s_

# ---------- conservation from Ensembl one-to-one orthologues ----------
cons = {}
for g in GENES:
    orth = [o for o in json.load(open(D / f"ensembl_orthologs_{g}.json")) if o["type"] == "ortholog_one2one"]
    human = tr[g]["prot"].rstrip("*")
    cols = collections.defaultdict(list)
    for o in orth:
        src = o["src_aln"].replace("-", "")
        assert src.rstrip("*") == human, (g, "Ensembl source protein != transcripts.json protein")
        i = 0
        for a, b in zip(o["src_aln"], o["tgt_aln"]):
            if a == "-": continue
            i += 1
            if b != "-": cols[i].append(b)
    assert all(aaseq[g].get(i) == human[i - 1] for i in aaseq[g]), g
    cons[g] = cols
    print(g, "one2one orthologues", len(orth), "median aligned per residue", int(np.median([len(cols[i]) for i in range(1, len(human) + 1)])))


def cons_feats(g, p, ref, alt):
    c = cons[g].get(p, [])
    if not c: return [0.0, 0.0]
    return [sum(x == ref for x in c) / len(c), sum(x == alt for x in c) / len(c)]


GR = {"S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0, 4.9, 111), "P": (0.39, 8.0, 32.5), "T": (0.71, 8.6, 61), "A": (0, 8.1, 31),
      "V": (0, 5.9, 84), "G": (0.74, 9.0, 3), "I": (0, 5.2, 111), "F": (0, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55),
      "H": (0.58, 10.4, 96), "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56), "K": (0.33, 11.3, 119), "D": (1.38, 13.0, 54),
      "E": (0.92, 12.3, 83), "M": (0, 5.7, 105), "W": (0.13, 5.4, 170)}
KD = dict(zip("ARNDCQEGHILKMFPSTWYV", [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2]))


# Grantham (1974) Table 2 published distances; see pipeline_v3.py for provenance.
G2 = json.load(open(D / "grantham_1974_reference.json"))["table2"]


def gran(a, b):
    return 0.0 if a == b else G2[a + b]


def feat(g, p, ref, alt):
    indom = any(s <= p <= e for _, _, s, e in dom[g]["doms"])
    base = [nb[g][p], pl[g][p], float(indom), gran(ref, alt), abs(KD[ref] - KD[alt]), float(ref == "C"), float(ref == "G"), float(alt == "P")]
    return base + cons_feats(g, p, ref, alt)


NAMES = ["burial_nb10", "pLDDT", "in_pfam_domain", "grantham", "abs_hydropathy_change", "ref_is_Cys", "ref_is_Gly", "alt_is_Pro",
         "cons_ref_frac", "alt_seen_frac"]
for r in rows:
    r["label"] = None if r["group"].startswith("Myhre") else 1 if r["clin"] in POS else 0 if r["clin"] in NEG else None
    r["x"] = feat(r["gene"], r["pos"], r["ref"], r["alt"])

# ---------- gnomAD frequencies + benign proxy ----------
def faf(v):
    j = v.get("joint") or {}
    return ((j.get("fafmax") or {}).get("faf95_max")) or 0.0


gfaf, proxy = {}, []
cv_ids = {(r["gene"], r["variant_id"]): r for r in rows}
for g in GENES:
    for v in gn[g]["variants"]:
        if v["consequence"] != "missense_variant": continue
        gfaf[v["variant_id"]] = faf(v)
        if faf(v) < FAF_PROXY: continue
        o = map_var(tr[g], v["variant_id"]); ch = [x for x in (o or []) if x[1] != x[2] and x[2] != "*"]
        if len(ch) != 1: continue
        p, a0, a1 = ch[0]
        c = cv_ids.get((g, v["variant_id"]))
        if c is not None and (c["clin"] in POS or c["group"] == "Conflicting"): continue
        if c is not None and c["label"] == 0: continue  # already a ClinVar B/LB training row
        proxy.append(dict(gene=g, variant_id=v["variant_id"], pos=p, ref=a0, alt=a1, label=0, proxy=True,
                          clinvar=(c["clin"] if c else None), faf=faf(v), x=feat(g, p, a0, a1)))
for r in rows: r["gnomad_faf95_max"] = gfaf.get(r["variant_id"])
pc = collections.Counter((p["gene"], p["clinvar"] or "not in ClinVar") for p in proxy)
print("benign proxy (FAF>=%g):" % FAF_PROXY, len(proxy), dict(pc))
# sanity: ClinVar P/LP that would pass the proxy threshold
print("ClinVar P/LP with FAF>=threshold (excluded from proxy):",
      [(r["gene"], r["protein_change"], r["gnomad_faf95_max"]) for r in rows if r["clin"] in POS and (r["gnomad_faf95_max"] or 0) >= FAF_PROXY])

lab = [r for r in rows if r["label"] is not None and not r.get("mnv")]
MODELS = {"M0": (list(range(8)), False), "M1": (list(range(10)), False), "M2": (list(range(10)), True)}


def fit(trn, cols):
    Xt = np.array([[r["x"][i] for i in cols] for r in trn]); sc = StandardScaler().fit(Xt)
    m = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000).fit(sc.transform(Xt), [r["label"] for r in trn])
    return lambda rs: m.predict_proba(sc.transform(np.array([[r["x"][i] for i in cols] for r in rs])))[:, 1], m


def train_set(exclude, use_proxy, also_exclude=()):
    t = [r for r in lab if r["gene"] != exclude and r["gene"] not in also_exclude]
    if use_proxy: t += [p for p in proxy if p["gene"] != exclude and p["gene"] not in also_exclude]
    return t


def logit(p): p = np.clip(p, 1e-6, 1 - 1e-6); return np.log(p / (1 - p))


rng = np.random.default_rng(1); ev = {}
for mname, (cols, use_proxy) in MODELS.items():
    ev[mname] = {}
    for g in GENES:
        te = [r for r in lab if r["gene"] == g]; y = np.array([r["label"] for r in te])
        f, _ = fit(train_set(g, use_proxy), cols); p = f(te)
        # nested Platt calibration on out-of-gene predictions of the other genes
        oo_p, oo_y = [], []
        for h in GENES:
            if h == g: continue
            fh, _ = fit(train_set(h, use_proxy, also_exclude=(g,)), cols)
            th = [r for r in lab if r["gene"] == h]; oo_p += list(fh(th)); oo_y += [r["label"] for r in th]
        cal = LogisticRegression(C=1e6).fit(logit(np.array(oo_p))[:, None], oo_y)
        pc_ = cal.predict_proba(logit(p)[:, None])[:, 1]
        auc = roc_auc_score(y, p); bs = []
        for _ in range(2000):
            i = rng.integers(0, len(y), len(y))
            if len(set(y[i])) == 2: bs.append(roc_auc_score(y[i], p[i]))
        ev[mname][g] = dict(auc=round(auc, 3), ci=[round(np.percentile(bs, 2.5), 3), round(np.percentile(bs, 97.5), 3)],
                            n_pos=int(y.sum()), n_neg=int((1 - y).sum()), brier_raw=round(brier_score_loss(y, p), 3),
                            brier_platt=round(brier_score_loss(y, pc_), 3),
                            mean_pred_platt=round(float(pc_.mean()), 3), obs_rate=round(float(y.mean()), 3))
    print(mname, {g: (v["auc"], v["ci"], v["brier_raw"], v["brier_platt"]) for g, v in ev[mname].items()})

# REVEL comparator on the subset present in gnomAD
rev = {}
for g in GENES:
    te = [r for r in lab if r["gene"] == g and "revel_max" in pred.get(r["variant_id"], {})]
    y = np.array([r["label"] for r in te])
    if len(set(y)) < 2: rev[g] = dict(n=len(te), note="one class only"); continue
    rv = np.array([float(pred[r["variant_id"]]["revel_max"]) for r in te])
    out = dict(n=len(te), n_pos=int(y.sum()), n_neg=int((1 - y).sum()), auc_revel=round(roc_auc_score(y, rv), 3))
    for mname, (cols, use_proxy) in MODELS.items():
        f, _ = fit(train_set(g, use_proxy), cols); out[f"auc_{mname}_same_subset"] = round(roc_auc_score(y, f(te)), 3)
    out["pp3_frac_P(REVEL>=0.644)"] = round(float((rv[y == 1] >= 0.644).mean()), 3)
    out["bp4_frac_B(REVEL<=0.15)"] = round(float((rv[y == 0] <= 0.15).mean()), 3)
    rev[g] = out
cov = {g: (sum(1 for r in lab if r["gene"] == g and "revel_max" in pred.get(r["variant_id"], {})), sum(1 for r in lab if r["gene"] == g)) for g in GENES}
print("REVEL coverage (labelled in gnomAD / labelled):", cov)
print("REVEL comparator:", rev)

# ---------- final scoring with chosen model (M2), cross-fitted by gene, + Platt ----------
CH = "M2"; cols, use_proxy = MODELS[CH]
fits = {g: fit(train_set(g, use_proxy), cols) for g in GENES}
_, full_m = fit(train_set(None, use_proxy), cols)
coef = dict(zip([NAMES[i] for i in cols], np.round(full_m.coef_[0], 3).tolist()))
print("M2 coefficients (standardised, all genes):", coef)
for g in GENES:
    f = fits[g][0]
    oo_p, oo_y = [], []
    for h in GENES:
        if h == g: continue
        fh, _ = fit(train_set(h, use_proxy, also_exclude=(g,)), cols); th = [r for r in lab if r["gene"] == h]
        oo_p += list(fh(th)); oo_y += [r["label"] for r in th]
    cal = LogisticRegression(C=1e6).fit(logit(np.array(oo_p))[:, None], oo_y)
    for r in [r for r in rows if r["gene"] == g]:
        if r.get("multi_residue"):
            ps = [float(f([{"x": feat(g, p, a0, a1)}])[0]) for p, a0, a1 in r["residues"]]
            r["p_by_residue_v4"] = [round(x, 4) for x in ps]; pv = max(ps)
        else:
            pv = float(f([r])[0])
        r["p_lof_like_v3"] = r["p_lof_like"]; r["p_lof_like"] = pv
        r["p_calibrated"] = float(cal.predict_proba(logit(np.array([pv]))[:, None])[0, 1])
        r["revel"] = float(pred[r["variant_id"]]["revel_max"]) if "revel_max" in pred.get(r["variant_id"], {}) else None
        r["cons_ref_frac"], r["alt_seen_frac"] = round(r["x"][8], 3), round(r["x"][9], 3)
for r in rows: r.pop("x", None)

# ---------- Aim 1 batch (v3 rules, unchanged) ----------
for r in rows: r["uncertainty"] = round(1 - abs(2 * r["p_lof_like"] - 1), 3); r["tier_v3"] = r["tier"]; r["tier"] = ""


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
COLS = ["gene", "protein_change", "variant_id", "clin", "stars", "cv", "p_lof_like", "p_calibrated", "p_lof_like_v3", "revel",
        "cons_ref_frac", "alt_seen_frac", "gnomad_faf95_max", "uncertainty", "group", "tier", "tier_v3"]


def wcsv(fn, rs):
    with open(fn, "w", newline="", encoding="utf-8-sig") as f:
        wr = csv.DictWriter(f, fieldnames=COLS, extrasaction="ignore"); wr.writeheader()
        for r in rs:
            wr.writerow({**r, **{k: (round(r[k], 3) if isinstance(r.get(k), float) else r.get(k)) for k in
                                 ["p_lof_like", "p_calibrated", "p_lof_like_v3", "revel"]}})


wcsv(OUT / "Aim1_priority_batch.csv", batch + ctrl)
wcsv(OUT / "HHT_VUS_conflicting_ranked.csv",
     sorted([r for r in rows if r["group"].startswith(("Uncertain", "Conflicting"))], key=lambda r: (r["gene"], -r["p_lof_like"])))
json.dump(rows, open(OUT / "missense_scored_groups.json", "w"))
old = {(r["gene"], r["variant_id"]): r["tier"] for r in csv.DictReader(open(V3 / "Aim1_priority_batch.csv", encoding="utf-8-sig"))}
new = {(r["gene"], r["variant_id"]): r["tier"] for r in batch + ctrl}
kept = old.keys() & new.keys()
cmp_ = dict(n_old=len(old), n_new=len(new), kept=len(kept), kept_same_tier=sum(old[k] == new[k] for k in kept),
            dropped=sorted(f"{g} {v} [{old[(g, v)][:2]}]" for g, v in old.keys() - new.keys()),
            added=sorted(f"{g} {v} [{new[(g, v)][:2]}]" for g, v in new.keys() - old.keys()),
            by_tier_kept={t: sum(1 for k in kept if old[k][:2] == t) for t in ["A:", "B:", "C:", "Co"]},
            by_tier_old={t: sum(1 for k in old if old[k][:2] == t) for t in ["A:", "B:", "C:", "Co"]})
# score shift + rank agreement among VUS
from scipy.stats import spearmanr  # noqa: E402
vus = [r for r in rows if r["group"].startswith(("Uncertain", "Conflicting"))]
cmp_["spearman_v3_v4_vus_by_gene"] = {g: round(spearmanr([r["p_lof_like_v3"] for r in vus if r["gene"] == g],
                                                          [r["p_lof_like"] for r in vus if r["gene"] == g])[0], 3) for g in GENES}
cmp_["vus_count_p>=0.8"] = {g: [sum(r["p_lof_like_v3"] >= .8 for r in vus if r["gene"] == g and r["group"].startswith("Unc")),
                                sum(r["p_lof_like"] >= .8 for r in vus if r["gene"] == g and r["group"].startswith("Unc"))] for g in GENES}
print("Aim1 comparison:", json.dumps(cmp_, indent=1))
json.dump(dict(faf_proxy=FAF_PROXY, n_proxy=len(proxy), proxy_by_gene=dict(collections.Counter(p["gene"] for p in proxy)),
               proxy_clinvar=dict((f"{a}|{b}", c) for (a, b), c in pc.items()),
               eval=ev, revel=rev, revel_coverage=cov, coef_M2=coef, aim1_comparison=cmp_),
          open(OUT / "model_eval_v4.json", "w"), indent=1, ensure_ascii=False)
