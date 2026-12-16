"""HHT missense model v5: new features aimed at SMAD4 (pre-specified 2026-12-07, before looking at results).
Needs data/v4 (pipeline_v4.py) and data/v5/features.json (features_v5.py).
Models (logistic regression, class_weight=balanced, LOGO evaluation as v4; no gnomAD proxy):
  M0  v3 8 features
  M1  M0 + ortholog conservation (cons_ref_frac, alt_seen_frac)            [= v4 without proxy]
  M3  M1 + para_ref_frac, blosum62, rsa, at_interface                       [primary new model]
  M4  M0 + para_ref_frac, blosum62, rsa, at_interface (no ortholog terms)  [secondary: tests whether the
      saturated ortholog terms are what hurts SMAD4]
SMAD4 secondary check (labels weak, reported with caveats): ClinVar P/LP vs gnomAD v4 missense with FAF95>0 that are
not ClinVar P/LP/Conflicting ("observed in population" set; NOT benign, many are rare).
Outputs: data/v5/model_eval_v5.json, data/v5/missense_scored_v5.json
"""
import collections, json, sys
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

W = Path(sys.argv[1]); D = W / "data"; OUT = D / "v5"
sys.path.insert(0, str(W / "scripts"))
from map_multibase_variants import map_var  # noqa: E402

GENES = ["ENG", "ACVRL1", "SMAD4", "GDF2"]
POS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
NEG = {"Benign", "Likely benign", "Benign/Likely benign"}
three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
         "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
AFid = {"ENG": "AF-P17813-F1", "ACVRL1": "AF-P37023-F1", "SMAD4": "AF-Q13485-F1", "GDF2": "Q9UK05"}
dom = json.load(open(D / "pfam_domains.json")); tr = json.load(open(D / "transcripts.json"))
gn = json.load(open(D / "gnomad_v4_variants.json"))
rows = json.load(open(D / "v4" / "missense_scored_groups.json"))
F5 = json.load(open(OUT / "features.json")); RES5, B62 = F5["residue"], F5["blosum62"]

nb, pl = {}, {}
for g, f in AFid.items():
    ca, cb, p_ = {}, {}, {}
    for l in open(W / "structures" / "alphafold" / f"{f}.pdb"):
        if l.startswith("ATOM"):
            r = int(l[22:26]); n = l[12:16].strip(); x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            if n == "CA": ca[r] = x; p_[r] = float(l[60:66]); cb.setdefault(r, x)
            if n == "CB": cb[r] = x
    R = sorted(ca); X = np.array([cb[r] for r in R]); Dm = np.linalg.norm(X[:, None] - X[None], axis=2)
    nb[g] = dict(zip(R, (Dm < 10).sum(1) - 1)); pl[g] = p_

cons = {}
for g in GENES:
    cols = collections.defaultdict(list)
    for o in json.load(open(D / f"ensembl_orthologs_{g}.json")):
        if o["type"] != "ortholog_one2one": continue
        i = 0
        for a, b in zip(o["src_aln"], o["tgt_aln"]):
            if a == "-": continue
            i += 1
            if b != "-": cols[i].append(b)
    cons[g] = cols
KD = dict(zip("ARNDCQEGHILKMFPSTWYV", [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2]))
G2 = json.load(open(D / "grantham_1974_reference.json"))["table2"]


def feat(g, p, ref, alt):
    indom = any(s <= p <= e for _, _, s, e in dom[g]["doms"])
    c = cons[g].get(p, [])
    cf = [sum(x == ref for x in c) / len(c), sum(x == alt for x in c) / len(c)] if c else [0.0, 0.0]
    e = RES5[f"{g}:{p}"]
    return ([nb[g][p], pl[g][p], float(indom), 0.0 if ref == alt else G2[ref + alt], abs(KD[ref] - KD[alt]),
             float(ref == "C"), float(ref == "G"), float(alt == "P")] + cf +
            [e["para_ref_frac"], B62[ref + alt], e["rsa"], e["at_interface"]])


NAMES = ["burial_nb10", "pLDDT", "in_pfam_domain", "grantham", "abs_hydropathy_change", "ref_is_Cys", "ref_is_Gly", "alt_is_Pro",
         "cons_ref_frac", "alt_seen_frac", "para_ref_frac", "blosum62", "rsa", "at_interface"]
MODELS = {"M0": list(range(8)), "M1": list(range(10)), "M3": list(range(14)), "M4": list(range(8)) + [10, 11, 12, 13]}
for r in rows:
    r["label"] = None if r["group"].startswith("Myhre") else 1 if r["clin"] in POS else 0 if r["clin"] in NEG else None
    r["x"] = feat(r["gene"], r["pos"], r["ref"], r["alt"])
lab = [r for r in rows if r["label"] is not None and not r.get("mnv")]


def fit(trn, cols):
    Xt = np.array([[r["x"][i] for i in cols] for r in trn]); sc = StandardScaler().fit(Xt)
    m = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000).fit(sc.transform(Xt), [r["label"] for r in trn])
    return (lambda rs: m.predict_proba(sc.transform(np.array([[r["x"][i] for i in cols] for r in rs])))[:, 1]), m


def auc_ci(y, p, rng):
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) == 2: bs.append(roc_auc_score(y[i], p[i]))
    return round(roc_auc_score(y, p), 3), [round(float(np.percentile(bs, 2.5)), 3), round(float(np.percentile(bs, 97.5)), 3)]


rng = np.random.default_rng(1); ev, preds = {}, {}
for mn, cols in MODELS.items():
    ev[mn] = {}
    for g in GENES:
        te = [r for r in lab if r["gene"] == g]; y = np.array([r["label"] for r in te])
        f, _ = fit([r for r in lab if r["gene"] != g], cols); p = f(te); preds[(mn, g)] = f
        a, ci = auc_ci(y, p, rng); ev[mn][g] = dict(auc=a, ci=ci, n_pos=int(y.sum()), n_neg=int((1 - y).sum()))
    print(mn, {g: (v["auc"], v["ci"]) for g, v in ev[mn].items()})

# paired bootstrap SMAD4: M3 - M1, M4 - M0
te = [r for r in lab if r["gene"] == "SMAD4"]; y = np.array([r["label"] for r in te])
P = {mn: preds[(mn, "SMAD4")](te) for mn in MODELS}
diff = {}
for a_, b_ in [("M3", "M1"), ("M4", "M0"), ("M3", "M0")]:
    ds = []
    for _ in range(2000):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) == 2: ds.append(roc_auc_score(y[i], P[a_][i]) - roc_auc_score(y[i], P[b_][i]))
    diff[f"{a_}-{b_}"] = dict(delta=round(roc_auc_score(y, P[a_]) - roc_auc_score(y, P[b_]), 3),
                              ci=[round(float(np.percentile(ds, 2.5)), 3), round(float(np.percentile(ds, 97.5)), 3)])
print("SMAD4 paired delta AUC:", diff)

# univariate SMAD4 view of each new feature (direction check, not used for model choice)
uni = {}
for k in range(8, 14):
    x = np.array([r["x"][k] for r in te])
    uni[NAMES[k]] = dict(auc=round(roc_auc_score(y, x), 3), mean_P=round(float(x[y == 1].mean()), 3), mean_B=round(float(x[y == 0].mean()), 3))
print("SMAD4 univariate:", uni)

# SMAD4 secondary: P/LP vs gnomAD-observed missense (not P/LP/Conflicting)
cvset = {(r["gene"], r["variant_id"]): r for r in rows}
sec = {}
for g in GENES:
    obs = []
    for v in gn[g]["variants"]:
        if v["consequence"] != "missense_variant": continue
        j = v.get("joint") or {}; fa = ((j.get("fafmax") or {}).get("faf95_max")) or 0.0
        if fa <= 0: continue
        c = cvset.get((g, v["variant_id"]))
        if c is not None and (c["clin"] in POS or c["group"] == "Conflicting"): continue
        o = map_var(tr[g], v["variant_id"]); ch = [x for x in (o or []) if x[1] != x[2] and x[2] != "*"]
        if len(ch) != 1: continue
        p, a0, a1 = ch[0]; obs.append(dict(gene=g, pos=p, ref=a0, alt=a1, label=0, faf=fa, x=feat(g, p, a0, a1)))
    pos_ = [r for r in lab if r["gene"] == g and r["label"] == 1]
    if not obs or not pos_: sec[g] = dict(n_obs=len(obs)); continue
    yy = np.array([1] * len(pos_) + [0] * len(obs)); sec[g] = dict(n_pos=len(pos_), n_obs=len(obs))
    for mn in MODELS:
        pp = preds[(mn, g)](pos_ + obs); sec[g][mn] = round(float(roc_auc_score(yy, pp)), 3)
print("secondary (P/LP vs gnomAD-observed, FAF95>0):", sec)

# VUS score distribution per gene, all models (cross-fitted by gene)
vus = [r for r in rows if r["group"].startswith("Uncertain")]
dist = {}
for g in GENES:
    vg = [r for r in vus if r["gene"] == g]
    dist[g] = dict(n=len(vg), v3_ge08=sum(r["p_lof_like_v3"] >= .8 for r in vg), v4_ge08=sum(r["p_lof_like"] >= .8 for r in vg))
    for mn in MODELS:
        pp = preds[(mn, g)](vg); dist[g][f"{mn}_ge08"] = int((pp >= .8).sum()); dist[g][f"{mn}_median"] = round(float(np.median(pp)), 3)
        for r, x in zip(vg, pp): r[f"p_{mn}"] = float(x)
print("VUS p>=0.8 counts:", dist)

_, full = fit(lab, MODELS["M3"])
coef = dict(zip([NAMES[i] for i in MODELS["M3"]], np.round(full.coef_[0], 3).tolist()))
print("M3 coefficients:", coef)
for g in GENES:
    for r in [r for r in rows if r["gene"] == g]:
        for mn in ("M3", "M4"):
            if f"p_{mn}" not in r:
                r[f"p_{mn}"] = float(preds[(mn, g)]([r])[0]) if not r.get("multi_residue") else max(
                    float(preds[(mn, g)]([{"x": feat(g, p, a0, a1)}])[0]) for p, a0, a1 in r["residues"])
for r in rows:
    r.update({k: round(v, 3) for k, v in zip(NAMES[10:], r["x"][10:])}); r.pop("x", None)
json.dump(rows, open(OUT / "missense_scored_v5.json", "w"))
json.dump(dict(models={k: [NAMES[i] for i in v] for k, v in MODELS.items()}, eval=ev, smad4_paired_delta=diff,
               smad4_univariate=uni, secondary_gnomad_observed=sec, vus_distribution=dist, coef_M3=coef),
          open(OUT / "model_eval_v5.json", "w"), indent=1)
