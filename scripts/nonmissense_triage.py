"""Triage of non-missense ClinVar VUS / conflicting variants in ENG, ACVRL1, SMAD4, GDF2 (GRCh38), 2026-12-16.
Local, rule-based, no external predictor:
 - truncating (frameshift / stop_gained / start_lost): rebuild the mutated CDS, find the first premature stop, apply the
   NMD rule of thumb (PTC more than 50 nt upstream of the last exon-exon junction -> NMD predicted).
 - splice (donor/acceptor/splice_region/intron): distance to the nearest exon boundary, canonical +-1/2 or not, and
   whether skipping the neighbouring exon would keep the frame (coding length of the exon mod 3).
This is a prioritisation aid for manual review, NOT evidence: no splicing predictor (SpliceAI etc.) was run and no RNA data used.
Usage: python -I nonmissense_triage.py <HHT_work dir>  -> data/nonmissense_triage.csv / .json"""
import json, csv, sys, itertools
from pathlib import Path
W = Path(sys.argv[1])
b = "TCAG"; aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {x + y + z: aa[i] for i, (x, y, z) in enumerate(itertools.product(b, b, b))}
comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
rc = lambda s: "".join(comp[c] for c in reversed(s))
TR = json.load(open(W / "data/transcripts.json", encoding="utf-8"))
CV = json.load(open(W / "data/clinvar_hht_genes.json", encoding="utf-8"))

def segs(t):
    s, e = t["tr"]["start"], t["tr"]["end"]
    out = [(max(a, s), min(b_, e)) for a, b_ in sorted(t["exons"]) if min(b_, e) >= max(a, s)]
    return out[::-1] if t["strand"] == -1 else out
def cds_idx(t, g):
    off = 0
    for a, b_ in segs(t):
        if a <= g <= b_: return off + ((g - a) if t["strand"] == 1 else (b_ - g))
        off += b_ - a + 1
def junctions(t):             # CDS indices at which a new coding exon starts (exon-exon junctions inside the CDS)
    off, J = 0, []
    for a, b_ in segs(t): J.append(off); off += b_ - a + 1
    return J[1:], off
def translate_to_stop(cds):
    for i in range(0, len(cds) - 2, 3):
        if CODON[cds[i:i + 3]] == "*": return i
    return None

def truncation(t, vid):
    _, pos, ref, alt = vid.split("-"); pos = int(pos); st = t["strand"]; cds = t["cds"]
    if len(ref) == len(alt) == 1:
        i = cds_idx(t, pos)
        if i is None: return None
        r, a = (ref, alt) if st == 1 else (comp[ref], comp[alt])
        if cds[i] != r: return None
        new = cds[:i] + a + cds[i + 1:]
    elif len(ref) > len(alt) and ref[0] == alt[0] and len(alt) == 1:          # deletion
        idx = [cds_idx(t, pos + k) for k in range(1, len(ref))]
        if None in idx: return None
        lo, hi = min(idx), max(idx)
        if hi - lo + 1 != len(idx): return None
        dele = ref[1:] if st == 1 else rc(ref[1:])
        if cds[lo:hi + 1] != dele: return None
        new = cds[:lo] + cds[hi + 1:]
    elif len(alt) > len(ref) and alt[0] == ref[0] and len(ref) == 1:          # insertion
        ins = alt[1:]; i0, i1 = cds_idx(t, pos), cds_idx(t, pos + 1)
        if i0 is None or i1 is None: return None
        if st == 1: new = cds[:i0 + 1] + ins + cds[i0 + 1:]
        else: new = cds[:i1 + 1] + rc(ins) + cds[i1 + 1:]
        if abs(i0 - i1) != 1: return None
    else: return None
    return new
def analyse_trunc(t, vid, cons):
    new = truncation(t, vid)
    J, L = junctions(t); last_j = J[-1] if J else 0
    if cons == "start_lost":
        return dict(effect="start codon lost", nmd="n/a", note="no canonical start; check downstream in-frame ATG/N-terminal loss")
    if new is None: return dict(effect="unmapped", nmd="?", note="not inside the CDS of ENST used here (consequence probably refers to another transcript) or complex change; check manually")
    p = translate_to_stop(new)
    if p is None: return dict(effect="no new stop within CDS", nmd="?", note="indel in the last codons / stop codon; extension possible, check manually")
    frame = (len(new) - len(t["cds"])) % 3
    nmd = "NMD predicted" if p < last_j - 50 else "NMD escape likely (PTC in last exon or <=50 nt from last junction)"
    return dict(effect=f"PTC at CDS nt {p + 1} ({100 * p / len(t['cds']):.0f}% of CDS; frame shift {frame})", nmd=nmd,
                note=f"last exon-exon junction at CDS nt {last_j}")
def nearest_edge(t, g):
    """(signed distance, kind, exon index): distance > 0 inside the exon, < 0 in the intron, from the nearest exon edge."""
    ex = sorted(t["exons"]); best = None
    for n, (a, b_) in enumerate(ex):
        for kind, edge in (("exon start", a), ("exon end", b_)):
            d = g - edge; dd = d if kind == "exon start" else -d
            if best is None or abs(dd) < abs(best[0]): best = (dd, kind, n)
    return best
def analyse_splice(t, vid):
    _, pos, ref, alt = vid.split("-"); pos = int(pos); st = t["strand"]
    if len(ref) > len(alt): aff = list(range(pos + 1, pos + len(ref)))            # deleted bases
    elif len(alt) > len(ref): aff = [pos, pos + 1]                                # insertion between two bases
    else: aff = list(range(pos, pos + len(ref)))
    hits = [nearest_edge(t, g) for g in aff]
    ins = [h for h in hits if h[0] < 0]; inex = [h for h in hits if h[0] >= 0]
    canonical = any(h[0] in (-1, -2) for h in hits)
    spans = bool(ins) and bool(inex) and len(aff) > 1
    dd, kind, n = min(hits, key=lambda h: abs(h[0]))
    site = ("acceptor" if kind == "exon start" else "donor") if st == 1 else ("donor" if kind == "exon start" else "acceptor")
    ex_a, ex_b = sorted(t["exons"])[n]; s_, e_ = t["tr"]["start"], t["tr"]["end"]
    clen = max(0, min(ex_b, e_) - max(ex_a, s_) + 1)
    where = f"intron {-dd} nt from exon" if dd < 0 else f"exon, {dd + 1} nt from boundary"
    eff = f"{site} site, {where}" + (", canonical GT/AG dinucleotide hit" if canonical else "") + ("; deletion spans exon/intron boundary" if spans else "")
    return dict(effect=eff, nmd="skip of nearest exon: in-frame" if clen and clen % 3 == 0 else ("skip of nearest exon: out-of-frame" if clen else "nearest exon outside CDS"),
                note=f"coding length of nearest exon {clen} nt", canonical=canonical, dist=abs(dd))
rows = []
TRUNC = {"frameshift_variant", "stop_gained", "start_lost"}
SPL = {"splice_donor_variant", "splice_acceptor_variant", "splice_region_variant", "intron_variant"}
for g, x in CV.items():
    t = TR[g]
    for r in x["variants"]:
        c = (r.get("clinical_significance") or "").lower()
        k = "Conflicting" if "conflict" in c else "VUS" if "uncertain" in c else None
        cons = r.get("major_consequence") or ""
        if not k: continue
        if cons in TRUNC: res = analyse_trunc(t, r["variant_id"], cons); cat = "truncating"
        elif cons in SPL:
            res = analyse_splice(t, r["variant_id"]); cat = "splice"
            if cons == "intron_variant" and res["dist"] > 20: continue
        else: continue
        rows.append(dict(gene=g, cls=k, consequence=cons, category=cat, variant_id=r["variant_id"], review=r.get("review_status"),
                         stars=r.get("gold_stars"), in_gnomad=r.get("in_gnomad"), cv_id=r.get("clinvar_variation_id"), **{k2: v for k2, v in res.items() if k2 in ("effect", "nmd", "note", "canonical")}))
fields = ["gene", "cls", "category", "consequence", "variant_id", "effect", "nmd", "note", "canonical", "review", "stars", "in_gnomad", "cv_id"]
with open(W / "data/nonmissense_triage.csv", "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); [w.writerow({k: r.get(k) for k in fields}) for r in rows]
json.dump(rows, open(W / "data/nonmissense_triage.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
import collections
print(len(rows), collections.Counter((r["gene"], r["category"], r["nmd"][:14]) for r in rows if r["category"] == "truncating"))
print(collections.Counter((r["gene"], r["consequence"], bool(r.get("canonical"))) for r in rows if r["category"] == "splice"))
