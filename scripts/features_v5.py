"""Extra per-residue / per-substitution features for model v5 (aimed at SMAD4, applied to all genes).
Pre-specified before evaluation (2026-12-07):
  para_ref_frac  fraction of aligned Ensembl paralogues carrying the human residue (within-family constraint)
  blosum62       BLOSUM62 score ref->alt (Biopython substitution_matrices)
  rsa            relative solvent accessibility, Shrake-Rupley SASA on the AlphaFold model / Wilke max ASA (Biopython)
  at_interface   residue heavy atom <= 5 A from a partner in the biological assembly of a known complex:
                 ENG-BMP9 5HZW, ACVRL1-BMP10 6SF3, GDF2(BMP9)-ENG 5HZW, SMAD4-DNA 5MEY, SMAD4-SMAD2 1U7V
                 (PDB residues mapped to UniProt by local sequence alignment; residues outside the solved
                 constructs count as 0 = not known to be interface)
Outputs data/v5/features.json, data/v5/interface_sets.json, data/ensembl_paralogs_<gene>.json
Usage: python -I features_v5.py <HHT_work dir>
"""
import json, sys, time, urllib.request, collections
from pathlib import Path
import gemmi
from Bio.Align import substitution_matrices, PairwiseAligner
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import three_to_index, index_to_one
from Bio.PDB.DSSP import residue_max_acc

W = Path(sys.argv[1]); D = W / "data"; OUT = D / "v5"; OUT.mkdir(exist_ok=True)
GENES = ["ENG", "ACVRL1", "SMAD4", "GDF2"]
tr = json.load(open(D / "transcripts.json")); gn = json.load(open(D / "gnomad_v4_variants.json"))
AFid = {"ENG": "AF-P17813-F1", "ACVRL1": "AF-P37023-F1", "SMAD4": "AF-Q13485-F1", "GDF2": "Q9UK05"}
prot = {g: tr[g]["prot"].rstrip("*") for g in GENES}

# ---------- paralogues ----------
para = {}
for g in GENES:
    f = D / f"ensembl_paralogs_{g}.json"
    if not f.exists():
        url = (f"https://rest.ensembl.org/homology/id/human/{gn[g]['gene_id']}?type=paralogues;sequence=protein;"
               "aligned=1;format=full;content-type=application/json")
        with urllib.request.urlopen(url, timeout=300) as r:
            hs = json.load(r)["data"][0]["homologies"]
        json.dump([dict(target=h["target"]["id"], species=h["target"]["species"], type=h["type"], perc_id=h["target"]["perc_id"],
                        src_aln=h["source"]["align_seq"], tgt_aln=h["target"]["align_seq"]) for h in hs], open(f, "w"))
        time.sleep(1)
    ps = [p for p in json.load(open(f)) if p["species"] == "homo_sapiens"]
    cols = collections.defaultdict(list)
    for p in ps:
        assert p["src_aln"].replace("-", "").rstrip("*") == prot[g], g
        i = 0
        for a, b in zip(p["src_aln"], p["tgt_aln"]):
            if a == "-": continue
            i += 1
            if b != "-": cols[i].append(b)
    para[g] = cols
    print(g, "human paralogues", len(ps), "median aligned", sorted(len(cols[i]) for i in range(1, len(prot[g]) + 1))[len(prot[g]) // 2],
          "targets:", ", ".join(sorted({p['target'] for p in ps}))[:200])

# ---------- RSA ----------
rsa = {}
for g, f in AFid.items():
    s = PDBParser(QUIET=True).get_structure(g, str(W / "structures" / "alphafold" / f"{f}.pdb"))
    ShrakeRupley().compute(s[0], level="R")
    rsa[g] = {r.id[1]: min(1.0, r.sasa / residue_max_acc["Wilke"][r.get_resname()]) for r in s[0].get_residues()}

# ---------- interfaces ----------
al = PairwiseAligner(); al.mode = "local"; al.open_gap_score = -10; al.extend_gap_score = -0.5
al.substitution_matrix = substitution_matrices.load("BLOSUM62")


def chain_map(ch, g):
    """map author residue number -> UniProt position via local alignment to the canonical protein"""
    rs = [r for r in ch if r.het_flag != "H" and gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
    seq = gemmi.one_letter_code([r.name for r in rs]).upper()
    a = al.align(seq, prot[g])[0]
    m, ident, n = {}, 0, 0
    for (s0, s1), (t0, t1) in zip(*a.aligned):
        for k in range(s1 - s0):
            m[str(rs[s0 + k].seqid)] = int(t0 + k + 1); n += 1; ident += seq[s0 + k] == prot[g][t0 + k]
    return m, ident / max(n, 1), n


COMPLEX = [  # pdb, chain->gene for mapped chains, which chains are partners of which
    ("5HZW", {"A": "ENG", "B": "GDF2"}),
    ("6SF3", {"A": "ACVRL1"}),           # B = BMP10 (not one of our genes) is the partner
    ("5MEY", {"A": "SMAD4"}),            # DNA chains are the partner
    ("1U7V", {"B": "SMAD4"}),            # A, C = SMAD2
]
iface = {g: set() for g in GENES}; cover = {g: set() for g in GENES}; log = []
for pdb, gmap in COMPLEX:
    st = gemmi.read_structure(str(W / "structures" / "rcsb_pdb" / f"{pdb}.cif")); st.setup_entities(); st.remove_hydrogens()
    asm = gemmi.make_assembly(st.assemblies[0], st[0], gemmi.HowToNameCopiedChain.AddNumber)
    asm.remove_ligands_and_waters()
    ns = gemmi.NeighborSearch(asm, gemmi.UnitCell(), 6).populate()
    maps = {}
    for ch in st[0]:
        if ch.name in gmap:
            m, idt, n = chain_map(ch, gmap[ch.name]); maps[ch.name] = m
            log.append(f"{pdb} chain {ch.name} -> {gmap[ch.name]}: {n} residues aligned, identity {idt:.3f}, "
                       f"UniProt {min(m.values())}-{max(m.values())}")
            cover[gmap[ch.name]].update(m.values())
    for ch in asm:
        base = ch.name.rstrip("0123456789")
        if base not in gmap: continue
        g = gmap[base]
        for r in ch:
            key = str(r.seqid)
            if key not in maps[base]: continue
            hit = False
            for at in r:
                for mk in ns.find_atoms(at.pos, "\0", radius=5.0):
                    cra = mk.to_cra(asm)
                    if cra.chain.name == ch.name: continue
                    if cra.chain.name.rstrip("0123456789") == base: continue  # same entity copy (homo-contacts) not counted
                    if cra.atom.pos.dist(at.pos) <= 5.0: hit = True; break
                if hit: break
            if hit: iface[g].add(maps[base][key])
for l in log: print(l)
print("interface residues:", {g: len(v) for g, v in iface.items()}, "covered:", {g: len(v) for g, v in cover.items()})

B62 = substitution_matrices.load("BLOSUM62")
feat = {}
for g in GENES:
    for i in range(1, len(prot[g]) + 1):
        c = para[g].get(i, [])
        feat[f"{g}:{i}"] = dict(para_ref_frac=(sum(x == prot[g][i - 1] for x in c) / len(c)) if c else 0.0, n_para=len(c),
                                rsa=round(rsa[g].get(i, 0.0), 4), at_interface=float(i in iface[g]), covered=float(i in cover[g]))
json.dump(dict(residue=feat, blosum62={a + b: float(B62[a][b]) for a in "ACDEFGHIKLMNPQRSTVWY" for b in "ACDEFGHIKLMNPQRSTVWY"}),
          open(OUT / "features.json", "w"))
json.dump({g: sorted(v) for g, v in iface.items()} | {"_log": log}, open(OUT / "interface_sets.json", "w"), indent=1)
