"""Maps multi-base (MNV) missense variants that notebook cell 19 skipped (len(ref)!=1).
Verified: single-base mapper reproduces all 2,378 earlier rows (0 mismatches).
MNVs are scored with the leave-one-gene-out model but NOT used for training (keeps AUC and the Aim 1 batch unchanged).
Known gap: ACVRL1 12-51913180-GGGCC-AGCCT changes two residues (G48E, A49P) and is not yet included.
Logic: CDS index via exons clipped to translation range (strand aware) -> check ref bases -> translate mutated codon(s)."""
import itertools
b="TCAG";aa="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON={x+y+z:aa[i] for i,(x,y,z) in enumerate(itertools.product(b,b,b))}
comp={'A':'T','T':'A','C':'G','G':'C'}
def cds_index(t,gpos):
    ex=sorted(t['exons']); s,e=t['tr']['start'],t['tr']['end']; strand=t['strand']
    segs=[(max(a,s),min(b_,e)) for a,b_ in ex if min(b_,e)>=max(a,s)]
    if strand==-1: segs=segs[::-1]
    off=0
    for a,b_ in segs:
        if a<=gpos<=b_: return off+((gpos-a) if strand==1 else (b_-gpos))
        off+=b_-a+1
def map_var(t,vid):
    _,pos,ref,alt=vid.split('-'); pos=int(pos)
    if len(ref)!=len(alt): return None
    idx=[cds_index(t,pos+k) for k in range(len(ref))]
    if None in idx: return None
    cds=list(t['cds'])
    for k,i in enumerate(idx):
        r=ref[k] if t['strand']==1 else comp[ref[k]]; a=alt[k] if t['strand']==1 else comp[alt[k]]
        if cds[i]!=r: return None
        cds[i]=a
    return [(r+1,CODON[t['cds'][3*r:3*r+3]],CODON[''.join(cds[3*r:3*r+3])]) for r in sorted({i//3 for i in idx})]
