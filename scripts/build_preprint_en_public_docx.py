"""English preprint (public-ready; authors still to complete the repository URL/DOI) of the line-B HHT missense analysis.
Usage: python -I build_preprint_docx.py <HHT_work>  -> deliverables/HHT_preprint_manuscript_public.docx
Numbers are read from data/ where possible; prose numbers were checked against deliverables v2 (2026-12-16)."""
import csv, json, re, sys
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
W = Path(sys.argv[1]); D = W / "data"
E = json.load(open(D / "esm2" / "esm2_eval.json", encoding="utf-8"))
LOGO = json.load(open(D / "v3" / "model_eval.json"))
cons = list(csv.DictReader(open(D / "consensus" / "Aim1_priority_batch_consensus.csv", encoding="utf-8-sig")))
old = {(r["gene"], r["variant_id"]) for r in csv.DictReader(open(D / "_pre_esm_2026-12-16" / "consensus" / "Aim1_priority_batch_consensus.csv", encoding="utf-8-sig"))}
kept = sum((r["gene"], r["variant_id"]) in old for r in cons)
refs = [re.sub(r"^\[\d+\] ", "", l) for l in open(W / "_prep" / "v2dump.txt", encoding="utf-8").read().splitlines() if re.match(r"^\[\d+\] ", l)]
assert len(refs) == 25
refs += ["Iwasa T, Urasaki A, Kakihana Y, et al. Computational and experimental analyses for pathogenicity prediction of ACVRL1 missense variants in hereditary hemorrhagic telangiectasia. J Clin Med. 2023;12(15):5002. doi:10.3390/jcm12155002",
         "Mallet C, Lamribet K, Giraud S, et al. Functional analysis of endoglin mutations from hereditary hemorrhagic telangiectasia type 1 patients reveals different mechanisms for endoglin loss of function. Hum Mol Genet. 2015;24(4):1142-1154. doi:10.1093/hmg/ddu531",
         "Guez J, Goodrich JK, Moldovan MA, et al. Integrating 730,947 exome sequences with clinical literature improves gene discovery. medRxiv [Preprint]. 2026. doi:10.64898/2026.03.23.26349081"]
FB = json.load(open(D / "functional_benchmark/acvrl1_iwasa2023.json", encoding="utf-8")); S = FB["summary"]; ST = S["stats"]
TRI = json.load(open(D / "nonmissense_triage.json", encoding="utf-8"))
tri_t = [r for r in TRI if r["category"] == "truncating"]; tri_s = [r for r in TRI if r["category"] == "splice"]
canon = [r for r in tri_s if r["canonical"]]
nmdp = sum(r["nmd"].startswith("NMD predicted") for r in tri_t); nmde = sum(r["nmd"].startswith("NMD escape") for r in tri_t)
nmdn = sum(r["nmd"] == "n/a" for r in tri_t); nmdu = len(tri_t) - nmdp - nmde - nmdn

doc = Document(); st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
for s in doc.sections: s.left_margin = s.right_margin = Cm(2.5); s.top_margin = s.bottom_margin = Cm(2.3)
def H(t, l=1): doc.add_heading(t, level=l)
def P(t, italic=False, bold=False, hl=False):
    p = doc.add_paragraph(); r = p.add_run(t); r.italic = italic; r.bold = bold
    if hl: r.font.color.rgb = RGBColor(0xC0, 0, 0)
    p.paragraph_format.space_after = Pt(6); return p
_P_raw = P
_cmap = {}
def _remap(t):
    def f(m):
        new = []
        for x in m.group(1).split(","):
            k = int(x)
            if k not in _cmap: _cmap[k] = len(_cmap) + 1
            new.append(_cmap[k])
        return "[" + ",".join(str(n) for n in sorted(new)) + "]"
    return re.sub(r"\[(\d+(?:,\d+)*)\]", f, t)
def P(t, italic=False, bold=False, hl=False): return _P_raw(_remap(t), italic, bold, hl)
def T(hdr, rows, fs=9):
    t = doc.add_table(rows=1, cols=len(hdr)); t.style = "Light Grid Accent 1"
    for i, h in enumerate(hdr): t.rows[0].cells[i].text = h
    for r in rows:
        c = t.add_row().cells
        for i, x in enumerate(r): c[i].text = str(x)
    for row in t.rows:
        _trPr = row._tr.get_or_add_trPr(); _cs = OxmlElement("w:cantSplit"); _trPr.append(_cs)
        for c in row.cells:
            for p in c.paragraphs:
                for run in p.runs: run.font.size = Pt(fs)
    doc.add_paragraph()
def FIG(path, w, cap):
    doc.add_picture(str(path), width=Cm(w)); doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    p = doc.add_paragraph(); r = p.add_run(cap); r.italic = True; r.font.size = Pt(9.5)
def _fld(par, instr):
    for typ in ("begin", None, "end"):
        r = par.add_run()
        if typ:
            fc = OxmlElement("w:fldChar"); fc.set(qn("w:fldCharType"), typ); r._r.append(fc)
        else:
            it = OxmlElement("w:instrText"); it.set(qn("xml:space"), "preserve"); it.text = instr; r._r.append(it)
_sec = doc.sections[0]
_hp = _sec.header.paragraphs[0]; _hp.text = "Preprint, not peer reviewed | Not medical advice"; _hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
_fp = _sec.footer.paragraphs[0]; _fp.alignment = WD_ALIGN_PARAGRAPH.CENTER; _fp.add_run("Page "); _fld(_fp, " PAGE "); _fp.add_run(" of "); _fld(_fp, " NUMPAGES ")
for _p in (_hp, _fp):
    for _r in _p.runs: _r.font.size = Pt(8.5); _r.font.color.rgb = RGBColor(0x59, 0x59, 0x59)
def ci(g, k): e = E[g][k]; return f"{e['auc']:.2f} ({e['ci'][0]:.2f}-{e['ci'][1]:.2f})"

doc.add_heading("Structure-, conservation- and language-model-based prioritization of missense variants in the four hereditary hemorrhagic telangiectasia genes ENG, ACVRL1, SMAD4 and GDF2 for functional testing", 0)
P("Preprint, not yet peer reviewed. This is a research summary; it provides no medical advice, no dosing and no claim of therapeutic efficacy.", bold=True)
P("Ryan Pan (Independent researcher). Corresponding author: Ryan Pan, ryanpan.ra@gmail.com")
P("Keywords: hereditary hemorrhagic telangiectasia; variant of uncertain significance; epistaxis; iron-deficiency anemia; genetic testing; ENG; ACVRL1; SMAD4; GDF2; protein structure; ESM-2", italic=True)

H("Key points")
for t in ["Missense changes make up only 10-43% of pathogenic variants in the HHT genes, but they are often reported as variants of uncertain significance (VUS), which stalls diagnosis and family screening.",
          "Using public data only, we built transparent models: pathogenic missense residues lie preferentially in buried, conserved positions, and leave-one-gene-out AUCs were 0.85-0.98 (wide intervals where benign labels are few); the zero-shot language model ESM-2 was uninformative in SMAD4 (AUC 0.53).",
          "We propose 64 variants as a priority list for functional assays; scores agree in direction with a published ACVRL1 functional study, but only 4 variants in that study had wild-type-like function.",
          "We also triaged truncating and splice VUS with transparent rules, to order expert review; this is not classification.",
          "No score is clinical evidence: none replaces functional testing or may be used for an individual patient's diagnosis, screening or management."]:
    doc.add_paragraph(t, style="List Bullet")
H("Glossary", 2)
T(["Term", "Meaning"],
  [["VUS", "Variant of uncertain significance: evidence is insufficient to call it pathogenic or benign."],
   ["ClinVar", "Public database of variant interpretations; its classes are other people's conclusions, not independent evidence of causality."],
   ["ACMG/AMP", "Joint guideline for classifying variants; the scores here are not usable evidence under it."],
   ["AUC", "Ability to separate two classes (e.g. pathogenic vs benign); 0.5 = chance, 1 = perfect; intervals are wide with 4-5 examples."],
   ["Leave-one-gene-out", "Train on three genes and test on the fourth, avoiding leakage from the same gene."],
   ["REVEL, ESM-2", "REVEL is an ensemble missense predictor; ESM-2 is a protein language model that uses no clinical labels."],
   ["NMD", "Nonsense-mediated mRNA decay: premature-stop transcripts are usually degraded, lowering protein levels."],
   ["LOEUF", "Loss-of-function observed/expected upper-bound fraction (gnomAD); lower values mean stronger constraint against loss of function."],
   ["pLDDT", "AlphaFold per-residue confidence score (0-100); values of 70 or more were treated as confident."],
   ["Hi-C, TAD, PC1", "Hi-C: chromosome-conformation assay. TAD: topologically associating domain. PC1: first principal component of the contact matrix; positive values mark the A (active) compartment."],
   ["HUVEC", "Human umbilical vein endothelial cells, the source of the Hi-C data."],
   ["VCEP", "ClinGen Variant Curation Expert Panel (here the HHT panel cited in the Introduction)."],
   ["PP3, BP4, BS1, PVS1", "ACMG/AMP evidence codes: PP3, computational evidence supports a damaging effect; BP4, computational evidence supports no damaging effect; BS1, allele frequency higher than expected for the disorder (used at reduced strength, 'Supporting'); PVS1, null variant (for example nonsense or frameshift) in a gene where loss of function is a known mechanism."]], fs=9)

H("Abstract")
P("Background. Hereditary hemorrhagic telangiectasia (HHT) is caused mainly by haploinsufficiency of ENG, ACVRL1 and SMAD4; GDF2 is a rarer cause with weaker evidence [1,2]. Missense variants are frequently reported as variants of uncertain significance (VUS), and functional assays are the scarce resource.")
P("Methods. We mapped 2,527 ClinVar missense variants in the four genes to protein residues with our own transcript-coordinate code, computed burial and confidence from AlphaFold models, tested positional enrichment of pathogenic residues by permutation, and built interpretable logistic-regression models (structure, physicochemical change, ortholog conservation) evaluated by leave-one-gene-out cross-validation against ClinVar pathogenic/likely pathogenic versus benign/likely benign labels. We compared them with REVEL and with the zero-shot protein language model ESM-2 and combined the scores into a consensus list of 64 variants proposed for functional testing. We checked the scores against a published ACVRL1 functional study (25 variants) and triaged truncating and splice VUS with transparent rules.")
P(f"Results. Missense changes are a minority of pathogenic variants (ENG 14%, ACVRL1 43%, SMAD4 10%, GDF2 29%). Pathogenic residues were significantly buried in ENG and ACVRL1 (permutation p < 1e-4) and enriched in annotated domains in ACVRL1 and SMAD4. Pathogenic ACVRL1 ectodomain residues were not enriched at the BMP10 interface (16% vs 33%) and were mostly cysteines. Leave-one-gene-out AUCs were 0.93 (ENG), 0.93 (ACVRL1), 0.93 (SMAD4; 0.96 without conservation) and 0.98 (GDF2); conservation improved ENG and GDF2 but not SMAD4. Zero-shot ESM-2 reached AUC {ci('ACVRL1','ESM-2 (零樣本)')} in ACVRL1 and {ci('GDF2','ESM-2 (零樣本)')} in GDF2, {ci('ENG','ESM-2 (零樣本)')} in ENG, and {ci('SMAD4','ESM-2 (零樣本)')} in SMAD4 (no signal). Benign labels are scarce (ACVRL1 19, SMAD4 5) and GDF2 has only 4 pathogenic labels, so intervals are wide. Against the published ACVRL1 assay (21 loss-of-function, 4 wild-type-like variants) the v4 model and ESM-2 each gave AUC {S['auc']['v4']:.2f}, in agreement in direction only.")
P("Conclusions. Structure, conservation and a language-model score extrapolate across HHT genes and can order VUS for functional testing, but they are computational predictions that do not replace functional evidence and must not be used as ACMG/AMP evidence for individual patients. We release the full pipeline and the prioritized list so that functional laboratories can test and falsify it.")

H("1. Introduction")
P("HHT is an autosomal dominant vascular disorder in which pathogenic variants in the BMP9/BMP10-ALK1 (ACVRL1)-endoglin (ENG)-SMAD4 signaling axis predominate [1]. BMP9 (encoded by GDF2) and BMP10 are high-affinity ALK1 ligands and endoglin is a co-receptor; crystal structures of relevant complexes exist [4,5]. The ClinGen HHT variant curation expert panel has specified ACMG/AMP criteria for ENG and ACVRL1 and recommends REVEL for the computational criteria PP3/BP4 [6,7].")
P("For hematologists, recurrent epistaxis, gastrointestinal bleeding and iron-deficiency anemia are common clinical problems in HHT. The second international guidelines contain recommendations on epistaxis, gastrointestinal bleeding, anemia and iron deficiency, and pediatric care [1], and readers should consult them for the specific recommendations, including those on genetic testing. Genetic testing often returns a VUS, which limits how far a molecular result can support diagnosis and the testing of relatives.")
P("This study does not attempt clinical classification. Its aims were to (i) describe where pathogenic missense residues lie in protein structure in the four genes, (ii) build transparent models that extrapolate across genes, (iii) propose a prioritized list of VUS and conflicting variants for functional assays, (iv) place the genes in HUVEC chromatin context, (v) check the scores against a published functional dataset, and (vi) triage the truncating and splice variants of uncertain significance that missense analysis does not cover. All inputs are public; no patient data were used.")

H("2. Methods")
H("2.1 Data sources", 2)
P("ClinVar [8] release 2026-10-11 was obtained through the gnomAD API, supplemented with changes from 2026-10-12 to 2026-12-09 from NCBI E-utilities (23 reclassifications, 125 new missense records). Gene-disease validity and haploinsufficiency were taken from ClinGen [2] (queried 2026-12-07). gnomAD v4 [28] (the framework and constraint metrics of earlier releases are described in [9]) provided missense frequencies (grpmax filtering allele frequency), constraint and REVEL [7] scores. AlphaFold models [10,11] (AF-P17813-F1, AF-P37023-F1, AF-Q13485-F1, AF-Q9UK05-F1), PDB entries 6SF3 [5], 5HZW [4], 1U7V [12] and 5MEY [13], InterPro/Pfam [14] and Ensembl [15] (canonical transcripts ENST00000373203, ENST00000388922, ENST00000342988, ENST00000581492; GRCh38) were used for structure, domains, exons and one-to-one orthologs. HUVEC in situ Hi-C [17] was retrieved from the 3D Genome Browser 2.0 API [16] (dataset 120, GSE63525, hg38).")
H("2.2 Variant mapping", 2)
P("We did not use VEP. Genomic coordinates were converted to codons and translated directly from Ensembl exons (negative strand and multi-nucleotide changes supported), checking the reference base. A record changing two adjacent residues (ACVRL1 12-51913180-GGGCC-AGCCT, p.[Gly48Glu;Ala49Pro]) was kept as one record, excluded from training, scored per residue (maximum) and counted for both residues in enrichment. Twenty-five non-P/LP ClinVar missense records outside the canonical coding sequence were excluded. SMAD4 codons 496 and 500 cause Myhre syndrome with a mechanism different from HHT haploinsufficiency [18,19]; their 8 variants (4 ClinVar Pathogenic) were excluded from labels, enrichment and the prioritized list but still scored.")
H("2.3 Structural features and positional enrichment", 2)
P("Burial was the number of C-beta atoms (C-alpha for glycine) within 10 Å in the AlphaFold model. We compared pathogenic with random residues by 10,000 permutations for (a) fraction inside Pfam domains (all residues) and (b) mean burial (residues with pLDDT ≥ 70), and with benign residues by Fisher and Mann-Whitney tests. The ACVRL1-BMP10 interface came from assembly 1 (2:2 tetramer) of PDB 6SF3 [5]; interface residues had any heavy atom within 5 Å of BMP10, and testing was limited to resolved residues 30-105.")
H("2.4 Prediction models and evaluation", 2)
P("Logistic regression (standardized features, class-balanced weights) was trained on ClinVar P/LP (1) versus B/LB (0). Baseline features (M0): burial, pLDDT, in-domain, Grantham distance [20] (published Table 2 values), absolute hydropathy change [21], reference = Cys, reference = Gly, alternate = Pro. M1 added ortholog conservation: the fraction of Ensembl one-to-one orthologs keeping the human residue and the fraction showing substitutions. M2 added gnomAD benign proxies (grpmax FAF95 ≥ 1e-4, not P/LP or conflicting) to training. In the consensus list and the later sections, v3 denotes the baseline model M0 and v4 denotes M2 (baseline + conservation + benign proxies); SMAD4 is scored with v3. For SMAD4 we pre-specified four additional features before seeing results (paralog conservation, BLOSUM62 [22], relative solvent accessibility [23,24], known-complex interface); M3 = M1 + these, M4 = M0 + these. Evaluation was always leave-one-gene-out (train on three genes, test on the fourth) on ClinVar labels; 95% confidence intervals used 2,000 bootstraps; calibration used nested Platt scaling. REVEL was compared on the subset of variants present in gnomAD.")
H("2.5 Zero-shot protein language model", 2)
P("We used ESM-2 (650M parameters, esm2_t33_650M_UR50D, MIT license) [3]. Each position of each protein was masked once and the log-probabilities of the 20 amino acids recorded; the variant score is log p(alternate) − log p(reference). It was converted to a gene-wise percentile (the proportion of all possible single-residue substitutions in that protein that are less damaging by this score; higher = more damaging). No ClinVar labels were used, so no training leakage is possible.")
H("2.6 Consensus prioritization", 2)
P("Quotas: ENG, ACVRL1 and SMAD4 A6/B6/C4 variants each; GDF2 A2/B2; plus 12 controls (positive and negative). Tier A: VUS with v3 and v4 scores ≥ 0.8, REVEL missing or ≥ 0.644, and (ENG, ACVRL1, GDF2 only) ESM-2 percentile ≥ 0.5. Tier B: VUS with maximum disagreement ≥ 0.4 among v3, v4, REVEL and ESM-2, ranked by disagreement. Tier C: ClinVar conflicting-classification variants whose mean model score is closest to 0.5. SMAD4 used v3 only (see Results). One residue position was selected at most once. ESM-2 was applied only to genes where its leave-one-gene-out AUC showed signal; the thresholds were set before the final run and not tuned on labels.")
H("2.7 Chromatin context", 2)
P("TADs, loops (BEDPE), compartment PC1 (bigWig, 50 kb) and 10 kb contact matrices were retrieved from the public API; we computed each gene's TAD, distance to boundary, mean PC1 and loop anchors within 30 kb. This is descriptive only.")

H("2.8 Check against a published functional study", 2)
P("We used 25 ACVRL1 missense variants from Iwasa et al. 2023 [26], who measured BMP9-induced BRE-luciferase reporter activity and cell-surface staining in NIH-3T3 cells: 21 variants lost or markedly reduced signaling and 4 (D176Y, R200G, V205G, D235Y) behaved like wild type in every assay. Labels were read by hand from the paper text and legends, not from raw data. Seven of the 25 variants were absent from our data and were scored in a temporary copy with the same models and pipeline, after confirming that existing rows were unchanged. The v3 and v4 scores for ACVRL1 come from leave-one-gene-out models that never saw ACVRL1 labels. AUC was assessed with an exact Mann-Whitney test and 2,000 bootstraps. For ENG, the 31 missense mutants of Mallet et al. 2015 [27] (16 wild-type-like, 15 pathogenic) would be an ideal comparison, but the full variant-level table was not available to us, so it is not included.")
H("2.9 Rule-based triage of truncating and splice variants", 2)
P("The targets were ClinVar frameshift, nonsense, start-lost, splice and intronic variants within 20 nt of an exon classed as VUS or conflicting. For truncating variants we rebuilt the mutated coding sequence, located the first premature termination codon (PTC) and applied the rule that a PTC more than 50 nt upstream of the last exon-exon junction predicts nonsense-mediated mRNA decay (NMD). For splice variants we computed the distance to the nearest exon edge, whether a canonical GT/AG dinucleotide (positions ±1/2) is affected, and whether skipping the nearest exon preserves the reading frame. This ordering is for human review: no splice predictor such as SpliceAI and no RNA data were used. We checked the rule against ClinVar pathogenic/likely pathogenic frameshift and nonsense variants as a control.")

H("3. Results")
H("3.1 Gene-level evidence and variant types", 2)
T(["Gene", "ClinGen validity (HHT)", "Haploinsufficiency", "LOEUF", "ClinVar P/LP", "of which missense"],
  [["ENG", "Definitive", "Sufficient", "0.36", "613", "87 (14%)"], ["ACVRL1", "Definitive", "Sufficient", "0.56", "572", "246 (43%)"],
   ["SMAD4", "Definitive", "Sufficient", "0.21", "307", "31 (10%)"], ["GDF2", "Moderate", "No evidence", "1.51", "14", "4 (29%)"]])
P("Truncating variants predominate; missense changes make up 10-43% of pathogenic variants. GDF2 is Moderate, shows no haploinsufficiency evidence and is not constrained for loss of function (LOEUF ≈ 1.5), so its results should not be weighted equally with the other three genes. The ClinVar copy covers exons ±75 bp only.")
FIG(W / "_prep" / "fig1_variant_types.png", 14, "Figure 1. Consequence types of ClinVar pathogenic/likely pathogenic variants in the four genes.")
H("3.2 Pathogenic missense residues are buried and domain-localized", 2)
T(["Gene", "Pathogenic residues", "In domain (path vs all)", "p", "Burial (path vs all)", "p"],
  [["ENG", "63", "21% vs 23%", "0.751", "21.2 vs 16.3", "<1e-4"], ["ACVRL1", "123", "84% vs 62%", "<1e-4", "20.6 vs 16.7", "<1e-4"], ["SMAD4", "19", "90% vs 56%", "0.0021", "19.3 vs 17.3", "0.045"]])
P("Pathogenic residues were more buried in all three main genes (strongly in ENG and ACVRL1; borderline in SMAD4 with 19 residues, Myhre codons already excluded). ACVRL1 (kinase and GS regions) and SMAD4 (MH1/MH2) were enriched in Pfam domains; ENG was not, possibly because the Pfam annotation we retrieved marks only residues 45-197 of ENG. Burial also differed from benign residues in ENG and ACVRL1 (p = 3e-11 and 2.5e-05).")
H("3.3 ACVRL1-BMP10 interface", 2)
P("In assembly 1, 25 of 76 resolved ACVRL1 residues contact BMP10. Of 19 pathogenic residues in the resolved segment only 3 (W50, C69, G79; 16%) were at the interface, versus 33% of all residues (enrichment p = 0.986; depletion p = 0.054). Ten of the 19 were cysteines, more consistent with disruption of disulfide bonds and the three-finger fold than with loss of ligand contact. Power is limited (only 2 benign residues).")
H("3.4 Missense prediction models", 2)
T(["Gene", "P/B labels", "M0", "M1 (+conservation)", "M2 (+benign proxy)"],
  [["ENG", "86/111", "0.846 (0.79-0.90)", "0.929 (0.89-0.96)", "0.926 (0.89-0.96)"], ["ACVRL1", "241/19", "0.927 (0.86-0.98)", "0.933 (0.87-0.98)", "0.933 (0.87-0.98)"],
   ["SMAD4", "27/5", "0.956 (0.84-1.00)", "0.926 (0.77-1.00)", "0.919 (0.76-1.00)"], ["GDF2", "4/22", "0.886 (0.68-1.00)", "0.977 (0.90-1.00)", "0.977 (0.91-1.00)"]])
FIG(W / "figures" / "HHT_model_v4_LOGO_AUC.png", 15, "Figure 2. Leave-one-gene-out AUC with 95% bootstrap confidence intervals.")
P("Conservation was the main gain: ENG rose from 0.846 to 0.929 (lower bound 0.79 to 0.89) and GDF2 from 0.89 to 0.98; ACVRL1 was unchanged. Benign proxies from gnomAD had little effect (no usable proxies remained at the VCEP BS1_Supporting threshold of grpmax FAF > 0.08% [6] after removing ClinVar B/LB; 20 at 1e-4). On the subset present in gnomAD (ENG 116, ACVRL1 46 variants) REVEL reached 0.90 versus 0.87 (ENG) and 0.90 versus 0.90 (ACVRL1) for M1; REVEL may overlap with ClinVar training data and this subset favors common variants.")
P("SMAD4 was an exception. Its VUS lie at positions with median conserved fraction 0.98, which saturates the conservation features and shifts v4 scores upward (VUS with p ≥ 0.8: 91 with v3, 292 with v4) without AUC improvement (only 5 benign labels). We therefore ranked SMAD4 with the baseline model. The four pre-specified SMAD4 features did not demonstrably help: M3 0.941 (paired difference +0.015, 95% CI −0.03 to +0.08) and M4 0.970 (+0.015, CI −0.04 to +0.09). The interface feature was the strongest single predictor (17/27 pathogenic versus 0/5 benign at the interface), but 4 of the 5 benign residues lie in the linker, which has no resolved structure, so the value there means 'not covered' rather than 'known non-interface'. Calibrated scores depend on training-gene label composition (about 94% of ACVRL1 labels are pathogenic) and should be used for ranking only.")
P("External functional data were sparse: MaveDB holds no multiplexed assay for any of the four genes. In a published SMAD4 reporter assay [25], all 8 missense variants tested lost function (W101C partially) and all received high scores here (D351N 0.48 with the baseline), but no benign variants were tested, so the study cannot supply benign labels.")
H("3.5 Zero-shot ESM-2", 2)
rows = []
for g in ["ENG", "ACVRL1", "SMAD4", "GDF2"]:
    rows.append([g, f"{E[g]['n_P']}/{E[g]['n_B']}", ci(g, "ESM-2 (零樣本)"), ci(g, "v3"), ci(g, "v4")])
T(["Gene", "P/B", "ESM-2 AUC (95% CI)", "Baseline (v3)", "+Conservation (v4)"], rows)
P("Note: evaluated on the same label set as Section 3.4 (multi-nucleotide records excluded). ESM-2 discriminated well in ACVRL1 and GDF2 and somewhat less than the conservation-based model in ENG. Among VUS in ENG and ACVRL1 its Spearman correlation with the other scores was −0.11 to 0.36, i.e. it carries partly independent information. In SMAD4 its AUC was 0.53 (0.31-0.74) and we did not use it there. We have not tested why; sequence-only models may miss the MH2 homotrimer interface, but this is a hypothesis. Confidence intervals are wide (ACVRL1 19 benign, GDF2 4 pathogenic, SMAD4 5 benign).", italic=False)
H("3.6 Prioritized list for functional testing", 2)
P(f"The consensus list has 64 variants (Supplementary Table 1): tier A 20, tier B 20, tier C 12, controls 12 (6 positive, 6 negative); 1,996 VUS or conflicting variants were rankable. Adding ESM-2 retained {kept} of the 64 entries and replaced {64 - kept} (ENG 5, ACVRL1 8, GDF2 1) without changing tier quotas. Replaced variants were not judged benign; they ranked below the quota. Tier B disagreement was directional by gene: in ENG mostly high baseline score but low conservation-based score (poorly conserved position); in ACVRL1 and SMAD4 mostly high REVEL with a low model score. Functional results would show which evidence type is more reliable in each gene.")
H("3.7 HUVEC chromatin context", 2)
T(["Gene", "TAD (hg38)", "TSS to boundary", "Compartment (PC1)", "Loops"],
  [["ENG", "chr9:127,425,000-128,125,000", "270 kb", "A (+0.70)", "loop encloses gene"], ["ACVRL1", "chr12:51,350,000-52,100,000", "192 kb", "A (+1.00)", "loop encloses gene"],
   ["SMAD4", "chr18:50,775,000-51,100,000", "70 kb", "B (−0.03)", "5 anchors ≤ 30 kb"], ["GDF2", "chr10:44,900,000-48,675,000 (artifact)", "1,347 kb", "B (−0.18)", "none"]])
FIG(W / "figures" / "HHT_HUVEC_HiC_gene_context.png", 16, "Figure 3. HUVEC Hi-C (GSE63525, hg38, 10 kb) around each gene (±500 kb). Dashed lines: TADs; green circles: loops; orange: gene body; lower track: PC1.")
P("ENG (700 kb TAD) and ACVRL1 (750 kb TAD) lie inside their TADs in the A compartment, each enclosed by a loop of about 140 and 80 kb. The SMAD4 3′ end lies about 15 kb from a boundary shared by five loop anchors, with PC1 near 0. GDF2 lies in the B compartment, consistent with liver-predominant expression, but signal covers only about 0.36 Mb and the 3.8 Mb TAD is a calling artifact. This is descriptive context and does not imply regulatory relationships; Hi-C is from normal HUVEC, not patient or lesion cells.")

H("3.8 Comparison with a published ACVRL1 functional study", 2)
rk = S["rank_of_wtlike"]["v4"]
P(f"Among the 25 variants, v3, v4 and ESM-2 separated loss-of-function ({S['n_loss']}) from wild-type-like ({S['n_wtlike']}) variants with AUC {ST['v3']['auc']:.2f} (95% CI {ST['v3']['ci95'][0]:.2f}-{ST['v3']['ci95'][1]:.2f}; one-sided p = {ST['v3']['p_one_sided']:.3f}), {ST['v4']['auc']:.2f} ({ST['v4']['ci95'][0]:.2f}-{ST['v4']['ci95'][1]:.2f}; p = {ST['v4']['p_one_sided']:.3f}) and {ST['esm_pct']['auc']:.2f} ({ST['esm_pct']['ci95'][0]:.2f}-{ST['esm_pct']['ci95'][1]:.2f}; p = {ST['esm_pct']['p_one_sided']:.3f}). The four wild-type-like variants ranked, in v4 (1 = most pathogenic-like of 25), D176Y {rk['D176Y']}, R200G {rk['R200G']}, V205G {rk['V205G']} and D235Y {rk['D235Y']}.")
P("Interpretation must be cautious: (i) with only 4 wild-type-like variants the interval is wide, and this shows agreement in direction, not an estimate of accuracy; (ii) all 4 have been reported in HHT patients [26], so normal in-vitro function does not mean benign, and the original paper also predicted that D235Y might create an aberrant splice site, not experimentally tested; (iii) most of the 21 loss-of-function variants are also ClinVar P/LP, so this is not fully independent new evidence; (iv) it is a single cell system and a single study.")
H("3.9 Triage of truncating and splice variants", 2)
P(f"In our ClinVar copy, {len(tri_t)} truncating and {len(tri_s)} splice-related variants of uncertain or conflicting significance were found (duplicate ClinVar records counted per row). Rule check: for ClinVar P/LP frameshift and nonsense variants, NMD was predicted for 376/395 in ENG (1 escape, 18 unmapped), 221/261 in ACVRL1 (30, 10) and 191/239 in SMAD4 (41, 7). The rule therefore performs cleanly in ENG but leaves about 11-17% as 'possible NMD escape' in ACVRL1 and SMAD4, so it cannot by itself decide pathogenicity.")
P(f"Of the {len(tri_t)} truncating variants, NMD was predicted for {nmdp} (ENG 1, ACVRL1 1, SMAD4 4, GDF2 3), possible escape for {nmde}, start-lost for {nmdn}, and unmapped or near the end of the coding sequence for {nmdu}. Of the {len(tri_s)} splice-related variants, {len(canon)} hit the canonical GT/AG dinucleotide (SMAD4 15, ENG 3, ACVRL1 2); 12 of these are labeled splice donor/acceptor by ClinVar and 7 also appear in gnomAD, so their frequency needs review. Whether PVS1 applies depends on in-frame exons, the last exon and other factors and should be judged by genetics professionals; this triage only orders manual review.")

H("4. Discussion")
P("Pathogenic missense residues in HHT genes preferentially lie in buried, domain-localized and conserved positions, in line with missense variants acting mainly by destabilizing folding rather than by removing specific contacts; this is consistent with the observation that pathogenic ACVRL1 ectodomain residues are mostly cysteines and are not concentrated at the ligand interface. Such features extrapolate across genes (leave-one-gene-out AUC 0.85-0.98) so that genes with few benign labels can still be ranked.")
P("The metrics nevertheless do not support using any single model as a classifier: intervals are wide in SMAD4 and GDF2, calibration depends on label composition, and models disagree on intermediate-scoring variants (adding ESM-2 replaced 14 of the 64 entries of the consensus list, Section 3.6). The consensus design separates agreement among models (suited to confirmatory experiments) from maximal disagreement (suited to experiments that would resolve the most uncertainty).")
H("4.1 Relevance to clinical and hematology practice (not medical advice)", 2)
P("This study does not change the clinical classification of any variant: a VUS on a test report remains a VUS, and diagnosis and management should rest on clinical findings, family history and specialist assessment (see the international guidelines [1]). A high score does not mean pathogenic, and a low score does not mean benign.")
for t in ["For functional laboratories: a transparent, falsifiable list to decide which variants to test first, shortening the time to VUS reclassification.",
          "For genetic counseling: context for why a given VUS merits follow-up, and which results should not be over-interpreted (for example four ACVRL1 variants with normal in-vitro function that have been reported in patients).",
          "Hematologists can help by recording the phenotype of VUS carriers in detail (epistaxis, gastrointestinal bleeding, degree of anemia and iron deficiency, results of vascular malformation screening) together with family segregation data, and, with the patient's consent, passing them to the testing laboratory or an HHT center; segregation and phenotype specificity are evidence usable for ACMG/AMP reclassification (the ENG and ACVRL1 specifications are in [6]).",
          "What not to do: use these scores to decide diagnosis, screening or drug treatment, or to act on family members."]:
    doc.add_paragraph(t, style="List Bullet")
H("4.2 Limitations", 2)
for t in ["ClinVar labels carry submission and review bias; some P/LP missense have 0-1 stars; and pathogenic variants in one gene may reflect different disease mechanisms (SMAD4 Myhre codons were excluded). Training and evaluating on ClinVar, and comparing with predictors such as REVEL, carries circularity risk.",
          "Benign labels are very scarce (ACVRL1 19, SMAD4 5); GDF2 has 4 pathogenic labels and weaker disease evidence. Results for these genes are exploratory.",
          "Conservation used only one-to-one ortholog identity fractions without alignment-depth weighting and loses discrimination in highly conserved SMAD4; the additional SMAD4 features could not show improvement with 5 benign labels.",
          "AlphaFold monomer models do not capture oligomeric interfaces or dynamics; interface features cover only four resolved crystal segments, and unresolved regions were coded as non-interface.",
          "ESM-2 is sequence-only, and its failure in SMAD4 is unexplained. Variants entered into the list after adding ESM-2 have not been individually assessed for experimental feasibility.",
          "The functional comparison has only 4 wild-type-like variants and labels read by hand from a paper; the ENG comparison (31 mutants) was not possible without the full table. The truncating/splice triage is rule-based, with no splice predictor or RNA evidence, and transcripts were fixed to one per gene.",
          "Variants outside the canonical transcript (25) are out of scope. Hi-C is from normal HUVEC; TAD/loop-calling methods are not stated by the source API.",
          "No score has been functionally validated; none can serve as ACMG/AMP evidence (including PP3/BP4) or be used for diagnosis or management of an individual patient."]:
    doc.add_paragraph(t, style="List Bullet")
H("5. Conclusions")
P("Structure, physicochemical change, ortholog conservation and a zero-shot language model together can rank HHT missense variants across genes. Conservation helps in ENG and GDF2 but not in the highly conserved SMAD4, and ESM-2 helps in ACVRL1, GDF2 and ENG but not SMAD4. We propose the 64-variant list as a starting point for functional assays and suggest feeding the results back to recalibrate the models; until functional evidence exists, every score is only a ranking aid and must not be used for an individual patient's diagnosis or management. Joint collection of phenotype and family data by hematology and genetics teams will be key to reclassifying these variants.")

H("Data and code availability")
P("Code and data repository: https://github.com/a0988148626-hash/hht-variant-analysis . It contains scripts (mapping, models, ESM-2 scoring, consensus, Hi-C, functional comparison, truncating/splice triage), derived data tables and the consensus list, figures, a 3D viewer and a README with run instructions; code is under the MIT license. All inputs are public; retrieval dates are in Section 2.1. REVEL scores are not redistributed in the repository and the REVEL column is omitted from Supplementary Table 1 because redistribution terms were not verified; other sources (ClinVar, gnomAD, PDB, AlphaFold DB, Ensembl, ESM-2) allow redistribution of derived tables with attribution.")
P("Archived release (v1.0.1) DOI: 10.5281/zenodo.25297672 (https://doi.org/10.5281/zenodo.25297672). DOI for all versions: 10.5281/zenodo.25297123 (https://doi.org/10.5281/zenodo.25297123).")
H("Declarations")
P("Author contributions: R.P. designed the study and is responsible for checking and for all content; AI tools assisted with analysis and writing (see below).")
P("Competing interests: The author declares no financial competing interests.")
P("Funding: This research received no specific funding.")
P("Ethics: Only public, aggregate, non-identifiable data were used; no individual's genetic or clinical data were used, so ethics review was not sought.")
P("Use of AI tools: The author used Anthropic's large language model Claude to help write analysis code, generate figures, draft and revise the manuscript, and search and check the literature. The author directed the study, interpreted the results and is responsible for the accuracy, integrity and originality of the work, including AI-assisted parts. Claude is not an author.")
P("Notice: This is a research manuscript; it provides no medical advice, no treatment or dosing recommendation and no claim of therapeutic efficacy.", italic=True)

H("References")
_missing = [k for k in range(1, len(refs) + 1) if k not in _cmap]
assert not _missing, ("uncited references", _missing)
for new, old in sorted((v, k) for k, v in _cmap.items()): _P_raw(f"[{new}] {refs[old-1]}")

doc.add_page_break(); H("Supplementary Table 1. Consensus list of 64 variants for functional testing")
tl = {"A": "A predicted LOF-like", "B": "B model disagreement", "C": "C ClinVar conflict", "Co": "Control"}
rows = []
for r in cons:
    t = r["tier_c"]; tier = "Control (+)" if t.startswith("Control") and "positive" in t else "Control (−)" if t.startswith("Control") else tl[t[0]] if t[0] in "ABC" else t
    rows.append([r["gene"], r["protein_change"], tier, r["clin"].replace("Conflicting classifications of pathogenicity", "Conflicting").replace("Uncertain significance", "VUS"),
                 r["p_v3"], r["p_v4"] if r["gene"] != "SMAD4" else "—", (r.get("esm_pct") or "—") if r["gene"] != "SMAD4" else "—"])
P("REVEL values are omitted (redistribution terms not verified); tier A required REVEL to be missing or not contradicting, and tier B used REVEL in the disagreement score.", italic=True)
T(["Gene", "Variant", "Tier", "ClinVar", "v3", "v4", "ESM-2 pct"], rows, fs=8)
out = W / "deliverables" / "HHT_preprint_manuscript_public.docx"; doc.save(out); print(out)
