# HHT gene variant analysis (ENG, ACVRL1, SMAD4, GDF2)

Prioritising missense variants of uncertain significance in the four hereditary haemorrhagic telangiectasia (HHT) genes for functional testing, using public data only. No patient data are used.

> **Research summary, not medical advice.** The scores are uncalibrated, are not ACMG/AMP evidence, and must not be used for individual diagnosis or management. Nothing here claims a treatment effect in HHT. ClinVar classifications are not independent causal evidence, and the evidence for GDF2 is weak. Not peer reviewed.

繁體中文簡述：以公開資料庫（ClinVar、gnomAD v4、AlphaFold、Ensembl、HUVEC Hi-C、ESM-2）為 ENG、ACVRL1、SMAD4、GDF2 的錯義變異排序，產出 64 筆功能試驗優先清單，並對照已發表的 ACVRL1 功能試驗、初篩截斷與剪接變異。僅為研究整理，非醫療建議，不可用於個別病人的診斷或處置。中文稿見 `manuscript/`。

## What is in here

| Item | Result |
|---|---|
| ClinVar variant types | P/LP missense is only 10–43% of pathogenic variants per gene |
| Residue mapping | 2,527 missense variants mapped from GRCh38 to residues |
| Enrichment tests | 10,000 permutations; burial (Cβ 10 Å), pLDDT ≥ 70, Pfam domains |
| Models | v3 (8 structural/physicochemical features), v4 (adds conservation), v5 (SMAD4-oriented features); logistic regression; leave-one-gene-out (LOGO) evaluation |
| Zero-shot predictor | ESM-2 650M masked-marginal LLR, used for ENG/ACVRL1/GDF2 only (SMAD4 AUC 0.53, no signal) |
| Aim 1 list | 64 variants: A 20 (predicted loss of function), B 20 (largest disagreement), C 12 (conflicting ClinVar), 12 controls |
| External check | 25 ACVRL1 variants from a published functional study (Iwasa et al. 2023): AUC about 0.83–0.91, only 4 wild-type-like variants |
| Non-missense triage | Rule-based NMD/splice prioritisation of ClinVar VUS and conflicting truncating/splice variants (for expert review, not classification) |
| Hi-C context | HUVEC in situ Hi-C (GSE63525, hg38) TAD/loop context for each gene |

LOGO AUC, ESM-2 evaluated on the same label set (95% CI):

| Gene | ESM-2 | v3 | v4 |
|---|---|---|---|
| ENG (86 P / 111 B) | 0.81 (0.75–0.87) | 0.85 | 0.93 |
| ACVRL1 (241 / 19) | 0.96 (0.91–0.99) | 0.93 | 0.93 |
| SMAD4 (27 / 5) | 0.53 (0.31–0.74) | 0.96 | 0.92 |
| GDF2 (4 / 22) | 0.97 (0.89–1.00) | 0.89 | 0.98 |

Small classes (SMAD4 benign n = 5, GDF2 pathogenic n = 4) make these estimates unstable.

## Layout

```
scripts/        analysis pipeline (run with python -I <script> <project root>)
data/           inputs and outputs (JSON/CSV)
  v3/ v4/ v5/   model outputs per version
  consensus/    final Aim 1 list (ESM-2 swaps included)
  esm2/         ESM-2 log-probabilities, per-variant scores, evaluation
  functional_benchmark/  comparison with the published ACVRL1 functional study
  vep_crosscheck/        cross-check of our residue mapping against Ensembl VEP
  sensitivity_stars/     leave-one-gene-out AUC with ClinVar labels restricted to 2+ review stars
  refresh_2026-12-09/    ClinVar records after the 2026-12-09 refresh (input to the VEP reverse check)
structures/     AlphaFold models and RCSB PDB entries
hic/            HUVEC Hi-C API caches and per-gene context tables
figures/        PNG figures
viewers/        standalone interactive 3D viewer (3Dmol.js, REVEL removed)
manuscript/     English and Chinese manuscripts (docx; English PDF), submission checklist
```

## REVEL scores are not redistributed

REVEL scores (Ioannidis et al. 2016) were used in the original analysis, but this repository does **not** include them, because their redistribution terms were not verified. Columns and fields named `revel` were removed from the tables here. Consequently:

- The A-tier rule "REVEL not contradicting" and the REVEL-based disagreement values in the shipped tables cannot be recomputed from this repository alone; they are kept as originally derived.
- To regenerate everything, run `fetch_predictors_orthologs.py`, which downloads REVEL for the variants from public sources under their terms, and then the pipeline below.
- The interactive 3D viewer `viewers/HHT_missense_3D_viewer_v4_public.html` is a copy with the REVEL values removed from the tooltips. It is bilingual (English / Traditional Chinese): the language follows the browser setting, the button at the top left switches it, and `?lang=zh` or `?lang=en` in the address forces one. `scripts/make_bilingual_viewer.py` adds the toggle to a single-language viewer. Open it in a browser with WebGL; rotate by dragging, zoom with the wheel. `build_viewer_v4.py` rebuilds the full version (with REVEL) after you fetch REVEL yourself.

## Pipeline order

1. `fetch_gnomad_v4.py`, `fetch_predictors_orthologs.py`, `fetch_clinvar_refresh.py`: gnomAD v4, REVEL, Ensembl orthologues and paralogues, ClinVar (public APIs).
2. `map_multibase_variants.py`: map multi-base substitutions to residues.
3. `pipeline_v3.py` → `pipeline_v4.py` → `features_v5.py` → `pipeline_v5.py`: features, models, LOGO evaluation.
4. `esm2_masked_marginals.py` → `esm2_score_variants.py`: ESM-2 scores and AUC (a GPU or patience on CPU; weights come from the Hugging Face cache).
5. `hic_gene_context.py`, `hic_gene_figures.py`: Hi-C context.
6. `aim1_consensus.py`, `add_external_candidates.py`: final priority list.
7. `functional_benchmark_acvrl1.py`, `nonmissense_triage.py`: external functional check and truncating/splice triage.
8. `run_refresh.py`: ClinVar refresh check on a temporary copy.
9. `vep_crosscheck.py`: compares our mapping with Ensembl VEP (REST; sends only public variant coordinates). `sensitivity_stars.py`: repeats the leave-one-gene-out evaluation with ClinVar labels restricted to 2+ review stars (the unrestricted run reproduces the published AUCs).

Scripts take the project root as an argument, so keep the folder layout as is. Always run Python with `-I`. Requirements: Python 3.11+ and `requirements.txt` (ESM-2 also needs `torch` and `transformers`; versions are not pinned and were not tested on a clean environment).

## Data sources and licences

- **Code**: MIT, see `LICENSE`.
- **Derived tables and figures**: built from the public sources below; please cite those sources and respect their terms.
- ClinVar and gnomAD (open), AlphaFold DB (CC BY 4.0), RCSB PDB, Ensembl, UniProt, 3D Genome Browser 2.0 with HUVEC Hi-C from Rao et al. 2014 (GSE63525), ESM-2 (MIT).

## Limitations

- ClinVar labels have submission bias; benign labels are scarce (ACVRL1 19, SMAD4 5); GDF2 has only 4 pathogenic labels.
- Models are uncalibrated and trained on ClinVar classifications, so there is circularity risk. Restricting labels to 2+ review stars left ENG unchanged (AUC 0.91-0.92) but left too few benign labels in the other genes (ACVRL1 9, SMAD4 3) to be informative.
- Two ENG VUS (p.Met183Ile, p.Met183Val) were missed because their ClinVar records were attached to a non-canonical transcript (found by the VEP cross-check).
- The 14 variants swapped in by ESM-2 have not had a lab-feasibility review.
- The truncating/splice triage is rule-based; it uses no splice predictor or RNA data.

## Citation

Pan R. HHT gene variant analysis (ENG, ACVRL1, SMAD4, GDF2). 2026. Repository DOI: to be added after archiving.

## AI assistance

The analysis code, figures and manuscript drafts were produced with AI assistance (Claude, Anthropic) under the author's direction. The author is responsible for the content. Claude is not an author.
