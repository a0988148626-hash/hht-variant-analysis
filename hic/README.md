# Hi-C (HUVEC, hg38)

Source: 3D Genome Browser 2.0, dataset 120 = HUVEC in situ Hi-C (GSE63525, Rao 2014).

- `api/`: cached API responses (TAD `tad.raw`, loops `loop.raw`, PC1 `pc1.raw`, per-gene heatmaps `<gene>_heat.json`).
- `hic_gene_context.csv`, `hic_gene_context.json`: per-gene TAD/loop/PC1 context (built by `scripts/hic_gene_context.py`).

Figures are drawn by `scripts/hic_gene_figures.py` into `figures/HHT_HUVEC_HiC_gene_context.png`. Context only; no causal conclusion.
