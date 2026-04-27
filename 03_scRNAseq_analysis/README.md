# 03 — Single-cell RNA-seq analysis

Jupyter notebooks for re-analysis of three publicly available scRNA-seq datasets of human chondrocytes (Fig. 8 and Supplementary Fig. 6 of the manuscript), using Scanpy (Python).

## Datasets

| GEO | Reference | Comparison | Cells |
|---|---|---|---|
| **GSE104782** | Ji *et al.* 2019 *Ann Rheum Dis* | OA chondrocyte atlas (7 subpopulations) | 1,464 chondrocytes from 10 OA donors |
| **GSE152805** | Chou *et al.* 2020 *Sci Rep* | Paired medial (damaged) vs lateral (intact) tibial plateau, same OA knees | 26,192 chondrocytes from 3 paired donors |
| **GSE169454** | Fu *et al.* 2021 *Ann Rheum Dis* | OA vs non-arthritic cartilage | ~68,000 chondrocytes from 4 OA + 3 non-arthritic donors |

## Notebooks

### `GSE104782_analysis.ipynb`
- UMAP of 7 chondrocyte subpopulations (EC, RegC, ProC, preHTC, HTC, FC, HomC)
- COL6A1, COL6A2, COL6A3 expression UMAP feature plots (Fig. 8B–D)
- Per-cell COL6 module score (mean of log-normalised COL6A1/A2/A3)
- DEG analysis: COL6-high (top quartile) vs COL6-low (bottom quartile) chondrocytes (Wilcoxon rank-sum + BH correction)
- GO Biological Process enrichment via GSEApy (Fig. 8E)
- HSS knee score correlation with per-donor COL6 expression (Supplementary Fig. 6C)

### `GSE152805_analysis.ipynb`
- Paired within-donor analysis: medial (damaged) vs lateral (intact) tibial plateau
- COL6 score computation and box plot (Fig. 8N)
- Paired *t*-test across 3 paired donors

### `GSE169454_analysis.ipynb`
- UMAP coloured by chondrocyte cluster (Fig. 8F) and condition (Fig. 8G; OA vs non-arthritic)
- COL6A1, COL6A2, COL6A3 UMAP feature plots (Fig. 8H–J)
- Split violin plots of COL6 expression by cluster × condition (Fig. 8K–M)
- HomC excluded due to low cell number; preHTC and HTC merged into pre/HTC cluster
- DEG analysis: COL6-high vs COL6-low (Supplementary Fig. 6D)

## Pipeline overview

```
Public 10X count matrix (GEO)
    ↓
Scanpy preprocessing: QC filter → normalisation → log1p
    ↓
Cluster annotation following Ji 2019 marker genes
    ↓
COL6 module score (mean log-normalised COL6A1/A2/A3)
    ↓
Stratify cells by COL6 quartile (top 25% vs bottom 25%)
    ↓
DEG: sc.tl.rank_genes_groups (Wilcoxon + BH)
    ↓
GO BP enrichment: GSEApy enrichr against GO_Biological_Process_2023
    ↓
Visualisation: UMAP, violin, dot plot, heatmap
```

## Requirements

```bash
pip install scanpy>=1.12 anndata pandas numpy scipy matplotlib seaborn gseapy jupyter
```

Python ≥ 3.10 recommended.

## Notes

- Cluster annotations in GSE104782 follow the original publication (Ji *et al.* 2019).
- For GSE169454, HomC was excluded from quantitative comparisons due to low cell counts (< 100 per condition); preHTC and HTC clusters were merged into a single pre/HTC group based on cell number and marker overlap.
- COL6 module score is computed as the mean of log-normalised expression of COL6A1, COL6A2 and COL6A3 per cell.
