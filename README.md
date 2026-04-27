# OACh-Aptamer cell-SELEX

Custom code accompanying the paper:

> **Identification of An Aptamer That Specifically Targets Human Osteoarthritic Chondrocytes**
> Huaizhi Chen, Zijian Ye, Jasmijn V. Korpershoek, Laura B. Creemers, Yeter Dilek, Kelly Warmink, Günter Mayer, Harrie Weinans, Jaqueline Lourdes Rios.
> *Nature Communications* (under review).

This repository contains the analysis pipelines used to process the next-generation sequencing data from cell-SELEX, bulk RNA-seq re-analyses of human cartilage transcriptomes, and single-cell RNA-seq re-analyses of human chondrocyte atlases.

## Contents

```
OACh-Aptamer-cellSELEX/
├── 01_SELEX_NGS_analysis/         # SELEX library NGS analysis (Fig. 2)
│   ├── shannon_gc_analysis.py
│   └── per_position_base_composition.py
│
├── 02_BulkRNAseq_analysis/        # Bulk RNA-seq DESeq2 pipelines (Fig. 7)
│   ├── GEO_BulkRNA.R
│   └── GSE168505_COL6_DESeq2_pipeline.R
│
├── 03_scRNAseq_analysis/          # scRNA-seq analyses with Scanpy (Fig. 8, SI Fig. 6)
│   ├── GSE104782_analysis.ipynb
│   ├── GSE152805_analysis.ipynb
│   └── GSE169454_analysis.ipynb
│
├── README.md                      # This file
├── LICENSE                        # MIT License
└── requirements.txt               # Python dependencies
```

## What each module does

### 01 · SELEX NGS analysis

Processes paired-end Illumina reads from the cell-SELEX library after demultiplexing and primer trimming (Galaxy / Cutadapt; not included here as it uses standard Galaxy tools).

| Script | Description | Figure |
|---|---|---|
| `shannon_gc_analysis.py` | Computes Shannon diversity (H) and GC content per SELEX round from collapsed unique-sequence FASTA files. | Fig. 2A |
| `per_position_base_composition.py` | Computes per-position nucleotide proportions (A, C, G, T) across the 40-nt random region for round 1 (initial random library) and round 14 (enriched library). | Fig. 2D, E |

Inputs are FASTA files of collapsed unique sequences with header `>rank-count` (e.g., `>1-748026`). Read counts per unique sequence are weighted into the diversity and base-composition metrics.

### 02 · Bulk RNA-seq DESeq2 analysis

Re-analysis of three publicly available bulk RNA-seq datasets:
- **GSE168505** (Fu *et al.*, 2021): non-arthritic vs OA cartilage
- **GSE179716** (Wang *et al.*, 2022): paired preserved vs damaged cartilage from same OA knee
- **GSE111358** (Ajekigbe *et al.*, 2019): NOF fracture controls vs OA

Pipeline: raw count import → DESeq2 (negative binomial GLM, Wald test) → Benjamini–Hochberg adjustment → COL6A1 / COL6A2 / COL6A3 boxplot generation.

### 03 · Single-cell RNA-seq analysis (Scanpy / Python)

Re-analysis of three publicly available scRNA-seq datasets:
- **GSE104782** (Ji *et al.*, 2019): OA chondrocyte atlas, 7-cluster annotation, COL6 distribution, GO enrichment, HSS correlation
- **GSE152805** (Chou *et al.*, 2020): paired medial (damaged) vs lateral (intact) tibial plateau cartilage, COL6 score
- **GSE169454** (Fu *et al.*, 2021): OA vs non-arthritic single-cell, FC subpopulation identification

Pipeline: 10x output → Scanpy preprocessing (QC, normalisation, log-transform) → cluster annotation (following Ji 2019) → COL6 module score → DEG (Wilcoxon rank-sum + BH correction) → GSEApy GO enrichment → UMAP / violin plot generation.

## Requirements

### Python (≥ 3.10)
- `scanpy` (≥ 1.12)
- `pandas`, `numpy`, `scipy`
- `matplotlib`, `seaborn`
- `gseapy`
- `jupyter` (for `.ipynb` files)

Install: `pip install -r requirements.txt`

### R (≥ 4.5)
- `DESeq2` (Bioconductor)
- `tidyverse`
- `GEOquery`
- `pheatmap`, `ggplot2`

Install in R:
```R
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "GEOquery"))
install.packages(c("tidyverse", "pheatmap", "ggplot2"))
```

## Data sources

Sequencing data generated in this study are deposited to NCBI SRA under BioProject **PRJNA1458241** (28 BioSamples, SAMN57499432–SAMN57499459). Public datasets re-analysed here are listed in Methods of the manuscript and are accessible through their respective GEO accessions: GSE168505, GSE179716, GSE111358 (bulk RNA-seq); GSE104782, GSE152805, GSE169454 (scRNA-seq).

## Citation

If you use this code, please cite:

> Chen, H. *et al.* Identification of An Aptamer That Specifically Targets Human Osteoarthritic Chondrocytes. *Nature Communications* (in press).

Code archived at Zenodo: [DOI to be assigned upon release]

## Contact

Huaizhi Chen — Department of Orthopaedic, University Medical Center Utrecht
chenhuaizhi123456@gmail.com

## License

MIT License — see `LICENSE` file.
