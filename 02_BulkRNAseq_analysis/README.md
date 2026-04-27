# 02 — Bulk RNA-seq DESeq2 analysis

R pipelines for re-analysis of three publicly available bulk RNA-seq datasets of human cartilage (Fig. 7 of the manuscript).

## Datasets

| GEO | Reference | Comparison | Samples |
|---|---|---|---|
| **GSE168505** | Fu *et al.* 2021 | Non-arthritic vs OA | n = 3 vs 4 |
| **GSE179716** | Wang *et al.* 2022 | Preserved vs damaged cartilage (paired, same OA knee, donor-pooled) | n = 3 technical replicates of 6-donor pool |
| **GSE111358** | Ajekigbe *et al.* 2019 | Neck-of-femur fracture controls vs OA | n = 6 vs 10 |

## Scripts

### `GSE168505_COL6_DESeq2_pipeline.R`

End-to-end pipeline for GSE168505: GEOquery import → count filtering → DESeq2 (negative binomial GLM, Wald test, BH adjustment) → COL6A1 / COL6A2 / COL6A3 boxplot output.

### `GEO_BulkRNA.R`

General-purpose pipeline applied to GSE168505, GSE179716 and GSE111358. Includes data download, normalisation, DESeq2 differential expression, and harmonised plotting across the three datasets (Fig. 7A–C).

## Pipeline steps

```
GEO download (raw counts + annotation)
    ↓
Filter to protein-coding genes
    ↓
DESeq2: estimate size factors → estimate dispersion → Wald test
    ↓
Benjamini–Hochberg adjusted P values
    ↓
Boxplot of log2(normalised counts + 1) for COL6A1, COL6A2, COL6A3
```

For GSE179716, the design uses paired donor as a blocking factor; chondrocytes from six donors were pooled per condition (preserved vs damaged) and sequenced as technical triplicates, as described in Wang et al. 2022.

## Requirements

```R
BiocManager::install(c("DESeq2", "GEOquery"))
install.packages(c("tidyverse", "pheatmap", "ggplot2"))
```

R ≥ 4.5 recommended.
