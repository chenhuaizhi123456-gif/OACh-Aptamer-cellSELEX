setwd("GSE168505")
setwd("GEOdata")
###R
library(tidyverse)
chooseBioCmirror()
#BiocManager::install('GEOquery')
library(GEOquery)
#
Sys.setenv("VROOM_CONNECTION_SIZE"=99999999)
tpms_raw <- read.table("GSE168505_norm_counts_TPM_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
annot <- read.csv("Human.GRCh38.p13.annot.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
# 
nrow(tpms_raw) == nrow(annot)

# ID
all(rownames(tpms_raw) == rownames(annot))

# ID
sum(duplicated(rownames(annot)))

## annot$Symbol tpms_raw 

# 1) GeneID
tpms_raw$GeneID <- rownames(tpms_raw)
tpms_raw <- tpms_raw[, c("GeneID", setdiff(colnames(tpms_raw), "GeneID"))]

# 2) SymbolSymbol /NA GeneID 
new_rn <- annot$Symbol
new_rn[is.na(new_rn) | new_rn == ""] <- tpms_raw$GeneID[is.na(new_rn) | new_rn == ""]

# 3) Symbol
new_rn <- make.unique(new_rn)

# 4) 
rownames(tpms_raw) <- new_rn

# 
head(tpms_raw$GeneID)
head(rownames(tpms_raw))
## 0) 
tpms_raw_bak <- tpms_raw

## 1) log2 GeneID 
tpms_mat <- tpms_raw
if ("GeneID" %in% colnames(tpms_mat)) {
  tpms_mat <- tpms_mat[, setdiff(colnames(tpms_mat), "GeneID")]
}

tpms_mat <- as.matrix(tpms_mat)
storage.mode(tpms_mat) <- "numeric"

## 2) log2(x + 1)
tpms_log2 <- log2(tpms_mat + 1)

## 3) Symbol
out <- data.frame(Gene = rownames(tpms_log2), tpms_log2, check.names = FALSE)
names(out)[1] <- ""   # （）

## 4) tab
write.table(
  out,
  file = "tpms_log2.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

## tpms_log2 log2(TPM+1) 39376 x 7
stopifnot(ncol(tpms_log2) == 7)

# 1) 3 = 11A (non-arthritic)4 = 01A (OA)
tpms_11A_log2 <- tpms_log2[, 1:3, drop = FALSE]
tpms_01A_log2 <- tpms_log2[, 4:7, drop = FALSE]

# 
colnames(tpms_11A_log2)
colnames(tpms_01A_log2)
#countstpms

write.table(tpms_log2,"tpms_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpms_01A_log2,"tpms01A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpms_11A_log2,"tpms11A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

#
meta <- read.delim("sample_metadata_01A_OA_11A_nonarth.tsv", check.names = FALSE)
# 
meta$group <- ifelse(meta$group == "non-arthritic", "non_arthritic", meta$group)

# sample_idDESeq2/edgeR 
rownames(meta) <- meta$sample_id
write.table(meta, "metadata_group_clean.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

## COUNTS TPM 
counts_raw <- read.table("GSE168505_raw_counts_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
## 2) counts annot 
stopifnot(nrow(counts_raw) == nrow(annot))
stopifnot(all(rownames(counts_raw) == rownames(annot)))

## 3) annot$Symbol counts_raw TPM
counts_raw$GeneID <- rownames(counts_raw)
counts_raw <- counts_raw[, c("GeneID", setdiff(colnames(counts_raw), "GeneID"))]

new_rn_counts <- annot$Symbol
new_rn_counts[is.na(new_rn_counts) | new_rn_counts == ""] <-
  counts_raw$GeneID[is.na(new_rn_counts) | new_rn_counts == ""]

new_rn_counts <- make.unique(new_rn_counts)
rownames(counts_raw) <- new_rn_counts

## 4) 
counts_raw_bak <- counts_raw

## 5) log2(x + 1)
counts_mat <- counts_raw
if ("GeneID" %in% colnames(counts_mat)) {
  counts_mat <- counts_mat[, setdiff(colnames(counts_mat), "GeneID")]
}
counts_mat <- as.matrix(counts_mat)
storage.mode(counts_mat) <- "numeric"

counts_log2 <- log2(counts_mat + 1)

## 6) 3 = 11Anon-arthritic4 = 01AOA
stopifnot(ncol(counts_log2) == 7)

counts_11A_log2 <- counts_log2[, 1:3, drop = FALSE]
counts_01A_log2 <- counts_log2[, 4:7, drop = FALSE]

## 7) tpms_log2.txt row.names=TRUE, col.names=NA
write.table(counts_log2,     "counts_log2.txt",     sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
write.table(counts_01A_log2, "counts01A_log2.txt",  sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
write.table(counts_11A_log2, "counts11A_log2.txt",  sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)

## 
head(counts_raw$GeneID)
head(rownames(counts_raw))
colnames(counts_11A_log2)
colnames(counts_01A_log2)
## =========================
## COL6 differential expression with DESeq2 (raw counts)
## =========================
library(DESeq2)
library(tidyverse)

## 1) counts GeneID 
counts_mat <- counts_raw
if ("GeneID" %in% colnames(counts_mat)) {
  counts_mat <- counts_mat[, setdiff(colnames(counts_mat), "GeneID")]
}
counts_mat <- as.matrix(counts_mat)

## countsDESeq2
# countsnumeric
if (!all(counts_mat == round(counts_mat), na.rm = TRUE)) {
  warning("counts_mat contains non-integers; rounding to integers for DESeq2.")
}
counts_mat <- round(counts_mat)
storage.mode(counts_mat) <- "integer"

## 2) metadata counts 
meta <- read.delim("metadata_group_clean.tsv", check.names = FALSE)
rownames(meta) <- meta$sample_id

# 
meta <- meta[colnames(counts_mat), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat)))

# non_arthritic reference
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))
table(meta$group)

library(DESeq2)

## ===== 1) protein_coding =====
gt <- trimws(tolower(as.character(annot$GeneType)))   #  + 
keep_pc <- !is.na(gt) & grepl("protein", gt)          #  protein （）

cat("keep_pc TRUE:", sum(keep_pc), " / ", length(keep_pc), "\n")

counts_mat_pc <- counts_mat[keep_pc, , drop = FALSE]

# counts>0
stopifnot(nrow(counts_mat_pc) > 0)
stopifnot(sum(counts_mat_pc) > 0)

## ===== 2) DESeq2 counts =====
counts_mat_pc <- round(counts_mat_pc)
storage.mode(counts_mat_pc) <- "integer"

# meta counts 
meta <- meta[colnames(counts_mat_pc), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat_pc)))
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))

dds <- DESeqDataSetFromMatrix(
  countData = counts_mat_pc,
  colData   = meta,
  design    = ~ group
)




# 
dds <- dds[rowSums(counts(dds)) >= 10, ]

## 5) DESeq2
dds <- DESeq(dds)

res <- results(dds, contrast = c("group", "OA", "non_arthritic"))
res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("GeneSymbol") %>%
  arrange(padj)

write.table(res_df,
            "DESeq2_OA_vs_nonarthritic_allgenes.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
col6_targets <- c("COL6A1", "COL6A2", "COL6A3")
col6_hits <- grep("^COL6A[123]($|_)", res_df$GeneSymbol, value = TRUE)

res_col6 <- res_df %>%
  filter(GeneSymbol %in% col6_hits) %>%
  arrange(match(sub("_.*$", "", GeneSymbol), col6_targets), GeneSymbol)

write.table(res_col6,
            "DESeq2_COL6_results.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

res_col6

## ===== Fix for Step 3 (plot) =====
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)

norm_counts <- counts(dds, normalized = TRUE)

# join meta sample_id 
meta_join <- meta
if (!"sample_id" %in% colnames(meta_join)) meta_join$sample_id <- rownames(meta_join)

meta_join <- meta_join %>%
  dplyr::select(sample_id, group) %>%
  distinct()

# 
plot_df <- purrr::map_dfr(col6_hits, function(g){
  tibble(
    GeneSymbol = g,
    sample_id  = colnames(norm_counts),
    norm_count = as.numeric(norm_counts[g, ])
  ) %>%
    left_join(meta_join, by = "sample_id") %>%
    mutate(log2_norm = log2(norm_count + 1))
})

# NA
stopifnot(!any(is.na(plot_df$group)))

# 
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)

# 1) plot_dflog2(normalized counts + 1)
norm_counts <- counts(dds, normalized = TRUE)

meta_join <- meta %>%
  as.data.frame() %>%
  mutate(sample_id = rownames(meta)) %>%
  select(sample_id, group) %>%
  distinct()

plot_df <- purrr::map_dfr(col6_hits, function(g){
  tibble(
    GeneSymbol = g,
    sample_id  = colnames(norm_counts),
    norm_count = as.numeric(norm_counts[g, ])
  ) %>%
    left_join(meta_join, by = "sample_id") %>%
    mutate(log2_norm = log2(norm_count + 1))
})

plot_df$group <- factor(plot_df$group, levels = c("non_arthritic", "OA"))
x_labels <- c(non_arthritic = "non-arthritic", OA = "OA")

# 2) DESeq2 padj
sig_code <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

padj_df <- res_df %>%
  select(GeneSymbol, padj) %>%
  distinct()

# 3) ++padj
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)

# padj_df res_df 
padj_df <- res_df %>% 
  select(GeneSymbol, padj) %>% 
  distinct()

sig_code <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

# [ 
library(ggplot2)

# 1) padj 
padj_df <- unique(res_df[, c("GeneSymbol", "padj")])

# 2) 
sig_code <- function(p){
  if (is.na(p)) return("NA")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
}

# 3) dplyr::filter
plot_one_gene <- function(gene){
  
 # --- ---
  stopifnot(all(c("GeneSymbol","group","log2_norm") %in% colnames(plot_df)))
  stopifnot(all(c("GeneSymbol","padj") %in% colnames(padj_df)))
  
  df <- plot_df[plot_df$GeneSymbol == gene, , drop = FALSE]
  if (nrow(df) == 0) stop(paste0("No data found for gene: ", gene))
  
  padj <- padj_df$padj[match(gene, padj_df$GeneSymbol)]
  padj_txt <- ifelse(is.na(padj), "NA", formatC(padj, digits = 4, format = "f"))
  lab <- paste0(sig_code(padj), " (padj=", padj_txt, ")")
  
 # x + 
  df$group <- factor(df$group, levels = c("non_arthritic", "OA"))
  
 # 
  y_max <- max(df$log2_norm, na.rm = TRUE)
  y_min <- min(df$log2_norm, na.rm = TRUE)
  y_rng <- max(0.5, y_max - y_min)
  y_br  <- y_max + 0.18 * y_rng
  y_tick<- y_br  - 0.08 * y_rng
  y_txt <- y_br  + 0.06 * y_rng
  
  ggplot(df, aes(x = group, y = log2_norm)) +
    geom_boxplot(width = 0.28, outlier.shape = NA, fill = "white",
                 color = "black", linewidth = 1.0) +
    geom_jitter(aes(color = group), width = 0.08, height = 0,
                size = 3.2, alpha = 0.95) +
    scale_color_manual(values = c(non_arthritic = "#1f77b4", OA = "#ff7f0e")) +
    scale_x_discrete(labels = c(non_arthritic = "non-arthritic", OA = "OA")) +
    labs(title = gene, x = NULL, y = "log2(normalized counts + 1)") +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 1.2) +
    annotate("segment", x = 1, xend = 1, y = y_br, yend = y_tick, linewidth = 1.2) +
    annotate("segment", x = 2, xend = 2, y = y_br, yend = y_tick, linewidth = 1.2) +
    annotate("text", x = 1.5, y = y_txt, label = lab, size = 6) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 18) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 34),
      axis.title.y = element_text(size = 22),
      axis.text.x  = element_text(size = 22),
      axis.text.y  = element_text(size = 20),
      axis.line    = element_line(linewidth = 1.1),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
      plot.margin = margin(10, 20, 10, 20)
    )
}

# 1) 
p1 <- plot_one_gene("COL6A1")
p1

# 2) COL6A1
ggsave("COL6A1_DESeq2_normCounts_log2_boxplot.pdf", p1, width = 6, height = 6)

# 3) COL6A1/2/3 col6_hits
for (g in col6_hits) {
  p <- plot_one_gene(g)
  ggsave(paste0(g, "_DESeq2_normCounts_log2_boxplot.pdf"), p, width = 6, height = 6)
}

# col6_hits COL6A1/2/3
col6_hits
# 
col6_hits <- c("COL6A1", "COL6A2", "COL6A3")

# PDF
for (g in col6_hits) {
  p <- plot_one_gene(g)
  ggsave(
    filename = paste0(g, "_DESeq2_normCounts_log2_boxplot.pdf"),
    plot = p,
    width = 6,
    height = 6
  )
}

# COL6A2 / COL6A3
plot_one_gene("COL6A2")
plot_one_gene("COL6A3")


#GSE179716 analysis
setwd("GSE179716")
setwd("GEOdata")
###R
library(tidyverse)
chooseBioCmirror()
#BiocManager::install('GEOquery')
library(GEOquery)
#
Sys.setenv("VROOM_CONNECTION_SIZE"=99999999)
counts_raw <- read.table("GSE179716_raw_counts_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
annot <- read.csv("Human.GRCh38.p13.annot.tsv", sep = "\t",row.names = 1,check.names = F,header = T)

## =========================
## GSE179716 raw counts DESeq2 (EarlyOA vs LateOA)
## Output:
## 1) DESeq2_GSE179716_LateOA_vs_EarlyOA_allgenes.tsv
## 2) DESeq2_GSE179716_COL6_results.tsv
## 3) COL6_boxplot_GSE179716_DESeq2_normCounts_log2.pdf/png
## 4) Volcano_GSE179716_DESeq2_COL6.pdf/png
## =========================
## =========================
## COL6 boxplot only (from existing dds/meta/annot_pc)
## =========================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(DESeq2)
})

# ---------------------------
# 0) join key 
# ---------------------------
annot_pc <- annot_pc %>% mutate(GeneID = as.character(GeneID))

# meta sample rownames sample rownames_to_column
meta2 <- meta
if (!"sample" %in% names(meta2)) {
  meta2 <- tibble::rownames_to_column(meta2, "sample")
}

# ---------------------------
# 1) COL6 GeneID symbol
# ---------------------------
col6_genes <- c("COL6A1","COL6A2","COL6A3")

col6_map <- annot_pc %>%
  filter(GeneSymbol %in% col6_genes) %>%
  distinct(GeneID, GeneSymbol)

# ---------------------------
# 2) normalized counts long
# ---------------------------
norm_counts <- counts(dds, normalized = TRUE)

df_col6 <- as.data.frame(norm_counts) %>%
  rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  inner_join(col6_map, by = "GeneID") %>%
  pivot_longer(
    cols = -c(GeneID, GeneSymbol),
    names_to = "sample",
    values_to = "normCount"
  ) %>%
  left_join(meta2, by = "sample") %>%
  mutate(
    group = factor(group, levels = c("EarlyOA","LateOA")),  # 
    log2_norm = log2(normCount + 1)
  )

# ---------------------------
# 3) padj padj GeneID
# ---------------------------
res <- results(dds, contrast = c("group", "LateOA", "EarlyOA"))

padj_df <- as.data.frame(res) %>%
  rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  inner_join(col6_map, by = "GeneID") %>%
  group_by(GeneSymbol) %>%
  summarise(padj = min(padj, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    star = case_when(
      is.na(padj) ~ "ns",
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE ~ "ns"
    ),
    label = ifelse(is.na(padj), "ns", paste0(star, " (padj=", signif(padj, 3), ")"))
  )

# facet
ymax_df <- df_col6 %>%
  group_by(GeneSymbol) %>%
  summarise(ymax = max(log2_norm, na.rm = TRUE), .groups = "drop") %>%
  left_join(padj_df, by = "GeneSymbol") %>%
  mutate(
    y = ymax + 0.6,
    y_text = ymax + 0.75,
    x1 = 1, x2 = 2, xmid = 1.5
  )

# ---------------------------
# 4) facet + + padj
# ---------------------------
p_col6 <- ggplot(df_col6, aes(x = group, y = log2_norm)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_point(aes(color = group), size = 2.2) +
  facet_wrap(~ GeneSymbol, nrow = 1, scales = "fixed") +
  # bracket
  geom_segment(data = ymax_df, aes(x = x1, xend = x2, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.8) +
  geom_segment(data = ymax_df, aes(x = x1, xend = x1, y = y, yend = y - 0.25),
               inherit.aes = FALSE, linewidth = 0.8) +
  geom_segment(data = ymax_df, aes(x = x2, xend = x2, y = y, yend = y - 0.25),
               inherit.aes = FALSE, linewidth = 0.8) +
  geom_text(data = ymax_df, aes(x = xmid, y = y_text, label = label),
            inherit.aes = FALSE, size = 4) +
  scale_color_manual(values = c(EarlyOA = "#1f77b4", LateOA = "#ff7f0e")) +
  labs(x = NULL, y = "log2(DESeq2 normalized counts + 1)") +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_col6

# ---------------------------
# 5) 
# ---------------------------
ggsave("COL6_GSE179716_DESeq2_normCounts_log2_boxplot.png", p_col6, width = 10, height = 4, dpi = 300)
ggsave("COL6_GSE179716_DESeq2_normCounts_log2_boxplot.pdf", p_col6, width = 10, height = 4)

#
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(DESeq2)
  library(ggplot2)
})

stopifnot(exists("dds"), exists("meta"), exists("annot_pc"))

# ---------------------------
# 0) settings
# ---------------------------
col6_genes <- c("COL6A1","COL6A2","COL6A3")

# ---------------------------
# 1) meta: ensure we have sample + group, and types are clean (no list cols)
# ---------------------------
meta2 <- meta
if (!"sample" %in% colnames(meta2)) {
  meta2 <- tibble::rownames_to_column(meta2, "sample")
}
meta2 <- meta2 %>%
  dplyr::select(sample, group) %>%
  mutate(
    sample = as.character(sample),
    group  = as.character(group)
  ) %>%
  mutate(group = factor(group, levels = c("EarlyOA","LateOA")))

# ---------------------------
# 2) annotation: force GeneID to character to avoid join type mismatch
# ---------------------------
annot_pc2 <- annot_pc %>%
  mutate(
    GeneID = as.character(GeneID),
    GeneSymbol = as.character(GeneSymbol)
  ) %>%
  distinct(GeneID, GeneSymbol)

# ---------------------------
# 3) normalized counts -> long table (COL6 only)
# ---------------------------
norm_mat <- counts(dds, normalized = TRUE)

norm_df <- as.data.frame(norm_mat) %>%
  tibble::rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(annot_pc2, by = "GeneID") %>%
  filter(GeneSymbol %in% col6_genes) %>%
  pivot_longer(
    cols = -c(GeneID, GeneSymbol),
    names_to = "sample",
    values_to = "normCount"
  ) %>%
  mutate(
    sample = as.character(sample),
    log2_norm = log2(normCount + 1)
  ) %>%
  left_join(meta2, by = "sample") %>%
  filter(!is.na(group))

# ---------------------------
# 4) pull padj for each COL6 gene (LateOA vs EarlyOA)
#    if multiple GeneIDs map to same symbol, take the smallest padj
# ---------------------------
res <- results(dds, contrast = c("group", "LateOA", "EarlyOA"))

res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(annot_pc2, by = "GeneID")

padj_df <- res_df %>%
  filter(GeneSymbol %in% col6_genes) %>%
  group_by(GeneSymbol) %>%
  summarise(padj = suppressWarnings(min(padj, na.rm = TRUE)), .groups = "drop") %>%
  mutate(
    sig = case_when(
      is.na(padj) ~ "ns",
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE ~ "ns"
    ),
    label = ifelse(is.na(padj), "ns", sprintf("%s (padj=%.2g)", sig, padj))
  )

# ---------------------------
# 5) bracket positions per facet
# ---------------------------
y_df <- norm_df %>%
  group_by(GeneSymbol) %>%
  summarise(ymax = max(log2_norm, na.rm = TRUE), .groups = "drop") %>%
  left_join(padj_df, by = "GeneSymbol") %>%
  mutate(
    y = ymax + 0.35,
    y_text = ymax + 0.45,
    x1 = 1, x2 = 2, x_mid = 1.5
  )

# ---------------------------
# 6) plot: boxplot + jitter points (avoid overlap) + padj bracket
# ---------------------------
set.seed(1)

p_col6 <- ggplot(norm_df, aes(x = group, y = log2_norm)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_point(
    aes(color = group),
    position = position_jitter(width = 0.12, height = 0),
    size = 2.6, alpha = 0.9
  ) +
  facet_wrap(~GeneSymbol, nrow = 1) +
  # brackets
  geom_segment(data = y_df, aes(x = x1, xend = x2, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.8) +
  geom_segment(data = y_df, aes(x = x1, xend = x1, y = y, yend = y - 0.15),
               inherit.aes = FALSE, linewidth = 0.8) +
  geom_segment(data = y_df, aes(x = x2, xend = x2, y = y, yend = y - 0.15),
               inherit.aes = FALSE, linewidth = 0.8) +
  geom_text(data = y_df, aes(x = x_mid, y = y_text, label = label),
            inherit.aes = FALSE, size = 5) +
  scale_color_manual(values = c(EarlyOA = "#1f77b4", LateOA = "#ff7f0e")) +
  guides(color = "none") +
  labs(x = NULL, y = "log2(DESeq2 normalized counts + 1)") +
  theme_classic(base_size = 16) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 14),
    axis.title.y = element_text(size = 16)
  )

p_col6

# ---------------------------
# 7) save
# ---------------------------
ggsave("COL6_GSE179716_DESeq2_normCounts_log2_boxplot_jitter.png",
       p_col6, width = 10, height = 4, dpi = 300)
ggsave("COL6_GSE179716_DESeq2_normCounts_log2_boxplot_jitter.pdf",
       p_col6, width = 10, height = 4)

#
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(DESeq2)
  library(ggrepel)
})

stopifnot(exists("dds"), exists("annot_pc"))

# ---------------------------
# 1) DESeq2 results: LateOA vs EarlyOA
# ---------------------------
res <- results(dds, contrast = c("group", "LateOA", "EarlyOA"))

annot_pc2 <- annot_pc %>%
  mutate(GeneID = as.character(GeneID)) %>%
  distinct(GeneID, GeneSymbol)

res_df <- as.data.frame(res) %>%
  rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(annot_pc2, by = "GeneID")

# ---------------------------
# 2) volcano table
# ---------------------------
padj_cut <- 0.05
lfc_cut  <- 1
col6_genes <- c("COL6A1","COL6A2","COL6A3")

min_nonzero <- min(res_df$padj[!is.na(res_df$padj) & res_df$padj > 0])

vol_df <- res_df %>%
  mutate(
    padj_plot = case_when(
      is.na(padj) ~ 1,
      padj == 0   ~ min_nonzero,
      TRUE        ~ padj
    ),
    neglog10_padj = -log10(padj_plot),
    status = case_when(
      padj_plot < padj_cut & log2FoldChange >=  lfc_cut ~ "Up",
      padj_plot < padj_cut & log2FoldChange <= -lfc_cut ~ "Down",
      TRUE ~ "NS"
    )
  )

# removed NA warning
vol_plot_df <- vol_df %>%
  filter(!is.na(log2FoldChange), is.finite(neglog10_padj))

# x
xmax <- max(abs(vol_plot_df$log2FoldChange), na.rm = TRUE)

# COL6 padj_plot 
col6_df <- vol_plot_df %>%
  filter(GeneSymbol %in% col6_genes) %>%
  group_by(GeneSymbol) %>%
  slice_min(order_by = padj_plot, n = 1, with_ties = FALSE) %>%
  ungroup()

# ---------------------------
# 3) plot
# ---------------------------
p_vol <- ggplot(vol_plot_df, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point(aes(color = status), alpha = 0.85, size = 1.6) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.7) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.7) +
  scale_color_manual(values = c(Up="red", Down="blue", NS="grey60")) +
  coord_cartesian(xlim = c(-xmax, xmax), ylim = c(0, 15)) +   # ✅ ：y
  labs(
    x = "log2 fold change (LateOA vs EarlyOA)",
    y = "-log10(adjusted p-value)",
    title = "Volcano plot (DESeq2)"
  ) +
  theme_classic(base_size = 16) +
  theme(legend.title = element_blank())

p_vol2 <- p_vol +
  geom_point(
    data = col6_df,
    aes(x = log2FoldChange, y = neglog10_padj),
    inherit.aes = FALSE,
    color = "yellow",
    size = 2.8
  ) +
  ggrepel::geom_text_repel(
    data = col6_df,
    aes(x = log2FoldChange, y = neglog10_padj, label = GeneSymbol),
    inherit.aes = FALSE,
    size = 4.5,
    color = "black",
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0,
    segment.color = "black",
    segment.size = 0.6,
    max.overlaps = Inf
  )

p_vol2

ggsave("Volcano_GSE179716_DESeq2_COL6.png", p_vol2, width = 7, height = 6, dpi = 300)
ggsave("Volcano_GSE179716_DESeq2_COL6.pdf", p_vol2, width = 7, height = 6)




# =========================
# 0) + 
# =========================
prefix <- "GSE179716_LateOA_vs_EarlyOA"
outdir <- file.path(getwd(), "OUTPUT")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# 
stopifnot(exists("dds"), exists("annot_pc"))
if (!exists("meta")) stop("meta ： meta（sample/group ）。")

# =========================
# 1) meta
# =========================
meta2 <- meta
if (!"sample" %in% colnames(meta2)) {
  meta2 <- tibble::rownames_to_column(meta2, "sample")
}
meta2 <- meta2 %>% dplyr::select(sample, group)

readr::write_tsv(meta2, file.path(outdir, paste0(prefix, "_meta.tsv")))

# =========================
# 2) GeneID character join 
# =========================
annot_map <- annot_pc %>%
  mutate(GeneID = as.character(GeneID)) %>%
  distinct(GeneID, GeneSymbol)

# =========================
# 3) DESeq2 LateOA vs EarlyOA
# =========================
res <- results(dds, contrast = c("group", "LateOA", "EarlyOA"))

res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(annot_map, by = "GeneID") %>%
  relocate(GeneID, GeneSymbol)

readr::write_tsv(res_df, file.path(outdir, paste0(prefix, "_DESeq2_results.tsv")))

# =========================
# 4) normalized counts
# =========================
norm_counts <- counts(dds, normalized = TRUE)

norm_df_all <- as.data.frame(norm_counts) %>%
  tibble::rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(annot_map, by = "GeneID") %>%
  relocate(GeneID, GeneSymbol)

readr::write_tsv(norm_df_all, file.path(outdir, paste0(prefix, "_DESeq2_normCounts.tsv")))

# =========================
# 5) RDS
# =========================
saveRDS(dds,         file.path(outdir, paste0(prefix, "_dds.rds")))
saveRDS(res,         file.path(outdir, paste0(prefix, "_res.rds")))
saveRDS(res_df,      file.path(outdir, paste0(prefix, "_res_df.rds")))
saveRDS(norm_counts, file.path(outdir, paste0(prefix, "_normCounts_mat.rds")))

# session 
writeLines(capture.output(sessionInfo()),
           file.path(outdir, paste0(prefix, "_sessionInfo.txt")))

# =========================
# 6) 
# p_col6boxplot p_vol2volcano
# =========================
if (exists("p_col6")) {
  ggsave(file.path(outdir, paste0(prefix, "_COL6_boxplot.png")),
         p_col6, width = 10, height = 4, dpi = 300)
  ggsave(file.path(outdir, paste0(prefix, "_COL6_boxplot.pdf")),
         p_col6, width = 10, height = 4)
}

if (exists("p_vol2")) {
  ggsave(file.path(outdir, paste0(prefix, "_Volcano_COL6.png")),
         p_vol2, width = 7, height = 6, dpi = 300)
  ggsave(file.path(outdir, paste0(prefix, "_Volcano_COL6.pdf")),
         p_vol2, width = 7, height = 6)
}

message("✅ : ", outdir)
print(list.files(outdir, pattern = prefix))



## =========================
#GSE107308+GSE111357(GSE111358)
setwd("~/Desktop/SHENGXIN/GSE107308/GEOdata")
###R
library(tidyverse)
chooseBioCmirror()
#BiocManager::install('GEOquery')
library(GEOquery)
#
Sys.setenv("VROOM_CONNECTION_SIZE"=99999999)
counts_raw <- read.table("GSE107308_raw_counts_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
counts_raw1 <- read.table("GSE111357_raw_counts_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
annot <- read.csv("Human.GRCh38.p13.annot.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(DESeq2)
  library(ggplot2)
})
identical(rownames(counts_raw),rownames(counts_raw1))
raw_counts_merge <- cbind(counts_raw,counts_raw1)
raw_counts_merge <- raw_counts_merge[rowSums(raw_counts_merge) > 0, ]

## 1) counts GeneID 
counts_mat <- raw_counts_merge
if ("GeneID" %in% colnames(counts_mat)) {
  counts_mat <- counts_mat[, setdiff(colnames(counts_mat), "GeneID")]
}
counts_mat <- as.matrix(counts_mat)

## =========================
## COL6 differential expression with DESeq2 (raw counts) - NO PLOTS
## =========================

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(readr)
})

## -------------------------
## 0) INPUT ()
## -------------------------
meta_file  <- "metadata_group_clean.tsv"
annot_file <- "Human_GRCh38_p13.annot.tsv"

## counts_raw / counts_raw1 / annot
## counts_raw  <- read.delim("GSE107308_raw_counts_GRCh38.p13_NCBI.tsv", sep="\t", row.names=1, check.names=FALSE)
## counts_raw1 <- read.delim("GSE111357_raw_counts_GRCh38.p13_NCBI.tsv", sep="\t", row.names=1, check.names=FALSE)
## annot       <- read.delim(annot_file, sep="\t", row.names=1, check.names=FALSE)

## -------------------------
## 1) counts rownames 
## -------------------------
stopifnot(identical(rownames(counts_raw), rownames(counts_raw1)))
counts_mat <- cbind(counts_raw, counts_raw1)

## 
stopifnot(!anyDuplicated(colnames(counts_mat)))

## DESeq2 
counts_mat <- round(as.matrix(counts_mat))
storage.mode(counts_mat) <- "integer"

## 0
counts_mat <- counts_mat[rowSums(counts_mat) > 0, , drop = FALSE]

## -------------------------
## 2) metadata
## meta sample_id, group
## -------------------------
meta <- read.delim(meta_file, sep = "\t", check.names = FALSE)
stopifnot(all(c("sample_id", "group") %in% colnames(meta)))

meta$sample_id <- as.character(meta$sample_id)
rownames(meta) <- meta$sample_id

## counts 
stopifnot(all(colnames(counts_mat) %in% rownames(meta)))
meta <- meta[colnames(counts_mat), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat)))

## non_arthritic reference
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))
print(table(meta$group))

## -------------------------
## 3) protein_coding GeneID 
## -------------------------
## annot GeneID rownames annot 
## rownames(annot) <- annot$GeneID

## GeneType GeneType
gt_col <- intersect(c("GeneType", "gene_type", "GeneBiotype", "biotype"), colnames(annot))[1]
stopifnot(!is.na(gt_col))

gt_all <- trimws(tolower(as.character(annot[[gt_col]])))
keep_pc_annot <- !is.na(gt_all) & grepl("protein", gt_all)

## annot protein_coding counts GeneID
idx <- match(rownames(counts_mat), rownames(annot))
keep_pc <- keep_pc_annot[idx]
keep_pc[is.na(keep_pc)] <- FALSE

cat("protein-like genes kept:", sum(keep_pc), " / ", length(keep_pc), "\n")
counts_mat_pc <- counts_mat[keep_pc, , drop = FALSE]
stopifnot(nrow(counts_mat_pc) > 0, sum(counts_mat_pc) > 0)

## -------------------------
## 4) DESeq2 + + DESeq
## -------------------------
dds <- DESeqDataSetFromMatrix(
  countData = counts_mat_pc,
  colData   = meta,
  design    = ~ group
)

suppressPackageStartupMessages({
  library(GEOquery)
  library(dplyr)
})

make_metadata_from_GEO <- function(sample_ids,
                                   gse_ids = c("GSE107308","GSE111357"),
                                   out = "metadata_group_clean.tsv") {
  
  sample_ids <- as.character(sample_ids)
  
  # ---- pull pData from GEO (if available) ----
  ph_all <- lapply(gse_ids, function(gse_id){
    gse <- GEOquery::getGEO(gse_id, GSEMatrix = TRUE, getGPL = FALSE)
    ph  <- pData(gse[[1]])
    ph$sample_id <- as.character(ph$geo_accession)  # usually GSMxxxx
    ph$GSE <- gse_id
    ph
  }) %>% bind_rows()
  
  # keep only samples we actually have in counts
  ph_all <- ph_all %>% filter(sample_id %in% sample_ids)
  
  # ---- classify by keyword scan across all columns ----
  collapse_row <- function(df_row) {
    paste(as.character(df_row), collapse = " | ")
  }
  txt <- apply(ph_all, 1, collapse_row)
  
  group <- rep(NA_character_, nrow(ph_all))
  group[grepl("osteo|osteoarthritis|\\bOA\\b", txt, ignore.case = TRUE)] <- "OA"
  group[grepl("non[- ]?arthritic|healthy|normal|control", txt, ignore.case = TRUE)] <- "non_arthritic"
  
  meta <- data.frame(
    sample_id = ph_all$sample_id,
    group = ifelse(is.na(group), "UNKNOWN", group),
    stringsAsFactors = FALSE
  )
  
  # If some sample_ids were not found in GEO pData, still include them
  missing_ids <- setdiff(sample_ids, meta$sample_id)
  if (length(missing_ids) > 0) {
    meta <- bind_rows(
      meta,
      data.frame(sample_id = missing_ids, group = "UNKNOWN", stringsAsFactors = FALSE)
    )
  }
  
  # order exactly as counts columns
  meta <- meta %>% mutate(sample_id = as.character(sample_id))
  meta <- meta[match(sample_ids, meta$sample_id), , drop = FALSE]
  
  # write
  write.table(meta, out, sep = "\t", quote = FALSE, row.names = FALSE)
  
  cat("Saved:", out, "\n")
  print(table(meta$group))
  if (any(meta$group == "UNKNOWN")) {
    cat("\nUNKNOWN samples (please manually relabel to OA or non_arthritic):\n")
    print(meta$sample_id[meta$group == "UNKNOWN"])
  }
  
  meta
}

# === use it ===
# counts_mat must already exist (your merged matrix)
meta <- make_metadata_from_GEO(colnames(counts_mat))


## 
dds <- dds[rowSums(counts(dds)) >= 10, ]

dds <- DESeq(dds)

res <- results(dds, contrast = c("group", "OA", "non_arthritic"))

## -------------------------
## 5) GeneSymbol / GeneType
## -------------------------
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
rownames(res_df) <- NULL
res_df$GeneID <- as.character(res_df$GeneID)

annot_df <- as.data.frame(annot)
annot_df$GeneID <- rownames(annot_df)
rownames(annot_df) <- NULL
annot_df$GeneID <- as.character(annot_df$GeneID)

## Symbol 
sym_col <- intersect(c("Symbol","GeneSymbol","gene_name","GeneName","HGNCsymbol"), colnames(annot_df))[1]
if (is.na(sym_col)) sym_col <- NULL

res_df$GeneType <- annot_df[[gt_col]][match(res_df$GeneID, annot_df$GeneID)]
if (!is.null(sym_col)) {
  res_df$GeneSymbol <- annot_df[[sym_col]][match(res_df$GeneID, annot_df$GeneID)]
} else {
  res_df$GeneSymbol <- NA_character_
}

res_df <- res_df %>% arrange(padj)

write.table(
  res_df,
  file = "DESeq2_OA_vs_nonarthritic_allgenes.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

## -------------------------
## 6) COL6A1/2/3
## -------------------------
col6_targets <- c("COL6A1","COL6A2","COL6A3")

res_col6 <- res_df %>%
  filter(GeneSymbol %in% col6_targets) %>%
  mutate(GeneSymbol = factor(GeneSymbol, levels = col6_targets)) %>%
  arrange(GeneSymbol)

write.table(
  res_col6,
  file = "DESeq2_COL6_results.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

res_col6

## =========================
## COL6 plots only (3 panels) - "morning style"
## need objects: dds, res_df, meta
## =========================
suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})

outdir <- "DESeq2_PLOTS"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

col6_targets <- c("COL6A1","COL6A2","COL6A3")

## 1) normalized counts
norm_counts <- counts(dds, normalized = TRUE)

## 2) meta norm_counts group NA 
## =========================
## FIX: align meta to norm_counts columns (robust)
## =========================
meta2 <- as.data.frame(meta)

# 1) sample_id rownames = sample_id if 
stopifnot("sample_id" %in% colnames(meta2))
meta2$sample_id <- as.character(meta2$sample_id)
rownames(meta2) <- meta2$sample_id

# 2) ID X .1 _
clean_id <- function(x){
  x <- trimws(as.character(x))
  x <- sub("^X", "", x)           # R  X
  x <- sub("\\.\\d+$", "", x)     #  .1/.2 
  x <- sub("[_ ].*$", "", x)      #  _ 
  x
}

cnt_ids_raw  <- colnames(norm_counts)
cnt_ids      <- clean_id(cnt_ids_raw)

meta_ids_raw <- rownames(meta2)
meta_ids     <- clean_id(meta_ids_raw)

# ID rownamesID
meta2$sample_id_raw <- meta_ids_raw
meta2$sample_id     <- meta_ids
rownames(meta2)     <- meta2$sample_id

# 3) match & reorder
m <- match(cnt_ids, rownames(meta2))

if (anyNA(m)) {
  cat("### Unmatched count columns (first 10):\n")
  print(head(cnt_ids_raw[is.na(m)], 10))
  cat("### Unmatched meta rows (first 10):\n")
  print(head(setdiff(rownames(meta2), cnt_ids), 10))
  stop("Sample names still do not match after cleaning. Check the printed IDs.")
}

meta2 <- meta2[m, , drop = FALSE]

# 4) meta2 counts 
rownames(meta2) <- cnt_ids_raw

# group non_arthritic vs OA
meta2$group <- factor(meta2$group, levels = c("non_arthritic","OA"))
stopifnot(identical(rownames(meta2), colnames(norm_counts)))


# group 
meta2$group <- factor(meta2$group, levels = c("non_arthritic","OA"))
x_labels <- c(non_arthritic = "non-arthritic", OA = "OA")   #  EarlyOA/LateOA 

## 3) res_df tibble Rle dplyr 
res_tbl <- as.data.frame(res_df, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  mutate(
    GeneID = as.character(GeneID),
    GeneSymbol = as.character(GeneSymbol)
  )

## 4) GeneSymbol -> GeneID padj 
sym2gid <- res_tbl %>%
  filter(GeneSymbol %in% col6_targets) %>%
  arrange(padj) %>%
  distinct(GeneSymbol, .keep_all = TRUE) %>%
  select(GeneSymbol, GeneID, padj)

stopifnot(nrow(sym2gid) > 0)

## 5) padj 
sig_code <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}
fmt_padj <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, formatC(p, format = "e", digits = 2),
                formatC(p, format = "f", digits = 4)))
}

plot_one_gene <- function(gene){
  gid  <- sym2gid$GeneID[match(gene, sym2gid$GeneSymbol)]
  padj <- sym2gid$padj[match(gene, sym2gid$GeneSymbol)]
  stopifnot(!is.na(gid), gid %in% rownames(norm_counts))
  
  df <- tibble(
    GeneSymbol = gene,
    sample_id  = colnames(norm_counts),
    group      = meta2$group,
    log2_norm  = log2(as.numeric(norm_counts[gid, ]) + 1)
  )
  
 # 
  y_max <- max(df$log2_norm, na.rm = TRUE)
  y_min <- min(df$log2_norm, na.rm = TRUE)
  y_rng <- max(0.5, y_max - y_min)
  y_br  <- y_max + 0.18 * y_rng
  y_tick<- y_br  - 0.08 * y_rng
  y_txt <- y_br  + 0.06 * y_rng
  
  lab <- paste0(sig_code(padj), " (padj=", fmt_padj(padj), ")")
  
  ggplot(df, aes(x = group, y = log2_norm)) +
    geom_boxplot(width = 0.28, outlier.shape = NA, fill = "white",
                 color = "black", linewidth = 1.1) +
    geom_jitter(aes(color = group), width = 0.08, height = 0,
                size = 3.0, alpha = 0.95) +
    scale_color_manual(values = c(non_arthritic = "#1f77b4", OA = "#ff7f0e")) +
    scale_x_discrete(labels = x_labels) +
    labs(title = gene, x = NULL, y = "log2(DESeq2 normalized counts + 1)") +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 1.2) +
    annotate("segment", x = 1, xend = 1, y = y_br, yend = y_tick, linewidth = 1.2) +
    annotate("segment", x = 2, xend = 2, y = y_br, yend = y_tick, linewidth = 1.2) +
    annotate("text", x = 1.5, y = y_txt, label = lab, size = 6) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 18) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 32),
      axis.title.y = element_text(size = 22),
      axis.text.x  = element_text(size = 22),
      axis.text.y  = element_text(size = 20),
      axis.line    = element_line(linewidth = 1.2),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
      plot.margin = margin(10, 20, 10, 20)
    )
}

## 7) + 
p1 <- plot_one_gene("COL6A1")
p2 <- plot_one_gene("COL6A2")
p3 <- plot_one_gene("COL6A3")

ggsave(file.path(outdir, "COL6A1_boxplot.pdf"), p1, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A2_boxplot.pdf"), p2, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A3_boxplot.pdf"), p3, width = 6, height = 6)

ggsave(file.path(outdir, "COL6A1_boxplot.png"), p1, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A2_boxplot.png"), p2, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A3_boxplot.png"), p3, width = 6, height = 6, dpi = 600)

## 8) patchwork
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_all <- p1 + p2 + p3 + plot_layout(nrow = 1)
  ggsave(file.path(outdir, "COL6_3panels.pdf"), p_all, width = 18, height = 6)
  ggsave(file.path(outdir, "COL6_3panels.png"), p_all, width = 18, height = 6, dpi = 600)
}

p1; p2; p3

## =========================
## Build metadata (NOF vs OA) from raw_counts_merge
## Requires: raw_counts_merge, counts_raw (NOF), counts_raw1 (OA)
## Output : metadata_NOF_OA.tsv
## =========================

stopifnot(exists("raw_counts_merge"),
          exists("counts_raw"),
          exists("counts_raw1"))

# 1) X / .1 / _
clean_id <- function(x){
  x <- trimws(as.character(x))
  x <- sub("^X", "", x)           # R  X
  x <- sub("\\.\\d+$", "", x)     #  .1/.2
  x <- sub("[_ ].*$", "", x)      #  "_" 
  x
}

# 2) 
merge_cols_raw <- colnames(raw_counts_merge)
nof_cols_raw   <- colnames(counts_raw)
oa_cols_raw    <- colnames(counts_raw1)

merge_cols <- clean_id(merge_cols_raw)
nof_cols   <- clean_id(nof_cols_raw)
oa_cols    <- clean_id(oa_cols_raw)

# 3) 
group_vec <- ifelse(merge_cols %in% nof_cols, "NOF",
                    ifelse(merge_cols %in% oa_cols, "OA", NA))

# 4) metasample_id raw_counts_merge DESeq2 
meta <- data.frame(
  sample_id = merge_cols_raw,
  group     = group_vec,
  stringsAsFactors = FALSE
)

# 5) 
if (any(is.na(meta$group))) {
  cat("### Unassigned samples (please check column names):\n")
  print(meta$sample_id[is.na(meta$group)])
  stop("Some samples could not be assigned to NOF or OA.")
}

# 6) sanity check raw_counts_merge 
stopifnot(identical(meta$sample_id, colnames(raw_counts_merge)))
print(table(meta$group))

# 7) 
write.table(meta, "metadata_NOF_OA.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved: metadata_NOF_OA.tsv\n")

#
## =========================
## COL6 plots (match your original style; same Y across 3 genes)
## Output:
## 1) DESeq2_PLOTS/COL6A1.png/pdf
## 2) DESeq2_PLOTS/COL6A2.png/pdf
## 3) DESeq2_PLOTS/COL6A3.png/pdf
## 4) DESeq2_PLOTS/COL6_3panels.png/pdf  (optional)
## =========================

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
})

stopifnot(exists("dds"), exists("meta"), exists("res_df"))

outdir <- "DESeq2_PLOTS"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

col6_targets <- c("COL6A1","COL6A2","COL6A3")

## 1) normalized counts
norm_counts <- counts(dds, normalized = TRUE)

## 2) meta counts NA
meta2 <- as.data.frame(meta)
if (!"sample_id" %in% colnames(meta2)) meta2$sample_id <- rownames(meta2)
meta2$sample_id <- as.character(meta2$sample_id)
rownames(meta2) <- meta2$sample_id

stopifnot(all(colnames(norm_counts) %in% rownames(meta2)))
meta2 <- meta2[colnames(norm_counts), , drop = FALSE]
stopifnot(identical(rownames(meta2), colnames(norm_counts)))

## & NOF/OA non_arthritic/OA
meta2$group <- as.character(meta2$group)
if (all(c("NOF","OA") %in% unique(meta2$group))) {
  group_levels <- c("NOF","OA")
  x_labels <- c(NOF = "non-arthritic", OA = "OA")
  col_map <- c(NOF = "#1f77b4", OA = "#ff7f0e")
} else {
  group_levels <- c("non_arthritic","OA")
  x_labels <- c(non_arthritic = "non-arthritic", OA = "OA")
  col_map <- c(non_arthritic = "#1f77b4", OA = "#ff7f0e")
}
meta2$group <- factor(meta2$group, levels = group_levels)

## 3) res_df -> GeneID/GeneSymbol/padj Symbol padj 
res_tbl <- as.data.frame(res_df, stringsAsFactors = FALSE)
if (!"GeneID" %in% colnames(res_tbl)) res_tbl$GeneID <- rownames(res_df)
res_tbl <- res_tbl %>%
  as_tibble() %>%
  mutate(
    GeneID = as.character(GeneID),
    GeneSymbol = as.character(GeneSymbol)
  )

sym2gid <- res_tbl %>%
  filter(GeneSymbol %in% col6_targets) %>%
  arrange(padj) %>%
  distinct(GeneSymbol, .keep_all = TRUE) %>%
  select(GeneSymbol, GeneID, padj)

stopifnot(nrow(sym2gid) == 3)

## 4) Y 
df_all <- purrr::map_dfr(col6_targets, function(g){
  gid <- sym2gid$GeneID[match(g, sym2gid$GeneSymbol)]
  stopifnot(!is.na(gid), gid %in% rownames(norm_counts))
  tibble(
    GeneSymbol = g,
    group = meta2$group,
    log2_norm = log2(as.numeric(norm_counts[gid, ]) + 1)
  )
})

## Y +
ymin <- min(df_all$log2_norm, na.rm = TRUE)
ymax <- max(df_all$log2_norm, na.rm = TRUE)
yrng <- max(0.5, ymax - ymin)
ylim_common <- c(ymin - 0.05*yrng, ymax + 0.28*yrng)

## padj label
sig_code <- function(p){
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  "ns"
}
fmt_p4 <- function(p){
  if (is.na(p)) return("NA")
  sprintf("%.4f", p)
}

## 5) 
plot_one <- function(gene, keep_y_text = TRUE){
  
  gid  <- sym2gid$GeneID[match(gene, sym2gid$GeneSymbol)]
  padj <- sym2gid$padj[match(gene, sym2gid$GeneSymbol)]
  
  df <- df_all %>% filter(GeneSymbol == gene)
  
 ## ylim
  y_max <- max(df$log2_norm, na.rm = TRUE)
  y_min <- min(df$log2_norm, na.rm = TRUE)
  y_rng <- max(0.5, y_max - y_min)
  
  y_br   <- y_max + 0.18*y_rng
  y_tick <- y_br  - 0.08*y_rng
  y_txt  <- y_br  + 0.06*y_rng
  
  lab <- paste0(sig_code(padj), " (padj=", fmt_p4(padj), ")")
  
  p <- ggplot(df, aes(x = group, y = log2_norm)) +
    geom_boxplot(width = 0.55, outlier.shape = NA) +
    geom_point(aes(color = group), size = 2.2) +
    scale_color_manual(values = col_map) +
    scale_x_discrete(labels = x_labels) +
    coord_cartesian(ylim = ylim_common, clip = "off") +
    labs(
      title = gene,
      x = NULL,
      y = if (keep_y_text) "log2(normalized counts + 1)" else NULL
    ) +
    ## bracket + text
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.8) +
    annotate("segment", x = 1, xend = 1, y = y_br, yend = y_tick, linewidth = 0.8) +
    annotate("segment", x = 2, xend = 2, y = y_br, yend = y_tick, linewidth = 0.8) +
    annotate("text", x = 1.5, y = y_txt, label = lab, size = 4) +
    theme_classic(base_size = 16) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
      axis.line = element_line(linewidth = 1.0),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 14),
      axis.title.y = element_text(size = 16),
 ## 
      plot.margin = margin(16, 18, 10, 10)
    )
  
 ## COL6A2/COL6A3 y / y 
  if (!keep_y_text) {
    p <- p + theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank()
    )
  }
  
  p
}

p1 <- plot_one("COL6A1", keep_y_text = TRUE)
p2 <- plot_one("COL6A2", keep_y_text = FALSE)
p3 <- plot_one("COL6A3", keep_y_text = FALSE)

## 6) Y 
ggsave(file.path(outdir, "COL6A1.png"), p1, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A2.png"), p2, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A3.png"), p3, width = 6, height = 6, dpi = 600)

ggsave(file.path(outdir, "COL6A1.pdf"), p1, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A2.pdf"), p2, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A3.pdf"), p3, width = 6, height = 6)

## 7) 18×6
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_all <- p1 + p2 + p3 + plot_layout(nrow = 1)
  ggsave(file.path(outdir, "COL6_3panels.png"), p_all, width = 18, height = 6, dpi = 600)
  ggsave(file.path(outdir, "COL6_3panels.pdf"), p_all, width = 18, height = 6)
}

p1; p2; p3

outdir <- "OUTPUT"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## 1) 
write.table(meta, file.path(outdir, "metadata_group_clean.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

write.table(res_df, file.path(outdir, "DESeq2_results_allgenes.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

norm_counts <- counts(dds, normalized = TRUE)
write.table(norm_counts, file.path(outdir, "DESeq2_normCounts_matrix.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

## 2) DESeq2
saveRDS(dds, file.path(outdir, "dds.rds"))
saveRDS(res, file.path(outdir, "res.rds"))
saveRDS(res_df, file.path(outdir, "res_df.rds"))
saveRDS(norm_counts, file.path(outdir, "norm_counts.rds"))

## 3) session
writeLines(capture.output(sessionInfo()),
           file.path(outdir, "sessionInfo.txt"))
#GSE175716
setwd("~/Desktop/SHENGXIN/GSE179716/GEOdata")
## =========================
## Reload GSE179716 outputs (for re-plot)
## =========================
suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(readr)
})

## 0) set OUTPUT folder
output_dir <- "~/Desktop/SHENGXIN/GSE179716/GEOdata/OUTPUT"  # <- 
stopifnot(dir.exists(output_dir))

## 1) file paths
f_dds  <- file.path(output_dir, "GSE179716_LateOA_vs_EarlyOA_dds.rds")
f_meta <- file.path(output_dir, "GSE179716_LateOA_vs_EarlyOA_meta.tsv")
f_resd <- file.path(output_dir, "GSE179716_LateOA_vs_EarlyOA_res_df.rds")
f_norm <- file.path(output_dir, "GSE179716_LateOA_vs_EarlyOA_normCounts_mat.rds")
f_res  <- file.path(output_dir, "GSE179716_LateOA_vs_EarlyOA_res.rds")  # optional

stopifnot(file.exists(f_dds), file.exists(f_meta), file.exists(f_resd), file.exists(f_norm))

## 2) load objects
dds         <- readRDS(f_dds)
meta        <- readr::read_tsv(f_meta, show_col_types = FALSE) %>% as.data.frame()
res_df      <- readRDS(f_resd)
norm_counts <- readRDS(f_norm)

## 3) normalize meta (critical: align to norm_counts colnames)
stopifnot(all(c("sample","group") %in% colnames(meta)))
meta$sample <- as.character(meta$sample)
meta$group  <- as.character(meta$group)

# counts ！
stopifnot(all(colnames(norm_counts) %in% meta$sample))
meta <- meta[match(colnames(norm_counts), meta$sample), , drop = FALSE]
stopifnot(identical(meta$sample, colnames(norm_counts)))

# LateOA vs EarlyOA
meta$group <- factor(meta$group, levels = c("EarlyOA","LateOA"))

## 4) optional: load DESeq2 results object
res <- NULL
if (file.exists(f_res)) res <- readRDS(f_res)

## 5) quick sanity check
print(table(meta$group))
cat("dds:", class(dds), "\n")
cat("norm_counts dim:", paste(dim(norm_counts), collapse=" x "), "\n")
cat("res_df dim:", paste(dim(res_df), collapse=" x "), "\n")

## =========================
## GSE107308 COL6 plots (match your original style; same Y across 3 genes)
## Output:
## 1) DESeq2_PLOTS/COL6A1.png/pdf
## 2) DESeq2_PLOTS/COL6A2.png/pdf
## 3) DESeq2_PLOTS/COL6A3.png/pdf
## 4) DESeq2_PLOTS/COL6_3panels.png/pdf  (optional)
## =========================

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
})

stopifnot(exists("dds"), exists("meta"), exists("res_df"))

outdir <- "DESeq2_PLOTS"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

col6_targets <- c("COL6A1","COL6A2","COL6A3")

## 1) normalized counts
norm_counts <- counts(dds, normalized = TRUE)

## 2) meta counts NA
meta2 <- as.data.frame(meta)

## sample_id / sample 
if ("sample_id" %in% colnames(meta2)) {
  meta2$sample_id <- as.character(meta2$sample_id)
  rownames(meta2) <- meta2$sample_id
} else if ("sample" %in% colnames(meta2)) {
  meta2$sample <- as.character(meta2$sample)
  meta2$sample_id <- meta2$sample
  rownames(meta2) <- meta2$sample_id
} else {
 ## rownames 
  meta2$sample_id <- rownames(meta2)
  meta2$sample_id <- as.character(meta2$sample_id)
  rownames(meta2) <- meta2$sample_id
}

stopifnot(all(colnames(norm_counts) %in% rownames(meta2)))
meta2 <- meta2[colnames(norm_counts), , drop = FALSE]
stopifnot(identical(rownames(meta2), colnames(norm_counts)))

## & NOF/OA non_arthritic/OA
meta2$group <- as.character(meta2$group)

if (all(c("NOF","OA") %in% unique(meta2$group))) {
  group_levels <- c("NOF","OA")
  x_labels <- c(NOF = "non-arthritic", OA = "OA")
  col_map <- c(NOF = "#1f77b4", OA = "#ff7f0e")
} else if (all(c("non_arthritic","OA") %in% unique(meta2$group))) {
  group_levels <- c("non_arthritic","OA")
  x_labels <- c(non_arthritic = "non-arthritic", OA = "OA")
  col_map <- c(non_arthritic = "#1f77b4", OA = "#ff7f0e")
} else if (all(c("EarlyOA","LateOA") %in% unique(meta2$group))) {
 ## Early/LateGSE179716 
  group_levels <- c("EarlyOA","LateOA")
  x_labels <- c(EarlyOA = "Early OA", LateOA = "Late OA")
  col_map <- c(EarlyOA = "#1f77b4", LateOA = "#ff7f0e")
} else {
  stop("meta$group （NOF/OA  non_arthritic/OA  EarlyOA/LateOA）。 meta2$group。")
}

meta2$group <- factor(meta2$group, levels = group_levels)

## 3) res_df -> GeneID/GeneSymbol/padj Symbol padj 
res_tbl <- as.data.frame(res_df, stringsAsFactors = FALSE)

if (!"GeneID" %in% colnames(res_tbl)) {
  res_tbl$GeneID <- rownames(res_df)
}

## GeneSymbol rownames symbol → 
stopifnot("GeneSymbol" %in% colnames(res_tbl))

res_tbl <- res_tbl %>%
  as_tibble() %>%
  mutate(
    GeneID = as.character(GeneID),
    GeneSymbol = as.character(GeneSymbol)
  )

sym2gid <- res_tbl %>%
  filter(GeneSymbol %in% col6_targets) %>%
  arrange(padj) %>%
  distinct(GeneSymbol, .keep_all = TRUE) %>%
  select(GeneSymbol, GeneID, padj)

stopifnot(nrow(sym2gid) == 3)

## 4) Y 
df_all <- purrr::map_dfr(col6_targets, function(g){
  gid <- sym2gid$GeneID[match(g, sym2gid$GeneSymbol)]
  stopifnot(!is.na(gid), gid %in% rownames(norm_counts))
  tibble(
    GeneSymbol = g,
    group = meta2$group,
    log2_norm = log2(as.numeric(norm_counts[gid, ]) + 1)
  )
})

## Y +
ymin <- min(df_all$log2_norm, na.rm = TRUE)
ymax <- max(df_all$log2_norm, na.rm = TRUE)
yrng <- max(0.5, ymax - ymin)
ylim_common <- c(ymin - 0.05*yrng, ymax + 0.28*yrng)

## padj label
sig_code <- function(p){
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  "ns"
}
fmt_p4 <- function(p){
  if (is.na(p)) return("NA")
  sprintf("%.4f", p)
}

## 5) 
plot_one <- function(gene, keep_y_text = TRUE){
  
  gid  <- sym2gid$GeneID[match(gene, sym2gid$GeneSymbol)]
  padj <- sym2gid$padj[match(gene, sym2gid$GeneSymbol)]
  
  df <- df_all %>% filter(GeneSymbol == gene)
  
 ## ylim
  y_max <- max(df$log2_norm, na.rm = TRUE)
  y_min <- min(df$log2_norm, na.rm = TRUE)
  y_rng <- max(0.5, y_max - y_min)
  
  y_br   <- y_max + 0.18*y_rng
  y_tick <- y_br  - 0.08*y_rng
  y_txt  <- y_br  + 0.06*y_rng
  
  lab <- paste0(sig_code(padj), " (padj=", fmt_p4(padj), ")")
  
  p <- ggplot(df, aes(x = group, y = log2_norm)) +
    geom_boxplot(width = 0.55, outlier.shape = NA) +
    geom_point(aes(color = group), size = 2.2) +
    scale_color_manual(values = col_map) +
    scale_x_discrete(labels = x_labels) +
    coord_cartesian(ylim = ylim_common, clip = "off") +
    labs(
      title = gene,
      x = NULL,
      y = if (keep_y_text) "log2(normalized counts + 1)" else NULL
    ) +
    ## bracket + text
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.8) +
    annotate("segment", x = 1, xend = 1, y = y_br, yend = y_tick, linewidth = 0.8) +
    annotate("segment", x = 2, xend = 2, y = y_br, yend = y_tick, linewidth = 0.8) +
    annotate("text", x = 1.5, y = y_txt, label = lab, size = 4) +
    theme_classic(base_size = 16) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
      axis.line = element_line(linewidth = 1.0),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 14),
      axis.title.y = element_text(size = 16),
 ## /
      plot.margin = margin(16, 18, 10, 10)
    )
  
 ## COL6A2/COL6A3 y / y 
  if (!keep_y_text) {
    p <- p + theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank()
    )
  }
  
  p
}

p1 <- plot_one("COL6A1", keep_y_text = TRUE)
p2 <- plot_one("COL6A2", keep_y_text = FALSE)
p3 <- plot_one("COL6A3", keep_y_text = FALSE)

## 6) Y 
ggsave(file.path(outdir, "COL6A1.png"), p1, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A2.png"), p2, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A3.png"), p3, width = 6, height = 6, dpi = 600)

ggsave(file.path(outdir, "COL6A1.pdf"), p1, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A2.pdf"), p2, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A3.pdf"), p3, width = 6, height = 6)
## ---- SVG (Adobe Illustrator compatible) ----
## ---- SVG (Adobe Illustrator compatible) ----
ggsave(file.path(outdir, "COL6A1.svg"), p1, width = 6, height = 6, device = "svg")
ggsave(file.path(outdir, "COL6A2.svg"), p2, width = 6, height = 6, device = "svg")
ggsave(file.path(outdir, "COL6A3.svg"), p3, width = 6, height = 6, device = "svg")

if (requireNamespace("patchwork", quietly = TRUE)) {
  ggsave(file.path(outdir, "COL6_3panels.svg"), p_all, width = 18, height = 6, device = "svg")
}



## 7) 18×6
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_all <- p1 + p2 + p3 + plot_layout(nrow = 1)
  ggsave(file.path(outdir, "COL6_3panels.png"), p_all, width = 18, height = 6, dpi = 600)
  ggsave(file.path(outdir, "COL6_3panels.pdf"), p_all, width = 18, height = 6)
}

p1; p2; p3

#GSE168505
setwd("~/Desktop/SHENGXIN/GSE168505/GEOdata")
library(DESeq2)
library(readr)
library(dplyr)
library(tibble)

## 1) dds
dds <- readRDS("dds_OA_vs_nonarthritic_DESeq2.rds")

## 2) meta dds 
## 2) meta 
meta <- readr::read_tsv("metadata_group_clean.tsv", show_col_types = FALSE) %>%
  dplyr::mutate(
    sample_id = as.character(sample_id),
    group     = as.character(group)
  )

meta <- as.data.frame(meta)   # ： data.frame  rownames
stopifnot(!anyDuplicated(meta$sample_id))
rownames(meta) <- meta$sample_id

## dds NA / 
stopifnot(all(colnames(counts(dds)) %in% rownames(meta)))
meta <- meta[colnames(counts(dds)), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(counts(dds))))


## 
table(meta$group)
head(meta)


## 3) res_df
res_df <- readr::read_tsv("DESeq2_OA_vs_nonarthritic_allgenes.tsv", show_col_types = FALSE)

## res_df GeneSymbol
if (!"GeneSymbol" %in% colnames(res_df)) {
  annot <- readr::read_tsv("Human.GRCh38.p13.annot.tsv", show_col_types = FALSE) %>%
    transmute(GeneID = as.character(GeneID), GeneSymbol = as.character(Symbol))
  res_df <- res_df %>%
    mutate(GeneID = as.character(GeneID)) %>%
    left_join(annot, by = "GeneID")
}
## =========================

## ============================================================
## GSE168505: COL6 plots (same style; same Y across COL6A1/2/3)

## ============================================================
## GSE168505 COL6 plots (same style; same Y across 3 genes)
## Inputs:
##   1) metadata_group_clean.tsv
##   2) DESeq2_normalized_counts.tsv
##   3) DESeq2_COL6_results.tsv
## Outputs (DESeq2_PLOTS/):
##   COL6A1.png/pdf/svg
##   COL6A2.png/pdf/svg
##   COL6A3.png/pdf/svg
##   COL6_3panels.png/pdf/svg (optional)
## ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
})

## ----------------------------
## 0) files
## ----------------------------
meta_tsv  <- "metadata_group_clean.tsv"
norm_tsv  <- "DESeq2_normalized_counts.tsv"
col6_tsv  <- "DESeq2_COL6_results.tsv"

stopifnot(file.exists(meta_tsv), file.exists(norm_tsv), file.exists(col6_tsv))

outdir <- "DESeq2_PLOTS"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

col6_targets <- c("COL6A1","COL6A2","COL6A3")

## ----------------------------
## 1) read meta + align later
## ----------------------------
meta <- readr::read_tsv(meta_tsv, show_col_types = FALSE) %>%
  mutate(
    sample_id = as.character(sample_id),
    group     = as.character(group)
  ) %>%
  as.data.frame()

stopifnot(!anyDuplicated(meta$sample_id))
rownames(meta) <- meta$sample_id

## group style (match morning)
if (all(c("non_arthritic","OA") %in% unique(meta$group))) {
  group_levels <- c("non_arthritic","OA")
  x_labels <- c(non_arthritic = "non-arthritic", OA = "OA")
  col_map <- c(non_arthritic = "#1f77b4", OA = "#ff7f0e")
} else if (all(c("NOF","OA") %in% unique(meta$group))) {
  group_levels <- c("NOF","OA")
  x_labels <- c(NOF = "non-arthritic", OA = "OA")
  col_map <- c(NOF = "#1f77b4", OA = "#ff7f0e")
} else {
  stop("meta$group （non_arthritic/OA  NOF/OA）。 metadata_group_clean.tsv")
}

## ----------------------------
## 2) read normalized counts (rows=GeneSymbol, cols=GSM...)
## /…1 GeneSymbol
## ----------------------------
norm_tbl <- readr::read_tsv(norm_tsv, show_col_types = FALSE)

# ...1 
if (!"GeneSymbol" %in% colnames(norm_tbl)) {
  colnames(norm_tbl)[1] <- "GeneSymbol"
}
norm_tbl <- norm_tbl %>% mutate(GeneSymbol = as.character(GeneSymbol))

# matrix
norm_mat <- norm_tbl %>%
  distinct(GeneSymbol, .keep_all = TRUE) %>%         #  gene symbol
  column_to_rownames("GeneSymbol") %>%
  as.matrix()

mode(norm_mat) <- "numeric"  # 

## ----------------------------
## 3) align meta to norm_mat columns (GSM sample IDs)
## ----------------------------
stopifnot(all(colnames(norm_mat) %in% rownames(meta)))
meta2 <- meta[colnames(norm_mat), , drop = FALSE]
stopifnot(identical(rownames(meta2), colnames(norm_mat)))

meta2$group <- factor(meta2$group, levels = group_levels)

## ----------------------------
## 4) read COL6 padj table
## ----------------------------
col6_res <- readr::read_tsv(col6_tsv, show_col_types = FALSE) %>%
  mutate(GeneSymbol = as.character(GeneSymbol))

padj_map <- col6_res %>%
  filter(GeneSymbol %in% col6_targets) %>%
  select(GeneSymbol, padj) %>%
  distinct(GeneSymbol, .keep_all = TRUE)

stopifnot(nrow(padj_map) == 3)

## ----------------------------
## 5) build long df for plotting (shared Y)
## ----------------------------
stopifnot(all(col6_targets %in% rownames(norm_mat)))

df_all <- purrr::map_dfr(col6_targets, function(g){
  tibble(
    GeneSymbol = g,
    group      = meta2$group,
    log2_norm  = log2(as.numeric(norm_mat[g, ]) + 1)
  )
})

ymin <- min(df_all$log2_norm, na.rm = TRUE)
ymax <- max(df_all$log2_norm, na.rm = TRUE)
yrng <- max(0.5, ymax - ymin)
ylim_common <- c(ymin - 0.05*yrng, ymax + 0.28*yrng)

sig_code <- function(p){
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  "ns"
}
fmt_p4 <- function(p){
  if (is.na(p)) return("NA")
  sprintf("%.4f", p)
}

## ----------------------------
## 6) plotting function (same style as morning)
## ----------------------------
plot_one <- function(gene, keep_y_text = TRUE){
  
  padj <- padj_map$padj[match(gene, padj_map$GeneSymbol)]
  df   <- df_all %>% filter(GeneSymbol == gene)
  
  y_max <- max(df$log2_norm, na.rm = TRUE)
  y_min <- min(df$log2_norm, na.rm = TRUE)
  y_rng <- max(0.5, y_max - y_min)
  
  y_br   <- y_max + 0.18*y_rng
  y_tick <- y_br  - 0.08*y_rng
  y_txt  <- y_br  + 0.06*y_rng
  
  lab <- paste0(sig_code(padj), " (padj=", fmt_p4(padj), ")")
  
  p <- ggplot(df, aes(x = group, y = log2_norm)) +
    geom_boxplot(width = 0.55, outlier.shape = NA) +
    geom_point(
      aes(color = group),
      size = 2.2,
      position = position_jitter(width = 0.10, height = 0)
    ) +
    scale_color_manual(values = col_map) +
    scale_x_discrete(labels = x_labels) +
    coord_cartesian(ylim = ylim_common, clip = "off") +
    labs(
      title = gene,
      x = NULL,
      y = if (keep_y_text) "log2(normalized counts + 1)" else NULL
    ) +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.8) +
    annotate("segment", x = 1, xend = 1, y = y_br, yend = y_tick, linewidth = 0.8) +
    annotate("segment", x = 2, xend = 2, y = y_br, yend = y_tick, linewidth = 0.8) +
    annotate("text", x = 1.5, y = y_txt, label = lab, size = 4) +
    theme_classic(base_size = 16) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
      axis.line = element_line(linewidth = 1.0),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 14),
      axis.title.y = element_text(size = 16),
      plot.margin = margin(16, 18, 10, 10)
    )
  
  if (!keep_y_text) {
    p <- p + theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank()
    )
  }
  p
}

p1 <- plot_one("COL6A1", keep_y_text = TRUE)
p2 <- plot_one("COL6A2", keep_y_text = FALSE)
p3 <- plot_one("COL6A3", keep_y_text = FALSE)

## ----------------------------
## 7) save
## ----------------------------
ggsave(file.path(outdir, "COL6A1.png"), p1, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A2.png"), p2, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A3.png"), p3, width = 6, height = 6, dpi = 600)

ggsave(file.path(outdir, "COL6A1.pdf"), p1, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A2.pdf"), p2, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A3.pdf"), p3, width = 6, height = 6)

if (!requireNamespace("svglite", quietly = TRUE)) {
  message("Tip: install.packages('svglite') for better SVG output.")
}
ggsave(file.path(outdir, "COL6A1.svg"), p1, width = 6, height = 6, device = "svg")
ggsave(file.path(outdir, "COL6A2.svg"), p2, width = 6, height = 6, device = "svg")
ggsave(file.path(outdir, "COL6A3.svg"), p3, width = 6, height = 6, device = "svg")

if (requireNamespace("patchwork", quietly = TRUE)) {
  p_all <- p1 + p2 + p3 + patchwork::plot_layout(ncol = 3)
  ggsave(file.path(outdir, "COL6_3panels.png"), p_all, width = 18, height = 6, dpi = 600)
  ggsave(file.path(outdir, "COL6_3panels.pdf"), p_all, width = 18, height = 6)
  ggsave(file.path(outdir, "COL6_3panels.svg"), p_all, width = 18, height = 6, device = "svg")
}

message("Done. Outputs in: ", normalizePath(outdir))

