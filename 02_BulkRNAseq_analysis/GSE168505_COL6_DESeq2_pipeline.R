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

# （ID）
all(rownames(tpms_raw) == rownames(annot))

# ID
sum(duplicated(rownames(annot)))

##  annot$Symbol  tpms_raw （）

# 1) （GeneID）
tpms_raw$GeneID <- rownames(tpms_raw)
tpms_raw <- tpms_raw[, c("GeneID", setdiff(colnames(tpms_raw), "GeneID"))]

# 2)  SymbolSymbol /NA  GeneID 
new_rn <- annot$Symbol
new_rn[is.na(new_rn) | new_rn == ""] <- tpms_raw$GeneID[is.na(new_rn) | new_rn == ""]

# 3)  Symbol（）
new_rn <- make.unique(new_rn)

# 4) 
rownames(tpms_raw) <- new_rn

# 
head(tpms_raw$GeneID)
head(rownames(tpms_raw))
## 0) （）
tpms_raw_bak <- tpms_raw

## 1) log2（ GeneID ）
tpms_mat <- tpms_raw
if ("GeneID" %in% colnames(tpms_mat)) {
  tpms_mat <- tpms_mat[, setdiff(colnames(tpms_mat), "GeneID")]
}

tpms_mat <- as.matrix(tpms_mat)
storage.mode(tpms_mat) <- "numeric"

## 2) log2(x + 1)
tpms_log2 <- log2(tpms_mat + 1)

## 3) （Symbol）
out <- data.frame(Gene = rownames(tpms_log2), tpms_log2, check.names = FALSE)
names(out)[1] <- ""   # （）

## 4) （tab）
write.table(
  out,
  file = "tpms_log2.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

## tpms_log2  log2(TPM+1) （39376 x 7）
stopifnot(ncol(tpms_log2) == 7)

# 1) 3 = 11A (non-arthritic)4 = 01A (OA)
tpms_11A_log2 <- tpms_log2[, 1:3, drop = FALSE]
tpms_01A_log2 <- tpms_log2[, 4:7, drop = FALSE]

# （）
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

#  sample_id（DESeq2/edgeR ）
rownames(meta) <- meta$sample_id
write.table(meta, "metadata_group_clean.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

## COUNTS TPM 
counts_raw <- read.table("GSE168505_raw_counts_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
## 2) counts  annot （）
stopifnot(nrow(counts_raw) == nrow(annot))
stopifnot(all(rownames(counts_raw) == rownames(annot)))

## 3)  annot$Symbol  counts_raw （ TPM）
counts_raw$GeneID <- rownames(counts_raw)
counts_raw <- counts_raw[, c("GeneID", setdiff(colnames(counts_raw), "GeneID"))]

new_rn_counts <- annot$Symbol
new_rn_counts[is.na(new_rn_counts) | new_rn_counts == ""] <-
  counts_raw$GeneID[is.na(new_rn_counts) | new_rn_counts == ""]

new_rn_counts <- make.unique(new_rn_counts)
rownames(counts_raw) <- new_rn_counts

## 4) （）
counts_raw_bak <- counts_raw

## 5)  log2(x + 1)
counts_mat <- counts_raw
if ("GeneID" %in% colnames(counts_mat)) {
  counts_mat <- counts_mat[, setdiff(colnames(counts_mat), "GeneID")]
}
counts_mat <- as.matrix(counts_mat)
storage.mode(counts_mat) <- "numeric"

counts_log2 <- log2(counts_mat + 1)

## 6) 3 = 11A（non-arthritic）4 = 01A（OA）
stopifnot(ncol(counts_log2) == 7)

counts_11A_log2 <- counts_log2[, 1:3, drop = FALSE]
counts_01A_log2 <- counts_log2[, 4:7, drop = FALSE]

## 7) （ tpms_log2.txt row.names=TRUE, col.names=NA）
write.table(counts_log2,     "counts_log2.txt",     sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
write.table(counts_01A_log2, "counts01A_log2.txt",  sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
write.table(counts_11A_log2, "counts11A_log2.txt",  sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)

## （）
head(counts_raw$GeneID)
head(rownames(counts_raw))
colnames(counts_11A_log2)
colnames(counts_01A_log2)
## =========================
## COL6 differential expression with DESeq2 (raw counts)
## =========================
library(DESeq2)
library(tidyverse)

## 1)  counts （ GeneID ）
counts_mat <- counts_raw
if ("GeneID" %in% colnames(counts_mat)) {
  counts_mat <- counts_mat[, setdiff(colnames(counts_mat), "GeneID")]
}
counts_mat <- as.matrix(counts_mat)

## counts（DESeq2）
# countsnumeric
if (!all(counts_mat == round(counts_mat), na.rm = TRUE)) {
  warning("counts_mat contains non-integers; rounding to integers for DESeq2.")
}
counts_mat <- round(counts_mat)
storage.mode(counts_mat) <- "integer"

## 2)  metadata（ counts ）
meta <- read.delim("metadata_group_clean.tsv", check.names = FALSE)
rownames(meta) <- meta$sample_id

# 
meta <- meta[colnames(counts_mat), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat)))

# non_arthritic  reference
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))
table(meta$group)

library(DESeq2)

## ===== 1)  protein_coding  =====
gt <- trimws(tolower(as.character(annot$GeneType)))   #  + 
keep_pc <- !is.na(gt) & grepl("protein", gt)          #  protein （）

cat("keep_pc TRUE:", sum(keep_pc), " / ", length(keep_pc), "\n")

counts_mat_pc <- counts_mat[keep_pc, , drop = FALSE]

# counts>0
stopifnot(nrow(counts_mat_pc) > 0)
stopifnot(sum(counts_mat_pc) > 0)

## ===== 2)  DESeq2 （counts ）=====
counts_mat_pc <- round(counts_mat_pc)
storage.mode(counts_mat_pc) <- "integer"

# meta  counts （）
meta <- meta[colnames(counts_mat_pc), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat_pc)))
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))

dds <- DESeqDataSetFromMatrix(
  countData = counts_mat_pc,
  colData   = meta,
  design    = ~ group
)




# （）
dds <- dds[rowSums(counts(dds)) >= 10, ]

## 5)  DESeq2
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

#  join  meta（ sample_id ）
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

# （ NA）
stopifnot(!any(is.na(plot_df$group)))

# 
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)

# 1)  plot_dflog2(normalized counts + 1)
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

# 2) （ DESeq2 padj）
sig_code <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

padj_df <- res_df %>%
  select(GeneSymbol, padj) %>%
  distinct()

# 3) （++padj）
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)

# padj_df（ res_df ）
padj_df <- res_df %>% 
  select(GeneSymbol, padj) %>% 
  distinct()

sig_code <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

# （ [ ）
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

# 3) （ dplyr::filter）
plot_one_gene <- function(gene){
  
  # ---  ---
  stopifnot(all(c("GeneSymbol","group","log2_norm") %in% colnames(plot_df)))
  stopifnot(all(c("GeneSymbol","padj") %in% colnames(padj_df)))
  
  df <- plot_df[plot_df$GeneSymbol == gene, , drop = FALSE]
  if (nrow(df) == 0) stop(paste0("No data found for gene: ", gene))
  
  padj <- padj_df$padj[match(gene, padj_df$GeneSymbol)]
  padj_txt <- ifelse(is.na(padj), "NA", formatC(padj, digits = 4, format = "f"))
  lab <- paste0(sig_code(padj), " (padj=", padj_txt, ")")
  
  #  x  + 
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

# 2)  COL6A1
ggsave("COL6A1_DESeq2_normCounts_log2_boxplot.pdf", p1, width = 6, height = 6)

# 3)  COL6A1/2/3（ col6_hits）
for (g in col6_hits) {
  p <- plot_one_gene(g)
  ggsave(paste0(g, "_DESeq2_normCounts_log2_boxplot.pdf"), p, width = 6, height = 6)
}

#  col6_hits  COL6A1/2/3
col6_hits
# 
col6_hits <- c("COL6A1", "COL6A2", "COL6A3")

# （PDF）
for (g in col6_hits) {
  p <- plot_one_gene(g)
  ggsave(
    filename = paste0(g, "_DESeq2_normCounts_log2_boxplot.pdf"),
    plot = p,
    width = 6,
    height = 6
  )
}

#  COL6A2 / COL6A3
plot_one_gene("COL6A2")
plot_one_gene("COL6A3")
saveRDS(dds, file = "dds_OA_vs_nonarthritic_DESeq2.rds")
norm_counts <- counts(dds, normalized = TRUE)
write.table(norm_counts, "DESeq2_normalized_counts.tsv",
            sep="\t", quote=FALSE, col.names=NA)
#
# 
install.packages("patchwork")
library(patchwork)
library(dplyr)
library(ggplot2)

genes <- c("COL6A1","COL6A2","COL6A3")

# 1)  y （ panel  y ）
tmp <- plot_df %>% filter(GeneSymbol %in% genes)
ymin <- min(tmp$log2_norm, na.rm = TRUE)
ymax <- max(tmp$log2_norm, na.rm = TRUE)
ypad <- 0.30 * (ymax - ymin)
ylim <- c(ymin, ymax + ypad)

# 2) （）
p1 <- plot_one_gene("COL6A1") + coord_cartesian(ylim = ylim, clip = "off")
p2 <- plot_one_gene("COL6A2") + coord_cartesian(ylim = ylim, clip = "off")
p3 <- plot_one_gene("COL6A3") + coord_cartesian(ylim = ylim, clip = "off")

# 3) 
p_all <- (p1 | p2 | p3) +
  plot_layout(nrow = 1, axes = "collect", axis_titles = "collect")

p_all

# 4) 
ggsave("COL6_DESeq2_normCounts_log2_combined.pdf", p_all, width = 12, height = 4.8)
ggsave("COL6_DESeq2_normCounts_log2_combined.png", p_all, width = 12, height = 4.8, dpi = 300)


# res_df 
rank_df <- res_df[, c("GeneSymbol","stat")]
rank_df <- rank_df[!is.na(rank_df$stat) & rank_df$GeneSymbol != "", ]
rank_df <- rank_df[!duplicated(rank_df$GeneSymbol), ]
rank_df <- rank_df[order(rank_df$stat, decreasing = TRUE), ]

write.table(rank_df, "GSEA_rank_stat.rnk",
            sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]
up  <- sig[sig$log2FoldChange > 0, "GeneSymbol", drop=TRUE]
down<- sig[sig$log2FoldChange < 0, "GeneSymbol", drop=TRUE]

write.table(up,   "DESeq2_sig_up_genes.txt",   quote=FALSE, row.names=FALSE, col.names=FALSE)
write.table(down, "DESeq2_sig_down_genes.txt", quote=FALSE, row.names=FALSE, col.names=FALSE)

#
library(ggplot2)
library(dplyr)

padj_cut <- 0.05
lfc_cut  <- 1
label_genes <- c("COL6A1", "COL6A2", "COL6A3")

vol_df <- res_df %>%
  mutate(
    GeneBase = sub("_.*$", "", GeneSymbol),
    neglog10_padj = -log10(padj),
    status = case_when(
      is.na(padj) ~ "NA",
      padj < padj_cut & log2FoldChange >=  lfc_cut ~ "Up",
      padj < padj_cut & log2FoldChange <= -lfc_cut ~ "Down",
      TRUE ~ "NS"
    )
  ) %>%
  filter(!is.na(neglog10_padj), !is.na(log2FoldChange))  #  padj NA warning

p_vol <- ggplot(vol_df, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point(aes(color = status), alpha = 0.85, size = 1.6) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  scale_color_manual(values = c(Up="red", Down="blue", NS="grey60", `NA`="grey85")) +
  labs(
    x = "log2 fold change (OA vs non-arthritic)",
    y = "-log10(adjusted p-value)",
    title = "Volcano plot (DESeq2)"
  ) +
  theme_classic(base_size = 16) +
  theme(legend.title = element_blank())

#  COL6A1/2/3
library(dplyr)
library(ggplot2)
library(ggrepel)

# ---------------------------
# 0)  vol_df（ res_df ）
# res_df: GeneSymbol, log2FoldChange, padj ()
# ---------------------------
vol_df <- res_df %>%
  mutate(
    GeneBase = sub("_.*$", "", GeneSymbol),
    neglog10_padj = -log10(padj),
    neglog10_padj = ifelse(is.finite(neglog10_padj), neglog10_padj, NA_real_)
  )

# （）
padj_cut <- 0.05
lfc_cut  <- 1

vol_df <- vol_df %>%
  mutate(
    status = case_when(
      is.na(padj) ~ "NA",
      padj < padj_cut & log2FoldChange >=  lfc_cut ~ "Up",
      padj < padj_cut & log2FoldChange <= -lfc_cut ~ "Down",
      TRUE ~ "NS"
    )
  )

# ---------------------------
# 1) COL6 + Up  Top10（ padj ）
#     GeneBase  padj 
# ---------------------------
col6_genes <- c("COL6A1", "COL6A2", "COL6A3")

label_up10 <- vol_df %>%
  filter(status == "Up") %>%
  group_by(GeneBase) %>%
  slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(padj) %>%
  slice_head(n = 10)

label_col6 <- vol_df %>%
  filter(GeneBase %in% col6_genes) %>%
  group_by(GeneBase) %>%
  slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
  ungroup()

label_df <- bind_rows(label_col6, label_up10) %>%
  distinct(GeneBase, .keep_all = TRUE)

# ---------------------------
# 2)  x （0 ）
# ---------------------------
xmax <- max(abs(vol_df$log2FoldChange), na.rm = TRUE)
xmax <- max(xmax, lfc_cut) * 1.05  # 

# ---------------------------
# 3) （ +  + ）
# ---------------------------
p_vol_center <- ggplot(vol_df, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point(aes(color = status), alpha = 0.85, size = 1.6) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.7) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.7) +
  scale_color_manual(
    values = c(Up="red", Down="blue", NS="grey60", `NA`="grey85"),
    breaks = c("Down", "NS", "Up", "NA")
  ) +
  scale_x_continuous(limits = c(-xmax, xmax)) +
  labs(
    x = "log2 fold change (OA vs non-arthritic)",
    y = "-log10(adjusted p-value)",
    title = "Volcano plot (DESeq2)"
  ) +
  theme_classic(base_size = 16) +
  theme(legend.title = element_blank())

# （“”）
p_vol_center <- p_vol_center +
  ggrepel::geom_text_repel(
    data = label_df,
    aes(label = GeneBase),
    size = 3.6,              # 
    fontface = "plain",      # 
    color = "black",
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0,
    segment.color = "black",
    segment.size = 0.35,     # 
    max.overlaps = Inf
  )

# ---------------------------
# 4) 
# ---------------------------
ggsave("Volcano_DESeq2_OA_vs_nonarthritic_sym_center_COL6_upTop10.png",
       p_vol_center, width = 7.2, height = 5.6, dpi = 300)
ggsave("Volcano_DESeq2_OA_vs_nonarthritic_sym_center_COL6_upTop10.pdf",
       p_vol_center, width = 7.2, height = 5.6)

#Col6
library(dplyr)
library(ggplot2)
library(ggrepel)

# （）
# padj_cut <- 0.05
# lfc_cut  <- 1

# ========= 0)  vol_df “” =========
vol_df2 <- vol_df %>%
  as.data.frame() %>%
  mutate(
    GeneBase = if ("GeneBase" %in% colnames(.)) GeneBase else sub("_.*$", "", GeneSymbol),
    neglog10_padj = -log10(padj),
    status = case_when(
      !is.na(padj) & padj < padj_cut & log2FoldChange >=  lfc_cut ~ "Up",
      !is.na(padj) & padj < padj_cut & log2FoldChange <= -lfc_cut ~ "Down",
      !is.na(padj) ~ "NS",
      TRUE ~ NA_character_
    )
  ) %>%
  #  Up/Down/NS（ NA legend  NA）
  filter(!is.na(status)) %>%
  mutate(status = factor(status, levels = c("Down", "NS", "Up")))

#  0 
xmax <- max(abs(vol_df2$log2FoldChange), na.rm = TRUE)

# ========= 1) “”（ p_vol/p_vol_center！） =========
p_base <- ggplot(vol_df2, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point(aes(color = status), alpha = 0.85, size = 1.6) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.7) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.7) +
  scale_color_manual(values = c(Up="red", Down="blue", NS="grey60")) +
  scale_x_continuous(limits = c(-xmax, xmax)) +
  labs(
    x = "log2 fold change (OA vs non-arthritic)",
    y = "-log10(adjusted p-value)",
    title = "Volcano plot (DESeq2)"
  ) +
  theme_classic(base_size = 16) +
  theme(legend.title = element_blank())

# ========= 2)  COL6（ padj ） =========
col6_genes <- c("COL6A1", "COL6A2", "COL6A3")

col6_df <- vol_df2 %>%
  filter(GeneBase %in% col6_genes) %>%
  arrange(GeneBase, padj) %>%
  distinct(GeneBase, .keep_all = TRUE)

col6_left  <- col6_df %>% filter(log2FoldChange < 0)
col6_right <- col6_df %>% filter(log2FoldChange >= 0)

# ========= 3)  COL6 +  + （） =========
p_vol_col6 <- p_base +
  geom_point(
    data = col6_df,
    aes(x = log2FoldChange, y = neglog10_padj),
    inherit.aes = FALSE,
    shape = 21, fill = "yellow", color = "black",
    size = 3.2, stroke = 0.9
  ) +
  ggrepel::geom_text_repel(
    data = col6_left,
    aes(x = log2FoldChange, y = neglog10_padj, label = GeneBase),
    inherit.aes = FALSE,
    nudge_x = -0.9,            # ✅ 
    color = "black",
    size = 5,
    box.padding = 1.0,         # ✅ 
    point.padding = 0.20,
    segment.color = "black",
    segment.size  = 0.30,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 1
  ) +
  ggrepel::geom_text_repel(
    data = col6_right,
    aes(x = log2FoldChange, y = neglog10_padj, label = GeneBase),
    inherit.aes = FALSE,
    nudge_x = 0.9,
    color = "black",
    size = 5,
    box.padding = 1.0,
    point.padding = 0.20,
    segment.color = "black",
    segment.size  = 0.30,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 1
  )

p_vol_col6

# ========= 4)  =========
ggsave("Volcano_DESeq2_center_COL6.png", p_vol_col6, width = 7, height = 6, dpi = 300)
ggsave("Volcano_DESeq2_center_COL6.pdf", p_vol_col6, width = 7, height = 6)

##GSE179716 raw counts analysis
setwd("GSE179716")
setwd("GEOdata")
###R
library(tidyverse)
chooseBioCmirror()
#BiocManager::install('GEOquery')
library(GEOquery)
#
Sys.setenv("VROOM_CONNECTION_SIZE"=99999999)
tpms_raw <- read.table("GSE179716_raw_counts_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
annot <- read.csv("Human.GRCh38.p13.annot.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
