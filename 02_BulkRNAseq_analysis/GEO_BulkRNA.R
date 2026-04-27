setwd("GSE168505")
setwd("GEOdata")
###加载R包
library(tidyverse)
chooseBioCmirror()
#BiocManager::install('GEOquery')
library(GEOquery)
#下载数据，如果文件夹中有会直接读入
Sys.setenv("VROOM_CONNECTION_SIZE"=99999999)
tpms_raw <- read.table("GSE168505_norm_counts_TPM_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
annot <- read.csv("Human.GRCh38.p13.annot.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
# 行数是否一致
nrow(tpms_raw) == nrow(annot)

# 行名（基因ID）是否完全一致
all(rownames(tpms_raw) == rownames(annot))

# 是否有重复的基因ID
sum(duplicated(rownames(annot)))

## 用 annot$Symbol 替换 tpms_raw 的行名（你已验证两者行名完全一致）

# 1) 先把原行名（GeneID）变成第一列
tpms_raw$GeneID <- rownames(tpms_raw)
tpms_raw <- tpms_raw[, c("GeneID", setdiff(colnames(tpms_raw), "GeneID"))]

# 2) 构建新的行名：优先 Symbol；Symbol 为空/NA 则用 GeneID 兜底
new_rn <- annot$Symbol
new_rn[is.na(new_rn) | new_rn == ""] <- tpms_raw$GeneID[is.na(new_rn) | new_rn == ""]

# 3) 避免重复 Symbol（自动加后缀）
new_rn <- make.unique(new_rn)

# 4) 替换行名
rownames(tpms_raw) <- new_rn

# 快速检查
head(tpms_raw$GeneID)
head(rownames(tpms_raw))
## 0) 备份（可选）
tpms_raw_bak <- tpms_raw

## 1) 取出需要做log2的数值矩阵（去掉 GeneID 这一列，如果存在）
tpms_mat <- tpms_raw
if ("GeneID" %in% colnames(tpms_mat)) {
  tpms_mat <- tpms_mat[, setdiff(colnames(tpms_mat), "GeneID")]
}

tpms_mat <- as.matrix(tpms_mat)
storage.mode(tpms_mat) <- "numeric"

## 2) log2(x + 1)
tpms_log2 <- log2(tpms_mat + 1)

## 3) 生成你截图那种格式：第一列是基因名（Symbol），且第一列列名为空
out <- data.frame(Gene = rownames(tpms_log2), tpms_log2, check.names = FALSE)
names(out)[1] <- ""   # 删除第一列的列名（表头留空）

## 4) 导出（tab分隔）
write.table(
  out,
  file = "tpms_log2.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

## tpms_log2 是你刚刚得到的 log2(TPM+1) 矩阵（39376 x 7）
stopifnot(ncol(tpms_log2) == 7)

# 1) 切分：前3列 = 11A (non-arthritic)，后4列 = 01A (OA)
tpms_11A_log2 <- tpms_log2[, 1:3, drop = FALSE]
tpms_01A_log2 <- tpms_log2[, 4:7, drop = FALSE]

# （可选）快速核对列名
colnames(tpms_11A_log2)
colnames(tpms_01A_log2)
#保存counts和tpms数据

write.table(tpms_log2,"tpms_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpms_01A_log2,"tpms01A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpms_11A_log2,"tpms11A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

#更干净的分组信息
meta <- read.delim("sample_metadata_01A_OA_11A_nonarth.tsv", check.names = FALSE)
# 建议：把组名改得更干净
meta$group <- ifelse(meta$group == "non-arthritic", "non_arthritic", meta$group)

# 设置行名为 sample_id（DESeq2/edgeR 很常用）
rownames(meta) <- meta$sample_id
write.table(meta, "metadata_group_clean.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

## COUNTS：按 TPM 同样流程处理
counts_raw <- read.table("GSE168505_raw_counts_GRCh38.p13_NCBI.tsv", sep = "\t",row.names = 1,check.names = F,header = T)
## 2) 自检：counts 和 annot 是否一一对应（建议跑一下）
stopifnot(nrow(counts_raw) == nrow(annot))
stopifnot(all(rownames(counts_raw) == rownames(annot)))

## 3) 用 annot$Symbol 替换 counts_raw 行名（同 TPM）
counts_raw$GeneID <- rownames(counts_raw)
counts_raw <- counts_raw[, c("GeneID", setdiff(colnames(counts_raw), "GeneID"))]

new_rn_counts <- annot$Symbol
new_rn_counts[is.na(new_rn_counts) | new_rn_counts == ""] <-
  counts_raw$GeneID[is.na(new_rn_counts) | new_rn_counts == ""]

new_rn_counts <- make.unique(new_rn_counts)
rownames(counts_raw) <- new_rn_counts

## 4) （可选）备份
counts_raw_bak <- counts_raw

## 5) 取数值矩阵并做 log2(x + 1)
counts_mat <- counts_raw
if ("GeneID" %in% colnames(counts_mat)) {
  counts_mat <- counts_mat[, setdiff(colnames(counts_mat), "GeneID")]
}
counts_mat <- as.matrix(counts_mat)
storage.mode(counts_mat) <- "numeric"

counts_log2 <- log2(counts_mat + 1)

## 6) 切分：前3列 = 11A（non-arthritic），后4列 = 01A（OA）
stopifnot(ncol(counts_log2) == 7)

counts_11A_log2 <- counts_log2[, 1:3, drop = FALSE]
counts_01A_log2 <- counts_log2[, 4:7, drop = FALSE]

## 7) 导出三个文件（格式与你现在的 tpms_log2.txt 一致：row.names=TRUE, col.names=NA）
write.table(counts_log2,     "counts_log2.txt",     sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
write.table(counts_01A_log2, "counts01A_log2.txt",  sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
write.table(counts_11A_log2, "counts11A_log2.txt",  sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)

## （可选）快速检查
head(counts_raw$GeneID)
head(rownames(counts_raw))
colnames(counts_11A_log2)
colnames(counts_01A_log2)
## =========================
## COL6 differential expression with DESeq2 (raw counts)
## =========================
library(DESeq2)
library(tidyverse)

## 1) 准备 counts 矩阵（去掉 GeneID 列）
counts_mat <- counts_raw
if ("GeneID" %in% colnames(counts_mat)) {
  counts_mat <- counts_mat[, setdiff(colnames(counts_mat), "GeneID")]
}
counts_mat <- as.matrix(counts_mat)

## 确保是整数counts（DESeq2需要）
# 如果你的counts本来就是整数，这一步不会改变；如果读进来变成numeric，也会强制转换
if (!all(counts_mat == round(counts_mat), na.rm = TRUE)) {
  warning("counts_mat contains non-integers; rounding to integers for DESeq2.")
}
counts_mat <- round(counts_mat)
storage.mode(counts_mat) <- "integer"

## 2) 读入并对齐 metadata（必须和 counts 列名顺序一致）
meta <- read.delim("metadata_group_clean.tsv", check.names = FALSE)
rownames(meta) <- meta$sample_id

# 对齐顺序
meta <- meta[colnames(counts_mat), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat)))

# 设定参考组：non_arthritic 作为 reference
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))
table(meta$group)

library(DESeq2)

## ===== 1) 更稳的 protein_coding 过滤 =====
gt <- trimws(tolower(as.character(annot$GeneType)))   # 去空格 + 小写
keep_pc <- !is.na(gt) & grepl("protein", gt)          # 只要含 protein 都保留（最稳）

cat("keep_pc TRUE:", sum(keep_pc), " / ", length(keep_pc), "\n")

counts_mat_pc <- counts_mat[keep_pc, , drop = FALSE]

# 必须确保过滤后还有基因、且总counts>0
stopifnot(nrow(counts_mat_pc) > 0)
stopifnot(sum(counts_mat_pc) > 0)

## ===== 2) 建 DESeq2 对象（counts 必须整数）=====
counts_mat_pc <- round(counts_mat_pc)
storage.mode(counts_mat_pc) <- "integer"

# meta 必须按 counts 列顺序对齐（你之前已经做过，这里再保险一次）
meta <- meta[colnames(counts_mat_pc), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat_pc)))
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))

dds <- DESeqDataSetFromMatrix(
  countData = counts_mat_pc,
  colData   = meta,
  design    = ~ group
)




# 简单低表达过滤（可按需调整阈值）
dds <- dds[rowSums(counts(dds)) >= 10, ]

## 5) 运行 DESeq2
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

# 准备一个用于 join 的 meta（保证只有一个 sample_id 列）
meta_join <- meta
if (!"sample_id" %in% colnames(meta_join)) meta_join$sample_id <- rownames(meta_join)

meta_join <- meta_join %>%
  dplyr::select(sample_id, group) %>%
  distinct()

# 生成作图数据
plot_df <- purrr::map_dfr(col6_hits, function(g){
  tibble(
    GeneSymbol = g,
    sample_id  = colnames(norm_counts),
    norm_count = as.numeric(norm_counts[g, ])
  ) %>%
    left_join(meta_join, by = "sample_id") %>%
    mutate(log2_norm = log2(norm_count + 1))
})

# 检查是否有没匹配上的样本（不应有 NA）
stopifnot(!any(is.na(plot_df$group)))

# 画图
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)

# 1) 准备 plot_df：log2(normalized counts + 1)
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

# 2) 显著性标签（用 DESeq2 padj）
sig_code <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

padj_df <- res_df %>%
  select(GeneSymbol, padj) %>%
  distinct()

# 3) 单基因作图函数（像你示例：大标题+括号+padj）
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)

# padj_df（你已有 res_df 的话就直接跑这一段）
padj_df <- res_df %>% 
  select(GeneSymbol, padj) %>% 
  distinct()

sig_code <- function(p){
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

# 单基因作图函数（注意：没有任何多余的 [ ）
library(ggplot2)

# 1) padj 表
padj_df <- unique(res_df[, c("GeneSymbol", "padj")])

# 2) 显著性符号
sig_code <- function(p){
  if (is.na(p)) return("NA")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
}

# 3) 单基因作图函数（稳：不用 dplyr::filter）
plot_one_gene <- function(gene){
  
  # --- 防呆检查 ---
  stopifnot(all(c("GeneSymbol","group","log2_norm") %in% colnames(plot_df)))
  stopifnot(all(c("GeneSymbol","padj") %in% colnames(padj_df)))
  
  df <- plot_df[plot_df$GeneSymbol == gene, , drop = FALSE]
  if (nrow(df) == 0) stop(paste0("No data found for gene: ", gene))
  
  padj <- padj_df$padj[match(gene, padj_df$GeneSymbol)]
  padj_txt <- ifelse(is.na(padj), "NA", formatC(padj, digits = 4, format = "f"))
  lab <- paste0(sig_code(padj), " (padj=", padj_txt, ")")
  
  # 设定 x 轴顺序 + 显示名
  df$group <- factor(df$group, levels = c("non_arthritic", "OA"))
  
  # 括号位置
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

# 1) 先预览一张
p1 <- plot_one_gene("COL6A1")
p1

# 2) 保存 COL6A1
ggsave("COL6A1_DESeq2_normCounts_log2_boxplot.pdf", p1, width = 6, height = 6)

# 3) 批量保存 COL6A1/2/3（你已有 col6_hits）
for (g in col6_hits) {
  p <- plot_one_gene(g)
  ggsave(paste0(g, "_DESeq2_normCounts_log2_boxplot.pdf"), p, width = 6, height = 6)
}

# 先确认 col6_hits 里包含 COL6A1/2/3
col6_hits
# 如果你想强制顺序：
col6_hits <- c("COL6A1", "COL6A2", "COL6A3")

# 分别保存（PDF）
for (g in col6_hits) {
  p <- plot_one_gene(g)
  ggsave(
    filename = paste0(g, "_DESeq2_normCounts_log2_boxplot.pdf"),
    plot = p,
    width = 6,
    height = 6
  )
}

# 预览一下 COL6A2 / COL6A3
plot_one_gene("COL6A2")
plot_one_gene("COL6A3")


#GSE179716 analysis
setwd("GSE179716")
setwd("GEOdata")
###加载R包
library(tidyverse)
chooseBioCmirror()
#BiocManager::install('GEOquery')
library(GEOquery)
#下载数据，如果文件夹中有会直接读入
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
# 0) 准备：确保 join key 类型正确
# ---------------------------
annot_pc <- annot_pc %>% mutate(GeneID = as.character(GeneID))

# meta 如果没有 sample 列，就从 rownames 补；如果已经有 sample 列，就不要再 rownames_to_column
meta2 <- meta
if (!"sample" %in% names(meta2)) {
  meta2 <- tibble::rownames_to_column(meta2, "sample")
}

# ---------------------------
# 1) 取 COL6 的 GeneID 映射（防止一个symbol多行）
# ---------------------------
col6_genes <- c("COL6A1","COL6A2","COL6A3")

col6_map <- annot_pc %>%
  filter(GeneSymbol %in% col6_genes) %>%
  distinct(GeneID, GeneSymbol)

# ---------------------------
# 2) 取 normalized counts 并转 long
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
    group = factor(group, levels = c("EarlyOA","LateOA")),  # 按你当前对比
    log2_norm = log2(normCount + 1)
  )

# ---------------------------
# 3) 取 padj（每个基因取最小 padj 的那一条 GeneID）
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

# 给每个facet算一个括号高度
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
# 4) 画图（facet 三联图 + 括号 + padj）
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
# 5) 保存
# ---------------------------
ggsave("COL6_GSE179716_DESeq2_normCounts_log2_boxplot.png", p_col6, width = 10, height = 4, dpi = 300)
ggsave("COL6_GSE179716_DESeq2_normCounts_log2_boxplot.pdf", p_col6, width = 10, height = 4)

#抖动重合的点绘制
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

#火山图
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

# 只保留能画的点（避免 removed NA 的 warning）
vol_plot_df <- vol_df %>%
  filter(!is.na(log2FoldChange), is.finite(neglog10_padj))

# x轴左右对称
xmax <- max(abs(vol_plot_df$log2FoldChange), na.rm = TRUE)

# COL6：若有重复行，取 padj_plot 最小那条
col6_df <- vol_plot_df %>%
  filter(GeneSymbol %in% col6_genes) %>%
  group_by(GeneSymbol) %>%
  slice_min(order_by = padj_plot, n = 1, with_ties = FALSE) %>%
  ungroup()

# ---------------------------
# 3) plot（全新对象，避免叠加旧标注）
# ---------------------------
p_vol <- ggplot(vol_plot_df, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point(aes(color = status), alpha = 0.85, size = 1.6) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.7) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.7) +
  scale_color_manual(values = c(Up="red", Down="blue", NS="grey60")) +
  coord_cartesian(xlim = c(-xmax, xmax), ylim = c(0, 15)) +   # ✅ 关键：y轴和昨天一致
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
# 0) 基本设置：输出文件夹 + 文件前缀
# =========================
prefix <- "GSE179716_LateOA_vs_EarlyOA"
outdir <- file.path(getwd(), "OUTPUT")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# 必要对象检查
stopifnot(exists("dds"), exists("annot_pc"))
if (!exists("meta")) stop("meta 不存在：请确认你已经创建过 meta（sample/group 分组表）。")

# =========================
# 1) 保存 meta（分组表）
# =========================
meta2 <- meta
if (!"sample" %in% colnames(meta2)) {
  meta2 <- tibble::rownames_to_column(meta2, "sample")
}
meta2 <- meta2 %>% dplyr::select(sample, group)

readr::write_tsv(meta2, file.path(outdir, paste0(prefix, "_meta.tsv")))

# =========================
# 2) 注释映射（GeneID 强制 character，避免 join 类型错）
# =========================
annot_map <- annot_pc %>%
  mutate(GeneID = as.character(GeneID)) %>%
  distinct(GeneID, GeneSymbol)

# =========================
# 3) DESeq2 结果表（LateOA vs EarlyOA）
# =========================
res <- results(dds, contrast = c("group", "LateOA", "EarlyOA"))

res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(annot_map, by = "GeneID") %>%
  relocate(GeneID, GeneSymbol)

readr::write_tsv(res_df, file.path(outdir, paste0(prefix, "_DESeq2_results.tsv")))

# =========================
# 4) normalized counts（整张矩阵也导出，方便以后随时画任意基因）
# =========================
norm_counts <- counts(dds, normalized = TRUE)

norm_df_all <- as.data.frame(norm_counts) %>%
  tibble::rownames_to_column("GeneID") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(annot_map, by = "GeneID") %>%
  relocate(GeneID, GeneSymbol)

readr::write_tsv(norm_df_all, file.path(outdir, paste0(prefix, "_DESeq2_normCounts.tsv")))

# =========================
# 5) 保存可恢复对象（以后不用重跑，直接读RDS就能改图）
# =========================
saveRDS(dds,         file.path(outdir, paste0(prefix, "_dds.rds")))
saveRDS(res,         file.path(outdir, paste0(prefix, "_res.rds")))
saveRDS(res_df,      file.path(outdir, paste0(prefix, "_res_df.rds")))
saveRDS(norm_counts, file.path(outdir, paste0(prefix, "_normCounts_mat.rds")))

# 记录 session 信息（以后复现版本很有用）
writeLines(capture.output(sessionInfo()),
           file.path(outdir, paste0(prefix, "_sessionInfo.txt")))

# =========================
# 6) 保存你已经画好的图（如果对象存在）
#    你现在常用的是：p_col6（boxplot）和 p_vol2（volcano）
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

message("✅ 全部已保存到: ", outdir)
print(list.files(outdir, pattern = prefix))



## =========================
#GSE107308+GSE111357(两个都属于GSE111358)
setwd("~/Desktop/SHENGXIN/GSE107308/GEOdata")
###加载R包
library(tidyverse)
chooseBioCmirror()
#BiocManager::install('GEOquery')
library(GEOquery)
#下载数据，如果文件夹中有会直接读入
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

## 1) 准备 counts 矩阵（去掉 GeneID 列）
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
## 0) INPUT (按需改文件名)
## -------------------------
meta_file  <- "metadata_group_clean.tsv"
annot_file <- "Human_GRCh38_p13.annot.tsv"

## 如果你已经在环境里有 counts_raw / counts_raw1 / annot，就可以跳过读文件部分
## counts_raw  <- read.delim("GSE107308_raw_counts_GRCh38.p13_NCBI.tsv", sep="\t", row.names=1, check.names=FALSE)
## counts_raw1 <- read.delim("GSE111357_raw_counts_GRCh38.p13_NCBI.tsv", sep="\t", row.names=1, check.names=FALSE)
## annot       <- read.delim(annot_file, sep="\t", row.names=1, check.names=FALSE)

## -------------------------
## 1) 合并 counts（你已验证 rownames 完全一致）
## -------------------------
stopifnot(identical(rownames(counts_raw), rownames(counts_raw1)))
counts_mat <- cbind(counts_raw, counts_raw1)

## 确保样本名不重复
stopifnot(!anyDuplicated(colnames(counts_mat)))

## DESeq2 需要整数
counts_mat <- round(as.matrix(counts_mat))
storage.mode(counts_mat) <- "integer"

## 去掉全0基因（可选但推荐）
counts_mat <- counts_mat[rowSums(counts_mat) > 0, , drop = FALSE]

## -------------------------
## 2) 读入并对齐 metadata
##    要求 meta 至少有：sample_id, group
## -------------------------
meta <- read.delim(meta_file, sep = "\t", check.names = FALSE)
stopifnot(all(c("sample_id", "group") %in% colnames(meta)))

meta$sample_id <- as.character(meta$sample_id)
rownames(meta) <- meta$sample_id

## 对齐顺序到 counts 列名
stopifnot(all(colnames(counts_mat) %in% rownames(meta)))
meta <- meta[colnames(counts_mat), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(counts_mat)))

## 设定参考组：non_arthritic 为 reference
meta$group <- factor(meta$group, levels = c("non_arthritic", "OA"))
print(table(meta$group))

## -------------------------
## 3) protein_coding 过滤（稳：按 GeneID 对齐，而不是假设同顺序）
## -------------------------
## 确保 annot 的 GeneID 在 rownames（如果你的 annot 不是这样，可取消下面注释自行调整）
## rownames(annot) <- annot$GeneID

## 自动识别 GeneType 列名（通常是 GeneType）
gt_col <- intersect(c("GeneType", "gene_type", "GeneBiotype", "biotype"), colnames(annot))[1]
stopifnot(!is.na(gt_col))

gt_all <- trimws(tolower(as.character(annot[[gt_col]])))
keep_pc_annot <- !is.na(gt_all) & grepl("protein", gt_all)

## 把 annot 的 protein_coding 映射到 counts 的行（GeneID）
idx <- match(rownames(counts_mat), rownames(annot))
keep_pc <- keep_pc_annot[idx]
keep_pc[is.na(keep_pc)] <- FALSE

cat("protein-like genes kept:", sum(keep_pc), " / ", length(keep_pc), "\n")
counts_mat_pc <- counts_mat[keep_pc, , drop = FALSE]
stopifnot(nrow(counts_mat_pc) > 0, sum(counts_mat_pc) > 0)

## -------------------------
## 4) 建 DESeq2 对象 + 低表达过滤 + DESeq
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


## 低表达过滤（阈值可调）
dds <- dds[rowSums(counts(dds)) >= 10, ]

dds <- DESeq(dds)

res <- results(dds, contrast = c("group", "OA", "non_arthritic"))

## -------------------------
## 5) 导出结果（加入 GeneSymbol / GeneType）
## -------------------------
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
rownames(res_df) <- NULL
res_df$GeneID <- as.character(res_df$GeneID)

annot_df <- as.data.frame(annot)
annot_df$GeneID <- rownames(annot_df)
rownames(annot_df) <- NULL
annot_df$GeneID <- as.character(annot_df$GeneID)

## 自动识别 Symbol 列名（不同注释文件可能不同）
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
## 6) 提取 COL6A1/2/3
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

## 2) 强制 meta 对齐到 norm_counts 的列名（解决 group NA 的根本原因）
## =========================
## FIX: align meta to norm_counts columns (robust)
## =========================
meta2 <- as.data.frame(meta)

# 1) 先把 sample_id 变成字符，并强制 rownames = sample_id（别用 if 判断）
stopifnot("sample_id" %in% colnames(meta2))
meta2$sample_id <- as.character(meta2$sample_id)
rownames(meta2) <- meta2$sample_id

# 2) 清洗样本ID（防止 X 前缀、.1 后缀、_后面附加信息导致匹配失败）
clean_id <- function(x){
  x <- trimws(as.character(x))
  x <- sub("^X", "", x)           # R 可能给列名加 X
  x <- sub("\\.\\d+$", "", x)     # 去掉 .1/.2 这种
  x <- sub("[_ ].*$", "", x)      # 去掉 _ 或空格后面的附加信息
  x
}

cnt_ids_raw  <- colnames(norm_counts)
cnt_ids      <- clean_id(cnt_ids_raw)

meta_ids_raw <- rownames(meta2)
meta_ids     <- clean_id(meta_ids_raw)

# 用清洗后的ID做 rownames，保留原始ID备用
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

# 4) 最后把 meta2 行名设回 counts 的原始列名（后面画图更直观）
rownames(meta2) <- cnt_ids_raw

# group 因子顺序（按你的比较：non_arthritic vs OA）
meta2$group <- factor(meta2$group, levels = c("non_arthritic","OA"))
stopifnot(identical(rownames(meta2), colnames(norm_counts)))


# group 因子顺序
meta2$group <- factor(meta2$group, levels = c("non_arthritic","OA"))
x_labels <- c(non_arthritic = "non-arthritic", OA = "OA")   # 想改成 EarlyOA/LateOA 就改这里

## 3) res_df 转成普通 tibble，避免 Rle 列导致 dplyr 报错
res_tbl <- as.data.frame(res_df, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  mutate(
    GeneID = as.character(GeneID),
    GeneSymbol = as.character(GeneSymbol)
  )

## 4) GeneSymbol -> GeneID（若重复：按 padj 最小保留一条）
sym2gid <- res_tbl %>%
  filter(GeneSymbol %in% col6_targets) %>%
  arrange(padj) %>%
  distinct(GeneSymbol, .keep_all = TRUE) %>%
  select(GeneSymbol, GeneID, padj)

stopifnot(nrow(sym2gid) > 0)

## 5) padj 显著性符号（向量化）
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
  
  # 括号位置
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

## 7) 生成 + 保存单图
p1 <- plot_one_gene("COL6A1")
p2 <- plot_one_gene("COL6A2")
p3 <- plot_one_gene("COL6A3")

ggsave(file.path(outdir, "COL6A1_boxplot.pdf"), p1, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A2_boxplot.pdf"), p2, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A3_boxplot.pdf"), p3, width = 6, height = 6)

ggsave(file.path(outdir, "COL6A1_boxplot.png"), p1, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A2_boxplot.png"), p2, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A3_boxplot.png"), p3, width = 6, height = 6, dpi = 600)

## 8) 合成一张三联图（可选：如果你装了 patchwork）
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

# 1) 清洗样本名（防止 X 前缀 / .1 后缀 / _附加信息）
clean_id <- function(x){
  x <- trimws(as.character(x))
  x <- sub("^X", "", x)           # R 有时会给列名加 X
  x <- sub("\\.\\d+$", "", x)     # 去掉 .1/.2
  x <- sub("[_ ].*$", "", x)      # 去掉 "_" 或空格后面附加信息
  x
}

# 2) 取三份列名并清洗
merge_cols_raw <- colnames(raw_counts_merge)
nof_cols_raw   <- colnames(counts_raw)
oa_cols_raw    <- colnames(counts_raw1)

merge_cols <- clean_id(merge_cols_raw)
nof_cols   <- clean_id(nof_cols_raw)
oa_cols    <- clean_id(oa_cols_raw)

# 3) 用“清洗后”的列名判定组别
group_vec <- ifelse(merge_cols %in% nof_cols, "NOF",
                    ifelse(merge_cols %in% oa_cols, "OA", NA))

# 4) 生成 meta（sample_id 用 raw_counts_merge 的原始列名，保证后续 DESeq2 直接对齐）
meta <- data.frame(
  sample_id = merge_cols_raw,
  group     = group_vec,
  stringsAsFactors = FALSE
)

# 5) 检查是否有未分组样本
if (any(is.na(meta$group))) {
  cat("### Unassigned samples (please check column names):\n")
  print(meta$sample_id[is.na(meta$group)])
  stop("Some samples could not be assigned to NOF or OA.")
}

# 6) 最终 sanity check：顺序必须和 raw_counts_merge 列顺序一致
stopifnot(identical(meta$sample_id, colnames(raw_counts_merge)))
print(table(meta$group))

# 7) 写出文件
write.table(meta, "metadata_NOF_OA.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved: metadata_NOF_OA.tsv\n")

#生成新的三合一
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

## 2) meta 对齐到 counts 列名（最关键：不再出 NA）
meta2 <- as.data.frame(meta)
if (!"sample_id" %in% colnames(meta2)) meta2$sample_id <- rownames(meta2)
meta2$sample_id <- as.character(meta2$sample_id)
rownames(meta2) <- meta2$sample_id

stopifnot(all(colnames(norm_counts) %in% rownames(meta2)))
meta2 <- meta2[colnames(norm_counts), , drop = FALSE]
stopifnot(identical(rownames(meta2), colnames(norm_counts)))

## 组名 & 显示名（你要 NOF/OA 就自动适配；否则用 non_arthritic/OA）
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

## 3) res_df -> GeneID/GeneSymbol/padj 映射（每个 Symbol 取 padj 最小那条）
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

## 4) 先把三基因全部数据拼起来，用于统一 Y 轴
df_all <- purrr::map_dfr(col6_targets, function(g){
  gid <- sym2gid$GeneID[match(g, sym2gid$GeneSymbol)]
  stopifnot(!is.na(gid), gid %in% rownames(norm_counts))
  tibble(
    GeneSymbol = g,
    group = meta2$group,
    log2_norm = log2(as.numeric(norm_counts[gid, ]) + 1)
  )
})

## 统一 Y 轴范围（给括号+文字留顶部空间）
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

## 5) 单基因作图（风格贴近你最开始那张）
plot_one <- function(gene, keep_y_text = TRUE){
  
  gid  <- sym2gid$GeneID[match(gene, sym2gid$GeneSymbol)]
  padj <- sym2gid$padj[match(gene, sym2gid$GeneSymbol)]
  
  df <- df_all %>% filter(GeneSymbol == gene)
  
  ## 括号位置：跟数据范围走，但所有图用同一 ylim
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
      ## 你说的“上面和右面留空间”：避免括号文字贴边
      plot.margin = margin(16, 18, 10, 10)
    )
  
  ## COL6A2/COL6A3：不显示 y 轴数字/刻度，但保留 y 轴直线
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

## 6) 保存三张单图（同一 Y 轴）
ggsave(file.path(outdir, "COL6A1.png"), p1, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A2.png"), p2, width = 6, height = 6, dpi = 600)
ggsave(file.path(outdir, "COL6A3.png"), p3, width = 6, height = 6, dpi = 600)

ggsave(file.path(outdir, "COL6A1.pdf"), p1, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A2.pdf"), p2, width = 6, height = 6)
ggsave(file.path(outdir, "COL6A3.pdf"), p3, width = 6, height = 6)

## 7) 三联图（不改你之前的尺寸：18×6；可选）
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_all <- p1 + p2 + p3 + plot_layout(nrow = 1)
  ggsave(file.path(outdir, "COL6_3panels.png"), p_all, width = 18, height = 6, dpi = 600)
  ggsave(file.path(outdir, "COL6_3panels.pdf"), p_all, width = 18, height = 6)
}

p1; p2; p3

outdir <- "OUTPUT"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## 1) 保存表格（可读、可分享）
write.table(meta, file.path(outdir, "metadata_group_clean.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

write.table(res_df, file.path(outdir, "DESeq2_results_allgenes.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

norm_counts <- counts(dds, normalized = TRUE)
write.table(norm_counts, file.path(outdir, "DESeq2_normCounts_matrix.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

## 2) 保存可恢复对象（以后不用重跑DESeq2）
saveRDS(dds, file.path(outdir, "dds.rds"))
saveRDS(res, file.path(outdir, "res.rds"))
saveRDS(res_df, file.path(outdir, "res_df.rds"))
saveRDS(norm_counts, file.path(outdir, "norm_counts.rds"))

## 3) 保存session信息（复现必备）
writeLines(capture.output(sessionInfo()),
           file.path(outdir, "sessionInfo.txt"))
#重新画GSE175716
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
output_dir <- "~/Desktop/SHENGXIN/GSE179716/GEOdata/OUTPUT"  # <- 改成你的实际路径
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

# 对齐顺序到 counts 列名（必须！）
stopifnot(all(colnames(norm_counts) %in% meta$sample))
meta <- meta[match(colnames(norm_counts), meta$sample), , drop = FALSE]
stopifnot(identical(meta$sample, colnames(norm_counts)))

# 因子顺序（LateOA vs EarlyOA）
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

## 2) meta 对齐到 counts 列名（最关键：不再出 NA）
meta2 <- as.data.frame(meta)

## 兼容 sample_id / sample 两种列名
if ("sample_id" %in% colnames(meta2)) {
  meta2$sample_id <- as.character(meta2$sample_id)
  rownames(meta2) <- meta2$sample_id
} else if ("sample" %in% colnames(meta2)) {
  meta2$sample <- as.character(meta2$sample)
  meta2$sample_id <- meta2$sample
  rownames(meta2) <- meta2$sample_id
} else {
  ## 如果啥都没有，就用 rownames 兜底
  meta2$sample_id <- rownames(meta2)
  meta2$sample_id <- as.character(meta2$sample_id)
  rownames(meta2) <- meta2$sample_id
}

stopifnot(all(colnames(norm_counts) %in% rownames(meta2)))
meta2 <- meta2[colnames(norm_counts), , drop = FALSE]
stopifnot(identical(rownames(meta2), colnames(norm_counts)))

## 组名 & 显示名（你要 NOF/OA 就自动适配；否则用 non_arthritic/OA）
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
  ## 如果你是 Early/Late（GSE179716 常见），也自动适配
  group_levels <- c("EarlyOA","LateOA")
  x_labels <- c(EarlyOA = "Early OA", LateOA = "Late OA")
  col_map <- c(EarlyOA = "#1f77b4", LateOA = "#ff7f0e")
} else {
  stop("meta$group 里找不到可识别的组名（NOF/OA 或 non_arthritic/OA 或 EarlyOA/LateOA）。请检查 meta2$group。")
}

meta2$group <- factor(meta2$group, levels = group_levels)

## 3) res_df -> GeneID/GeneSymbol/padj 映射（每个 Symbol 取 padj 最小那条）
res_tbl <- as.data.frame(res_df, stringsAsFactors = FALSE)

if (!"GeneID" %in% colnames(res_tbl)) {
  res_tbl$GeneID <- rownames(res_df)
}

## GeneSymbol 可能不存在（极少见），则直接用 rownames 当 symbol 不行 → 直接报错更安全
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

## 4) 先把三基因全部数据拼起来，用于统一 Y 轴
df_all <- purrr::map_dfr(col6_targets, function(g){
  gid <- sym2gid$GeneID[match(g, sym2gid$GeneSymbol)]
  stopifnot(!is.na(gid), gid %in% rownames(norm_counts))
  tibble(
    GeneSymbol = g,
    group = meta2$group,
    log2_norm = log2(as.numeric(norm_counts[gid, ]) + 1)
  )
})

## 统一 Y 轴范围（给括号+文字留顶部空间）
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

## 5) 单基因作图（风格贴近你最开始那张）
plot_one <- function(gene, keep_y_text = TRUE){
  
  gid  <- sym2gid$GeneID[match(gene, sym2gid$GeneSymbol)]
  padj <- sym2gid$padj[match(gene, sym2gid$GeneSymbol)]
  
  df <- df_all %>% filter(GeneSymbol == gene)
  
  ## 括号位置：跟该基因数据范围走，但所有图用同一 ylim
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
      ## 给“上面和右面”留空间，防止括号/文字贴边
      plot.margin = margin(16, 18, 10, 10)
    )
  
  ## COL6A2/COL6A3：不显示 y 轴数字/刻度，但保留 y 轴直线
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

## 6) 保存三张单图（同一 Y 轴）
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



## 7) 三联图（不改你之前的尺寸：18×6；可选）
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_all <- p1 + p2 + p3 + plot_layout(nrow = 1)
  ggsave(file.path(outdir, "COL6_3panels.png"), p_all, width = 18, height = 6, dpi = 600)
  ggsave(file.path(outdir, "COL6_3panels.pdf"), p_all, width = 18, height = 6)
}

p1; p2; p3

#重新画GSE168505
setwd("~/Desktop/SHENGXIN/GSE168505/GEOdata")
library(DESeq2)
library(readr)
library(dplyr)
library(tibble)

## 1) dds
dds <- readRDS("dds_OA_vs_nonarthritic_DESeq2.rds")

## 2) meta（优先从 dds 拿）
## 2) 用你之前的 meta 文件（推荐）
meta <- readr::read_tsv("metadata_group_clean.tsv", show_col_types = FALSE) %>%
  dplyr::mutate(
    sample_id = as.character(sample_id),
    group     = as.character(group)
  )

meta <- as.data.frame(meta)   # 关键：转成 data.frame 再设 rownames
stopifnot(!anyDuplicated(meta$sample_id))
rownames(meta) <- meta$sample_id

## 最关键：对齐到 dds 的样本顺序（避免 NA / 顺序错）
stopifnot(all(colnames(counts(dds)) %in% rownames(meta)))
meta <- meta[colnames(counts(dds)), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(counts(dds))))


## 快速检查
table(meta$group)
head(meta)


## 3) res_df
res_df <- readr::read_tsv("DESeq2_OA_vs_nonarthritic_allgenes.tsv", show_col_types = FALSE)

## 如果 res_df 没有 GeneSymbol，则用注释表补上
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
  stop("meta$group 不是预期的分组名（non_arthritic/OA 或 NOF/OA）。请检查 metadata_group_clean.tsv")
}

## ----------------------------
## 2) read normalized counts (rows=GeneSymbol, cols=GSM...)
##    注意：这个文件首列表头可能是空的/…1，所以要强制改名为 GeneSymbol
## ----------------------------
norm_tbl <- readr::read_tsv(norm_tsv, show_col_types = FALSE)

# 修正第一列列名（可能是 ...1 或者空）
if (!"GeneSymbol" %in% colnames(norm_tbl)) {
  colnames(norm_tbl)[1] <- "GeneSymbol"
}
norm_tbl <- norm_tbl %>% mutate(GeneSymbol = as.character(GeneSymbol))

# 转成 matrix
norm_mat <- norm_tbl %>%
  distinct(GeneSymbol, .keep_all = TRUE) %>%         # 防止重复 gene symbol
  column_to_rownames("GeneSymbol") %>%
  as.matrix()

mode(norm_mat) <- "numeric"  # 确保是数值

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

