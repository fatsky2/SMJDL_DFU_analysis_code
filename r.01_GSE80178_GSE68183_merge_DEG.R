
rm(list = ls())
gc()


# logFC < 0.585  参考同数据集同疾病文献 PMID: 42045413
## 1. 设置路径
ORIGINAL_DIR <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4"

DIR_68183 <- file.path(ORIGINAL_DIR, "00_rawdata/GSE68183")
DIR_80178 <- file.path(ORIGINAL_DIR, "00_rawdata/GSE80178")

output <- file.path(
  ORIGINAL_DIR,
  "01_GSE80178_GSE68183_merge_DEG"
)

if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}

setwd(output)

library(dplyr)
library(tibble)
library(limma)
library(sva)
library(ggplot2)
library(ggrepel)
library(ComplexHeatmap)
library(grid)

## 2. 读取 GSE68183 数据
expr_68183 <- read.csv(
  file.path(DIR_68183, "02.dat.GSE68183.csv"),
  row.names = 1,
  check.names = FALSE
)

group_68183 <- read.csv(
  file.path(DIR_68183, "02.group.GSE68183.csv"),
  stringsAsFactors = FALSE
)

expr_68183 <- as.matrix(expr_68183)
storage.mode(expr_68183) <- "numeric"

## DFS 和 NFS 均归为 Control
group_68183$group <- ifelse(
  group_68183$group %in% c("DFS", "NFS"),
  "Control",
  NA
)

group_68183$batch <- "GSE68183"

## 3. 读取 GSE80178 数据
expr_80178 <- read.csv(
  file.path(DIR_80178, "02.dat.GSE80178.csv"),
  row.names = 1,
  check.names = FALSE
)

group_80178 <- read.csv(
  file.path(DIR_80178, "02.group.GSE80178.csv"),
  stringsAsFactors = FALSE
)

expr_80178 <- as.matrix(expr_80178)
storage.mode(expr_80178) <- "numeric"

## 统一分组名称
group_80178$group <- ifelse(
  group_80178$group == "DFU",
  "DFU",
  ifelse(
    group_80178$group == "Control",
    "Control",
    NA
  )
)

group_80178$batch <- "GSE80178"

## 4. 检查样本分组
cat("GSE68183 分组情况：\n")
print(table(group_68183$group, useNA = "ifany"))

cat("GSE80178 分组情况：\n")
print(table(group_80178$group, useNA = "ifany"))

## 5. 检查表达矩阵与分组信息是否匹配
group_68183 <- group_68183[
  match(colnames(expr_68183), group_68183$sample),
]

group_80178 <- group_80178[
  match(colnames(expr_80178), group_80178$sample),
]

if (anyNA(group_68183$sample) || anyNA(group_80178$sample)) {
  stop("表达矩阵与分组信息中的样本无法匹配，请检查样本名称。")
}

if (anyNA(group_68183$group) || anyNA(group_80178$group)) {
  stop("存在未识别的分组，请检查原始分组信息。")
}

stopifnot(
  identical(colnames(expr_68183), group_68183$sample),
  identical(colnames(expr_80178), group_80178$sample)
)

## 6. 检查表达矩阵
if (any(!is.finite(expr_68183)) || any(!is.finite(expr_80178))) {
  stop("表达矩阵存在 NA、Inf 或非有限值，请检查原始数据。")
}

if (anyDuplicated(rownames(expr_68183)) ||
    anyDuplicated(rownames(expr_80178))) {
  stop("表达矩阵存在重复 Gene Symbol，请先处理重复基因。")
}

## 7. 取两个数据集共有的基因
common_genes <- intersect(
  rownames(expr_68183),
  rownames(expr_80178)
)

cat("GSE68183 基因数：", nrow(expr_68183), "\n")
cat("GSE80178 基因数：", nrow(expr_80178), "\n")
cat("共有基因数：", length(common_genes), "\n")

if (length(common_genes) == 0) {
  stop("两个数据集没有共同基因，请检查 Symbol 行名。")
}

expr_68183 <- expr_68183[common_genes, , drop = FALSE]
expr_80178 <- expr_80178[common_genes, , drop = FALSE]

## 8. 合并表达矩阵
expr_merge <- cbind(
  expr_68183,
  expr_80178
)

## 9. 合并分组信息
group_merge <- bind_rows(
  group_68183,
  group_80178
)

group_merge$group <- factor(
  group_merge$group,
  levels = c("Control", "DFU")
)

group_merge$batch <- factor(
  group_merge$batch,
  levels = c("GSE68183", "GSE80178")
)

rownames(group_merge) <- group_merge$sample

## 按表达矩阵列顺序排列分组信息
group_merge <- group_merge[
  match(colnames(expr_merge), group_merge$sample),
]

stopifnot(
  identical(colnames(expr_merge), group_merge$sample)
)

cat("\n合并后分组情况：\n")
print(table(group_merge$group))

cat("\n数据集与分组交叉表：\n")
print(table(group_merge$batch, group_merge$group))

## 检查最终样本数量
if (ncol(expr_merge) != nrow(group_merge)) {
  stop("表达矩阵与分组信息样本数量不一致。")
}

if (any(!is.finite(expr_merge))) {
  stop("合并表达矩阵存在非有限值。")
}

## 保存合并前的表达矩阵及分组信息
write.csv(
  expr_merge,
  file = "01_expression_before_ComBat.csv"
)

write.csv(
  group_merge,
  file = "02_merged_group_info.csv",
  row.names = FALSE
)

## 10. 检查 ComBat 设计矩阵
design_check <- model.matrix(
  ~ batch + group,
  data = group_merge
)

if (qr(design_check)$rank < ncol(design_check)) {
  stop("batch 和 group 存在完全共线性，无法继续进行 ComBat。")
}

## 11. ComBat 批次效应校正
mod <- model.matrix(
  ~ group,
  data = group_merge
)

expr_combat <- ComBat(
  dat = expr_merge,
  batch = group_merge$batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)

write.csv(
  expr_combat,
  file = "03_expression_after_ComBat.csv"
)

## 12. PCA 检查批次校正效果
plot_pca <- function(mat, metadata, title, filename) {
  
  pca <- prcomp(
    t(mat),
    scale. = FALSE
  )
  
  pca_data <- data.frame(
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    sample = rownames(pca$x)
  )
  
  pca_data <- left_join(
    pca_data,
    metadata,
    by = "sample"
  )
  
  variance <- round(
    100 * summary(pca)$importance[2, 1:2],
    2
  )
  
  p <- ggplot(
    pca_data,
    aes(
      x = PC1,
      y = PC2,
      color = group,
      shape = batch
    )
  ) +
    geom_point(size = 3.5) +
    labs(
      title = title,
      x = paste0("PC1 (", variance[1], "%)"),
      y = paste0("PC2 (", variance[2], "%)")
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      legend.position = "top"
    )
  
  ggsave(
    filename,
    plot = p,
    width = 7,
    height = 6
  )
  
  return(p)
}

p1 <- plot_pca(
  expr_merge,
  group_merge,
  "PCA Before ComBat",
  "04_PCA_before_ComBat.pdf"
)

p2 <- plot_pca(
  expr_combat,
  group_merge,
  "PCA After ComBat",
  "05_PCA_after_ComBat.pdf"
)

ggsave(
  "04_PCA_before_ComBat.png",
  p1,
  width = 7,
  height = 6,
  dpi = 300
)

ggsave(
  "05_PCA_after_ComBat.png",
  p2,
  width = 7,
  height = 6,
  dpi = 300
)

## 13. limma 差异分析
## ComBat 已经校正 batch，因此 limma 仅使用 group
design <- model.matrix(
  ~ group,
  data = group_merge
)

fit <- lmFit(
  expr_combat,
  design
)

fit <- eBayes(fit)

## DFU 相对于 Control
DEG <- topTable(
  fit,
  coef = "groupDFU",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

DEG <- DEG %>%
  rownames_to_column("Gene") %>%
  arrange(adj.P.Val)

## 14. 差异基因筛选
logFC_cutoff <- 0.585
P_cutoff <- 0.05

DEG$change <- ifelse(
  DEG$adj.P.Val < P_cutoff &
    DEG$logFC > logFC_cutoff,
  "UP",
  ifelse(
    DEG$adj.P.Val < P_cutoff &
      DEG$logFC < -logFC_cutoff,
    "DOWN",
    "NOT"
  )
)

DEG$change <- factor(
  DEG$change,
  levels = c("DOWN", "NOT", "UP")
)

sig_diff <- DEG %>%
  filter(
    adj.P.Val < P_cutoff,
    abs(logFC) > logFC_cutoff
  )

cat("\n差异分析结果：\n")
cat("全部基因数：", nrow(DEG), "\n")
cat("显著差异基因数：", nrow(sig_diff), "\n")
print(table(DEG$change))

## 保存差异分析结果
write.csv(
  DEG,
  file = "06_DEG_all_limma.csv",
  row.names = FALSE
)

write.csv(
  sig_diff,
  file = "07_DEG_significant_FDR.csv",
  row.names = FALSE
)

## 名义 P 值 < 0.05
deg_nominal <- DEG %>%
  filter(P.Value < 0.05)

write.csv(
  deg_nominal,
  file = "08_DEG_significant_nominalP.csv",
  row.names = FALSE
)

## 15. 提取指定基因结果
target_genes <- c("KDR", "ESR2")

deg_target <- DEG %>%
  filter(Gene %in% target_genes)

write.csv(
  deg_target,
  file = "09_target_gene_results.csv",
  row.names = FALSE
)

## 16. 统计差异基因数量
deg_summary <- data.frame(
  Category = c("Up", "Down", "Not"),
  Number = c(
    sum(DEG$change == "UP"),
    sum(DEG$change == "DOWN"),
    sum(DEG$change == "NOT")
  )
)

write.csv(
  deg_summary,
  file = "10_DEG_summary.csv",
  row.names = FALSE
)

## 17. 火山图
Volcanol <- function(
    data,
    symbol,
    p,
    logFC,
    cut_P = 0.05,
    cut_FC = 0.5,
    top = 20
) {
  
  deg <- data
  
  deg$Symbol <- as.character(deg[[symbol]])
  deg$P <- as.numeric(deg[[p]])
  deg$FC <- as.numeric(deg[[logFC]])
  
  ## 防止 P 值为 0
  deg$P[deg$P <= 0] <- .Machine$double.xmin
  
  deg <- deg %>%
    filter(
      !is.na(Symbol),
      !is.na(P),
      !is.na(FC),
      is.finite(P),
      is.finite(FC)
    )
  
  deg$change <- ifelse(
    deg$P < cut_P & deg$FC > cut_FC,
    "Up",
    ifelse(
      deg$P < cut_P & deg$FC < -cut_FC,
      "Down",
      "Stable"
    )
  )
  
  deg$change <- factor(
    deg$change,
    levels = c("Down", "Stable", "Up")
  )
  
  ## 计算坐标范围
  x.num <- max(abs(deg$FC), na.rm = TRUE)
  y.num <- max(-log10(deg$P), na.rm = TRUE)
  
  if (!is.finite(x.num) || x.num == 0) {
    x.num <- 1
  }
  
  if (!is.finite(y.num) || y.num == 0) {
    y.num <- 1
  }
  
  x.limit <- max(x.num * 1.2, cut_FC * 1.5)
  y.limit <- max(y.num * 1.2, -log10(cut_P) * 1.2)
  
  ## 分别选取上下调基因进行标注
  n_label <- max(1, floor(top / 2))
  
  Up1 <- deg %>%
    filter(change == "Up") %>%
    arrange(P) %>%
    slice_head(n = n_label)
  
  Down1 <- deg %>%
    filter(change == "Down") %>%
    arrange(P) %>%
    slice_head(n = n_label)
  
  label_data <- bind_rows(Up1, Down1)
  
  ## 统计上下调基因数量
  n_up <- sum(deg$change == "Up")
  n_down <- sum(deg$change == "Down")
  n_stable <- sum(deg$change == "Stable")
  
  p1 <- ggplot(
    deg,
    aes(
      x = FC,
      y = -log10(P)
    )
  ) +
    geom_point(
      aes(color = change),
      size = 2,
      alpha = 0.8
    ) +
    scale_color_manual(
      values = c(
        "Down" = "#74add1",
        "Stable" = "grey75",
        "Up" = "#d73027"
      ),
      breaks = c("Down", "Stable", "Up"),
      labels = c(
        paste0("Down (N=", n_down, ")"),
        paste0("Stable (N=", n_stable, ")"),
        paste0("Up (N=", n_up, ")")
      )
    ) +
    geom_vline(
      xintercept = c(-cut_FC, cut_FC),
      linetype = 2,
      color = "grey40"
    ) +
    geom_hline(
      yintercept = -log10(cut_P),
      linetype = 4,
      color = "grey40"
    ) +
    geom_point(
      data = label_data,
      aes(x = FC, y = -log10(P)),
      shape = 21,
      size = 3,
      stroke = 0.5,
      fill = "white",
      color = "black",
      inherit.aes = FALSE
    ) +
    geom_text_repel(
      data = label_data,
      aes(
        x = FC,
        y = -log10(P),
        label = Symbol
      ),
      size = 3.5,
      fontface = "bold",
      family = "Times",
      box.padding = 0.5,
      point.padding = 0.3,
      max.overlaps = 100,
      min.segment.length = 0,
      segment.color = "grey40",
      show.legend = FALSE
    ) +
    scale_x_continuous(
      limits = c(-x.limit, x.limit)
    ) +
    scale_y_continuous(
      limits = c(0, y.limit),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      x = "log2(Fold Change)",
      y = paste0("-log10(", p, ")"),
      color = "Regulation",
      title = "DFU vs Control"
    ) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      legend.position = "top",
      legend.background = element_rect(
        color = "#808080",
        fill = "white"
      ),
      axis.text = element_text(
        size = 12,
        color = "black"
      ),
      axis.title = element_text(size = 14),
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      )
    )
  
  print(p1)
  
  return(p1)
}

## 绘制火山图
volcano_plot <- Volcanol(
  data = DEG,
  symbol = "Gene",
  p = "adj.P.Val",
  logFC = "logFC",
  cut_P = P_cutoff,
  cut_FC = logFC_cutoff,
  top = 20
)

ggsave(
  "11.volcano_plot.pdf",
  plot = volcano_plot,
  width = 8,
  height = 6
)

ggsave(
  "11.volcano_plot.png",
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)

## 18. 热图
if (nrow(sig_diff) > 0) {
  
  ## 分别选取上调和下调基因
  top_up <- sig_diff %>%
    filter(change == "UP") %>%
    arrange(adj.P.Val, desc(logFC)) %>%
    slice_head(n = 10)
  
  top_down <- sig_diff %>%
    filter(change == "DOWN") %>%
    arrange(adj.P.Val, logFC) %>%
    slice_head(n = 10)
  
  top_genes <- unique(
    c(top_up$Gene, top_down$Gene)
  )
  
  ## 提取 ComBat 校正后的表达矩阵
  heat <- expr_combat[
    top_genes,
    ,
    drop = FALSE
  ]
  
  ## 按基因进行 Z-score 标准化
  mat <- t(scale(t(heat)))
  
  ## 删除无法标准化的基因
  mat <- mat[
    apply(mat, 1, function(x) all(is.finite(x))),
    ,
    drop = FALSE
  ]
  
  ## 截断 Z-score
  mat[mat < -2] <- -2
  mat[mat > 2] <- 2
  
  ## 设置分组注释
  annotation_col <- HeatmapAnnotation(
    Group = group_merge$group,
    col = list(
      Group = c(
        "Control" = "#104680",
        "DFU" = "#B72230"
      )
    ),
    annotation_name_side = "left"
  )
  
  ## 设置表达量颜色
  heat_col <- colorRampPalette(
    c("#104680", "white", "#a80305")
  )(100)
  
  ## 绘制密度热图与表达热图
  ht <- densityHeatmap(
    mat,
    title = "Distribution as heatmap",
    ylab = " ",
    height = unit(5, "cm")
  ) %v%
    annotation_col %v%
    Heatmap(
      mat,
      name = "Expression",
      col = heat_col,
      top_annotation = annotation_col,
      row_names_gp = gpar(fontsize = 9),
      show_column_names = FALSE,
      show_row_names = TRUE,
      cluster_rows = TRUE,
      cluster_columns = TRUE,
      column_title = "DFU vs Control",
      height = unit(6, "cm")
    )
  
  pdf(
    "12.heatmap.pdf",
    width = 8,
    height = 8
  )
  
  draw(ht)
  dev.off()
  
  png(
    "12.heatmap.png",
    width = 8,
    height = 8,
    units = "in",
    res = 600
  )
  
  draw(ht)
  dev.off()
  
  write.csv(
    mat,
    file = "13_heatmap_expression_zscore.csv"
  )
  
} else {
  
  cat("\n没有满足 FDR 和 logFC 筛选条件的显著差异基因，跳过热图绘制。\n")
}

## 19. 保存最终分析数据
write.csv(
  expr_combat,
  file = "14_final_ComBat_expression_matrix.csv"
)

write.csv(
  group_merge,
  file = "15_final_group_info.csv",
  row.names = FALSE
)

save(
  expr_merge,
  expr_combat,
  group_merge,
  DEG,
  sig_diff,
  deg_nominal,
  deg_target,
  deg_summary,
  volcano_plot,
  file = "DEG.Rdata"
)

## 20. 输出汇总信息
cat("\n================ 分析完成 ================\n")

cat("Control 样本数：",
    sum(group_merge$group == "Control"), "\n")

cat("DFU 样本数：",
    sum(group_merge$group == "DFU"), "\n")

cat("共同基因数：",
    length(common_genes), "\n")
# 共同基因数： 15635 
cat("上调基因数：",
    sum(DEG$change == "UP"), "\n")
# 上调基因数： 2616 
cat("下调基因数：",
    sum(DEG$change == "DOWN"), "\n")
# 下调基因数： 3951 
cat("非显著基因数：",
    sum(DEG$change == "NOT"), "\n")

cat("显著差异基因总数：",
    nrow(sig_diff), "\n")
# 显著差异基因总数： 6567 
cat("结果保存位置：", output, "\n")
