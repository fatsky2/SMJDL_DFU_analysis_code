# =============================================================================
# 11_ssGSEA.R
# GSVA 1.48.2 兼容版本
# =============================================================================

rm(list = ls())
gc()

# =============================================================================
# 1. 设置路径
# =============================================================================

ORIGINAL_DIR <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4"

output <- file.path(ORIGINAL_DIR, "11_ssGSEA")

if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}

setwd(output)

# =============================================================================
# 2. 加载 R 包
# =============================================================================

library(RColorBrewer)
library(tidyr)
library(aplot)
library(dplyr)
library(e1071)
library(tidyverse)
library(reshape2)
library(psych)
library(corrplot)
library(cowplot)
library(ggcorrplot)
library(GSEABase)
library(GSVA)
library(pheatmap)
library(ggpubr)
library(rstatix)

# =============================================================================
# 3. 读取表达矩阵和分组信息
# =============================================================================

data <- read.csv(
  "../01_GSE80178_GSE68183_merge_DEG/03_expression_after_ComBat.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

# 统一样本名称
colnames(data) <- gsub("\\.", "-", colnames(data))

# 保存原始表达矩阵
ssGSEA_data <- data

# 读取分组信息
group <- read.csv(
  "../01_GSE80178_GSE68183_merge_DEG/02_merged_group_info.csv",
  header = TRUE,
  stringsAsFactors = FALSE
)

# 按照分组排序
group <- group[order(group$group), ]

# 检查样本是否存在
if (!all(group$sample %in% colnames(data))) {
  missing_samples <- setdiff(group$sample, colnames(data))
  stop(
    "以下样本在表达矩阵中不存在：",
    paste(missing_samples, collapse = ", ")
  )
}

# 按照分组表中的样本顺序提取表达矩阵
ssGSEA_data <- data[, group$sample, drop = FALSE]

# 检查样本顺序
stopifnot(identical(colnames(ssGSEA_data), group$sample))

cat("表达矩阵维度：", dim(ssGSEA_data), "\n")
cat("样本分组情况：\n")
print(table(group$group))

# =============================================================================
# 4. 读取 GMT 文件
# =============================================================================

gmtFile <- "/data/nas1/zhangyudi/pipeline/GSVA/mmc3.gmt"

geneSet <- getGmt(
  gmtFile,
  geneIdType = SymbolIdentifier()
)

# 将 GeneSetCollection 转换为 list
geneSet_list <- GSEABase::geneIds(geneSet)

# 检查基因集
cat("基因集数量：", length(geneSet_list), "\n")

# 检查基因集与表达矩阵的交集
geneSet_list <- lapply(geneSet_list, function(x) {
  intersect(x, rownames(ssGSEA_data))
})

# 去除没有匹配基因的基因集
geneSet_list <- geneSet_list[
  lengths(geneSet_list) > 0
]

cat("匹配到表达矩阵的基因集数量：",
    length(geneSet_list), "\n")

# =============================================================================
# 5. ssGSEA 分析
# 适用于 GSVA 1.48.2
# =============================================================================

# 转换为数值矩阵
ssGSEA_data <- as.matrix(ssGSEA_data)
storage.mode(ssGSEA_data) <- "numeric"

# 检查表达矩阵
stopifnot(
  !is.null(rownames(ssGSEA_data)),
  !is.null(colnames(ssGSEA_data)),
  identical(colnames(ssGSEA_data), group$sample)
)

# 使用 GSVA 旧版接口运行 ssGSEA
ssgseaScore <- GSVA::gsva(
  expr = ssGSEA_data,
  gset.idx.list = geneSet_list,
  method = "ssgsea",
  ssgsea.norm = TRUE,
  min.sz = 1,
  max.sz = Inf,
  parallel.sz = 1
)

# 查看 ssGSEA 得分范围
print(range(ssgseaScore, na.rm = TRUE))

# 转换为样本 × 基因集
ssgseaOut <- as.data.frame(t(ssgseaScore))

# 保存 ssGSEA 结果
ssgsea_result1 <- ssgseaOut

write.csv(
  ssgsea_result1,
  "01.ssGSEA_result.csv",
  row.names = TRUE,
  quote = FALSE
)

# =============================================================================
# 6. 整理 ssGSEA 结果
# =============================================================================

# 检查样本顺序
stopifnot(
  identical(rownames(ssgsea_result1), group$sample)
)

# 添加分组信息
ssgsea_result1 <- data.frame(
  group = group$group,
  ssgsea_result1,
  check.names = FALSE
)

re1 <- ssgsea_result1

colnames(re1)[1] <- "Type"

# 提取 ssGSEA 得分矩阵
re2 <- re1[, -1, drop = FALSE]

# 设置绘图颜色
mypalette <- colorRampPalette(
  brewer.pal(8, "Set1")
)

# =============================================================================
# 7. 整理长格式数据
# =============================================================================

box <- re1 %>%
  tibble::rownames_to_column("Sample") %>%
  tidyr::pivot_longer(
    cols = -c(Sample, Type),
    names_to = "Cell_type",
    values_to = "Proportion"
  )

box$Cell_type <- gsub("\\.", " ", box$Cell_type)

# =============================================================================
# 8. 分组样本数量
# =============================================================================

cat("各组样本数量：\n")
print(table(group$group))

# =============================================================================
# 9. 热图
# =============================================================================

# 动态生成样本注释
annotation_col <- data.frame(
  group = factor(group$group)
)

rownames(annotation_col) <- group$sample

# 基因集名称中的点替换为空格
colnames(re2) <- gsub("\\.", " ", colnames(re2))

# 输出 PDF
pdf(
  "02.heatmap_ImmuneGeme.pdf",
  height = 9,
  width = 12
)

pheatmap(
  t(re2),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  show_colnames = FALSE,
  name = " "
)

dev.off()

# 输出 PNG
png(
  "02.heatmap_ImmuneGeme.png",
  width = 12,
  height = 9,
  units = "in",
  res = 600
)

pheatmap(
  t(re2),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  show_colnames = FALSE,
  name = " "
)

dev.off()

# =============================================================================
# 10. 定义绘图主题
# =============================================================================

theme_zg2 <- function(..., bg = "white") {
  
  require(grid)
  
  theme_classic(...) +
    theme(
      rect = element_rect(fill = bg),
      plot.margin = unit(rep(0.5, 4), "lines"),
      panel.background = element_rect(
        fill = "transparent",
        color = "black"
      ),
      panel.border = element_rect(
        fill = "transparent",
        color = "transparent"
      ),
      panel.grid = element_blank(),
      axis.line = element_line(colour = "black"),
      
      axis.title.y = element_text(
        face = "bold",
        size = 14
      ),
      axis.title.x = element_text(
        face = "bold",
        size = 14
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 12
      ),
      axis.text.x = element_text(
        face = "bold",
        size = 10,
        vjust = 1,
        hjust = 1,
        angle = 45
      ),
      axis.ticks = element_line(color = "black"),
      
      legend.title = element_blank(),
      legend.position = c(0.9, 0.85),
      legend.direction = "horizontal",
      legend.text = element_text(
        face = "bold",
        size = 12
      )
    )
}

# =============================================================================
# 11. ssGSEA 得分箱线图
# =============================================================================

box$Type <- factor(
  box$Type,
  levels = unique(group$group)
)

e1 <- ggplot(
  box,
  aes(x = Cell_type, y = Proportion)
) +
  geom_boxplot(
    aes(fill = Type),
    width = 0.6
  ) +
  labs(
    x = "Cell Type",
    y = "Estimated Proportion"
  ) +
  scale_fill_manual(
    values = c(
      "Control" = "#1874CD",
      "DFU" = "#982b2b"
    )
  ) +
  theme_zg2() +
  stat_compare_means(
    aes(group = Type),
    label = "p.signif",
    method = "wilcox.test"
  )

print(e1)

# 保存图片
ggsave(
  "03.box_ImmuneGeme_ssGSEA.pdf",
  plot = e1,
  width = 15,
  height = 6
)

ggsave(
  "03.box_ImmuneGeme_ssGSEA.png",
  plot = e1,
  width = 15,
  height = 6,
  dpi = 600
)

# =============================================================================
# 12. ssGSEA 分组差异分析
# =============================================================================

stat.test <- box %>%
  group_by(Cell_type) %>%
  wilcox_test(Proportion ~ Type) %>%
  adjust_pvalue(method = "BH")

write_csv(
  stat.test,
  "04.ImmuneGeme_ssGSEA.csv"
)

# =============================================================================
# 13. 差异基因集之间的相关性分析
# =============================================================================

DEcells_spearman <- ssgsea_result1[, -1, drop = FALSE]

colnames(DEcells_spearman) <- gsub(
  "\\.",
  " ",
  colnames(DEcells_spearman)
)

# 筛选 BH 校正后显著的基因集
stat.test.filter <- subset(
  stat.test,
  p.adj < 0.05
)

sig_cells <- intersect(
  stat.test.filter$Cell_type,
  colnames(DEcells_spearman)
)

if (length(sig_cells) >= 2) {
  
  dat1 <- DEcells_spearman[, sig_cells, drop = FALSE]
  
  # Spearman 相关性分析
  r_result <- psych::corr.test(
    dat1,
    method = "spearman",
    adjust = "none"
  )
  
  # 提取相关系数
  r <- reshape2::melt(r_result$r)
  
  colnames(r) <- c("tax", "Index", "r")
  
  # 提取 P 值
  p <- reshape2::melt(r_result$p)
  
  colnames(p) <- c("tax", "Index", "P_value")
  
  # 按照 tax 和 Index 合并
  Cor <- dplyr::left_join(
    r,
    p,
    by = c("tax", "Index")
  )
  
  # 添加显著性标记
  Cor <- Cor %>%
    mutate(
      P_value_sig = case_when(
        P_value > 0.05 ~ " ",
        P_value <= 0.05 & P_value > 0.01 ~ "*",
        P_value <= 0.01 & P_value > 0.001 ~ "**",
        P_value <= 0.001 ~ "***",
        TRUE ~ NA_character_
      )
    )
  
  print(head(Cor))
  
  # 保存相关性结果
  write.csv(
    Cor,
    "05.cor_dif_immune_cell.csv",
    row.names = FALSE,
    quote = FALSE
  )
  
  # 热图标签
  Cor$label <- paste0(
    Cor$P_value_sig,
    "\n(",
    signif(Cor$r, 1),
    ")"
  )
  
  # 绘图主题
  theme_cor <- theme_bw(base_size = 15) +
    theme(
      panel.grid.major = element_blank(),
      text = element_text(face = "bold"),
      legend.key.size = unit(9, "pt"),
      panel.grid.minor = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(
        angle = 45,
        vjust = 1,
        hjust = 1
      )
    )
  
  # 相关性热图
  p_cor <- ggplot(
    Cor,
    aes(x = tax, y = Index)
  ) +
    geom_tile(
      aes(fill = r),
      color = "white",
      alpha = 0.6
    ) +
    geom_text(
      aes(label = label),
      color = "black",
      size = 5
    ) +
    ggsci::scale_fill_gsea() +
    theme(legend.position = "top") +
    theme_cor +
    xlab("") +
    ylab("")
  
  # 保存 PDF
  ggsave(
    filename = "06.dif_immune_cell_heatmap_r&p.pdf",
    plot = p_cor,
    width = 20,
    height = 20
  )
  
  # 保存 PNG
  ggsave(
    filename = "06.dif_immune_cell_heatmap_r&p.png",
    plot = p_cor,
    width = 20,
    height = 20,
    dpi = 600
  )
  
} else {
  
  warning(
    "显著差异基因集少于2个，跳过基因集间相关性分析。"
  )
  
}

# =============================================================================
# 14. KDR、ESR2 与 ssGSEA 得分的相关性分析
# =============================================================================

# 提取目标基因
target_genes <- c("KDR")

available_genes <- intersect(
  target_genes,
  rownames(data)
)

if (length(available_genes) == 0) {
  
  warning("表达矩阵中没有找到 KDR 或 ESR2，跳过基因相关性分析。")
  
} else if (!exists("DEcells_spearman")) {
  
  warning("未生成 DEcells_spearman，跳过基因相关性分析。")
  
} else if (ncol(DEcells_spearman) == 0) {
  
  warning("没有显著差异基因集，跳过基因相关性分析。")
  
} else {
  
  # 提取 KDR、ESR2 表达矩阵
  keyGs_exp <- data[
    available_genes,
    group$sample,
    drop = FALSE
  ]
  
  # 确保表达矩阵与 ssGSEA 样本顺序一致
  keyGs_exp <- keyGs_exp[
    ,
    rownames(DEcells_spearman),
    drop = FALSE
  ]
  
  # 转换为数值矩阵
  keyGs_exp <- as.matrix(keyGs_exp)
  storage.mode(keyGs_exp) <- "numeric"
  
  # 基因名称
  genelRIFt <- rownames(keyGs_exp)
  
  # 相关性分析函数
  immuscore <- function(gene) {
    
    y <- as.numeric(keyGs_exp[gene, ])
    
    immune_cells <- colnames(DEcells_spearman)
    
    result <- lapply(
      immune_cells,
      function(x) {
        
        x_data <- as.numeric(DEcells_spearman[, x])
        
        # 排除缺失值
        valid <- complete.cases(x_data, y)
        
        x_data <- x_data[valid]
        y_data <- y[valid]
        
        # 样本数不足或变量无变化时返回 NA
        if (
          length(x_data) < 3 ||
          length(unique(x_data)) < 2 ||
          length(unique(y_data)) < 2
        ) {
          
          return(
            data.frame(
              gene = gene,
              immune_cells = x,
              cor = NA_real_,
              p.value = NA_real_
            )
          )
          
        }
        
        dd <- suppressWarnings(
          cor.test(
            x_data,
            y_data,
            method = "spearman",
            exact = FALSE
          )
        )
        
        data.frame(
          gene = gene,
          immune_cells = x,
          cor = unname(dd$estimate),
          p.value = dd$p.value
        )
      }
    )
    
    do.call(rbind, result)
  }
  
  # 执行相关性分析
  KGs_DEcells_spearman_data <- do.call(
    rbind,
    lapply(genelRIFt, immuscore)
  )
  
  # 每个基因分别进行 BH 校正
  KGs_DEcells_spearman_data <- KGs_DEcells_spearman_data %>%
    group_by(gene) %>%
    mutate(
      p.adj = p.adjust(p.value, method = "BH")
    ) %>%
    ungroup()
  
  print(head(KGs_DEcells_spearman_data))
  
  write.csv(
    KGs_DEcells_spearman_data,
    "07.DEcells_correlation.csv",
    quote = FALSE,
    row.names = FALSE
  )
  
  # =============================================================================
  # 15. KDR、ESR2 相关性热图
  # =============================================================================
  
  KGs_DEcells_data <- KGs_DEcells_spearman_data
  
  KGs_DEcells_data$sig <- ifelse(
    KGs_DEcells_data$p.adj < 0.05,
    ifelse(
      KGs_DEcells_data$p.adj < 0.01,
      ifelse(
        KGs_DEcells_data$p.adj < 0.001,
        "***",
        "**"
      ),
      "*"
    ),
    " "
  )
  
  te1 <- paste0(
    KGs_DEcells_data$sig,
    "\n(",
    signif(KGs_DEcells_data$cor, 1),
    ")"
  )
  
  # PDF
  pdf(
    "08.DEcells_correlation_ssGSEA.pdf",
    width = 22,
    height = 5
  )
  
  p_gene_cor <- ggplot(
    KGs_DEcells_data,
    aes(
      x = immune_cells,
      y = gene,
      fill = cor
    )
  ) +
    geom_tile() +
    scale_fill_gradient2(
      low = "#1874CD",
      mid = "white",
      high = "#982b2b",
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1)
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = 15) +
    geom_text(
      aes(label = te1),
      color = "black",
      size = 5
    ) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = 14,
        face = "bold"
      ),
      axis.text.y = element_text(
        size = 14,
        face = "bold"
      )
    ) +
    labs(
      fill = paste0(
        "* p.adj < 0.05",
        "\n\n",
        "** p.adj < 0.01",
        "\n\n",
        "*** p.adj < 0.001",
        "\n\n",
        "Correlation"
      )
    )
  
  print(p_gene_cor)
  
  dev.off()
  
  # PNG
  png(
    "08.DEcells_correlation_ssGSEA.png",
    width = 22,
    height = 5,
    units = "in",
    res = 600
  )
  
  print(p_gene_cor)
  
  dev.off()
  
}

# =============================================================================
# 16. 分析结束
# =============================================================================

cat("\n========================================\n")
cat("ssGSEA 分析完成！\n")
cat("输出目录：", output, "\n")
cat("========================================\n")