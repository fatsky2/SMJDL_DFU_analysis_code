rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/guoyichu_OD/01_project149"
output <- file.path(ORIGINAL_DIR, "14_Differential_cells")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
options(future.globals.maxSize = 10 * 1024^3)
library(Seurat)
library(tidyverse)
library(ggplot2)
library(harmony)
library(clustree)
library(tidyverse)
library(patchwork)
mycol22 <- c("#b0d45d","#356d67","#42465c","#5066a1",
             "#76afda","#ffc556",
             "#f06152","#eb998b","#a14462","#cca69c",
             "#9e6c69","#7d4444","#562e3c","#a14462","#eb998b",
             "#fddbc8","#356d67","#4c9568",
             "#7fb961","#b0d45d","#ffe788",
             "#f06152","#7d4444","#9e6c69","#cca69c",
             "#5066a1","#76afda",
             "#e8743c","#2873B3","#2EBEBE","#b20000","#74B346","#167153","#7D4444","#A14462","#8264CC",
             "#BD6263","#8EA325","#A9D179","#84CAC0","#F5AE6B","#BCB8D3","#4387B5",
             "#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2", "#F39B7FB2",
             "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
             "#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
             "#D55E00", "#CC79A7",
             "#004529","#088247","#7CC767",
             "#223D6C","#5D90BA","#9ecae1",
             "#8c510a","#bf812d","#D8D155",
             "#b30000","#d73027","#fc9272",
             "#7A142C","#E0367A","#df65b0",
             "#4a1486","#6a51a3","#9e9ac8",
             "#252525","#737373","#bdbdbd")
mycol22 <- unique(mycol22)
save_plots <- function(
    filename,      # 基础文件名（不含扩展名）
    plot,          # 要保存的图形对象（如vp）
    path = ".",    # 保存路径，默认当前目录
    width = 7.2,   # 宽度（英寸）
    height = 4.8,  # 高度（英寸）
    dpi = 600,     # PNG分辨率
    formats = c("pdf", "png")  # 支持保存的格式
) {
  # 创建目录（如果不存在）
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
  }
  
  # 遍历所有需要保存的格式
  for (fmt in formats) {
    full_path <- file.path(path, paste0(filename, ".", fmt))
    
    switch(fmt,
           "pdf" = ggsave(full_path, plot, width = width, height = height),
           "png" = ggsave(full_path, plot, width = width, height = height, dpi = dpi,bg = "white"),
           warning(paste("Unsupported format:", fmt))  # 处理不支持的格式
    )
  }
}

library(Seurat)
library(tidyverse)
library(ggpubr)

merged <- readRDS("../13_scRNAseq_Annotation/GSE165816_celltype.rds")
# 载入Seurat对象，假设对象名为merged
# 确保metadata中包含'sample'、'group'和'celltype'列

# 提取metadata数据
meta_data <- merged@meta.data

# 步骤1：计算每个样本中各细胞类型的比例
sample_prop <- meta_data %>%
  # 第一步：获取样本分组信息（每个样本只属于一个分组）
  distinct(sample, group) %>% 
  # 第二步：计算各样本的细胞类型比例
  left_join(
    meta_data %>%
      group_by(sample, celltype) %>%
      summarise(n_celltype = n(), .groups = 'drop'),
    by = "sample"
  ) %>%
  # 第三步：计算比例（基于样本总细胞数）
  group_by(sample) %>%
  mutate(
    total_cells = sum(n_celltype),
    prop = n_celltype / total_cells
  ) %>%
  # 第四步：填充本样本缺失的celltype（比例设为0）
  complete(celltype, fill = list(n_celltype = 0, prop = 0)) %>% 
  # 第五步：去除跨分组产生的NA（关键步骤！）
  filter(!is.na(group)) %>% 
  ungroup()

# 步骤2：对每个细胞类型进行秩和检验
results <- sample_prop %>%
  nest(data = -celltype) %>% 
  mutate(
    test = map(data, ~ {
      if (n_distinct(.x$group) < 2) return(NA)  # 检查是否有两组数据
      wilcox.test(prop ~ group, data = .x) %>% 
        broom::tidy()
    })
  ) %>% 
  unnest(test) %>% 
  select(celltype, p.value) %>% 
  mutate(
    p.adj = p.adjust(p.value, method = "BH"),
    significant = ifelse(p.value < 0.05, "*", "")
  )

# 步骤3：准备正确的绘图数据（基于细胞类型内部分组比例）
plot_data <- meta_data %>%
  # 统计每个细胞类型中各组的总细胞数
  group_by(celltype, group) %>%
  summarise(n = n(), .groups = 'drop') %>%
  # 计算各组的内部比例
  group_by(celltype) %>%
  mutate(
    total_cells = sum(n),
    prop = n / total_cells
  ) %>%
  ungroup()

# 合并显著性标记
plot_data <- plot_data %>%
  left_join(results %>% select(celltype, significant), by = "celltype")

# 按总细胞数排序（可选）
celltype_order <- plot_data %>%
  group_by(celltype) %>%
  summarise(total = sum(n)) %>%
  arrange(desc(total)) %>%
  pull(celltype)


p1 <- ggplot(
  plot_data %>% mutate(celltype = factor(celltype, levels = celltype_order)),
  aes(x = celltype, y = prop, fill = group)
) +
  geom_col(width = 0.7) +
  # 修正后的显著性标记层
  geom_text(
    data = plot_data %>% 
      filter(significant == "*") %>% 
      distinct(celltype, significant),
    aes(x = celltype, y = 1.05, label = significant),  # 显式指定x坐标
    inherit.aes = FALSE,  # 关键修复：不继承fill映射
    size = 8,
    vjust = 0.5,
    color = "red"
  ) +
  scale_y_continuous(
    labels = scales::percent_format(),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_manual(values = c("Control" = "#4c7780", "DFU" = "#e4a031")) +
  labs(
    x = "Cell Type",
    y = "Proportion Within Cell Type",
    fill = "Group",
    caption = "* Significant difference (Pvalue < 0.05)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
    legend.position = "top",
    panel.grid.major.y = element_line(color = "grey90")
  )
p1
save_plots("01.bar_diff_cell", p1, 
           #path = "results/plots", 
           width = 8.3, 
           height = 6)

Idents(merged) <- "celltype"
merged$orig.ident <- merged$celltype
markers <- FindAllMarkers(merged,
                          only.pos = F,    
                          min.pct = 0.25,     
                          logfc.threshold = 1) 
library(dplyr)
top2 <- markers %>%
  group_by(cluster) %>%
  top_n(n = 2, wt = avg_log2FC)
merged$celltype <- factor(merged$celltype, 
                          levels = c("SMCs", "Fibro", "VasEndo", "T-lympho", 
                                              "DiffKera", "BasalKera", "NK/NKT", "M1-Macro",
                                              "M2-Macro", "Melano", "Schwann", "Sweat/Seba",
                                              "LymphEndo", "B-lympho", "Mast"))
top2_sorted <- markers %>%
  arrange(factor(cluster, levels = levels(merged$celltype))) %>%  # 与celltype因子顺序一致
  group_by(cluster) %>%
  top_n(2, avg_log2FC) %>%
  distinct(gene) %>%  # 去重
  pull(gene)
h1<-DoHeatmap(merged,
          features = top2_sorted,
          angle = 90,
          group.by = "celltype",    # 按celltype分组
          size = 3) +               # 调整标注大小
  theme(axis.text.y = element_text(size = 8)) # 缩小基因名字体
save_plots("02.heatmap_celltype", h1, 
           #path = "", 
           width = 10, 
           height = 8)


# Idents(merged) <- "celltype"
# 
# # 获取所有细胞类型
# celltypes <- unique(merged$celltype)
# markers_list <- list()
# 
# # 遍历每个细胞类型进行差异分析
# for (ct in celltypes) {
#   # 提取当前细胞类型的子集
#   subset_ct <- subset(merged, idents = ct)
#   
#   # 设置分组变量为样本类型（假设"orig.ident"列存储分组信息）
#   Idents(subset_ct) <- "group"
#   
#   # 执行差异分析：DFU vs Control
#   de_genes <- FindMarkers(
#     object = subset_ct,
#     ident.1 = "DFU",       # 实验组
#     ident.2 = "Control",   # 对照组
#     only.pos = FALSE,      # 包含上下调基因
#     min.pct = 0.25,        # 基因在至少25%的细胞中表达
#     logfc.threshold = 1    # 对数倍变化阈值
#   )
#   
#   # 添加细胞类型信息
#   if (nrow(de_genes) > 0) {
#     de_genes$cluster <- ct
#     de_genes$gene <- rownames(de_genes)
#     markers_list[[ct]] <- de_genes
#   }
# }
# 
# # 合并所有结果
# markers <- do.call(rbind, markers_list)
# 
# rownames(markers) <- NULL
# 
# # 按细胞类型排序并选择top2差异基因
# top2 <- markers %>%
#   group_by(cluster) %>%
#   top_n(n = 2, wt = avg_log2FC) %>%  # 选择平均logFC最大的两个基因
#   arrange(factor(cluster, levels = levels(merged$celltype)))  # 保持原始细胞类型顺序
# 
# # 生成基因排序列表
# top2_sorted <- top2 %>% 
#   arrange(factor(cluster, levels = levels(merged$celltype))) %>%
#   distinct(gene, .keep_all = TRUE) %>%  # 去除重复基因（可选）
#   pull(gene)
# 
# # 绘制热图（显示细胞类型分组）
# h1 <- DoHeatmap(
#   object = merged,
#   features = top2_sorted,
#   group.by = "celltype",    # 按细胞类型分组
#   angle = 90,               # 调整标签角度
#   size = 3                  # 调整标注大小
# ) + 
#   theme(axis.text.y = element_text(size = 8))  # 缩小基因名字体
# 
# save_plots("02.heatmap_celltype1", h1, 
#            #path = "", 
#            width = 10, 
#            height = 8)










library(clusterProfiler)
library(org.Hs.eg.db)
filtered_markers <- markers %>%
  filter(p_val_adj < 0.05 & 
           avg_log2FC > 1)

celltypes <- levels(merged$celltype)  # 使用因子顺序确保循环与热图排序一致

# 创建目录存储结果
if (!dir.exists("03.GO_results")) dir.create("03.GO_results")

for (ct in celltypes) {
  # 过滤当前细胞类型的差异基因
  ct_genes <- filtered_markers %>%
    filter(cluster == ct) %>%
    pull(gene)
  
  if (length(ct_genes) == 0) {
    message("跳过 ", ct, "：无符合标准的基因")
    next
  }
  
  # 基因ID转换
  entrez_ids <- tryCatch(
    {
      bitr(ct_genes, 
           fromType = "SYMBOL", 
           toType = "ENTREZID", 
           OrgDb = org.Hs.eg.db)
    },
    error = function(e) {
      message(ct, "基因转换失败：", e$message)
      return(NULL)
    }
  )
  
  if (is.null(entrez_ids) || nrow(entrez_ids) == 0) {
    message(ct, "：无有效ENTREZID转换")
    next
  }
  
  # GO富集分析
  go_res <- tryCatch(
    {
      enrichGO(gene = entrez_ids$ENTREZID,
               OrgDb = org.Hs.eg.db,
               keyType = "ENTREZID",
               ont = "BP",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,  # 放宽阈值便于观察结果
               qvalueCutoff = 0.05)
    },
    error = function(e) {
      message(ct, "富集分析失败：", e$message)
      return(NULL)
    }
  )
  
  if (is.null(go_res) || nrow(go_res) == 0) {
    message(ct, "：无显著富集通路")
    next
  }
  
  # 可视化
  plot_title <- paste("GO Enrichment for", ct)
  p <- dotplot(go_res, showCategory = 15, font.size = 10) + 
    ggtitle(plot_title) +
    theme(plot.title = element_text(hjust = 0.5))
  
  # 保存结果
  file_prefix <- paste0("03.GO_results/", gsub("/", "_", ct))  # 处理特殊字符
  ggsave(paste0(file_prefix, "_dotplot.pdf"), p, width = 10, height = 7)
  ggsave(paste0(file_prefix, "_dotplot.png"), p, width = 10, height = 7,dpi = 600)
  write.csv(go_res@result, paste0(file_prefix, "_terms.csv"), row.names = FALSE)
}








