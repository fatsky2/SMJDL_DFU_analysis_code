rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/guoyichu_OD/01_project149"
output <- file.path(ORIGINAL_DIR, "13_scRNAseq_Annotation")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
options(future.globals.maxSize = 10 * 1024^3)
library(Seurat)
library(dplyr)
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
merged <- readRDS("../12_scqc/GSE165816_qc.rds")

merged <- FindVariableFeatures(merged, 
                               selection.method = "vst", 
                               nfeatures = 3000)
merged <- ScaleData(merged)
merged <- RunPCA(merged, 
                 npcs = 50, 
                 verbose = FALSE)
# 使用JackStraw分析PC显著性
merged <- JackStraw(merged, num.replicate = 100, dims = 50)  # 计算所有50个PC的p值
merged <- ScoreJackStraw(merged, dims = 1:50)

# 绘制JackStraw图（P值分布）
p1 <- JackStrawPlot(merged, dims = 1:50)
p1
save_plots("01.JackStrawPlot", p1, 
           #path = "results/plots", 
           width = 12, 
           height = 6)
merged <- RunHarmony(merged, group.by.vars = "sample", 
                     theta = 2, max.iter.harmony = 50)
ElbowPlot(merged, ndims = 30,reduction = "pca")
e1 <- ElbowPlot(merged, ndims = 50,reduction = "harmony")
e1
save_plots("01.ElbowPlot", e1, 
           #path = "results/plots", 
           width = 9.5, 
           height = 6.2)
merged <- FindNeighbors(merged, 
                        reduction = "harmony",
                        dims = 1:30)

merged <- FindClusters(merged, resolution = 0.9)

merged <- RunUMAP(merged, 
                  reduction = "harmony",  # 关键参数
                  dims = 1:30,
                  reduction.name = "umap_harmony")
p3<-DimPlot(merged, 
            reduction = "umap_harmony",  
            group.by = "seurat_clusters",  
            label = TRUE,                  
            repel = TRUE,
            cols = mycol22,
            pt.size = 0.5)+ 
  ggtitle("")                
p3
save_plots("02.umap_clusters", p3, 
           #path = "results/plots", 
           width = 7.8, 
           height = 6.5)
# cell_markers <- list(
#   `SMCs` = c("TAGLN", "ACTA2"),
#   `Fibro` = c("DCN", "CFD"),
#   `VasEndo` = c("ACKR1"),
#   `T-lympho` = c("CD3D"),
#   `CD14-Mono` = c("CD14","S100A9"),
#   `DiffKera` = c("KRT1", "KRT10"),
#   `BasalKera` = c("KRT5", "KRT14"),
#   `NK` = c("CCL5","GZMB"),
#   `NKT` = c("CD3D", "CCL5"),
#   `CD16-Mono` = c("FCGR3A","FCGR3B"),
#   `M1-Macro` = c("IL1B"),
#   `M2-Macro` = c("CD163"),
#   `Melano/Schwann` = c("MLANA","CDH19"),
#   `Sweat/Seba` = c("DCD"),
#   `LymphEndo` = c("CCL21"),
#   `Erythro` = c("HBB"),
#   `DCs` = c("GZMB", "IRF8"),
#   `B-lympho` = c("CD79A","MS4A1"),
#   `Plasma` = c("MZB1"),
#   `Mast` = c("TPSAB1")
# )
cell_markers <- list(
  `SMCs` = c("TAGLN", "ACTA2"),
  `Fibro` = c("DCN", "CFD"),
  `VasEndo` = c("ACKR1"),
  `T-lympho` = c("CD3D","CD8A"),
  `DiffKera` = c("KRT1", "KRT10"),
  `BasalKera` = c("KRT5", "KRT14"),
  `NK` = c("CCL5","GZMB"),
  `NKT` = c("CD3D", "CCL5"),
  `M1-Macro` = c("IL1B"),
  `M2-Macro` = c("CD163"),
  `Melano` = c("MLANA"),
  `Schwann` = c("CDH19"),
  `Sweat/Seba` = c("DCD"),
  `LymphEndo` = c("CCL21"),
  `B-lympho` = c("CD79A","MS4A1"),
  `Mast` = c("TPSAB1")
)
FeaturePlot(merged, features = c("KRT1", "KRT5", "S100A8", "S100A9","KDR","ESR2"),reduction = "umap_harmony")

# 自动生成 genes_to_check 和 gene_cell_type（无需手动修改）
genes_to_check <- unlist(cell_markers, use.names = FALSE)
gene_cell_type <- stack(cell_markers) %>% 
  dplyr::rename(gene = values, cell_type = ind)

# 生成原始点图数据
dot_plot <- DotPlot(merged, features = unique(genes_to_check), 
                    group.by = 'seurat_clusters', assay = 'RNA')$data

# 合并细胞类型注释
dot_data <- dot_plot %>%
  left_join(gene_cell_type, by = c("features.plot" = "gene")) %>%
  arrange(cell_type)  # 按细胞类型排序


# 绘制点图（带分面注释）
p7 <- ggplot(dot_data, aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
  scale_color_gradient2(low = "blue", mid = "white", high = "red") +
  scale_size(range = c(0, 6)) +
  theme_classic() +
  labs(x = "Cluster", y = "Gene", color = "Avg Exp", size = "Pct Exp") +
  theme(
    axis.text.x = element_text(),
    strip.background = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 1, fill = NA),
    strip.text.y.right = element_text(angle = 360, hjust = 0.5, vjust = 0.5, face = "bold"),
  ) +
  facet_grid(cell_type ~ ., scales = "free_y", space = "free_y")  # 分面作为注释

# 输出图形
print(p7)

save_plots(filename="03.dot_marker",
           plot = p7,
           width = 8.28,   # 宽度（英寸）
           height = 8.17,
           path = "plot")


merged@meta.data <- merged@meta.data %>%
  mutate(
    celltype = case_when(
      seurat_clusters %in% c("0","4","6","13") ~ "SMCs",
      seurat_clusters %in% c("1","2","10","12","14","29") ~ "Fibro",
      seurat_clusters %in% c("5","18","19") ~ "VasEndo",
      seurat_clusters %in% c("7") ~ "T-lympho",
      seurat_clusters %in% c("3","26","30") ~ "DiffKera",
      seurat_clusters %in% c("8","15","17","21") ~ "BasalKera",
      seurat_clusters %in% c("16") ~ "NK/NKT",
      seurat_clusters %in% c("9") ~ "M1-Macro",
      seurat_clusters %in% c("11") ~ "M2-Macro",
      seurat_clusters %in% c("27") ~ "Melano",
      seurat_clusters %in% c("24","28") ~ "Schwann",
      seurat_clusters %in% c("23") ~ "Sweat/Seba",
      seurat_clusters %in% c("25") ~ "LymphEndo",
      seurat_clusters %in% c("20") ~ "B-lympho",
      seurat_clusters %in% c("22") ~ "Mast"
    )
  )

p4<-DimPlot(merged, 
            reduction = "umap_harmony",  
            group.by = "celltype",  
            label = TRUE,                  
            repel = TRUE,
            cols = mycol22,
            pt.size = 0.5)+ 
  ggtitle("")                
p4
save_plots(filename="04.umap_cell",
           plot = p4,
           width = 8.2,   # 宽度（英寸）
           height = 6.8)
saveRDS(merged,"GSE165816_celltype.rds")

merged<-readRDS("GSE165816_celltype.rds")
