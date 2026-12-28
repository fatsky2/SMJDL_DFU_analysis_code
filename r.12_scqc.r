rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/guoyichu_OD/01_project149"
output <- file.path(ORIGINAL_DIR, "12_scqc")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
setwd("./GSE165816_RAW/")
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
files <- list.files(pattern = "\\.csv\\.gz$", full.names = TRUE)

seurat_objects <- lapply(files, function(file) {
  # 从文件名提取第一个下划线前的字符
  filename <- basename(file)              # 移除路径保留纯文件名
  sample <- strsplit(filename, "_")[[1]][1] # 按第一个下划线分割取首段
  
  # 若文件名不含下划线则直接去除扩展名（备用方案）
  if (is.na(sample)) {
    sample <- tools::file_path_sans_ext(filename)
  }
  
  # 读取数据并创建对象
  mat <- read.csv(gzfile(file), check.names = FALSE) %>% as.matrix()
  
  CreateSeuratObject(
    counts = mat,
    project = sample,       # 用提取的字符作为project名
    min.cells = 1,
    min.features = 1
  ) %>% 
    AddMetaData(metadata = sample, col.name = "sample") # 添加分组信息
})
samples <- sapply(seurat_objects, function(obj) unique(obj$sample))

# 合并所有Seurat对象
merged <- merge(
  x = seurat_objects[[1]],           # 第一个对象作为基准
  y = seurat_objects[-1],            # 剩余所有对象
  add.cell.ids = samples,            # 为每个样本的细胞添加前缀
  project = "merged"         # 合并后的项目名称（可选）
)
setwd("../")
metadata <- read.csv("metadata.csv")
merged_meta <- merged@meta.data %>%
  left_join(metadata, by = "sample")
rownames(merged_meta) <- rownames(merged@meta.data)
merged@meta.data <- merged_meta
table(merged$group)
merged$tissue <- "foot"
saveRDS(merged,"GSE165816_org.rds")
merged <- readRDS("GSE165816_org.rds")
dim(merged)
merged[["percent.MT"]] <- PercentageFeatureSet(
  merged, 
  pattern = "^MT-"  
)
merged <- merged %>% 
  NormalizeData(
    normalization.method = "LogNormalize",
    margin = 1,           # 按基因标准化 (默认)
    verbose = FALSE
  )
vp <- VlnPlot(merged, 
              features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), 
              ncol = 3, group.by = "sample")
vp
save_plots("01.VlnPlot", vp, 
           #path = "results/plots", 
           width = 12, 
           height = 5.3)
#数据矩阵是质控之后的，不需要再次质控
#merged <- subset(merged,subset = nFeature_RNA < 5000 & nCount_RNA < 30000 & percent.MT < 15)
# 第二步：基因过滤（过滤在<3个细胞中表达的基因）
merged <- JoinLayers(merged,assay = "RNA")

Layers(merged)

vp <- VlnPlot(merged,
              features = c("nFeature_RNA", "nCount_RNA", "percent.MT"),
              ncol = 3, group.by = "sample")
vp
save_plots("02.VlnPlot_qc", vp,
           #path = "results/plots",
           width = 14,
           height = 5.3)

saveRDS(merged,"GSE165816_qc.rds")
merged <- readRDS("GSE165816_qc.rds")

