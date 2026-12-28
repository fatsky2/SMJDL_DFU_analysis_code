rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4"
output <- file.path(ORIGINAL_DIR, "05_Enrichment")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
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
ins_genes <- read.csv("../04_Venn/02.DEGs_Herb_venn.csv")
ins_genes <- ins_genes$Gene_symbol
save_plot <- function(
    filename,      # 基础文件名（不带扩展名，如 "my_plot"）
    plot,          # 图形对象（如 ggplot 对象）
    path = ".",    # 保存路径（默认当前目录）
    formats = c("pdf", "png"),
    width = 7,     # 图片宽度（单位：英寸）
    height = 7,    # 图片高度（单位：英寸）
    dpi = 600      # PNG 分辨率（默认 300 dpi）
) {
  # 确保路径存在，若不存在则创建
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  
  
  
  # 保存为 PDF
  for (format in formats) {
    full_path <- file.path(path, paste0(filename, ".", format))
    ggsave(
      filename = full_path,
      plot = plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }
}
# 加载必要的R包
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)  # 替换为对应物种的数据库（如小鼠：org.Mm.eg.db）
library(ggplot2)


# Step 1: 基因ID转换（Symbol转Entrez ID）
gene_entrez <- bitr(ins_genes, 
                    fromType = "SYMBOL", 
                    toType = "ENTREZID", 
                    OrgDb = org.Hs.eg.db)

# Step 2: GO富集分析（分三个层面）
go_enrich <- enrichGO(
  gene          = gene_entrez$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "all",       # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05
)

go <- barplot(go_enrich, 
              split = "ONTOLOGY",  # 按本体类别分组
              showCategory = 8,    
              font.size = 10,
              label_format = Inf) + 
  facet_grid(ONTOLOGY~., scales="free")
go
save_plots(filename="01.bar_GO",
           plot = go,
           width = 11.7,  
           height = 7)
go_enrich<-setReadable(go_enrich,
                       OrgDb = org.Hs.eg.db,
                       keyType = 'ENTREZID')
write.csv(go_enrich@result, "02.GO_enrichment_results.csv")

kegg_enrich <- enrichKEGG(
  gene         = gene_entrez$ENTREZID,
  organism     = "hsa",      
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

kegg <- barplot(kegg_enrich, showCategory=15,label_format = Inf)
kegg
save_plots(filename="03.bar_KEGG",
           plot = kegg,
           width = 7.35,   # 宽度（英寸）
           height = 6)

kegg_enrich<-setReadable(kegg_enrich,
                         OrgDb = org.Hs.eg.db,
                         keyType = 'ENTREZID')
write.csv(kegg_enrich@result, "04.KEGG_enrichment_results.csv")
