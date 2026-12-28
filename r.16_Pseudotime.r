rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/guoyichu_OD/01_project149"
output <- file.path(ORIGINAL_DIR, "16_Pseudotime")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
merged <- readRDS("../13_scRNAseq_Annotation/GSE165816_celltype.rds")
library(Seurat)
library(dplyr)
library(ggplot2)
library(reshape2)
library(clustree)
library(monocle)
library(ggsci)
future::plan("multisession", workers = 20) 
mycol22 <- c(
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

vasEndo <- subset(merged, subset = celltype == "VasEndo")
saveRDS(vasEndo,"vasEndo.rds")
vasEndo <- readRDS("vasEndo.rds")
vasEndo <- RunHarmony(vasEndo, group.by.vars = "sample", 
                      theta = 2, max.iter.harmony = 30)

ElbowPlot(vasEndo, ndims = 30,reduction = "harmony")

vasEndo <- FindNeighbors(vasEndo, 
                         reduction = "harmony",
                         dims = 1:20)

vasEndo <- FindClusters(vasEndo, resolution = 0.4)

vasEndo <- RunUMAP(vasEndo, 
                   reduction = "harmony",  # 关键参数
                   dims = 1:20,
                   reduction.name = "umap_harmony")
saveRDS(vasEndo,"vasEndo.rds")
p1<-DimPlot(vasEndo, 
            reduction = "umap_harmony",  
            group.by = "seurat_clusters",  
            label = TRUE,                  
            repel = TRUE,
            cols = mycol22,
            pt.size = 0.5)+ 
  ggtitle("")
p1
expression_matrix <- GetAssayData(vasEndo, assay = "RNA", layer = "counts")
pheno_data <- vasEndo@meta.data  # 包含分组信息 "group"
feature_data <- data.frame(gene_short_name = rownames(expression_matrix), row.names = rownames(expression_matrix))

# 创建 CellDataSet
pd <- new("AnnotatedDataFrame", data = pheno_data)
fd <- new("AnnotatedDataFrame", data = feature_data)
cds <- newCellDataSet(
  expression_matrix,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size()  # 适用于 UMI 数据
)
# 1. 估计 size factors 和 dispersions
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

cds <- detectGenes(cds, min_expr = 0.5)  
cds <- cds[fData(cds)$num_cells_expressed > 5, ]  
disp_table <- dispersionTable(cds)
unsup_clustering_genes <- subset(disp_table, mean_expression >= 0.05)
cds <- setOrderingFilter(cds, unsup_clustering_genes$gene_id)

plot_ordering_genes(cds) 
pdf(file.path(output,"01.plot_ordering_genes.pdf"),family = "ArialMT")
plot_ordering_genes(cds) 
dev.off()
png(file.path(output,"01.plot_ordering_genes.png"),family = "ArialMT")
plot_ordering_genes(cds) 
dev.off()
png(file.path(output,"02.plot_pc_variance_explained.png"),family = "ArialMT")
plot_pc_variance_explained(cds, return_all = F)
dev.off()
pdf(file.path(output,"02.plot_pc_variance_explaine.pdf"),family = "ArialMT")
plot_pc_variance_explained(cds, return_all = F)
dev.off()
cds=reduceDimension(cds,reduction_method = "DDRTree",max_components = 2) 
cds=orderCells(cds)
saveRDS(cds, file = "mono_monocle.rds") 

cds <- readRDS("mono_monocle.rds")
p1 = plot_cell_trajectory(cds, color_by = 'Pseudotime') 
p2 = plot_cell_trajectory(cds, color_by = 'seurat_clusters')
ps = plot_cell_trajectory(cds, color_by = 'State')
ps
cds_CTL <- cds[, pData(cds)$group == "Control"]
cds_CTL@reducedDimS <- cds@reducedDimS[, colnames(cds_CTL)]
p3<-plot_cell_trajectory(cds_CTL, color_by = "group")+scale_color_manual(values = "#40E0D0")

cds_DFU <- cds[, pData(cds)$group == "DFU"]
cds_DFU@reducedDimS <- cds@reducedDimS[, colnames(cds_DFU)]
p4<-plot_cell_trajectory(cds_DFU, color_by = "group")


p<-(p1+p2+ps)/(p3+p4)+
  theme(text = element_text(family = "ArialMT"))
p
ggsave(filename = file.path(output,"03.cell_group_trajectory.pdf"),p,width=14,height=12)
ggsave(filename = file.path(output,"03.cell_group_trajectory.png"),p,width=14,height=12)


s.genes <- c("KDR")
p1 <- plot_genes_jitter(cds[s.genes,], grouping = "seurat_clusters", color_by = "seurat_clusters")+
  theme(text = element_text(family = "ArialMT"))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
# p2 <- plot_genes_violin(cds[s.genes,], grouping = "seurat_clusters", color_by = "seurat_clusters")+
#   theme(text = element_text(family = "ArialMT"))+
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
p3 <- plot_genes_in_pseudotime(cds[s.genes,], color_by = "seurat_clusters")+
  theme(text = element_text(family = "ArialMT"))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p<- p1|p3
p
ggsave(filename = file.path(output,"04.Genes_Jitterplot.pdf"), p,width=9,height=6)
ggsave(filename = file.path(output,"04.Genes_Jitterplot.png"), p,width=9,height = 6)


# BEAM_res <- BEAM(cds[unsup_clustering_genes$gene_id,], 
#                  branch_point = 5, 
#                  progenitor_method = "duplicate",
#                  cores = 2) 
# BEAM_res <- BEAM_res[order(BEAM_res$qval),]
# saveRDS(BEAM_res,"BEAM_res.rds")
# BEAM_res <- BEAM_res[,c("gene_short_name", "pval", "qval")]
# 
# write.csv(BEAM_res, "./BEAM_res.csv", row.names = F)
# 
# library(dplyr)
# BEAM_genes <- top_n(BEAM_res, n = 10, desc(qval)) %>% pull(gene_short_name) %>% as.character()
# p <- plot_genes_branched_heatmap(cds[BEAM_genes,], branch_point = 5, 
#                                  num_clusters = 4, show_rownames = T, return_heatmap = T)
# ggsave(filename = file.path(output,"BEAM_heatmap.pdf"),p$ph_res,width=7,height=7)
# ggsave(filename = file.path(output,"BEAM_heatmap.png"),p$ph_res,width=7,height=7)

