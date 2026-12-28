rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/guoyichu_OD/01_project149"
output <- file.path(ORIGINAL_DIR, "18_scST")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
options(future.globals.maxSize = 10 * 1024^3) 
future::plan("multisession", workers = 40) 
library(Seurat)
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(dplyr)
library(KernSmooth)
library(RColorBrewer)
library(plotly)
library(grid)
library(ComplexHeatmap)
library(data.table)
library(ggplot2)
library(stringr)
library(igraph)
library(ggraph)
library(tidygraph)
merged <- readRDS("../13_scRNAseq_Annotation/GSE165816_celltype.rds")

Idents(merged) <- merged$celltype
vasEndo<- readRDS("../16_Pseudotime/vasEndo.rds")

count_matrix <- GetAssayData(vasEndo, assay = "RNA", layer = "counts")
colnames(count_matrix) <- colnames(vasEndo)
rownames(count_matrix) <- rownames(vasEndo)
write.csv(as.matrix(count_matrix), file = "count_matrix_vasEndo.csv")
# count_matrix_t <- Matrix::t(count_matrix)  # loom 要求行是细胞，列是基因
# count_matrix <- as.matrix(vasEndo@assays$RNA@layers$counts)



loom <- open_loom('aucell.loom')
regulons_incidMat <- get_regulons(loom, column.attr.name="Regulons")
regulons_incidMat[1:4,1:4]
regulons <- regulonsToGeneLists(regulons_incidMat)
regulonAUC <- get_regulons_AUC(loom,column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(loom)
tail(regulonAucThresholds[order(as.numeric(names(regulonAucThresholds)))])
embeddings <- get_embeddings(loom)
close_loom(loom)
rownames(regulonAUC)

sub_regulonAUC <- regulonAUC[,match(colnames(vasEndo),colnames(regulonAUC))]
dim(sub_regulonAUC)
identical(colnames(sub_regulonAUC), colnames(vasEndo))
cellClusters <- data.frame(row.names = colnames(vasEndo),
                           seurat_clusters = as.character(vasEndo$seurat_clusters))
vasEndo$celltype <- vasEndo$seurat_clusters
if ("celltype" %in% colnames(vasEndo@meta.data)) {
  if (is.factor(vasEndo$celltype)) {
    vasEndo$celltype <- droplevels(vasEndo$celltype)
    
    cat("更新后的分类分布（已删除空类型）:\n")
    print(table(vasEndo$celltype))
  } else {
    vasEndo$celltype <- droplevels(factor(vasEndo$celltype))
    warning("celltype 列已从字符型转为因子并清理空类型")
  }
} else {
  stop("vasEndo 中未找到 celltype 列")
}

vasEndo$celltype.group <- paste(vasEndo$celltype, vasEndo$group, sep = "_")
cellTypes <- data.frame(row.names = colnames(vasEndo),
                        celltype = vasEndo$celltype.group)
sub_regulonAUC[1:4,1:4]
save(sub_regulonAUC,cellTypes,cellClusters,vasEndo,
     file = 'for_rss_and_visual.Rdata')
selectedResolution <- "celltype" 
cellsPerGroup <- split(rownames(cellTypes),
                       cellTypes[,selectedResolution])
sub_regulonAUC <- sub_regulonAUC[onlyNonDuplicatedExtended(rownames(sub_regulonAUC)),]
dim(sub_regulonAUC)
regulonActivity_byGroup <- sapply(cellsPerGroup,
                                  function
                                  (cells)
                                    rowMeans(getAUC(sub_regulonAUC)[,cells]))


regulonActivity_byGroup_Scaled <- t(scale(t(regulonActivity_byGroup),
                                          center = 
                                            T, scale=T
))

dim(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled=regulonActivity_byGroup_Scaled[]
regulonActivity_byGroup_Scaled=na.omit(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled <- regulonActivity_byGroup_Scaled[complete.cases(regulonActivity_byGroup_Scaled), ]
regulonActivity_byGroup_Scaled <- regulonActivity_byGroup_Scaled[!apply(is.infinite(regulonActivity_byGroup_Scaled), 1, any), ]
regulon_avg_activity <- rowMeans(abs(regulonActivity_byGroup_Scaled))
top_regulons <- names(sort(regulon_avg_activity, decreasing = TRUE)[1:100])

pdf(file =file.path(output,'01.heatmap.pdf'),w=7,h=20)
pheatmap(regulonActivity_byGroup_Scaled[top_regulons,])
dev.off()
png(file =file.path(output,'01.heatmap.png'),w=7,h=20)
pheatmap(regulonActivity_byGroup_Scaled[top_regulons,])
dev.off()

regulon_avg_activity <- rowMeans(abs(regulonActivity_byGroup_Scaled))
top_regulons <- names(sort(regulon_avg_activity, decreasing = TRUE)[1:20])

if (exists("hubAUC") && nrow(hubAUC) > 0) {
  top_regulons <- rownames(hubAUC)
}

activity_matrix <- regulonActivity_byGroup_Scaled[top_regulons, ]

cor_matrix <- cor(t(activity_matrix), method = "pearson") 

adj_threshold <- 0.6 
adj_matrix <- ifelse(abs(cor_matrix) > adj_threshold & cor_matrix != 1, 1, 0)

network <- graph_from_adjacency_matrix(
  adj_matrix,
  mode = "undirected",
  weighted = NULL,
  diag = FALSE
)

V(network)$size <- scale(regulon_avg_activity[top_regulons]) * 5 + 8  
V(network)$label.cex <- 2 
V(network)$color <- "#4DB"  

set.seed(42) 
p <- ggraph(network, layout = "kk") + 
  geom_edge_link(alpha = 0.1, width = 0.3) +
  geom_node_point(aes(size = size), color = V(network)$color) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3) +
  theme_void() +
  labs(title = "Core TF Interaction Network")

ggsave(file.path(output, "02.TF_network.png"), plot = p, width =7, height = 7)
ggsave(file.path(output, "02.TF_network.pdf"), plot = p, width = 7, height = 7)

centrality <- data.frame(
  TF = V(network)$name,
  Degree = degree(network),
  Betweenness = betweenness(network),
  Eigenvector = eigen_centrality(network)$vector
)
write.csv(centrality, file.path(output, "03.network_centrality.csv"))
