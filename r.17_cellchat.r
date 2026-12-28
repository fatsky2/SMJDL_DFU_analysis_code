rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/guoyichu_OD/01_project149"
output <- file.path(ORIGINAL_DIR, "17_Cellchat")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
merged <- readRDS("../13_scRNAseq_Annotation/GSE165816_celltype.rds")
library(Seurat)
library(CellChat)
library(patchwork)
library(ggraph)
library(igraph)
options(stringsAsFactors = FALSE)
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
# 0. 准备数据 ---------------------------------------------------------------
# 假设你的Seurat对象名为merged_seurat，且含有细胞类型注释列（例如"celltype"）
cellchat <- createCellChat(object = merged, 
                           meta = merged@meta.data, 
                           group.by = "celltype")

# 1. 设置配受体数据库 --------------------------------------------------------
CellChatDB <- CellChatDB.human  # 根据物种选择：CellChatDB.human 或 CellChatDB.mouse
cellchat@DB <- CellChatDB

# 2. 预处理数据 -------------------------------------------------------------
cellchat <- subsetData(cellchat)  # 必须的基因筛选
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# 3. 计算通讯概率 -----------------------------------------------------------
cellchat <- computeCommunProb(cellchat, population.size = TRUE)

# 应用筛选阈值：p ≤ 0.05 且 log2mean ≥ 0.1
cellchat <- filterCommunication(cellchat) 

# 提取所有显著通讯结果
df.net <- subsetCommunication(cellchat)

# 4. 整合通路级分析 ---------------------------------------------------------
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# 5. 可视化分析 ------------------------------------------------------------
# 设置颜色参数（需要与细胞类型数量匹配）
groupSize <- as.numeric(table(cellchat@idents))
colorPalette <- mycol22

# 5.1 整体通讯数量 ---------------------------------------------------------
par(mfrow = c(1,2), xpd=TRUE)
png("01.interactions_count.png", width = 8, height = 8, units = "in", res = 600)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, 
                 title.name = "Number of interactions",
                 color.use = colorPalette)
dev.off()
pdf("01.interactions_count.pdf", width = 8, height = 8)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, 
                 title.name = "Number of interactions",
                 color.use = colorPalette)
dev.off()
png("02.interactions_weight.png", width = 8, height = 8, units = "in", res = 600)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F,
                 title.name = "Interaction weights/strength",
                 color.use = colorPalette)
dev.off()
pdf("02.interactions_weight.pdf", width = 8, height = 8)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F,
                 title.name = "Interaction weights/strength",
                 color.use = colorPalette)
dev.off()

png("03.interactions_heatmap.png", width = 8, height = 8, units = "in", res = 600)
netVisual_heatmap(cellchat, 
                  color.heatmap = "Reds")
dev.off()
pdf("03.interactions_heatmap.pdf", width = 8, height = 8)
netVisual_heatmap(cellchat, 
                  color.heatmap = "Reds")
dev.off()

saveRDS(cellchat, file = "04.cellchat_analysis_results.rds")

saveRDS(merged, file = "merged.rds")
sco.DFU <- subset(merged, subset = group == "DFU")
sco.Control <- subset(merged, subset = group == "Control")

### 创建cellchat对象
cco.DFU <- createCellChat(sco.DFU, meta = sco.DFU@meta.data, group.by = "celltype")
cco.Control <- createCellChat(sco.Control, meta = sco.Control@meta.data, group.by = "celltype")
save(cco.DFU, cco.Control, file = "cco.rda")

load("cco.rda")
CellChatDB <- CellChatDB.human
cellchat <- cco.DFU
cellchat@DB <- CellChatDB

# 2. 预处理数据 -------------------------------------------------------------
cellchat <- subsetData(cellchat)  # 必须的基因筛选
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# 3. 计算通讯概率 -----------------------------------------------------------
cellchat <- computeCommunProb(cellchat, population.size = TRUE)

# 应用筛选阈值：p ≤ 0.05 且 log2mean ≥ 0.1
cellchat <- filterCommunication(cellchat) 

# 提取所有显著通讯结果
df.net <- subsetCommunication(cellchat)

# 4. 整合通路级分析 ---------------------------------------------------------
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cco.DFU <- cellchat
saveRDS(cco.DFU, "cco.DFU.rds")


cellchat <- cco.Control
cellchat@DB <- CellChatDB

# 2. 预处理数据 -------------------------------------------------------------
cellchat <- subsetData(cellchat)  # 必须的基因筛选
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# 3. 计算通讯概率 -----------------------------------------------------------
cellchat <- computeCommunProb(cellchat, population.size = TRUE)

# 应用筛选阈值：p ≤ 0.05 且 log2mean ≥ 0.1
cellchat <- filterCommunication(cellchat) 

# 提取所有显著通讯结果
df.net <- subsetCommunication(cellchat)

# 4. 整合通路级分析 ---------------------------------------------------------
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cco.Control <- cellchat
saveRDS(cco.Control, "cco.Control.rds")
cco.Control <- readRDS("cco.Control.rds")
cco.DFU <- readRDS("cco.DFU.rds")
cco.list <- list(DFU=cco.DFU, Control=cco.Control)
cellchat <- mergeCellChat(cco.list, add.names = names(cco.list), cell.prefix = TRUE)





gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "count",color.use = c("#e4a031","#4c7780"))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight",color.use = c("#e4a031","#4c7780"))
p <- gg1 + gg2
p
save_plots("05.compareInteractions", p, 
           #path = "results/plots", 
           width = 5.4, 
           height = 4.4)
par(mfrow = c(1,2))
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
par(mfrow = c(1,1))
h1 <- netVisual_heatmap(cellchat)
h2 <- netVisual_heatmap(cellchat, measure = "weight")
p1 <- h1+h2
p1
pdf("06.heatmap_interactions.pdf", width = 10.3, height = 5.6)
p1
dev.off()

png("06.heatmap_interactions.png", width = 10.3, height = 5.6, units = "in", res = 600)
p1
dev.off()

gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE,color.use = c("#e4a031","#4c7780"))
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE,color.use = c("#e4a031","#4c7780"))
p <- gg1 + gg2
p
save_plots("07.compare_information_flow", p, 
           #path = "results/plots", 
           width = 12, 
           height = 8)

levels(cellchat@idents$joint)

p1 <- netVisual_bubble(cellchat, sources.use = c(3,13), targets.use = c(1,2,5,6),comparison = c(1, 2), 
                       max.dataset = 2, title.name = "Increased signaling in DFU", angle.x = 45, remove.isolate = T)
p2 <- netVisual_bubble(cellchat, sources.use = c(3,13), targets.use = c(1,2,5,6), comparison = c(1, 2), 
                       max.dataset = 1, title.name = "Decreased signaling in DFU", angle.x = 45, remove.isolate = T)
pc <- p1 + p2
pc

save_plots("08.netVisual", pc, 
           #path = "results/plots", 
           width = 12, 
           height = 19)

pdf(file.path(output,"09.interaction_celltype_group.pdf"),width=14,height = 14)
weight.max <- getMaxWeight(cco.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(cco.list)) {
  netVisual_circle(cco.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(cco.list)[i]))
}
dev.off()
png(file.path(output,"09.interaction_celltype_group.png"),width = 2 * 480, height = 960)
weight.max <- getMaxWeight(cco.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(cco.list)) {
  netVisual_circle(cco.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(cco.list)[i]))
}
dev.off()
pdf(file.path(output,"09.interaction_celltype_weight.pdf"),width=14,height = 14)
weight.max <- getMaxWeight(cco.list, attribute = c("idents","weight"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(cco.list)) {
  netVisual_circle(cco.list[[i]]@net$weight, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Weight of interactions - ", names(cco.list)[i]))
}
dev.off()
png(file.path(output,"09.interaction_celltype_weight.png"),width = 2 * 480, height = 960)
weight.max <- getMaxWeight(cco.list, attribute = c("idents","weight"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(cco.list)) {
  netVisual_circle(cco.list[[i]]@net$weight, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Weight of interactions - ", names(cco.list)[i]))
}
dev.off()


png(file.path(output,"10.DFU.png"), width = 2 * 2500, height = 4000)  
netVisual_bubble(cco.list[[1]],  angle.x = 45,
                 title.name = "DFU_Ligand-Receptor Interaction Comparison",
                 remove.isolate = FALSE)
dev.off()

pdf(file.path(output,"10.DFU.pdf"), width = 2 * 25, height = 40)  
netVisual_bubble(cco.list[[1]],angle.x = 45,
                 title.name = "DFU_Ligand-Receptor Interaction Comparison",
                 remove.isolate = FALSE)
dev.off()

pdf(file.path(output,"10.Control.pdf"), width = 2 * 25, height = 40)
netVisual_bubble(cco.list[[2]],angle.x = 45,
                 title.name = "Control_Ligand-Receptor Interaction Comparison",
                 remove.isolate = FALSE)
dev.off()

png(file.path(output,"10.Control.png"), width = 2 * 2500, height = 4000)
netVisual_bubble(cco.list[[2]], angle.x = 45,
                 title.name = "Control_Ligand-Receptor Interaction Comparison",
                 remove.isolate = FALSE)
dev.off()
