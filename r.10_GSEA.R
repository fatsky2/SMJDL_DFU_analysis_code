rm(list = ls()); gc()

ORIGINAL_DIR <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4"
output <- file.path(ORIGINAL_DIR, "10_GSEA")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)

library(stats)
library(clusterProfiler)
library(ggplot2)

gseId <- "GSE199939"
fpkmFile <- paste0(ORIGINAL_DIR, "/01_GSE80178_GSE68183_merge_DEG/03_expression_after_ComBat.csv")
groupFile <- paste0(ORIGINAL_DIR, "/01_GSE80178_GSE68183_merge_DEG/02_merged_group_info.csv")
hubGeneFile <- paste0(ORIGINAL_DIR, "/08_Exp_val/05.hub_genes_selected.csv")

gmtFile <- '/data/nas1/zhangyudi/pipeline/GSVA/c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt'
corrRdata <- paste0(output, "/corr.RData")

genelist <- readLines(hubGeneFile)

groupData <- read.csv(groupFile,row.names = NULL)

fpkmData <- read.csv(fpkmFile,row.names = 1)

subFpkm <- t(fpkmData[rownames(fpkmData) %in% genelist, groupData$sample])
fpkmData <- t(fpkmData[, groupData$sample])

if (file.exists(corrRdata)) {
  load(corrRdata)
} else {
  corr_matrix <- cor(
    subFpkm,
    fpkmData, 
    method = "spearman"
  )
  save(corr_matrix, file = corrRdata)
}

corr_matrix <- t(corr_matrix)

gmt <- read.gmt(gmtFile)

for (gene in genelist) {
  
  gseaFile <- paste0(output, "/", gene, "_gsea.csv")
  
  geneCorr <- corr_matrix[, gene]
  geneCorr <- as.vector(geneCorr)
  names(geneCorr) <- rownames(corr_matrix)
  geneCorr <- sort(geneCorr, decreasing = TRUE)
  
  res <- GSEA(
    geneCorr,
    TERM2GENE = gmt,
    minGSSize = 10, 
    maxGSSize = 500, 
    pvalueCutoff = 0.05, 
    pAdjustMethod = "BH"
  )
  
  results <- as.data.frame(res)
  results <- results[(abs(results$NES) > 1) & (results$pvalue < 0.05) & (results$p.adjust < 0.25), ]
  results <- results[order(results$p.adjust), ]
  
  write.csv(
    results,
    gseaFile,
    row.names = FALSE,
    quote = FALSE
  )
  
  
  top5set <- head(results, 5)$ID
  
  gseaPdf <- paste0(output, "/", gene, "_gsea_top5.pdf")
  gseaPng <- paste0(output, "/", gene, "_gsea_top5.png")
  
  p <- enrichplot::gseaplot2(
    res,  
    top5set, 
    title = gene, 
    
    base_size = 11, 
    rel_heights = c(1.5, 0.5, 1), 
    subplots = 1:3, 
    pvalue_table = FALSE, 
    ES_geom = "line" 
  )
  
  p[[1]][["theme"]][["legend.position"]] <- "right"
  
  
  
  ggsave(
    filename = gseaPdf, 
    plot = p, 
    width = 12, 
    height = 6, 
    limitsize = FALSE
  )
  
  ggsave(
    filename = gseaPng, 
    plot = p, 
    width = 12, 
    height = 6, 
    dpi = 150,
    limitsize = FALSE
  )
}
