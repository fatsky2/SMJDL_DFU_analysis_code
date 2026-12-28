# =============================================================================
# 13_VasEndo_annotation_validation.R
# 回应修改建议15：VasEndo 细胞注释的独立证据与供体层面展示
#   核对发现（供回复引用）：
#     - 原注释（r.13_scRNAseq_Annotation.r）中 VasEndo 由聚类 5/18/19 定义，
#       主要依据 ACKR1 等标志物；原 Figure 的 ESR2 小提琴图以细胞为单位，
#       存在伪重复问题（供体层面统计见 03_sc_donor_level_stats.R）。
#   本脚本补充：
#     Part 1 内皮经典标志物 DotPlot：PECAM1/VWF/CDH5/CLDN5/ERG/FLT1 +
#            ACKR1（静脉内皮）+ KDR/ESR2，验证 VasEndo 注释的独立证据；
#     Part 2 供体层面标志物表达表：VasEndo 内每供体的标志物平均表达与
#            阳性率（统计单位为供体）；
#     Part 3 UMAP 按供体着色（检查供体间混合情况、排除批次驱动的注释）；
#     Part 4 UMAP 按分组着色 + 每供体细胞类型构成图。
# 输入：13_scRNAseq_Annotation/GSE165816_celltype.rds
# 输出：DotPlot 1 张、UMAP 2 张、构成图 1 张（png 600dpi + pdf）、
#       供体层面标志物表 1 张、构成表 1 张、_summary.md
# 预计运行时间：约 3–8 分钟（取决于对象大小）
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/13_VasEndo_annotation_validation" 
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
MARKERS_ENDO <- c("PECAM1", "VWF", "CDH5", "CLDN5", "ERG", "FLT1")  # 经典内皮标志
MARKERS_VE   <- c("ACKR1")                                          # 静脉内皮标志
GENES_FOCUS  <- c("KDR", "ESR2")
MARKERS_ALL  <- c(MARKERS_ENDO, MARKERS_VE, GENES_FOCUS)
VASENDO_LABEL <- "VasEndo"            # 目标细胞类型在 meta$celltype 中的名称
GROUP_LEVELS  <- c("Control", "DFU")
GROUP_COLORS  <- c("Control" = "#4c7780", "DFU" = "#e4a031")

# -----------------------------------------------------------------------------
# 0. 依赖包与工具函数
# -----------------------------------------------------------------------------
load_pkg <- function(pkgs) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop(sprintf("缺少R包：%s，请先安装后重跑本脚本", p))
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}
load_pkg(c("Seurat", "dplyr", "tidyr", "ggplot2"))

check_files <- function(files) {
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) {
    stop(paste0("以下输入文件缺失，无法继续：\n  ",
                paste(missing, collapse = "\n  ")))
  }
  invisible(TRUE)
}

save_plot_both <- function(plot_obj, file_base, width = 7.2, height = 4.8) {
  ggsave(paste0(file_base, ".pdf"), plot_obj, width = width, height = height)
  ggsave(paste0(file_base, ".png"), plot_obj, width = width, height = height,
         dpi = 600, bg = "white")
}

fmt <- function(x, digits = 3) ifelse(is.na(x), "NA", sprintf(paste0("%.", digits, "f"), x))

# 兼容 Seurat v4/v5 取表达矩阵
get_expr <- function(obj, assay = "RNA") {
  m <- tryCatch(GetAssayData(obj, assay = assay, layer = "data"),
                error = function(e) NULL)
  if (is.null(m)) m <- GetAssayData(obj, assay = assay, slot = "data")
  m
}

# -----------------------------------------------------------------------------
# 1. 读取注释好的 Seurat 对象
# -----------------------------------------------------------------------------
FILE_RDS <- file.path(PROJECT_DIR, "13_scRNAseq_Annotation/GSE165816_celltype.rds")
check_files(FILE_RDS)
merged <- readRDS(FILE_RDS)

meta <- merged@meta.data
need_cols <- c("sample", "group", "celltype")
miss_cols <- setdiff(need_cols, colnames(meta))
if (length(miss_cols) > 0) {
  stop(paste0("meta.data 缺少列：", paste(miss_cols, collapse = ", "),
              "；请确认读取的是 13_scRNAseq_Annotation 输出的对象"))
}
meta$group <- factor(meta$group, levels = GROUP_LEVELS)
merged@meta.data <- meta
if (!VASENDO_LABEL %in% meta$celltype) {
  stop(paste0("celltype 中未找到 '", VASENDO_LABEL, "'，实际细胞类型为：",
              paste(unique(meta$celltype), collapse = ", ")))
}

genes_ok <- intersect(MARKERS_ALL, rownames(merged))
if (length(genes_ok) < length(MARKERS_ALL)) {
  warning("对象中未找到标志物：", paste(setdiff(MARKERS_ALL, genes_ok), collapse = ", "),
          "（将从图中省略）")
}
cat(sprintf("总细胞数 %d；VasEndo 细胞数 %d；供体数 %d\n",
            nrow(meta), sum(meta$celltype == VASENDO_LABEL), length(unique(meta$sample))))

# -----------------------------------------------------------------------------
# 2. Part 1：内皮标志物 DotPlot（注释独立证据）
# -----------------------------------------------------------------------------
p_dot <- tryCatch(
  DotPlot(merged, features = genes_ok, group.by = "celltype") + RotatedAxis(),
  error = function(e) {
    message("DotPlot 直接调用失败（可能为 v5 分层对象），尝试 JoinLayers 后重画：", conditionMessage(e))
    merged <<- JoinLayers(merged)
    DotPlot(merged, features = genes_ok, group.by = "celltype") + RotatedAxis()
  }
)
p_dot <- p_dot +
  scale_color_gradient2(low = "#1874CD", mid = "white", high = "#982b2b", midpoint = 1) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
        axis.text.y = element_text(size = 11, face = "bold"))
save_plot_both(p_dot, file.path(OUTPUT_DIR, "01.endothelial_marker_dotplot"),
               width = 10, height = 6)

# DotPlot 数值表（平均表达与阳性率，按细胞类型）
dot_tab <- p_dot$data
colnames(dot_tab)[colnames(dot_tab) == "id"] <- "celltype"
write.csv(dot_tab, file.path(OUTPUT_DIR, "02.marker_dotplot_stats_by_celltype.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Part 2：VasEndo 内标志物的供体层面表达表
# -----------------------------------------------------------------------------
expr <- get_expr(merged)
is_vas <- meta$celltype == VASENDO_LABEL
meta_vas <- meta[is_vas, , drop = FALSE]
expr_vas <- expr[genes_ok, rownames(meta_vas), drop = FALSE]

donor_marker <- do.call(rbind, lapply(split(rownames(meta_vas), meta_vas$sample), function(cells) {
  sub <- expr_vas[, cells, drop = FALSE]
  row <- data.frame(donor = meta_vas[cells[1], "sample"],
                    group = as.character(meta_vas[cells[1], "group"]),
                    n_VasEndo_cells = length(cells),
                    stringsAsFactors = FALSE)
  for (g in genes_ok) {
    v <- as.numeric(sub[g, ])
    row[[paste0(g, "_mean")]]    <- round(mean(v), 4)
    row[[paste0(g, "_pctExpr")]] <- round(mean(v > 0) * 100, 1)
  }
  row
}))
donor_marker <- donor_marker[order(donor_marker$group, donor_marker$donor), ]
write.csv(donor_marker, file.path(OUTPUT_DIR, "03.VasEndo_marker_donor_level.csv"),
          row.names = FALSE)
cat("VasEndo 供体层面标志物表（前几行）：\n"); print(head(donor_marker, 5))

# -----------------------------------------------------------------------------
# 4. Part 3/4：UMAP 按供体/分组着色 + 每供体细胞类型构成
# -----------------------------------------------------------------------------
if ("umap" %in% Reductions(merged)) {
  p_donor <- DimPlot(merged, group.by = "sample", label = FALSE, pt.size = 0.3) +
    ggtitle("UMAP colored by donor") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
  save_plot_both(p_donor, file.path(OUTPUT_DIR, "04.umap_by_donor"), width = 9, height = 6)

  p_group <- DimPlot(merged, group.by = "group", cols = GROUP_COLORS, pt.size = 0.3) +
    ggtitle("UMAP colored by group") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
  save_plot_both(p_group, file.path(OUTPUT_DIR, "05.umap_by_group"), width = 8, height = 6)
} else {
  warning("对象中未找到 umap 降维结果，跳过 UMAP 图（请先运行 RunUMAP 或确认 reduction 名称）")
}

comp <- meta %>%
  count(sample, group, celltype, name = "n_cells") %>%
  group_by(sample) %>%
  mutate(prop = n_cells / sum(n_cells)) %>%
  ungroup()
write.csv(comp, file.path(OUTPUT_DIR, "06.celltype_composition_by_donor.csv"),
          row.names = FALSE)

p_comp <- ggplot(comp, aes(x = sample, y = prop, fill = celltype)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.1) +
  facet_grid(~group, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Cell type proportion", fill = "Cell type") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.title = element_text(face = "bold", size = 12),
        legend.text = element_text(size = 9))
save_plot_both(p_comp, file.path(OUTPUT_DIR, "07.celltype_composition_by_donor"),
               width = 10, height = 5)

# -----------------------------------------------------------------------------
# 5. 重点结果 summary
# -----------------------------------------------------------------------------
vas_dot <- dot_tab[dot_tab$celltype == VASENDO_LABEL, ]
vas_lines <- apply(vas_dot[match(genes_ok, vas_dot$features.plot), ], 1, function(r) {
  sprintf("- %s：VasEndo 平均表达 %s，阳性率 %s%%",
          r["features.plot"], fmt(as.numeric(r["avg.exp.scaled"]), 2),
          fmt(as.numeric(r["pct.exp"]), 1))
})

summary_lines <- c(
  "# 13_VasEndo_annotation_validation 结果摘要",
  "",
  sprintf("- 对象：%s（%d 个细胞，%d 个供体）", FILE_RDS, nrow(meta), length(unique(meta$sample))),
  sprintf("- VasEndo 细胞数：%d（占 %.1f%%）；Control %d 个供体，DFU %d 个供体",
          sum(is_vas), mean(is_vas) * 100,
          length(unique(meta$sample[meta$group == "Control"])),
          length(unique(meta$sample[meta$group == "DFU"]))),
  "",
  "## VasEndo 标志物表达（DotPlot 数值）",
  vas_lines,
  "",
  "## 结果解读",
  "- 01 DotPlot：若 VasEndo 高表达 PECAM1/VWF/CDH5/CLDN5/ERG 等经典内皮标志",
  "  且 ACKR1 阳性率高，则为 VasEndo（静脉内皮）注释提供了独立于 KDR/ESR2 的证据。",
  "- 03 表：VasEndo 标志物表达按供体汇总（统计单位为供体），可直接用于正文表格。",
  "- 04 UMAP 按供体着色：若同一细胞类型内各供体细胞混合良好，说明聚类/注释",
  "  不由单一供体或批次驱动。",
  "- VasEndo 中 KDR/ESR2 的组间差异统计（供体层面 pseudobulk / 混合模型）",
  "  见 03_sc_donor_level_stats.R 的输出，本脚本不重复。",
  "",
  "## 局限性",
  "- DotPlot 展示的是细胞层面表达分布，仅作注释证据，不作组间统计推断。",
  "- 标志物集合为经典文献标志，可按需增减（脚本顶部 MARKERS_* 参数）。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))
cat("\n完成。重点结果见：", file.path(OUTPUT_DIR, "_summary.md"), "\n")