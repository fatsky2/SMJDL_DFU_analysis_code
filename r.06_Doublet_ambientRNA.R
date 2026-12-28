# =============================================================================
# 06_Doublet_ambientRNA.R
# 回应修改建议5（第3条）：双细胞检测与环境RNA评估
#   审稿人要求补充 DoubletFinder/Scrublet 双细胞检测和 SoupX/CellBender/DecontX
#   环境RNA评估，报告比例及对聚类/关键基因表达的影响。
#   本脚本：
#     Part 1 DoubletFinder 逐样本检测双细胞（审稿人点名工具；逐样本跑是
#             DoubletFinder 的标准用法），报告每样本双细胞率；
#     Part 2 双细胞影响评估：剔除双细胞后重算供体层面细胞类型比例
#             （Wilcoxon+BH）与 KDR/ESR2 供体层面平均表达，与剔除前对比；
#     Part 3 DecontX 评估环境RNA污染（celda 包，纯R实现，审稿人点名工具），
#             报告各组/各细胞类型污染比例，及 KDR/ESR2 去污染前后表达相关性。
# 注意：
#   - DoubletFinder 需逐样本重走 NormalizeData→PCA→聚类流程，全部样本约
#     1–3 小时，建议 nohup 后台运行；
#   - DecontX 在已过滤的细胞矩阵上运行会低估污染（理想输入是含空液滴的
#     原始矩阵），本脚本基于现有矩阵评估，结果偏保守，回复中需说明。
# 输出：双细胞率表、双细胞判定明细、影响评估表、DecontX污染表、
#       1 张图（png 600dpi+pdf）、_summary.md
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/06_Doublet_ambientRNA"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
DOUBLET_RATE <- 0.075    # 预期双细胞率：10x 常规上机量约7.5%，请按实际上机细胞数调整
GROUP_LEVELS <- c("Control", "DFU")
GROUP_COLORS <- c("Control" = "#4c7780", "DFU" = "#e4a031")
GENES_FOCUS  <- c("KDR", "ESR2")
MIN_CELLS_SAMPLE <- 200  # 细胞数过少的样本跳过 DoubletFinder（pK 扫描不稳定）
RUN_DECONTX  <- TRUE     # DecontX 较慢，可设 FALSE 跳过

# -----------------------------------------------------------------------------
# 0. 依赖包与工具函数
# -----------------------------------------------------------------------------
load_pkg <- function(pkgs) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop(sprintf("缺少R包：%s，请先安装后重跑本脚本。DoubletFinder 安装：remotes::install_github(\"chris-mcginnis-ucsf/DoubletFinder\")；celda 安装：BiocManager::install(\"celda\")", p))
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}
pkgs <- c("Seurat", "DoubletFinder", "dplyr", "tidyr", "ggplot2", "cowplot")
if (RUN_DECONTX) pkgs <- c(pkgs, "celda")
load_pkg(pkgs)

# DoubletFinder 新旧版本函数名不同：2.0.3 用 paramSweep_v3/doubletFinder_v3，
# 2.0.4+ 去掉 _v3 后缀（paramSweep/doubletFinder），按实际安装版本自动选择
.df_ns <- asNamespace("DoubletFinder")
.is_old_df <- exists("paramSweep_v3", envir = .df_ns)
paramSweep_fun  <- get(if (.is_old_df) "paramSweep_v3"  else "paramSweep",  envir = .df_ns)
doubletFinder_fun <- get(if (.is_old_df) "doubletFinder_v3" else "doubletFinder", envir = .df_ns)
cat("DoubletFinder 函数版本：", if (.is_old_df) "2.0.3（*_v3）" else "2.0.4+（无 _v3 后缀）", "\n")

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

abundance_wilcox <- function(meta_df, min_donors = 3) {
  ab <- meta_df %>%
    count(sample, group, celltype, name = "n_cells") %>%
    group_by(sample) %>%
    mutate(total = sum(n_cells)) %>%
    ungroup() %>%
    complete(celltype, nesting(sample, group, total), fill = list(n_cells = 0)) %>%
    mutate(prop = n_cells / total)
  ab %>%
    group_by(celltype) %>%
    group_modify(~ {
      d <- .x
      if (sum(d$group == "Control") < min_donors || sum(d$group == "DFU") < min_donors ||
          length(unique(d$prop)) < 2) {
        return(data.frame(p_value = NA_real_))
      }
      data.frame(p_value = suppressWarnings(wilcox.test(prop ~ group, data = d))$p.value)
    }) %>%
    ungroup() %>%
    mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
}

# -----------------------------------------------------------------------------
# 1. 读取注释好的 Seurat 对象（上游已保存，直接使用）
# -----------------------------------------------------------------------------
FILE_RDS <- file.path(PROJECT_DIR, "13_scRNAseq_Annotation/GSE165816_celltype.rds")
check_files(FILE_RDS)
merged <- readRDS(FILE_RDS)
# Seurat v5 分层对象（多样本合并）需先 JoinLayers，否则 DoubletFinder 内部
# 取 counts 会报 "GetAssayData doesn't work for multiple layers in v5 assay"
merged <- tryCatch(JoinLayers(merged), error = function(e) merged)
meta <- merged@meta.data
need_cols <- c("sample", "group", "celltype")
miss_cols <- setdiff(need_cols, colnames(meta))
if (length(miss_cols) > 0) {
  stop(paste0("meta.data 缺少列：", paste(miss_cols, collapse = ", ")))
}
meta$group <- factor(meta$group, levels = GROUP_LEVELS)

# -----------------------------------------------------------------------------
# 2. Part 1：DoubletFinder 逐样本检测
# -----------------------------------------------------------------------------
samples <- unique(meta$sample)
call_vec <- setNames(rep(NA_character_, ncol(merged)), colnames(merged))
rate_list <- list()
t0 <- Sys.time()
for (s in samples) {
  cat(sprintf("DoubletFinder：样本 %s（%d/%d）...\n", s, match(s, samples), length(samples)))
  seu <- subset(merged, subset = sample == s)
  if (ncol(seu) < MIN_CELLS_SAMPLE) {
    rate_list[[s]] <- data.frame(sample = s, n_cells = ncol(seu),
                                 n_doublet = NA_integer_, doublet_rate = NA_real_,
                                 note = "细胞数过少，跳过")
    next
  }
  err_msg <- ""
  res <- tryCatch({
    seu <- tryCatch(JoinLayers(seu), error = function(e) seu)  # 兼容 v5 分层对象
    seu <- NormalizeData(seu, verbose = FALSE)
    seu <- FindVariableFeatures(seu, verbose = FALSE)
    seu <- ScaleData(seu, verbose = FALSE)
    seu <- RunPCA(seu, npcs = 20, verbose = FALSE)
    seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
    seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
    sweep <- paramSweep_fun(seu, PCs = 1:20, sct = FALSE)
    sweep_stats <- summarizeSweep(sweep, GT = FALSE)
    bcmvn <- find.pK(sweep_stats)
    pk_opt <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
    nExp <- round(DOUBLET_RATE * ncol(seu))
    seu <- doubletFinder_fun(seu, PCs = 1:20, pN = 0.25, pK = pk_opt, nExp = nExp)
    df_col <- grep("^DF.classifications", colnames(seu@meta.data), value = TRUE)[1]
    list(calls = setNames(as.character(seu@meta.data[[df_col]]), colnames(seu)),
         n = ncol(seu), n_doublet = sum(seu@meta.data[[df_col]] == "Doublet"))
  }, error = function(e) { err_msg <<- conditionMessage(e); NULL })
  if (is.null(res)) {
    cat(sprintf("  样本 %s DoubletFinder 失败：%s\n", s, err_msg))
    rate_list[[s]] <- data.frame(sample = s, n_cells = ncol(seu),
                                 n_doublet = NA_integer_, doublet_rate = NA_real_,
                                 note = paste0("DoubletFinder 运行失败：", err_msg))
    next
  }
  call_vec[names(res$calls)] <- res$calls
  rate_list[[s]] <- data.frame(sample = s, n_cells = res$n,
                               n_doublet = res$n_doublet,
                               doublet_rate = round(res$n_doublet / res$n, 4),
                               note = "")
}
cat(sprintf("DoubletFinder 完成，用时 %.1f 分钟\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

rate_df <- do.call(rbind, rate_list)
write.csv(rate_df, file.path(OUTPUT_DIR, "01.doublet_rate_by_sample.csv"),
          row.names = FALSE)
call_df <- data.frame(barcode = names(call_vec), doublet_call = call_vec,
                      row.names = NULL)
call_df <- call_df %>% left_join(meta %>% mutate(barcode = rownames(meta)) %>%
                                   select(barcode, sample, group, celltype),
                                 by = "barcode")
write.csv(call_df, file.path(OUTPUT_DIR, "02.doublet_calls_per_cell.csv"),
          row.names = FALSE)
cat("双细胞率：\n"); print(rate_df)

meta$doublet_call <- call_vec[rownames(meta)]
ok <- !is.na(meta$doublet_call)
if (sum(ok) == 0) {
  stop(paste0("所有样本的 DoubletFinder 均未成功（逐样本失败原因见上方提示与 ",
              "01.doublet_rate_by_sample.csv 的 note 列），无法进行后续影响评估。",
              "请把第一条失败信息发给我排查。"))
}
cat(sprintf("双细胞总比例：%.2f%%（%d / %d 个参与检测的细胞）\n",
            mean(meta$doublet_call[ok] == "Doublet") * 100,
            sum(meta$doublet_call == "Doublet", na.rm = TRUE), sum(ok)))

# -----------------------------------------------------------------------------
# 3. Part 2：双细胞影响评估（剔除双细胞前后）
# -----------------------------------------------------------------------------
meta_singlet <- meta[ok & meta$doublet_call == "Singlet", , drop = FALSE]
ab_before <- abundance_wilcox(meta)
ab_after  <- abundance_wilcox(meta_singlet)
impact_ab <- ab_before %>%
  select(celltype, p_before = p_value, fdr_before = p_adj_BH) %>%
  inner_join(ab_after %>% select(celltype, p_after = p_value, fdr_after = p_adj_BH),
             by = "celltype") %>%
  mutate(sig_before = ifelse(!is.na(fdr_before) & fdr_before < 0.05, "*", ""),
         sig_after  = ifelse(!is.na(fdr_after)  & fdr_after  < 0.05, "*", ""),
         conclusion_unchanged = sig_before == sig_after)
write.csv(impact_ab, file.path(OUTPUT_DIR, "03.impact_abundance_after_doublet_removal.csv"),
          row.names = FALSE)

# KDR/ESR2 供体层面平均表达剔除前后相关
norm_dat <- tryCatch(GetAssayData(merged, assay = "RNA", layer = "data"),
                     error = function(e) GetAssayData(merged, assay = "RNA", slot = "data"))
genes_use <- intersect(GENES_FOCUS, rownames(norm_dat))
expr_by_donor <- function(meta_df, keep_cells) {
  do.call(rbind, lapply(genes_use, function(g) {
    data.frame(gene = g, sample = meta_df$sample, group = meta_df$group,
               celltype = meta_df$celltype,
               expr = as.numeric(norm_dat[g, keep_cells])) %>%
      group_by(gene, sample, group, celltype) %>%
      summarise(mean_expr = mean(expr), .groups = "drop")
  }))
}
keep_singlet <- ok & meta$doublet_call == "Singlet"
ex_before <- expr_by_donor(meta, rep(TRUE, nrow(meta)))
ex_after  <- expr_by_donor(meta_singlet, keep_singlet)
impact_gene <- ex_before %>%
  rename(expr_before = mean_expr) %>%
  inner_join(ex_after %>% rename(expr_after = mean_expr),
             by = c("gene", "sample", "group", "celltype")) %>%
  group_by(gene, celltype) %>%
  summarise(n_units = n(),
            spearman_cor = ifelse(n() >= 5 && sd(expr_before) > 0 && sd(expr_after) > 0,
                                  cor(expr_before, expr_after, method = "spearman"),
                                  NA_real_),
            .groups = "drop")
write.csv(impact_gene, file.path(OUTPUT_DIR, "04.impact_keygene_after_doublet_removal.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Part 3：DecontX 环境 RNA 评估
# -----------------------------------------------------------------------------
contam_note <- "DecontX 未运行（RUN_DECONTX=FALSE）"
decontx_summary <- NULL
if (RUN_DECONTX) {
  cat("运行 DecontX（细胞数较多时可能需要 30 分钟以上）...\n")
  counts <- tryCatch(GetAssayData(merged, assay = "RNA", layer = "counts"),
                     error = function(e) GetAssayData(merged, assay = "RNA", slot = "counts"))
  dz <- decontX(counts, z = meta$celltype)
  meta$decontX_contamination <- dz$contamination
  contam_df <- data.frame(barcode = colnames(merged),
                          contamination = dz$contamination,
                          sample = meta$sample, group = meta$group,
                          celltype = meta$celltype)
  write.csv(contam_df, file.path(OUTPUT_DIR, "05.decontx_contamination_per_cell.csv"),
            row.names = FALSE)
  decontx_summary <- contam_df %>%
    group_by(celltype) %>%
    summarise(median_contamination = median(contamination),
              mean_contamination = mean(contamination), .groups = "drop") %>%
    arrange(desc(median_contamination))
  write.csv(decontx_summary, file.path(OUTPUT_DIR, "06.decontx_contamination_by_celltype.csv"),
            row.names = FALSE)
  # KDR/ESR2 去污染前后：去污染计数归一化后与原始表达的相关
  decont_norm <- t(t(dz$decontXcounts) / colSums(dz$decontXcounts) * 1e4)
  cor_list <- lapply(genes_use, function(g) {
    v_raw <- as.numeric(norm_dat[g, ])
    v_dec <- as.numeric(log1p(decontx_norm[g, ]))
    data.frame(gene = g,
               spearman_cor_raw_vs_decontx = ifelse(sd(v_raw) > 0 && sd(v_dec) > 0,
                                                    cor(v_raw, v_dec, method = "spearman"),
                                                    NA_real_))
  })
  cor_df <- do.call(rbind, cor_list)
  write.csv(cor_df, file.path(OUTPUT_DIR, "07.decontx_keygene_expr_correlation.csv"),
            row.names = FALSE)
  contam_note <- sprintf("全体细胞污染比例中位数 %.3f；KDR/ESR2 去污染前后表达 Spearman 相关见 07 表",
                         median(dz$contamination))
}

# 图：双细胞率（按样本）与污染比例（按细胞类型）
p1 <- ggplot(rate_df %>% filter(!is.na(doublet_rate)),
             aes(x = reorder(sample, -doublet_rate), y = doublet_rate, fill = group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = GROUP_COLORS) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = NULL, y = "Doublet rate (DoubletFinder)", fill = "Group") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
        legend.position = "top")
if (!is.null(decontx_summary)) {
  p2 <- ggplot(decontx_summary,
               aes(x = reorder(celltype, -median_contamination), y = median_contamination)) +
    geom_col(width = 0.7, fill = "#8CA3C3") +
    labs(x = NULL, y = "Median ambient RNA contamination (DecontX)") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 9))
  p_all <- cowplot::plot_grid(p1, p2, ncol = 1)
} else {
  p_all <- p1
}
save_plot_both(p_all, file.path(OUTPUT_DIR, "fig01_doublet_rate_and_contamination"),
               width = 9, height = 9)

# -----------------------------------------------------------------------------
# 5. _summary.md
# -----------------------------------------------------------------------------
overall_rate <- mean(meta$doublet_call[ok] == "Doublet") * 100
ab_changed <- impact_ab$celltype[!impact_ab$conclusion_unchanged]
vasendo_line <- {
  v <- impact_gene[impact_gene$celltype == "VasEndo", ]
  if (nrow(v) == 0) "- VasEndo 中 KDR/ESR2：无有效对比"
  else paste0("- VasEndo 中 ", v$gene, " 剔除双细胞前后供体层面表达 Spearman 相关 = ",
              fmt(v$spearman_cor), collapse = "\n")
}
summary_lines <- c(
  "# 06_Doublet_ambientRNA 结果摘要",
  "",
  sprintf("- 生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "- 目的：回应修改建议5第3条，补充双细胞检测（DoubletFinder）与环境RNA评估（DecontX），并评估对聚类/关键基因表达的影响",
  "",
  "## 输入与参数",
  sprintf("- Seurat 对象：%s", FILE_RDS),
  sprintf("- DoubletFinder：逐样本运行，预期双细胞率 %.1f%%（参数 DOUBLET_RATE，请按实际上机量核对）", DOUBLET_RATE * 100),
  "- DecontX：基于现有（已过滤）计数矩阵评估，z=细胞类型注释；结果为保守估计",
  "",
  "## 主要结果",
  sprintf("- 参与双细胞检测的细胞：%d / %d；总体双细胞率 %.2f%%（各样本见 01 表）",
          sum(ok), nrow(meta), overall_rate),
  sprintf("- 剔除双细胞后丰度检验结论（FDR<0.05）改变的细胞类型：%s",
          ifelse(length(ab_changed) > 0, paste(ab_changed, collapse = ", "), "无")),
  vasendo_line,
  sprintf("- %s", contam_note),
  "",
  "## 输出文件清单",
  "- 01.doublet_rate_by_sample.csv：各样本双细胞率",
  "- 02.doublet_calls_per_cell.csv：逐细胞双细胞判定",
  "- 03.impact_abundance_after_doublet_removal.csv / 04.impact_keygene_after_doublet_removal.csv：剔除双细胞前后影响评估",
  "- 05/06/07.decontx_*.csv：环境RNA污染比例与去污染前后关键基因表达相关（若运行）",
  "- fig01_doublet_rate_and_contamination.png/pdf",
  "",
  "## 结果解读与措辞建议（供回复审稿人参考）",
  "- 若总体双细胞率低（<10%）且剔除前后结论不变：可表述为“双细胞检测显示双细胞率为 xx%，剔除双细胞后细胞丰度差异与 KDR/ESR2 表达格局无实质改变（Spearman r=xx），提示双细胞不影响主要结论”。",
  "- DecontX 结果表述时须注明“基于已过滤矩阵，为保守估计”。",
  "",
  "## 局限性",
  "- DoubletFinder 未做同源双细胞校正（homotypic adjustment），双细胞率可能略高估。",
  "- 部分细胞数过少的样本未参与检测（见 01 表 note 列）。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))

cat("\n分析完成，输出目录：", OUTPUT_DIR, "\n")