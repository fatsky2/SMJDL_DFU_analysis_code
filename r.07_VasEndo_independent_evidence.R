# =============================================================================
# 07_VasEndo_independent_evidence.R
# 回应修改建议6（第1条）：VasEndo 核心地位的独立证据
#   审稿人质疑 VasEndo 被选为关键细胞仅依赖 KDR 表达，存在循环论证。
#   本脚本提供不依赖 KDR/ESR2 表达的独立证据：
#     Part 1 用 UCell 对每个细胞计算三个 signature 评分：
#             ① SMJDL 药物-疾病交集靶点 signature（剔除 KDR/ESR2，避免循环）；
#             ② 血管生成/内皮功能 signature（默认基因集不含 KDR/ESR2，
#                可按文献调整）；
#             ③ 完整交集靶点 signature（含 KDR/ESR2，仅供对照）。
#     Part 2 供体层面比较：各细胞类型 signature 评分排序，以及每名供体内
#             VasEndo 与其他细胞的评分差异（配对 Wilcoxon，统计单位=供体）。
# 输出：评分明细表、细胞类型排序表、配对检验表、1 张图（png 600dpi+pdf）、
#       _summary.md
# 预计运行时间：约 5–15 分钟（UCell 基于秩次，无需重新降维）
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/07_VasEndo_independent_evidence"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
# SMJDL 药物-疾病交集靶点基因表（04_Venn 的输出）；列名候选见下
FILE_SIGNATURE <- file.path(PROJECT_DIR, "04_Venn/02.DEGs_Herb_venn.csv")
# 血管生成/内皮功能 signature（默认不含 KDR/ESR2，避免循环论证；请按文献确认后可修改）
ANGIO_GENES <- c("VEGFA", "FLT1", "PECAM1", "VWF", "CDH5", "CLDN5",
                 "ANGPT1", "TEK", "NOS3", "HIF1A", "VEGFC", "ROBO4")
GENES_FOCUS  <- c("KDR", "ESR2")
GROUP_LEVELS <- c("Control", "DFU")
GROUP_COLORS <- c("Control" = "#4c7780", "DFU" = "#e4a031")

# -----------------------------------------------------------------------------
# 0. 依赖包与工具函数
# -----------------------------------------------------------------------------
load_pkg <- function(pkgs) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop(sprintf("缺少R包：%s，请先安装后重跑本脚本。UCell 安装：BiocManager::install(\"UCell\")", p))
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}
load_pkg(c("Seurat", "UCell", "dplyr", "tidyr", "ggplot2"))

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

# -----------------------------------------------------------------------------
# 1. 读取数据
# -----------------------------------------------------------------------------
FILE_RDS <- file.path(PROJECT_DIR, "13_scRNAseq_Annotation/GSE165816_celltype.rds")
check_files(c(FILE_RDS, FILE_SIGNATURE))
merged <- readRDS(FILE_RDS)
meta <- merged@meta.data
need_cols <- c("sample", "group", "celltype")
miss_cols <- setdiff(need_cols, colnames(meta))
if (length(miss_cols) > 0) {
  stop(paste0("meta.data 缺少列：", paste(miss_cols, collapse = ", ")))
}
meta$group <- factor(meta$group, levels = GROUP_LEVELS)

sig_df <- read.csv(FILE_SIGNATURE, check.names = FALSE)
gcol <- intersect(c("Gene_symbol", "gene", "x"), colnames(sig_df))[1]
if (is.na(gcol)) gcol <- colnames(sig_df)[1]
sig_all <- unique(sig_df[[gcol]])
sig_noke <- setdiff(sig_all, GENES_FOCUS)   # 剔除 KDR/ESR2，避免循环论证
cat(sprintf("SMJDL 交集靶点 signature：%d 个基因；剔除 KDR/ESR2 后 %d 个\n",
            length(sig_all), length(sig_noke)))

# -----------------------------------------------------------------------------
# 2. Part 1：UCell signature 评分
# -----------------------------------------------------------------------------
norm_dat <- tryCatch(GetAssayData(merged, assay = "RNA", layer = "data"),
                     error = function(e) GetAssayData(merged, assay = "RNA", slot = "data"))
sigs <- list(
  SMJDL_targets_noKE = intersect(sig_noke, rownames(norm_dat)),
  Angiogenesis       = intersect(ANGIO_GENES, rownames(norm_dat)),
  SMJDL_targets_all  = intersect(sig_all,  rownames(norm_dat))
)
if (length(sigs$SMJDL_targets_noKE) < 5) stop("交集靶点 signature 匹配到的基因过少，请检查输入")
cat("实际参与评分的基因数：\n"); print(sapply(sigs, length))

# 8 万细胞一次性打分内存压力大（稠密矩阵会撑爆内存、表现为假死），
# 先确保稀疏格式，再按样本分块打分并打印进度
if (!inherits(norm_dat, "sparseMatrix")) {
  norm_dat <- as(norm_dat, "CsparseMatrix")
  cat("表达矩阵已转换为稀疏格式以节省内存\n")
}
cells_by_sample <- split(rownames(meta), meta$sample)
cells_by_sample <- cells_by_sample[lengths(cells_by_sample) > 0]  # 防空水平因子产生空块
score_list <- list()
t0 <- Sys.time()
for (i in seq_along(cells_by_sample)) {
  s <- names(cells_by_sample)[i]
  cat(sprintf("UCell 打分：样本 %s（%d/%d，%d 个细胞）...\n",
              s, i, length(cells_by_sample), length(cells_by_sample[[i]])))
  score_list[[s]] <- ScoreSignatures_UCell(
    norm_dat[, cells_by_sample[[i]], drop = FALSE],
    features = sigs, name = "")
}
scores <- do.call(cbind, score_list)
scores <- scores[, rownames(meta), drop = FALSE]   # 列顺序对齐 meta
cat(sprintf("UCell 打分完成，用时 %.1f 分钟\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# scores 行名为 signature 名，列为细胞
for (sg in names(sigs)) {
  meta[[paste0("score_", sg)]] <- as.numeric(scores[sg, rownames(meta)])
}
score_detail <- data.frame(barcode = rownames(meta), meta[, c("sample", "group", "celltype")],
                           meta[, paste0("score_", names(sigs))])
write.csv(score_detail, file.path(OUTPUT_DIR, "01.signature_scores_per_cell.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Part 2：供体层面比较
# -----------------------------------------------------------------------------
# 供体×细胞类型平均评分
donor_score <- score_detail %>%
  pivot_longer(cols = starts_with("score_"), names_to = "signature", values_to = "score") %>%
  group_by(signature, sample, group, celltype) %>%
  summarise(mean_score = mean(score), .groups = "drop")
write.csv(donor_score, file.path(OUTPUT_DIR, "02.signature_score_by_donor_celltype.csv"),
          row.names = FALSE)

# 各细胞类型评分排序（全体供体均值）
rank_df <- donor_score %>%
  group_by(signature, celltype) %>%
  summarise(mean_score = mean(mean_score), .groups = "drop") %>%
  group_by(signature) %>%
  mutate(rank = rank(-mean_score, ties.method = "min")) %>%
  arrange(signature, rank)
write.csv(rank_df, file.path(OUTPUT_DIR, "03.celltype_signature_rank.csv"),
          row.names = FALSE)
cat("细胞类型 signature 排序：\n")
print(rank_df %>% filter(celltype == "VasEndo"))

# 每名供体内 VasEndo vs 其他细胞：配对 Wilcoxon（统计单位=供体）
pair_res <- do.call(rbind, lapply(names(sigs), function(sg) {
  col_sg <- paste0("score_", sg)
  wide <- score_detail %>%
    mutate(is_vasendo = celltype == "VasEndo") %>%
    group_by(sample, group, is_vasendo) %>%
    summarise(mean_score = mean(.data[[col_sg]]), .groups = "drop") %>%
    pivot_wider(names_from = is_vasendo, values_from = mean_score,
                names_prefix = "vasendo_")
  colnames(wide) <- c("sample", "group", "score_other", "score_vasendo")
  wide <- wide[!is.na(wide$score_vasendo) & !is.na(wide$score_other), ]
  do.call(rbind, lapply(GROUP_LEVELS, function(g) {
    d <- wide[wide$group == g, ]
    if (nrow(d) < 3 || length(unique(d$score_vasendo - d$score_other)) < 2) {
      return(data.frame(signature = sg, group = g, n_donor = nrow(d),
                        median_vasendo = NA_real_, median_other = NA_real_,
                        p_value = NA_real_, note = "供体数不足或无变异"))
    }
    w <- suppressWarnings(wilcox.test(d$score_vasendo, d$score_other, paired = TRUE))
    data.frame(signature = sg, group = g, n_donor = nrow(d),
               median_vasendo = median(d$score_vasendo),
               median_other   = median(d$score_other),
               p_value = w$p.value, note = "")
  }))
}))
pair_res <- pair_res %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
         significant = ifelse(!is.na(p_adj_BH) & p_adj_BH < 0.05, "*", ""))
write.csv(pair_res, file.path(OUTPUT_DIR, "04.vasendo_vs_others_paired_wilcox.csv"),
          row.names = FALSE)
cat("供体内 VasEndo vs 其他细胞 配对检验：\n"); print(pair_res)

# 图：供体层面 SMJDL_targets_noKE 评分箱线图，VasEndo 高亮
plot_df <- donor_score %>% filter(signature == "score_SMJDL_targets_noKE") %>%
  mutate(highlight = ifelse(celltype == "VasEndo", "VasEndo", "Other cell types"))
ct_order <- plot_df %>% group_by(celltype) %>%
  summarise(m = mean(mean_score), .groups = "drop") %>% arrange(desc(m)) %>% pull(celltype)
plot_df$celltype <- factor(plot_df$celltype, levels = ct_order)
p1 <- ggplot(plot_df, aes(x = celltype, y = mean_score, fill = highlight)) +
  geom_boxplot(width = 0.7, outlier.size = 0.6) +
  facet_wrap(~ group, ncol = 2) +
  scale_fill_manual(values = c("VasEndo" = "#e4a031", "Other cell types" = "#8CA3C3")) +
  labs(x = NULL, y = "SMJDL target signature score (UCell, KDR/ESR2 excluded)",
       fill = NULL,
       caption = "Each point = one donor x one cell type; paired Wilcoxon test within donors") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
p1
save_plot_both(p1, file.path(OUTPUT_DIR, "fig01_vasendo_signature_score"),
               width = 9, height = 6)

# -----------------------------------------------------------------------------
# 4. _summary.md
# -----------------------------------------------------------------------------
vas_rank <- rank_df %>% filter(celltype == "VasEndo")
rank_lines <- apply(vas_rank, 1, function(r) {
  sprintf("- %s：VasEndo 评分在 %d 个细胞类型中排名第 %s",
          gsub("score_", "", r["signature"]), n_distinct(rank_df$celltype), r["rank"])
})
pair_lines <- apply(pair_res, 1, function(r) {
  sprintf("- %s（%s组，n=%s 供体）：VasEndo 评分中位 %s vs 其他细胞 %s，配对 Wilcoxon P.adj=%s %s",
          r["signature"], r["group"], r["n_donor"],
          fmt(as.numeric(r["median_vasendo"])), fmt(as.numeric(r["median_other"])),
          fmt(as.numeric(r["p_adj_BH"])), r["significant"])
})
summary_lines <- c(
  "# 07_VasEndo_independent_evidence 结果摘要",
  "",
  sprintf("- 生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "- 目的：回应修改建议6，提供 VasEndo 核心地位的独立证据（不依赖 KDR 表达）",
  "",
  "## 输入与参数",
  sprintf("- Seurat 对象：%s", FILE_RDS),
  sprintf("- SMJDL 交集靶点 signature：%s（共 %d 个基因）", FILE_SIGNATURE, length(sig_all)),
  sprintf("- 主分析 signature 已剔除 KDR/ESR2（%d 个基因），避免循环论证；血管生成 signature %d 个基因（默认 %s）",
          length(sigs$SMJDL_targets_noKE), length(sigs$Angiogenesis),
          paste(sigs$Angiogenesis, collapse = ", ")),
  "- 评分方法：UCell（基于秩次，不依赖归一化方式）；统计单位=供体（配对 Wilcoxon，BH 校正）",
  "",
  "## 主要结果",
  "### VasEndo signature 评分排名",
  rank_lines,
  "",
  "### 供体内 VasEndo vs 其他细胞 配对检验",
  pair_lines,
  "",
  "## 输出文件清单",
  "- 01.signature_scores_per_cell.csv：逐细胞三个 signature 评分",
  "- 02.signature_score_by_donor_celltype.csv：供体×细胞类型平均评分",
  "- 03.celltype_signature_rank.csv：各细胞类型评分排名",
  "- 04.vasendo_vs_others_paired_wilcox.csv：供体内配对检验（主结果）",
  "- fig01_vasendo_signature_score.png/pdf",
  "",
  "## 结果解读与措辞建议（供回复审稿人参考）",
  "- 若剔除 KDR/ESR2 后 VasEndo 的 SMJDL 靶点 signature 仍显著高于其他细胞：可表述为“即使从 signature 中剔除 KDR/ESR2，VasEndo 的药物靶点富集评分仍在供体层面显著高于其他细胞类型，提示其作为关键细胞的地位不依赖于 KDR 表达本身”。",
  "- 结合 03_sc_donor_level_stats 的丰度结果与 CellChat/拟时序证据，关键细胞筛选依据是多维度的（丰度、靶点富集、通讯与轨迹特征），KDR 表达只是结果之一。",
  "",
  "## 局限性",
  "- signature 评分受基因集构成影响；血管生成基因集为文献常用基因，可按期刊要求替换并更新结果。",
  "- 细胞类型注释本身基于 marker 表达（ACKR1），与 signature 评分存在部分信息共享，已在回复中区分注释依据与筛选依据。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))

cat("\n分析完成，输出目录：", OUTPUT_DIR, "\n")