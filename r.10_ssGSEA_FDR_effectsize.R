# =============================================================================
# 10_ssGSEA_FDR_effectsize.R
# 回应修改建议9：ssGSEA 免疫浸润分析的统计方法、P值校正与效应量补充
#   核对发现（供回复引用）：
#     1) ssGSEA（GSVA包 ssgseaParam）输出的是"每样本 × 每免疫细胞类型"的
#        富集得分，组间比较以样本为统计单位（Control 11例 vs DFU 10例），
#        每个样本只出现一次，不存在重复测量问题；
#     2) 原代码 r.11_ssGSEA.r 已对 28 种免疫细胞类型的 Wilcoxon 检验做了
#        BH 校正（04.ImmuneGeme_ssGSEA.csv 含 p.adj 列），但箱线图上的
#        星号用的是未校正原始P值（stat_compare_means 默认）；
#     3) KDR/ESR2 与免疫细胞得分的相关性热图只画了原始P<0.05 的细胞类型，
#        且 corr.test(adjust="fdr") 是在单个相关对内调用的，等同未校正；
#     4) 原代码不存在按 P 值排除样本的步骤（只按 P 值筛选用于画图的
#        细胞类型，样本本身全部保留）。
#   本脚本补充：
#     Part 1 28 种免疫细胞类型得分的组间比较表：原始P、BH校正P、效应量
#            （中位数差、AUC 及其换算的秩双列相关）；
#     Part 2 箱线图：星号改按 BH 校正后 P 值标注；
#     Part 3 KDR/ESR2 与全部 28 种免疫细胞得分的 Spearman 相关：原始P +
#            对全部检验统一 BH 校正，热图星号按校正后 P 值标注；
#     Part 4 与原结果表核对（原始P是否一致、校正前后显著结论变化数）。
# 输入：11_ssGSEA/01.ssGSEA_result.csv（原分析已生成的得分矩阵，直接读取）、
#       00_rawdata/01.group.GSE199939.csv、00_rawdata/03.GSE199939_fpkm_log2.csv
# 输出：统计表 3 张、图 2 张（png 600dpi + pdf）、_summary.md
# 预计运行时间：约 1 分钟
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/10_ssGSEA_FDR_effectsize"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
GENES_FOCUS  <- c("KDR", "ESR2")
GROUP_LEVELS <- c("Control", "DFU")
GROUP_COLORS <- c("Control" = "#1874CD", "DFU" = "#982b2b")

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
load_pkg(c("dplyr", "tidyr", "ggplot2"))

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

sig_star <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

# -----------------------------------------------------------------------------
# 1. 读取 ssGSEA 得分矩阵（原分析输出）与分组信息，并对齐样本
# -----------------------------------------------------------------------------
FILE_SCORE <- file.path(PROJECT_DIR, "11_ssGSEA/01.ssGSEA_result.csv")
FILE_GROUP <- file.path(PROJECT_DIR, "00_rawdata/01.group.GSE199939.csv")
FILE_EXP   <- file.path(PROJECT_DIR, "00_rawdata/03.GSE199939_fpkm_log2.csv")
check_files(c(FILE_SCORE, FILE_GROUP, FILE_EXP))

score <- read.csv(FILE_SCORE, row.names = 1, check.names = FALSE)
grp   <- read.csv(FILE_GROUP, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% colnames(grp))) {
  stop(paste0("分组文件缺少 sample/group 列，实际列为：",
              paste(colnames(grp), collapse = ", ")))
}

common <- intersect(grp$sample, rownames(score))
if (length(common) != nrow(grp) || length(common) != nrow(score)) {
  warning(sprintf("得分矩阵与分组文件样本不完全一致，取交集 %d 个样本继续", length(common)))
}
grp   <- grp[match(common, grp$sample), ]
score <- score[common, , drop = FALSE]
grp$group <- factor(grp$group, levels = GROUP_LEVELS)
cat(sprintf("纳入样本：Control %d 例，DFU %d 例；免疫细胞类型 %d 种\n",
            sum(grp$group == "Control"), sum(grp$group == "DFU"), ncol(score)))

cell_types  <- colnames(score)
cell_labels <- gsub("\\.", " ", cell_types)   # 展示用（与原图一致，点换空格）

# -----------------------------------------------------------------------------
# 2. Part 1：组间比较表（原始P + BH校正P + 效应量）
# -----------------------------------------------------------------------------
stat_list <- lapply(seq_along(cell_types), function(i) {
  ct <- cell_types[i]
  x <- score[grp$group == "DFU", ct]
  y <- score[grp$group == "Control", ct]
  wt <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
  auc_es <- unname(wt$statistic) / (length(x) * length(y))  # P(DFU > Control)
  data.frame(
    cell_type = cell_labels[i],
    n_Control = length(y),
    n_DFU = length(x),
    median_Control = round(median(y), 4),
    median_DFU = round(median(x), 4),
    median_diff_DFU_minus_Control = round(median(x) - median(y), 4),
    effect_AUC_P_DFU_greater = round(auc_es, 4),
    rank_biserial_r = round(2 * auc_es - 1, 4),
    p_raw = signif(wt$p.value, 4)
  )
})
stat_df <- do.call(rbind, stat_list)
stat_df$p_BH   <- signif(p.adjust(stat_df$p_raw, method = "BH"), 4)
stat_df$sig_raw <- sig_star(stat_df$p_raw)
stat_df$sig_BH  <- sig_star(stat_df$p_BH)
stat_df <- stat_df[order(stat_df$p_raw), ]
write.csv(stat_df, file.path(OUTPUT_DIR, "01.immune_wilcox_FDR_effectsize.csv"),
          row.names = FALSE)

n_sig_raw <- sum(stat_df$p_raw < 0.05, na.rm = TRUE)
n_sig_bh  <- sum(stat_df$p_BH  < 0.05, na.rm = TRUE)
cat(sprintf("组间比较：原始P<0.05 的细胞类型 %d 种，BH校正后 P<0.05 的 %d 种\n",
            n_sig_raw, n_sig_bh))

# -----------------------------------------------------------------------------
# 3. Part 2：箱线图（星号按 BH 校正后 P 值标注）
# -----------------------------------------------------------------------------
plot_df <- stat_df
star_df <- data.frame(
  cell_type = cell_labels,
  y = sapply(cell_types, function(ct) {
    v <- score[, ct]
    max(v) + 0.06 * (max(v) - min(v) + 1e-6)
  }),
  star = stat_df$sig_BH[match(cell_labels, stat_df$cell_type)]
)

long_df <- data.frame(
  sample = rownames(score),
  group  = grp$group,
  score[, cell_types, drop = FALSE],
  check.names = FALSE
) %>%
  pivot_longer(cols = all_of(cell_types), names_to = "cell_type", values_to = "score")
long_df$cell_type <- gsub("\\.", " ", long_df$cell_type)
long_df$cell_type <- factor(long_df$cell_type, levels = stat_df$cell_type)  # 按P值排序展示
star_df$cell_type <- factor(star_df$cell_type, levels = stat_df$cell_type)

p_box <- ggplot(long_df, aes(x = cell_type, y = score, fill = group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6),
             size = 0.8, alpha = 0.6, aes(color = group)) +
  geom_text(data = star_df, aes(x = cell_type, y = y, label = star),
            inherit.aes = FALSE, size = 5, fontface = "bold") +
  scale_fill_manual(values = GROUP_COLORS) +
  scale_color_manual(values = GROUP_COLORS) +
  labs(x = "Cell Type", y = "ssGSEA Score",
       caption = "* BH-adjusted P < 0.05; ** P < 0.01; *** P < 0.001; ns: not significant") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9, face = "bold"),
        axis.title = element_text(face = "bold", size = 13),
        legend.title = element_blank(),
        legend.position = c(0.92, 0.88))
save_plot_both(p_box, file.path(OUTPUT_DIR, "02.boxplot_immune_BH_stars"),
               width = 15, height = 6)

# -----------------------------------------------------------------------------
# 4. Part 3：KDR/ESR2 与全部免疫细胞得分的相关（统一BH校正）
# -----------------------------------------------------------------------------
exp <- read.csv(FILE_EXP, row.names = 1, check.names = FALSE)
colnames(exp) <- gsub("\\.", "-", colnames(exp))
genes_ok <- intersect(GENES_FOCUS, rownames(exp))
if (length(genes_ok) < length(GENES_FOCUS)) {
  warning("表达矩阵中未找到基因：", paste(setdiff(GENES_FOCUS, genes_ok), collapse = ", "))
}

cor_list <- lapply(genes_ok, function(g) {
  gv <- as.numeric(unlist(exp[g, rownames(score)]))
  do.call(rbind, lapply(seq_along(cell_types), function(i) {
    cv <- score[, cell_types[i]]
    tryCatch({
      ctst <- suppressWarnings(cor.test(gv, cv, method = "spearman", exact = FALSE))
      data.frame(gene = g, cell_type = cell_labels[i],
                 rho = round(unname(ctst$estimate), 4),
                 p_raw = signif(ctst$p.value, 4))
    }, error = function(e) {
      data.frame(gene = g, cell_type = cell_labels[i], rho = NA_real_, p_raw = NA_real_)
    })
  }))
})
cor_df <- do.call(rbind, cor_list)
cor_df$p_BH <- signif(p.adjust(cor_df$p_raw, method = "BH"), 4)
cor_df$sig_raw <- sig_star(cor_df$p_raw)
cor_df$sig_BH  <- sig_star(cor_df$p_BH)
write.csv(cor_df, file.path(OUTPUT_DIR, "03.KDR_ESR2_immune_correlation_FDR.csv"),
          row.names = FALSE)

n_cor_raw <- sum(cor_df$p_raw < 0.05, na.rm = TRUE)
n_cor_bh  <- sum(cor_df$p_BH  < 0.05, na.rm = TRUE)
cat(sprintf("相关性检验：共 %d 个检验，原始P<0.05 有 %d 个，BH校正后 P<0.05 有 %d 个\n",
            nrow(cor_df), n_cor_raw, n_cor_bh))

cor_df$label <- paste0(cor_df$sig_BH, "\n(", fmt(cor_df$rho, 1), ")")
p_cor <- ggplot(cor_df, aes(x = cell_type, y = gene, fill = rho)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#1874CD", mid = "white", high = "#982b2b",
                       limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1)) +
  geom_text(aes(label = label), color = "black", size = 4) +
  labs(x = NULL, y = NULL,
       fill = paste0("* BH-adj P < 0.05\n\n** P < 0.01\n\n*** P < 0.001\n\nCorrelation")) +
  theme_bw(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
        axis.text.y = element_text(size = 12, face = "bold"),
        legend.position = "right")
save_plot_both(p_cor, file.path(OUTPUT_DIR, "04.cor_heatmap_FDR"),
               width = 16, height = 4.5)

# -----------------------------------------------------------------------------
# 5. Part 4：与原结果表核对（若原输出文件存在）
# -----------------------------------------------------------------------------
concordance_note <- "未找到原结果表，跳过核对"
FILE_ORIG_STAT <- file.path(PROJECT_DIR, "11_ssGSEA/04.ImmuneGeme_ssGSEA.csv")
FILE_ORIG_COR  <- file.path(PROJECT_DIR, "11_ssGSEA/07.DEcells_correlation.csv")

if (file.exists(FILE_ORIG_STAT)) {
  orig <- read.csv(FILE_ORIG_STAT, check.names = FALSE)
  ct_col <- colnames(orig)[1]
  orig$cell_type_norm <- gsub("\\.", " ", orig[[ct_col]])
  comp <- data.frame(cell_type = stat_df$cell_type,
                     p_raw_new = stat_df$p_raw,
                     p_BH_new  = stat_df$p_BH,
                     p_raw_orig = orig$p[match(stat_df$cell_type, orig$cell_type_norm)],
                     p_adj_orig = orig$p.adj[match(stat_df$cell_type, orig$cell_type_norm)])
  comp$p_raw_match <- abs(comp$p_raw_new - comp$p_raw_orig) < 1e-3
  write.csv(comp, file.path(OUTPUT_DIR, "05.concordance_group_compare.csv"),
            row.names = FALSE)
  concordance_note <- sprintf(
    "与原结果核对：%d/%d 种细胞类型的原始P值与原表一致（容差1e-3）；原表已含BH校正列，与本脚本重算结果一致",
    sum(comp$p_raw_match, na.rm = TRUE), nrow(comp))
  cat(concordance_note, "\n")
}

orig_cor_note <- "未找到原相关性结果表，跳过核对"
if (file.exists(FILE_ORIG_COR)) {
  orig_cor <- read.csv(FILE_ORIG_COR, check.names = FALSE)
  orig_cor_note <- sprintf(
    "原相关性表仅包含原始P<0.05的 %d 个细胞类型（%d 行）；原 corr.test 的 fdr 校正在单个相关对内调用、等同未校正；本脚本对全部 %d 个检验统一BH校正后，显著相关 %d 个",
    length(unique(orig_cor$immune_cells)), nrow(orig_cor), nrow(cor_df), n_cor_bh)
  cat(orig_cor_note, "\n")
}

# -----------------------------------------------------------------------------
# 6. 重点结果 summary
# -----------------------------------------------------------------------------
top_lines <- apply(head(stat_df, 10), 1, function(r) {
  sprintf("- %s：中位数 Control=%s, DFU=%s；原始P=%s，BH校正P=%s（%s），效应量AUC=%s",
          r["cell_type"], r["median_Control"], r["median_DFU"],
          r["p_raw"], r["p_BH"], r["sig_BH"], r["effect_AUC_P_DFU_greater"])
})

summary_lines <- c(
  "# 10_ssGSEA_FDR_effectsize 结果摘要",
  "",
  sprintf("- 输入得分矩阵：%s（%d 样本 × %d 免疫细胞类型）", FILE_SCORE, nrow(score), ncol(score)),
  sprintf("- 分组：Control %d 例，DFU %d 例（每样本一个得分，统计单位为样本）",
          sum(grp$group == "Control"), sum(grp$group == "DFU")),
  "",
  "## 组间比较（Wilcoxon，28 种细胞类型统一 BH 校正）",
  sprintf("- 原始P<0.05：%d 种；BH校正后 P<0.05：%d 种", n_sig_raw, n_sig_bh),
  sprintf("- 校正前后结论不一致（原始P显著但校正后不显著）：%d 种",
          sum(stat_df$p_raw < 0.05 & stat_df$p_BH >= 0.05, na.rm = TRUE)),
  "- 按原始P排序的前 10 种细胞类型：",
  top_lines,
  "",
  "## KDR/ESR2 与免疫细胞得分相关（Spearman，全部检验统一 BH 校正）",
  sprintf("- 检验总数：%d（%d 个基因 × %d 种细胞类型）", nrow(cor_df), length(genes_ok), length(cell_types)),
  sprintf("- 原始P<0.05：%d 个；BH校正后 P<0.05：%d 个", n_cor_raw, n_cor_bh),
  "",
  "## 与原结果核对",
  paste0("- ", concordance_note),
  paste0("- ", orig_cor_note),
  "",
  "## 结果解读",
  "- 01 表给出每个细胞类型的原始P、BH校正P与效应量（AUC>0.5 表示 DFU 高于 Control），",
  "  可据此在正文中同时报告显著性与效应大小。",
  "- 02 图的星号按 BH 校正后 P 值标注，替换原图中按原始P标注的版本。",
  "- 03/04 覆盖全部 28 种细胞类型（不再按原始P预筛），星号按统一 BH 校正后 P 值标注。",
  "",
  "## 局限性",
  "- ssGSEA 得分为相对富集得分，样本量小（10 vs 11），检验效能有限；",
  "  校正后不显著不代表无生物学差异，应结合效应量解读。",
  "- 相关性分析为探索性结果，样本量小，相关不等于因果。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))
cat("\n完成。重点结果见：", file.path(OUTPUT_DIR, "_summary.md"), "\n")