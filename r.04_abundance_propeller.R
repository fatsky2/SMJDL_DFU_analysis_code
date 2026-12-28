# =============================================================================
# 04_abundance_propeller.R
# 回应审稿意见4：细胞差异丰度分析补充专门的差异丰度方法
#   审稿人认为简单 Wilcoxon 未充分考虑个体间差异与单细胞数据的成分性，
#   建议按样本层面计算比例，或使用 Milo/scCODA/propeller 等专门方法。
#   本脚本：
#     Part 1 供体层面比例 + Wilcoxon（与 03_sc_donor_level_stats.R 口径一致，
#             此处重算以保证本脚本独立可跑），并补充效应量（均值差）及95% CI；
#     Part 2 propeller（speckle 包）差异丰度分析：样本层面比例经 asin
#             方差稳定化转换（适用于成分性数据）+ 经验贝叶斯稳健检验，
#             报告各组平均比例、比例倍数、P.Value 与 FDR；
#     Part 3 propeller 与 Wilcoxon 结果对照（方向与显著性是否一致），
#             评估结论稳健性。
# 输出：propeller 结果表、效应量与CI表、两法对照表、2 张图（png 600dpi+pdf）、
#       _summary.md
# 预计运行时间：约 1–5 分钟（propeller 不需要重新降维聚类）
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/04_abundance_propeller"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
GROUP_LEVELS <- c("Control", "DFU")
GROUP_COLORS <- c("Control" = "#4c7780", "DFU" = "#e4a031")  # 与原单细胞图配色一致
MIN_DONORS   <- 3                 # 每组至少供体数，不足则 Wilcoxon/t 检验跳过

# -----------------------------------------------------------------------------
# 0. 依赖包与工具函数
# -----------------------------------------------------------------------------
load_pkg <- function(pkgs, bioc = character(0)) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      if (p %in% bioc) {
        stop(sprintf("缺少R包：%s，请用 BiocManager::install(\"%s\") 安装后重跑", p, p))
      }
      stop(sprintf("缺少R包：%s，请先安装后重跑本脚本", p))
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}
load_pkg(c("Seurat", "speckle", "dplyr", "tidyr", "ggplot2"), bioc = "speckle")

check_files <- function(files) {
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) {
    stop(paste0("以下输入文件缺失，无法继续：\n  ",
                paste(missing, collapse = "\n  ")))
  }
  invisible(TRUE)
}

# 同时保存 pdf 与 png(600dpi)，与原分析 save_plots 的输出格式一致
save_plot_both <- function(plot_obj, file_base, width = 7.2, height = 4.8) {
  ggsave(paste0(file_base, ".pdf"), plot_obj, width = width, height = height)
  ggsave(paste0(file_base, ".png"), plot_obj, width = width, height = height,
         dpi = 600, bg = "white")
}

fmt <- function(x, digits = 3) ifelse(is.na(x), "NA", sprintf(paste0("%.", digits, "f"), x))

# -----------------------------------------------------------------------------
# 1. 读取注释好的 Seurat 对象（上游已保存，直接使用）
# -----------------------------------------------------------------------------
FILE_RDS <- file.path(PROJECT_DIR, "13_scRNAseq_Annotation/GSE165816_celltype.rds")
check_files(FILE_RDS)
merged <- readRDS(FILE_RDS)
meta <- merged@meta.data

need_cols <- c("sample", "group", "celltype")
miss_cols <- setdiff(need_cols, colnames(meta))
if (length(miss_cols) > 0) {
  stop(paste0("Seurat 对象 meta.data 缺少列：", paste(miss_cols, collapse = ", "),
              "；请确认读取的是 13_scRNAseq_Annotation 输出的注释后对象"))
}
meta$group <- factor(meta$group, levels = GROUP_LEVELS)

# 供体认定：与 03 脚本一致，一个 sample = 一名供体（如有 donor 列则以该列为准）
donor_hit <- which(tolower(colnames(meta)) %in% c("donor", "patient", "subject", "individual"))[1]
meta$donor <- if (!is.na(donor_hit)) meta[[colnames(meta)[donor_hit]]] else meta$sample
meta <- meta[!is.na(meta$celltype) & !is.na(meta$group) & !is.na(meta$donor), ]
cat(sprintf("共 %d 个细胞，%d 名供体（Control %d / DFU %d），%d 个细胞类型\n",
            nrow(meta), n_distinct(meta$donor),
            n_distinct(meta$donor[meta$group == "Control"]),
            n_distinct(meta$donor[meta$group == "DFU"]),
            n_distinct(meta$celltype)))

# -----------------------------------------------------------------------------
# 2. Part 1：供体层面比例 + Wilcoxon（重算，保证独立可跑）+ 效应量95%CI
# -----------------------------------------------------------------------------
abund <- meta %>%
  count(donor, group, celltype, name = "n_cells") %>%
  group_by(donor) %>%
  mutate(total_cells = sum(n_cells)) %>%
  ungroup() %>%
  complete(celltype, nesting(donor, group, total_cells),
           fill = list(n_cells = 0)) %>%
  mutate(prop = n_cells / total_cells)

wilcox_res <- abund %>%
  group_by(celltype) %>%
  group_modify(~ {
    d <- .x
    enough <- sum(d$group == "Control") >= MIN_DONORS &&
              sum(d$group == "DFU") >= MIN_DONORS
    p_val <- NA_real_; note <- ""
    if (!enough) {
      note <- "供体数不足，未检验"
    } else if (length(unique(d$prop)) < 2) {
      note <- "比例无变异，未检验"
    } else {
      p_val <- suppressWarnings(wilcox.test(prop ~ group, data = d))$p.value
    }
    tt <- tryCatch(t.test(prop ~ group, data = d), error = function(e) NULL)
    data.frame(
      median_prop_control = median(d$prop[d$group == "Control"]),
      median_prop_dfu     = median(d$prop[d$group == "DFU"]),
      wilcox_p            = p_val,
      mean_prop_control   = mean(d$prop[d$group == "Control"]),
      mean_prop_dfu       = mean(d$prop[d$group == "DFU"]),
      eff_diff_dfu_minus_control = ifelse(is.null(tt), NA_real_,
                                          diff(rev(tt$estimate))),
      eff_ci_low  = ifelse(is.null(tt), NA_real_, tt$conf.int[1]),
      eff_ci_high = ifelse(is.null(tt), NA_real_, tt$conf.int[2]),
      note = note, stringsAsFactors = FALSE
    )
  }) %>%
  ungroup() %>%
  mutate(wilcox_p_adj_BH = p.adjust(wilcox_p, method = "BH"),
         wilcox_sig = ifelse(!is.na(wilcox_p_adj_BH) & wilcox_p_adj_BH < 0.05, "*", "")) %>%
  arrange(wilcox_p)
write.csv(wilcox_res, file.path(OUTPUT_DIR, "01.wilcoxon_donor_level_with_effectCI.csv"),
          row.names = FALSE)
cat("供体层面 Wilcoxon + 效应量95%CI：\n"); print(wilcox_res)

# -----------------------------------------------------------------------------
# 3. Part 2：propeller 差异丰度分析（speckle 包）
#   asin 方差稳定化转换（适用于成分性比例数据）+ 经验贝叶斯稳健检验
# -----------------------------------------------------------------------------
pr <- speckle::propeller(clusters = meta$celltype,
                         sample   = meta$donor,
                         group    = meta$group,
                         transform = "asin",
                         robust   = TRUE)
pr$celltype <- rownames(pr)

# 组均值列名随分组名变化，按名字定位
pm_ctl <- grep(paste0("^PropMean\\.", GROUP_LEVELS[1], "$"), colnames(pr), value = TRUE)
pm_dfu <- grep(paste0("^PropMean\\.", GROUP_LEVELS[2], "$"), colnames(pr), value = TRUE)
if (length(pm_ctl) != 1 || length(pm_dfu) != 1) {
  stop(paste0("propeller 输出的 PropMean 列名与分组名不匹配，实际列为：",
              paste(colnames(pr), collapse = ", ")))
}
# 统计量/P值/FDR列名在不同版本间有差异，模糊匹配
pick_col <- function(pattern) {
  h <- grep(pattern, colnames(pr), ignore.case = TRUE, value = TRUE)
  ifelse(length(h) > 0, h[1], NA_character_)
}
stat_col <- pick_col("statistic|^F$")
p_col    <- pick_col("^P\\.Value|^P_value|^P\\.")
fdr_col  <- pick_col("^FDR|adj")
base_col <- pick_col("^BaselineProp")
if (is.na(p_col) || is.na(fdr_col)) {
  stop(paste0("无法在 propeller 输出中找到 P 值/FDR 列，实际列为：",
              paste(colnames(pr), collapse = ", ")))
}

propeller_res <- data.frame(
  celltype = pr$celltype,
  mean_prop_control = pr[[pm_ctl]],
  mean_prop_dfu     = pr[[pm_dfu]],
  log2_ratio_dfu_vs_control = log2(pr[[pm_dfu]] / pr[[pm_ctl]]),
  t_statistic = if (!is.na(stat_col)) pr[[stat_col]] else NA_real_,
  p_value = pr[[p_col]],
  fdr_BH  = pr[[fdr_col]],
  stringsAsFactors = FALSE
)
if (!is.na(base_col)) propeller_res$baseline_prop <- pr[[base_col]]
propeller_res <- propeller_res %>%
  mutate(propeller_sig = ifelse(!is.na(fdr_BH) & fdr_BH < 0.05, "*", "")) %>%
  arrange(p_value)
write.csv(propeller_res, file.path(OUTPUT_DIR, "02.propeller_results.csv"),
          row.names = FALSE)
cat("propeller 差异丰度结果：\n"); print(propeller_res)
# -----------------------------------------------------------------------------
# 4. Part 3：propeller 与 Wilcoxon 对照（方向与显著性一致性）
# -----------------------------------------------------------------------------
concord <- propeller_res %>%
  select(celltype, log2_ratio_dfu_vs_control, propeller_fdr = fdr_BH,
         propeller_sig) %>%
  inner_join(wilcox_res %>%
               select(celltype, median_prop_control, median_prop_dfu,
                      wilcox_p_adj = wilcox_p_adj_BH, wilcox_sig),
             by = "celltype") %>%
  mutate(
    direction_consistent = sign(log2_ratio_dfu_vs_control) ==
                           sign(median_prop_dfu - median_prop_control),
    both_significant = (propeller_sig == "*" & wilcox_sig == "*"),
    conclusion = case_when(
      direction_consistent & both_significant ~ "两法方向一致且均显著（稳健）",
      direction_consistent ~ "两法方向一致，显著性不完全一致（方向稳健）",
      TRUE ~ "两法方向不一致（该细胞类型结论需谨慎）"
    )
  )
write.csv(concord, file.path(OUTPUT_DIR, "03.propeller_vs_wilcoxon_concordance.csv"),
          row.names = FALSE)
cat("propeller 与 Wilcoxon 对照：\n"); print(concord)

# -----------------------------------------------------------------------------
# 5. 可视化（配色与原单细胞图一致）
# -----------------------------------------------------------------------------
# 图1：propeller 各细胞类型 log2(DFU/Control 比例)，* 为 FDR<0.05
plot_df <- propeller_res %>%
  mutate(direction = ifelse(log2_ratio_dfu_vs_control >= 0,
                            "Higher in DFU", "Lower in DFU"),
         celltype = factor(celltype,
                           levels = celltype[order(log2_ratio_dfu_vs_control)]))
p1 <- ggplot(plot_df, aes(x = celltype, y = log2_ratio_dfu_vs_control,
                          fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, color = "grey40") +
  geom_text(data = plot_df %>% filter(propeller_sig == "*"),
            aes(x = celltype,
                y = log2_ratio_dfu_vs_control +
                    0.08 * sign(log2_ratio_dfu_vs_control +
                                ifelse(log2_ratio_dfu_vs_control == 0, 1, 0)),
                label = "*"),
            inherit.aes = FALSE, size = 8, color = "red") +
  coord_flip() +
  scale_fill_manual(values = c("Higher in DFU" = "#e4a031",
                               "Lower in DFU"  = "#4c7780")) +
  labs(x = NULL, y = "log2(Proportion ratio, DFU / Control)", fill = NULL,
       caption = "propeller (speckle), asin transform, robust empirical Bayes; * FDR < 0.05") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top")
p1
save_plot_both(p1, file.path(OUTPUT_DIR, "01.propeller_log2ratio"), width = 8, height = 6)

# 图2：propeller 与 Wilcoxon 的 -log10(P) 一致性散点
cmp <- concord %>%
  mutate(neglog10_propeller = -log10(propeller_fdr),
         neglog10_wilcoxon  = -log10(wilcox_p_adj))
p2 <- ggplot(cmp, aes(x = neglog10_wilcoxon, y = neglog10_propeller,
                      label = celltype)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(size = 2.5, color = "#4c7780") +
  geom_text(vjust = -0.6, size = 3) +
  labs(x = "Donor-level Wilcoxon, -log10(BH-adjusted P)",
       y = "propeller, -log10(FDR)") +
  theme_bw(base_size = 12)
p2
save_plot_both(p2, file.path(OUTPUT_DIR, "02.propeller_vs_wilcoxon_scatter"),
               width = 6, height = 6)

# -----------------------------------------------------------------------------
# 6. _summary.md
# -----------------------------------------------------------------------------
sig_pr <- propeller_res$celltype[propeller_res$propeller_sig == "*"]
sig_wx <- wilcox_res$celltype[wilcox_res$wilcox_sig == "*"]
concord_lines <- apply(concord, 1, function(r) {
  sprintf("- %s：propeller FDR=%s，Wilcoxon P.adj=%s，%s",
          r["celltype"], fmt(as.numeric(r["propeller_fdr"])),
          fmt(as.numeric(r["wilcox_p_adj"])), r["conclusion"])
})
n_dir_consistent <- sum(concord$direction_consistent, na.rm = TRUE)

summary_lines <- c(
  "# 04_abundance_propeller 结果摘要",
  "",
  sprintf("- 生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "- 目的：回应审稿意见4，用专门的差异丰度方法 propeller 复核细胞丰度差异，并与供体层面 Wilcoxon 对照",
  "",
  "## 输入",
  sprintf("- Seurat 对象：%s（上游 13_scRNAseq_Annotation 输出，直接使用）", FILE_RDS),
  "- 统计单位：供体（一个 sample = 一名供体）",
  "",
  "## 样本与细胞",
  sprintf("- 供体数：Control %d / DFU %d；细胞总数 %d；细胞类型 %d 个",
          n_distinct(meta$donor[meta$group == "Control"]),
          n_distinct(meta$donor[meta$group == "DFU"]),
          nrow(meta), n_distinct(meta$celltype)),
  "",
  "## 关键参数",
  "- Wilcoxon：供体内细胞类型比例，组间 Wilcoxon，BH 校正；效应量为均值差（DFU−Control）及 t 检验 95% CI",
  "- propeller（speckle）：样本层面比例，asin 方差稳定化转换（适用于成分性数据），robust=TRUE 经验贝叶斯检验，FDR（BH）校正",
  "",
  "## 主要结果",
  sprintf("- propeller 显著（FDR<0.05）的细胞类型：%s",
          ifelse(length(sig_pr) > 0, paste(sig_pr, collapse = ", "), "无")),
  sprintf("- Wilcoxon 显著（P.adj<0.05）的细胞类型：%s",
          ifelse(length(sig_wx) > 0, paste(sig_wx, collapse = ", "), "无")),
  sprintf("- 两法方向一致的细胞类型：%d / %d", n_dir_consistent, nrow(concord)),
  "",
  "### 逐细胞类型对照",
  concord_lines,
  "",
  "## 输出文件清单",
  "- 01.wilcoxon_donor_level_with_effectCI.csv：供体层面 Wilcoxon + 效应量（均值差）95%CI",
  "- 02.propeller_results.csv：propeller 各细胞类型平均比例、log2比例倍数、P 与 FDR",
  "- 03.propeller_vs_wilcoxon_concordance.csv：两法方向与显著性对照",
  "- 01.propeller_log2ratio.png/pdf：propeller log2(DFU/Control) 条形图（* FDR<0.05）",
  "- 02.propeller_vs_wilcoxon_scatter.png/pdf：两法 -log10(P) 一致性散点图",
  "",
  "## 结果解读与措辞建议（供回复审稿人参考）",
  "- 若两法方向一致且显著性吻合：可表述为“propeller 与供体层面 Wilcoxon 结果方向一致，提示丰度差异结论不依赖于具体统计方法”。",
  "- 若两法均不显著：表述为“两种方法均未发现校正后显著的丰度差异，原丰度结果按描述性展示”。",
  "- propeller 在样本层面对比例建模并考虑成分性，统计单位为供体，已回应审稿人对个体间差异与成分性的关切。",
  "",
  "## 局限性",
  "- 供体数有限（每组见上），两种方法的检验效能均有限，建议以效应方向与两法一致性为主要依据。",
  "- propeller 对比例的 asin 转换为近似处理；极端小比例的稀有细胞类型估计不稳定，相关结果需谨慎解读。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))

cat("\n分析完成，输出目录：", OUTPUT_DIR, "\n")