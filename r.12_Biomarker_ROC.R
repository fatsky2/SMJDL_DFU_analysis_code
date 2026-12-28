# =============================================================================
# 12_Biomarker_ROC.R
# 回应修改建议14：KDR/ESR2 诊断效能的 ROC 曲线补充 95% 置信区间
#   核对发现（供回复引用）：
#     - 原代码 r.08_Exp_val.r 计算 ROC 时已开启 ci=TRUE，但图例中的 AUC 为
#       手工写死的数值（训练集 0.818/0.873，测试集 0.944/0.944），未标注
#       置信区间，也未报告最佳截断值对应的敏感度/特异度。
#   本脚本补充：
#     Part 1 训练集（GSE199939）与验证集（GSE80178）中 KDR、ESR2 及
#            两基因联合评分的 ROC：AUC 及 95% CI（DeLong 法），
#            图例动态标注 "AUC = x.xxx (95% CI: x.xxx-x.xxx)"；
#     Part 2 Youden 指数最佳截断值及对应敏感度、特异度，汇总成表；
#     Part 3 两数据集中 KDR/ESR2 表达箱线图（Wilcoxon 检验）。
#   注：联合评分在每个数据集内部拟合（in-dataset fit），为表观效能，
#       仅供参考；无偏估计见 01_ML_stability_nestedCV.R 的嵌套交叉验证。
# 输入：00_rawdata/03.GSE199939_fpkm_log2.csv、00_rawdata/01.group.GSE199939.csv、
#       00_rawdata/02.dat.GSE80178.csv、00_rawdata/02.group.GSE80178.csv
# 输出：ROC 指标表 1 张、ROC 图 2 张（图例含95%CI）、表达箱线图 2 张
#       （png 600dpi + pdf）、_summary.md
# 预计运行时间：约 1 分钟
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/12_Biomarker_ROC" 
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
GENES        <- c("KDR", "ESR2")
GENE_COLORS  <- c("KDR" = "steelblue", "ESR2" = "goldenrod1", "Combined" = "#982b2b")
GROUP_LEVELS <- c("Control", "DFU")
GROUP_COLORS <- c("Control" = "#00488BFF", "DFU" = "#ED0000FF")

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
load_pkg(c("pROC", "ggplot2", "ggpubr", "tidyr", "dplyr"))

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

# ROC + DeLong 95%CI + Youden 最佳截断，返回指标与图例标签
roc_with_ci <- function(response, predictor, label) {
  r <- pROC::roc(response, predictor, levels = GROUP_LEVELS,
                 direction = "auto", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))   # c(low, auc, high)
  best <- pROC::coords(r, "best", best.method = "youden",
                       ret = c("threshold", "sensitivity", "specificity"),
                       transpose = FALSE)
  if (is.null(dim(best))) best <- t(as.matrix(best))
  list(
    roc = r,
    metrics = data.frame(
      predictor  = label,
      direction_detected = r$direction,
      AUC        = round(ci[2], 4),
      CI95_low   = round(ci[1], 4),
      CI95_high  = round(ci[3], 4),
      best_cutoff = signif(best[1, "threshold"], 4),
      sensitivity = round(best[1, "sensitivity"], 4),
      specificity = round(best[1, "specificity"], 4)
    ),
    legend_label = sprintf("%s: AUC = %.3f (95%% CI: %.3f-%.3f)",
                           label, ci[2], ci[1], ci[3])
  )
}

# -----------------------------------------------------------------------------
# 1. 读取数据并构建分析数据框
# -----------------------------------------------------------------------------
FILE_TRAIN_EXP <- file.path(PROJECT_DIR, "00_rawdata/03.GSE199939_fpkm_log2.csv")
FILE_TRAIN_GRP <- file.path(PROJECT_DIR, "00_rawdata/01.group.GSE199939.csv")
FILE_TEST_EXP  <- file.path(PROJECT_DIR, "00_rawdata/02.dat.GSE80178.csv")
FILE_TEST_GRP  <- file.path(PROJECT_DIR, "00_rawdata/02.group.GSE80178.csv")
check_files(c(FILE_TRAIN_EXP, FILE_TRAIN_GRP, FILE_TEST_EXP, FILE_TEST_GRP))

build_df <- function(file_exp, file_grp, ds_name) {
  exp <- read.csv(file_exp, row.names = 1, check.names = FALSE)
  grp <- read.csv(file_grp, stringsAsFactors = FALSE)
  genes_ok <- intersect(GENES, rownames(exp))
  if (length(genes_ok) < length(GENES)) {
    warning(sprintf("%s 中未找到基因：%s", ds_name,
                    paste(setdiff(GENES, genes_ok), collapse = ", ")))
  }
  if (length(genes_ok) == 0) stop(sprintf("%s 中 KDR/ESR2 均不存在，无法分析", ds_name))
  df <- as.data.frame(t(exp[genes_ok, , drop = FALSE]))
  if ("sample" %in% colnames(grp) && all(grp$sample %in% rownames(df))) {
    df$group <- factor(grp$group[match(rownames(df), grp$sample)], levels = GROUP_LEVELS)
  } else {
    warning(sprintf("%s 分组文件无 sample 列或样本名不匹配，按行顺序对应（与原代码一致）", ds_name))
    df$group <- factor(grp$group[seq_len(nrow(df))], levels = GROUP_LEVELS)
  }
  df <- df[!is.na(df$group), , drop = FALSE]
  cat(sprintf("%s：Control %d 例，DFU %d 例，可用基因 %s\n",
              ds_name, sum(df$group == "Control"), sum(df$group == "DFU"),
              paste(genes_ok, collapse = ", ")))
  df
}

df_train <- build_df(FILE_TRAIN_EXP, FILE_TRAIN_GRP, "GSE199939(Training)")
df_test  <- build_df(FILE_TEST_EXP,  FILE_TEST_GRP,  "GSE80178(Testing)")

# -----------------------------------------------------------------------------
# 2. Part 1/2：ROC 分析（单基因 + 联合评分）与指标表
# -----------------------------------------------------------------------------
run_roc_set <- function(df, ds_name) {
  genes_ok <- intersect(GENES, colnames(df))
  results <- lapply(genes_ok, function(g) roc_with_ci(df$group, df[[g]], g))
  names(results) <- genes_ok
  # 联合评分（数据集内拟合，表观效能）
  if (length(genes_ok) == length(GENES)) {
    fit <- glm(group ~ KDR + ESR2, data = df, family = binomial)
    comb_score <- as.numeric(predict(fit, type = "response"))
    results[["Combined"]] <- roc_with_ci(df$group, comb_score, "Combined (KDR+ESR2, in-dataset fit)")
  }
  metrics <- do.call(rbind, lapply(results, function(x) x$metrics))
  metrics <- data.frame(dataset = ds_name,
                        n_Control = sum(df$group == "Control"),
                        n_DFU = sum(df$group == "DFU"),
                        metrics, row.names = NULL)
  list(results = results, metrics = metrics)
}

train_res <- run_roc_set(df_train, "GSE199939_Training")
test_res  <- run_roc_set(df_test,  "GSE80178_Testing")
metrics_all <- rbind(train_res$metrics, test_res$metrics)
write.csv(metrics_all, file.path(OUTPUT_DIR, "01.ROC_metrics_with_CI.csv"), row.names = FALSE)
print(metrics_all)

# ROC 图（图例动态标注 AUC 与 95%CI）
plot_roc_set <- function(res_list, main, file_base) {
  cols <- c(GENE_COLORS[intersect(GENES, names(res_list))])
  if ("Combined" %in% names(res_list)) cols <- c(cols, "Combined" = GENE_COLORS["Combined"])
  labels <- sapply(res_list, function(x) x$legend_label)
  pdf(paste0(file_base, ".pdf"), width = 6, height = 6, useDingbats = FALSE)
  plot(res_list[[1]]$roc, col = cols[1], main = main, lwd = 1.5, legacy.axes = TRUE)
  for (i in seq_along(res_list)[-1]) {
    lines(res_list[[i]]$roc, col = cols[i], lwd = 1.5)
  }
  legend("bottomright", legend = labels, col = cols, lwd = 1.5, cex = 0.85)
  dev.off()
  png(paste0(file_base, ".png"), width = 2400, height = 2400, res = 600)
  plot(res_list[[1]]$roc, col = cols[1], main = main, lwd = 1.5, legacy.axes = TRUE)
  for (i in seq_along(res_list)[-1]) {
    lines(res_list[[i]]$roc, col = cols[i], lwd = 1.5)
  }
  legend("bottomright", legend = labels, col = cols, lwd = 1.5, cex = 0.85)
  dev.off()
}
plot_roc_set(train_res$results, "ROC Curves for Control and DFU (Training)",
             file.path(OUTPUT_DIR, "02.ROC_training_CI"))
plot_roc_set(test_res$results, "ROC Curves for Control and DFU (Testing)",
             file.path(OUTPUT_DIR, "03.ROC_testing_CI"))

# -----------------------------------------------------------------------------
# 3. Part 3：表达箱线图
# -----------------------------------------------------------------------------
plot_exp <- function(df, ds_label, file_base) {
  df_long <- df %>%
    pivot_longer(cols = intersect(GENES, colnames(df)),
                 names_to = "gene", values_to = "expression") %>%
    filter(!is.na(expression))
  p <- ggboxplot(df_long, x = "group", y = "expression", fill = "group",
                 palette = GROUP_COLORS, width = 0.5, alpha = 0.5,
                 color = "group", add = "jitter",
                 bxp.errorbar = TRUE, bxp.errorbar.width = 0.2,
                 ylab = paste0("Relative expression (", ds_label, ")")) +
    rremove("xlab") +
    stat_compare_means(aes(group = group), label = "p.signif", method = "wilcox.test") +
    facet_wrap(~gene, scales = "free", nrow = 1) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot_both(p, file_base, width = 6, height = 5)
}
plot_exp(df_train, "Training Set", file.path(OUTPUT_DIR, "04.training_expplot"))
plot_exp(df_test,  "Testing Set",  file.path(OUTPUT_DIR, "05.testing_expplot"))

# -----------------------------------------------------------------------------
# 4. 重点结果 summary
# -----------------------------------------------------------------------------
metric_lines <- apply(metrics_all, 1, function(r) {
  sprintf("- %s | %s：AUC = %s (95%% CI: %s-%s)，最佳截断值 %s，敏感度 %s，特异度 %s",
          r["dataset"], r["predictor"], r["AUC"], r["CI95_low"], r["CI95_high"],
          r["best_cutoff"], r["sensitivity"], r["specificity"])
})

summary_lines <- c(
  "# 12_Biomarker_ROC 结果摘要",
  "",
  sprintf("- 训练集 GSE199939：Control %d 例，DFU %d 例",
          sum(df_train$group == "Control"), sum(df_train$group == "DFU")),
  sprintf("- 验证集 GSE80178：Control %d 例，DFU %d 例",
          sum(df_test$group == "Control"), sum(df_test$group == "DFU")),
  "",
  "## ROC 指标（AUC 95%CI 为 DeLong 法，截断值按 Youden 指数）",
  metric_lines,
  "",
  "## 结果解读",
  "- 02/03 图图例已动态标注各预测因子的 AUC 及 95%CI，替换原手工写死数值的版本。",
  "- 联合评分（Combined）为数据集内拟合的表观效能，存在过拟合偏倚，仅供参考；",
  "  模型无偏效能以 01_ML_stability_nestedCV.R 的嵌套交叉验证结果为准。",
  "",
  "## 局限性",
  "- 样本量小（尤其验证集），CI 较宽，解读时以区间为准而非点估计。",
  "- 训练集与验证集平台不同（GSE199939 为 RNA-seq，GSE80178 为芯片 GPL16686），",
  "  截断值不可跨平台直接套用。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))
cat("\n完成。重点结果见：", file.path(OUTPUT_DIR, "_summary.md"), "\n")