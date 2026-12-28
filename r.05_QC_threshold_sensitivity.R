# =============================================================================
# 05_QC_threshold_sensitivity.R
# 回应修改建议5（第1/2/4条）：QC阈值依据、细胞数核对、样本层面QC
#   核对发现：原流程 r.12_scqc.r 仅计算 percent.MT 并绘制质控图，未按任何
#   阈值过滤细胞（CreateSeuratObject min.cells=1, min.features=1）。
#   本脚本补充：
#     Part 1 样本层面QC表：每个样本的细胞数、nFeature/nCount/percent.MT
#             中位数及分布图（建议4）；
#     Part 2 线粒体阈值敏感性：统计 percent.MT<50%/<20%/<10% 及不过滤四种
#             情形下保留的细胞数/比例（总体+每样本+每细胞类型）（建议1）；
#     Part 3 细胞数核对：若原始 csv.gz 目录存在，统计过滤前每样本细胞数，
#             与当前对象逐一对比（建议2，用于核对正文的 81,602）；
#     Part 4 严格阈值影响评估：剔除 percent.MT>=20% 细胞后，重算供体层面
#             细胞类型比例与 KDR/ESR2 表达，与不过滤结果对比（敏感性分析，
#             不重跑聚类）。
# 输出：样本QC表、阈值敏感性表、细胞数核对表、阈值影响评估表、
#       2 张图（png 600dpi+pdf）、_summary.md
# 预计运行时间：约 2–5 分钟（Part 3 读取原始文件可能额外需几分钟）
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/05_QC_threshold_sensitivity"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
MT_THRESHOLDS  <- c(50, 20, 10)   # 线粒体比例阈值（%），另含“不过滤”对照
MT_IMPACT_CUT  <- 20              # Part 4 影响评估所用阈值
GROUP_LEVELS   <- c("Control", "DFU")
GROUP_COLORS   <- c("Control" = "#4c7780", "DFU" = "#e4a031")
GENES_FOCUS    <- c("KDR", "ESR2")
EXPECTED_TOTAL <- 81602           # 正文报告的细胞数，用于核对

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

# 供体层面细胞类型比例 + 组间Wilcoxon（与 03 脚本口径一致）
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
RAW_DIR  <- file.path(PROJECT_DIR, "12_scqc/GSE165816_RAW")   # 可选，用于Part 3
check_files(FILE_RDS)
merged <- readRDS(FILE_RDS)
meta <- merged@meta.data

need_cols <- c("sample", "group", "celltype", "percent.MT", "nFeature_RNA", "nCount_RNA")
miss_cols <- setdiff(need_cols, colnames(meta))
if (length(miss_cols) > 0) {
  stop(paste0("meta.data 缺少列：", paste(miss_cols, collapse = ", "),
              "；请确认读取的是 13_scRNAseq_Annotation 输出的对象"))
}
meta$group <- factor(meta$group, levels = GROUP_LEVELS)

# -----------------------------------------------------------------------------
# 2. Part 1：样本层面 QC 表与分布图（建议4）
# -----------------------------------------------------------------------------
sample_qc <- meta %>%
  group_by(sample, group) %>%
  summarise(n_cells = n(),
            median_nFeature  = median(nFeature_RNA),
            median_nCount    = median(nCount_RNA),
            median_percentMT = median(percent.MT),
            pct_MT_over_20   = mean(percent.MT >= 20) * 100,
            pct_MT_over_50   = mean(percent.MT >= 50) * 100,
            .groups = "drop") %>%
  arrange(group, sample)
write.csv(sample_qc, file.path(OUTPUT_DIR, "01.sample_qc_metrics.csv"), row.names = FALSE)
cat("样本层面QC表：\n"); print(sample_qc)

qc_long <- sample_qc %>%
  select(sample, group, median_nFeature, median_nCount, median_percentMT) %>%
  pivot_longer(cols = c(median_nFeature, median_nCount, median_percentMT),
               names_to = "metric", values_to = "value")
qc_long$metric <- factor(qc_long$metric,
                         levels = c("median_nFeature", "median_nCount", "median_percentMT"),
                         labels = c("Median nFeature_RNA", "Median nCount_RNA", "Median percent.MT (%)"))
p_qc <- ggplot(qc_long, aes(x = sample, y = value, fill = group)) +
  geom_col(width = 0.7) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = GROUP_COLORS) +
  labs(x = NULL, y = NULL, fill = "Group") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
        legend.position = "top")
p_qc
save_plot_both(p_qc, file.path(OUTPUT_DIR, "fig01_sample_qc_metrics"), width = 10, height = 9)

# -----------------------------------------------------------------------------
# 3. Part 2：线粒体阈值敏感性（建议1）
# -----------------------------------------------------------------------------
thr_all <- c(Inf, MT_THRESHOLDS)   # Inf 表示不过滤
sens_list <- lapply(thr_all, function(th) {
  keep <- meta$percent.MT < th
  per_sample <- meta %>%
    mutate(kept = keep) %>%
    group_by(sample, group) %>%
    summarise(n_kept = sum(kept), frac_kept = mean(kept), .groups = "drop")
  per_celltype <- meta %>%
    mutate(kept = keep) %>%
    group_by(celltype) %>%
    summarise(n_kept = sum(kept), frac_kept = mean(kept), .groups = "drop")
  list(
    threshold = ifelse(is.infinite(th), "no_filter", paste0("MT<", th, "%")),
    total_kept = sum(keep), frac_kept = mean(keep),
    per_sample = per_sample, per_celltype = per_celltype
  )
})
sens_overall <- do.call(rbind, lapply(sens_list, function(s) {
  data.frame(threshold = s$threshold, n_kept = s$total_kept,
             frac_kept = round(s$frac_kept, 4))
}))
write.csv(sens_overall, file.path(OUTPUT_DIR, "02.mt_threshold_sensitivity_overall.csv"),
          row.names = FALSE)
sens_sample <- do.call(rbind, lapply(sens_list, function(s) {
  data.frame(threshold = s$threshold, s$per_sample)
}))
write.csv(sens_sample, file.path(OUTPUT_DIR, "03.mt_threshold_sensitivity_by_sample.csv"),
          row.names = FALSE)
sens_celltype <- do.call(rbind, lapply(sens_list, function(s) {
  data.frame(threshold = s$threshold, s$per_celltype)
}))
write.csv(sens_celltype, file.path(OUTPUT_DIR, "04.mt_threshold_sensitivity_by_celltype.csv"),
          row.names = FALSE)
cat("阈值敏感性（总体）：\n"); print(sens_overall)

sens_sample$threshold <- factor(sens_sample$threshold,
                                levels = c("no_filter", paste0("MT<", MT_THRESHOLDS, "%")))
p_sens <- ggplot(sens_sample, aes(x = threshold, y = frac_kept, group = sample,
                                  color = group)) +
  geom_line(alpha = 0.6) + geom_point(size = 1.5) +
  scale_color_manual(values = GROUP_COLORS) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(x = "percent.MT threshold", y = "Fraction of cells retained",
       color = "Group") +
  theme_bw(base_size = 12) + theme(legend.position = "top")
p_sens
save_plot_both(p_sens, file.path(OUTPUT_DIR, "fig02_mt_threshold_sensitivity"),
               width = 7, height = 5)

# -----------------------------------------------------------------------------
# 4. Part 3：细胞数核对（建议2；RAW目录不存在则跳过并在summary注明）
# -----------------------------------------------------------------------------
raw_note <- ""
if (dir.exists(RAW_DIR)) {
  raw_files <- list.files(RAW_DIR, pattern = "\\.csv\\.gz$", full.names = TRUE)
  if (length(raw_files) > 0) {
    if (!requireNamespace("data.table", quietly = TRUE)) {
      stop("缺少R包：data.table（Part 3 需要），请安装后重跑；或注释掉 Part 3")
    }
    # 只读表头数列数：列数-1 ≈ 细胞数（第1列为基因ID，与 r.12 读取方式一致）
    raw_counts <- sapply(raw_files, function(f) {
      ncol(data.table::fread(f, nrows = 0)) - 1
    })
    # 样本名匹配：依次尝试"完整文件名(去后缀)/下划线第一段/最后一段"，取与
    # meta$sample 重合最多的一种，避免命名方式不一致导致全部对不上
    base <- sub("\\.csv\\.gz$", "", basename(raw_files))
    cands <- list(
      base,
      sapply(strsplit(base, "_"), `[`, 1),
      sapply(strsplit(base, "_"), function(x) x[length(x)])
    )
    hit <- sapply(cands, function(v) sum(v %in% unique(meta$sample)))
    raw_samples <- cands[[which.max(hit)]]
    if (max(hit) == 0) {
      warning("原始文件名与 meta$sample 完全对不上，Part 3 只输出原始细胞数，不做对比；请人工核对样本名")
    }
    raw_df <- data.frame(
      sample = raw_samples,
      n_cells_raw = as.integer(raw_counts)
    )
    cur_df <- meta %>% count(sample, name = "n_cells_current")
    check_df <- raw_df %>%
      left_join(cur_df, by = "sample") %>%
      mutate(n_removed = n_cells_raw - n_cells_current,
             removal_reason = ifelse(is.na(n_cells_current),
                                     "样本名未匹配，请人工核对",
                                     ifelse(n_removed == 0,
                                            "未过滤（原流程未设置硬阈值）",
                                            "见原流程")))
    write.csv(check_df, file.path(OUTPUT_DIR, "05.cellcount_check_raw_vs_current.csv"),
              row.names = FALSE)
    cat("细胞数核对：\n"); print(check_df)
    raw_note <- sprintf("过滤前总细胞数 %d，当前对象 %d，差值 %d",
                        sum(check_df$n_cells_raw),
                        sum(check_df$n_cells_current, na.rm = TRUE),
                        sum(check_df$n_removed, na.rm = TRUE))
    if (any(is.na(check_df$n_cells_current))) {
      raw_note <- paste0(raw_note, "；注意：有样本名未与对象匹配（NA），请人工核对")
    }
  } else {
    raw_note <- "RAW目录中未找到 csv.gz 文件，Part 3 跳过"
  }
} else {
  raw_note <- "未找到原始数据目录（12_scqc/GSE165816_RAW），Part 3 跳过"
}
cat(raw_note, "\n")

# -----------------------------------------------------------------------------
# 5. Part 4：严格阈值影响评估（剔除 percent.MT>=20% 后重算，不重跑聚类）
# -----------------------------------------------------------------------------
keep_strict <- meta$percent.MT < MT_IMPACT_CUT
meta_strict <- meta[keep_strict, , drop = FALSE]

ab_before <- abundance_wilcox(meta)
ab_after  <- abundance_wilcox(meta_strict)
impact_ab <- ab_before %>%
  select(celltype, p_before = p_value, fdr_before = p_adj_BH) %>%
  inner_join(ab_after %>%
               select(celltype, p_after = p_value, fdr_after = p_adj_BH),
             by = "celltype") %>%
  mutate(sig_before = ifelse(!is.na(fdr_before) & fdr_before < 0.05, "*", ""),
         sig_after  = ifelse(!is.na(fdr_after)  & fdr_after  < 0.05, "*", ""),
         conclusion_unchanged = sig_before == sig_after)
write.csv(impact_ab, file.path(OUTPUT_DIR, "06.mt20_impact_abundance_wilcox.csv"),
          row.names = FALSE)

# KDR/ESR2：供体×细胞类型平均表达，剔除前后 Spearman 相关
norm_dat <- tryCatch(GetAssayData(merged, assay = "RNA", layer = "data"),
                     error = function(e) GetAssayData(merged, assay = "RNA", slot = "data"))
genes_use <- intersect(GENES_FOCUS, rownames(norm_dat))
expr_by_donor <- function(meta_df, keep_cells) {
  do.call(rbind, lapply(genes_use, function(g) {
    v <- as.numeric(norm_dat[g, keep_cells])
    data.frame(gene = g, sample = meta_df$sample, group = meta_df$group,
               celltype = meta_df$celltype, expr = v) %>%
      group_by(gene, sample, group, celltype) %>%
      summarise(mean_expr = mean(expr), .groups = "drop")
  }))
}
ex_before <- expr_by_donor(meta, rep(TRUE, nrow(meta)))
expr_after <- expr_by_donor(meta_strict, keep_strict)
impact_gene <- ex_before %>%
  rename(expr_before = mean_expr) %>%
  inner_join(expr_after %>% rename(expr_after = mean_expr),
             by = c("gene", "sample", "group", "celltype")) %>%
  group_by(gene, celltype) %>%
  summarise(n_units = n(),
            spearman_cor = ifelse(n() >= 5 && sd(expr_before) > 0 && sd(expr_after) > 0,
                                  cor(expr_before, expr_after, method = "spearman"),
                                  NA_real_),
            .groups = "drop")
write.csv(impact_gene, file.path(OUTPUT_DIR, "07.mt20_impact_keygene_expr.csv"),
          row.names = FALSE)
cat("严格阈值影响评估完成\n")

# -----------------------------------------------------------------------------
# 6. _summary.md
# -----------------------------------------------------------------------------
total_cells <- nrow(meta)
consistency <- ifelse(total_cells == EXPECTED_TOTAL,
                      sprintf("与正文 %d 一致", EXPECTED_TOTAL),
                      sprintf("与正文 %d 不一致（差 %d），请修正正文数字",
                              EXPECTED_TOTAL, EXPECTED_TOTAL - total_cells))
sens_lines <- apply(sens_overall, 1, function(r) {
  sprintf("- %s：保留 %s 个细胞（%.1f%%）", r["threshold"], r["n_kept"],
          as.numeric(r["frac_kept"]) * 100)
})
ab_changed <- impact_ab$celltype[!impact_ab$conclusion_unchanged]
summary_lines <- c(
  "# 05_QC_threshold_sensitivity 结果摘要",
  "",
  sprintf("- 生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "- 目的：回应修改建议5（QC阈值依据、81,602细胞数核对、样本层面QC）",
  "",
  "## 核对结果",
  "- 原流程 r.12_scqc.r 仅计算 percent.MT 并绘制质控图，未按任何阈值过滤细胞（CreateSeuratObject min.cells=1, min.features=1）；若正文写有 percent.mt<50% 过滤，属文码不符，需修正表述",
  sprintf("- 当前对象细胞总数：%d（%s）", total_cells, consistency),
  sprintf("- %s", raw_note),
  "",
  "## 样本层面QC（详见 01.sample_qc_metrics.csv）",
  sprintf("- 样本数：%d（Control %d / DFU %d）",
          n_distinct(meta$sample),
          n_distinct(meta$sample[meta$group == "Control"]),
          n_distinct(meta$sample[meta$group == "DFU"])),
  sprintf("- 每样本细胞数：中位 %d（范围 %d–%d）",
          median(sample_qc$n_cells), min(sample_qc$n_cells), max(sample_qc$n_cells)),
  sprintf("- 每样本 percent.MT 中位数：中位 %.1f%%（范围 %.1f%%–%.1f%%）",
          median(sample_qc$median_percentMT), min(sample_qc$median_percentMT),
          max(sample_qc$median_percentMT)),
  "",
  "## 线粒体阈值敏感性（详见 02/03/04 表）",
  sens_lines,
  "",
  sprintf("## 严格阈值（MT<%d%%）影响评估", MT_IMPACT_CUT),
  sprintf("- 丰度检验结论（FDR<0.05 显著性）发生改变的细胞类型：%s",
          ifelse(length(ab_changed) > 0, paste(ab_changed, collapse = ", "), "无")),
  sprintf("- KDR/ESR2 供体层面平均表达剔除前后 Spearman 相关：详见 07.mt20_impact_keygene_expr.csv（越接近1影响越小）"),
  "",
  "## 输出文件清单",
  "- 01.sample_qc_metrics.csv：每样本细胞数与 nFeature/nCount/percent.MT 分布",
  "- 02/03/04.mt_threshold_sensitivity_*.csv：各阈值下保留细胞数（总体/每样本/每细胞类型）",
  "- 05.cellcount_check_raw_vs_current.csv：过滤前后每样本细胞数核对（若RAW目录可用）",
  "- 06.mt20_impact_abundance_wilcox.csv / 07.mt20_impact_keygene_expr.csv：严格阈值影响评估",
  "- fig01_sample_qc_metrics、fig02_mt_threshold_sensitivity（png+pdf）",
  "",
  "## 局限性",
  "- 阈值敏感性只统计保留/剔除的细胞数量与比例变化，未在严格阈值下重新降维聚类；如需完全重跑，工作量和结果变化需在正文中另行说明。",
  "- 原始计数核对依赖 csv.gz 第1列为基因ID的假设（与原读取代码一致）。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))

cat("\n分析完成，输出目录：", OUTPUT_DIR, "\n")