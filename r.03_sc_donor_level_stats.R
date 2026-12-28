# =============================================================================
# 03_sc_donor_level_stats.R
# 回应修改建议3：单细胞分析的统计单位改为供体（donor/sample），避免假重复
#   原分析中细胞丰度已按样本汇总比较（r.14），但 KDR/ESR2 在细胞类型内的
#   差异表达以单个细胞为独立重复做 Wilcoxon（r.15），存在假重复问题。
#   本脚本不重跑上游流程，直接读取注释好的 Seurat 对象，补充：
#     Part 1 供体层面信息汇总：每组供体数、每例供体细胞数、配对关系、
#             原流程过滤标准（供 Methods 修改）。
#     Part 2 细胞丰度按供体汇总后比较：各供体内细胞类型比例，组间
#             Wilcoxon 检验 + BH 校正（规范输出 r.14 的供体层面结果）。
#     Part 3 KDR/ESR2 pseudobulk 差异表达：各细胞类型内按供体聚合 counts，
#             转 log2CPM，组间 Wilcoxon + BH 校正（统计单位=供体）。
#     Part 4 敏感性分析：混合效应模型 lmer(表达 ~ group + (1|donor))，
#             以似然比检验评估组间差异，与 pseudobulk 结果对照方向与显著性，
#             验证结论稳健性。
# 输出：供体信息表、丰度比例表与检验表、pseudobulk 表达表与检验表、
#       混合模型对照表、3 张图（png 600dpi + pdf）、_summary.md
# 预计运行时间：约 5–15 分钟（取决于细胞数与机器）
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/03_sc_donor_level_stats"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
GENES_FOCUS  <- c("KDR", "ESR2")  # 审稿人点名的关键基因
MIN_DONORS   <- 3                 # 每组至少需要的供体数，不足则不检验
MIN_CELLS_PB <- 10                # 某供体某细胞类型细胞数低于该值时，该供体不参与pseudobulk检验
GROUP_LEVELS <- c("Control", "DFU")
GROUP_COLORS <- c("Control" = "#4c7780", "DFU" = "#e4a031")  # 与原单细胞图配色一致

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
load_pkg(c("Seurat", "dplyr", "tidyr", "ggplot2", "lme4"))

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

# 供体层面两组 Wilcoxon：d 须含 group/prop 或指定数值列
wilcox_by_group <- function(value, group) {
  group <- factor(group, levels = GROUP_LEVELS)
  if (sum(group == GROUP_LEVELS[1]) < MIN_DONORS ||
      sum(group == GROUP_LEVELS[2]) < MIN_DONORS) {
    return(list(p = NA_real_, note = sprintf("供体数不足（每组需>=%d）", MIN_DONORS)))
  }
  if (length(unique(value)) < 2) {
    return(list(p = NA_real_, note = "数值无变异，无法检验"))
  }
  w <- suppressWarnings(wilcox.test(value ~ group))
  list(p = w$p.value, note = "")
}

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
if (!all(GROUP_LEVELS %in% meta$group)) {
  stop(sprintf("group 列需同时包含 %s，实际为：%s",
               paste(GROUP_LEVELS, collapse = " 与 "),
               paste(unique(meta$group), collapse = ", ")))
}
meta$group <- factor(meta$group, levels = GROUP_LEVELS)

# 供体列：原数据每个 sample 即一名供体；如 meta 中有 donor/patient 列则以该列为准
donor_hit <- which(tolower(colnames(meta)) %in% c("donor", "patient", "subject", "individual"))[1]
if (!is.na(donor_hit)) {
  meta$donor <- meta[[colnames(meta)[donor_hit]]]
  donor_note <- sprintf("供体按 meta.data 的 %s 列认定", colnames(meta)[donor_hit])
} else {
  meta$donor <- meta$sample
  donor_note <- "meta.data 中无独立供体列，按 sample 认定供体（一个样本=一名供体）"
}
# 配对关系：如 meta 中有 pair 列则报告，否则按非配对处理
pair_hit <- which(tolower(colnames(meta)) %in% c("pair", "pair_id", "paired"))[1]
pair_note <- if (!is.na(pair_hit)) {
  sprintf("检测到配对信息列 %s，供 Methods 描述配对关系", colnames(meta)[pair_hit])
} else {
  "未发现配对信息列，按非配对设计处理"
}

# -----------------------------------------------------------------------------
# 2. Part 1：供体层面信息汇总
# -----------------------------------------------------------------------------
has_qc <- all(c("nFeature_RNA", "nCount_RNA") %in% colnames(meta))
sample_summary <- meta %>%
  group_by(donor, sample, group) %>%
  summarise(
    n_cells = n(),
    n_celltypes = n_distinct(celltype),
    median_nFeature = if (has_qc) median(nFeature_RNA) else NA_real_,
    median_nCount   = if (has_qc) median(nCount_RNA) else NA_real_,
    median_percentMT = if ("percent.MT" %in% colnames(meta)) median(percent.MT) else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(group, donor)
write.csv(sample_summary, file.path(OUTPUT_DIR, "01.donor_sample_summary.csv"),
          row.names = FALSE)

n_donor <- sample_summary %>% group_by(group) %>%
  summarise(n_donor = n_distinct(donor),
            cells_median = median(n_cells),
            cells_min = min(n_cells), cells_max = max(n_cells), .groups = "drop")
cat("每组供体数与细胞数：\n"); print(n_donor)
cat(donor_note, "\n"); cat(pair_note, "\n")
# 原流程过滤标准（来自 r.12_scqc.r，供 Methods 引用）
qc_note <- paste0(
  "原流程过滤标准：CreateSeuratObject(min.cells=1, min.features=1)；",
  "计算 percent.MT（^MT-）并绘制质控小提琴图，但未按阈值进一步过滤细胞；",
  "Harmony 按 sample 校正批次")

# -----------------------------------------------------------------------------
# 3. Part 2：细胞丰度按供体汇总后比较（Wilcoxon + BH）
# -----------------------------------------------------------------------------
abund <- meta %>%
  count(donor, group, celltype, name = "n_cells") %>%
  group_by(donor) %>%
  mutate(total_cells = sum(n_cells)) %>%
  ungroup() %>%
  complete(celltype, nesting(donor, group, total_cells),
           fill = list(n_cells = 0)) %>%
  mutate(prop = n_cells / total_cells)
write.csv(abund, file.path(OUTPUT_DIR, "02.celltype_abundance_by_donor.csv"),
          row.names = FALSE)

abund_res <- abund %>%
  group_by(celltype) %>%
  group_modify(~ {
    w <- wilcox_by_group(.x$prop, .x$group)
    data.frame(
      n_control  = sum(.x$group == "Control"),
      n_dfu      = sum(.x$group == "DFU"),
      median_prop_control = median(.x$prop[.x$group == "Control"]),
      median_prop_dfu     = median(.x$prop[.x$group == "DFU"]),
      p_value = w$p, note = w$note
    )
  }) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
         significant = ifelse(!is.na(p_adj_BH) & p_adj_BH < 0.05, "*", "")) %>%
  arrange(p_value)
write.csv(abund_res, file.path(OUTPUT_DIR, "03.celltype_abundance_wilcox.csv"),
          row.names = FALSE)
cat("细胞丰度组间比较（供体层面 Wilcoxon，BH校正）：\n"); print(abund_res)

# 图1：丰度箱线图，每个点=一名供体（替代按细胞汇总的条形图）
star_df <- abund_res %>% filter(significant == "*") %>%
  left_join(abund %>% group_by(celltype) %>%
              summarise(y_max = max(prop), .groups = "drop"), by = "celltype")
p1 <- ggplot(abund, aes(x = group, y = prop, fill = group)) +
  geom_boxplot(width = 0.7, outlier.shape = NA, alpha = 0.9) +
  geom_point(position = position_jitter(width = 0.15), size = 1.5, alpha = 0.7,
             show.legend = FALSE) +
  geom_text(data = star_df, aes(x = 1.5, y = y_max * 1.08, label = "*"),
            inherit.aes = FALSE, size = 8, color = "red") +
  facet_wrap(~ celltype, nrow = 3, scales = "free_y") +
  scale_fill_manual(values = GROUP_COLORS) +
  labs(x = NULL, y = "Cell proportion within donor", fill = "Group",
       caption = "Each dot = one donor; Wilcoxon test, BH-adjusted; * P.adj < 0.05") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        legend.position = "top")
p1
save_plot_both(p1, file.path(OUTPUT_DIR, "01.boxplot_abundance_by_donor"),
               width = 10, height = 12)

# -----------------------------------------------------------------------------
# 4. Part 3：KDR/ESR2 pseudobulk 差异表达（按供体聚合，Wilcoxon + BH）
# -----------------------------------------------------------------------------
counts <- tryCatch(GetAssayData(merged, assay = "RNA", layer = "counts"),
                   error = function(e) GetAssayData(merged, assay = "RNA", slot = "counts"))
miss_gene <- setdiff(GENES_FOCUS, rownames(counts))
if (length(miss_gene) > 0) {
  stop(paste0("关键基因在表达矩阵中缺失：", paste(miss_gene, collapse = ", ")))
}

# 按 细胞类型×供体 聚合：counts 求和；文库大小用该供体该细胞类型的 nCount_RNA 总和
unit_fac <- interaction(meta$celltype, meta$donor, drop = TRUE, sep = "||")
unit_lib <- tapply(meta$nCount_RNA, unit_fac, sum)
unit_cells <- tapply(seq_len(nrow(meta)), unit_fac, length)
unit_gene_cnt <- sapply(GENES_FOCUS, function(g) tapply(counts[g, ], unit_fac, sum))

pb <- data.frame(
  unit = names(unit_lib),
  lib_size = as.numeric(unit_lib),
  n_cells = as.numeric(unit_cells),
  stringsAsFactors = FALSE
)
sp <- strsplit(pb$unit, "||", fixed = TRUE)
pb$celltype <- sapply(sp, `[`, 1)
pb$donor    <- sapply(sp, `[`, 2)
pb <- pb %>% left_join(sample_summary %>% select(donor, group) %>% distinct(),
                       by = "donor")
for (g in GENES_FOCUS) {
  pb[[paste0(g, "_counts")]]  <- as.numeric(unit_gene_cnt[pb$unit, g])
  pb[[paste0(g, "_log2CPM")]] <- log2(pb[[paste0(g, "_counts")]] / pb$lib_size * 1e6 + 1)
}
write.csv(pb, file.path(OUTPUT_DIR, "04.pseudobulk_expr_by_donor.csv"),
          row.names = FALSE)

# 检验：仅纳入细胞数 >= MIN_CELLS_PB 的供体；每组供体数 >= MIN_DONORS
pb_test <- pb %>% filter(n_cells >= MIN_CELLS_PB)
pb_res <- do.call(rbind, lapply(GENES_FOCUS, function(g) {
  do.call(rbind, lapply(unique(pb_test$celltype), function(ct) {
    d <- pb_test[pb_test$celltype == ct, ]
    val <- d[[paste0(g, "_log2CPM")]]
    w <- wilcox_by_group(val, d$group)
    data.frame(
      gene = g, celltype = ct,
      n_control = sum(d$group == "Control"), n_dfu = sum(d$group == "DFU"),
      median_log2CPM_control = median(val[d$group == "Control"]),
      median_log2CPM_dfu     = median(val[d$group == "DFU"]),
      delta_median_log2CPM   = median(val[d$group == "DFU"]) - median(val[d$group == "Control"]),
      p_value = w$p, note = w$note, stringsAsFactors = FALSE
    )
  }))
}))
pb_res <- pb_res %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
         significant = ifelse(!is.na(p_adj_BH) & p_adj_BH < 0.05, "*", "")) %>%
  arrange(gene, p_value)
write.csv(pb_res, file.path(OUTPUT_DIR, "05.pseudobulk_wilcox_KDR_ESR2.csv"),
          row.names = FALSE)
cat("pseudobulk 差异表达（供体层面 Wilcoxon，BH校正）：\n"); print(pb_res)

# 图2/图3：pseudobulk 表达箱线图，每个点=一名供体（替代 r.15 的单细胞小提琴图）
pb_long <- do.call(rbind, lapply(GENES_FOCUS, function(g) {
  data.frame(gene = g, celltype = pb$celltype, donor = pb$donor,
             group = pb$group, n_cells = pb$n_cells,
             log2CPM = pb[[paste0(g, "_log2CPM")]], stringsAsFactors = FALSE)
}))
for (gi in seq_along(GENES_FOCUS)) {
  g <- GENES_FOCUS[gi]
  d_g <- pb_long %>% filter(gene == g, n_cells >= MIN_CELLS_PB)
  star_g <- pb_res %>% filter(gene == g, significant == "*") %>%
    left_join(d_g %>% group_by(celltype) %>%
                summarise(y_max = max(log2CPM), .groups = "drop"), by = "celltype")
  p_g <- ggplot(d_g, aes(x = group, y = log2CPM, fill = group)) +
    geom_boxplot(width = 0.7, outlier.shape = NA, alpha = 0.9) +
    geom_point(position = position_jitter(width = 0.15), size = 1.5, alpha = 0.7,
               show.legend = FALSE) +
    {if (nrow(star_g) > 0)
      geom_text(data = star_g, aes(x = 1.5, y = y_max * 1.08, label = "*"),
                inherit.aes = FALSE, size = 8, color = "red")} +
    facet_wrap(~ celltype, nrow = 2, scales = "free_y") +
    scale_fill_manual(values = GROUP_COLORS) +
    labs(x = NULL, y = paste0(g, " expression (pseudobulk log2CPM)"), fill = "Group",
         caption = paste0("Each dot = one donor; Wilcoxon test, BH-adjusted; * P.adj < 0.05; ",
                          "donors with <", MIN_CELLS_PB, " cells in a cell type excluded")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.background = element_blank(),
          strip.text = element_text(size = 10))
  print(p_g)
  save_plot_both(p_g, file.path(OUTPUT_DIR,
                                sprintf("%02d.boxplot_pseudobulk_%s", gi + 1, g)),
                 width = 10, height = 8)
}

# -----------------------------------------------------------------------------
# 5. Part 4：敏感性分析——混合效应模型（供体作随机效应）
#   lmer(表达 ~ group + (1|donor))，与截距模型做似然比检验；
#   与 pseudobulk 结果对照方向和显著性，两者一致则结论稳健
# -----------------------------------------------------------------------------
norm_dat <- tryCatch(GetAssayData(merged, assay = "RNA", layer = "data"),
                     error = function(e) GetAssayData(merged, assay = "RNA", slot = "data"))

mm_res <- do.call(rbind, lapply(GENES_FOCUS, function(g) {
  do.call(rbind, lapply(unique(meta$celltype), function(ct) {
    idx <- which(meta$celltype == ct)
    d <- data.frame(expr  = as.numeric(norm_dat[g, idx]),
                    group = meta$group[idx],
                    donor = meta$donor[idx])
    # 与 pseudobulk 同样的纳入标准：每组供体数 >= MIN_DONORS
    n_ctl <- n_distinct(d$donor[d$group == "Control"])
    n_dfu <- n_distinct(d$donor[d$group == "DFU"])
    if (n_ctl < MIN_DONORS || n_dfu < MIN_DONORS || length(unique(d$expr)) < 2) {
      return(data.frame(gene = g, celltype = ct, beta_DFU = NA_real_,
                        p_value = NA_real_,
                        note = "供体数不足或表达无变异，未检验",
                        stringsAsFactors = FALSE))
    }
    fit <- tryCatch({
      m1 <- suppressWarnings(lmer(expr ~ group + (1 | donor), data = d, REML = FALSE))
      m0 <- suppressWarnings(lmer(expr ~ (1 | donor), data = d, REML = FALSE))
      list(beta = unname(fixef(m1)["groupDFU"]),
           p    = anova(m0, m1)[["Pr(>Chisq)"]][2])
    }, error = function(e) list(beta = NA_real_, p = NA_real_))
    data.frame(gene = g, celltype = ct,
               beta_DFU = fit$beta, p_value = fit$p,
               note = ifelse(is.na(fit$p), "模型拟合失败", ""),
               stringsAsFactors = FALSE)
  }))
}))
mm_res <- mm_res %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
         significant = ifelse(!is.na(p_adj_BH) & p_adj_BH < 0.05, "*", "")) %>%
  arrange(gene, p_value)
write.csv(mm_res, file.path(OUTPUT_DIR, "06.mixed_model_KDR_ESR2.csv"),
          row.names = FALSE)
cat("混合效应模型结果（供体作随机效应，似然比检验，BH校正）：\n"); print(mm_res)

# 5.1 两种方法对照：方向是否一致、显著性是否一致
concord <- pb_res %>%
  select(gene, celltype, delta_median_log2CPM, pb_p_adj = p_adj_BH,
         pb_sig = significant) %>%
  inner_join(mm_res %>%
               select(gene, celltype, beta_DFU, mm_p_adj = p_adj_BH,
                      mm_sig = significant),
             by = c("gene", "celltype")) %>%
  mutate(
    direction_consistent = sign(delta_median_log2CPM) == sign(beta_DFU),
    both_significant = (pb_sig == "*" & mm_sig == "*"),
    conclusion = case_when(
      direction_consistent & both_significant ~ "两法方向一致且均显著（稳健）",
      direction_consistent ~ "两法方向一致，显著性不完全一致（方向稳健）",
      TRUE ~ "两法方向不一致（该细胞类型结论需谨慎）"
    )
  )
write.csv(concord, file.path(OUTPUT_DIR, "07.pseudobulk_vs_mixedmodel_concordance.csv"),
          row.names = FALSE)
cat("pseudobulk 与混合模型对照：\n"); print(concord)