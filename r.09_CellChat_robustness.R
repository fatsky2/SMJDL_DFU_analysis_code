# =============================================================================
# 09_CellChat_robustness.R
# 回应修改建议8：CellChat 结果的细胞数/组成控制与关键 LR 对样本层面验证
#   审稿人要求：说明两组细胞数与组成差异；用均衡下采样或归一化策略重跑
#   CellChat；对关键 LR 对按单个样本计算通讯强度并做统计。
#   本脚本：
#     Part 1 两组细胞数与细胞类型组成差异统计（供正文说明）；
#     Part 2 均衡下采样：按组最小细胞数、组内按细胞类型比例分层抽样，
#             重跑两组 CellChat，与已保存的原结果（17_Cellchat 的
#             cco.DFU.rds / cco.Control.rds）对比总通讯数/强度及 VEGF、
#             NOTCH 通路强度是否一致；
#     Part 3 关键 LR 对样本层面验证：按供体计算 配体均值(源细胞)×受体均值
#             (目标细胞) 的通讯强度评分，组间 Wilcoxon + BH（统计单位=供体）。
# 输出：组成差异表、下采样前后 CellChat 对比表、LR 对供体评分明细与检验表、
#       2 张图（png 600dpi+pdf）、_summary.md
# 预计运行时间：约 20–60 分钟（两次 CellChat 流程为主要耗时）
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/09_CellChat_robustness"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
GROUP_LEVELS <- c("Control", "DFU")
GROUP_COLORS <- c("Control" = "#4c7780", "DFU" = "#e4a031")
PATHWAYS_FOCUS <- c("VEGF", "NOTCH")          # 重点通路（原文结论涉及）
# 关键 LR 对：配体、受体、源细胞类型、目标细胞类型（均可按需增删/修改；
# 源/目标填 "All" 表示用该供体全部细胞）
LR_PAIRS <- data.frame(
  ligand  = c("CD99",   "COL4A1", "COL4A2"),
  receptor = c("CD99",  "CD44",   "CD44"),
  source  = c("VasEndo", "VasEndo", "VasEndo"),
  target  = c("Fibro",  "Fibro",  "Fibro"),
  stringsAsFactors = FALSE
)
SEED_DS <- 1                       # 下采样随机种子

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
load_pkg(c("Seurat", "CellChat", "dplyr", "tidyr", "ggplot2"))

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

# 单组 CellChat 标准流程（与原脚本参数一致：population.size=TRUE）
run_cellchat <- function(seu_obj) {
  cc <- createCellChat(object = seu_obj, meta = seu_obj@meta.data, group.by = "celltype")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, population.size = TRUE)
  cc <- filterCommunication(cc)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc
}

# 提取通讯总量与重点通路强度
cc_metrics <- function(cc, tag) {
  df_net <- subsetCommunication(cc)
  pw <- df_net %>%
    filter(pathway_name %in% PATHWAYS_FOCUS) %>%
    group_by(pathway_name) %>%
    summarise(total_prob = sum(prob), .groups = "drop")
  data.frame(dataset = tag,
             n_interactions = sum(cc@net$count),
             total_weight = sum(cc@net$weight)) %>%
    bind_cols(
      pw %>% tidyr::pivot_wider(names_from = pathway_name,
                                values_from = total_prob,
                                names_prefix = "prob_") %>%
        {if (nrow(.) == 0) data.frame(row.place = 1)[, 0, drop = FALSE] else .}
    )
}

# -----------------------------------------------------------------------------
# 1. 读取数据
# -----------------------------------------------------------------------------
FILE_RDS  <- file.path(PROJECT_DIR, "13_scRNAseq_Annotation/GSE165816_celltype.rds")
FILE_DFU  <- file.path(PROJECT_DIR, "17_Cellchat/cco.DFU.rds")       # 原有组级结果
FILE_CTRL <- file.path(PROJECT_DIR, "17_Cellchat/cco.Control.rds")
check_files(FILE_RDS)
merged <- readRDS(FILE_RDS)
meta <- merged@meta.data
need_cols <- c("sample", "group", "celltype")
miss_cols <- setdiff(need_cols, colnames(meta))
if (length(miss_cols) > 0) stop(paste0("meta.data 缺少列：", paste(miss_cols, collapse = ", ")))
meta$group <- factor(meta$group, levels = GROUP_LEVELS)

has_baseline <- file.exists(FILE_DFU) && file.exists(FILE_CTRL)

# -----------------------------------------------------------------------------
# 2. Part 1：两组细胞数与组成差异（供正文说明）
# -----------------------------------------------------------------------------
comp <- meta %>%
  count(group, celltype, name = "n_cells") %>%
  group_by(group) %>%
  mutate(prop = n_cells / sum(n_cells)) %>%
  ungroup()
comp_wide <- comp %>%
  pivot_wider(names_from = group, values_from = c(n_cells, prop), values_fill = 0)
total_cells <- meta %>% count(group, name = "total_cells")
write.csv(comp_wide, file.path(OUTPUT_DIR, "01.celltype_composition_by_group.csv"),
          row.names = FALSE)
cat("两组细胞数：\n"); print(as.data.frame(total_cells))

# -----------------------------------------------------------------------------
# 3. Part 2：均衡下采样后重跑 CellChat
# -----------------------------------------------------------------------------
set.seed(SEED_DS)
min_n <- min(total_cells$total_cells)
cells_ds <- unlist(lapply(GROUP_LEVELS, function(g) {
  meta_g <- meta[meta$group == g, , drop = FALSE]
  ct_tab <- table(meta_g$celltype)
  # 组内按细胞类型比例分层抽取 min_n 个细胞
  n_per_ct <- floor(ct_tab / sum(ct_tab) * min_n)
  unlist(lapply(names(n_per_ct), function(ct) {
    pool <- rownames(meta_g)[meta_g$celltype == ct]
    sample(pool, min(length(pool), n_per_ct[ct]))
  }))
}))
cells_ds <- unname(cells_ds)
cat(sprintf("下采样：每组 %d 个细胞（组内按细胞类型比例分层）\n", min_n))

merged_ds <- subset(merged, cells = cells_ds)
cc_ds <- list()
for (g in GROUP_LEVELS) {
  cat(sprintf("重跑 CellChat（下采样后 %s 组）...\n", g))
  seu_g <- subset(merged_ds, subset = group == g)
  cc_ds[[g]] <- run_cellchat(seu_g)
}

metrics_list <- list(
  cc_metrics(cc_ds[["Control"]], "Control_downsampled"),
  cc_metrics(cc_ds[["DFU"]],     "DFU_downsampled")
)
if (has_baseline) {
  cc_ctrl0 <- readRDS(FILE_CTRL); cc_dfu0 <- readRDS(FILE_DFU)
  metrics_list <- c(list(cc_metrics(cc_ctrl0, "Control_original"),
                         cc_metrics(cc_dfu0, "DFU_original")), metrics_list)
}
metrics_df <- bind_rows(lapply(metrics_list, function(m) {
  m %>% as.data.frame()
}))
# 补缺失列（某通路在某数据集中无通讯时）
for (pw in paste0("prob_", PATHWAYS_FOCUS)) {
  if (!pw %in% colnames(metrics_df)) metrics_df[[pw]] <- NA_real_
}
write.csv(metrics_df, file.path(OUTPUT_DIR, "02.cellchat_downsample_comparison.csv"),
          row.names = FALSE)
cat("下采样前后 CellChat 对比：\n"); print(metrics_df)

# 图1：下采样前后总通讯数与重点通路强度对比
plot_m <- metrics_df %>%
  pivot_longer(cols = c(n_interactions, starts_with("prob_")),
               names_to = "metric", values_to = "value") %>%
  mutate(set = ifelse(grepl("original", dataset), "Original", "Downsampled"),
         group = sub("_(original|downsampled)", "", dataset))
p1 <- ggplot(plot_m, aes(x = metric, y = value, fill = interaction(group, set))) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  labs(x = NULL, y = "Value", fill = NULL) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")
p1
save_plot_both(p1, file.path(OUTPUT_DIR, "fig01_cellchat_downsample_comparison"),
               width = 9, height = 5)

# -----------------------------------------------------------------------------
# 4. Part 3：关键 LR 对按供体的通讯强度评分（统计单位=供体）
# -----------------------------------------------------------------------------
norm_dat <- tryCatch(GetAssayData(merged, assay = "RNA", layer = "data"),
                     error = function(e) GetAssayData(merged, assay = "RNA", slot = "data"))
miss_lr <- setdiff(unique(c(LR_PAIRS$ligand, LR_PAIRS$receptor)), rownames(norm_dat))
if (length(miss_lr) > 0) {
  cat("提示：以下配体/受体不在表达矩阵中，相关 LR 对将跳过：", paste(miss_lr, collapse = ", "), "\n")
}

lr_score <- do.call(rbind, lapply(seq_len(nrow(LR_PAIRS)), function(i) {
  L <- LR_PAIRS$ligand[i]; R <- LR_PAIRS$receptor[i]
  src <- LR_PAIRS$source[i]; tgt <- LR_PAIRS$target[i]
  if (!all(c(L, R) %in% rownames(norm_dat))) return(NULL)
  do.call(rbind, lapply(unique(meta$sample), function(sp) {
    idx <- which(meta$sample == sp)
    g <- as.character(meta$group[idx[1]])
    idx_src <- if (src == "All") idx else idx[meta$celltype[idx] == src]
    idx_tgt <- if (tgt == "All") idx else idx[meta$celltype[idx] == tgt]
    if (length(idx_src) < 3 || length(idx_tgt) < 3) {
      return(data.frame(ligand = L, receptor = R, source = src, target = tgt,
                        sample = sp, group = g, lr_score = NA_real_,
                        note = "源/目标细胞数<3"))
    }
    score <- mean(as.numeric(norm_dat[L, idx_src])) * mean(as.numeric(norm_dat[R, idx_tgt]))
    data.frame(ligand = L, receptor = R, source = src, target = tgt,
               sample = sp, group = g, lr_score = score, note = "")
  }))
}))
write.csv(lr_score, file.path(OUTPUT_DIR, "03.LR_persample_scores.csv"), row.names = FALSE)

lr_res <- lr_score %>%
  filter(!is.na(lr_score)) %>%
  group_by(ligand, receptor, source, target) %>%
  group_modify(~ {
    d <- .x
    if (sum(d$group == "Control") < 3 || sum(d$group == "DFU") < 3 ||
        length(unique(d$lr_score)) < 2) {
      return(data.frame(n_control = sum(d$group == "Control"),
                        n_dfu = sum(d$group == "DFU"),
                        median_control = NA_real_, median_dfu = NA_real_,
                        p_value = NA_real_, note = "供体数不足或无变异"))
    }
    w <- suppressWarnings(wilcox.test(lr_score ~ group, data = d))
    data.frame(n_control = sum(d$group == "Control"), n_dfu = sum(d$group == "DFU"),
               median_control = median(d$lr_score[d$group == "Control"]),
               median_dfu = median(d$lr_score[d$group == "DFU"]),
               p_value = w$p.value, note = "")
  }) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
         direction = ifelse(is.na(median_dfu), NA,
                            ifelse(median_dfu > median_control, "DFU更高", "Control更高")))
write.csv(lr_res, file.path(OUTPUT_DIR, "04.LR_persample_wilcox.csv"), row.names = FALSE)
cat("关键 LR 对供体层面检验：\n"); print(lr_res)

# 图2：LR 对供体评分箱线图
plot_lr <- lr_score %>%
  filter(!is.na(lr_score)) %>%
  mutate(pair = paste0(ligand, " -> ", receptor, " (", source, " to ", target, ")"))
p2 <- ggplot(plot_lr, aes(x = group, y = lr_score, fill = group)) +
  geom_boxplot(width = 0.7, outlier.shape = NA, alpha = 0.9) +
  geom_point(position = position_jitter(width = 0.15), size = 1.5, alpha = 0.7,
             show.legend = FALSE) +
  facet_wrap(~ pair, scales = "free_y") +
  scale_fill_manual(values = GROUP_COLORS) +
  labs(x = NULL, y = "Ligand-receptor score per donor", fill = "Group",
       caption = "Each dot = one donor; Wilcoxon test, BH-adjusted") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
p2
save_plot_both(p2, file.path(OUTPUT_DIR, "fig02_LR_persample_scores"), width = 9, height = 6)

# -----------------------------------------------------------------------------
# 5. _summary.md
# -----------------------------------------------------------------------------
base_line <- if (has_baseline) {
  sprintf("下采样前后通讯总量与重点通路强度见 02 表：原结果与下采样结果的组间方向（DFU vs Control）是否一致，请直接比较同指标两行的相对大小")
} else {
  "未找到 17_Cellchat 的原组级结果（cco.DFU.rds/cco.Control.rds），仅报告下采样后结果，前后对比缺失"
}
lr_lines <- apply(lr_res, 1, function(r) {
  sprintf("- %s->%s（%s 到 %s）：Control 中位 %s，DFU 中位 %s，P.adj=%s（%s）",
          r["ligand"], r["receptor"], r["source"], r["target"],
          fmt(as.numeric(r["median_control"])), fmt(as.numeric(r["median_dfu"])),
          fmt(as.numeric(r["p_adj_BH"])), r["direction"])
})
summary_lines <- c(
  "# 09_CellChat_robustness 结果摘要",
  "",
  sprintf("- 生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "- 目的：回应修改建议8，控制细胞数/组成后重跑 CellChat，并按供体验证关键 LR 对",
  "",
  "## 输入与参数",
  sprintf("- Seurat 对象：%s", FILE_RDS),
  sprintf("- 下采样：每组 %d 个细胞，组内按细胞类型比例分层（seed=%d）", min_n, SEED_DS),
  sprintf("- CellChat 参数与原流程一致：CellChatDB.human、population.size=TRUE"),
  sprintf("- 关键 LR 对：%s", paste(paste0(LR_PAIRS$ligand, "-", LR_PAIRS$receptor,
                                          "（", LR_PAIRS$source, "→", LR_PAIRS$target, "）"),
                                    collapse = "；")),
  "",
  "## 两组细胞数与组成（详见 01 表）",
  paste0("- ", total_cells$group, "：", total_cells$total_cells, " 个细胞", collapse = "\n"),
  "",
  "## 下采样前后对比（详见 02 表与 fig01）",
  sprintf("- %s", base_line),
  "",
  "## 关键 LR 对供体层面验证（详见 03/04 表与 fig02）",
  lr_lines,
  "",
  "## 输出文件清单",
  "- 01.celltype_composition_by_group.csv：两组细胞数与细胞类型组成",
  "- 02.cellchat_downsample_comparison.csv：下采样前后通讯总量与重点通路强度",
  "- 03.LR_persample_scores.csv / 04.LR_persample_wilcox.csv：LR 对供体评分与检验",
  "- fig01_cellchat_downsample_comparison、fig02_LR_persample_scores（png+pdf）",
  "",
  "## 结果解读与措辞建议（供回复审稿人参考）",
  "- 若下采样前后 DFU vs Control 的通讯总量/重点通路方向一致：可表述为“在均衡两组细胞数并按组成分层抽样后重跑 CellChat，组间差异方向与原结果一致，提示通讯差异并非由细胞数或组成差异驱动”。",
  "- LR 对供体评分以“配体均值×受体均值”近似通讯强度，用于验证组间方向与样本间一致性；严格按样本的 CellChat 概率计算因单样本细胞数有限不稳定，已在 Methods 说明该折中方案。",
  "",
  "## 局限性",
  "- 按供体的 LR 评分为通讯强度的近似度量，不等同于 CellChat 的概率模型输出；",
  "- 下采样只控制总细胞数与细胞类型比例，未控制测序深度等其他混杂。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))

cat("\n分析完成，输出目录：", OUTPUT_DIR, "\n")