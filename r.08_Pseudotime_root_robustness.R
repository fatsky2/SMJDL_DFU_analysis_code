# =============================================================================
# 08_Pseudotime_root_robustness.R
# 回应修改建议7：拟时序 root 选择依据与方向稳健性
#   审稿人要求说明 Monocle 2 root 的选择依据、测试不同 root/方向假设下的
#   稳健性，并用已确立的内皮状态 marker 沿拟时序的表达趋势验证方向。
#   本脚本直接读取已保存的 Monocle 2 对象（16_Pseudotime/mono_monocle.rds）：
#     Part 1 root 依据核查：当前排序下各 State 的平均拟时序与 DFU/Control
#             组成（用于说明 root 所在 State 的选择依据）；
#     Part 2 root 敏感性：依次以每个 State 为 root 重新排序，计算 KDR/ESR2
#             表达与拟时序的 Spearman 相关及方向，评估方向稳健性；
#     Part 3 marker 验证：内皮早期/成熟 marker（可编辑）沿主 root 拟时序的
#             表达趋势与相关性。
# 输出：root-状态组成表、root 敏感性表、marker 趋势表、2 张图
#       （png 600dpi+pdf）、_summary.md
# 预计运行时间：约 5–10 分钟（orderCells 重跑数次，无需重新降维）
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/08_Pseudotime_root_robustness"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 分析参数 ----
GENES_FOCUS <- c("KDR", "ESR2")
GROUP_COLORS <- c("Control" = "#4c7780", "DFU" = "#e4a031")
# 内皮状态 marker（【请按文献确认后修改】）：
#   early：早期/增殖性内皮相关；mature：成熟/静息内皮相关
MARKERS <- list(
  early  = c("CD34", "PROM1", "SOX18", "KDR"),
  mature = c("VWF", "CDH5", "PECAM1", "ACKR1")
)

# -----------------------------------------------------------------------------
# 0. 依赖包与工具函数
# -----------------------------------------------------------------------------
load_pkg <- function(pkgs) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop(sprintf("缺少R包：%s，请先安装后重跑本脚本（monocle 为 Monocle 2，BiocManager::install(\"monocle\")）", p))
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}
load_pkg(c("monocle", "dplyr", "tidyr", "ggplot2"))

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
# 1. 读取 Monocle 2 对象（上游 16_Pseudotime 已保存）
# -----------------------------------------------------------------------------
FILE_CDS <- file.path(PROJECT_DIR, "16_Pseudotime/mono_monocle.rds")
check_files(FILE_CDS)
cds <- readRDS(FILE_CDS)
pd <- pData(cds)
need_cols <- c("State", "Pseudotime", "group")
miss_cols <- setdiff(need_cols, colnames(pd))
if (length(miss_cols) > 0) {
  stop(paste0("Monocle 对象 pData 缺少列：", paste(miss_cols, collapse = ", ")))
}
expr_mat <- exprs(cds)   # Monocle 2 标准化表达（negbinomial 尺度）
genes_use <- intersect(c(GENES_FOCUS, unlist(MARKERS)), rownames(expr_mat))
miss_g <- setdiff(c(GENES_FOCUS, unlist(MARKERS)), rownames(expr_mat))
if (length(miss_g) > 0) cat("提示：以下基因不在对象中，已跳过：", paste(miss_g, collapse = ", "), "\n")

# 主 root：原排序下平均拟时序最小的 State（即原分析认定的起点）
state_pt <- pd %>%
  group_by(State) %>%
  summarise(mean_pseudotime = mean(Pseudotime), n_cells = n(), .groups = "drop") %>%
  arrange(mean_pseudotime)
main_root <- as.character(state_pt$State[1])
cat(sprintf("主 root（平均拟时序最小的 State）：%s\n", main_root))

# -----------------------------------------------------------------------------
# 2. Part 1：root 依据核查——各 State 的拟时序与分组组成
# -----------------------------------------------------------------------------
state_comp <- pd %>%
  count(State, group, name = "n_cells") %>%
  group_by(State) %>%
  mutate(frac_in_state = n_cells / sum(n_cells)) %>%
  ungroup() %>%
  left_join(state_pt, by = "State")
write.csv(state_comp, file.path(OUTPUT_DIR, "01.state_composition_pseudotime.csv"),
          row.names = FALSE)
cat("各 State 组成与拟时序：\n"); print(as.data.frame(state_comp))

# -----------------------------------------------------------------------------
# 3. Part 2：root 敏感性——每个 State 依次作为 root 重新排序
# -----------------------------------------------------------------------------
states <- as.character(unique(pd$State))
orig_pt <- pd$Pseudotime
sens_list <- lapply(states, function(s) {
  cds_r <- tryCatch(orderCells(cds, root_state = s), error = function(e) NULL)
  if (is.null(cds_r)) {
    return(data.frame(root_state = s, cor_with_main = NA_real_,
                      cor_pseudotime_KDR = NA_real_, cor_pseudotime_ESR2 = NA_real_,
                      note = "orderCells 失败"))
  }
  pt <- pData(cds_r)$Pseudotime
  data.frame(
    root_state = s,
    cor_with_main_order = ifelse(sd(pt) > 0, cor(pt, orig_pt, method = "spearman"), NA_real_),
    cor_pseudotime_KDR  = ifelse("KDR"  %in% rownames(expr_mat) && sd(pt) > 0,
                                 cor(pt, as.numeric(expr_mat["KDR", ]), method = "spearman"), NA_real_),
    cor_pseudotime_ESR2 = ifelse("ESR2" %in% rownames(expr_mat) && sd(pt) > 0,
                                 cor(pt, as.numeric(expr_mat["ESR2", ]), method = "spearman"), NA_real_),
    note = ifelse(s == main_root, "主 root（原分析起点）", "")
  )
})
sens_df <- do.call(rbind, sens_list) %>%
  mutate(KDR_direction  = ifelse(is.na(cor_pseudotime_KDR), NA,
                                 ifelse(cor_pseudotime_KDR > 0, "随拟时序上升", "随拟时序下降")),
         ESR2_direction = ifelse(is.na(cor_pseudotime_ESR2), NA,
                                 ifelse(cor_pseudotime_ESR2 > 0, "随拟时序上升", "随拟时序下降")))
write.csv(sens_df, file.path(OUTPUT_DIR, "02.root_sensitivity.csv"), row.names = FALSE)
cat("root 敏感性：\n"); print(sens_df)

# 图1：KDR/ESR2 与拟时序的相关（不同 root 下）
plot_df <- sens_df %>%
  select(root_state, KDR = cor_pseudotime_KDR, ESR2 = cor_pseudotime_ESR2) %>%
  pivot_longer(cols = c(KDR, ESR2), names_to = "gene", values_to = "spearman_cor")
p1 <- ggplot(plot_df, aes(x = root_state, y = spearman_cor, fill = gene)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "grey40") +
  scale_fill_manual(values = c("KDR" = "#8CA3C3", "ESR2" = "#D98E8E")) +
  labs(x = "Root state", y = "Spearman correlation with pseudotime", fill = NULL) +
  theme_bw(base_size = 12)
p1
save_plot_both(p1, file.path(OUTPUT_DIR, "fig01_root_sensitivity_cor"), width = 8, height = 5)

# -----------------------------------------------------------------------------
# 4. Part 3：内皮状态 marker 沿拟时序的趋势验证（主 root）
# -----------------------------------------------------------------------------
pt_main <- pd$Pseudotime
marker_res <- do.call(rbind, lapply(names(MARKERS), function(cat_name) {
  gs <- intersect(MARKERS[[cat_name]], rownames(expr_mat))
  do.call(rbind, lapply(gs, function(g) {
    v <- as.numeric(expr_mat[g, ])
    ok <- is.finite(pt_main) & is.finite(v)
    data.frame(marker_set = cat_name, gene = g,
               spearman_cor = ifelse(sd(v[ok]) > 0 && sd(pt_main[ok]) > 0,
                                     cor(v[ok], pt_main[ok], method = "spearman"), NA_real_),
               direction = NA_character_, stringsAsFactors = FALSE)
  })) %>%
    mutate(direction = ifelse(is.na(spearman_cor), NA,
                              ifelse(spearman_cor > 0, "随拟时序上升", "随拟时序下降")))
}))
write.csv(marker_res, file.path(OUTPUT_DIR, "02b.marker_pseudotime_correlation.csv"),
          row.names = FALSE)
cat("marker 沿拟时序相关性：\n"); print(marker_res)

# 图2：marker 沿拟时序表达趋势（主 root）
trend_df <- do.call(rbind, lapply(intersect(unlist(MARKERS), rownames(expr_mat)), function(g) {
  data.frame(gene = g, pseudotime = pt_main, expr = as.numeric(expr_mat[g, ]),
             group = pd$group)
}))
trend_df$marker_set <- ifelse(trend_df$gene %in% MARKERS$early, "early", "mature")
p2 <- ggplot(trend_df, aes(x = pseudotime, y = expr, color = group)) +
  geom_point(size = 0.3, alpha = 0.3) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  facet_wrap(~ gene, scales = "free_y") +
  scale_color_manual(values = GROUP_COLORS) +
  labs(x = "Pseudotime", y = "Expression (Monocle 2 normalized)", color = "Group") +
  theme_bw(base_size = 12) + theme(legend.position = "top")
p2
save_plot_both(p2, file.path(OUTPUT_DIR, "fig02_marker_trends_along_pseudotime"),
               width = 10, height = 7)

# -----------------------------------------------------------------------------
# 5. _summary.md
# -----------------------------------------------------------------------------
kdr_main_cor <- sens_df$cor_pseudotime_KDR[sens_df$root_state == main_root]
kdr_sign_consistent <- sum(sign(sens_df$cor_pseudotime_KDR) ==
                           sign(kdr_main_cor), na.rm = TRUE)
early_cor <- median(marker_res$spearman_cor[marker_res$marker_set == "early"], na.rm = TRUE)
mature_cor <- median(marker_res$spearman_cor[marker_res$marker_set == "mature"], na.rm = TRUE)
summary_lines <- c(
  "# 08_Pseudotime_root_robustness 结果摘要",
  "",
  sprintf("- 生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "- 目的：回应修改建议7，说明 Monocle 2 root 选择依据并评估方向稳健性",
  "",
  "## 输入",
  sprintf("- Monocle 2 对象：%s（上游 16_Pseudotime 已保存，含 DDRTree 排序结果）", FILE_CDS),
  sprintf("- 软件：Monocle 2（R 包 monocle）；降维空间：DDRTree（max_components=2）；排序特征：dispersionTable 中 mean_expression>=0.05 的基因（见原脚本）"),
  "",
  "## root 选择依据",
  sprintf("- 主 root = 原排序下平均拟时序最小的 State：%s（各 State 的拟时序与 DFU/Control 组成见 01 表）", main_root),
  "- 请结合文献确认该 State 对应的内皮状态（如早期/增殖性内皮），并在 Methods 中写明依据",
  "",
  "## root 敏感性（详见 02.root_sensitivity.csv）",
  sprintf("- 以每个 State 为 root 重新排序：KDR 方向与主 root 一致的 root 数：%d / %d",
          kdr_sign_consistent, sum(!is.na(sens_df$cor_pseudotime_KDR))),
  sprintf("- 主 root 下 KDR 与拟时序 Spearman 相关 = %s（%s）",
          fmt(kdr_main_cor),
          ifelse(is.na(kdr_main_cor), "NA", ifelse(kdr_main_cor > 0, "随拟时序上升", "随拟时序下降"))),
  "",
  "## marker 验证（详见 02b.marker_pseudotime_correlation.csv）",
  sprintf("- 早期 marker 与拟时序相关性中位数：%s；成熟 marker：%s",
          fmt(early_cor), fmt(mature_cor)),
  "- 若早期 marker 随拟时序下降、成熟 marker 随拟时序上升，则方向与预期一致；若相反，需在正文说明或反转方向",
  "",
  "## 输出文件清单",
  "- 01.state_composition_pseudotime.csv：各 State 拟时序与分组组成（root 依据）",
  "- 02.root_sensitivity.csv：不同 root 下的排序一致性与 KDR/ESR2 方向",
  "- 02b.marker_pseudotime_correlation.csv：内皮状态 marker 沿拟时序相关性",
  "- fig01_root_sensitivity_cor、fig02_marker_trends_along_pseudotime（png+pdf）",
  "",
  "## 局限性",
  "- Monocle 2 的拟时序为无监督推断，root 敏感性分析只能说明方向对不同起点的稳健程度，不能证明唯一的真实轨迹；",
  "- marker 集合需在正文引用文献支持，脚本顶部 MARKERS 参数可按文献调整。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))

cat("\n分析完成，输出目录：", OUTPUT_DIR, "\n")