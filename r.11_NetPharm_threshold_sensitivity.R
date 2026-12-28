# =============================================================================
# 11_NetPharm_threshold_sensitivity.R
# 回应修改建议11/12：三妙解毒液靶点筛选依据说明与阈值敏感性分析
#   核对发现（供回复引用）：
#     - 原分析 r.02_Herb_targets.r 对 TCMSP 合并表使用的是 SwissTargetPrediction
#       的 Probability > 0.7 进行筛选（列名 Probability.），全程未使用 OB/HL 指标；
#       ETCM 靶点全部纳入；两数据库靶点取并集后与 DEGs 取交集。
#   本脚本补充阈值敏感性：
#     Part 1 五种情形重建靶点集并与 DEGs 取交集：
#            S1 原始方案（SwissTarget Probability>0.7 + ETCM 并集，基线复现）
#            S2 放宽（Probability>0.5 + ETCM）
#            S3 加严（Probability>0.9 + ETCM）
#            S4 仅 TCMSP（Probability>0.7）
#            S5 仅 ETCM
#     Part 2 关键基因保留情况：10 个 hub 基因、8 个机器学习交集基因、
#            KDR/ESR2 在各情形下是否保留在交集内；
#     Part 3 交集基因清单矩阵（基因 × 情形，0/1）。
# 输入：02_Herb_targets/03.TCMSP_combined_data.csv、02_Herb_targets/04.ETCM.csv、
#       01_DEG/02.res.sig.GSE199939.csv、04_Venn/02.DEGs_Herb_venn.csv、
#       06_PPI/05.hub_genes.csv、07_ML/06.ins_genes.csv
# 输出：情形汇总表、基因保留矩阵、图 1 张（png 600dpi + pdf）、_summary.md
# 预计运行时间：约 1 分钟
# =============================================================================

PROJECT_DIR <- "/data/nas1/guoyichu_OD/01_project149/"
OUTPUT_DIR  <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/refine/11_NetPharm_threshold_sensitivity"        
if (PROJECT_DIR == "" || OUTPUT_DIR == "") stop("请先设置 PROJECT_DIR 与 OUTPUT_DIR")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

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
load_pkg(c("dplyr", "ggplot2"))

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

# 与原代码完全一致的 TCMSP 靶点解析逻辑（仅阈值不同）
parse_tcmsp <- function(tcmsp_df, prob_thr) {
  tcmsp_df %>%
    filter(Probability. > prob_thr) %>%
    pull(Common.name) %>%
    as.character() %>%
    strsplit("\\s+") %>%
    unlist() %>%
    .[!. %in% c("", NA)] %>%
    unique()
}

# -----------------------------------------------------------------------------
# 1. 读取输入文件
# -----------------------------------------------------------------------------
FILE_TCMSP <- file.path(PROJECT_DIR, "02_Herb_targets/03.TCMSP_combined_data.csv")
FILE_ETCM  <- file.path(PROJECT_DIR, "02_Herb_targets/04.ETCM.csv")
FILE_DEG   <- file.path(PROJECT_DIR, "01_DEG/02.res.sig.GSE199939.csv")
FILE_VENN  <- file.path(PROJECT_DIR, "04_Venn/02.DEGs_Herb_venn.csv")
FILE_HUB   <- file.path(PROJECT_DIR, "06_PPI/05.hub_genes.csv")
FILE_ML    <- file.path(PROJECT_DIR, "07_ML/06.ins_genes.csv")
check_files(c(FILE_TCMSP, FILE_ETCM, FILE_DEG, FILE_VENN, FILE_HUB, FILE_ML))

TCMSP <- read.csv(FILE_TCMSP)
if (!all(c("Probability.", "Common.name") %in% colnames(TCMSP))) {
  stop(paste0("TCMSP 文件缺少 Probability. 或 Common.name 列，实际列为：",
              paste(colnames(TCMSP), collapse = ", ")))
}
ETCM <- read.csv(FILE_ETCM)
if (!"gene" %in% colnames(ETCM)) {
  stop(paste0("ETCM 文件缺少 gene 列，实际列为：", paste(colnames(ETCM), collapse = ", ")))
}
ETCM_symbol <- unique(ETCM$gene)

degs       <- unique(rownames(read.csv(FILE_DEG, row.names = 1)))
venn_genes <- read.csv(FILE_VENN)$Gene_symbol          # 原交集基因
hub_genes  <- read.csv(FILE_HUB)$gene                  # PPI top10 hub
ml_genes   <- read.csv(FILE_ML)$gene                   # 机器学习交集 8 基因
key_genes  <- c("KDR", "ESR2")

cat(sprintf("DEGs %d 个；原交集 %d 个；hub 基因 %d 个；ML 交集基因 %d 个\n",
            length(degs), length(venn_genes), length(hub_genes), length(ml_genes)))

# -----------------------------------------------------------------------------
# 2. Part 1：五种情形重建靶点集并取交集
# -----------------------------------------------------------------------------
scenarios <- list(
  "S1_original_Prob0.7+ETCM" = list(thr = 0.7, use_tcmsp = TRUE,  use_etcm = TRUE),
  "S2_loose_Prob0.5+ETCM"    = list(thr = 0.5, use_tcmsp = TRUE,  use_etcm = TRUE),
  "S3_strict_Prob0.9+ETCM"   = list(thr = 0.9, use_tcmsp = TRUE,  use_etcm = TRUE),
  "S4_TCMSP_only_Prob0.7"    = list(thr = 0.7, use_tcmsp = TRUE,  use_etcm = FALSE),
  "S5_ETCM_only"             = list(thr = NA,  use_tcmsp = FALSE, use_etcm = TRUE)
)

intersect_list <- lapply(names(scenarios), function(sn) {
  sc <- scenarios[[sn]]
  targets <- c()
  if (sc$use_tcmsp) targets <- c(targets, parse_tcmsp(TCMSP, sc$thr))
  if (sc$use_etcm)  targets <- c(targets, ETCM_symbol)
  targets <- unique(targets)
  list(n_targets = length(targets), intersect = intersect(targets, degs))
})
names(intersect_list) <- names(scenarios)

# 基线复现核对：S1 交集应与原 venn 结果一致
s1 <- intersect_list[["S1_original_Prob0.7+ETCM"]]$intersect
baseline_match <- setequal(s1, venn_genes)
cat(sprintf("基线复现核对：S1 交集 %d 个，与原 04_Venn 结果 %s\n",
            length(s1), ifelse(baseline_match, "完全一致",
                               sprintf("不一致（原 %d 个），请检查输入文件版本", length(venn_genes)))))

# -----------------------------------------------------------------------------
# 3. Part 2：关键基因保留情况汇总
# -----------------------------------------------------------------------------
summary_df <- do.call(rbind, lapply(names(scenarios), function(sn) {
  cur <- intersect_list[[sn]]$intersect
  data.frame(
    scenario = sn,
    n_herb_targets = intersect_list[[sn]]$n_targets,
    n_intersect_DEGs = length(cur),
    pct_original_venn_retained = round(mean(venn_genes %in% cur) * 100, 1),
    n_hub_retained_10 = sum(hub_genes %in% cur),
    hub_genes_lost = paste(setdiff(hub_genes, cur), collapse = "; "),
    n_ML_retained_8 = sum(ml_genes %in% cur),
    ML_genes_lost = paste(setdiff(ml_genes, cur), collapse = "; "),
    KDR_retained  = ifelse("KDR"  %in% cur, "yes", "no"),
    ESR2_retained = ifelse("ESR2" %in% cur, "yes", "no")
  )
}))
write.csv(summary_df, file.path(OUTPUT_DIR, "01.scenario_summary.csv"), row.names = FALSE)
print(summary_df[, c("scenario", "n_herb_targets", "n_intersect_DEGs",
                     "n_hub_retained_10", "n_ML_retained_8", "KDR_retained", "ESR2_retained")])

# -----------------------------------------------------------------------------
# 4. Part 3：交集基因 × 情形 保留矩阵（含 KDR/ESR2 来源标注）
# -----------------------------------------------------------------------------
all_genes <- unique(unlist(lapply(intersect_list, function(x) x$intersect)))
retain_mat <- sapply(names(scenarios), function(sn) {
  as.integer(all_genes %in% intersect_list[[sn]]$intersect)
})
retain_df <- data.frame(gene = all_genes, retain_mat, check.names = FALSE)
retain_df$in_original_venn <- as.integer(all_genes %in% venn_genes)
retain_df$in_hub10 <- as.integer(all_genes %in% hub_genes)
retain_df$in_ML8   <- as.integer(all_genes %in% ml_genes)
retain_df$in_TCMSP_Prob0.7 <- as.integer(all_genes %in% parse_tcmsp(TCMSP, 0.7))
retain_df$in_ETCM  <- as.integer(all_genes %in% ETCM_symbol)
retain_df <- retain_df[order(-retain_df$in_ML8, -retain_df$in_hub10,
                             -retain_df$in_original_venn, retain_df$gene), ]
write.csv(retain_df, file.path(OUTPUT_DIR, "02.gene_retention_matrix.csv"), row.names = FALSE)

# KDR/ESR2 具体来源（便于回复中说明）
src_kdr  <- retain_df[retain_df$gene == "KDR",  c("in_TCMSP_Prob0.7", "in_ETCM")]
src_esr2 <- retain_df[retain_df$gene == "ESR2", c("in_TCMSP_Prob0.7", "in_ETCM")]
cat("KDR 来源：TCMSP(Prob>0.7) =", src_kdr[1, 1], "，ETCM =", src_kdr[1, 2], "\n")
cat("ESR2 来源：TCMSP(Prob>0.7) =", src_esr2[1, 1], "，ETCM =", src_esr2[1, 2], "\n")

# -----------------------------------------------------------------------------
# 5. 图：各情形交集规模与关键基因保留数
# -----------------------------------------------------------------------------
plot_df <- summary_df
plot_df$scenario <- factor(plot_df$scenario, levels = plot_df$scenario)
p_sen <- ggplot(plot_df, aes(x = scenario)) +
  geom_col(aes(y = n_intersect_DEGs), fill = "#66c2a5", width = 0.6) +
  geom_point(aes(y = n_ML_retained_8 * (max(n_intersect_DEGs) / 8)),
             color = "#982b2b", size = 3) +
  geom_line(aes(y = n_ML_retained_8 * (max(n_intersect_DEGs) / 8), group = 1),
            color = "#982b2b", linetype = "dashed") +
  scale_y_continuous(
    name = "Number of intersected genes (DEGs vs herb targets)",
    sec.axis = sec_axis(~ . / (max(plot_df$n_intersect_DEGs) / 8),
                        name = "ML 8 genes retained (n)")) +
  labs(x = NULL,
       caption = "Bars: intersected gene count; red line: number of retained ML intersection genes (of 8)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 10, face = "bold"),
        axis.title = element_text(face = "bold", size = 12))
save_plot_both(p_sen, file.path(OUTPUT_DIR, "03.scenario_overview"), width = 9, height = 5)

# -----------------------------------------------------------------------------
# 6. 重点结果 summary
# -----------------------------------------------------------------------------
summary_lines <- c(
  "# 11_NetPharm_threshold_sensitivity 结果摘要",
  "",
  sprintf("- 基线复现：S1（Probability>0.7 + ETCM）交集 %d 个，与原结果%s",
          length(s1), ifelse(baseline_match, "完全一致", "不一致，需核查输入")),
  sprintf("- KDR 靶点来源：TCMSP(Prob>0.7)=%s，ETCM=%s；ESR2：TCMSP(Prob>0.7)=%s，ETCM=%s",
          ifelse(src_kdr[1, 1] == 1, "有", "无"), ifelse(src_kdr[1, 2] == 1, "有", "无"),
          ifelse(src_esr2[1, 1] == 1, "有", "无"), ifelse(src_esr2[1, 2] == 1, "有", "无")),
  "",
  "## 各情形关键指标",
  apply(summary_df, 1, function(r) {
    sprintf("- %s：靶点 %s 个，交集 %s 个（原交集保留 %s%%），hub 保留 %s/10，ML 8 基因保留 %s/8，KDR=%s，ESR2=%s",
            r["scenario"], r["n_herb_targets"], r["n_intersect_DEGs"],
            r["pct_original_venn_retained"], r["n_hub_retained_10"],
            r["n_ML_retained_8"], r["KDR_retained"], r["ESR2_retained"])
  }),
  "",
  "## 结果解读",
  "- 若加严/放宽阈值及单数据库情形下 KDR、ESR2 与多数 hub/ML 基因仍保留，",
  "  说明核心结论不依赖于 Probability>0.7 这一具体阈值，结果稳健。",
  "- 若某情形下关键基因丢失（见 hub_genes_lost / ML_genes_lost 列），",
  "  需在回复中如实说明其对该阈值的依赖性。",
  "",
  "## 局限性",
  "- 本分析只改变靶点筛选阈值，下游 PPI/机器学习未逐情形重跑；",
  "  交集保留情况用于评估稳健性，不等同于完整重分析。",
  "- TCMSP/ETCM 靶点本身为数据库预测结果，存在固有假阳性。"
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "_summary.md"))
cat("\n完成。重点结果见：", file.path(OUTPUT_DIR, "_summary.md"), "\n")