rm(list = ls()); gc()

ORIGINAL_DIR <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4"
output <- file.path(ORIGINAL_DIR, "08_Exp_val")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
library(ggpubr)
library(pROC)

gene <- read.csv('../07_ML_plot//final_ml_resut.csv')

exp <- read.csv("../01_GSE80178_GSE68183_merge_DEG/03_expression_after_ComBat.csv",row.names = 1)

group = read_csv("../01_GSE80178_GSE68183_merge_DEG/02_merged_group_info.csv")
df <- exp[gene$x, ] %>%
  t() %>%
  as.data.frame()
df$group <- factor(group$group,levels = c('Control','DFU'))

library(pROC)

df$group <- factor(group$group, levels = c("Control", "DFU"))

res1 <- roc(
  group ~ KDR,
  data = df,
  auc = TRUE,
  ci = TRUE,
  levels = c("Control", "DFU"),
  direction = ">"
)

# 计算AUC及95%置信区间
auc1 <- as.numeric(auc(res1))
ci1 <- as.numeric(ci.auc(res1))

# 输出结果
round(auc1, 3)
round(ci1, 3)

# 图例文字
legend_text <- sprintf(
  "KDR (AUC = %.3f, 95%% CI: %.3f-%.3f)",
  auc1, ci1[1], ci1[3]
)

# PDF
pdf("01.ROC_training.pdf", width = 5, height = 5, useDingbats = FALSE)

plot(
  res1,
  col = "steelblue",
  main = "ROC Curves for Control and DFU (Training)",
  lwd = 1.5
)

legend(
  "bottomright",
  legend = legend_text,
  col = "steelblue",
  lwd = 1.5,
  cex = 0.8
)

dev.off()

# PNG
png(
  "01.ROC_training.png",
  width = 500,
  height = 500,
  units = "px",
  res = 100
)

plot(
  res1,
  col = "steelblue",
  main = "ROC Curves for Control and DFU (Training)",
  lwd = 1.5
)

legend(
  "bottomright",
  legend = legend_text,
  col = "steelblue",
  lwd = 1.5,
  cex = 0.8
)

dev.off()

df_long <- reshape2::melt(df, id.vars = "group")
df_long$group <- factor(df_long$group,levels=c('Control','DFU'))

ggboxplot(df_long,x="group",y="value",fill = "group",palette = c('#00488BFF','#ED0000FF'),
          width=0.5,
          ylab = "Relative expression (Training Set)",alpha=.5,
          color  = "group",add = "jitter",
          bxp.errorbar = TRUE,
          bxp.errorbar.width = 0.2)+
  rremove("xlab")+
  stat_compare_means(aes(group=group),
                     label = "p.signif",
                     method = "wilcox.test")+
  facet_wrap(~variable,scales = "free",nrow = 2)+
  theme(legend.position='none',
        axis.text.x=element_text(angle=45,hjust=1)) -> p

pdf('./02.training_expplot.pdf',w=5,h=5)
p
dev.off()

png("./02.training_expplot.png",width = 300,height = 300,units = "px")
p
dev.off()


genes <- c("KDR")
writeLines(genes, "05.hub_genes_selected.csv")
