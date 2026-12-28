rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/guoyichu_OD/01_project149"
output <- file.path(ORIGINAL_DIR, "15_Key_cell")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
library(Seurat)
library(tidyverse)
library(ggplot2)
library(harmony)
library(clustree)
library(tidyverse)
library(patchwork)
mycol22 <- c("#b0d45d","#356d67","#42465c","#5066a1",
             "#76afda","#ffc556",
             "#f06152","#eb998b","#a14462","#cca69c",
             "#9e6c69","#7d4444","#562e3c","#a14462","#eb998b",
             "#fddbc8","#356d67","#4c9568",
             "#7fb961","#b0d45d","#ffe788",
             "#f06152","#7d4444","#9e6c69","#cca69c",
             "#5066a1","#76afda",
             "#e8743c","#2873B3","#2EBEBE","#b20000","#74B346","#167153","#7D4444","#A14462","#8264CC",
             "#BD6263","#8EA325","#A9D179","#84CAC0","#F5AE6B","#BCB8D3","#4387B5",
             "#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2", "#F39B7FB2",
             "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
             "#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
             "#D55E00", "#CC79A7",
             "#004529","#088247","#7CC767",
             "#223D6C","#5D90BA","#9ecae1",
             "#8c510a","#bf812d","#D8D155",
             "#b30000","#d73027","#fc9272",
             "#7A142C","#E0367A","#df65b0",
             "#4a1486","#6a51a3","#9e9ac8",
             "#252525","#737373","#bdbdbd")
mycol22 <- unique(mycol22)
save_plots <- function(
    filename,      # 基础文件名（不含扩展名）
    plot,          # 要保存的图形对象（如vp）
    path = ".",    # 保存路径，默认当前目录
    width = 7.2,   # 宽度（英寸）
    height = 4.8,  # 高度（英寸）
    dpi = 600,     # PNG分辨率
    formats = c("pdf", "png")  # 支持保存的格式
) {
  # 创建目录（如果不存在）
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
  }
  
  # 遍历所有需要保存的格式
  for (fmt in formats) {
    full_path <- file.path(path, paste0(filename, ".", fmt))
    
    switch(fmt,
           "pdf" = ggsave(full_path, plot, width = width, height = height),
           "png" = ggsave(full_path, plot, width = width, height = height, dpi = dpi,bg = "white"),
           warning(paste("Unsupported format:", fmt))  # 处理不支持的格式
    )
  }
}

merged <- readRDS("../13_scRNAseq_Annotation/GSE165816_celltype.rds")



d1 <- DotPlot(merged,features = c("KDR"),group.by = "celltype")
save_plots("01.dot_KDR", d1, 
           #path = "", 
           width = 5.2, 
           height = 7.8)
cell_data <- table(merged@meta.data$celltype, merged@meta.data$sample)
# 将频率转换为比例
cell_data_prop <- prop.table(cell_data, margin = 2)  # 按列计算比例，即按 condition
# 加载所需包
library(reshape2)
# 将数据转换为长格式
cell_data_long <- melt(cell_data_prop)
colnames(cell_data_long) <- c("Cell_Type", "sample", "Proportion")



treatment_mapping <- unique(merged@meta.data[, c("sample", "group")])

# 将治疗分组信息合并到比例数据中
cell_data_long <- merge(cell_data_long, treatment_mapping, by = "sample")
library(ggplot2)
library(ggpubr)  # 用于添加统计检验

cell_data_long$group <- factor(
  cell_data_long$group,
  levels = c("Control", "DFU")  # 关键：明确指定因子顺序
)
cell_data_long <- cell_data_long %>% filter(Proportion != 0)
c1 <- ggplot(cell_data_long, aes(x = group, y = Proportion, fill = group)) +
  geom_boxplot(
    width = 0.7,
    outlier.shape = NA,  # 隐藏默认异常点
    alpha = 0.9
  ) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.2),
    size = 1.5,
    alpha = 0.6,
    show.legend = FALSE
  ) +
  facet_wrap(~ Cell_Type, nrow = 3, scales = "free_y") +
  labs(
    x = NULL,
    y = "Cell Proportion",
    fill = "Group"
  ) +
  scale_fill_manual(
    values = c("Control" = "#4c7780", "DFU" = "#e4a031"),  # 自定义颜色
    labels = c("Control", "DFU")  # 优化分组标签
  ) +
  theme_minimal(base_size = 12) +
  theme(
    # 移除次级坐标轴
    axis.line.y.right = element_blank(),  # 移除右侧y轴
    axis.line.x.top = element_blank(),    # 移除顶部x轴
    axis.text.x = element_blank(),  # 移除x轴文本（用分面标签代替）
    axis.ticks.x = element_blank(),
    panel.border = element_rect(
      colour = "black", 
      fill = NA, 
      linewidth = 0.8  # 边框线宽（R 4.0+ 用 linewidth，旧版用 size）
    ),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank(),
    strip.text = element_text(face = "bold", size = 10),  # 分面标题格式
    legend.position = "top",
    legend.box.spacing = unit(0.02, "cm") # 图例与分面标题的间距
  ) + stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("Control", "DFU")),
    label = "p.signif",
    size = 4,
    tip.length = 0.01
  )

c1
save_plots("02.boxplot_celltype", c1, 
           #path = "", 
           width = 10, 
           height = 15)


data <- FetchData(merged, 
                  vars = c("ESR2", "celltype", "group"))

celltype_counts <- data %>%
  group_by(celltype, group) %>%
  summarise(n = n()) %>%
  filter(n >= 3) %>%                 # 保留每组≥3个细胞的类型
  pull(celltype) %>% 
  unique()

data_filtered <- data %>%
  filter(celltype %in% celltype_counts)
data_filtered <- data_filtered %>%
  group_by(celltype, group) %>%
  filter(!all(ESR2 == 0), var(ESR2) != 0) %>%
  ungroup()
data_filtered$group <- factor(data_filtered$group, levels = c("Control", "DFU"))

vln_plot <- ggplot(data_filtered, 
                   aes(x = group, y = ESR2, fill = group)) +   # x=组别，y=基因表达
  geom_violin(trim = TRUE, scale = "width") +     # 小提琴图
  geom_boxplot(width = 0.1, position = position_dodge(0.9), 
               outlier.size = 0.5, fill = "white") +  # 添加箱线图（可选）
  facet_wrap(~ celltype, nrow = 2, scales = "free_y") +  # 按 celltype 分面，4列布局
  scale_fill_manual(values = c("Control" = "#F8766D", "DFU" = "#00BFC4")) +
  labs(x = NULL, y = "ESR2 Expression") +
  theme_bw()+
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("Control", "DFU")),
    label = "p.signif",
    size = 4,
    tip.length = 0.01
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),  # X轴标签倾斜
    strip.background = element_blank(),                # 分面标签背景透明
    strip.text = element_text(size = 10)                # 分面标签字体
  )
vln_plot
save_plots("03.vlnplot_celltype_ESR2", vln_plot, 
           #path = "", 
           width = 15, 
           height = 10)






