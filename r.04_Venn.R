rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4"
output <- file.path(ORIGINAL_DIR, "04_Venn")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)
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
library(dplyr)
library(biomaRt)
degs <- read.csv("../01_GSE80178_GSE68183_merge_DEG/07_DEG_significant_FDR.csv",row.names = 1)

degs_symbol <- rownames(degs)

degs_unique <- unique(degs_symbol)

TCMSP <- read.csv("../02_Herb_targets/03.TCMSP_combined_data.csv")
TCMSP_unique <- TCMSP %>%
  filter(Probability. > 0.7) %>%
  pull(Common.name) %>%
  as.character() %>%
  strsplit("\\s+") %>%
  unlist() %>%
  .[!. %in% c("", NA)] %>%
  unique() 

ETCM <- read.csv("../02_Herb_targets/04.ETCM.csv")
ETCM_symbol <- unique(ETCM$gene)

herb_targets <- unlist(unique(c(TCMSP_unique, ETCM_symbol)))



venn_list <- list(
  DEGs = degs_unique,
  Herb = herb_targets
)
library(ggvenn)
result <- Reduce(intersect, venn_list)
g1<-ggvenn(
  data = venn_list,         # 数据列表
  columns = NULL,           # 对选中的列名绘图，最多选择4个，NULL为默认全选
  show_elements = F,        # 当为TRUE时，显示具体的交集情况，而不是交集个数
  label_sep = "\n",         # 当show_elements = T时生效，分隔符 \n 表示的是回车的意思
  show_percentage = T,      # 显示每一组的百分比
  digits = 1,               # 百分比的小数点位数
  fill_color = c("#66c2a5", "#fc8d62"), # 填充颜色
  fill_alpha = 0.5,         # 填充透明度
  stroke_color = "white",   # 边缘颜色
  stroke_alpha = 0.5,       # 边缘透明度
  stroke_size = 0.5,        # 边缘粗细
  stroke_linetype = "solid", # 边缘线条 # 实线：solid  虚线：twodash longdash 点：dotdash dotted dashed  无：blank
  set_name_color = "black", # 组名颜色
  set_name_size = 6,        # 组名大小
  text_color = "black",     # 交集个数颜色
  text_size = 6             # 交集个数文字大小
)
g1
save_plots("01.DEGs_herb_venn", g1, 
           #path = "results/plots", 
           width = 4, 
           height = 4)
write.csv(
  data.frame(Gene_symbol = result),  # 转换为带列名的数据框
  file = "02.DEGs_Herb_venn.csv",             # 输出路径
  row.names = FALSE                # 禁用行号
)

