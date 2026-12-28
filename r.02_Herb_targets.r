
rm(list = ls()); gc()
# 定义两个变量，output 和 ORIGINAL_DIR
ORIGINAL_DIR <- "/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4"
output <- file.path(ORIGINAL_DIR, "02_Herb_targets")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)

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
write.csv(
  data.frame(Gene_symbol = herb_targets),  # 转换为带列名的数据框
  file = "05.Herb_targets.csv",             # 输出路径
  row.names = FALSE                # 禁用行号
)
