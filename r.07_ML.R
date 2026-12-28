rm(list = ls())
setwd("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4")
if (! dir.exists('./07_ML')){
  dir.create('./07_ML')
}
setwd('./07_ML')

library(lance)
library(dplyr)
library(readr)


## 准备表达数据
intersect <- read.csv("../06_PPI/cleanMCCtop10.csv")$Name

# dat_expr = readRDS("/data/nas1/zhangyudi/pipeline/GEO/GSE80432/dat_GSE80432.RDS") %>% lc.tableToNum
dat_expr <- read.csv("../01_GSE80178_GSE68183_merge_DEG/03_expression_after_ComBat.csv",row.names = 1) %>% lc.tableToNum

## 判断表达数据是否经过log处理
ex <- dat_expr 
qx <- as.numeric(quantile(ex, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) { ex[which(ex <= 0)] <- NaN
exprSet <- log2(ex)
print("log2 transform finished")}else{print("log2 transform not needed")}
range(dat_expr)

group <- read_csv("../01_GSE80178_GSE68183_merge_DEG/02_merged_group_info.csv")
group <- group[,c(1,2)]
# group <- group[,c(2,3)]
colnames(group) <- c('sample', 'type')


dat <- dat_expr[intersect,group$sample] %>% t %>% as.data.frame()

dat <- merge(dat, group, by.x = 'row.names', by.y = 'sample') %>% tibble::column_to_rownames(var = 'Row.names')

table(dat$type)

dat$type <- ifelse(dat$type == 'Control', 0, 1) %>% as.factor() ## Control为对照样本
colnames(dat) <- gsub("-", "_", colnames(dat)) ## 如果有基因symbol中有-，有些算法会报错，运行结束后再换回来

## 判断数据格式是否符合要求
is_valid_dataframe <- function(df) {
  last_col_is_char <- colnames(df)[ncol(df)] == "type"
  type_column_is_valid <- all(df[[ncol(df)]] %in% c("0", "1")) && length(unique(df[[ncol(df)]])) == 2
  all_numeric <- all(sapply(df[, -ncol(df)], is.numeric))
  return(last_col_is_char && type_column_is_valid && all_numeric)
}
is_valid_dataframe(dat)  ## 返回TRUE可继续分析

## 符合要求才会保存变量
if (is_valid_dataframe(dat)) { 
  rm(list = setdiff(ls(), "dat"))
  ifelse (nrow(dat) > 1000, nfolds.num <- 10, ifelse(nrow(dat) > 15, nfolds.num <- 5, nfolds.num <- 3)) ## 设置交叉检验折数
  max_time <- 960 * 60  ## 设置运行时间，单位是秒
  save.image(file = 'dat.Rdata')
}



