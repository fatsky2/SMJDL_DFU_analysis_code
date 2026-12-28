
rm(list = ls())
setwd("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4")
if (! dir.exists("./07_ML_plot")){
  dir.create("./07_ML_plot")
}
setwd("./07_ML_plot")


library(lance)
library(dplyr)
library(caret)



# 01 SVM-RFE ------

rm(list = ls())
setwd("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML_plot")
if (! dir.exists("./SVM-RFE")){
  dir.create("./SVM-RFE")
}
setwd("./SVM-RFE")
source('/data/nas1/zhangyudi/pipeline/r.color.R')  

library(caret)
library(e1071) 
load("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML/dat.Rdata")
dat$type <- ifelse(dat$type == '0', 'control', 'case') %>% as.factor()


i <- 71
set.seed(i)

dat1 <- dat
control <- rfeControl(functions = caretFuncs, method = "cv", number = nfolds.num)

## 执行SVM-RFE算法
results <- caret::rfe(
  dat1[, 1:(ncol(dat1)-1)],
  dat1[, ncol(dat1)],
  sizes = 1:(ncol(dat1)-1),
  rfeControl = control,
  method = "svmRadial"
)

## 保留结果
svmrfe_result <- caret::predictors(results)
write.csv(svmrfe_result,file = '01.svmrfe.csv')

# 绘制结果
# 找最大 Accuracy 的索引
accuracy_data <- results$results

min_idx <- which.max(accuracy_data$Accuracy)

pdf(file = paste0("01.SVM_RFE_Accuracy.pdf"),width = 5,height = 4,family = 'Times')
a <- dev.cur()   #记录pdf设备
png(file = paste0("01.SVM_RFE_Accuracy.png"),width = 5, height=4, units="in", res=300,family = 'Times') 
dev.control("enable")
par(mar = c(4,4,2,2));#下、左、上、右

# 用 accuracy_data 自己画
plot(accuracy_data$Variables, accuracy_data$Accuracy,
     type = "o",
     col = palettes$greypink$discrete(8)[6],
     lwd = 2,
     pch = 1,
     cex = 1.5,
     xlab = "Variables",
     ylab = "Accuracy (Cross-Validation)"
)

# 插入 highlight 点
points(accuracy_data$Variables[min_idx], accuracy_data$Accuracy[min_idx],
       pch = 19, col = palettes$greypink$discrete(8)[7], cex = 1.2)
text(accuracy_data$Variables[min_idx],
     accuracy_data$Accuracy[min_idx],
     labels = paste0("Maximum Accuracy = ", round(max(accuracy_data$Accuracy), 3)),
     pos = 2,        # 3=上方
     cex = 0.9,
     offset = 1.5, #距离
     
     col = palettes$greypink$discrete(8)[7])
dev.off()
dev.off()

accuracy_data <- results$results
accuracy_data$error_rate <- 1 - accuracy_data$Accuracy

min_idx <- which.min(accuracy_data$error_rate)

pdf("02.SVM_RFE_ErrorRate.pdf", width = 6, height = 5, family = 'Times')
par(mar = c(4,4,2,2))
plot(accuracy_data$Variables, accuracy_data$error_rate,
     type = "o", col = palettes$greypink$discrete(8)[6], lwd = 2, pch = 1, cex = 1.5,
     xlab = "Variables", ylab = "Error Rate (Cross-Validation)")
points(accuracy_data$Variables[min_idx], accuracy_data$error_rate[min_idx],
       pch = 19, col = palettes$greypink$discrete(8)[7], cex = 1.2)  
text(accuracy_data$Variables[min_idx],
     accuracy_data$error_rate[min_idx],
     labels = paste0("Minimum Error = ",round(min(accuracy_data$error_rate),3)),
     pos = 4,        # 3=上方
     cex = 0.9,
     offset = 1.5, #距离
     
     col = palettes$greypink$discrete(8)[7])
dev.off()

png("02.SVM_RFE_ErrorRate.png", width = 6, height = 5, units = 'in', res = 300, family = 'Times')
par(mar = c(4,4,2,2))
plot(accuracy_data$Variables, accuracy_data$error_rate,
     type = "o", col = palettes$greypink$discrete(8)[6], lwd = 2, pch = 1, cex = 1.5,
     xlab = "Variables", ylab = "Error Rate (Cross-Validation)")
points(accuracy_data$Variables[min_idx], accuracy_data$error_rate[min_idx],
       pch = 19, col = palettes$greypink$discrete(8)[7], cex = 1.2)
text(accuracy_data$Variables[min_idx],
     accuracy_data$error_rate[min_idx],
     labels = paste0("Minimum Error = ",round(min(accuracy_data$error_rate),3)),
     pos = 2,        # 3=上方
     cex = 0.9,
     offset = 1.5, #距离
     
     col = palettes$greypink$discrete(8)[7])
dev.off()

# 报告输出
collapse_genes <- function(genes, sep = "、") {
  gene_count <- length(genes)
  gene_str <- paste(genes, collapse = sep)
  paste0("共筛选出", gene_count, "个特征基因：", gene_str)
}

collapse_genes(svmrfe_result)


save.image("svm-rfe.Rdata")
# 02 RF ------

rm(list = ls())

library(lance)
library(dplyr)
library(randomForest)
library(caret)
library(ggplot2)

setwd("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML_plot")
if (! dir.exists("./RF")){
  dir.create("./RF")
}
setwd("./RF")
source('/data/nas1/zhangyudi/pipeline/r.color.R')  

load("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML/dat.Rdata")


# 单个seed ----------------
set.seed(25)

## 定义交叉验证参数
cv_folds <- createFolds(dat$type, k = nfolds.num, list = TRUE)
ntree_range <- seq(1, 100, by = 1) ## 固定测试100颗树
cv_error <- c()

## 遍历树的数量，进行K折交叉验证
#ntree <- 1
#fold <- cv_folds[[1]]
for (ntree in ntree_range) {
  fold_errors <- c()
  for (fold in cv_folds) {
    train_data <- dat[-fold, ]
    test_data <- dat[fold, ]
    
    rf_model <- randomForest(type ~ ., data = train_data, ntree = ntree)
    predictions <- predict(rf_model, newdata = test_data)
    fold_error <- mean(predictions != test_data$type)
    fold_errors <- c(fold_errors, fold_error)
  }
  
  # 计算当前树数量的平均错误率
  cv_error <- c(cv_error, mean(fold_errors))
}

# 找到错误率最低的树的数量
cv_results <- data.frame(ntree = ntree_range, error = cv_error)
optimal_ntree <- cv_results$ntree[which.min(cv_results$error)]
cat("Optimal number of trees (CV):", optimal_ntree, "\n")

# 使用最佳树的数量构建最终的随机森林模型
final_rf_model <- randomForest(type ~ ., data = dat, ntree = optimal_ntree, importance = TRUE)

# 提取特征重要性并准备数据框
importance_scores <- importance(final_rf_model)
importance_df <- data.frame(Feature = rownames(importance_scores),
                            Importance = importance_scores[, "MeanDecreaseGini"])
# 选择top基因
ifelse (ncol(dat)-1 >= 13,top <- 10,
        ifelse(ncol(dat)-1 > 5, top <- 5, top <- 3))
top_features <- importance_df[order(importance_df$Importance, decreasing = TRUE), ][1:top, ]
top_features <- top_features[!top_features$Importance == 0,] ## 

write.csv(top_features,file = '01.RF_importance.csv',row.names = F,quote = F)


optimal_ntree <- cv_results$ntree[which.min(cv_results$error)]
cat("Optimal number of trees:", optimal_ntree, "\n")
# 3



p <- ggplot(cv_results, aes(x = ntree, y = error)) +
  geom_line(color = palettes$greypink$discrete(8)[6], size = 1) +  # 更换为更美观的颜色和线条宽度
  geom_point(color = palettes$greypink$discrete(8)[3], size = 3, shape = 21, fill = "white") +  # 调整点的颜色、大小和形状
  labs(title = "OOB Error Rate vs. Number of Trees",
       x = "Number of Trees",
       y = "OOB Error Rate") +
  geom_vline(xintercept = cv_results$ntree[which.min(cv_results$error)], size = 0.8, 
             color = palettes$greypink$discrete(8)[7], linetype = 2) +
  theme_bw() +
  annotate("text", x = cv_results$ntree[which.min(cv_results$error)], y = -0.01, 
           label =paste0("ntree = ",cv_results$ntree[which.min(cv_results$error)]), 
           colour = palettes$greypink$discrete(8)[7],
           size = 3.5, fontface = "bold") +
  theme(
    axis.text.x = element_text(size = 12, color = "black"),  # X轴文本大小和颜色
    axis.text.y = element_text(size = 14, color = "black"),  # Y轴文本大小和颜色
    axis.title.x = element_text(size = 14, face = "plain"),  # X轴标题加粗
    axis.title.y = element_text(size = 14, face = "plain"),  # Y轴标题加粗
    plot.title = element_text(hjust = 0.5, size = 16, face = "plain"),  # 标题居中加粗
    panel.grid.major = element_line(color = "#e0e0e0", linetype = "dashed"),  # 主网格线颜色和样式
    panel.grid.minor = element_blank(),  # 隐藏次要网格线
    panel.background = element_rect(fill = "white", color = NA),  # 面板背景色
    plot.background = element_rect(fill = "#f9f9f9")  # 整个图表背景色
  )
# ggsave('04_RF_select_ntree.png', p, w = 12, h = 6, dpi = 600)
# ggsave('04_RF_select_ntree.pdf', p, w = 12, h = 6)

pdf(file = paste0("01_RF_select_ntree.pdf"),width = 8, height = 5,family='Times')
a <- dev.cur()
png(file = paste0("01_RF_select_ntree.png"),width = 8, height = 5, units="in", res=600,family='Times')
dev.control("enable")
par(mar = c(2,2,2,2),cex=1.5,family="Times")
print(p)
dev.copy(which = a)
dev.off()
dev.off()



importance_df_selected <- top_features[order(-top_features$Importance), ]
library(ggplot2)
p1 <- ggplot(importance_df_selected, aes(x = reorder(Feature, Importance), y = Importance, fill = Importance)) +
  geom_bar(stat = "identity", width = 0.7) +
  coord_flip() +
  # scale_fill_gradient(low = "#92C5DE", high = "#DC0000B2") +  # 渐变色从浅蓝到深红
  scale_fill_gradientn(colors = palettes$greypink$continuous(100)) +
  
  labs(x = "Gene", y = "Importance", title = "Feature Importance") +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 12, color = "black"),  # X轴文本大小和颜色
    axis.text.y = element_text(size = 14, color = "black"),  # Y轴文本大小和颜色
    axis.title.x = element_text(size = 14, face = "plain"),  # X轴标题加粗
    axis.title.y = element_text(size = 14, face = "plain"),  # Y轴标题加粗
    plot.title = element_text(hjust = 0.5, size = 16, face = "plain"),  # 标题居中加粗
    panel.grid.major = element_line(color = "#e0e0e0", linetype = "dashed"),  # 主网格线颜色和样式
    panel.grid.minor = element_blank(),  # 隐藏次要网格线
    panel.background = element_rect(fill = "white", color = NA),  # 面板背景色
    plot.background = element_rect(fill = "#f9f9f9")  # 整个图表背景色
  )
p1
# ggsave('03_RF_importance.png', p1, w = 11, h = 6, dpi = 600)
# ggsave('03_RF_importance.pdf', p1, w = 11, h = 6)
pdf(file = paste0("01_RF_importance.pdf"),width = 8, height = 5,family='Times')
a <- dev.cur()
png(file = paste0("01_RF_importance.png"),width = 8, height = 5, units="in", res=600,family='Times')
dev.control("enable")
par(mar = c(2,2,2,2),cex=1.5,family="Times")
print(p1)
dev.copy(which = a)
dev.off()
dev.off()

collapse_genes <- function(genes, sep = "、") {
  gene_count <- length(genes)
  gene_str <- paste(genes, collapse = sep)
  paste0("共筛选出", gene_count, "个特征基因：", gene_str)
}

collapse_genes(top_features$Feature)
# [1] "共筛选出3个特征基因：RORA、P2RX7、FYN"

save.image("RF.Rdata")

# 03 Boruta ---------

rm(list = ls())

library(lance)
library(dplyr)
library(Boruta)

setwd("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML_plot")
if (! dir.exists("./Boruta")){
  dir.create("./Boruta")
}
setwd("./Boruta")
source('/data/nas1/zhangyudi/pipeline/r.color.R')  

load("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML/dat.Rdata")

library(Boruta)

i <- 1
set.seed(i)

## 执行Boruta算法
res.Boruta <- Boruta(x = dat[, 1:(ncol(dat)-1)], y = as.factor(dat[, ncol(dat)]))

## 保留结果
Boruta <- attStats(res.Boruta)
boruta_geneids<-sort(Boruta[Boruta$decision=='Confirmed',]%>%rownames(.))

boruta.train <- Boruta(x = dat[, 1:(ncol(dat)-1)], y = as.factor(dat[, ncol(dat)]))
print(boruta.train)
lz = lapply(1:ncol(boruta.train$ImpHistory),function(i)
  boruta.train$ImpHistory[is.finite(boruta.train$ImpHistory[,i]),i])

names(lz) = colnames(boruta.train$ImpHistory)
Labels = sort(sapply(lz,median))
# final.boruta <- TentativeRoughFix(boruta.train)

# 直接提取原始特征选择状态
boruta.df <- attStats(boruta.train)

# 只保留 decision 为 Confirmed 的基因
borutagene <- boruta.df[boruta.df$decision == "Confirmed", ]
boruta_result <- rownames(borutagene)

# 保存
write.csv(boruta_result, '02.boruta_result.csv', row.names = FALSE)


# 保存为PDF文件
# 定义图例参数（全局复用）
legend_labels <- c("Confirmed", "Tentative", "Rejected", "Shadow") # Boruta四类特征 
legend_colors <- c(palettes$greypink$discrete(4)[2],
                   palettes$greypink$discrete(4)[3],
                   palettes$greypink$discrete(4)[1],
                   palettes$greypink$discrete(4)[4])
pdf('01.Boruta_Importance.pdf', width = max(10, ncol(boruta.train$ImpHistory)/5), height = 7,family = 'Times')
par(oma = c(3,1,3,7), mar = c(5,5,2,1)) # 右侧增加空间给图例 

# 绘制主图 
plot(boruta.train,  
     xlab = "", 
     ylab = "Importance (Z-Score)", 
     xaxt = "n", 
     colCode = legend_colors,
     main = "Variable Importance from Boruta Analysis",
     cex.main  = 1.5,
     cex.lab  = 1.2,
     cex.axis  = 1.1)

# 添加坐标轴标签 
axis(side = 1, las = 2, 
     labels = names(Labels), 
     at = 1:ncol(boruta.train$ImpHistory),  
     cex.axis  = 1)

# 添加网格线 
grid(nx = NULL, ny = NULL, 
     col = "lightgray", 
     lty = "dotted")

# 添加图例（右侧外部区域）
legend(x = par("usr")[2] + 0.5, # 右侧对齐 
       y = par("usr")[4],        # 顶部对齐 
       legend = legend_labels,
       fill = legend_colors,
       border = NA,
       xpd = NA,                 # 允许外部绘图 
       bty = "n",                # 无边框 
       title = "Feature Status",
       title.adj  = 0.2,
       cex = 0.9)

dev.off() 

png('01.Boruta_Importance.png',  width = max(10, ncol(boruta.train$ImpHistory)/5), height = 7, units = 'in', res = 600)
par(oma = c(3,1,3,7), mar = c(5,5,2,1)) # 右侧增加空间给图例 

# 绘制主图 
plot(boruta.train,  
     xlab = "", 
     ylab = "Importance (Z-Score)", 
     xaxt = "n", 
     colCode = legend_colors,
     main = "Variable Importance from Boruta Analysis",
     cex.main  = 1.5,
     cex.lab  = 1.2,
     cex.axis  = 1.1)

# 添加坐标轴标签 
axis(side = 1, las = 2, 
     labels = names(Labels), 
     at = 1:ncol(boruta.train$ImpHistory),  
     cex.axis  = 1)

# 添加网格线 
grid(nx = NULL, ny = NULL, 
     col = "lightgray", 
     lty = "dotted")

# 添加图例（右侧外部区域）
legend(x = par("usr")[2] + 0.5, # 右侧对齐 
       y = par("usr")[4],        # 顶部对齐 
       legend = legend_labels,
       fill = legend_colors,
       border = NA,
       xpd = NA,                 # 允许外部绘图 
       bty = "n",                # 无边框 
       title = "Feature Status",
       title.adj  = 0.2,
       cex = 0.9)

dev.off() 


# 报告输出
collapse_genes <- function(genes, sep = "、") {
  gene_count <- length(genes)
  gene_str <- paste(genes, collapse = sep)
  paste0("共筛选出", gene_count, "个特征基因：", gene_str)
}

collapse_genes(boruta_result)
# [1] 22个特征基因：FYN、RORA、MAPKAPK5、P2RX7、JAK2、CDC7、MAPK3、PIK3CG、DUSP3、GAPDH、HMGCR、MAP2K2、CDK4、QDPR、MAP2K1、CES2、TYMS、PDE4B、CA13、PTPN1、MAP3K5、PSENEN"


save.image("Boruta.Rdata")


# 04.xgboost--------
rm(list = ls())
setwd("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML_plot")
if (! dir.exists("./xgboost")){
  dir.create("./xgboost")
}
setwd("./xgboost")
source('/data/nas1/zhangyudi/pipeline/r.color.R')  

load("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML/dat.Rdata")


library(lance)
library(dplyr)
library(xgboost)
library(caret)
library(Matrix)

i <- 10
set.seed(i)

## 只针对eta进行调整，nrounds固定为 200
grid <- expand.grid(nrounds = c(30),
                    colsample_bytree = 1, ## 默认6
                    min_child_weight = 1, ## 默认1
                    eta = c(0.001,0.01,0.1,0.3),
                    gamma = c(0), ## 默认0
                    subsample = 0.5, ## 防止过拟合
                    max_depth = c(6) ## 默认6
)

## 参数调优
cntrl <- trainControl(method = "cv", ## 交叉验证
                      number = nfolds.num,#交叉验证的次数
                      verboseIter = F,
                      returnData = F,
                      returnResamp = "final",
                      search = "grid" # random随机搜索，默认grid网格搜索
)

train.xgb <- train(x = dat[, -ncol(dat)],
                   y = as.factor(dat[, ncol(dat)]),
                   trControl = cntrl,
                   tuneGrid = grid,
                   method = "xgbTree")

## 训练xgboost模型
train_matrix <- sparse.model.matrix(type ~.-1, data = dat)
traindata1<- data.matrix(dat[,-ncol(dat)])
traindata2 <- Matrix(traindata1,sparse = T)
train_y <- as.numeric(dat[,ncol(dat)])-1 ## 将因变量转换为numeric类型，-1是为了从0开始计数

traindata <- list(data=traindata2,label=train_y)
dtrain <- xgb.DMatrix(data = traindata$data, label = traindata$label)
res.xgb <- xgboost(data = dtrain, objective = 'binary:logistic', 
                   nround = 200,
                   eta = train.xgb[["finalModel"]][["tuneValue"]][["eta"]],
                   colsample_bytree = 1,
                   min_child_weight = 1, 
                   gamma = c(0), 
                   subsample = 0.5, 
                   max_depth = c(6) 
)

xgb_importance <- xgb.importance(train_matrix@Dimnames[[2]], model = res.xgb)   
xgb_importance $Feature<-gsub('.','-',xgb_importance $Feature,fixed = T )
ggplot(xgb_importance, aes(x = reorder(Feature, Gain), y = Gain, fill = Gain)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_bw() +
  scale_fill_gradientn(colors = palettes$greypink$continuous(100)) +  # 连续渐变色
  theme(
    plot.title = element_text(size = 24, color = 'black', face = "bold", family = 'Times'),
    axis.title.x = element_text(size = 18, color = 'black', face = "bold", family = 'Times'),
    axis.text.x = element_text(size = 16, color = 'black', face = "bold", family = 'Times'),
    axis.title.y = element_blank(),
    axis.text.y = element_text(size = 16, color = "black", face = "bold", family = 'Times'),
    legend.title = element_text(size = 20, color = "black", face = "bold", family = 'Times'),
    legend.text = element_text(size = 18, color = "black", face = "bold", family = 'Times')
  ) +
  labs(x = "gene", y = "Gain", fill = "Gain") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        title = element_text(size = 20, color = "black", face = "bold", family = 'Times'),
        strip.text = element_text(size = 14, family = "Times", face = "bold"))
ggsave('01.XGBoost_importance.pdf',w=8,h=5)
ggsave('01.XGBoost_importance.png',w=8,h=5)
#write.csv(xgb_importance,'05.XGBoost_importance.csv',quote=F,row.names=F)
write.csv(xgb_importance$Feature,"02.xgb_geneids.csv")

# 报告输出
collapse_genes <- function(genes, sep = "、") {
  gene_count <- length(genes)
  gene_str <- paste(genes, collapse = sep)
  paste0("共筛选出", gene_count, "个特征基因：", gene_str)
}

collapse_genes(xgb_importance$Feature)
# [1] "共筛选出6个特征基因：BCL2、MAPK3、TNF、KDR、SRC、TLR4"
save.image(file = "xgboost.Rdata")

# 取交集-----------
rm(list = ls())
setwd("/data/nas1/zhangyudi/project/refine/2611/32_KYGW-80402-4/07_ML_plot")


degs1 <- read.csv("./RF/01.RF_importance.csv")$Feature
degs3 <- read.csv("./xgboost/02.xgb_geneids.csv")$x
degs4 <- read.csv("./SVM-RFE/01.svmrfe.csv")$x


test1 <- intersect(degs1,degs3)

test2 <- intersect(test1,degs4)



collapse_genes <- function(genes, sep = "、") {
  gene_count <- length(genes)
  gene_str <- paste(genes, collapse = sep)
  paste0("共筛选出", gene_count, "个特征基因：", gene_str)
}

collapse_genes(test2)
write.csv(test2,file = 'final_ml_resut.csv')


library('ggvenn')
# 创建一个包含两个基因列表的列表，并修改标签名字
gene_lists <- list( "SVM-RFE" = degs4,

                    "XGBoost" = degs3,
                    "RF" = degs1)
                    

# 绘制韦恩图
venn_plot <- ggvenn(gene_lists, fill_color = c("#E64B35", "#4DBBD5","#00A087","#3C5488"),
                    set_name_size = 5, text_size = 5
                    ,show_percentage = TRUE
)

# 保存PDF格式
ggsave("01.venn.pdf", venn_plot, device = "pdf", width = 8, height = 6)

# 保存PNG格式
ggsave("01.venn.png", venn_plot, device = "png", width = 8, height = 6)


save.image(file = "ML_plot.Rdata")
