library(tidyverse)
library(caret)
library(e1071)  # 支持向量机所需

setwd("/Users/a123123/Downloads/GSE57218")
#expr <- read.csv("GSE117999.csv", row.names = 1)
expr <- read.csv("GSE57218data.csv", row.names = 1)
# 筛选的 153 个氧化应激相关差异基因
gene_list <- read.csv("17gen.csv")$ID
expr_sub <- expr[rownames(expr) %in% gene_list, ]
#gene_list<- c("COL2A1", "CYBA", "SERPINE1")
#selected_genes=gene_list 
# 临床表型信息
clin <- read.csv("GSE57218clinical.csv")  # 包含 ID, group, sex, age
#clin <- read.csv("GSE11799group.csv")  # 包含 ID, group, sex, age


# 转置表达数据：样本 × 基因
expr_t <- t(expr_sub)
expr_t <- as.data.frame(expr_t)
expr_t$group <- factor(clin$group)
# 转置表达矩阵
expr_mat <- t(expr_sub)  # 保证是 sample × gene

# 对齐样本顺序
expr_mat <- expr_mat[match(clin$ID, rownames(expr_mat)), ]

# 添加分组标签
df_svm <- data.frame(expr_mat, group = factor(clin$group, levels = c(0, 1), labels = c("Normal", "OA")))

# 控制参数
ctrl <- rfeControl(functions = caretFuncs, 
                   method = "cv", 
                   number = 10)

# 设定候选特征数量范围（可根据 gene 数量调整）
sizes <- seq(2, length(gene_list), by = 1)

# SVM-RFE 主函数
set.seed(123)
rfe_result <- rfe(x = df_svm[, -ncol(df_svm)],
                  y = df_svm$group,
                  sizes = sizes,
                  rfeControl = ctrl,
                  method = "svmRadial")  # 使用 RBF 核

library(caret)
library(e1071)

ctrl <- rfeControl(
  functions = caretFuncs,
  method = "cv",
  number = 10,
  verbose = TRUE,
  returnResamp = "final"
)

# 控制最多只尝试 2 到 7 个特征
sizes <- 2:5

set.seed(123)
rfe_result <- rfe(
  x = df_svm[, -ncol(df_svm)],
  y = df_svm$group,
  sizes = sizes,
  rfeControl = ctrl,
  method = "svmRadial",
  tuneLength = 3
)




# 查看结果
print(rfe_result)

svm_genes <- predictors(rfe_result)
print(svm_genes)

plot(rfe_result, type = c("g", "o"))  # 性能 vs 特征数量


# 提取交叉验证误差（准确率 -> 分类误差 = 1 - accuracy）
accuracy <- rfe_result$results$Accuracy
n_features <- rfe_result$results$Variables
error_rate <- 1 - accuracy

# 绘图
plot(n_features, error_rate,
     type = "o", col = "darkgreen", lwd = 2, pch = 21,
     xlab = "Number of Features", ylab = "Classification Error Rate",
     main = "SVM-RFE Cross-Validated Error",
     ylim = c(min(error_rate) - 0.01, max(error_rate) + 0.01))

# 高亮最优点（误差最小）
best_idx <- which.min(error_rate)
points(n_features[best_idx], error_rate[best_idx],
       col = "red", pch = 19)
text(n_features[best_idx], error_rate[best_idx],
     labels = paste0("n=", n_features[best_idx], " (", round(error_rate[best_idx], 3), ")"),
     pos = 3, col = "red", cex = 0.9)


















