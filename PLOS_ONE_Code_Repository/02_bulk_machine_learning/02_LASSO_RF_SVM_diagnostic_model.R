library(broom)
# 表达矩阵
setwd("/Users/a123123/Downloads/GSE57218")
#expr <- read.csv("GSE117999.csv", row.names = 1)
expr <- read.csv("GSE57218data.csv", row.names = 1)# 筛选的 153 个氧化应激相关差异基因
gene_list <- read.csv("17gen.csv")$ID
expr_sub <- expr[rownames(expr) %in% gene_list, ]
#gene_list<- c("COL2A1", "CYBA", "SERPINE1")
#selected_genes=gene_list 
# 临床表型信息
clin <- read.csv("GSE57218clinical.csv")  # 包含 ID, group, sex, age
#clin <- read.csv("GSE11799group.csv")  # 包含 ID, group, sex, age
library(broom)

# 转置表达数据：样本 × 基因
expr_t <- t(expr_sub)
expr_t <- as.data.frame(expr_t)
expr_t$group <- factor(clin$group)

# 遍历所有基因做单因素逻辑回归

library(broom)



univar_res <- lapply(colnames(expr_t)[-ncol(expr_t)], function(gene) {
  fml <- as.formula(paste("group ~ `", gene, "`", sep = ""))
  
  model <- tryCatch({
    glm(fml, data = expr_t, family = binomial)
  }, error = function(e) return(NULL))  # 捕获错误，跳过失败项
  
  if (!is.null(model)) {
    result <- tryCatch(tidy(model)[2, c("term", "estimate", "p.value")],
                       error = function(e) return(NULL))
    return(result)
  } else {
    return(NULL)
  }
})

# 合并结果，移除空项
univar_df <- do.call(rbind, univar_res[!sapply(univar_res, is.null)])
univar_df <- univar_df[univar_df$p.value < 0.05, ]
selected_genes <- univar_df$term


library(glmnet)

X <- t(expr_sub[gene_list, ])
y <- factor(clin$group)
# 删除含 NA 的样本（行）
X <- X[, colSums(is.na(X)) < nrow(X)]  # 删除全为 NA 的列]



# 然后再建模


fit_lasso <- cv.glmnet(X, y, family = "binomial", alpha = 1)
lasso_genes <- rownames(coef(fit_lasso, s = "lambda.min"))[which(coef(fit_lasso, s = "lambda.min") != 0)]
lasso_genes <- setdiff(lasso_genes, "(Intercept)")
# 路径图：每个 λ 下系数路径
plot(fit_lasso$glmnet.fit, xvar = "lambda", label = TRUE)
title("1")

# 交叉验证误差曲线图（带最优 lambda 指示）
plot(fit_lasso)
title("Cross-Validation Curve")
abline(v = log(fit_lasso$lambda.1se), col = "red", lty = 2)
cat("Best lambda.min =", fit_lasso$lambda.min, "\n")
cat("Best lambda.1se =", fit_lasso$lambda.1se, "\n")

pdf("cv_lasso_plot.pdf", width = 10, height = 6)
plot(fit_lasso)
abline(v = log(fit_lasso$lambda.1se), col = "red", lty = 2)
title("Cross-Validation Curve")
dev.off()


library(randomForest)

rf <- randomForest(x = X, y = y, importance = TRUE, ntree = 500)
rf_genes <- names(sort(importance(rf, type = 2)[,1], decreasing = TRUE)[1:30])  # 取 top30 重要基因


library(caret)

ctrl <- rfeControl(functions = caretFuncs, method = "cv", number = 5)
svm_profile <- rfe(X, y, sizes = c(5, 10, 15, 20), rfeControl = ctrl)
svm_genes <- predictors(svm_profile)


core_genes <- Reduce(intersect, list(lasso_genes, rf_genes, svm_genes))
core_genes=lasso_genes
print(lasso_genes)
core_genes <- c("TF", "NDUFA8", "COMT", "TSPO", "HTRA1")
lasso_genes <- c("HTRA1" , "COL2A1", "SPP1" ,  "TF"  ,  "CYBA"  , "SERPINE1","STEAP1")  
lasso_genes <- c( "LCN2", "SPP1" ,  "LOX"  ,   "CYBA"  , "HBB","CCL4")
lasso_genes <- c(  "SPP1" ,"CYBA" )
# 训练集表达矩阵
expr <- read.csv("GSE57218data.csv", row.names = 1)
expr_core <- t(expr[lasso_genes, ])  # 转置为 样本 × 基因

# 临床分组标签
clin <- read.csv("GSE57218clinical.csv")  # 包含 ID, group
expr_core <- expr_core[match(clin$ID, rownames(expr_core)), ]
df_train <- data.frame(expr_core, group = factor(clin$group, levels = c(0,1), labels = c("Normal", "OA")))

library(rms)

dd <- datadist(df_train)
options(datadist = "dd")
print(lasso_genes)
fit_logit <- lrm(group ~ COL2A1 +HTRA1+CYBA+GLRX+TF+SPP1+STEAP1, data = df_train, x = TRUE, y = TRUE)
fit_logit <- lrm(group ~CYBA+SPP1 , data = df_train, x = TRUE, y = TRUE)

#fit_logit <- lrm(group ~ expr_core, data = df_train, x = TRUE, y = TRUE)
library(pROC)

pred_prob <- predict(fit_logit, type = "fitted")
roc_train <- roc(df_train$group, pred_prob)
library(pROC)


# 构建坐标
fpr <- 1 - roc_train$specificities
tpr <- roc_train$sensitivities

# 使用 base plot 自定义
plot(fpr, tpr,
     type = "l",
     col = "#e60000",
     lwd = 2,
     xlab = "1 - Specificity",
     ylab = "Sensitivity",
     main = "Training ROC: GSE57218",
     xlim = c(0, 1),
     ylim = c(0, 1))

# 添加对角线
abline(a = 0, b = 1, lty = 2, col = "black")

# 添加 AUC
auc_val <- auc(roc_train)
text(0.6, 0.2, paste("AUC:", round(auc_val, 3)), col = "#e60000")


nom <- nomogram(fit_logit, fun = plogis,
                fun.at = c(0.1, 0.3, 0.5, 0.7, 0.9),
                lp = TRUE)
plot(nom, cex.var = 1.1, cex.axis = 1.1, xfrac = 0.4)

# 线性预测值（logit score）
df_train$risk_score <- predict(fit_logit, type = "lp")

# 转换为预测概率
df_train$predicted_prob <- plogis(df_train$risk_score)

# 输出风险评分表（ID、真实分组、风险得分、预测概率）
risk_table <- data.frame(
  ID = clin$ID,
  Group = df_train$group,
  RiskScore = df_train$risk_score,
  PredictedProb = df_train$predicted_prob
)

# 按风险得分排序
risk_table <- risk_table[order(risk_table$RiskScore, decreasing = TRUE), ]
head(risk_table)

# Bootstrap 校准，推荐 B = 1000
cal <- calibrate(fit_logit, method = "boot", B = 1000)

plot(cal, 
     xlab = "Predicted Probability", 
     ylab = "Observed Probability",
     main = "Calibration Curve - OA Risk Model",
     col = "blue", lwd = 2)



pdf("训练集校准图最终1.pdf", width = 6, height = 5)
plot(cal,
     xlim = c(0, 1), ylim = c(0, 1),
     col = "red", lwd = 2,
     xlab = "Predicted Probability", ylab = "Observed Probability",
     main = "Training")
abline(0, 1, lty = 2, col = "gray")
dev.off()


# 表达矩阵（gene × sample）

#expr_valid=dat
#write.csv(expr_valid,"GSE117999log2.csv")
expr_valid <- read.csv("GSE114007log2.csv", row.names = 1)
group_valid <- read.csv("/Users/a123123/Downloads/GSE114007/GSE114007linchuang.csv")  # 包含 ID 和 group（"normal"/"tumor#expr_valid <- read.csv("GSE57218data.csv", row.names = 1)
#group_valid <- read.csv("GSE57218clinical.csv")  # 包含 ID 和 group（"normal"/"tumor"

#expr_valid <- read.csv("GSE117999.csv", row.names = 1)
#group_valid <- read.csv("GSE11799group.csv")  # 包含 ID 和 group（"normal"/"tumor"
# 核心基因
#core_genes <- c("LENG8", "DDIT3", "SOD3", "ENO1", "JUP")

# 转置为 sample × gene，确保有核心基因
expr_valid_sub <- t(expr_valid[lasso_genes, ])

# 保留交集样本
common_ids <- intersect(rownames(expr_valid_sub), group_valid$ID)
expr_valid_sub <- expr_valid_sub[common_ids, ]
group_valid_sub <- group_valid[group_valid$ID %in% common_ids, ]

# 构建验证集数据框
df_valid <- data.frame(expr_valid_sub)
df_valid$group <- factor(ifelse(group_valid_sub$group == "OA", 1, 0), 
                         levels = c(0, 1), labels = c("Normal", "OA"))

library(pROC)

# 预测概率
pred_valid <- predict(fit_logit, newdata = df_valid, type = "fitted")

# ROC 分析
roc_valid <- roc(df_valid$group, pred_valid)
library(pROC)




# 构建坐标
fpr <- 1 - roc_valid$specificities
tpr <- roc_valid$sensitivities

# 使用 base plot 自定义
plot(fpr, tpr,
     type = "l",
     col = "#e60000",
     lwd = 2,
     xlab = "1 - Specificity",
     ylab = "Sensitivity",
     main = "Validation ROC: GSE114007",
     xlim = c(0, 1),
     ylim = c(0, 1))

# 添加对角线
abline(a = 0, b = 1, lty = 2, col = "black")

# 添加 AUC
auc_val <- auc(roc_valid )
text(0.6, 0.2, paste("AUC:", round(auc_val, 3)), col = "#e60000")$specificities
tpr <- roc_valid $sensitivities




library(rms)

dd <- datadist(df_valid)
options(datadist = "dd")

fit_valid <- lrm(group ~ ., data = df_valid, x = TRUE, y = TRUE)

nom_valid <- nomogram(fit_valid, fun = plogis,
                      fun.at = c(0.1, 0.3, 0.5, 0.7, 0.9),
                      lp = TRUE, funlabel = "Probability of OA")

pdf("验证集线列图最终.pdf", width = 8, height = 6)
plot(nom_valid)
dev.off()
# 获取验证集 risk score（预测概率）
risk_score <- predict(fit_valid, newdata = df_valid, type = "fitted")

# 添加到验证集数据框中（可选）
df_valid$risk_score <- risk_score

# 查看前几行
head(df_valid[, c("group", "risk_score")])

cal_valid <- calibrate(fit_valid, method = "boot", B = 1000)

pdf("验证集校准图最终.pdf", width = 6, height = 5)
plot(cal_valid,
     xlim = c(0, 1), ylim = c(0, 1),
     col = "red", lwd = 2,
     xlab = "Predicted Probability", ylab = "Observed Probability",
     main = "Calibration Curve (GSE114007)")
abline(0, 1, lty = 2, col = "gray")
dev.off()


# 安装
if (!require("rmda")) install.packages("rmda")
library(rmda)

# group 为 outcome（0=Normal, 1=OA），risk_score 为预测值
df_valid$group_bin <- ifelse(df_valid$group == "OA", 1, 0)

# 拟合 DCA 模型
dca_result <- decision_curve(group_bin ~ risk_score, 
                             data = df_valid, 
                             family = binomial(link = "logit"),
                             thresholds = seq(0.01, 0.99, by = 0.01), 
                             confidence.intervals = 0.95,
                             study.design = "cohort")

# 绘图
plot_decision_curve(dca_result, curve.names = "Risk Model", 
                    xlab = "Threshold Probability", 
                    legend.position = "topright")
pdf(file="验证集DCA最终.pdf", width=10, height=8)               
plot_decision_curve(dca_result,
                    curve.names = "Risk Model",
                    xlab = "Threshold probability",
                    cost.benefit.axis = TRUE,
                    col = "#e94234",
                    confidence.intervals = FALSE,
                    standardize = TRUE)

dev.off()

# 使用 rms::lrm 拟合模型的概率预测
library(rms)
df_train$predicted_prob <- predict(fit_logit, type = "fitted")
# 将分组转换为 numeric 类型
df_train$group <- ifelse(df_train$group == "OA", 1, 0)
# DCA 分析：构建决策曲线对象
dca_train <- decision_curve(
  formula = group ~ predicted_prob, 
  data = df_train,
  family = binomial(link = "logit"), 
  thresholds = seq(0, 1, by = 0.01), 
  confidence.intervals = 0.95,
  bootstraps = 100
  
)
plot_decision_curve(dca_train, curve.names = "", 
                    xlab = "Threshold Probability", 
                    confidence.intervals = FALSE,
                    cost.benefit.axis = TRUE,
                    )
pdf(file="训练DCA最终.pdf", width=10, height=8)               
plot_decision_curve(dca_train,
                    curve.names = "Risk Model",
                    xlab = "Threshold probability",
                    cost.benefit.axis = TRUE,
                    col = "#e94234",
                    confidence.intervals = FALSE,
                    standardize = TRUE)

dev.off()
核心基因差异图
library(ggplot2)
library(reshape2)
library(ggpubr)

# 假设 df_train 中包含 SPP1, CYBA, group（Normal/OA）
df_plot <- df_train[, c( "CYBA", "SPP1", "group")]

# 转换为长格式
df_long <- melt(df_plot, id.vars = "group", variable.name = "Gene", value.name = "Expression")

# 确保分组为 factor 类型
df_long$group <- factor(df_long$group, levels = c("Normal", "OA"))
#df_train$group <- ifelse(df_train$group == 1, "OA", "Normal")
df_train$group <- factor(df_train$group, levels = c("Normal", "OA"))
# 画图 + t 检验
p <- ggplot(df_long, aes(x = group, y = Expression, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  facet_wrap(~ Gene, scales = "free_y") +
  stat_compare_means(method = "t.test", label = "p.format") +  # 添加 t 检验 p 值
  labs(title = "(Training Set)", x = "", y = "Expression Level") +
  theme_bw() +
  theme(legend.position = "none")

print(p)
#验证集
# 若 group 是 0/1 或字符，需要标准化为 factor 类型
#df_valid$group <- ifelse(df_valid$group == 1, "OA", "Normal")
df_valid$group <- factor(df_valid$group, levels = c("Normal", "OA"))


# 提取 SPP1、CYBA 和 group 信息
df_valid_plot <- df_valid[, c( "CYBA", "SPP1","group")]

# 转换为 long 格式

df_valid_long <- reshape2::melt(df_valid_plot, id.vars = "group", 
                                variable.name = "Gene", value.name = "Expression")

library(ggpubr)

p_valid <- ggplot(df_valid_long, aes(x = group, y = Expression, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  facet_wrap(~ Gene, scales = "free_y") +
  stat_compare_means(method = "t.test", label = "p.format") +
  labs(title = "(Training Set)", x = "", y = "Expression Level") +
  theme_bw() +
  theme(legend.position = "none")

print(p_valid)










