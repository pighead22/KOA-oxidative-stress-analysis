# 表达矩阵（gene × sample）
expr_valid <- read.csv("GSE117999.csv", row.names = 1, check.names = FALSE)
group_valid <- read.csv("GSE11799group.csv")

# 核心基因
core_genes <- c("TF"  ,   "CYBA")

# 转置为 sample × gene
expr_valid_sub <- t(expr_valid[core_genes, ])

# 匹配 ID（用行名交集）
common_ids <- intersect(rownames(expr_valid_sub), group_valid$ID)
expr_valid_sub <- expr_valid_sub[common_ids, ]
group_valid_sub <- group_valid[match(common_ids, group_valid$ID), ]

# 构建 df_valid
df_valid <- data.frame(expr_valid_sub)
df_valid$group <- factor(ifelse(group_valid_sub$group == "tumor", 1, 0),
                         levels = c(0,1), labels = c("Normal", "OA"))

library(pROC)

# 用已有模型 fit_logit 预测
pred_valid <- predict(fit_logit, newdata = df_valid, type = "fitted")

# 画 ROC 曲线
roc_valid <- roc(df_valid$group, pred_valid)
plot(roc_valid, print.auc = TRUE, col = "red", main = "Validation ROC - GSE117999")


df_valid$risk_score <- predict(fit_logit, newdata = df_valid, type = "lp")
df_valid$predicted_prob <- plogis(df_valid$risk_score)

risk_table_valid <- data.frame(
  ID = rownames(df_valid),
  Group = df_valid$group,
  RiskScore = df_valid$risk_score,
  PredictedProb = df_valid$predicted_prob
)

head(risk_table_valid)


# 继续使用训练模型
nom <- nomogram(fit_logit, fun = plogis,
                fun.at = c(0.1, 0.3, 0.5, 0.7, 0.9),
                lp = TRUE)

plot(nom, cex.var = 1.1, cex.axis = 1.1, xfrac = 0.4)

cal_model <- glm(status ~ risk_score, family = binomial, data = val_data)

library(rms)

# 用训练模型在验证集上预测
pred_valid <- predict(fit_logit, newdata = df_valid, type = "fitted")

# 转换标签为 0/1
label <- as.numeric(df_valid$group) - 1  # Normal=0, OA=1

# 校准曲线（val.prob 会自动分箱、估计观察概率）
val.prob(pred_valid, m = 10, 
         main = "Calibration - GSE117999", 
         col = "blue", riskdist = FALSE)

val.prob(pred_valid, label, m = 10)

# 仅用于绘图美化
cal_result <- val.prob(pred_valid, label, m = 10)
title(main = "Calibration - GSE117999", col.main = "blue")

cal_model <- glm(status ~ risk_score, family = binomial, data = val_data)




# 构建验证集数据框
val_data <- data.frame(
  risk_score = predict(lasso_model, newx = validation_matrix, type = "link"),  # 或 type = "response"
  status = validation_clinical$status  # 你的验证集标签（0/1）
)

val_data <- data.frame(
  risk_score = df_valid$risk_score,
  status = as.numeric(df_valid$group) - 1  # Normal=0, OA=1
)

# 拟合校准逻辑回归模型
cal_model <- glm(status ~ risk_score, family = binomial, data = val_data)

# 查看系数
summary(cal_model)

library(rms)
dd_val <- datadist(val_data)
options(datadist = "dd_val")

# 用 lrm 拟合
fit_val_lrm <- lrm(status ~ risk_score, data = val_data,x = TRUE, y = TRUE)

# 校准 + 绘图（bootstrap 校准）
cal <- calibrate(fit_val_lrm, method = "boot", B = 1000)
plot(cal,
     xlab = "Predicted Probability",
     ylab = "Observed Probability",
     main = "Calibration Curve - GSE117999",
     col = "darkblue", lwd = 2)

