df_train$label <- as.numeric(df_train$group) - 1  # Normal=0, OA=1

library(rmda)

# 拟合决策曲线模型
dca_train <- decision_curve(label ~ predicted_prob, 
                            data = df_train, 
                            family = binomial(link = "logit"),
                            thresholds = seq(0.01, 0.99, by = 0.01),
                            confidence.intervals = FALSE)

# 绘图
plot_decision_curve(dca_train,
                    curve.names = "OA Risk Model (Train)",
                    col = "blue",
                    lwd = 2,
                    xlab = "Threshold Probability",
                    ylab = "Net Benefit",
                    legend.position = "topright",
                    standardize = FALSE)

# 确保 group 是因子型，转换为 numeric: Normal = 0, OA = 1
df_valid$label <- as.numeric(df_valid$group) - 1

dca_valid <- decision_curve(label ~ predicted_prob, 
                            data = df_valid, 
                            family = binomial(link = "logit"),
                            thresholds = seq(0.01, 0.99, by = 0.01),
  
                                                    confidence.intervals = FALSE)

plot_decision_curve(dca_valid,
                    curve.names = "OA Risk Model (Validation)",
                    col = "red",
                    lwd = 2,
                    xlab = "Threshold Probability",
                    ylab = "Net Benefit",
                    legend.position = "topright",
                    standardize = FALSE)

