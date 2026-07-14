library(pROC)

# 计算单基因 ROC 曲线
roc_cyba <- roc(df_train$group, df_train$CYBA, levels = c("Normal", "OA"), direction = "<")
roc_spp1 <- roc(df_train$group, df_train$SPP1, levels = c("Normal", "OA"), direction = "<")

# 构建 FPR & TPR
fpr_cyba <- 1 - roc_cyba$specificities
tpr_cyba <- roc_cyba$sensitivities

fpr_spp1 <- 1 - roc_spp1$specificities
tpr_spp1 <- roc_spp1$sensitivities

# 作图
plot(fpr_cyba, tpr_cyba,
     type = "l", col = "#E41A1C", lwd = 2,
     xlab = "1 - Specificity", ylab = "Sensitivity",
     main = "ROC: CYBA vs SPP1 (Training Set)",
     xlim = c(0, 1), ylim = c(0, 1))

lines(fpr_spp1, tpr_spp1, col = "#377EB8", lwd = 2, lty = 1)

# 添加对角线
abline(a = 0, b = 1, lty = 3, col = "gray40")

# 添加 AUC
text(0.6, 0.25, paste("CYBA AUC:", round(auc(roc_cyba), 3)), col = "#E41A1C", cex = 1.1)
text(0.6, 0.15, paste("SPP1 AUC:", round(auc(roc_spp1), 3)), col = "#377EB8", cex = 1.1)

# 图例
legend("bottomright", legend = c("CYBA", "SPP1"),
       col = c("#E41A1C", "#377EB8"), lwd = 2, lty = c(1, 1), bty = "n")


library(pROC)

# 计算单基因 ROC 曲线
roc_cyba <- roc(df_valid$group, df_valid$CYBA, levels = c("Normal", "OA"), direction = "<")
roc_spp1 <- roc(df_valid$group, df_valid$SPP1, levels = c("Normal", "OA"), direction = "<")

# 构建 FPR & TPR
fpr_cyba <- 1 - roc_cyba$specificities
tpr_cyba <- roc_cyba$sensitivities

fpr_spp1 <- 1 - roc_spp1$specificities
tpr_spp1 <- roc_spp1$sensitivities

# 作图
plot(fpr_cyba, tpr_cyba,
     type = "l", col = "#E41A1C", lwd = 2,
     xlab = "1 - Specificity", ylab = "Sensitivity",
     main = "ROC: CYBA vs SPP1 (vali Set)",
     xlim = c(0, 1), ylim = c(0, 1))

lines(fpr_spp1, tpr_spp1, col = "#377EB8", lwd = 2, lty = 1)

# 添加对角线
abline(a = 0, b = 1, lty = 3, col = "gray40")

# 添加 AUC
text(0.6, 0.25, paste("CYBA AUC:", round(auc(roc_cyba), 3)), col = "#E41A1C", cex = 1.1)
text(0.6, 0.15, paste("SPP1 AUC:", round(auc(roc_spp1), 3)), col = "#377EB8", cex = 1.1)

# 图例
legend("bottomright", legend = c("CYBA", "SPP1"),
       col = c("#E41A1C", "#377EB8"), lwd = 2, lty = c(1, 1), bty = "n")















