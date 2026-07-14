library(pROC)

# 所有候选基因
all_genes <- c("FGF1", "SPP1" ,  "PSAT1"  , "CYBA"  , "CCL3")

results <- list()

# 枚举所有组合（1~7个基因组合）
for (k in 1:length(all_genes)) {
  combos <- combn(all_genes, k, simplify = FALSE)
  
  for (genes in combos) {
    formula_str <- paste("group ~", paste(genes, collapse = " + "))
    
    # 检查df_valid是否包含所需列
    if (all(genes %in% colnames(df_valid)) && all(genes %in% colnames(df_train))) {
      model <- glm(as.formula(formula_str), data = df_train, family = "binomial")
      pred <- predict(model, newdata = df_valid, type = "response")
      roc_obj <- roc(df_valid$group, pred, quiet = TRUE)
      auc_val <- auc(roc_obj)
      results[[paste(genes, collapse = "+")]] <- auc_val
    }
  }
}

# 转换为数据框并排序
auc_df <- sort(unlist(results), decreasing = TRUE)
head(auc_df)


library(pROC)
core_genes <- c("SPP1" )
other_genes <- setdiff(all_genes, core_genes)

results <- list()

# 尝试从其余基因中选取 1~5 个组合
for (k in 1:4) {
  combos <- combn(other_genes, k, simplify = FALSE)
  for (genes in combos) {
    selected <- c(core_genes, genes)
    formula_str <- paste("group ~", paste(selected, collapse = " + "))
    model <- glm(as.formula(formula_str), data = df_train, family = "binomial")
    pred <- predict(model, newdata = df_valid, type = "response")
    roc_obj <- roc(df_valid$group, pred, quiet = TRUE)
    auc_val <- auc(roc_obj)
    results[[paste(selected, collapse = "+")]] <- auc_val
  }
}

# 排序输出
sorted_auc <- sort(unlist(results), decreasing = TRUE)
print(sorted_auc)


library(glmnet)

# 获取所有 lambda
lambda_seq <- fit_lasso$lambda

# 初始化表格存储非零系数数目
nz_count <- sapply(lambda_seq, function(lam) {
  coef_mat <- coef(fit_lasso, s = lam)
  sum(coef_mat != 0) - 1  # 减1是去掉 intercept
})

target_lambda <- lambda_seq[nz_count == 4]

# 如果有多个，取一个中间值或最小值
best_lambda <- target_lambda[1]

coef_best <- coef(fit_lasso, s = best_lambda)
lasso_genes <- rownames(coef_best)[which(coef_best != 0)]
lasso_genes <- setdiff(lasso_genes, "(Intercept)")

print(lasso_genes)  # 输出最终的5个基因名



library(rms)

dd <- datadist(df_train)
options(datadist = "dd")

fit_rcs <- lrm(group ~ rcs(TF, 2) + rcs(STEAP1, 2), data = df_train, x = TRUE, y = TRUE)


pred_valid <- predict(fit_rcs, newdata = df_valid, type = "fitted")  # 已是概率


library(pROC)
roc_valid <- roc(df_valid$group, pred_valid)
plot(roc_valid, print.auc = TRUE, col = "blue", main = "ROC - Validation with rcs()")








