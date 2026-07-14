# 提取表达矩阵（样本 × 基因，确保行是样本，列是基因）
expr=t(expr)
expr_mat <- t(expr[c("SPP1","CYBA"), ])

# 提取系数（不包括截距）
coefs <- fit_logit$coefficients[c("SPP1", "CYBA")]

# 计算每个样本的风险得分：矩阵乘法
risk_scores <- as.vector(as.matrix(expr_mat) %*% coefs)

# 保存为数据框（可加入ID信息）
risk_df <- data.frame(
  Sample = rownames(expr_mat),
  RiskScore = risk_scores
)

# 查看前几行
head(risk_df)

# 确保 risk_df$Sample 是行名
rownames(risk_df) <- risk_df$Sample

# 保证顺序一致并取交集
common_samples <- intersect(rownames(expr_mat), rownames(risk_df))

# 提取表达和风险评分部分
expr_sub <- expr_mat[common_samples, c("SPP1", "CYBA")]
risk_score_sub <- risk_df[common_samples, "RiskScore", drop = FALSE]

# 合并表达矩阵和 RiskScore
oa_samples <- clin$ID[clin$group == "1"]
merged_mat <- cbind(expr_sub, RiskScore = risk_score_sub)
merged_mat_oa <- merged_mat[, rownames(merged_mat) %in% oa_samples]
merged_mat_oa <- merged_mat[rownames(merged_mat) %in% oa_samples, ]
# 查看结果
head(merged_mat)
write.csv(merged_mat, file = "merged_mat.csv", row.names = TRUE)

write.csv(merged_mat_oa, file = "merged_mat_oa.csv", row.names = TRUE)





