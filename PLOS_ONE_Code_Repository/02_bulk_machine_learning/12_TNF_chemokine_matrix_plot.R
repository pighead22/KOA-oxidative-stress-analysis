# TNF 超家族（示例，可根据研究更新）
tnf_family <- c("TNF", "TNFSF4", "TNFSF5", "TNFSF6", "TNFSF7", "TNFSF8", "TNFSF9",
                "TNFSF10", "TNFSF11", "TNFSF12", "TNFSF13", "TNFSF13B", "TNFSF14",
                "TNFSF15", "TNFSF18","TNFRSF1A", "TNFRSF1B", "TNFRSF4", "TNFRSF5", "TNFRSF6", "TNFRSF7", 
                "TNFRSF8", "TNFRSF9", "TNFRSF10A", "TNFRSF10B", "TNFRSF10C", "TNFRSF10D",
                "TNFRSF11A", "TNFRSF12A", "TNFRSF13B", "TNFRSF13C", "TNFRSF14",
                "TNFRSF18", "TNFRSF19", "TNFRSF21", "TNFRSF25")


# Chemokine family（示例，包括 CCL 和 CXCL）
chemokine_family <- c("CCL1", "CCL2", "CCL3", "CCL4", "CCL5", "CCL8", "CCL13", "CCL17", "CCL18", "CCL20", "CCL22",
                      "CXCL1", "CXCL2", "CXCL5", "CXCL8", "CXCL9", "CXCL10", "CXCL11", "CXCL13", "CXCL16",
                      "CCR1", "CCR2", "CCR5", "CCR6", "CCR7", "CCR8", "CXCR3", "CXCR4", "CXCR5", "CXCR6")

# 表达矩阵 data（行为基因，列为样本）
data <- read.csv("GSE57218data.csv", row.names = 1, check.names = FALSE)

# 确保基因都在表达矩阵中
tnf_in_data <- intersect(tnf_family, rownames(data))
chemokine_in_data <- intersect(chemokine_family, rownames(data))

# 提取感兴趣的表达子集
expr_tnf <- data[tnf_in_data, ]
expr_ck  <- data[chemokine_in_data, ]

# 转置为样本 × 基因
expr_tnf <- t(expr_tnf)
expr_ck  <- t(expr_ck)

# 提取 OA 样本名
oa_samples <- clin$ID[clin$group == "1"]

# 提取 expr_tnf 的 OA 组表达数据
expr_tnf_oa <- expr_tnf[, colnames(expr_tnf) %in% oa_samples]

# 提取 expr_ck 的 OA 组表达数据
expr_ck_oa <- expr_ck[, colnames(expr_ck) %in% oa_samples]
write.csv(expr_tnf_oa, file = "expr_tnf_oa.csv", row.names = TRUE)
write.csv(expr_ck_oa, file = "expr_ck_oa.csv", row.names = TRUE)
write.csv(expr_ck, file = "expr_ck.csv", row.names = TRUE)
write.csv(expr_tnf, file = "expr_tnf.csv", row.names = TRUE)
