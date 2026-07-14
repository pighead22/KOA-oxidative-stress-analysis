# 读取免疫细胞浸润结果
rt <- read.table("CIBERSORT-Results.txt", header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)

# 读取真实分组信息（来自你刚展示的临床表型）
group_info <- read.csv("GSE57218clinical.csv", row.names = 1)  # 包含 ID, group

# 确保样本名一致（行名和 ID 对应）
common_samples <- intersect(rownames(rt), rownames(group_info))
rt <- rt[common_samples, ]
group_info <- group_info[common_samples, ]

# 提取组别向量（0 = Normal，1 = OA）
group <- group_info$group

# 获取各组样本数
conNum <- sum(group == 0)
treatNum <- sum(group == 1)

# 构建 Type 向量用于画图：1 = OA，2 = Normal（如果你需要其他格式可调）
Type <- ifelse(group == 1, 1, 2)

# 按照 group 进行排序
rt1 <- rt[group == 1, ]
rt2 <- rt[group == 0, ]
rt <- rbind(rt1, rt2)

# 假设表达矩阵在 expr.txt (行为基因，列为样本)
expr <- read.table("GSE57218data.csv", header = TRUE, sep = "\t",
                   check.names = FALSE, row.names = 1)

# 提取公共样本（和免疫结果一致）
common_samples <- intersect(colnames(expr), rownames(rt))
expr <- expr[, common_samples]
rt   <- rt[common_samples, ]

# 提取 SPP1 表达量
gene <- "CYBA"
spp1_expr <- as.numeric(expr[gene, ])
library(reshape2)
cor_results <- data.frame(Cell = colnames(rt), Cor = NA, P.value = NA)

for (i in 1:ncol(rt)) {
  cor_test <- cor.test(spp1_expr, rt[, i], method = "pearson")
  cor_results$Cor[i] <- cor_test$estimate
  cor_results$P.value[i] <- cor_test$p.value
}

# 按相关性强度排序
cor_results <- cor_results[order(abs(cor_results$Cor), decreasing = TRUE), ]
library(ggplot2)

ggplot(cor_results, aes(x = reorder(Cell, Cor), y = Cor, fill = Cor)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  theme_minimal(base_size = 14) +
  labs(x = "Immune cell type", y = "Spearman correlation",
       title = "Correlation between SPP1 expression and immune infiltration")

