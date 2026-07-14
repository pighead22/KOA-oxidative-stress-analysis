library(randomForest)
library(ggplot2)


set.seed(123)

# 构建模型（默认 500 棵树）
rf_model <- randomForest(group ~ ., data = expr_t, importance = TRUE, ntree = 500)

# 输出基本模型信息
print(rf_model)

# 提取重要性（MeanDecreaseGini）
importance_df <- as.data.frame(importance(rf_model))
importance_df$Gene <- rownames(importance_df)

# 按重要性排序
importance_df <- importance_df %>%
  arrange(desc(MeanDecreaseGini))

top_genes <- importance_df %>% slice_max(order_by = MeanDecreaseGini, n = 16)

ggplot(top_genes, aes(x = reorder(Gene, MeanDecreaseGini), y = MeanDecreaseGini)) +
  geom_col(fill = "#e41a1c") +
  coord_flip() +
  labs(title = "Top 10 Important Genes (Random Forest)",
       x = "Gene",
       y = "Mean Decrease in Gini Index") +
  theme_minimal(base_size = 14)
