# 构建数据框
drug_df <- data.frame(
  Drug = c("dioxidanide", "chitosamine", "bezafibrate", "Pioglitazone", "arsenite",
           "celastrol", "mifepristone", "rosiglitazone", "dexamethasone", "ramipril"),
  CombinedScore = c(13135.12, 4653.08, 4281.65, 3394.46, 460148.76,
                    1367.85, 841.12, 640.54, 620.47, 6403.33)
)

# 加载必要的包
library(ggplot2)

# 排序绘图
ggplot(drug_df, aes(x = reorder(Drug, CombinedScore), y = CombinedScore)) +
  geom_bar(stat = "identity", fill = "#2C7BB6") +
  coord_flip() +
  theme_minimal(base_size = 14) +
  labs(title = "Top 10 Enriched Compounds (DSigDB)",
       x = "Drug",
       y = "Combined Score") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(face = "bold")
  )

library(ggplot2)


# 示例数据（可替换为你自己的 enrichment 结果）
df <- data.frame(
  Drug = c("dioxidanide", "chitosamine", "bezafibrate", "Pioglitazone", "arsenite",
           "celastrol", "mifepristone", "rosiglitazone", "dexamethasone", "ramipril"),
  P_value = c(9.978e-6, 5.467e-4, 6.260e-4, 9.124e-4, 2.740e-4,
              3.886e-4, 8.250e-4, 0.001247, 0.001308, 0.001649),
  Adjusted_P = c(0.001896, 0.003965, 0.003965, 0.004334, 0.01041,
                 0.01231, 0.02239, 0.02370, 0.02370, 0.02370),
  OddsRatio = c(1140.69, 474.12, 442.38, 364.92, 56100.00,
                174.19, 118.46, 95.78, 93.45, 999.35),
  CombinedScore = c(13135.12, 4653.08, 4281.65, 3394.46, 460148.76,
                    1367.85, 841.12, 640.54, 620.47, 6403.33)
)



# 排序并设置 factor 顺序
df$Drug <- factor(df$Drug, levels = rev(df$Drug))

ggplot(df, aes(x = -log10(Adjusted_P), y = Drug)) +
  geom_point(aes(size = OddsRatio, color = CombinedScore)) +
  scale_color_gradient(low = "skyblue", high = "red") +
  scale_size(range = c(3, 10)) +
  labs(
    x = "-log10(Adjusted P-value)",
    y = "Drug",
    size = "Odds Ratio",
    color = "Combined Score",
    title = "Top Enriched Drugs (DSigDB)"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
  )




