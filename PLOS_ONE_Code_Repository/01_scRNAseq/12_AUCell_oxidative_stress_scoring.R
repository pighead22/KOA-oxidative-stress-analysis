# 读入 gsvaOut
gsvaOut <- read.table("ssgseaOut.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)

# 提取 cell names
colnames(gsvaOut) <- gsvaOut[1, ]      # 第一行作为列名
gsvaOut <- gsvaOut[-1, , drop = FALSE] # 删除第一行

# 提取行名（基因集名）
rownames(gsvaOut) <- gsvaOut[, 1]      # 第一列为行名
gsvaOut <- gsvaOut[, -1, drop = FALSE] # 删除第一列


# 转换为 matrix 并设置为数值型
gsvaResult <- as.matrix(gsvaOut)
mode(gsvaResult) <- "numeric"

dim(gsvaResult)
rownames(gsvaResult)  # 应为 oixGene
colnames(gsvaResult)[1:5]  # 应为单细胞 ID





# Step 1：构建数据框
auc_df <- data.frame(
  Score = as.numeric(gsvaResult[1, ]),
  CellType = pbmc$celltype.1
)

# Step 2：显著性检验 + 小提琴图（或箱线图）
library(ggpubr)

# 小提琴图 + Kruskal-Wallis 检验
p <- ggviolin(auc_df, x = "CellType", y = "Score", fill = "CellType",
              palette = "npg", add = "boxplot", add.params = list(fill = "white")) +
  stat_compare_means(method = "kruskal.test", label.y = max(auc_df$Score) * 1.05) +
  labs(title = "AUCell score of oixGene", x = "Cell Type", y = "AUCell Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("oixGene_AUCell_violin.pdf", p, width = 8, height = 5)


p2 <- ggboxplot(auc_df, x = "CellType", y = "Score", fill = "CellType",
                palette = "jco") +
  stat_compare_means(method = "kruskal.test", label.y = max(auc_df$Score) * 1.05) +
  labs(title = "AUCell score of oixGene", x = "Cell Type", y = "AUCell Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("oixGene_AUCell_boxplot.pdf", p2, width = 8, height = 5)


library(dplyr)
df <- data.frame(score = pbmc$oixGene, group = pbmc$celltype.1)
df %>% group_by(group) %>% summarise(median_score = median(score)) %>% arrange(desc(median_score))

df<- data.frame(score = pbmc$oixGene, group = pbmc$celltype.1)

# 计算每组平均值
df_summary <- df %>%
  group_by(group) %>%
  summarise(mean_score = mean(score)) %>%
  arrange(desc(mean_score))  # 从高到低排序

print(df_summary)


pbmc$Group <- ifelse(pbmc$orig.ident %in% c("GSM5203392", "GSM5203393_oa", 
                                            "GSM5203394_oa", "GSM5203395_oa"), 
                     "OA", "Normal")

df <- data.frame(
  AUCell = pbmc$oixGene,
  CellType = pbmc$celltype.1,
  Group = pbmc$Group
)

library(dplyr)

# 使用 Wilcoxon 检验并统计每类细胞的 p 值和两组均值
diff_test <- df %>%
  group_by(CellType) %>%
  summarise(
    p_value = wilcox.test(AUCell ~ Group)$p.value,
    mean_OA = mean(AUCell[Group == "OA"]),
    mean_Normal = mean(AUCell[Group == "Normal"])
  ) %>%
  arrange(p_value)

print(diff_test)

library(dplyr)

# 先筛选两组中都存在的 CellType
valid_types <- df %>%
  group_by(CellType, Group) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(CellType) %>%
  summarise(n_group = n()) %>%
  filter(n_group == 2) %>%
  pull(CellType)

# 再在这些 CellType 上做检验
diff_test <- df %>%
  filter(CellType %in% valid_types) %>%
  group_by(CellType) %>%
  summarise(
    p_value = wilcox.test(AUCell ~ Group)$p.value,
    mean_OA = mean(AUCell[Group == "OA"]),
    mean_Normal = mean(AUCell[Group == "Normal"])
  ) %>%
  arrange(p_value)

diff_test

library(ggplot2)

# 假设 df 包含列：CellType、Group（"OA"/"Normal"）、AUCell
p <- ggplot(df, aes(x = Group, y = AUCell, fill = Group)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~CellType, scales = "free_y") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(title = "AUCell Score per Cell Type (OA vs Normal)", y = "AUCell Score", x = "") +
  scale_fill_manual(values = c("OA" = "#E64B35", "Normal" = "#4DBBD5"))

print(p)

library(ggpubr)

p + stat_compare_means(method = "wilcox.test", label = "p.signif", label.y.npc = "top")

saveRDS(pbmc, file = "aucellpbmc.rds")
  
diff_test <- df %>%
  filter(CellType %in% valid_types) %>%
  group_by(CellType) %>%
  summarise(
    p_value = wilcox.test(AUCell ~ Group)$p.value,
    mean_OA = mean(AUCell[Group == "OA"]),
    mean_Normal = mean(AUCell[Group == "Normal"])
  ) %>%
  arrange(p_value) %>%
  mutate(sig = case_when(
    p_value < 0.001 ~ "***",
    p_value < 0.01 ~ "**",
    p_value < 0.05 ~ "*",
    TRUE ~ "ns"
  ))
    
# 为每个 CellType 设置 y 轴顶部位置
max_y <- df %>%
  group_by(CellType) %>%
  summarise(y_pos = max(AUCell, na.rm = TRUE) * 1.05)

# 合并 p 值和 y 位置
diff_plot_data <- left_join(diff_test, max_y, by = "CellType")

# 绘图
p <- ggplot(df, aes(x = Group, y = AUCell, fill = Group)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~CellType, scales = "free_y") +
  geom_text(data = diff_plot_data,
            aes(x = 1.5, y = y_pos, label = sig),
            inherit.aes = FALSE,
            size = 4) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(title = "AUCell Score per Cell Type (OA vs Normal)", y = "AUCell Score", x = "") +
  scale_fill_manual(values = c("OA" = "#E64B35", "Normal" = "#4DBBD5"))

print(p)

# 1. 开始输出 PDF 文件
pdf("AUCell_Boxplot_by_CellType.pdf", width = 10, height = 8)

# 2. 绘图（你之前构建的 p）
print(p)

# 3. 停止输出并保存
dev.off()
        