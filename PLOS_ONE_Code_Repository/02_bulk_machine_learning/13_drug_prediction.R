library(ggplot2)
library(readr)

# 读取数据
df <- read_tsv("/Users/a123123/Downloads/gene_interaction_results-2025_6_16 18_56_01.tsv")

ggplot(df, aes(x = gene, y = drug, size = `interaction score`, fill = `interaction score`)) +
  geom_point(shape = 21, color = "black") +
  scale_size(range = c(3, 10)) +
  scale_fill_gradient(low = "skyblue", high = "darkblue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        plot.title = element_text(size = 16, face = "bold")) +
  labs(title = "Drug–Gene Interaction Bubble Plot",
       x = "Gene", y = "Drug", size = "Interaction Score", fill = "Interaction Score")


library(readr)
library(dplyr)
library(igraph)
library(ggraph)
library(ggplot2)

# 读取文件
df <- read_tsv("gene_interaction_results-2025_6_16 18_56_01.tsv")

# 查看列名
colnames(df)
# 假设存在列名为 gene, drug, interaction_score，适配你的实际数据
df_clean <- df %>%
  rename(gene = gene, drug = drug) %>%
  select(gene, drug, `interaction score`) %>%
  na.omit()

# 创建边表（gene-drug）
edges <- df_clean %>%
  select(from = gene, to = drug, weight = `interaction score`)

# 创建图
g <- graph_from_data_frame(edges, directed = FALSE)

# 绘图
ggraph(g, layout = "fr") +
  geom_edge_link(aes(width = weight), alpha = 0.6, color = "gray40") +
  geom_node_point(aes(color = grepl("^[A-Z]+$", name)), size = 6) +
  geom_node_text(aes(label = name), repel = TRUE, size = 4) +
  scale_color_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "#377eb8"),
                     labels = c("Gene", "Drug")) +
  theme_void() +
  labs(title = "Gene–Drug Interaction Network")

library(readr)
library(dplyr)

# 读取文件
df <- read_tsv("gene_interaction_results-2025_6_16 18_56_01.tsv")

# 检查列名
colnames(df)

# 构建 Cytoscape 边列表（source, target, interaction type）
cyto_edges <- df %>%
  select(gene, drug, `regulatory approval`) %>%
  rename(source = gene,
         target = drug,
         interaction = `regulatory approval`)

# 导出为 Cytoscape 可读的 TSV 格式
write_tsv(cyto_edges, "Cytoscape_edge_table.tsv")


library(readr)
library(ggplot2)
library(pheatmap)

# 读取数据
df <- read_tsv("gene_interaction_results-2025_6_16 18_56_01.tsv")

# 简化并整理数据
df_clean <- df[, c("gene", "drug", "interaction score")]
colnames(df_clean) <- c("Gene", "Drug", "Score")

# 转换为热图矩阵
heatmat <- reshape2::dcast(df_clean, Gene ~ Drug, value.var = "Score")
rownames(heatmat) <- heatmat$Gene
heatmat <- heatmat[, -1]  # 去除 Gene 列

# 替换 NA 为 0 或其他值
heatmat[is.na(heatmat)] <- 0

# 绘制并保存为 PDF
pdf("gene_drug_heatmap.pdf", width = 10, height = 8)
pheatmap(heatmat,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         color = colorRampPalette(c("white", "pink", "red"))(100),
         border_color = "grey60",
         fontsize_row = 10,
         fontsize_col = 10,
         main = "Gene–Drug Interaction Heatmap")
dev.off()













