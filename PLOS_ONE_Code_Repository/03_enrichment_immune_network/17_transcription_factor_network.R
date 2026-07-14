library(tidyverse)
library(igraph)
library(ggraph)

# 读取 TSV 文件（确保 readr 包已加载）
df <- read_tsv("/Users/a123123/Downloads/Integrated_topRank.tsv")

# 取前10 TF
df_top10 <- df %>% slice(1:10)

# 构建边表
edges <- df_top10 %>%
  mutate(Overlapping_Genes = str_split(Overlapping_Genes, ",")) %>%
  unnest(Overlapping_Genes) %>%
  mutate(Overlapping_Genes = str_trim(Overlapping_Genes)) %>%
  mutate(weight = -log10(Score)) %>%
  transmute(from = TF, to = Overlapping_Genes, weight)

# 构建图
g <- graph_from_data_frame(edges, directed = TRUE)

# 设置基因节点
targets <- c("COL2A1" ,"CYBA", "SERPINE1")

# 使用 circle layout，固定顺序让 TF 环绕目标
ggraph(g, layout = 'circle') +
  geom_edge_link(color = "firebrick", width = 1.2) +  # 🔴 统一红色线条
  geom_node_point(aes(color = name %in% targets), size = 6) +
  geom_node_text(aes(label = name), repel = TRUE, size = 5) +
  scale_color_manual(values = c("TRUE" = "#1F77B4", "FALSE" = "gold")) +
  theme_void() +
  labs(title = "TF Regulatory Network (Top10 TF → TF / CYBA)")
