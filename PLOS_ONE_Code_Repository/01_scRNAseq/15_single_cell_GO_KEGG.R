## 0. 加载必要包
if (!requireNamespace("clusterProfiler")) install.packages("clusterProfiler")
if (!requireNamespace("enrichplot")) install.packages("enrichplot")
if (!requireNamespace("org.Hs.eg.db")) BiocManager::install("org.Hs.eg.db")
if (!requireNamespace("openxlsx")) install.packages("openxlsx")
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(openxlsx)

## 1. 读取图3基因列表（Symbol 格式）
genes_df <- read.csv("genes_M2-3.csv", stringsAsFactors = FALSE)
genes <- unique(genes_df$x)

## 2. 转换为 ENTREZ ID
entrez <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

## 3. GO富集分析（BP, CC, MF）
ego_bp <- enrichGO(entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", readable = TRUE)
ego_cc <- enrichGO(entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "CC", readable = TRUE)
ego_mf <- enrichGO(entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "MF", readable = TRUE)

## 4. KEGG富集
ekegg <- enrichKEGG(entrez$ENTREZID, organism = 'hsa', pAdjustMethod = "BH")
ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

## 5. 读取图1和图2的富集结果（用于交集）
go_all <- read.csv("enrich_GO.csv", stringsAsFactors = FALSE)
kegg_all <- read.csv("enrich_kegg.csv", stringsAsFactors = FALSE)

## 6. 提取图1/图2中的 GO/KEGG Term 名称（用于交集比对）
go_terms <- unique(go_all$Term)
kegg_terms <- unique(kegg_all$Term)

## 7. 交集筛选：仅保留图1/图2中出现的通路
ego_bp_filt <- ego_bp[ego_bp$Description %in% go_terms, ]
ego_cc_filt <- ego_cc[ego_cc$Description %in% go_terms, ]
ego_mf_filt <- ego_mf[ego_mf$Description %in% go_terms, ]
ekegg_filt <- ekegg[ekegg$Description %in% kegg_terms, ]

## 8. 保存富集表格为 Excel
write.xlsx(list(
  GO_BP = ego_bp_filt,
  GO_CC = ego_cc_filt,
  GO_MF = ego_mf_filt,
  KEGG = ekegg_filt
), file = "Enrichment_Filtered_Results.xlsx", rowNames = FALSE)

## 9. 可视化 dotplot 保存为 PDF
pdf("GO_BP_dotplot.pdf", width = 10, height = 8)
dotplot(ego_bp, showCategory = 10) + ggtitle("GO Biological Process")
dev.off()

pdf("GO_CC_dotplot.pdf", width = 10, height = 8)
dotplot(ego_cc, showCategory = 10) + ggtitle("GO Cellular Component")
dev.off()

pdf("GO_MF_dotplot.pdf", width = 10, height = 8)
dotplot(ego_mf, showCategory = 10) + ggtitle("GO Molecular Function")
dev.off()

pdf("KEGG_dotplot.pdf", width = 10, height = 8)
dotplot(ekegg, showCategory = 10) + ggtitle("KEGG Pathways")
dev.off()



library(clusterProfiler)
library(ggplot2)
library(dplyr)
library(forcats)

# 合并三类 GO 富集结果并添加分类标签
ego_bp@result$ONTOLOGY <- "BP"
ego_cc@result$ONTOLOGY <- "CC"
ego_mf@result$ONTOLOGY <- "MF"

go_combined <- bind_rows(ego_bp@result, ego_cc@result, ego_mf@result)

# 选择每类 p.adjust 最小的前 N 个 term（如前10）
go_top <- go_combined %>%
  group_by(ONTOLOGY) %>%
  top_n(-10, p.adjust) %>%
  ungroup()

# 按显著性排序
go_top <- go_top %>%
  mutate(Description = fct_reorder(Description, Count))

# 绘图
ggplot(go_top, aes(x = Count, y = Description, fill = pvalue)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ONTOLOGY, scales = "free", ncol = 1) +
  scale_fill_gradient(low = "#d73027", high = "#4575b4", name = "pvalue") +
  theme_bw(base_size = 12) +
  labs(x = "Count", y = NULL, title = "GO Enrichment (BP, CC, MF)") +
  theme(strip.text = element_text(face = "bold"))

library(ggplot2)
library(dplyr)
library(forcats)

# 选取显著 KEGG 通路，按 padj 最小排序
kegg_df <- ekegg@result %>%
  filter(p.adjust < 0.05) %>%
  top_n(-15, p.adjust) %>%  # 显示前 15 个最显著的通路
  mutate(Description = fct_reorder(Description, Count))

# 绘制柱状图
ggplot(kegg_df, aes(x = Count, y = Description, fill = pvalue)) +
  geom_bar(stat = "identity") +
  scale_fill_gradient(low = "#d73027", high = "#4575b4", name = "pvalue") +
  theme_bw(base_size = 12) +
  labs(
    x = "Gene Count",
    y = NULL,
    title = "KEGG Pathway Enrichment"
  ) +
  theme(strip.text = element_text(face = "bold"))














