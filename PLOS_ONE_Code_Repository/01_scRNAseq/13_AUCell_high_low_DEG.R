pbmc<- readRDS("aucellpbmc.rds")

# 按中位数分组为 High 和 Low
pbmc$oixGroup <- ifelse(pbmc$oixGene >= median(pbmc$oixGene), "High", "Low")

# 可选：查看分组情况
table(pbmc$oixGroup)

Idents(pbmc) <- pbmc$oixGroup

# 比较 High vs Low 表达的基因
deg_result <- FindMarkers(pbmc, ident.1 = "High", ident.2 = "Low", 
                          group.by = "oixGroup",
                          logfc.threshold = 0, # 设置 logFC 阈值
                          min.pct = 0,          # 至少在10%细胞中表达
                          test.use = "wilcox")    # 可换为 "MAST" 等方法

# 查看前几行结果
head(deg_result)

# 添加基因名列
deg_result$gene <- rownames(deg_result)

# 保存结果
write.csv(deg_result, file = "DEGs_oixGene_High_vs_Low6.3.csv", row.names = FALSE)
write.csv(deg_result, file = "DEGs_oixGeneall.csv", row.names = FALSE)

library(viridis)
FeaturePlot(Bra_rna, features = "oixGene") +
  scale_color_viridis(option = "D") +
  ggtitle("oixGene Expression (viridis)")