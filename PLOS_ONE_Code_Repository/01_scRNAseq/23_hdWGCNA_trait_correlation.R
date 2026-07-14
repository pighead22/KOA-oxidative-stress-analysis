
# 读取 CSV 文件时保留列名
df <- read.csv("GeneCard.csv", header = TRUE, check.names = FALSE)

# 将列名去掉 "ID" 后作为 gene_list
gene_list <- colnames(df)
gene_list <- gene_list[gene_list != "ID"]  # 去掉 

# Step 1：获取 Seurat 对象中的 HVGs（Variable Features）
hvgs <- VariableFeatures(Bra_rna)

# Step 2：求交集
genes_used <- intersect(gene_list, hvgs)

rna_data <- GetAssayData(Bra_rna, assay = "RNA", layer = "data")
genes1000 <- intersect(gene_list, rownames(rna_data))



# Step 3：查看交集基因数量
length(genes_used)
print(genes_used)

Bra_rna <- SetupForWGCNA(Bra_rna,
                         wgcna_name = "oxiCells")


Bra_rna <- MetacellsByGroups(
  seurat_obj = Bra_rna,
  group.by = "celltype.1",
  ident.group = "celltype.1",
  k = 5,               # 每个 metacell 聚合50个细胞
  reduction = "umap"
)
Bra_rna <- NormalizeMetacells(Bra_rna)
Bra_rna <- SetDatExpr(
  seurat_obj = Bra_rna,
  features = genes_used,
  assay = "RNA",
  slot = "data"
)

Bra_rna <- TestSoftPowers(Bra_rna, powers = 1:30, networkType = "signed")
# plot the results:
plot <- PlotSoftPowers(Bra_rna)

# assemble with patchwork
#可视化软阈值
wrap_plots(plot, ncol=2)

Bra_rna <- ConstructNetwork(
  seurat_obj = Bra_rna,
  networkType = "signed",
  deepSplit = 4,
  minModuleSize = 20,
  mergeCutHeight = 0.1,
  saveTOMs = TRUE,
  overwrite_tom = TRUE
)
PlotDendrogram(Bra_rna, main='scRNA hdWGCNA Dendrogram')

trait <- Bra_rna$oixGene  # 或者是你添加到 meta.data 中的 AUCell 得分列名

MEs <- GetMEs(Bra_rna, harmonized = FALSE)  # 如果你进行了 harmony 校正，否则设为 FALSE

# 相关性（Spearman）
cor_vals <- apply(MEs, 2, function(x) cor(x, trait, method = "spearman"))

# p 值
pvals <- apply(MEs, 2, function(x) cor.test(x, trait, method = "spearman")$p.value)

# 调整 p 值（可选）
pvals_adj <- p.adjust(pvals, method = "BH")

cor_df <- data.frame(
  module = colnames(MEs),
  spearman_cor = cor_vals,
  p_value = pvals,
  p_adj = pvals_adj
) %>%
  arrange(desc(abs(spearman_cor)))  # 按绝对相关性降序排列

head(cor_df)  # 查看前几名相关模块





