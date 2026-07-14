library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(Rogue)
library(clustree)
library(harmony)
library(SingleR)
library(dplyr)

library(monocle)
library(tidyverse)
library(HDF5Array)
library(HSMMSingleCell)

#目录
setwd("/Users/a123123/Downloads/singlefinal")
#remotes::install_local("monocle") 

#读入
sco <- readRDS("group_pbmc.rds")
mycds <- readRDS("mycds.rds")
#画图
DimPlot(sco, group.by = "celltype.1", label = T) + DimPlot(sco, group.by = "seurat_clusters", label = T)

#命名
sco$celltype <- sco$celltype.1
colnames(sco@meta.data)

#获取表达矩阵
data <- GetAssayData(sco, assay = "RNA", slot = "counts")
#获取细胞注释信息，表型信息
pd <- new('AnnotatedDataFrame', data = sco@meta.data[,c(1,7,31,32)])
#获取基因名
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
#创建一个新的细胞数据集对象
dim(sco)

library(matrixStats)
gene_sd <- rowSds(as.matrix(data))
top_genes <- names(sort(gene_sd, decreasing = TRUE))[1:2000]
data_sub <- data[top_genes, ]

mycds <- newCellDataSet(
  data_sub,
  phenoData = pd,
  featureData = fd[top_genes, ],  # 注意子集 featureData 也要对应处理
  lowerDetectionLimit = 0.5,
  expressionFamily = negbinomial.size()
)


#mycds <- newCellDataSet(#as.matrix(data),
#若数据太大，转化为稀疏矩阵
#as(as.matrix(data),"sparseMatrix"),
phenoData = pd,
featureData = fd,
lowerDetectionLimit = 0.5,
expressionFamily = negbinomial.size())


#数据预处理，估计size factor和离散度，类似归一化，标准化
#运行时间较长，可修改核心数
mycds <- estimateSizeFactors(mycds)
mycds <- estimateDispersions(mycds, cores=8)

### 选择排序基因，2000左右
disp_table <- dispersionTable(mycds)
order.genes <- subset(disp_table, mean_expression >= 0.005 & dispersion_empirical >= 
                        1 * dispersion_fit) %>% pull(gene_id) %>% as.character()

#标记这些基因
mycds <- setOrderingFilter(mycds, order.genes)

#设置排序基因
plot_ordering_genes(mycds)
p <- plot_ordering_genes(mycds)
ggsave("0OrderGenes.pdf", p, width = 8, height = 6)

### 降维排序
#residualModelFormulaStr 
#减去“无趣的”变异源的影响，以减少它们对集群的影响。
#mycds <- reduceDimension(mycds, max_components = 2, reduction_method = 'DDRTree', 
                         residualModelFormulaStr = "~orig.ident")
mycds <- reduceDimension(mycds, max_components = 2, reduction_method = "DDRTree")
# 提取元数据
meta_data <- pData(mycds)

# 初始化列表
selected_cells <- c()

# 限制每个主要细胞类型至多 80 个
target_celltypes <- c("ProC", "RepC", "Regc", "HomC", "EC", "PreHTC", "HTC", "FC")
for (ct in target_celltypes) {
  cells <- rownames(meta_data[meta_data$celltype.1 == ct, ])
  selected <- if (length(cells) > 350) sample(cells, 350) else cells
  selected_cells <- c(selected_cells, selected)
}

# 最大化保留 InFC 和 PreInFC
infc_cells <- rownames(meta_data[meta_data$celltype.1 %in% c("InFC", "PreInFC"), ])
selected_cells <- c(selected_cells, infc_cells)

# 提取子集
mycds_sub <- mycds[, selected_cells]
# 然后重新归一化与排序
mycds_sub <- estimateSizeFactors(mycds_sub)
mycds_sub <- estimateDispersions(mycds_sub)

disp_table <- dispersionTable(mycds_sub)
ordering_genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
mycds_sub <- setOrderingFilter(mycds_sub, ordering_genes)
#mycds_sub <- reduceDimension(mycds_sub, 
#max_components = 2, 
#reduction_method = 'DDRTree', 
#residualModelFormulaStr = "~orig.ident")

# 1. 选择轨迹构建基因
diff_test_res <- differentialGeneTest(mycds_sub, fullModelFormulaStr = "~celltype.1")
ordering_genes <- row.names(head(diff_test_res[order(diff_test_res$qval), ], 2000))
mycds_sub <- setOrderingFilter(mycds_sub, ordering_genes)





mycds_sub <- reduceDimension(mycds_sub,
                             method = "DDRTree",
                             max_components = 2,
                             norm_method = "log",
                             pseudo_expr = 1
                        )  # 👈 不设 ncenter

mycds_sub <- reduceDimension(
  mycds_sub,
  method = "DDRTree",
  max_components = 2,
  norm_method = "log",
  pseudo_expr = 1,
  ncenter = 20) # 👈 试 10~20，根据细胞复杂度调整



mycds_sub <- orderCells(mycds_sub)
mycds_sub <- orderCells(mycds_sub,root_state = 6)

plot_cell_trajectory(mycds_sub , color_by = "Pseudotime")
# 或按细胞类型：
plot_cell_trajectory(mycds_sub, color_by = "celltype.1")

plot_cell_trajectory(mycds_sub , color_by = "State")

table(pData(mycds_sub)$celltype.1, pData(mycds_sub)$State)


library(RColorBrewer)

celltypes <- unique(pData(mycds_sub)$celltype.1)
my_colors <- setNames(brewer.pal(n = length(celltypes), name = "Set3"), celltypes)

plot_cell_trajectory(mycds_sub, color_by = "celltype.1") +
  scale_color_manual(values = my_colors)

my_colors <- c(
  "ProC"     = "#D9D9D9",
  "RepC"     = "#D9D9D9",
  "Regc"     = "#D9D9D9",
  "HomC"     = "#D9D9D9",
  "EC"       = "#D9D9D9",
  "PreHTC"   = "#D9D9D9",
  "FC"       = "#E41A1C",  # 红
  "preFC"    = "#377EB8",  # 蓝
  "InFC"     = "#4DAF4A",  # 绿
  "PreInFC"  = "#984EA3",  # 紫
  "HTC"      = "#FF7F00"   # 橙
)
library(ggplot2)

plot_cell_trajectory(mycds_sub, color_by = "celltype.1") +
  scale_color_manual(values = my_colors)



# 使用浅色调和深色调区分两组细胞
my_colors <- c(
  "ProC"     = "#D0E1F9",  # 浅蓝
  "RepC"     = "#F9D0E1",  # 浅粉
  "Regc"     = "#FDF6B2",  # 浅黄
  "HomC"     = "#CCEBC5",  # 浅绿
  "EC"       = "#E6F5C9",  # 浅青绿
  "PreHTC"   = "#FEEBCB",  # 浅橘
  
  "FC"       = "#E41A1C",  # 深红
  "preFC"    = "#377EB8",  # 深蓝
  "InFC"     = "#4DAF4A",  # 深绿
  "PreInFC"  = "#984EA3",  # 深紫
  "HTC"      = "#FF7F00"   # 深橙
)

p5 <- plot_complex_cell_trajectory(mycds_sub, x = 1, y = 2,
                                   color_by = "celltype.1")
p5
ggsave("5Trajectory_dendrogram.pdf", plot = p5, width = 10, height = 6.5)
# 细胞密度图
p6 <- ggplot(pData(mycds_sub),aes(Pseudotime,colour = celltype.1,fill = celltype.1)) +
  geom_density(bw = 0.5, size = 1, alpha = 0.5)+theme_classic()
p6
ggsave("6Trajectory_Density.pdf", plot = p6, width = 10, height = 6.5)
# 指定基因的表达变化
genes = c(order.genes)[1:4]
p1 = plot_genes_in_pseudotime(mycds[genes],color_by="State")
p2 = plot_genes_in_pseudotime(mycds[genes],color_by="celltype")
p3 = plot_genes_in_pseudotime(mycds[genes],color_by="Pseudotime")
ggsave("7Trajectory_Pseudotime.pdf", plot = p1|p2|p3, width = 10, height = 6.5)

p1 = plot_genes_jitter(mycds[genes],grouping="State",color_by="State")
p2 = plot_genes_violin(mycds[genes],grouping="State",color_by="State")
p3 = plot_genes_in_pseudotime(mycds[genes],color_by="State")
ggsave("8Trajectory_jitter.pdf", plot = p1|p2|p3, width = 10, height = 6.5)

pData(mycds)$SAT1 = log2(exprs(mycds)["SAT1",] +1)
p1 = plot_cell_trajectory(mycds,color_by = "SAT1") + 
  scale_color_continuous(type = "viridis")

pData(mycds)$KLRB1 = log2(exprs(mycds)["KLRB1",] +1)
p2 = plot_cell_trajectory(mycds,color_by = "KLRB1") + 
  scale_color_continuous(type = "viridis")

pData(mycds)$HSPA8 = log2(exprs(mycds)["HSPA8",] +1)
p3 = plot_cell_trajectory(mycds,color_by = "HSPA8") + 
  scale_color_continuous(type = "viridis")

pData(mycds)$G3BP2 = log2(exprs(mycds)["G3BP2",] +1)
p4 = plot_cell_trajectory(mycds,color_by = "G3BP2") + 
  scale_color_continuous(type = "viridis")

ggsave("9Trajectory_Expression.pdf",plot = p1|p2|p3|p4,width=14,height=6.5)

#保存至seurat对象
pdata <- Biobase::pData(mycds)
sco <- AddMetaData(sco, metadata = pdata[,c("Pseudotime","State")])
saveRDS(sco, file = "10sco.pseudotime.rds")

#寻找拟时差异基因，通过monocle方法
Time_diff <- differentialGeneTest(mycds, cores = 10,
                                  fullModelFormulaStr = "~sm.ns(Pseudotime)")
write.csv(Time_diff, "11Time_diff_all.csv", row.names = F)
#画图，按qval排序，选取前100个
Time_genes <- Time_diff[order(Time_diff$qval), "gene_short_name"][1:100]
#num_clusters按行聚类，聚为多少类
p = plot_pseudotime_heatmap(mycds[Time_genes,], num_clusters=3, 
                            show_rownames=T, return_heatmap=T)
ggsave("12Time_heatmap.pdf", p, width = 5, height = 10)
#保存
hp.genes <- p$tree_row$labels[p$tree_row$order]
Time_diff_sig <- Time_diff[hp.genes, c("gene_short_name", "pval", "qval")]
write.csv(Time_diff_sig, "13Time_diff_sig.csv", row.names = F)

# 单细胞轨迹的“分支”分析
# 寻找和分叉点相关的基因
# BEAM分析,用于寻找以依赖于分支的方式调控的基因。
beam_res <- BEAM(mycds, branch_point = 1, cores = 10,
                 progenitor_method = "duplicate")
write.csv(beam_res, "14BEAM_all.csv", row.names = F)
#前100个
BEAM_genes <- beam_res[order(beam_res$qval), "gene_short_name"][1:100]
p <- plot_genes_branched_heatmap(
  mycds[BEAM_genes,],  branch_point = 1, num_clusters = 3, show_rownames = T, return_heatmap = T)
ggsave("15BEAM_heatmap.pdf", p$ph_res, width = 6.5, height = 10)
#保存
hp.genes <- p$ph_res$tree_row$labels[p$ph_res$tree_row$order]
BEAM_sig <- beam_res[hp.genes, c("gene_short_name", "pval", "qval")]
write.csv(BEAM_sig, "16BEAM_sig.csv", row.names = F)

