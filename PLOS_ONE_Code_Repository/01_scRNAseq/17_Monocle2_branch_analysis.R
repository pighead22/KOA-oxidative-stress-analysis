load("Bra_rna_wgcna5.20.RData")
sco=Bra_rna
# 提取 meta.data 中 GSM5203395_oa 样本的细胞名称
cells_3393 <- rownames(sco@meta.data)[sco@meta.data$orig.ident == "GSM5203393_oa"]

# 从 sco 中提取该样本的子集
sco <- subset(sco, cells = cells_3393)
table(sco@meta.data$celltype.1) 


mycds <- reduceDimension(mycds, max_components = 2, reduction_method = 'DDRTree')


expr_sparse <- exprs(mycds)  # 提取原表达矩阵

# 获取所有 InFC 和 PreInFC 的细胞名
target_cells <- rownames(pData(mycds))[pData(mycds)$celltype.1 %in% c("InFC", "PreInFC")]

# 其他非目标细胞
other_cells <- setdiff(colnames(mycds), target_cells)

# 目标细胞：InFC 和 PreInFC
target_cells <- rownames(pData(mycds))[pData(mycds)$celltype.1 %in% c("InFC", "PreInFC")]

# EC 细胞名称
ec_cells <- rownames(pData(mycds))[pData(mycds)$celltype.1 == "EC"]

# 如果 EC 细胞数超过 30，则随机抽取 30 个
if (length(ec_cells) > 60) {
  set.seed(123)  # 设置种子保证可重复性
  ec_cells <- sample(ec_cells, 60)
}

# 合并目标细胞（InFC, PreInFC）与最多 30 个 EC
target_cells_combined <- c(target_cells, ec_cells)

# 其他非目标细胞（不包括 InFC、PreInFC、EC）
other_cells <- setdiff(colnames(mycds), target_cells_combined)
# 去除 EC 的 other_cells
other_cells_no_ec <- other_cells[pData(mycds)[other_cells, "celltype.1"] != "EC"]

# 再抽样
set.seed(123)
other_sample <- sample(other_cells_no_ec, 2100)

# 合并目标细胞（包含 ≤10 个 EC）与其他抽样细胞
subset_cells <- c(target_cells_combined, other_sample)

# 检查 EC 数量
sum(pData(mycds)[subset_cells, "celltype.1"] == "EC")  # 应 ≤ 10


# 构建新的 CellDataSet 子集
mycds_sub <- newCellDataSet(expr_sparse[, subset_cells],
                            phenoData = new("AnnotatedDataFrame", data = pData(mycds)[subset_cells, ]),
                            featureData = new("AnnotatedDataFrame", data = fData(mycds)),
                            lowerDetectionLimit = 0.5,
                            expressionFamily = negbinomial.size())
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


mycds_sub <- orderCells(mycds_sub)
#mycds_sub <- orderCells(mycds_sub,root_state = 8)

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


my_colors<- c(
 "ProC"     = "#D0E1F9",  # 天蓝
     "RepC"     = "#F9D0E1",  # 桃红
     "Regc"     = "#D4C500",  # 橄榄黄
      "HomC"     = "#CCEBC5",  # 青绿
      "EC"       = "#A6D96A",  # 黄绿
      "PreHTC"   = "#FCAE91"  , # 珊瑚橘
  "FC"       = "#E41A1C",  # 深红
  "preFC"    = "#377EB8",  # 深蓝
  "InFC"     = "#4DAF4A",  # 深绿
  "PreInFC"  = "#984EA3",  # 深紫
  "HTC"      = "#FF7F00"   # 深橙
   )


library(ggplot2)

plot_cell_trajectory(mycds_sub, color_by = "celltype.1") +
  scale_color_manual(values = my_colors)
mycds_sub <- orderCells(mycds_sub,root_state = 1)
#p5 <- plot_complex_cell_trajectory(mycds_sub, x = 1, y = 2,
                                   color_by = "celltype.1")

# 1. 生成轨迹图并应用自定义颜色
p5 <- plot_complex_cell_trajectory(
  mycds_sub,
  x = 1,
  y = 2,
  color_by = "celltype.1"
) + 
  scale_color_manual(values = my_colors)

# 2. 显示图像
p5

# 3. 保存为 PDF，确保颜色一致

ggsave("1500Trajectory_dendrogram.pdf", plot = p5, width = 10, height = 6.5)
# 细胞密度图
#p6 <- ggplot(pData(mycds_sub),aes(Pseudotime,colour = celltype.1,fill = celltype.1)) +
  geom_density(bw = 0.5, size = 1, alpha = 0.5)+theme_classic()
#p6
#ggsave("6Trajectory_Density.pdf", plot = p6, width = 10, height = 6.5)
library(ggplot2)

p6 <- ggplot(pData(mycds_sub), aes(x = Pseudotime, colour = celltype.1, fill = celltype.1)) +
  geom_density(bw = 0.5, size = 1, alpha = 0.5) +
  scale_color_manual(values = my_colors) +  # 设置线条颜色
  scale_fill_manual(values = my_colors) +   # 设置填充颜色
  theme_classic()

p6
ggsave("1500Trajectory_Density.pdf", plot = p6, width = 10, height = 6.5)

# 提取 pseudotime ≈ 20 的细胞
pseudo_df <- pData(mycds_sub)
pseudo_df$cell <- rownames(pseudo_df)

# 筛选 pseudotime 在 19.5–20.5 范围的细胞
cells_p20 <- subset(pseudo_df, Pseudotime >= 14 & Pseudotime <= 16)

# 查看细胞类型组成
table(cells_p20$celltype.1)
prop.table(table(cells_p20$celltype.1))  # 查看百分比
# 指定基因的表达变化
genes = c(ordering_genes [1:4])
genes<- c("CYBA", "SPP1")
p1 = plot_genes_in_pseudotime(mycds_sub[genes],color_by="State")
p2 = plot_genes_in_pseudotime(mycds_sub[genes],color_by="celltype.1")
p3 = plot_genes_in_pseudotime(mycds_sub[genes],color_by="Pseudotime")
ggsave("7Trajectory_Pseudotime.pdf", plot = p1|p2|p3, width = 10, height = 6.5)

p1 <- plot_genes_in_pseudotime(mycds_sub[genes, ], color_by = "State")
p2 <- plot_genes_in_pseudotime(mycds_sub[genes, ], color_by = "celltype.1") +
  scale_color_manual(values = my_colors)
p3 <- plot_genes_in_pseudotime(mycds_sub[genes, ], color_by = "Pseudotime")

# 保存拼图（使用 patchwork）
library(patchwork)
ggsave("新15001Trajectory_Pseudotime.pdf", plot = p1 | p2 | p3, width = 10, height = 6.5)

p1 = plot_genes_jitter(mycds_sub[genes],grouping="State",color_by="State")
p2 = plot_genes_violin(mycds_sub[genes],grouping="State",color_by="State")
p3 = plot_genes_in_pseudotime(mycds_sub[genes],color_by="State")
ggsave("8Trajectory_jitter.pdf", plot = p1|p2|p3, width = 10, height = 6.5)

pData(mycds_sub)$CYBA = log2(exprs(mycds_sub)["CYBA",] +1)
p1 = plot_cell_trajectory(mycds_sub,color_by = "CYBA") + 
  scale_color_continuous(type = "viridis")

pData(mycds_sub)$SPP1 = log2(exprs(mycds_sub)["SPP1",] +1)
p2 = plot_cell_trajectory(mycds_sub,color_by = "SPP1") + 
  scale_color_continuous(type = "viridis")

pData(mycds)$HSPA8 = log2(exprs(mycds)["HSPA8",] +1)
p3 = plot_cell_trajectory(mycds,color_by = "HSPA8") + 
  scale_color_continuous(type = "viridis")

pData(mycds)$G3BP2 = log2(exprs(mycds)["G3BP2",] +1)
p4 = plot_cell_trajectory(mycds,color_by = "G3BP2") + 
  scale_color_continuous(type = "viridis")

ggsave("91Trajectory_Expression.pdf",plot = p1|p2,width=14,height=6.5)

#保存至seurat对象
pdata <- Biobase::pData(mycds_sub)
sco <- AddMetaData(sco, metadata = pdata[,c("Pseudotime","State")])
saveRDS(sco, file = "1500sco.pseudotime.rds")
saveRDS(mycds_sub, file = "1500mycds_sub.rds")
#寻找拟时差异基因，通过monocle方法
Time_diff <- differentialGeneTest(mycds_sub, cores = 1
                                  fullModelFormulaStr = "~sm.ns(Pseudotime)")
write.csv(Time_diff, "11Time_diff_all.csv", row.names = F)
#画图，按qval排序，选取前100个
Time_genes <- Time_diff[order(Time_diff$qval), "gene_short_name"][1:100]
#num_clusters按行聚类，聚为多少类
p = plot_pseudotime_heatmap(mycds_sub[Time_genes,], num_clusters=3, 
                            show_rownames=T, return_heatmap=T)
ggsave("12Time_heatmap.pdf", p, width = 5, height = 10)
#保存
hp.genes <- p$tree_row$labels[p$tree_row$order]
Time_diff_sig <- Time_diff[hp.genes, c("gene_short_name", "pval", "qval")]
write.csv(Time_diff_sig, "13Time_diff_sig.csv", row.names = F)

# 单细胞轨迹的“分支”分析
# 寻找和分叉点相关的基因
# BEAM分析,用于寻找以依赖于分支的方式调控的基因。
beam_res <- BEAM(mycds_sub, branch_point = 1, cores = 1,
                 progenitor_method = "duplicate")
write.csv(beam_res, "14BEAM_all.csv", row.names = F)
#前100个
BEAM_genes <- beam_res[order(beam_res$qval), "gene_short_name"][1:100]
p <- plot_genes_branched_heatmap(
  mycds_sub,  branch_point = 1, num_clusters = 3, show_rownames = T, return_heatmap = T)
ggsave("15BEAM_heatmap.pdf", p$ph_res, width = 6.5, height = 10)
#保存
hp.genes <- p$ph_res$tree_row$labels[p$ph_res$tree_row$order]
BEAM_sig <- beam_res[hp.genes, c("gene_short_name", "pval", "qval")]
write.csv(BEAM_sig, "16BEAM_sig.csv", row.names = F)

