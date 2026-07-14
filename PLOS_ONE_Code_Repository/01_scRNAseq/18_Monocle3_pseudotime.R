# 仅提取 OA 样本的细胞
oa_cells <- WhichCells(pbmc, expression = group == "OA")

# 提取 OA 组细胞名称
oa_cells <- rownames(pbmc@meta.data)[pbmc$group == "OA"]

# 子集 Seurat 对象
sco_oa <- subset(pbmc, cells = oa_cells)

# 表达矩阵
data <- GetAssayData(sco_oa, assay = 'RNA', layer = 'counts')

# meta 信息
cell_metadata <- sco_oa@meta.data

# 基因信息
gene_annotation <- data.frame(gene_short_name = rownames(data), row.names = rownames(data))

# 构建 Monocle3 对象
cds <- new_cell_data_set(data, cell_metadata = cell_metadata, gene_metadata = gene_annotation)

cds <- preprocess_cds(cds, method = "PCA")
cds <- reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = "PCA")

# 替换为 Seurat 的 UMAP（只限 OA 子集）
int.embed <- Embeddings(sco_oa, reduction = "umap")
int.embed <- int.embed[colnames(cds), ]  # ✅ 关键修复：以 cds 的细胞名为索引
cds@int_colData$reducedDims$UMAP <- int.embed

# 聚类 + 学习轨迹
cds <- cluster_cells(cds)
cds <- learn_graph(cds, learn_graph_control = list(euclidean_distance_ratio = 0.8))

cds <- learn_graph(cds,
                   use_partition = FALSE,  # 使用分区（默认 TRUE）
                   learn_graph_control = list(
                     euclidean_distance_ratio = 60,  # ⬇️ 更小值 = 更少节点
                     minimal_branch_len = 9,         # ⬆️ 更长分支才保留
                     ncenter = 30                 # ⬇️ 聚类中心个数（减少轨迹复杂度）
                   ))


# 可视化轨迹结构（可按 celltype.1、pseudotime、group 等上色）
p1 <- plot_cells(cds, color_cells_by = "celltype.1", show_trajectory_graph = TRUE,label_cell_groups = TRUE,
                 label_groups_by_cluster = FALSE)
p1
ggsave("OA_Trajectory_CellType.pdf", p1, width = 7, height = 5)


int.embed <- Embeddings(sco, "umap")
int.embed <- int.embed[rownames(cds@int_colData$reducedDims$UMAP), ]
cds@int_colData$reducedDims$UMAP <- int.embed


cds <- learn_graph(cds,
                   use_partition = FALSE,  # 使用分区（默认 TRUE）
                   learn_graph_control = list(
                     euclidean_distance_ratio = 60,  # ⬇️ 更小值 = 更少节点
                     minimal_branch_len = 9,         # ⬆️ 更长分支才保留
                     ncenter = 50                 # ⬇️ 聚类中心个数（减少轨迹复杂度）
                   ))


# 自动推断根节点（Monocle3 会根据轨迹拓扑选一个最早节点）
cds <- order_cells(cds, reduction_method = "UMAP")
plot_cells(cds,
           color_cells_by = "pseudotime",
           label_groups_by_cluster = FALSE,
           label_leaves = TRUE,
           label_branch_points = TRUE,
           show_trajectory_graph = TRUE) +
  ggtitle("Seurat UMAP + Monocle Pseudotime")


plot_cells(cds, show_trajectory_graph = TRUE, color_cells_by = "celltype.1")
















