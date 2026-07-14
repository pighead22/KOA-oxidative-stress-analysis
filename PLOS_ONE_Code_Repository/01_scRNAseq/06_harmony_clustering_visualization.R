
#加载
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
#install.packages("harmony")
library(Rogue)
library(clustree)
library(harmony)

#目录
setwd("/Users/a123123/Downloads/singlefinal")

#读取
pbmc = readRDS("pbmc_singlecell_fianl.rds")

#设置激活的矩阵及分组信息
#DefaultAssay(pbmc)
#DefaultAssay(pbmc) = "SCT"
#DefaultAssay(pbmc)

table(Idents(pbmc))
Idents(pbmc) = "orig.ident"
table(Idents(pbmc))

#10个变化最大的基因
top10 <- head(VariableFeatures(pbmc), 10)

#画图
pdf(file="1.pdf",width=7,height=6)
VariableFeaturePlot(object = pbmc)
dev.off()

pdf(file="2.pdf",width=7,height=6)
LabelPoints(plot = VariableFeaturePlot(object = pbmc), points = top10, repel = TRUE)
dev.off()

#PCA
pbmc <- RunPCA(pbmc, verbose = F)

#主成分分析图形
pdf(file="3.pdf",width=7,height=6)
DimPlot(object = pbmc, reduction = "pca")
dev.off()

#绘制每个PCA成分的相关基因
pdf(file="4.pdf",width=10,height=9)
VizDimLoadings(object = pbmc, dims = 1:4, reduction = "pca",nfeatures = 20)
dev.off()

#主成分分析热图
pdf(file="5.pdf",width=10,height=9)
DimHeatmap(object = pbmc, dims = 1:4, cells = 500, balanced = TRUE,nfeatures = 30,ncol=2)
dev.off()

#选取合适的PC
#主成分累积贡献大于90%,选择拐点
pdf(file="6.pdf",width=7,height=6)
ElbowPlot(pbmc, ndims = 50)
dev.off()

#确定与每个 PC 的百分比   
pct <- pbmc [["pca"]]@stdev / sum( pbmc [["pca"]]@stdev) * 100
pct

#计算每个 PC 的累计百分比
cumu <- cumsum(pct)
cumu

#设置PC
pcs = 1:30

#harmony
#pbmc <- RunHarmony(pbmc, group.by.vars="orig.ident", assay.use="SCT", max.iter.harmony = 20)
pbmc <- RunHarmony(pbmc, group.by.vars="orig.ident", assay.use="RNA", max.iter.harmony = 20)

table(pbmc@meta.data$orig.ident)

#选取合适的分辨率
#从0.1-2的resolution结果均运行一遍
seq = seq(0.1,2,by=0.1)
pbmc <- FindNeighbors(pbmc,  dims = pcs) 
for (res in seq){
  pbmc = FindClusters(pbmc, resolution = res)
}

#画图
#p1 = clustree(pbmc,prefix = "SCT_snn_res.")+coord_flip()
p1 = clustree(pbmc,prefix = "RNA_snn_res.")+coord_flip()
p = p1+plot_layout(widths = c(3,1))
#ggsave("SCT_sun_res.png", p, width = 30, height = 14)
ggsave("RNA_sun_res.png", p, width = 30, height = 14)

#降维聚类,去批次处理
pbmc <- FindNeighbors(pbmc, reduction = "harmony",  dims = pcs) %>% FindClusters(resolution = 1)
pbmc <- RunUMAP(pbmc, reduction = "harmony",  dims = pcs) %>% RunTSNE(dims = pcs, reduction = "harmony")
#降维聚类
#pbmc <- FindNeighbors(pbmc, reduction = "pca",  dims = pcs) %>% FindClusters(resolution = 1)
#pbmc <- RunUMAP(pbmc, reduction = "pca",  dims = pcs) %>% RunTSNE(dims = pcs, reduction = "pca")

colnames(pbmc@meta.data)
#画图
pdf(file="umap(pcs30).pdf",width=7,height=6)
DimPlot(pbmc, reduction = "umap", label = T)
dev.off()

pdf(file="8(pcs30).pdf",width=7,height=6)
DimPlot(pbmc,reduction = "umap",label = F,group.by = "orig.ident")
dev.off()

pdf(file="9.pdf",width=7,height=6)
DimPlot(pbmc,reduction = "umap",label = F,group.by = "Is_Double")
dev.off()

pdf(file="tsne2(pcs30).pdf",width=7,height=6)
DimPlot(pbmc, reduction = "tsne", label = T)
dev.off()

pdf(file="tsne1(pcs30).pdf",width=7,height=6)
DimPlot(pbmc,reduction = "tsne",label = F,group.by = "orig.ident")
dev.off()

pdf(file="tsne2(pcs30).pdf",width=7,height=6)
DimPlot(pbmc,reduction = "tsne",label = F,group.by = "Is_Double")
dev.off()

#保存
saveRDS(pbmc,"pcs30pbmc_UMPA.TSNE.rds")
# 确保默认 reduction 是 UMAP
DefaultAssay(pbmc) <- "RNA"

# 按 seurat_clusters 分组，按 orig.ident 拆分子图
DimPlot(pbmc, reduction = "umap", 
        group.by = "seurat_clusters", 
        split.by = "orig.ident", 
        label = TRUE, pt.size = 0.2) + 
  ggtitle("Cluster Consistency across Samples")

library(dplyr)
table_df <- table(pbmc$orig.ident, pbmc$seurat_clusters)
prop_df <- prop.table(table_df, margin = 1)  # 行归一化
barplot(t(prop_df), beside = FALSE, col = rainbow(17),
        legend= TRUE, xlab = "Samples", ylab = "Proportion")


barplot(t(prop_df), beside = FALSE,
        col = rainbow(nrow(t(prop_df))),
        legend = rownames(prop_df),
        args.legend = list(x = "bottom", horiz = TRUE, inset = -0.3),
        las = 2, cex.names = 0.8)


library(RColorBrewer)


library(RColorBrewer)
n_clusters <- length(unique(pbmc$seurat_clusters))
colors <- brewer.pal(n = n_clusters, name = "Paired")  # 或 Set3

barplot(t(prop_df), beside = FALSE,
        col = colors,
        legend = rownames(prop_df),
        args.legend = list(x = "bottom", horiz = TRUE, inset = -0.3),
        las = 2)

# 假设 prop_df 的行名为 0~16，且顺序为 0→16
# 按照从上到下的顺序重新排序颜色和标签
cluster_order <- as.character(16:0)  # 顺序为 16, 15, ..., 0

# 手动指定颜色，顺序与图中一致（你可以替换为你的颜色向量）
cluster_colors <- c("#D73027", "#E78AC3", "#D95FEC", "#984EA3", "#377EB8",
                    "#4DAF4A", "#80B1D3", "#A6CEE3", "#66C2A5", "#B3DE69",
                    "#33A02C", "#B2DF8A", "#FFFF33", "#FDBF6F", "#FF7F00",
                    "#FB9A99", "#E41A1C")[17:1]  # 倒序排列

# 添加图例
legend("topright",
       legend = paste("Cluster", cluster_order),
       fill = cluster_colors,
       border = NA,
       cex = 0.8,
       title = "Cluster",
       ncol = 1,
       bty = "n")


legend("topright",
       inset = c(-3, 0),  # 向右移出图框，适当调整
       legend = paste("Cluster", 16:0),
       fill = cluster_colors,
       border = NA,
       xpd = TRUE,  # 允许绘制在图外
       cex = 0.7,
       bty = "n",
       ncol = 1,
       title = "Cluster")





