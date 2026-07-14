library(Seurat)
library(scDblFinder)
library(SeuratDisk)  # 若需辅助转换
pbmc30 = readRDS("pcs30pbmc_UMPA.TSNE.rds")
# 转换为 SCE
sce <- as.SingleCellExperiment(pbmc30)
#sce <- scDblFinder(sce)
sce <- scDblFinder(sce, dbr = 0.07, samples = sce$orig.ident)

pbmc$scDblFinder.class <- sce$scDblFinder.class
table(pbmc$scDblFinder.class)
pbmc30$scDblFinder.class <- sce$scDblFinder.class
DimPlot(pbmc30, group.by = "scDblFinder.class")

VlnPlot(pbmc, group.by = "scDblFinder.class", 
        features = c("nCount_RNA", "nFeature_RNA"), 
        pt.size = 0, ncol = 2)
saveRDS(pbmc30,"pbmc30.rds")
pbmc30 = readRDS("pbmc30.rds")
saveRDS(pbmc30_singlecell,"pbmc_singlecell_fianl.rds")
pbmc30_singlecell<- subset(pbmc30, subset = scDblFinder.class == "singlet")
DimPlot(pbmc30_singlecell, group.by = "scDblFinder.class")

DimPlot(pbmc30, group.by = "scDblFinder.class")

pbmc <- RunUMAP(pbmc30_singlecell, dims = 1:10)  # dims 可根据你的 PCA 数量调整
DimPlot(pbmc, group.by = "scDblFinder.class")
table(pbmc$seurat_clusters, pbmc$scDblFinder.class)[c("15", "16"), ]
