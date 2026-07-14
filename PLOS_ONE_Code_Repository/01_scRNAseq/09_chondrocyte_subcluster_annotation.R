
#加载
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

#目录
setwd("/Users/a123123/Downloads/singlefinal")

#读取
pbmc = readRDS("7pbmc_celltype.rds")

DefaultAssay(pbmc)
#DefaultAssay(pbmc) = "RNA"
table(Idents(pbmc))
#Idents(pbmc) = "nCount_RNA"

#寻找marker
pbmc.markers1 <- FindAllMarkers(pbmc, only.pos = TRUE,logfc.threshold = 1,)
write.csv(pbmc.markers1,file="markers.1.SCT.csv")

DefaultAssay(pbmc) = "RNA"
pbmc.markers2 <- FindAllMarkers(pbmc, only.pos = TRUE,logfc.threshold = 1)
write.csv(pbmc.markers2,file="markers.2.RNA.csv")
DefaultAssay(pbmc)
DefaultAssay(pbmc) = "RNA"

#创建marker集合
markers <- c(
  "C11orf96", "BMP2", "HMGA1",         # ProC
  "CHRDL2", "FRZB", "CYTL1",           # EC
  "CHI3L1", "CHI3L2",                  # RegC
  "CILP2", "CILP", "OGN",              # RepC
  "HSPA1B", "HSPA1A", "HSPA6", "DDIT3", "JUN",  # HomC
  "PRG4", "ABI3BP", "CRTAC1",          # preHTC
  "SPP1", "IBSP", "COL10A1",           # HTC
  "COL27A1", "PLCG2", "WWP2",          # preFC
  "MMP2", "COL1A1", "COL1A2",          # FC
  "STMN1","PCLAF","H2AFZ" ,             #ProFC
  "CXCL8", "CD74", "GPR183"        # InFC
  
         
 
)
#画图
p <- FeaturePlot(pbmc, features = markers, ncol = 3)
p

ggsave("InfC.pdf", p, width = 15, height = 10)

p <- DotPlot(pbmc, features = markers) + RotatedAxis()
p
ggsave("DotPlotmarkers111.pdf", p, width = 14, height = 6)

p <- VlnPlot(pbmc, features = markers, stack = T, flip = T) + NoLegend()
ggsave("3markers.pdf", p, width = 14, height = 6)

pdf(file="4markers.pdf",width=7,height=6)
DimPlot(pbmc, reduction = "umap", label = T)
dev.off()

#第一次
#immune epithelial stromal
pbmc$celltype.1 <- recode(pbmc@meta.data$seurat_clusters,
                          "0" = "ProC",
                          "1" = "RepC",
                          "2" = "ProC",
                          "3" = "Regc",
                          "4" = "Regc",
                          "5" = "HomC",
                          "6" = "EC",
                          "7" = "PreHTC",
                          "8" = "RepC",
                          "9" = "RepC",
                          "10" = "Regc",
                          "11" = "HTC",
                          "12" = "FC",
                          "13" = "HomC",
                          "14" = "preFC",
                          "15" = "InFC",
                          "16" = "ProFC")

#查看各个细胞群的亚型
table(pbmc@meta.data$celltype.1)

#换个配色
Biocols = c('#AB3282', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
            '#E95C59', '#E59CC4','#E5D2DD' , '#23452F', '#BD956A', '#8C549C', '#585658',
            '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
            '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
            '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
            '#968175')

#画图
p = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.1",cols = Biocols)
p
ggsave("celltype1.pdf", p, width = 7, height = 6)







#第二次
#Marker基因标记
markers <- c("ACTA2", #Fibroblast
             "PECAM1","VWF","ENG", #Endothelial
             "CMA1","MS4A2","TPSAB1","TPSB2", #Mast
             "AR","KRT19","KRT18","KRT8", #Luminal
             "TP63","KRT14","KRT5", #Basal/intermediate
             "LYZ","FCGR3A","CSF1R","CD68","CD163","CD14","UCHL1","HAVCR2", #Monolytic
             "PDCD1","CTLA4","CD8A","SELL","PTPRC","CD4","BTLA","IL2RA","IL7R","CCR7","CD28","CD27","SLAMF1","DPP4","CD7","CD2","CD3G","CD3E","CD3D") #T

#画图
# p <- FeaturePlot(pbmc, features = markers, ncol = 3)
# ggsave("6.pdf", p, width = 15, height = 32)
p <- DotPlot(pbmc, features = markers) + RotatedAxis()
ggsave("7.pdf", p, width = 14, height = 6)
p <- VlnPlot(pbmc, features = markers, stack = T, flip = T) + NoLegend()
ggsave("8.pdf", p, width = 14, height = 6)

#Fibroblast  Endothelia  Mast  Luminal Basal/intermediate  Monolytic  T
pbmc$celltype.main <- recode(pbmc@meta.data$seurat_clusters,
                             "0" = "ProC",
                             "1" = "RepC",
                             "2" = "ProC",
                             "3" = "Regc",
                             "4" = "Regc",
                             "5" = "HomC",
                             "6" = "EC",
                             "7" = "PreHTC",
                             "8" = "RepC",
                             "9" = "RepC",
                             "10" = "Regc",
                             "11" = "HTC",
                             "12" = "FC",
                             "13" = "HomC",
                             "14" = "preFC",
                             "15" = "InFC",
                             "16" = "ProFC")

                             
                             

#查看各个细胞群的亚型
table(pbmc@meta.data$celltype.main)
#画图
p = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.main")
p
ggsave("5markers.pdf", p, width = 7, height = 6)

p1 = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.main")
p2 = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.1")
ggsave("6markers.pdf", p1|p2, width = 15, height = 6)







#第三次
#Fibroblast  Endothelia  Mast  Luminal Basal/intermediate  Monolytic  T
pbmc$celltype.main <- recode(pbmc@meta.data$seurat_clusters,
                             "0" = "Luminal",
                             "1" = "Luminal",
                             "2" = "Luminal",
                             "3" = "Fibroblast",
                             "4" = "Endothelia",
                             "5" = "Mast",
                             "6" = "Luminal",
                             "7" = "Luminal",
                             "8" = "Luminal",
                             "9" = "Monolytic",
                             "10" = "T",
                             "11" = "Mast",
                             "12" = "Luminal",
                             "13" = "Luminal",
                             "14" = "Mast",
                             "15" = "Luminal",
                             "16" = "Luminal",
                             "17" = "Luminal",
                             "18" = "Endothelia",
                             "19" = "Endothelia",
                             "20" = "Basal/intermediate",
                             "21" = "Endothelia",
                             "22" = "Luminal")

#查看各个细胞群的亚型
table(pbmc@meta.data$celltype.main)

#画图
p = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.main")
ggsave("11.pdf", p, width = 7, height = 6)

p1 = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.main")
p2 = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.1")
ggsave("12.pdf", p1|p2, width = 15, height = 6)

p1 = DimPlot(pbmc, reduction = "tsne", label = T,group.by = "celltype.main")
p2 = DimPlot(pbmc, reduction = "tsne", label = T,group.by = "celltype.1")
ggsave("13.pdf", p1|p2, width = 15, height = 6)






#第四次
#Marker基因标记
markers <- c("ACTA2", #Fibroblast
             "PECAM1","VWF","ENG", #Endothelial
             "MS4A2","TPSAB1","TPSB2", #Mast
             "AR","KRT19","KRT18","KRT8", #Luminal
             "TP63","KRT14","KRT5", #Basal/intermediate
             "LYZ","FCGR3A","CSF1R","CD68","CD163","CD14", #Monolytic
             "DPP4","CD7","CD2","CD3G","CD3E","CD3D") #T

#画图
p <- DotPlot(pbmc, features = markers,group.by = "celltype.main") + RotatedAxis()
ggsave("14.pdf", p, width = 14, height = 6)

#查看各个细胞群的亚型
table(pbmc@meta.data$celltype.main)









#分组
table(Idents(pbmc))
Idents(pbmc) = "celltype.main"
table(Idents(pbmc))

#矩阵
DefaultAssay(pbmc)

#寻找每个细胞类型的markers
pbmc.markers3 <- FindAllMarkers(pbmc, only.pos = TRUE,logfc.threshold = 1,min.pct = 0.3)
write.csv(pbmc.markers3,file="markers.celltype1.RNA.csv")

#提取前10的marker
top10 <- pbmc.markers3 %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

#对这些基因进行scaledata
markers = as.data.frame(top10[,"gene"])
pbmc <- ScaleData(pbmc, features = as.character(unique(markers$gene)))

#画图
p = DoHeatmap(pbmc,
          features = as.character(unique(markers$gene)),
          group.by = "celltype.main")
p
ggsave("151.pdf", p, width = 26, height = 15)

#每个细胞亚群抽最少的细胞类型
allCells = names(Idents(pbmc))
allType = levels(Idents(pbmc))
choose_Cells = unlist(lapply(allType, function(x){
  cgCells = allCells[Idents(pbmc)== x ]
  cg=sample(cgCells,min(table(pbmc@meta.data$celltype.main)))
  cg
}))

#提取
cg_sce = pbmc[, allCells %in% choose_Cells]
table(Idents(cg_sce))

#画图
p = DoHeatmap(cg_sce,
              features = as.character(unique(markers$gene)),
              group.by = "celltype.main")
ggsave("161.pdf", p, width = 13, height = 13)




#堆叠柱状图
cell.prop<-as.data.frame(prop.table(table(pbmc@meta.data$celltype.main, pbmc@meta.data$orig.ident)))
colnames(cell.prop)<-c("cluster","group","proportion")

p = ggplot(cell.prop,aes(group,proportion,fill=cluster))+
  geom_bar(stat="identity",position="fill")+
  ggtitle("")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))
ggsave("17.pdf", p, width = 10, height = 9)

#保存
saveRDS(pbmc,"pbmc_Regc_celltype.rds")

#堆叠柱状图
cell.prop<-as.data.frame(prop.table(table(pbmc@meta.data$celltype.main, pbmc@meta.data$orig.ident)))
colnames(cell.prop)<-c("cluster","group","proportion")

p = ggplot(cell.prop,aes(group,proportion,fill=cluster))+
  geom_bar(stat="identity",position="fill")+
  ggtitle("")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))
ggsave("17.pdf", p, width = 10, height = 9)

#保存
saveRDS(pbmc,"7pbmc_celltypefianl.rds")


library(ggplot2)
library(RColorBrewer)

# 重新构造比例数据
cell.prop <- as.data.frame(prop.table(table(pbmc@meta.data$celltype.main, pbmc@meta.data$orig.ident)))
colnames(cell.prop) <- c("cluster", "group", "proportion")

# 设置自定义颜色（使用更强区分度的 Set3 或 Paired，支持12个分类）
n_clusters <- length(unique(cell.prop$cluster))
palette_colors <- brewer.pal(min(n_clusters, 12), "Set3")  # 可换为 "Paired" 或自定义

# 绘图
p <- ggplot(cell.prop, aes(group, proportion, fill = cluster)) +
  geom_bar(stat = "identity", position = "fill", width = 0.8) +
  scale_fill_manual(values = palette_colors) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 14),
    axis.ticks.length = unit(0.4, 'cm'),
    legend.position = "bottom",                         # 图例移至底部
    legend.direction = "horizontal",                    # 横向排列
    legend.title = element_blank(),                     # 去掉图例标题
    legend.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  ylab("Proportion")

# 保存图像
ggsave("17.pdf", plot = p, width = 10, height = 9)


library(ggplot2)
library(RColorBrewer)

# 1. 构造分组信息（正常 vs OA）
pbmc@meta.data$group2 <- ifelse(pbmc@meta.data$orig.ident %in% c("GSM5203389", "GSM5203390", "GSM5203391"),
                                "Normal", "OA")

# 2. 计算 group2 和 celltype.main 的比例表
cell.prop2 <- as.data.frame(prop.table(table(pbmc@meta.data$celltype.main, pbmc@meta.data$group2), margin = 2))
colnames(cell.prop2) <- c("cluster", "group", "proportion")

# 3. 设置配色
n_clusters <- length(unique(cell.prop2$cluster))
palette_colors <- brewer.pal(min(n_clusters, 12), "Set3")  # 可选"Paired"

# 4. 绘图
p <- ggplot(cell.prop2, aes(group, proportion, fill = cluster)) +
  geom_bar(stat = "identity", position = "fill", width = 0.6) +
  scale_fill_manual(values = palette_colors) +
  theme_bw(base_size = 14) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(size = 13),
    axis.title.y = element_text(size = 14),
    axis.ticks.length = unit(0.4, 'cm'),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  ylab("Proportion") +
  ggtitle("Cell Type Composition: Normal vs OA")

# 5. 保存图像
ggsave("Normal_vs_OA_Celltype_Proportion.pdf", plot = p, width = 7, height = 9)
