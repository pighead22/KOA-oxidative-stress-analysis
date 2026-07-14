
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
library(monocle)
library(tidyverse)
library(CellChat)
#CellChat version 1.6.1
library(ComplexHeatmap)
#目录
setwd("/Users/a123123/Downloads/singlefinal")

#读入
pbmc <- readRDS("7pbmc_celltype.rds")
pbmc <- readRDS("3cellchat.rds")
#创建CellChat对象
table(pbmc@meta.data$celltype.1)
table(pbmc@meta.data$orig.ident)

#注意，第一个输入是表达矩阵，可以多试试几个格式
#pbmc@assays$RNA@data
#pbmc@assays$SCT@data
GetAssayData(object = pbmc@assays$RNA, layer = "data")
#GetAssayData(object = pbmc@assays$SCT, layer = "data")

#cellchat <- createCellChat(pbmc@assays$RNA@data,meta=pbmc@meta.data,
                           group.by="celltype.1")

# 提取 counts 数据
expr <- GetAssayData(pbmc, assay = "RNA", layer = "counts")

# 创建 CellChat 对象
cellchat <- createCellChat(object = expr,
                           meta = pbmc@meta.data,
                           group.by = "celltype.1")

#设置配体受体交互数据库,小鼠用CellChatDB.mouse
CellChatDB <- CellChatDB.human

#自分泌/旁分泌信号相互作用
#细胞外基质（ECM）受体相互作用
#细胞-细胞接触相互作用
showDatabaseCategory(CellChatDB)

#添加参考数据库
#可以选择数据库子集用于分析
cellchat@DB
#CellChatDB <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB

#提取细胞通讯信号基因
cellchat <- subsetData(cellchat)

#多线程
future::plan("multisession", workers = 6)

#识别过表达的配体、受体基因
cellchat <- identifyOverExpressedGenes(cellchat)

#识别过表达的配体-受体对
options(future.globals.maxSize = 4 * 1024^3)  # 4GB（你也可以改为 2GB 等）

cellchat <- identifyOverExpressedInteractions(cellchat)

#数据校正（可选）
#根据高度可信的实验验证的PPI网络中定义的基因表达值来平滑基因的表达值
cellchat <- projectData(cellchat, PPI.human)

#计算通信概率并推断cellchat网络,如果用非校正数据，raw.use = T
cellchat <- computeCommunProb(cellchat, raw.use = F) 
cellchat <- filterCommunication(cellchat, min.cells = 10)

#在信号通路级别推断细胞-细胞通信
future::plan("sequential")  # 单线程模式
cellchat <- computeCommunProb(cellchat, raw.use = TRUE)

#cellchat <- computeCommunProbPathway(cellchat)

#提取细胞互作结果
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "1Gene.csv", row.names = F)

#信号通路级别
df.netP <- subsetCommunication(cellchat, slot.name = "netP")
write.csv(df.netP, "2Pathway.csv", row.names = F)

#计算整合的细胞通信网络
cellchat <- aggregateNet(cellchat)

#保存结果
saveRDS(cellchat, file = "3cellchat.rds")

#画图
#总
groupSize <- as.numeric(table(cellchat@idents))
pdf("4NetVisual_overview_all.pdf", width = 8, height = 6)
par(xpd = TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Interaction weights/strength")
dev.off()

#分开
pdf("5NetVisual_overview_split.pdf", width = 6, height = 5)
mat <- cellchat@net$weight
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  par(xpd = TRUE)
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

#按信号通路,以前5个为例
mypathways <- cellchat@netP$pathways
mypathways <- mypathways[1:5]
mypathways

#信号通路
pdf("6NetVisual_pathways_circle.pdf", width = 6, height = 5)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  netVisual_aggregate(cellchat,signaling = pathways.show,layout = "circle")
}
dev.off()

#和弦图
pdf("7NetVisual_pathways_chord.pdf", width = 10, height = 8)
for(pathways.show in mypathways){
  netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord")
}
dev.off()

#热图
pdf("8NetVisual_pathways_heatmap.pdf", width = 10, height = 7)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  p <- netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
  plot(p)
}
dev.off()

#信号通路内的配体-受体
dir.create("9Pathways")
for(pathways.show in mypathways){
  pdf(paste0("9Pathways/", pathways.show, ".pdf"), width = 8, height = 6.5)
  # 配体-受体贡献度展示
  netAnalysis_contribution(cellchat, signaling = pathways.show)
  pairLR <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)$interaction_name
  for(LR.show in pairLR){
    # 网络图展示细胞间的配体-受体互作
    netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")
  }
  for(LR.show in pairLR){
    # 和弦图展示细胞间的配体-受体互作
    netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
  }
  dev.off()
}

levels(cellchat@idents)

#显示所有的细胞间配体-受体互作


#指定细胞间的配体-受体互作
p <- netVisual_bubble(cellchat, sources.use = 1:3, targets.use = 4:5, remove.isolate = FALSE)
ggsave("11CCI_subcell.pdf", p, width = 8, height = 15, limitsize = F)

#指定细胞和信号通路的配体-受体互作
p <- netVisual_bubble(cellchat, sources.use = 1:3, targets.use = 4:5, signaling = c("CCL","TNF"), remove.isolate = FALSE)
ggsave("12CCI_subcell_subpathway.pdf", p, width = 8, height = 6, limitsize = F)

#指定细胞和信号通路的配体-受体互作
pairLR.use <- c("FN1_SDC4")
pairLR.use <- data.frame(interaction_name = pairLR.use)
p <- netVisual_bubble(cellchat, sources.use = 1:3, targets.use = 4:5, pairLR.use =  pairLR.use, remove.isolate = FALSE)
ggsave("13CCI_subcell_subLR.pdf", p, width = 8, height = 6, limitsize = F)

#配体、受体基因表达
p <- plotGeneExpression(cellchat, signaling = "FN1")
ggsave("14GeneExpression_violin_sig.pdf", p, width = 10, height = 9, limitsize = F)
p <- plotGeneExpression(cellchat, signaling = "CCL", enriched.only = FALSE)
ggsave("15GeneExpression_violin_all.pdf", p, width = 10, height = 9, limitsize = F)

#细胞通信网络系统分析
#计算每个细胞组的多个网络中心测量
#随时识别细胞间通信网络中占主导地位的发送者、接收者、调解者和影响者。
cellchat2 <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
pdf("16SignalingRole.pdf", width = 6, height = 4.5)
for(pathways.show in mypathways){
  netAnalysis_signalingRole_network(cellchat2,signaling=pathways.show,
                                    width=8,height=2.5,font.size=10)
}
dev.off()
# 提取这些细胞对之间的所有通信配对
df_subset <- subsetCommunication(cellchat, 
                                 source = source_cells, 
                                 target = target_cells)

# 查看前几行
head(df_subset)

# 可选：保存结果为 CSV 文件
write.csv(df_subset, "Selected_CellPairs_Communication.csv", row.names = FALSE)


# 指定感兴趣的细胞群
cells_of_interest <- c("ProC", "RepC", "Regc", "InFC", "PreInFC")

# 绘制这5类细胞之间的气泡图
p <- netVisual_bubble(cellchat, 
                      sources.use = cells_of_interest, 
                      targets.use = cells_of_interest, 
                      remove.isolate = FALSE)


ggsave("Selected5CellTypes_Communication.pdf", p, width = 8, height = 15, limitsize = FALSE)


