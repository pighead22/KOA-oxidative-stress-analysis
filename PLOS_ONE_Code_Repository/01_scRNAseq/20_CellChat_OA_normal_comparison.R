library(CellChat)
library(patchwork)
library(dplyr)

# 设置默认 assay 和层
DefaultAssay(pbmc) <- "RNA"

# 获取表达矩阵（通常使用 counts）
expr <- GetAssayData(pbmc, assay = "RNA", slot = "counts")

# 提取元数据
meta <- pbmc@meta.data

# 标记正常组和OA组的样本 ID
normal_samples <- c("GSM5203389", "GSM5203390", "GSM5203391")
oa_samples <- c("GSM5203392", "GSM5203393_oa", "GSM5203394_oa", "GSM5203395_oa")

# 创建正常组 CellChat 对象
normal_cells <- rownames(meta)[meta$orig.ident %in% normal_samples]
expr_normal <- expr[, normal_cells]
meta_normal <- meta[normal_cells, ]

cellchat_normal <- createCellChat(object = expr_normal, meta = meta_normal, group.by = "celltype.1")
cellchat_normal <- addMeta(cellchat_normal, meta = meta_normal)
cellchat_normal <- setIdent(cellchat_normal, ident.use = "celltype.1")
cellchat_normal@project.name <- "Normal_CellChat"
cellchat_normal@options$project.name <- "Normal_CellChat"
# 创建OA组 CellChat对象
oa_cells <- rownames(meta)[meta$orig.ident %in% oa_samples]
expr_oa <- expr[, oa_cells]
meta_oa <- meta[oa_cells, ]

cellchat_oa <- createCellChat(object = expr_oa, meta = meta_oa, group.by = "celltype.1")
cellchat_oa <- addMeta(cellchat_oa, meta = meta_oa)
cellchat_oa <- setIdent(cellchat_oa, ident.use = "celltype.1")

cellchat_oa@options$project.name <- "OA_CellChat"

#可以选择数据库子集用于分析
CellChatDB <- CellChatDB.human
cellchat_oa@DB
#CellChatDB <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat_oa@DB <- CellChatDB

#提取细胞通讯信号基因
cellchat_oa <- subsetData(cellchat_oa)

#多线程
future::plan("multisession", workers = 6)

#识别过表达的配体、受体基因
cellchat_oa <- identifyOverExpressedGenes(cellchat_oa)

#识别过表达的配体-受体对
options(future.globals.maxSize = 4 * 1024^3)  # 4GB（你也可以改为 2GB 等）

cellchat_oa <- identifyOverExpressedInteractions(cellchat_oa)

#数据校正（可选）
#根据高度可信的实验验证的PPI网络中定义的基因表达值来平滑基因的表达值
cellchat_oa <- projectData(cellchat_oa, PPI.human)

#计算通信概率并推断cellchat网络,如果用非校正数据，raw.use = T
cellchat_oa <- computeCommunProb(cellchat_oa, raw.use = F) 
cellchat_oa <- filterCommunication(cellchat_oa, min.cells = 10)

#在信号通路级别推断细胞-细胞通信
future::plan("sequential")  # 单线程模式
cellchat_oa <- computeCommunProb(cellchat_oa, raw.use = TRUE)

cellchat_oa <- computeCommunProbPathway(cellchat_oa)

#提取细胞互作结果
df.net <- subsetCommunication(cellchat_oa)
write.csv(df.net, "cellcha_oa_Gene.csv", row.names = F)

#信号通路级别
df.netP <- subsetCommunication(cellchat_oa, slot.name = "netP")
write.csv(df.netP, "2cellchat_oaPathway.csv", row.names = F)

#计算整合的细胞通信网络
cellchat_oa <- aggregateNet(cellchat_oa)

#保存结果
saveRDS(cellchat_oa, file = "3cellchat_oa.rds")

#画图
#总
groupSize <- as.numeric(table(cellchat_oa@idents))
pdf("4_oaNetVisual_overview_all.pdf", width = 8, height = 6)
par(xpd = TRUE)
netVisual_circle(cellchat_oa@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat_oa@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Interaction weights/strength")
dev.off()

#分开
pdf("5_oaNetVisual_overview_split.pdf", width = 6, height = 5)
mat <- cellchat_oa@net$weight
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  par(xpd = TRUE)
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

#按信号通路,以前5个为例
mypathways <- cellchat_oa@netP$pathways
mypathways <- mypathways[1:5]
mypathways

#信号通路
pdf("6_oaNetVisual_pathways_circle.pdf", width = 6, height = 5)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  netVisual_aggregate(cellchat_oa,signaling = pathways.show,layout = "circle")
}
dev.off()

#和弦图
pdf("7_oaNetVisual_pathways_chord.pdf", width = 10, height = 8)
for(pathways.show in mypathways){
  netVisual_aggregate(cellchat_oa, signaling = pathways.show, layout = "chord")
}
dev.off()

#热图
pdf("8_oaNetVisual_pathways_heatmap.pdf", width = 10, height = 7)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  p <- netVisual_heatmap(cellchat_oa, signaling = pathways.show, color.heatmap = "Reds")
  plot(p)
}
dev.off()

#信号通路内的配体-受体
dir.create("9_oaPathways")
for(pathways.show in mypathways){
  pdf(paste0("9Pathways/", pathways.show, ".pdf"), width = 8, height = 6.5)
  # 配体-受体贡献度展示
  netAnalysis_contribution(cellchat_oa, signaling = pathways.show)
  pairLR <- extractEnrichedLR(cellchat_oa, signaling = pathways.show, geneLR.return = FALSE)$interaction_name
  for(LR.show in pairLR){
    # 网络图展示细胞间的配体-受体互作
    netVisual_individual(cellchat_oa, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")
  }
  for(LR.show in pairLR){
    # 和弦图展示细胞间的配体-受体互作
    netVisual_individual(cellchat_oa, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
  }
  dev.off()
}

levels(cellchat_oa@idents)

#显示所有的细胞间配体-受体互作


#指定细胞间的配体-受体互作
p <- netVisual_bubble(cellchat_oa, sources.use = 1:3, targets.use = 4:5, remove.isolate = FALSE)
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
cellchat2 <- netAnalysis_computeCentrality(cellchat_oa, slot.name = "netP")
pdf("16_oaSignalingRole.pdf", width = 6, height = 4.5)
for(pathways.show in mypathways){
  netAnalysis_signalingRole_network(cellchat2,signaling=pathways.show,
                                    width=8,height=2.5,font.size=10)
}
dev.off()
# 提取这些细胞对之间的所有通信配对
df_subset <- subsetCommunication(cellchat_oa, 
                                 source = source_cells, 
                                 target = target_cells)

# 查看前几行
head(df_subset)

# 可选：保存结果为 CSV 文件
write.csv(df_subset, "Selected_CellPairs_Communication.csv", row.names = FALSE)


# 指定感兴趣的细胞群
cells_of_interest <- c("ProC", "RepC", "Regc", "InFC","EC","FC", "HTC","PreInFC","HomeC")

# 绘制这5类细胞之间的气泡图
p <- netVisual_bubble(cellchat_oa,
                      sources.use = cells_of_interest, 
                      targets.use = cells_of_interest, 
                      remove.isolate = FALSE)


ggsave("OA5CellTypes_Communication.pdf", p, width = 10, height = 15, limitsize = FALSE)






#添加参考数据库
#可以选择数据库子集用于分析
cellchat_normal@DB
#CellChatDB <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat_normal@DB <- CellChatDB

#提取细胞通讯信号基因
cellchat_normal <- subsetData(cellchat_normal)

#多线程
future::plan("multisession", workers = 6)

#识别过表达的配体、受体基因
cellchat_normal <- identifyOverExpressedGenes(cellchat_normal)

#识别过表达的配体-受体对
options(future.globals.maxSize = 4 * 1024^3)  # 4GB（你也可以改为 2GB 等）

cellchat_normal <- identifyOverExpressedInteractions(cellchat_normal)

#数据校正（可选）
#根据高度可信的实验验证的PPI网络中定义的基因表达值来平滑基因的表达值
cellchat_normal <- projectData(cellchat_normal, PPI.human)

#计算通信概率并推断cellchat网络,如果用非校正数据，raw.use = T
cellchat_normal <- computeCommunProb(cellchat_normal, raw.use = F) 
cellchat_normal <- filterCommunication(cellchat_normal, min.cells = 10)

#在信号通路级别推断细胞-细胞通信
future::plan("sequential")  # 单线程模式
# 删除未使用的因子水平
cellchat_normal@idents <- droplevels(cellchat_normal@idents)
cellchat_normal <- computeCommunProb(cellchat_normal, raw.use = TRUE)

cellchat_normal <- computeCommunProbPathway(cellchat_normal)

#提取细胞互作结果
df.net <- subsetCommunication(cellchat_normal)
write.csv(df.net, "1_normalGene.csv", row.names = F)

#信号通路级别
df.netP <- subsetCommunication(cellchat_normal, slot.name = "netP")
write.csv(df.netP, "2_normalPathway.csv", row.names = F)

#计算整合的细胞通信网络
cellchat_normal <- aggregateNet(cellchat_normal)

#保存结果
saveRDS(cellchat_normal, file = "3_normalcellchat.rds")

#画图
#总
groupSize <- as.numeric(table(cellchat_normal@idents))
pdf("4_normalNetVisual_overview_all.pdf", width = 8, height = 6)
par(xpd = TRUE)
netVisual_circle(cellchat_normal@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat_normal@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Interaction weights/strength")
dev.off()

#分开
pdf("5_normalNetVisual_overview_split.pdf", width = 6, height = 5)
mat <- cellchat_normal@net$weight
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  par(xpd = TRUE)
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

#按信号通路,以前5个为例
mypathways <- cellchat_normal@netP$pathways
mypathways <- mypathways[1:5]
mypathways

#信号通路
pdf("6_normalNetVisual_pathways_circle.pdf", width = 6, height = 5)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  netVisual_aggregate(cellchat_normal,signaling = pathways.show,layout = "circle")
}
dev.off()

#和弦图
pdf("7_normalNetVisual_pathways_chord.pdf", width = 10, height = 8)
for(pathways.show in mypathways){
  netVisual_aggregate(cellchat_normal, signaling = pathways.show, layout = "chord")
}
dev.off()

#热图
pdf("8_normalNetVisual_pathways_heatmap.pdf", width = 10, height = 7)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  p <- netVisual_heatmap(cellchat_normal, signaling = pathways.show, color.heatmap = "Reds")
  plot(p)
}
dev.off()

#信号通路内的配体-受体
dir.create("9Pathways_normal")
for(pathways.show in mypathways){
  pdf(paste0("9Pathways_normal/", pathways.show, ".pdf"), width = 8, height = 6.5)
  # 配体-受体贡献度展示
  netAnalysis_contribution(cellchat_normal, signaling = pathways.show)
  pairLR <- extractEnrichedLR(cellchat_normal, signaling = pathways.show, geneLR.return = FALSE)$interaction_name
  for(LR.show in pairLR){
    # 网络图展示细胞间的配体-受体互作
    netVisual_individual(cellchat_normal, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")
  }
  for(LR.show in pairLR){
    # 和弦图展示细胞间的配体-受体互作
    netVisual_individual(cellchat_normal, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
  }
  dev.off()
}

levels(cellchat_normal@idents)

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
cellchat2 <- netAnalysis_computeCentrality(cellchat_normal, slot.name = "netP")
pdf("normal6SignalingRole.pdf", width = 6, height = 4.5)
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
cells_of_interest <- c("ProC", "RepC", "Regc","EC","FC", "HTC","HomeC")

# 绘制这5类细胞之间的气泡图
p <- netVisual_bubble(cellchat_normal, 
                      sources.use = cells_of_interest, 
                      targets.use = cells_of_interest, 
                      remove.isolate = FALSE)


ggsave("_normal5CellTypes_Communication.pdf", p, width = 10, height = 15, limitsize = FALSE)





