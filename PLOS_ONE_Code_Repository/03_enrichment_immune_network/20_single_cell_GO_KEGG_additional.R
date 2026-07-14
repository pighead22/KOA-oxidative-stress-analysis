
#加载
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(ROGUE)
library(clustree)
library(harmony)
library(SingleR)
library(dplyr)
library(monocle)
library(tidyverse)
library(CellChat)
library(SCopeLoomR)
library(SCENIC)
library(AUCell)
library(foreach)
library(KernSmooth)
library(plotly)
library(BiocParallel)
library(grid)
library(ComplexHeatmap)
library(pheatmap)
library(ggheatmap)
library(reshape2)
library(SummarizedExperiment)
library(ggpubr)
library(ggrepel)
library(SeuratWrappers)
library(SeuratData)
library(copykat)
library(limma)
library(GSEABase)
library(GSVA)
library(readxl)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(stringi)	
library(GOplot)
R.utils::setOption("clusterProfiler.download.method",'auto')

#目录
setwd("/Users/a123123/Downloads/singlefinal")

#读入
markers <- read_csv("/Users/a123123/Downloads/singlecell/markers.celltype.RNA.csv")

#/是目录的操作符
markers$cluster = gsub("Basal/intermediate","Basal.intermediate",markers$cluster)

#筛选
markers <- subset(markers, p_val < 0.01 & avg_log2FC>1)

#依照cluster，依次提取每个cluster的基因进行GO,KEGG
for (cluster2 in unique(markers$cluster)) {
  
  #获取每个cluster的基因名
  input_gene = as.vector(subset(markers,cluster == cluster2)[,1])[[1]]
  
  #将gene symbol转换为基因id
  #org.Hs.eg为人的物种
  #https://www.jianshu.com/p/84e70566a6c6
  entrezIDs=mget(input_gene, org.Hs.egSYMBOL2EG, ifnotfound=NA)
  entrezIDs=as.character(entrezIDs)
  #去除基因id为NA的基因
  gene=entrezIDs[entrezIDs!="NA"]
  #去除多个ID
  gene=gsub("c\\(\"(\\d+)\".*", "\\1", gene)
  
  #筛选条件
  pvalueFilter=0.05
  qvalueFilter=1       
  
  if(qvalueFilter>0.05){colorSel="pvalue"}else{colorSel="qvalue"}
  
  #GO
  kk=enrichGO(gene=gene, OrgDb=org.Hs.eg.db, pvalueCutoff=1, qvalueCutoff=1, ont="all", readable=T)
  GO=as.data.frame(kk)
  GO=GO[(GO$pvalue<pvalueFilter & GO$qvalue<qvalueFilter),]
  
  #保存
  write.table(GO, file=paste0(cluster2,".GO.txt"), sep="\t", quote=F, row.names = F)
  
  #显示的数目
  showNum=10
  
  #柱状图
  pdf(file=paste0(cluster2,".GObarplot.pdf"), width=10, height=7)
  bar=barplot(kk, drop=TRUE, showCategory=showNum, label_format=130, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
  print(bar)
  dev.off()
  
  #气泡图
  pdf(file=paste0(cluster2,".GObubble.pdf"), width=10, height=7)
  bub=dotplot(kk, showCategory=showNum, orderBy="GeneRatio", label_format=130, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
  print(bub)
  dev.off()
  
  #KEGG
  kk <- enrichKEGG(gene=gene, organism="hsa", pvalueCutoff=1, qvalueCutoff=1)
  KEGG=as.data.frame(kk)
  KEGG$geneID=as.character(sapply(KEGG$geneID,function(x)paste(input_gene[match(strsplit(x,"/")[[1]],as.character(entrezIDs))],collapse="/")))
  KEGG=KEGG[(KEGG$pvalue<pvalueFilter & KEGG$qvalue<qvalueFilter),]
  
  #保存
  write.table(KEGG, file=paste0(cluster2,".KEGG.txt"), sep="\t", quote=F, row.names = F)
  
  #定义显示通路的数目
  showNum=20
  
  #柱状图
  pdf(file=paste0(cluster2,".KEGGbarplot.pdf"), width=9, height=7)
  bub = barplot(kk, drop=TRUE, showCategory=showNum, label_format=130, color=colorSel)
  print(bub)
  dev.off()
  
  #气泡图
  pdf(file=paste0(cluster2,".KEGGbubble.pdf"), width = 9, height = 7)
  bub = dotplot(kk, showCategory=showNum, orderBy="GeneRatio", label_format=130, color=colorSel)
  print(bub)
  dev.off()
  
}

