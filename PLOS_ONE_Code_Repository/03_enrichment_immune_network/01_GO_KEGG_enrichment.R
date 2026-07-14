
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("ggtree")

#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("clusterProfiler")

#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("org.Hs.eg.db")

#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("enrichplot")

#install.packages("ggplot2")
#install.packages("stringi")
#install.packages("GOplot")
#library(R.utils)

#加载包
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(stringi)	
library(GOplot)
R.utils::setOption("clusterProfiler.download.method",'auto')
setwd("/Users/a123123/Downloads/first_pot")
#读入
input_diff =read.table("uniCox.txt",sep="\t",header=T,check.names=F) 
input_gene <- input_diff[,1]
#去除重复基因
input_gene=unique(as.vector(input_gene))
input_gene=read.csv("DEG_filtered_logFC1.csv")
gene_symbols <- na.omit(as.character(input_gene$ID))
entrezIDs <- mapIds(org.Hs.eg.db,
                    keys = gene_symbols,
                    column = "ENTREZID",
                    keytype = "SYMBOL",
                    multiVals = "first")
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
write.table(GO, file="GO.txt", sep="\t", quote=F, row.names = F)

#显示的数目
showNum=10

#柱状图
pdf(file="GObarplot.pdf", width=10, height=7)
bar=barplot(kk, drop=TRUE, showCategory=showNum, label_format=130, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bar)
dev.off()

#气泡图
pdf(file="GObubble.pdf", width=10, height=7)
bub=dotplot(kk, showCategory=showNum, orderBy="GeneRatio", label_format=130, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bub)
dev.off()

barplot(kk)  #富集柱形图
dotplot(kk)  #富集气泡图
cnetplot(kk) #网络图展示富集功能和基因的包含关系
emapplot(kk) #网络图展示各富集功能之间共有基因关系
heatplot(kk) #热图展示富集功能和基因的包含关系

#筛选条件
pvalueFilter=0.05
qvalueFilter=1       

if(qvalueFilter>0.05){colorSel="pvalue"}else{colorSel="qvalue"}

#KEGG
kk <- enrichKEGG(gene=gene, organism="hsa", pvalueCutoff=1, qvalueCutoff=1)
KEGG=as.data.frame(kk)
gene_map <- data.frame
KEGG$geneSymbol <- sapply(KEGG$geneID, function(x) {
  ids <- unlist(strsplit(x, "/"))
  matched <- gene_map$SYMBOL[match(ids, gene_map$ENTREZID)]
  paste(matched, collapse = "/")
})
#KEGG$geneID=as.character(sapply(KEGG$geneID,function(x)paste(input_gene[match(strsplit(x,"/")[[1]],as.character(entrezIDs))],collapse="/")))
KEGG=KEGG[(KEGG$pvalue<pvalueFilter & KEGG$qvalue<qvalueFilter),]

#保存
write.table(KEGG, file="KEGG.txt", sep="\t", quote=F, row.names = F)

#定义显示通路的数目
showNum=20

#柱状图
pdf(file="KEGGbarplot.pdf", width=9, height=7)
barplot(kk, drop=TRUE, showCategory=showNum, label_format=130, color=colorSel)
dev.off()

#气泡图
pdf(file="KEGGbubble.pdf", width = 9, height = 7)
dotplot(kk, showCategory=showNum, orderBy="GeneRatio", label_format=130, color=colorSel)
dev.off()
