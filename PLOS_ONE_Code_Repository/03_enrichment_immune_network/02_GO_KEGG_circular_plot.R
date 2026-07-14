
#加载
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(ComplexHeatmap)
library(GOplot)
R.utils::setOption("clusterProfiler.download.method","auto")
#其他物种
#https://www.genome.jp/kegg/catalog/org_list.html
#https://www.jianshu.com/p/84e70566a6c6

#工作目录
setwd("F:/3SP/1code/79GOKEGG")

#阈值
pvalueFilter=0.05
qvalueFilter=1
colorSel="qvalue"
if(qvalueFilter>0.05){
  colorSel="pvalue"
}

#读入
rt=read.table("TCGA.diff.Wilcoxon.txt", header=T, sep="\t", check.names=F)     #读取输入文件
rt=read.csv("DEGs_oixGene6.3.csv",header=T, check.names=F)
#提取
id = rt[,c("ID","logFC")]

#转换为id
genes=unique(as.vector(id[,1]))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=as.character(entrezIDs)
id$entrezID = entrezIDs

#去除NA
id = id[!entrezIDs=="NA",]
#可能存在多个entrezIDs
id$entrezID = gsub("c\\(\"(\\d+)\".*", "\\1", id$entrezID)

#GO
kk=enrichGO(gene=id$entrezID, OrgDb=org.Hs.eg.db, pvalueCutoff=1, qvalueCutoff=1, ont="all", readable=T)
GO=as.data.frame(kk)
GO=GO[(GO$pvalue<pvalueFilter & GO$qvalue<qvalueFilter),]

#保存结果
write.table(GO, file="oxiGO.txt", sep="\t", quote=F, row.names = F)

#GO的数目
showNum=10
if(nrow(GO)<30){
  showNum=nrow(GO)
}

#柱状图
pdf(file="oxiGObarplot.pdf", width=10, height=7)
bar=barplot(kk, drop=TRUE, showCategory=showNum, label_format=130, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bar)
dev.off()

#气泡图
pdf(file="GObubble.pdf", width=10, height=7)
bub=dotplot(kk, showCategory=showNum, orderBy="GeneRatio", label_format=130, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bub)
dev.off()

#整理
go=data.frame(Category = GO$ONTOLOGY,ID = GO$ID,Term = GO$Description, Genes = gsub("/", ", ", GO$geneID), adj_pval = GO$pvalue)
genelist <- data.frame(ID = id$ID, logFC = id$logFC)
row.names(genelist)=genelist[,1]
circ <- circle_dat(go, genelist)

#分别提取BP,CC,MF
circ_BP <- circ[circ$category == "BP",]
circ_CC <- circ[circ$category == "CC",]
circ_MF <- circ[circ$category == "MF",]

#画图
pdf(file="oxiGOCircle_BPlog.pdf",width = 15,height = 6)
GOCircle(circ_BP,rad1=2.5,rad2=3.5,label.size=4,nsub=showNum)
dev.off()

#画图
pdf(file="oxiGOCircle_CClog.pdf",width = 15,height = 6)
GOCircle(circ_CC,rad1=2.5,rad2=3.5,label.size=4,nsub=showNum)
dev.off()

#画图
pdf(file="oxiGOCircle_MFlog.pdf",width = 18,height = 6)
GOCircle(circ_MF,rad1=2.5,rad2=3.5,label.size=4,nsub=showNum)
dev.off()

#KEGG
kk <- enrichKEGG(gene=id$entrezID, organism="hsa", pvalueCutoff=1, qvalueCutoff=1)
KEGG=as.data.frame(kk)
KEGG$geneID=as.character(sapply(KEGG$geneID,function(x)paste(id$gene[match(strsplit(x,"/")[[1]],as.character(id$entrezID))],collapse="/")))
KEGG=KEGG[(KEGG$pvalue<pvalueFilter & KEGG$qvalue<qvalueFilter),]

#保存结果
write.table(KEGG, file="oxiKEGG.txt", sep="\t", quote=F, row.names = F)

#显示通路
showNum=30
if(nrow(KEGG)<showNum){
  showNum=nrow(KEGG)
}

#柱状图
pdf(file="oxiKEGGbarplotlog.pdf", width=9, height=7)
barplot(kk, drop=TRUE, showCategory=showNum, label_format=130, color=colorSel)
dev.off()

#气泡图
pdf(file="oxiKEGGbubble.pdf", width = 9, height = 7)
dotplot(kk, showCategory=showNum, orderBy="GeneRatio", label_format=130, color=colorSel)
dev.off()

#整理
kegg=data.frame(Category = "ALL",ID = KEGG$ID,Term = KEGG$Description, Genes = gsub("/", ", ", KEGG$geneID), adj_pval = KEGG$pvalue)
genelist <- data.frame(ID = id$ID, logFC = id$logFC)
row.names(genelist)=genelist[,1]
circ_kegg <- circle_dat(kegg, genelist)

#画图
showNum=10
pdf(file="KEGGCircle.pdf",width = 11,height = 6)
GOCircle(circ_kegg,rad1=2.5,rad2=3.5,label.size=4,nsub=showNum)
dev.off()
