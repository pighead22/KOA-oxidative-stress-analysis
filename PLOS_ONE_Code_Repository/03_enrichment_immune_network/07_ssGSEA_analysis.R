
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("GSVA")
BiocManager::install("GSEABase")

#install.packages("ggpubr")
#install.packages("reshape2")

#加载
library(limma)
library(GSVA)
library(GSEABase)
library(ggpubr)
library(reshape2)

#目录
setwd("F:/3SP/26ssGSEA")

#读取矩阵文件
data=read.table("TCGA_LUSC_TPM.txt", header=T, sep="\t", check.names=F,row.names = 1)
#转化为matrix
dimnames=list(rownames(data), colnames(data))
mat=matrix(as.numeric(as.matrix(data)), nrow=nrow(data), dimnames=dimnames)

#读取数据集文件
geneSet=getGmt("immune.gmt", geneIdType=SymbolIdentifier())

#ssgsea分析
ssgseaScore=gsva(mat, geneSet, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

#若出现以下报错，这是由于GSVA包更新到新版本1.52所导致
#Calling gsva(expr=., gset.idx.list=., method=., ...) is defunct; use a method-specific parameter object (see '?gsva').
#使用以下命令代替上述命令
#不管是从github还是bioconductor都已无法下载安装旧版本，要使用旧版本，只能从有旧版本GSVA包的R中复制

#分析
#gsvapar <- gsvaParam(mat, geneSet,kcdf='Gaussian',absRanking=TRUE)
#ssgseaScore <- gsva(gsvapar)

#定义ssGSEA score矫正函数
normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}
#对ssGSEA score进行矫正
rt=normalize(ssgseaScore)
ssgseaOut=rbind(id=colnames(rt), rt)
write.table(ssgseaOut, file="immScore.txt", sep="\t", quote=F, col.names=F)

#去除正常样品
group=sapply(strsplit(colnames(rt),"\\-"), "[", 4)
group=sapply(strsplit(group,""), "[", 1)
group=gsub("2", "1", group)
rt=t(rt[,group==0])
rownames(rt)=gsub("(.*?)\\-(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1\\-\\2\\-\\3", rownames(rt))

#读入
risk=read.table("risk.txt",header=T,sep="\t",row.names=1,check.names=F)

#合并
sameSample=intersect(row.names(rt),row.names(risk))
rt=rt[sameSample,,drop=F]
risk=risk[sameSample,"risk",drop=F]
rt1=cbind(rt, risk)

#画图
rt=melt(rt1,id.vars=c("risk"))
colnames(rt)=c("Risk","Type","Score")
rt$Risk=factor(rt$Risk, levels=c("low","high"))
p=ggboxplot(rt, x="Type", y="Score", color = "Risk",
            ylab="Score",add = "none",xlab="",palette = c("Orange2","DarkOrchid") )
p=p+rotate_x_text(50)
p=p+stat_compare_means(aes(group=Risk),symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), 
                                                        symbols = c("***", "**", "*", "")),label = "p.signif")
pdf(file="imm.pdf", width=8, height=5)
print(p)
dev.off()
