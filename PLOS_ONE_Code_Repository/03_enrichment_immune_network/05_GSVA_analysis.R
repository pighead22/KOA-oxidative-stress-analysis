library(limma)
library(GSEABase)
library(GSVA)
library(pheatmap)
library(reshape2)
library(ggpubr)

#设置工作目
setwd("/Users/a123123/Downloads/first_pot")
data <- read.csv("GSE57218data.csv", header = TRUE, check.names = FALSE, row.names = 1)
data_mat <- as.matrix(data)  # 转为数值矩阵
#读取输入文件
#data=read.table("TCGA_LUSC_TPM.txt", header=T, sep="\t", check.names=F,row.names = 1)
#转化为matrix
dimnames=list(rownames(data), colnames(data))
data=matrix(as.numeric(as.matrix(data)), nrow=nrow(data), dimnames=dimnames)

#读入基因集
geneSets=getGmt("/Users/a123123/Downloads/c2.cp.reactome.v2024.1.Hs.symbols.gmt.txt", geneIdType=SymbolIdentifier())

#分析 method=c("gsva", "ssgsea", "zscore", "plage") kcdf=c("Gaussian", "Poisson", "none")
#gsvaResult=gsva(data, geneSets, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

#若出现以下报错，这是由于GSVA包更新到新版本1.52所导致
#Calling gsva(expr=., gset.idx.list=., method=., ...) is defunct; use a method-specific parameter object (see '?gsva').
#使用以下命令代替上述命令
#不管是从github还是bioconductor都已无法下载安装旧版本，要使用旧版本，只能从有旧版本GSVA包的R中复制

#分析
gsvapar <- gsvaParam(data, geneSets,kcdf='Gaussian',absRanking=TRUE)
gsvaResult <- gsva(gsvapar)

#对打分进行标准化
normalize=function(x){return((x-min(x))/(max(x)-min(x)))}
gsvaResult=normalize(gsvaResult)

#导出
gsvaOut=rbind(id=colnames(gsvaResult), gsvaResult)
write.table(gsvaOut, file="ssgseaOut.txt", sep="\t", quote=F, col.names=F)

sample_names <- colnames(gsvaResult)
# 输入正常样本名（图2）
normal_samples <- c("GSM1380887", "GSM1380888", "GSM1380917", 
                    "GSM1380956", "GSM1380957", "GSM1380958", "GSM1380959")

# 构建分组变量
Type <- ifelse(sample_names %in% normal_samples, "Normal", "OA")
Type <- factor(Type, levels = c("Normal", "OA"))
sigGene <- c()
for(i in rownames(gsvaResult)){  # 遍历每个通路
  test <- wilcox.test(as.numeric(gsvaResult[i, ]) ~ Type)  # 注意用 Type 向量
  pvalue <- test$p.value
  if(pvalue < 0.05){
    sigGene <- c(sigGene, i)
  }
}
#如报错实行下一代码
sigGene <- c()
for(i in rownames(gsvaResult)){  # 遍历每个通路
  test <- wilcox.test(as.numeric(gsvaResult[i, ]) ~ Type)
  pvalue <- test$p.value
  if(!is.na(pvalue) && pvalue < 0.05){
    sigGene <- c(sigGene, i)
  }
}



library(pheatmap)
annotation_col <- data.frame(Group = Type)
rownames(annotation_col) <- colnames(gsvaResult)

hmExp <- gsvaResult[sigGene, ]
pdf("heatmap C2.pdf", width = 8, height = 6)
pheatmap(hmExp,
         annotation_col = annotation_col,
         color = colorRampPalette(c(rep("blue",5), "white", rep("red",5)))(50),
         cluster_cols = FALSE,
         show_colnames = FALSE,
         scale = "row",
         fontsize = 8,
         fontsize_row = 5,
         fontsize_col = 8)
dev.off()
 








