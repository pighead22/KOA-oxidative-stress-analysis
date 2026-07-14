
#安装
# install.packages("devtools")
 devtools::install_github("Hy4m/linkET", force = TRUE)

#加载
library(limma)
library(pheatmap)
library(reshape2)
library(ggpubr)
library(linkET)

#设置工作目录
 setwd("/Users/a123123/Downloads/GSE57218")

#读入表达矩阵
data=read.table("TCGA_LUSC_TPM.txt", header=T, sep="\t", check.names=F,row.names = 1)

#正常和肿瘤数目,第14,15字符,01-09是癌症，10-19是正常，20-29是癌旁
group=sapply(strsplit(colnames(data),"\\-"), "[", 4)
group=sapply(strsplit(group,""), "[", 1)
#仅保留肿瘤样本
data = data[,group == 0]
data =expr_tnf
data <- read.csv("expr_tnf_oa.csv", row.names = 1)
#样本名仅保留前12字符
colnames(data)=substr(colnames(data),1,12)

#读入
#risk=read.table("risk.txt",header=T,sep="\t",row.names=1,check.names=F)
risk<- read.csv("merged_mat_oa.csv", row.names = 1)
risk=merged_mat
#取交集样本
sameSample=intersect(colnames(data),rownames(risk))
data=data[,sameSample,drop=F]
risk=risk[sameSample,,drop=F]

#提取感兴趣的基因或通路得分或其他
colnames(risk)
risk = risk[,c("PLAU","KIF1A","MYEOV","CYP24A1","FAM83A","riskScore")]
data = data[c(1:20),]

#计算相关性
RSCor <- NULL
RSCor2 <- NULL
for (l in colnames(risk)) {
  for (i in rownames(data)) {
    cr <- cor.test(as.numeric(data[i,]),
                   as.numeric(risk[,l]),
                   method = "spearman") # "pearson", "kendall", "spearman"
    RSCor <- rbind.data.frame(RSCor,
                                         data.frame(gene = l,
                                                    path = i,
                                                    r = cr$estimate,
                                                    p = cr$p.value,
                                                    stringsAsFactors = F),
                                         stringsAsFactors = F)
  }
  RSCor2 = rbind(RSCor2,RSCor)
  RSCor <- NULL
}

#处理na
RSCor2$p[is.na(RSCor2$p)] = 1
RSCor2$r[is.na(RSCor2$r)] = 0

#分组
RSCor2$rd = ifelse(RSCor2$r<0,"<0",">0")

RSCor2$pd = ifelse(RSCor2$p>0.05,">0.05",
                   ifelse(RSCor2$p>0.01,
                          ">0.01",
                          ifelse(RSCor2$p>0.001,
                                 ">0.001",
                                 "<0.001")))

#画图
data = t(data)
pdf(file="tnf_oa.Butterfly.pdf", width=12, height=8)
qcorrplot(correlate(data), type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(aes(colour = rd, size = pd),
              data = RSCor2, 
              curvature = nice_curvature()) +
  #颜色,名称
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(11, "RdBu")) +
  scale_size_manual(values = c(1.5,1,0.5,0.1)) +
  scale_colour_manual(values = c("#0073C2","#E71D36","#EFC000","#2EC4B6")) +
  guides(size = guide_legend(title = "spearman's p",
                             override.aes = list(colour = "grey35"), 
                             order = 2),
         colour = guide_legend(title = "spearman's r", 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "spearman's r", order = 3))
dev.off()



data1 <- read.csv("expr_ck_oa.csv", row.names = 1)
risk<- read.csv("merged_mat_oa.csv", row.names = 1)
#计算相关性
RSCor <- NULL
RSCor2 <- NULL
for (l in colnames(risk)) {
  for (i in rownames(data1)) {
    cr <- cor.test(as.numeric(data1[i,]),
                   as.numeric(risk[,l]),
                   method = "spearman") # "pearson", "kendall", "spearman"
    RSCor <- rbind.data.frame(RSCor,
                              data.frame(gene = l,
                                         path = i,
                                         r = cr$estimate,
                                         p = cr$p.value,
                                         stringsAsFactors = F),
                              stringsAsFactors = F)
  }
  RSCor2 = rbind(RSCor2,RSCor)
  RSCor <- NULL
}

#处理na
RSCor2$p[is.na(RSCor2$p)] = 1
RSCor2$r[is.na(RSCor2$r)] = 0

#分组
RSCor2$rd = ifelse(RSCor2$r<0,"<0",">0")

RSCor2$pd = ifelse(RSCor2$p>0.05,">0.05",
                   ifelse(RSCor2$p>0.01,
                          ">0.01",
                          ifelse(RSCor2$p>0.001,
                                 ">0.001",
                                 "<0.001")))

#画图
data1= t(data1)
pdf(file="Cor趋化因子OA.Butterfly.pdf", width=12, height=8)
qcorrplot(correlate(data1), type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(aes(colour = rd, size = pd),
              data = RSCor2, 
              curvature = nice_curvature()) +
  #颜色,名称
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(11, "RdBu")) +
  scale_size_manual(values = c(1.5,1,0.5,0.1)) +
  scale_colour_manual(values = c("#0073C2","#E71D36","#EFC000","#2EC4B6")) +
  guides(size = guide_legend(title = "spearman's p",
                             override.aes = list(colour = "grey35"), 
                             order = 2),
         colour = guide_legend(title = "spearman's r", 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "spearman's r", order = 3))
dev.off()
