
#安装
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
depens<-c('tibble', 'survival', 'survminer', 'limma', "DESeq2","devtools", 'limSolve', 'GSVA', 'e1071', 'preprocessCore', 
          "devtools", "tidyHeatmap", "caret", "glmnet", "ppcor",  "timeROC", "pracma", "factoextra", 
           "FactoMineR", "WGCNA", "patchwork", 'ggplot2', "biomaRt", 'ggpubr', 'ComplexHeatmap')
 for(i in 1:length(depens)){
   depen<-depens[i]
   if (!requireNamespace(depen, quietly = TRUE))  BiocManager::install(depen,update = FALSE)
 }
 
 
if (!requireNamespace("IOBR", quietly = TRUE))
 devtools::install_github("IOBR/IOBR")

#加载
library(IOBR)

#工作目录
setwd("F:/3SP/1code/68IOBR")

#读入
data<- read.csv("GSE57218data.csv", row.names = 1)
expr=data
#取log2
data = log2(data +1)

#去除低表达的基因
data=data[rowMeans(data)>0.5,]

#肿瘤微环境分析
# method:'mcpcounter', 'epic', 'xcell', 'cibersort', 'ips', 'quantiseq', 'estimate','timer'
im_mcpcounter <- deconvo_tme(eset = data,method = "mcpcounter")
im_epic <- deconvo_tme(eset = data,method = "epic",arrays = F)
im_xcell <- deconvo_tme(eset = data,method = "xcell",arrays = F)
im_cibersort <- deconvo_tme(eset = data,method = "cibersort",arrays = F,perm = 1000)
im_ips <- deconvo_tme(eset = data,method = "ips",plot = F)
im_quantiseq <- deconvo_tme(eset = data,method = "quantiseq",scale_mrna = T)
im_estimate <- deconvo_tme(eset = data,method = "estimate")
im_timer <- deconvo_tme(eset = data,method = "timer",group_list = rep("coad",dim(data)[2]))

#免疫基因集
im_genesets = signature_collection

#GSVA包
#若出现以下报错，这是由于GSVA包更新到新版本1.52所导致
#Calling gsva(expr=., gset.idx.list=., method=., ...) is defunct; use a method-specific parameter object (see '?gsva').
#不管是从github还是bioconductor都已无法下载安装旧版本，要使用旧版本，只能从有旧版本GSVA包的R中复制
#在文件夹中提供了GSVA.1.48的压缩包，解压
#首先按照正常方法下载安装好最新版的GSVA包，然后在，D:\R-4.3.3\library中（这是我的R安装路径，应找到自己的），找到GSVA包，最后进行替换

im_ssgsea <- calculate_sig_score(eset=data,signature=signature_collection,method= "ssgsea")

#合并
tme_combine <- im_mcpcounter %>% 
  inner_join(im_epic, by="ID") %>% 
  inner_join(im_xcell, by="ID") %>% 
  inner_join(im_cibersort, by="ID") %>% 
  inner_join(im_ips, by= "ID") %>% 
  inner_join(im_quantiseq, by="ID") %>% 
  inner_join(im_estimate, by= "ID") %>% 
  inner_join(im_timer, by= "ID") %>% 
  inner_join(im_ssgsea, by = "ID")

#保存，加载
saveRDS(tme_combine,"tme_combine_new.rds")
# tme_combine = readRDS('tme_combine.rds')

#设置分组信息
#正常和肿瘤数目,第14,15字符,01-09是癌症，10-19是正常，20-29是癌旁
#group=sapply(strsplit(colnames(data),"\\-"), "[", 4)
#group=sapply(strsplit(group,""), "[", 1)
#转化为normal tumor
#group=gsub("2", "1", group)
#group=gsub("1", "Normal", group)
#group=gsub("0", "Tumor", group)
#Type = cbind(tme_combine[,1],group)

# 前33列是OA，后7列是Normal（你样本一共40列）
group <- c(rep("OA", 33), rep("Normal", 7))

# 构建Type矩阵用于 MCP-counter 兼容格式
Type <- data.frame(Sample = colnames(data), group = group)
rownames(Type) <- Type$Sample

# 假设你已经运行 MCP-counter 得到了 tme_combine 对象


# 查看类型标签（如免疫 signature 的大类）
names(signature_group)[1]  # 查看原始命名
names(signature_group)[1] <- "Tumor_Signature"  # 修改为你想要的名字


#查看这些基因集属于什么类型，可修改名字
signature_group = sig_group
names(signature_group)[1]
names(signature_group)[1] = "OA_Signature"
names(signature_group)[1]
# 构建 Type 分组信息（修复添加 ID 列）
Type <- data.frame(ID = colnames(data), group = c(rep("OA", 33), rep("Normal", 7)))
#画图
iobr_cor_plot(pdata_group = Type,id1 = "ID",
              feature_data = tme_combine,id2 = "ID",
              group = "group",is_target_continuous  = F,
              category = "signature",character_limit=60,
              #signature_group = sig_group[c(1:10)],
              palette_box = "jco",ProjectID = "TCGA")

#引用
citation123=signature_collection_citation
citation("IOBR")
citation("IOBR")
