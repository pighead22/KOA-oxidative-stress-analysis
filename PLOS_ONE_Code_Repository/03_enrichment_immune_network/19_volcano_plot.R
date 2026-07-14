
#安装包
#install.packages("devtools")
devtools::install_github("BioSenior/ggVolcano")

#加载
library(ggVolcano)

#读入
data1=read.table("all.gene.txt", header=T, sep="\t", check.names=F)
data1 <- read.csv("DEG_all.csv", header = TRUE, check.names = FALSE)
colnames(data1)

#标注差异基因
data2 <- add_regulate(data1, log2FC_name = "logFC",log2FC = 0.5,
                     fdr_name = "adj.P.Val", fdr = 0.05)

#列名
colnames(data2)
ID = "id"
Xname = "Log2 FC"
Yname = "-Log10 adj.P.Val"

#标注基因
genes = c("KANK3","LIMS2","SPRR1B","SFXN1")
genes

#画图
pdf(file="vol1.pdf", width=6, height=6)
ggvolcano(data2, x = "log2FoldChange", y = "padj",y_lab = Yname, x_lab = Xname,
          label = ID, custom_label = genes, output = FALSE)
dev.off()

#换颜色
pdf(file="vol2.pdf", width=6, height=6)
ggvolcano(data2, x = "log2FoldChange", y = "padj",y_lab = Yname, x_lab = Xname,
                fills = c("#0000FF", "#b4b4d8", "#e94234"),
                colors = c("#0000FF", "#b4b4d8", "#e94234"),
                label = ID, custom_label = F, output = FALSE)
dev.off()

#渐变色
pdf(file="vol3.pdf", width=5, height=5)
gradual_volcano(data2, x = "log2FoldChange", y = "padj",y_lab = Yname, x_lab = Xname,
                label = ID, custom_label = F, output = FALSE)
dev.off()
