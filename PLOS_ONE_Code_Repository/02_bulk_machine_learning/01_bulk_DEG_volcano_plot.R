# 加载所需的R包
library(limma)
library(readxl)
library(ggplot2)
library(edgeR)
setwd("/Users/a123123/Downloads/GSE57218")
# 读取基因表达数据和样本分组信息
#expression_data <- read.csv("gsedata_corrected.csv", row.names = 1)#第一列（基因名）为表达数据的行名

#group_info <- read_excel("group.xlsx")  # 假设分组信息在第二个工作表

# 如果数据是 CSV 格式，可以用 read.csv() 读取
expression_data <- read.csv("GSE57218data.csv", header = TRUE)
group_info <- read.csv("group.csv", header = TRUE)

# 创建分组信息，假设分组数据位于 'group' 列
group <- factor(group_info$group)

# 创建 DGEList 对象用于 edgeR
dge <- DGEList(counts = expression_data)
dge <- calcNormFactors(dge)  # 计算标准化因子

# 使用 voom 转换数据
#v <- voom(dge, design = model.matrix(~ group), plot = TRUE)  # 这里设计矩阵根据分组信息构建

# 创建设计矩阵
design <- model.matrix(~ group)

# 创建线性模型并进行拟合
fit <- lmFit(expression_data, design)

# 进行差异表达分析（例如使用 eBayes）
fit2 <- eBayes(fit)

# 查看差异表达的结果
DEG_all<- topTable(fit2, coef = 2, number = Inf)  # coef=2 代表分组的对比
deg_filtered <- subset(DEG_all, adj.P.Val < 0.05 & abs(logFC) > 0.5)#设置logFC
# 9. 保存结果
write.csv(DEG_all, "DEG_all.csv")
write.csv(deg_filtered, "DEG_filtered_logFC1.csv")

#10.绘制火山图
deg_gene=read.csv("DEG_filtered_logFC1.csv")
deg_gene$threshold <- as.factor(
  ifelse(deg_gene$adj.P.Val < 0.05 & abs(deg_gene$logFC) >0.5,
         ifelse(deg_gene$logFC > 0.5, "Up", "Down"), "Not Sig"))

ggplot(deg_gene, aes(x = logFC, y = -log10(adj.P.Val), color = threshold)) +
  geom_point(alpha = 1, size = 2) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Sig" = "grey")) +
  geom_hline(yintercept = -0, linetype = "solid", color = "black") +  # 添加横轴线
  geom_vline(xintercept = -4, linetype = "solid", color = "black") +  # 添加纵轴线
  theme_minimal() +
  labs(title = "Volcano Plot", x = "log2 Fold Change", y = "-log10 FDR") +
  theme(axis.title.x = element_text(size = 14), 
        axis.title.y = element_text(size = 14),
        
        axis.text.y = element_text(margin = margin(r = 10)))  # 纵轴靠左

