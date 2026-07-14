# 加载必要库
library(Hmisc)
library(reshape2)
library(dplyr)
library(ggplot2)

# 1. 读取表达矩阵 & 核心基因
setwd("/Users/a123123/Downloads/first_pot")
expr <- read.csv("GSE57218data.csv", row.names = 1)
expr_t <- t(expr)
gene_list <- c("SPP1",  "CYBA")
data1 <- expr_t[, gene_list]
data1 <- t(data1)

# 2. 读取 tme_combine.rds 中的 TME signature（你图2的所有免疫细胞打分）
data2 <- readRDS("/Users/a123123/Downloads/GSE57218/tme_combine_new.rds")
# 强制转换为 data.frame 再设置行名
data2 <- as.data.frame(data2)
rownames(data2) <- data2$ID
data2$ID <- NULL
# 3. 匹配样本名
samesample <- intersect(colnames(data1), rownames(data2))  # 注意：data1是转置后，列名是样本
data1 <- t(data1[, samesample])  # 转置回来，行是样本，列是基因
data2 <- data2[samesample, ]

# 4. 合并矩阵
dat <- cbind(data1, data2)
dat1 <- as.matrix(dat)
                  # 5. #计算相关性 type= "pearson","spearman",rcorr，矩阵与矩阵的相关性
                 

# 5. #计算相关性 type= "pearson","spearman",rcorr，矩阵与矩阵的相关性
rescor <- rcorr(dat1, type = "pearson")

# 6. 获取 R 值
rescor_R <- rescor$r
rescor_R1 <- as.data.frame(rescor_R[colnames(data1), colnames(data2)])
rescor_R1$GENE <- rownames(rescor_R1)
rescor_long <- melt(rescor_R1, id.vars = "GENE")

# 7. 获取 P 值
rescor_P <- rescor$P
rescor_P1 <- as.data.frame(rescor_P[colnames(data1), colnames(data2)])
rescor_P1$GENE <- rownames(rescor_P1)
rescor_longp <- melt(rescor_P1, id.vars = "GENE")
colnames(rescor_longp) <- c("GENEP", "variableP", "valueP")

# 8. 合并 R 与 P
res <- cbind(rescor_long, rescor_longp)
res1 <- res[, c(1:3, 6)]
colnames(res1) <- c("GENE", "SCORE", "correlation", "pvalue")

# 9. 显著性标注
res1$sign <- case_when(
  res1$pvalue > 0.05 ~ ">0.05",
  res1$pvalue <= 0.05 & res1$pvalue > 0.01 ~ "<0.05",
  res1$pvalue <= 0.01 & res1$pvalue > 0.001 ~ "<0.01",
  res1$pvalue <= 0.001 ~ "<0.001"
)

# 10. 正负相关方向
res1$core <- ifelse(res1$correlation > 0, "positive", "negtive")

# 11. 可视化
p <- ggplot(data = res1, aes(x = GENE, y = SCORE)) +
  geom_point(data = filter(res1, core == "positive"),
             aes(size = abs(correlation), fill = sign), shape = 21) +
  geom_point(data = filter(res1, core == "negtive"),
             aes(size = abs(correlation), color = sign), shape = 16) +
  scale_fill_manual(values = c("#AA1701", "#ED4F4F", "#EA9295", "#D8DBD9")) +
  scale_color_manual(values = c("#0048A1", "#3361A6", "#47A6D6", "#DFE1E0")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.ticks.x = element_blank()) +
  guides(
    color = guide_legend(title = "Negitive", order = 1, override.aes = list(size = 4)),
    size = guide_legend(title = "Spearman Correlation", order = 2),
    fill = guide_legend(title = "Positive", order = 3, override.aes = list(size = 4))
  ) +
  labs(title = "Spearman Correlation with TME", x = "", y = "")
p
ggsave("TME_correlation.pdf", p, width = 10, height = 50)

write.csv(res1, file = "SPP1,CYBAres_full.csv", row.names = FALSE)


# 图1中的细胞类型
selected_cells <- c(
  "B_cells_naive_CIBERSORT",
  "B_cells_memory_CIBERSORT",
  "Plasma_cells_CIBERSORT",
 
  "T_cells_CD8_CIBERSORT",
  "T_cells_CD4_naive_CIBERSORT",
  "T_cells_CD4_memory_resting_CIBERSORT",
  "T_cells_CD4_memory_activated_CIBERSORT",
  "T_cells_follicular_helper_CIBERSORT",
  "T_cells_regulatory_(Tregs)_CIBERSORT",
  "T_cells_gamma_delta_CIBERSORT",
  "NK_cells_resting_CIBERSORT",
  "NK_cells_activated_CIBERSORT",
  "Monocytes_CIBERSORT",
  "Macrophages_M0_CIBERSORT",
  "Macrophages_M1_CIBERSORT",
  "Macrophages_M2_CIBERSORT",
  "Dendritic_cells_resting_CIBERSORT",
  "Dendritic_cells_activated_CIBERSORT",
  "Mast_cells_resting_CIBERSORT",
  "Eosinophils_CIBERSORT",
  "Neutrophils_CIBERSORT",
  "Mast_cells_activated_CIBERSORT",
  "T_cells_MCPcounter",
  "CD8_T_cells_MCPcounter",
  "Cytotoxic_lymphocytes_MCPcounter",
  "B_lineage_MCPcounter",
  "NK_cells_MCPcounter",
  "Monocytic_lineage_MCPcounter",
  "Myeloid_dendritic_cells_MCPcounter",
  "Neutrophils_MCPcounter",
  "Endothelial_cells_MCPcounter",
  "Fibroblasts_MCPcounter",
  "StromalScore_estimate",
  "ImmuneScore_estimate",
  "ESTIMATEScore_estimate",
  
  "TumorPurity_estimate"
)
	


res1_subset <- res1[res1$SCORE %in% selected_cells, ]



p <- ggplot(data = res1_subset, aes(x = GENE, y = SCORE)) +
  geom_point(data = filter(res1_subset, core == "positive"),
             aes(size = abs(correlation), fill = sign), shape = 21) +
  geom_point(data = filter(res1_subset, core == "negtive"),
             aes(size = abs(correlation), color = sign), shape = 16) +
  scale_fill_manual(values = c("#AA1701", "#ED4F4F", "#EA9295", scales::alpha("#FFEBEB", 0.3))) +
  scale_color_manual(values = c("#0048A1", "#3361A6", "#47A6D6", scales::alpha("#EAF4FF", 0.6)))+
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.ticks.x = element_blank()) +
  guides(
    color = guide_legend(title = "Negitive", order = 1, override.aes = list(size = 4)),
    size = guide_legend(title = "pearson Correlation", order = 2),
    fill = guide_legend(title = "Positive", order = 3, override.aes = list(size = 4))
  ) +
  labs(title = "pearson Correlation with TME", x = "", y = "")
p
ggsave("11.pdf", p, width = 10, height = 6)




selected_Metabolism <- c(
  
  "Aldosterone_Biosynthesis",
 
  
  "Remethylation",
  
  
  
  "Glycerolipid_Metabolism",

  "Shingolipid_Metabolism",
  "Hexosamine_Biosynthesis",
  "Galactose_Metabolism",
  "Gluconeogenesis",
  "Shingolipid_Metabolism",
  "Ether_Lipid_Metabolism",
  "Biosynthesis_of_Unsaturated_Fatty_Acids",
  "Ubiquinone_and_other_Terpenoid_Quinone_Biosynthesis",
  "Heme_Biosynthesis",
  "Prostaglandin_Biosynthesis",
  "Oxidative_Phosphorylation",
  "N_Glycan_Biosynthesis",
  "Pentose_Phosphate",
  "Sulfur_Metabolism",
  "Drug_Metabolism_by_other_enzymes"
)

res1_Metabolism <- res1[res1$SCORE %in% selected_Metabolism, ]



p <- ggplot(data = res1_Metabolism, aes(x = GENE, y = SCORE)) +
  geom_point(data = filter(res1_Metabolism, core == "positive"),
             aes(size = abs(correlation), fill = sign), shape = 21) +
  geom_point(data = filter(res1_Metabolism, core == "negtive"),
             aes(size = abs(correlation), color = sign), shape = 16) +
  scale_fill_manual(values = c("#AA1701", "#ED4F4F", "#EA9295", "#FFF5F5")) +
  scale_color_manual(values = c("#0048A1", "#3361A6",  "#EAF4FF")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.ticks.x = element_blank()) +
  guides(
    color = guide_legend(title = "Negitive", order = 1, override.aes = list(size = 4)),
    size = guide_legend(title = "pearson Correlation", order = 2),
    fill = guide_legend(title = "Positive", order = 3, override.aes = list(size = 4))
  ) +
  labs(title = "pearson Correlation with Metabolism", x = "", y = "")
p

ggsave("Metabolism_correlation.pdf", p, width = 10, height = 6)



