# 安装和加载 biomaRt
if (!requireNamespace("biomaRt")) install.packages("biomaRt")
library(biomaRt)



# 1. 提取 group == 1 的样本 ID
group1_ids <- clin$ID[clin$group == 1]

# 2. 保留 expr 中对应列（样本）
expr_group1 <- expr[, colnames(expr) %in% group1_ids]
expr=expr_group1
# 连接到 Ensembl 数据库
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# 提取表达矩阵中基因的注释信息
gene_list <- rownames(expr)
annot <- getBM(
  attributes = c("hgnc_symbol", "gene_biotype"),
  filters = "hgnc_symbol",
  values = gene_list,
  mart = mart
)

# 合并注释到表达矩阵
annot <- annot[annot$hgnc_symbol != "", ]  # 去除空注释
lnc_genes <- annot$hgnc_symbol[annot$gene_biotype == "lncRNA"]
mrna_genes <- annot$hgnc_symbol[annot$gene_biotype == "protein_coding"]

# 提取lncRNA与mRNA表达矩阵
expr_lnc <- expr[rownames(expr) %in% lnc_genes, ]
expr_mrna <- expr[rownames(expr) %in% mrna_genes, ]

expr_mrna=expr_mrna[rownames(expr_mrna) %in% c("CYBA", "SPP1"), ]




outTab$label <- paste0(
  ifelse(as.numeric(outTab$cor) > 0, "+", ""), 
  round(as.numeric(outTab$cor), 2)
)

rt <- data.frame(
  lncRNA = outTab$lncRNA,
  mRNA = outTab$mRNA,
  y = 1,
  cor = outTab$cor,
  label = outTab$label
)

library(ggplot2)
library(ggalluvial)

p1 <- ggplot(data = rt, aes(axis1 = lncRNA, axis2 = mRNA, y = y)) +
  geom_alluvium(aes(fill = mRNA), width = 0.1, knot.pos = 0.1, reverse = FALSE) +
  geom_stratum(fill = NA, color = NA, alpha = 0.5, width = 0.1) +
  geom_text(stat = 'stratum', aes(label = after_stat(stratum)), size = 1.5, color = 'black') +
  # 添加相关性标签
  geom_text(aes(x = 1, label = label), 
            position = position_nudge(y = 0.3),  # 控制标签高度位置
            size = 1.5, color = "black", hjust = 0, angle = 0) +
  scale_fill_manual(values = mycol) +
  scale_x_discrete(limits = c('lncRNA', 'mRNA'), expand = c(0, 0)) +
  xlab("") + ylab("") + theme_bw() +
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_blank(),
        panel.grid = element_blank(),
        panel.border = element_blank()) +
  coord_flip() +
  ggtitle("")

pdf(file="cor1.pdf", width=9, height=5)
print(p1)
dev.off()





