library(pheatmap)

# 读取结果
imm <- read.table("immScore.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(imm) <- imm[1, ]
imm <- imm[-1, ]
rownames(imm) <- rownames(ssgseaScore)
imm <- apply(imm, 2, as.numeric)  # 转为数值
rownames(imm) <- rownames(ssgseaScore)

# 根据样本分组信息添加注释（如果有 sample_group 向量）
#sample_group <- c(...)  # 如 c("OA", "OA", "Normal", ...)
Group<- ifelse(sample_names %in% normal_samples, "Normal", "OA")
annotation_col <- data.frame(Group = sample_names)
rownames(annotation_col) <- colnames(imm)

# 画图
pheatmap(imm_num,
         annotation_col = annotation_col,
         cluster_cols = TRUE,
         scale = "row",
         fontsize_row = 8,
         fontsize_col = 6,
         color = colorRampPalette(c("blue", "white", "red"))(50))


imm_num <- imm[, -1]  # 去掉第一列 ID

imm_num <- apply(imm_num, 2, as.numeric)
rownames(imm_num) <- imm$id
colnames(imm_num) <- colnames(imm)[-1]

annotation_col <- data.frame(Group = Group)
rownames(annotation_col) <- colnames(imm_num)


# 如果你想保留 Group 顺序，关闭列聚类：
pheatmap(imm_num[, order(Group)],
         annotation_col = annotation_col[order(Group), , drop = FALSE],
         cluster_cols = FALSE,
         scale = "row",
         show_colnames = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(50))







